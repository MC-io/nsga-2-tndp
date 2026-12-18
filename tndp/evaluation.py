"""Objective functions and constraints of a route set.

Objectives (both minimised), following Mumford (2013):

* f1 - passenger cost: average travel time per passenger (ATT), in-vehicle time
  plus a fixed penalty for every transfer (plus the walk to the stop at the origin
  and from the stop at the destination when the network has ``access`` times, see
  :func:`passenger_times`).
* f2 - operator cost: total route time (TRT), the sum of the one-way travel
  times of all routes.
* f3 (optional, only with an :class:`~tndp.equity.EquitySpec`) - equity of the
  zones' accessibility: the Theil index (minimised) or f3_log, the mean log
  accessibility (maximised; the objective is then -f3_log), see :mod:`tndp.equity`.

Constraints (aggregated into a single violation value, 0 = feasible):

* every route has between ``min_len`` and ``max_len`` stops,
* every node of the street network is served by at least one route,
* all OD demand can be satisfied (the route set is connected),
* no two routes are identical,
* (with f3 only) mean accessibility >= guard x that of a reference route set.

Passenger assignment
--------------------
Passengers take the fastest itinerary in the transit network, where each
transfer costs ``transfer_penalty``.  This is computed with Dijkstra on a
route-expanded graph:

* one *route node* (r, s) per stop s of route r, joined to the next stop of the
  same route by the in-vehicle time (routes run in both directions);
* one *stop node* s per street node; alighting (r, s) -> s is free and boarding
  s -> (r, s) costs ``transfer_penalty``.

A trip from o starts already on board every route through o (the first boarding
is free), so the number of paid boardings on the shortest path is the number of
transfers.

If scipy is installed the assignment runs on its compiled Dijkstra
(:func:`_assign_scipy`, typically 10-20x faster); otherwise on the pure-Python
reference implementation (:func:`_assign_python`).  Both give the same result.
"""

from __future__ import annotations

import heapq
import math
from dataclasses import dataclass, field

import numpy as np

from .equity import (WORST_SHARE, EquitySpec, atkinson2, guard_shortfall, log_mean, theil, unit_accessibility,
                     worst_served_contrib)
from .network import INF, TransitNetwork

try:
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import dijkstra as _sp_dijkstra
except ImportError:  # pragma: no cover
    _sp_dijkstra = None

# Tie-break weight for the scipy path (see _assign_scipy); far below any real
# travel-time difference, far above floating-point noise.
_TIE_EPS = 1e-6


@dataclass
class Evaluation:
    att: float                  # f1: average travel time (incl. transfer penalties)
    trt: float                  # f2: total route time
    violation: float            # 0 if feasible
    d0: float = 0.0             # % of demand served with 0 transfers
    d1: float = 0.0             # % with 1 transfer
    d2: float = 0.0             # % with 2 transfers
    d_un: float = 0.0           # % unserved or needing more than 2 transfers
    unserved: float = 0.0       # % of demand that cannot be served at all
    uncovered_nodes: int = 0
    details: dict = field(default_factory=dict)
    # --- equity objective, only set when evaluated with an EquitySpec
    equity: float | None = None             # f3 of the selected measure, natural sense
    equity_measure: str = ""                # theil, log, atk2 or worst20
    equity_max: bool = False                # True when f3 is maximised (log, worst20)
    theil: float = math.nan                 # Theil index, reported for every measure
    f3_log: float = math.nan                # mean log accessibility, reported for every measure
    atk2: float = math.nan                  # sum_z p_z / A_z (Atkinson, aversion 2), reported for every measure
    abar: float = math.nan                  # population-weighted mean accessibility
    worst20: float = math.nan               # mean accessibility of the worst-served 20% of population
    worst_q: float = math.nan               # worst20 objective only: its population share q
    guard_shortfall: float = 0.0            # part of `violation` due to the accessibility guard
    equity_contrib: np.ndarray | None = None    # per-zone contributions of the selected measure, sum = f3

    @property
    def objectives(self) -> tuple[float, ...]:
        if self.equity is None:
            return (self.att, self.trt)
        return (self.att, self.trt, -self.equity if self.equity_max else self.equity)


def assign_passengers(routes: list[list[int]], net: TransitNetwork, transfer_penalty: float):
    """Return (time, transfers) n x n matrices of the best itinerary for every OD pair.
    Unreachable pairs have time ``inf`` and transfers ``-1``."""
    if _sp_dijkstra is not None:
        return _assign_scipy(routes, net, transfer_penalty)
    return _assign_python(routes, net, transfer_penalty)


def add_walks(time: np.ndarray, net: TransitNetwork) -> np.ndarray:
    """time[o, d] + access[o] + egress[d] for every pair o != d (inf stays inf); the
    walk is the same whatever the itinerary, so it does not change route choice or
    transfers.  Without ``net.access`` ``time`` itself is returned."""
    if net.access is None:
        return time
    time = time + net.access[:, None] + net.egress[None, :]
    np.fill_diagonal(time, 0.0)
    return time


def passenger_times(routes: list[list[int]], net: TransitNetwork, transfer_penalty: float):
    """:func:`assign_passengers` with the walk to the stop at the origin and from the stop
    at the destination (:func:`add_walks`).  Without ``net.access`` this is exactly
    :func:`assign_passengers`."""
    time, transfers = assign_passengers(routes, net, transfer_penalty)
    return add_walks(time, net), transfers


def _assign_scipy(routes: list[list[int]], net: TransitNetwork, transfer_penalty: float):
    """Same route-expanded graph, solved with scipy's C Dijkstra.

    scipy has no multi-source or lexicographic Dijkstra, so the search starts at
    the stop node o and every boarding (including the first) costs
    ``penalty + eps`` and every alighting ``eps``.  For a stop-to-stop path with
    b boardings (and so b alightings):

        dist = in-vehicle + b * (penalty + 2 eps)
        ATT time = in-vehicle + (b - 1) * penalty = dist - penalty - 2 eps * b

    The eps makes equally fast itineraries with fewer boardings win, as in the
    lexicographic (time, transfers) order of the Python version.  b is read off
    the shortest-path tree: the boardings on the path to each node are summed by
    pointer jumping over the predecessor array, all origins at once.
    """
    n = net.n
    rows, cols, wts = [], [], []
    size = n
    for route in routes:
        base = size
        k = len(route)
        rn = list(range(base, base + k))
        rows += route + rn                       # board s -> (r, s), alight (r, s) -> s
        cols += rn + route
        wts += [transfer_penalty + _TIE_EPS] * k + [_TIE_EPS] * k
        for i in range(k - 1):                   # ride, both directions
            t = net.adj[route[i]][route[i + 1]]
            rows += [base + i, base + i + 1]
            cols += [base + i + 1, base + i]
            wts += [t, t]
        size += k

    time = np.full((n, n), INF)
    transfers = np.full((n, n), -1, dtype=int)
    served = set().union(*map(set, routes)) if routes else set()
    origins = np.array([o for o in range(n) if o in served and net.demand[o].any()], dtype=np.int64)
    if len(origins) == 0:
        np.fill_diagonal(time, 0.0)
        np.fill_diagonal(transfers, 0)
        return time, transfers

    graph = csr_matrix((wts, (rows, cols)), shape=(size, size))
    dist, pred = _sp_dijkstra(graph, directed=True, indices=origins, return_predecessors=True)

    # Boardings on the tree path to every node: an edge pred -> v is a boarding
    # when pred is a stop node (< n) and v a route node (>= n).
    node = np.arange(size)
    reached = pred >= 0
    boards = (reached & (node >= n) & (pred < n)).astype(np.int32).ravel()
    # Flat indices into the (origins x size) arrays; roots/unreached point to themselves.
    offset = (np.arange(len(origins)) * size)[:, None]
    up = (np.where(reached, pred, node) + offset).ravel()
    while True:
        nxt = up[up]
        if (nxt == up).all():
            break
        boards += boards[up]
        up = nxt
    b = boards.reshape(len(origins), size)[:, :n]
    d = dist[:, :n]
    ok = np.isfinite(d)
    time[origins] = np.where(ok, d - transfer_penalty - 2 * _TIE_EPS * b, INF)
    transfers[origins] = np.where(ok, b - 1, -1)
    np.fill_diagonal(time, 0.0)
    np.fill_diagonal(transfers, 0)
    return time, transfers


def _assign_python(routes: list[list[int]], net: TransitNetwork, transfer_penalty: float):
    """Pure-Python reference implementation (multi-source lexicographic Dijkstra)."""
    n = net.n
    adj: list[list[tuple[int, float, int]]] = [[] for _ in range(n)]
    on_route: list[list[int]] = [[] for _ in range(n)]   # route nodes at each stop
    for route in routes:
        prev = None
        for i, s in enumerate(route):
            rn = len(adj)
            adj.append([(s, 0.0, 0)])                   # alight
            adj[s].append((rn, transfer_penalty, 1))     # board (= transfer)
            on_route[s].append(rn)
            if prev is not None:
                t = net.adj[route[i - 1]][s]
                adj[prev].append((rn, t, 0))
                adj[rn].append((prev, t, 0))
            prev = rn

    size = len(adj)
    time = np.full((n, n), INF)
    transfers = np.full((n, n), -1, dtype=int)
    for o in range(n):
        if not on_route[o] or not net.demand[o].any():
            continue
        dist = [INF] * size
        ntr = [0] * size
        heap = []
        for rn in on_route[o]:
            dist[rn] = 0.0
            heap.append((0.0, 0, rn))
        heapq.heapify(heap)
        while heap:
            d, k, u = heapq.heappop(heap)
            if (d, k) > (dist[u], ntr[u]):
                continue
            for v, w, b in adj[u]:
                nd, nk = d + w, k + b
                # Lexicographic (time, transfers): among equally fast itineraries
                # prefer the one with fewer transfers.
                if (nd, nk) < (dist[v], ntr[v]):
                    dist[v], ntr[v] = nd, nk
                    heapq.heappush(heap, (nd, nk, v))
        time[o] = dist[:n]
        transfers[o] = ntr[:n]
    np.fill_diagonal(time, 0.0)
    np.fill_diagonal(transfers, 0)
    return time, transfers


def canonical_route(route) -> tuple[int, ...]:
    t = tuple(route)
    return min(t, t[::-1])


def evaluate(routes: list[list[int]], net: TransitNetwork, min_len: int, max_len: int,
             transfer_penalty: float, equity: EquitySpec | None = None) -> Evaluation:
    D = net.demand
    total = net.total_demand

    # ---- constraints that do not need the assignment
    len_viol = sum(max(0, min_len - len(r)) + max(0, len(r) - max_len) for r in routes)
    covered = set().union(*map(set, routes)) if routes else set()
    uncovered = net.n - len(covered)
    keys = [canonical_route(r) for r in routes]
    duplicates = len(keys) - len(set(keys))

    # ---- passenger cost
    base, transfers = assign_passengers(routes, net, transfer_penalty)
    time = add_walks(base, net)
    reachable = np.isfinite(time)
    served = D[reachable].sum()
    unserved = total - served
    att = float((D[reachable] * time[reachable]).sum() / served) if served > 0 else INF

    def share(mask):
        return 100.0 * float(D[mask & reachable].sum()) / total if total > 0 else 0.0

    d0, d1, d2 = share(transfers == 0), share(transfers == 1), share(transfers == 2)

    # ---- operator cost
    trt = float(sum(net.route_time(r) for r in routes))

    violation = (uncovered / net.n
                 + (unserved / total if total > 0 else 0.0)
                 + len_viol / max(1, max_len)
                 + duplicates)
    ev = Evaluation(att=att, trt=trt, violation=violation,
                    d0=d0, d1=d1, d2=d2, d_un=max(0.0, 100.0 - d0 - d1 - d2),
                    unserved=100.0 * unserved / total if total > 0 else 0.0,
                    uncovered_nodes=uncovered)

    # ---- equity (f3) and the accessibility guard
    if equity is not None:
        acc = unit_accessibility(base, equity)
        ev.theil, theil_contrib, ev.abar = theil(acc, equity.population)
        ev.f3_log, log_contrib = log_mean(acc, equity.population)
        ev.atk2, atk2_contrib = atkinson2(acc, equity.population)
        worst = worst_served_contrib(acc, equity.population)
        ev.worst20 = worst[0]
        ev.equity_measure, ev.equity_max = equity.measure, equity.maximise
        if equity.measure == "worst20":
            ev.worst_q = equity.worst_q
            if equity.worst_q != WORST_SHARE:
                worst = worst_served_contrib(acc, equity.population, equity.worst_q)
        ev.equity, contrib = {"theil": (ev.theil, theil_contrib), "log": (ev.f3_log, log_contrib),
                              "atk2": (ev.atk2, atk2_contrib), "worst20": worst}[equity.measure]
        ev.equity_contrib = equity.zone_sums(contrib)
        ev.guard_shortfall = guard_shortfall(ev.abar, equity)
        ev.violation += ev.guard_shortfall
    return ev
