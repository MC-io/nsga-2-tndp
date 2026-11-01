"""Objective functions and constraints of a route set.

Objectives (both minimised), following Mumford (2013):

* f1 - passenger cost: average travel time per passenger (ATT), in-vehicle time
  plus a fixed penalty for every transfer.
* f2 - operator cost: total route time (TRT), the sum of the one-way travel
  times of all routes.

Constraints (aggregated into a single violation value, 0 = feasible):

* every route has between ``min_len`` and ``max_len`` stops,
* every node of the street network is served by at least one route,
* all OD demand can be satisfied (the route set is connected),
* no two routes are identical.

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
"""

from __future__ import annotations

import heapq
from dataclasses import dataclass, field

import numpy as np

from .network import INF, TransitNetwork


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

    @property
    def objectives(self) -> tuple[float, float]:
        return (self.att, self.trt)


def assign_passengers(routes: list[list[int]], net: TransitNetwork, transfer_penalty: float):
    """Return (time, transfers) n x n matrices of the best itinerary for every OD pair."""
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
             transfer_penalty: float) -> Evaluation:
    D = net.demand
    total = net.total_demand

    # ---- constraints that do not need the assignment
    len_viol = sum(max(0, min_len - len(r)) + max(0, len(r) - max_len) for r in routes)
    covered = set().union(*map(set, routes)) if routes else set()
    uncovered = net.n - len(covered)
    keys = [canonical_route(r) for r in routes]
    duplicates = len(keys) - len(set(keys))

    # ---- passenger cost
    time, transfers = assign_passengers(routes, net, transfer_penalty)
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
    return Evaluation(att=att, trt=trt, violation=violation,
                      d0=d0, d1=d1, d2=d2, d_un=100.0 - d0 - d1 - d2,
                      unserved=100.0 * unserved / total if total > 0 else 0.0,
                      uncovered_nodes=uncovered)
