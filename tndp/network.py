"""Street network + OD demand matrix: the two problem-specific inputs of the TNDP.

The street network is an undirected weighted graph G = (N, E) whose edge weights
are in-vehicle travel times.  The demand matrix D is an n x n matrix where D[i, j]
is the number of trips per unit time from node i to node j.

Supported file formats
----------------------
* Travel-time matrix (Mumford / Mandl benchmark style): n x n numbers separated by
  spaces or commas.  ``Inf``/``inf``/``-1`` (or 0 off the diagonal) mean "no link".
* Edge list CSV: one ``from,to,time`` row per street link, 0-based node ids.  A
  header row is allowed.
* Demand matrix: n x n numbers separated by spaces or commas.
"""

from __future__ import annotations

import heapq
import math
import random
from functools import cached_property
from pathlib import Path

import numpy as np

INF = math.inf


class TransitNetwork:
    """Street graph, OD demand and all-pairs shortest paths."""

    def __init__(self, n_nodes: int, edges: dict[tuple[int, int], float],
                 demand: np.ndarray, coords: np.ndarray | None = None,
                 access: np.ndarray | None = None, egress: np.ndarray | None = None):
        self.n = n_nodes
        self.adj: list[dict[int, float]] = [dict() for _ in range(n_nodes)]
        for (u, v), t in edges.items():
            if u == v:
                continue
            if not (0 <= u < n_nodes and 0 <= v < n_nodes):
                raise ValueError(f"edge ({u}, {v}) references a node outside 0..{n_nodes - 1}")
            if t <= 0 or not math.isfinite(t):
                raise ValueError(f"edge ({u}, {v}) has invalid travel time {t}")
            # Undirected: keep the fastest time if a link is given twice.
            t = min(t, self.adj[u].get(v, INF))
            self.adj[u][v] = t
            self.adj[v][u] = t

        demand = np.array(demand, dtype=float)
        if demand.shape != (n_nodes, n_nodes):
            raise ValueError(f"demand matrix is {demand.shape}, expected ({n_nodes}, {n_nodes})")
        if (demand < 0).any():
            raise ValueError("demand matrix contains negative values")
        np.fill_diagonal(demand, 0.0)
        self.demand = demand
        self.total_demand = float(demand.sum())
        # Undirected demand between unordered pairs, used to bias route generation.
        self.sym_demand = np.triu(demand + demand.T, k=1)
        self.coords = coords
        # Walking time from each zone to its stop (access, at a trip's origin) and from the
        # stop back into the zone (egress, at its destination), minutes; egress defaults to
        # access (flat walks).  None = no walking time (the benchmarks).
        if egress is not None and access is None:
            raise ValueError("egress times need access times")
        self.access = self._walk_times(access, "access", n_nodes)
        self.egress = self.access if egress is None else self._walk_times(egress, "egress", n_nodes)

        self.dist, self._pred = self._all_pairs_shortest_paths()
        if np.isinf(self.dist).any():
            raise ValueError("the street network is not connected")

        flat = self.sym_demand.ravel()
        self._od_cum = np.cumsum(flat)
        self._od_cum_by_length: dict[tuple[int, int], np.ndarray | None] = {}

    # ------------------------------------------------------------------ graph
    def edge_time(self, u: int, v: int) -> float:
        return self.adj[u][v]

    def route_time(self, route: list[int]) -> float:
        """One-way in-vehicle time from one terminal to the other."""
        return sum(self.adj[a][b] for a, b in zip(route, route[1:]))

    def _dijkstra(self, src: int) -> tuple[list[float], list[int]]:
        dist = [INF] * self.n
        pred = [-1] * self.n
        dist[src] = 0.0
        heap = [(0.0, src)]
        while heap:
            d, u = heapq.heappop(heap)
            if d > dist[u]:
                continue
            for v, w in self.adj[u].items():
                nd = d + w
                if nd < dist[v]:
                    dist[v] = nd
                    pred[v] = u
                    heapq.heappush(heap, (nd, v))
        return dist, pred

    @staticmethod
    def _walk_times(times, name: str, n_nodes: int) -> np.ndarray | None:
        if times is None:
            return None
        times = np.array(times, dtype=float)
        if times.shape != (n_nodes,):
            raise ValueError(f"{name} times have shape {times.shape}, expected ({n_nodes},)")
        if not np.isfinite(times).all() or (times < 0).any():
            raise ValueError(f"{name} times must be finite and >= 0")
        return times

    def _all_pairs_shortest_paths(self):
        dist = np.empty((self.n, self.n))
        pred = []
        for s in range(self.n):
            d, p = self._dijkstra(s)
            dist[s] = d
            pred.append(p)
        return dist, pred

    def shortest_path(self, s: int, t: int) -> list[int]:
        path = [t]
        pred = self._pred[s]
        while path[-1] != s:
            path.append(pred[path[-1]])
        return path[::-1]

    def path_to_targets(self, src: int, targets: set[int], forbidden: set[int] = frozenset(),
                        rng: random.Random | None = None, noise: float = 0.0) -> list[int] | None:
        """Shortest path from ``src`` to the nearest node in ``targets`` that never
        visits a node in ``forbidden``.

        With ``noise > 0`` each edge weight is multiplied by U(1, 1 + noise), which
        produces plausible random detours instead of always the same shortest path.
        Returns ``None`` if no such path exists.
        """
        if src in targets:
            return [src]
        dist = {src: 0.0}
        pred = {src: -1}
        heap = [(0.0, src)]
        while heap:
            d, u = heapq.heappop(heap)
            if d > dist[u]:
                continue
            if u in targets:
                path = [u]
                while path[-1] != src:
                    path.append(pred[path[-1]])
                return path[::-1]
            for v, w in self.adj[u].items():
                if v in forbidden:
                    continue
                if noise > 0.0:
                    w *= 1.0 + noise * rng.random()
                nd = d + w
                if nd < dist.get(v, INF):
                    dist[v] = nd
                    pred[v] = u
                    heapq.heappush(heap, (nd, v))
        return None

    @cached_property
    def path_stops(self) -> np.ndarray:
        """n x n: number of stops on :meth:`shortest_path` between every pair."""
        stops = np.zeros((self.n, self.n), dtype=int)
        for s in range(self.n):
            pred, row = self._pred[s], stops[s]
            # Link times are positive, so a predecessor is always strictly closer.
            for t in np.argsort(self.dist[s], kind="stable"):
                row[t] = 1 if t == s else row[pred[t]] + 1
        return stops

    # ----------------------------------------------------------------- demand
    @cached_property
    def pair_demand(self) -> np.ndarray:
        """D + D^T: demand between two nodes in both directions (zero diagonal)."""
        return self.demand + self.demand.T

    def od_cum_by_length(self, min_stops: int, max_stops: int) -> np.ndarray | None:
        """Cumulative demand over the OD pairs whose shortest path has between
        ``min_stops`` and ``max_stops`` stops (for :meth:`sample_od_pair`), or
        ``None`` if those pairs carry no demand."""
        key = (min_stops, max_stops)
        if key not in self._od_cum_by_length:
            ok = (self.path_stops >= min_stops) & (self.path_stops <= max_stops)
            cum = np.cumsum(np.where(ok, self.sym_demand, 0.0).ravel())
            self._od_cum_by_length[key] = cum if cum[-1] > 0 else None
        return self._od_cum_by_length[key]

    def sample_od_pair(self, rng: random.Random, weights: np.ndarray | None = None,
                       cum: np.ndarray | None = None) -> tuple[int, int]:
        """Draw an unordered OD pair (i < j) with probability proportional to demand
        (or to the given n x n ``weights``, or to a precomputed cumulative ``cum``)."""
        if cum is None:
            cum = self._od_cum if weights is None else np.cumsum(weights.ravel())
        if cum[-1] <= 0:
            i, j = rng.sample(range(self.n), 2)
            return min(i, j), max(i, j)
        k = int(np.searchsorted(cum, rng.random() * cum[-1], side="right"))
        k = min(k, len(cum) - 1)
        return divmod(k, self.n)


# ---------------------------------------------------------------------- I/O
def _parse_tokens(line: str) -> list[str]:
    return line.replace(",", " ").replace(";", " ").split()


def _to_float(tok: str) -> float:
    if tok.lower() in ("inf", "infinity", "+inf"):
        return INF
    return float(tok)


def read_matrix(path: str | Path) -> np.ndarray:
    rows = []
    for line in Path(path).read_text().splitlines():
        toks = _parse_tokens(line)
        if toks:
            rows.append([_to_float(t) for t in toks])
    if not rows or any(len(r) != len(rows) for r in rows):
        raise ValueError(f"{path}: expected a square matrix")
    return np.array(rows, dtype=float)


def edges_from_matrix(m: np.ndarray) -> dict[tuple[int, int], float]:
    edges = {}
    n = m.shape[0]
    for i in range(n):
        for j in range(i + 1, n):
            vals = [x for x in (m[i, j], m[j, i]) if math.isfinite(x) and x > 0]
            if vals:
                edges[(i, j)] = min(vals)
    return edges


def read_edge_list(path: str | Path) -> dict[tuple[int, int], float]:
    edges = {}
    for line in Path(path).read_text().splitlines():
        toks = _parse_tokens(line)
        if not toks:
            continue
        try:
            u, v, t = int(toks[0]), int(toks[1]), float(toks[2])
        except (ValueError, IndexError):
            continue  # header or malformed line
        edges[(min(u, v), max(u, v))] = min(t, edges.get((min(u, v), max(u, v)), INF))
    return edges


def load_network(network_path: str | Path, demand_path: str | Path,
                 fmt: str = "auto", coords_path: str | Path | None = None) -> TransitNetwork:
    """Build a :class:`TransitNetwork` from files.

    ``fmt`` is ``"matrix"``, ``"edges"`` or ``"auto"`` (edge list if the file
    has three columns per row and is not a 3x3 matrix, matrix otherwise).
    """
    demand = read_matrix(demand_path)
    n = demand.shape[0]
    if fmt == "auto":
        lines = [_parse_tokens(l) for l in Path(network_path).read_text().splitlines()]
        lines = [l for l in lines if l]
        fmt = "edges" if all(len(l) == 3 for l in lines) and n != 3 else "matrix"
    mismatch = "- are the network and demand files from the same instance?"
    if fmt == "edges":
        edges = read_edge_list(network_path)
        n_net = max(max(e) for e in edges) + 1 if edges else 0
        if n_net != n:
            raise ValueError(f"{network_path} has {n_net} nodes but {demand_path} is a "
                             f"{n}x{n} demand matrix {mismatch}")
    elif fmt == "matrix":
        m = read_matrix(network_path)
        if m.shape != demand.shape:
            raise ValueError(f"{network_path} is a {m.shape[0]}x{m.shape[1]} travel-time matrix but "
                             f"{demand_path} is a {n}x{n} demand matrix {mismatch}")
        edges = edges_from_matrix(m)
    else:
        raise ValueError(f"unknown network format {fmt!r}")
    coords = read_matrix_rect(coords_path) if coords_path else None
    if coords is not None and coords.shape[0] != n:
        raise ValueError(f"{coords_path} has {coords.shape[0]} coordinates but the instance has {n} nodes")
    return TransitNetwork(n, edges, demand, coords)


def read_matrix_rect(path: str | Path) -> np.ndarray:
    rows = [[float(t) for t in _parse_tokens(l)] for l in Path(path).read_text().splitlines()
            if _parse_tokens(l)]
    return np.array(rows, dtype=float)


def grid_instance(rows: int, cols: int, seed: int = 0, drop_fraction: float = 0.15) -> TransitNetwork:
    """Synthetic city for testing: a grid street network with random link times,
    a few links removed, and a gravity-model OD demand matrix."""
    rng = random.Random(seed)
    n = rows * cols
    coords = np.array([(c, r) for r in range(rows) for c in range(cols)], dtype=float)
    edges = {}
    for r in range(rows):
        for c in range(cols):
            u = r * cols + c
            if c + 1 < cols:
                edges[(u, u + 1)] = float(rng.randint(2, 8))
            if r + 1 < rows:
                edges[(u, u + cols)] = float(rng.randint(2, 8))

    # Remove random links while the graph stays connected.
    def connected(es):
        adj = {i: [] for i in range(n)}
        for a, b in es:
            adj[a].append(b)
            adj[b].append(a)
        seen, stack = {0}, [0]
        while stack:
            for w in adj[stack.pop()]:
                if w not in seen:
                    seen.add(w)
                    stack.append(w)
        return len(seen) == n

    for e in rng.sample(sorted(edges), int(drop_fraction * len(edges))):
        t = edges.pop(e)
        if not connected(edges):
            edges[e] = t

    pop = np.array([rng.uniform(10, 100) for _ in range(n)])
    d = np.sqrt(((coords[:, None, :] - coords[None, :, :]) ** 2).sum(-1))
    np.fill_diagonal(d, 1.0)
    demand = np.outer(pop, pop) / d ** 1.5
    np.fill_diagonal(demand, 0.0)
    demand = np.round(demand / demand.max() * 400)
    return TransitNetwork(n, edges, demand, coords)
