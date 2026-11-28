"""Problem-specific NSGA-II operators for the transit network design problem.

Chromosome
----------
An individual is a *route set*: a list of ``n_routes`` routes, each route being a
simple path in the street graph given as a list of node ids, e.g.
``[[0, 1, 2, 5], [3, 1, 4], ...]``.  Routes are bidirectional, so ``[0, 1, 2]``
and ``[2, 1, 0]`` are the same route.

Operators
---------
* Initialisation - mix of demand-guided routes (shortest paths between OD pairs
  drawn proportionally to demand) and random-walk routes grown from nodes that are
  already covered, so the set tends to be connected from the start.
* Crossover - Mumford's (2013) route-set crossover: the child takes routes
  alternately from each parent, each time picking the route that shares at least
  one stop with the child (connectivity) and adds the largest *proportion* of
  still-uncovered stops (coverage).
* Mutation - one of four operators, picked at random:
    1. grow/shrink: add or remove terminal stops of routes,
    2. reroute: replace a segment of a route by a shortcut or by a random detour,
    3. replace: drop a low-value route and insert a new route along the shortest
       path of a high-demand OD pair that currently needs a transfer,
    4. exchange tails: two routes that cross at a stop swap their tails.
* Repair - applied after every operator: removes loops, enforces the length
  bounds, removes duplicates, re-covers missing nodes and reconnects the route set.
  Whatever repair cannot fix stays as constraint violation and is handled by
  NSGA-II's constrained domination.

Stop selection (``RouteConstraints.operators``)
-----------------------------------------------
Wherever a route is lengthened by terminal stops (padding of demand-guided
routes, the grow mutation, repair of too-short routes) the new stop is either
drawn uniformly at random (``"random"``, the original behaviour) or by *demand
gain* (``"demand"``): the demand between the candidate and the stops already on
the route that no other route serves directly (:func:`demand_gain`).  The
candidate is sampled with probability proportional to gain + a small epsilon,
and with probability ``p_random`` uniformly instead, so selection stays
stochastic.  With ``restrict_init`` (demand mode only, off by default) the
initial demand-guided routes are also drawn only from OD pairs whose shortest
path already has a valid number of stops.  On Mumford3 this concentrates the
initial routes on the few long-distance pairs and hurts the operator end (see
docs/demand_guided_operators.md).
"""

from __future__ import annotations

import random
from dataclasses import dataclass

import numpy as np

from .evaluation import canonical_route
from .network import TransitNetwork

Route = list[int]
RouteSet = list[Route]


@dataclass
class RouteConstraints:
    n_routes: int
    min_len: int    # minimum number of stops per route
    max_len: int    # maximum number of stops per route
    # Operator settings (not constraints, but needed wherever the bounds are):
    operators: str = "random"   # how stops are added to routes: "random" or "demand"
    p_random: float = 0.2       # demand mode: chance of a uniform pick instead
    restrict_init: bool = False  # demand mode: init only from OD pairs with valid-length paths

    @property
    def guided(self) -> bool:
        return self.operators == "demand"


# ======================================================================
# Route-level helpers
# ======================================================================
def extend_randomly(route: Route, net: TransitNetwork, target_len: int, rng: random.Random) -> Route:
    """Grow ``route`` at random terminals until ``target_len`` stops or stuck."""
    route = list(route)
    visited = set(route)
    while len(route) < target_len:
        ends = [0, -1]
        rng.shuffle(ends)
        for end in ends:
            options = [v for v in net.adj[route[end]] if v not in visited]
            if options:
                v = rng.choice(options)
                if end == 0:
                    route.insert(0, v)
                else:
                    route.append(v)
                visited.add(v)
                break
        else:
            break
    return route


# ----------------------------------------------------------------------
# Demand-guided stop selection
# ----------------------------------------------------------------------
GAIN_EPS = 1e-3     # epsilon added to every gain, relative to the mean candidate gain


def direct_pairs(routes: RouteSet, n: int) -> np.ndarray:
    """n x n bool: True where two nodes share a route (a trip with 0 transfers)."""
    direct = np.zeros((n, n), dtype=bool)
    for r in routes:
        direct[np.ix_(r, r)] = True
    return direct


def mark_direct(direct: np.ndarray, route: Route) -> None:
    direct[np.ix_(route, route)] = True


def demand_gain(route: Route, v: int, net: TransitNetwork, direct: np.ndarray) -> float:
    """Demand (both directions) between candidate stop ``v`` and the stops of
    ``route`` that no other route already serves directly.

    ``direct`` is :func:`direct_pairs` of the route set; it may or may not include
    ``route`` itself, because ``v`` is not on ``route``: any route through both
    ``v`` and a stop of ``route`` is another route."""
    return float(net.pair_demand[v, route][~direct[v, route]].sum())


def pick_extension(route: Route, candidates: list[tuple[int, int]], net: TransitNetwork,
                   direct: np.ndarray, c: RouteConstraints, rng: random.Random) -> tuple[int, int]:
    """Pick an (end, stop) extension of ``route``: uniformly with probability
    ``c.p_random``, otherwise with probability proportional to gain + epsilon."""
    if rng.random() < c.p_random:
        return rng.choice(candidates)
    gains = [demand_gain(route, v, net, direct) for _, v in candidates]
    total = sum(gains)
    eps = GAIN_EPS * total / len(gains) if total > 0 else 1.0
    return rng.choices(candidates, weights=[g + eps for g in gains])[0]


def extend_guided(route: Route, net: TransitNetwork, target_len: int, rng: random.Random,
                  c: RouteConstraints, direct: np.ndarray) -> Route:
    """Grow ``route`` at its terminals by demand gain until ``target_len`` stops or stuck."""
    route = list(route)
    while len(route) < target_len:
        stops = set(route)
        cands = [(e, v) for e in (0, -1) for v in net.adj[route[e]] if v not in stops]
        if not cands:
            break
        e, v = pick_extension(route, cands, net, direct, c, rng)
        if e == 0:
            route.insert(0, v)
        else:
            route.append(v)
    return route


def random_route(net: TransitNetwork, c: RouteConstraints, rng: random.Random,
                 start: int | None = None) -> Route:
    start = rng.randrange(net.n) if start is None else start
    return extend_randomly([start], net, rng.randint(c.min_len, c.max_len), rng)


def cut_to_max(route: Route, c: RouteConstraints, rng: random.Random) -> Route:
    """Keep a random window of ``max_len`` stops if the route is too long."""
    if len(route) > c.max_len:
        i = rng.randint(0, len(route) - c.max_len)
        route = route[i:i + c.max_len]
    return route


def fit_length(route: Route, net: TransitNetwork, c: RouteConstraints, rng: random.Random,
               direct: np.ndarray | None = None) -> Route:
    """Cut a random window if too long; extend if too short, at random or, when
    the route set's ``direct`` matrix is given, by demand gain."""
    route = cut_to_max(route, c, rng)
    if len(route) < c.min_len:
        if direct is None:
            route = extend_randomly(route, net, c.min_len, rng)
        else:
            route = extend_guided(route, net, c.min_len, rng, c, direct)
    return route


def demand_guided_route(net: TransitNetwork, c: RouteConstraints, rng: random.Random,
                        weights: np.ndarray | None = None, direct: np.ndarray | None = None,
                        cum: np.ndarray | None = None) -> Route:
    """Shortest path between an OD pair drawn proportionally to (weighted) demand,
    padded by :func:`fit_length` (demand-guided if ``direct`` is given)."""
    o, d = net.sample_od_pair(rng, weights, cum)
    return fit_length(net.shortest_path(o, d), net, c, rng, direct)


def remove_cycles(route: Route) -> Route:
    """Turn a walk into a simple path by cutting every loop."""
    out: Route = []
    pos: dict[int, int] = {}
    for v in route:
        if v in pos:
            cut = pos[v]
            for w in out[cut + 1:]:
                del pos[w]
            out = out[:cut + 1]
        else:
            pos[v] = len(out)
            out.append(v)
    return out


def make_contiguous(route: Route, net: TransitNetwork) -> Route:
    """Splice shortest paths between consecutive stops that are not adjacent."""
    if not route:
        return route
    out = [route[0]]
    for v in route[1:]:
        if v == out[-1]:
            continue
        if v in net.adj[out[-1]]:
            out.append(v)
        else:
            out.extend(net.shortest_path(out[-1], v)[1:])
    return out


def is_simple(route: Route) -> bool:
    return len(set(route)) == len(route)


# ======================================================================
# Route-set helpers
# ======================================================================
def covered_nodes(routes: RouteSet) -> set[int]:
    return set().union(*map(set, routes)) if routes else set()


def route_components(routes: RouteSet) -> list[list[int]]:
    """Group route indices into connected components (routes sharing a stop)."""
    parent = list(range(len(routes)))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    first_route_at: dict[int, int] = {}
    for i, r in enumerate(routes):
        for s in r:
            if s in first_route_at:
                parent[find(i)] = find(first_route_at[s])
            else:
                first_route_at[s] = i
    comps: dict[int, list[int]] = {}
    for i in range(len(routes)):
        comps.setdefault(find(i), []).append(i)
    return list(comps.values())


def direct_demand(route: Route, net: TransitNetwork) -> float:
    """Demand that can travel between two stops of ``route`` without transferring."""
    return float(net.demand[np.ix_(route, route)].sum())


# ======================================================================
# Repair
# ======================================================================
def _extend_towards(routes: RouteSet, targets: set[int], net: TransitNetwork,
                    c: RouteConstraints, candidates: list[int]) -> bool:
    """Extend, by the cheapest feasible path, a terminal of one of the routes in
    ``candidates`` so that it reaches a node in ``targets``.

    The unrestricted street distance from a terminal to the targets is a lower
    bound on its path (which must avoid the route's own stops), so terminals are
    tried in order of that bound and the search stops once no remaining terminal
    can beat the best path found.  Ties go to the earliest (route, end), as in a
    plain scan of all terminals."""
    cands = [(i, end) for i in candidates if len(routes[i]) < c.max_len for end in (0, -1)]
    if not cands:
        return False
    bound = net.dist[np.ix_([routes[i][end] for i, end in cands], sorted(targets))].min(axis=1)
    best = None
    for k in sorted(range(len(cands)), key=lambda k: (bound[k], k)):
        if best is not None and bound[k] > best[0] + 1e-9:
            break
        i, end = cands[k]
        r = routes[i]
        path = net.path_to_targets(r[end], targets, forbidden=set(r) - {r[end]})
        if path is None or len(r) + len(path) - 1 > c.max_len:
            continue
        cost = sum(net.adj[a][b] for a, b in zip(path, path[1:]))
        if best is None or (cost, k) < (best[0], best[1]):
            best = (cost, k, path)
    if best is None:
        return False
    _, k, path = best
    i, end = cands[k]
    routes[i] = path[::-1][:-1] + routes[i] if end == 0 else routes[i] + path[1:]
    return True


def _insert_between(routes: RouteSet, u: int, net: TransitNetwork, c: RouteConstraints) -> bool:
    """Insert ``u`` between two consecutive stops a, b of a route if a-u-b exists."""
    best = None
    for i, r in enumerate(routes):
        if len(r) >= c.max_len:
            continue
        for k in range(len(r) - 1):
            a, b = r[k], r[k + 1]
            if a in net.adj[u] and b in net.adj[u]:
                extra = net.adj[a][u] + net.adj[u][b] - net.adj[a][b]
                if best is None or extra < best[0]:
                    best = (extra, i, k)
    if best is None:
        return False
    _, i, k = best
    routes[i].insert(k + 1, u)
    return True


def repair(routes: RouteSet, net: TransitNetwork, c: RouteConstraints, rng: random.Random) -> RouteSet:
    routes = [remove_cycles(make_contiguous(list(r), net)) for r in routes if r]
    if c.guided:
        # Cut first, so that the gains of short routes see the final other routes.
        routes = [cut_to_max(r, c, rng) for r in routes]
        direct = direct_pairs(routes, net.n)
        for k, r in enumerate(routes):
            if len(r) < c.min_len:
                routes[k] = extend_guided(r, net, c.min_len, rng, c, direct)
                mark_direct(direct, routes[k])
    else:
        routes = [fit_length(r, net, c, rng) for r in routes]

    # 1. Exactly n_routes distinct routes.
    seen: set[tuple[int, ...]] = set()
    unique: RouteSet = []
    for r in routes:
        key = canonical_route(r)
        if key not in seen and len(r) >= 2:
            seen.add(key)
            unique.append(r)
    routes = unique[:c.n_routes]
    tries = 0
    while len(routes) < c.n_routes and tries < 50 * c.n_routes:
        tries += 1
        cov = covered_nodes(routes)
        start = rng.choice(sorted(cov)) if cov and rng.random() < 0.7 else None
        r = random_route(net, c, rng, start)
        key = canonical_route(r)
        if key not in seen and len(r) >= max(2, c.min_len):
            seen.add(key)
            routes.append(r)

    # 2. Every node covered.
    uncovered = list(set(range(net.n)) - covered_nodes(routes))
    rng.shuffle(uncovered)
    for u in uncovered:
        if u in covered_nodes(routes):
            continue  # picked up while covering an earlier node
        if not _insert_between(routes, u, net, c):
            _extend_towards(routes, {u}, net, c, list(range(len(routes))))

    # 3. Route set connected (otherwise some demand cannot be served).
    for _ in range(len(routes)):
        comps = route_components(routes)
        if len(comps) <= 1:
            break
        comps.sort(key=len)
        small = comps[0]
        others = covered_nodes([routes[i] for comp in comps[1:] for i in comp])
        if not _extend_towards(routes, others, net, c, small):
            # Try from the other side: reach the small component from outside.
            own = covered_nodes([routes[i] for i in small])
            outside = [i for comp in comps[1:] for i in comp]
            if not _extend_towards(routes, own, net, c, outside):
                break
    return routes


# ======================================================================
# Initialisation
# ======================================================================
def initial_route_set(net: TransitNetwork, c: RouteConstraints, rng: random.Random,
                      guided_prob: float = 0.5) -> RouteSet:
    routes: RouteSet = []
    seen: set[tuple[int, ...]] = set()
    # Demand mode: pad short routes by demand gain; with restrict_init, draw only
    # OD pairs whose shortest path already has a valid length (all pairs if
    # those carry no demand).
    direct = np.zeros((net.n, net.n), dtype=bool) if c.guided else None
    cum = net.od_cum_by_length(c.min_len, c.max_len) if c.guided and c.restrict_init else None
    for _ in range(50 * c.n_routes):
        if len(routes) == c.n_routes:
            break
        if rng.random() < guided_prob:
            r = demand_guided_route(net, c, rng, direct=direct, cum=cum)
        else:
            cov = covered_nodes(routes)
            # Start from a covered node to keep the set connected, but prefer
            # starting next to an uncovered one to spread coverage.
            frontier = [s for s in cov if any(v not in cov for v in net.adj[s])]
            start = rng.choice(frontier or sorted(cov)) if cov else None
            r = random_route(net, c, rng, start)
        key = canonical_route(r)
        if key not in seen and len(r) >= c.min_len:
            seen.add(key)
            routes.append(r)
            if direct is not None:
                mark_direct(direct, r)
    return repair(routes, net, c, rng)


# ======================================================================
# Crossover
# ======================================================================
def crossover(pa: RouteSet, pb: RouteSet, c: RouteConstraints, rng: random.Random) -> tuple[RouteSet, RouteSet]:
    """Mumford (2013) route-set crossover; returns two children."""

    # (route, canonical key, stop set) per parent route, computed once.
    info = {id(p): [(r, canonical_route(r), set(r)) for r in p] for p in (pa, pb)}

    def build(first: RouteSet, second: RouteSet) -> RouteSet:
        parents = (info[id(first)], info[id(second)])
        child = [list(rng.choice(first))]
        keys = {canonical_route(child[0])}
        cov = set(child[0])
        turn = 1
        while len(child) < c.n_routes:
            pool = [x for x in parents[turn] if x[1] not in keys]
            if not pool:
                pool = [x for x in parents[1 - turn] if x[1] not in keys]
                if not pool:
                    break  # repair fills the remaining routes
            connected = [x for x in pool if not x[2].isdisjoint(cov)]
            pool = connected or pool
            scores = [len(s - cov) / len(r) for r, _, s in pool]
            best = max(scores)
            r, key, _ = rng.choice([x for x, s in zip(pool, scores) if s == best])
            child.append(list(r))
            keys.add(key)
            cov.update(r)
            turn = 1 - turn
        return child

    return build(pa, pb), build(pb, pa)


# ======================================================================
# Mutation operators (each works in place on a copy and returns it)
# ======================================================================
def mut_grow_shrink(routes: RouteSet, net: TransitNetwork, c: RouteConstraints, rng: random.Random) -> RouteSet:
    """Add (or delete) between 1 and n_routes/2 terminal stops over random routes.
    Added stops are random, or chosen by demand gain in demand mode."""
    grow = rng.random() < 0.5
    direct = direct_pairs(routes, net.n) if grow and c.guided else None
    for _ in range(rng.randint(1, max(1, c.n_routes // 2))):
        order = list(range(len(routes)))
        rng.shuffle(order)
        for i in order:
            r = routes[i]
            ends = [0, -1]
            rng.shuffle(ends)
            if grow and len(r) < c.max_len:
                options = [(e, v) for e in ends for v in net.adj[r[e]] if v not in r]
                if options:
                    if direct is None:
                        e, v = rng.choice(options)
                    else:
                        e, v = pick_extension(r, options, net, direct, c, rng)
                        direct[v, r] = direct[r, v] = True
                    if e == 0:
                        r.insert(0, v)
                    else:
                        r.append(v)
                    break
            elif not grow and len(r) > c.min_len:
                r.pop(ends[0])
                break
    return routes


def mut_reroute(routes: RouteSet, net: TransitNetwork, c: RouteConstraints, rng: random.Random) -> RouteSet:
    """Replace the segment between two stops of a route with either the shortest
    path (intensification: shorter, faster route) or a random detour through
    different nodes (exploration)."""
    candidates = [i for i, r in enumerate(routes) if len(r) >= 3]
    if not candidates:
        return routes
    for _ in range(5):  # some segments have no alternative within the length bound
        i = rng.choice(candidates)
        r = routes[i]
        a = rng.randrange(0, len(r) - 2)
        b = rng.randrange(a + 2, len(r))
        outside = set(r[:a]) | set(r[b + 1:])
        seg = None
        if rng.random() < 0.5:
            seg = net.path_to_targets(r[a], {r[b]}, forbidden=outside)
            if seg == r[a:b + 1]:
                seg = None  # already the shortest path: take a detour instead
        if seg is None:
            seg = net.path_to_targets(r[a], {r[b]}, forbidden=outside | set(r[a + 1:b]),
                                      rng=rng, noise=1.0)
        if seg is not None:
            new = r[:a] + seg + r[b + 1:]
            if c.min_len <= len(new) <= c.max_len and is_simple(new):
                routes[i] = new
                break
    return routes


def mut_replace_route(routes: RouteSet, net: TransitNetwork, c: RouteConstraints, rng: random.Random) -> RouteSet:
    """Drop a low-value route and add a route serving unmet direct demand.

    The dropped route is, with probability 0.5, the one with the least direct
    demand per minute of route time, otherwise a random one.  The new route is the
    shortest path of an OD pair drawn proportionally to the demand that currently
    needs at least one transfer (padded by demand gain in demand mode).
    """
    if rng.random() < 0.5:
        value = [direct_demand(r, net) / max(net.route_time(r), 1e-9) for r in routes]
        drop = int(np.argmin(value))
    else:
        drop = rng.randrange(len(routes))
    kept = [r for k, r in enumerate(routes) if k != drop]

    direct = direct_pairs(kept, net.n)
    weights = np.where(direct, 0.0, net.sym_demand)
    keys = {canonical_route(r) for r in kept}
    for _ in range(10):
        new = demand_guided_route(net, c, rng, weights, direct if c.guided else None)
        if canonical_route(new) not in keys:
            routes[drop] = new
            break
    return routes


def mut_exchange_tails(routes: RouteSet, net: TransitNetwork, c: RouteConstraints, rng: random.Random) -> RouteSet:
    """Two routes crossing at stop v swap their tails beyond v (a 1-point
    crossover between routes of the same individual)."""
    pairs = []
    for i in range(len(routes)):
        si = set(routes[i])
        for j in range(i + 1, len(routes)):
            for v in si.intersection(routes[j]):
                pairs.append((i, j, v))
    rng.shuffle(pairs)
    for i, j, v in pairs[:10]:
        r1 = routes[i]
        r2 = routes[j] if rng.random() < 0.5 else routes[j][::-1]
        p, q = r1.index(v), r2.index(v)
        n1, n2 = r1[:p] + r2[q:], r2[:q] + r1[p:]
        if (all(c.min_len <= len(x) <= c.max_len and is_simple(x) for x in (n1, n2))
                and canonical_route(n1) != canonical_route(n2)
                and {canonical_route(n1), canonical_route(n2)} != {canonical_route(r1), canonical_route(r2)}):
            routes[i], routes[j] = n1, n2
            break
    return routes


MUTATIONS = {
    "grow_shrink": mut_grow_shrink,
    "reroute": mut_reroute,
    "replace_route": mut_replace_route,
    "exchange_tails": mut_exchange_tails,
}


def mutate(routes: RouteSet, net: TransitNetwork, c: RouteConstraints, rng: random.Random,
           weights: dict[str, float] | None = None) -> RouteSet:
    names = list(MUTATIONS)
    w = [(weights or {}).get(n, 1.0) for n in names]
    op = MUTATIONS[rng.choices(names, weights=w)[0]]
    return op([list(r) for r in routes], net, c, rng)
