"""NSGA-II (Deb et al., 2002) applied to the transit network design problem.

Generic NSGA-II machinery (fast non-dominated sorting, crowding distance,
crowded-comparison tournament, elitist (mu + lambda) survival) with Deb's
constrained-domination rule:

* a feasible solution dominates any infeasible one,
* between two infeasible solutions, the smaller violation dominates,
* between two feasible solutions, ordinary Pareto dominance applies.

The problem-specific parts (initialisation, crossover, mutation, repair and
evaluation) live in :mod:`tndp.operators` and :mod:`tndp.evaluation`.
"""

from __future__ import annotations

import itertools
import math
import multiprocessing as mp
import os
import random
import time
from dataclasses import dataclass, field
from functools import cached_property

from .equity import EquitySpec
from .evaluation import Evaluation, canonical_route, evaluate
from .network import TransitNetwork
from .operators import RouteConstraints, RouteSet, crossover, initial_route_set, mutate, repair

EPS = 1e-9


@dataclass
class NSGA2Config:
    # --- standard NSGA-II parameters
    pop_size: int = 100
    generations: int = 200
    crossover_prob: float = 0.9
    mutation_prob: float = 0.9          # probability that an offspring is mutated
    seed: int | None = None
    # --- TNDP parameters
    n_routes: int = 6
    min_route_len: int = 2              # stops per route
    max_route_len: int = 8
    transfer_penalty: float = 5.0       # minutes added per transfer
    guided_init_prob: float = 0.5       # share of demand-guided routes at init
    operators: str = "random"           # stop selection when routes grow: "random" or "demand"
    p_random: float = 0.2               # demand mode: share of uniform (unguided) stop picks
    restrict_init: bool = False         # demand mode: init only from OD pairs with valid-length paths
    mutation_weights: dict[str, float] = field(default_factory=dict)
    equity: EquitySpec | None = None    # set -> third objective f3 (equity) and the accessibility guard
    workers: int = 1                    # processes evaluating offspring; 0 = all CPU cores
    cache_limit: int = 0                # max cached evaluations, 0 = unbounded (results do not change)
    verbose: bool = True
    log_every: int = 10


@dataclass
class Individual:
    routes: RouteSet
    ev: Evaluation | None = None
    rank: int = 0
    crowding: float = 0.0

    @property
    def objectives(self) -> tuple[float, ...]:
        return self.ev.objectives

    @property
    def violation(self) -> float:
        return self.ev.violation

    @property
    def feasible(self) -> bool:
        return self.ev.violation <= EPS

    @cached_property
    def key(self):
        """Order-independent identity of the route set (routes are never mutated
        in place once wrapped in an Individual)."""
        return tuple(sorted(canonical_route(r) for r in self.routes))


def constrained_dominates(a: Individual, b: Individual) -> bool:
    if a.feasible and not b.feasible:
        return True
    if not a.feasible and not b.feasible:
        return a.violation < b.violation - EPS
    if not a.feasible:
        return False
    fa, fb = a.objectives, b.objectives
    return all(x <= y for x, y in zip(fa, fb)) and any(x < y for x, y in zip(fa, fb))


def fast_non_dominated_sort(pop: list[Individual]) -> list[list[Individual]]:
    n = len(pop)
    dominated_by = [[] for _ in range(n)]   # S_p: solutions p dominates
    dom_count = [0] * n                     # n_p: how many dominate p
    fronts: list[list[int]] = [[]]
    for p in range(n):
        for q in range(p + 1, n):
            if constrained_dominates(pop[p], pop[q]):
                dominated_by[p].append(q)
                dom_count[q] += 1
            elif constrained_dominates(pop[q], pop[p]):
                dominated_by[q].append(p)
                dom_count[p] += 1
    for p in range(n):
        if dom_count[p] == 0:
            pop[p].rank = 0
            fronts[0].append(p)
    i = 0
    while fronts[i]:
        nxt = []
        for p in fronts[i]:
            for q in dominated_by[p]:
                dom_count[q] -= 1
                if dom_count[q] == 0:
                    pop[q].rank = i + 1
                    nxt.append(q)
        i += 1
        fronts.append(nxt)
    return [[pop[i] for i in f] for f in fronts if f]


def assign_crowding_distance(front: list[Individual]) -> None:
    for ind in front:
        ind.crowding = 0.0
    if len(front) <= 2:
        for ind in front:
            ind.crowding = math.inf
        return
    n_obj = len(front[0].objectives)
    for m in range(n_obj):
        front.sort(key=lambda ind: ind.objectives[m])
        lo, hi = front[0].objectives[m], front[-1].objectives[m]
        front[0].crowding = front[-1].crowding = math.inf
        if hi - lo <= EPS or not math.isfinite(hi - lo):
            continue
        for k in range(1, len(front) - 1):
            front[k].crowding += (front[k + 1].objectives[m] - front[k - 1].objectives[m]) / (hi - lo)


def crowded_better(a: Individual, b: Individual) -> bool:
    return a.rank < b.rank or (a.rank == b.rank and a.crowding > b.crowding)


def hypervolume_2d(points: list[tuple[float, float]], ref: tuple[float, float]) -> float:
    pts = sorted(p for p in points if p[0] < ref[0] and p[1] < ref[1])
    hv, prev_y = 0.0, ref[1]
    for x, y in pts:
        if y < prev_y:
            hv += (ref[0] - x) * (prev_y - y)
            prev_y = y
    return hv


def hypervolume_3d(points: list[tuple[float, float, float]], ref: tuple[float, float, float]) -> float:
    """Exact 3-D hypervolume (minimisation) by slicing along the third objective:
    between consecutive third-objective values the dominated region is the 2-D
    hypervolume of the points seen so far.  O(n^2 log n), plenty for fronts of a
    few hundred points."""
    pts = sorted((p for p in points if all(x < r for x, r in zip(p, ref))), key=lambda p: p[2])
    hv = 0.0
    for k, p in enumerate(pts):
        z_next = pts[k + 1][2] if k + 1 < len(pts) else ref[2]
        if z_next > p[2]:
            hv += hypervolume_2d([q[:2] for q in pts[:k + 1]], ref[:2]) * (z_next - p[2])
    return hv


def hypervolume(points: list[tuple[float, ...]], ref: tuple[float, ...]) -> float:
    return hypervolume_2d(points, ref) if len(ref) == 2 else hypervolume_3d(points, ref)


def normalise(points, ideal, ref) -> list[tuple[float, ...]]:
    """Map each objective linearly so that ``ideal`` -> 0 and ``ref`` -> 1 (the
    reference point becomes (1, ..., 1) and HV the dominated share of that box)."""
    return [tuple((x - lo) / (hi - lo) for x, lo, hi in zip(p, ideal, ref)) for p in points]


# Worker processes receive the instance once (via the pool initializer) instead
# of with every task.
_worker_args: tuple | None = None


def _init_worker(net: TransitNetwork, min_len: int, max_len: int, penalty: float,
                 equity: EquitySpec | None = None) -> None:
    global _worker_args
    _worker_args = (net, min_len, max_len, penalty, equity)


def _evaluate_in_worker(routes: RouteSet) -> Evaluation:
    return evaluate(routes, *_worker_args)


class NSGA2:
    def __init__(self, net: TransitNetwork, cfg: NSGA2Config):
        if cfg.min_route_len < 2 or cfg.max_route_len < cfg.min_route_len:
            raise ValueError("need 2 <= min_route_len <= max_route_len")
        if cfg.operators not in ("random", "demand"):
            raise ValueError(f"operators must be 'random' or 'demand', not {cfg.operators!r}")
        if not 0.0 <= cfg.p_random <= 1.0:
            raise ValueError("p_random must be between 0 and 1")
        # Every node must be covered and the routes must be connected, so they
        # share at least n_routes - 1 stops: k routes reach at most k*max - (k-1) nodes.
        reach = cfg.n_routes * cfg.max_route_len - (cfg.n_routes - 1)
        if reach < net.n:
            raise ValueError(
                f"{cfg.n_routes} connected routes of at most {cfg.max_route_len} stops can serve at most "
                f"{reach} nodes, but the network has {net.n}; no feasible route set exists. "
                f"Use more routes or a larger max length.")
        self.net = net
        self.cfg = cfg
        self.rng = random.Random(cfg.seed)
        self.cons = RouteConstraints(cfg.n_routes, cfg.min_route_len, cfg.max_route_len,
                                     cfg.operators, cfg.p_random, cfg.restrict_init)
        self._cache: dict = {}
        self._evaluated = 0                 # evaluations run (= len(_cache) without a cache limit)
        self._pool = None
        self._workers = 1
        self.n_obj = 2 if cfg.equity is None else 3
        self.history: list[dict] = []
        self.hv_ref: tuple[float, ...] | None = None

    # ------------------------------------------------------------ evaluation
    def _evaluate_all(self, inds: list[Individual]) -> list[Individual]:
        """Evaluate a batch, skipping route sets already seen.  Evaluation is
        deterministic, so results do not depend on the number of workers.  With
        ``cache_limit`` the oldest half of the cache is dropped once it is exceeded; a
        dropped route set that comes back is evaluated again to the same result, so
        only time is spent (a long Arequipa run would otherwise cache gigabytes)."""
        todo: dict = {}
        for ind in inds:
            if ind.key not in self._cache:
                todo.setdefault(ind.key, ind.routes)
        if todo:
            keys, route_sets = list(todo), list(todo.values())
            if self._pool is not None:
                chunk = max(1, len(route_sets) // (4 * self._workers))
                evs = self._pool.map(_evaluate_in_worker, route_sets, chunksize=chunk)
            else:
                evs = [evaluate(r, self.net, self.cons.min_len, self.cons.max_len, self.cfg.transfer_penalty,
                                self.cfg.equity) for r in route_sets]
            self._cache.update(zip(keys, evs))
            self._evaluated += len(keys)
        for ind in inds:
            ind.ev = self._cache[ind.key]
        limit = self.cfg.cache_limit
        if limit and len(self._cache) > limit:
            for k in list(itertools.islice(self._cache, len(self._cache) - limit // 2)):
                del self._cache[k]
        return inds

    # ------------------------------------------------------------- selection
    def _tournament(self, pop: list[Individual]) -> Individual:
        a, b = self.rng.sample(pop, 2)
        if crowded_better(a, b):
            return a
        if crowded_better(b, a):
            return b
        return a if self.rng.random() < 0.5 else b

    def _make_offspring(self, pop: list[Individual]) -> list[Individual]:
        cfg, rng = self.cfg, self.rng
        children: list[Individual] = []
        while len(children) < cfg.pop_size:
            p1, p2 = self._tournament(pop), self._tournament(pop)
            if rng.random() < cfg.crossover_prob:
                c1, c2 = crossover(p1.routes, p2.routes, self.cons, rng)
            else:
                c1, c2 = [list(r) for r in p1.routes], [list(r) for r in p2.routes]
            for child in (c1, c2):
                if rng.random() < cfg.mutation_prob:
                    child = mutate(child, self.net, self.cons, rng, cfg.mutation_weights)
                child = repair(child, self.net, self.cons, rng)
                children.append(Individual(child))
        return self._evaluate_all(children[:cfg.pop_size])

    def _survivors(self, combined: list[Individual]) -> list[Individual]:
        """Elitist (mu + lambda) survival.  Duplicated route sets are pushed to the
        back so they only survive if there are not enough distinct solutions."""
        unique, dups, seen = [], [], set()
        for ind in combined:
            (dups if ind.key in seen else unique).append(ind)
            seen.add(ind.key)
        new_pop: list[Individual] = []
        for group in (unique, dups):
            if len(new_pop) >= self.cfg.pop_size or not group:
                continue
            for front in fast_non_dominated_sort(group):
                assign_crowding_distance(front)
                room = self.cfg.pop_size - len(new_pop)
                if len(front) <= room:
                    new_pop.extend(front)
                else:
                    front.sort(key=lambda ind: ind.crowding, reverse=True)
                    new_pop.extend(front[:room])
                    break
        # Ranks/crowding consistent with the new population for the tournament.
        for front in fast_non_dominated_sort(new_pop):
            assign_crowding_distance(front)
        return new_pop

    # -------------------------------------------------------------- logging
    def _log(self, gen: int, pop: list[Individual], t0: float) -> None:
        front = [i for i in pop if i.rank == 0 and i.feasible]
        feas = [i for i in pop if i.feasible]
        if self.hv_ref is None and feas:
            worst = [max(i.objectives[m] for i in feas) for m in range(self.n_obj)]
            # -f3_log is negative: 1.1 x worst would lie inside the front
            self.hv_ref = tuple(1.1 * w if w >= 0 else 0.9 * w for w in worst)
        rec = {
            "generation": gen,
            "feasible": len(feas),
            "front_size": len(front),
            "best_att": min((i.objectives[0] for i in front), default=math.nan),
            "best_trt": min((i.objectives[1] for i in front), default=math.nan),
        }
        if self.n_obj == 3:
            best = min((i.objectives[2] for i in front), default=math.nan)
            rec["best_equity"] = -best if self.cfg.equity.maximise else best      # natural sense
        rec.update({
            "hypervolume": hypervolume([i.objectives for i in front], self.hv_ref) if self.hv_ref else math.nan,
            "evaluations": self._evaluated,
            "seconds": time.perf_counter() - t0,
        })
        self.history.append(rec)
        if self.cfg.verbose and (gen % self.cfg.log_every == 0 or gen == self.cfg.generations):
            print(f"gen {gen:4d} | feasible {rec['feasible']:4d} | front {rec['front_size']:3d} | "
                  f"best ATT {rec['best_att']:8.3f} | best TRT {rec['best_trt']:8.1f} | "
                  + (f"best f3 {rec['best_equity']:.5f} | " if self.n_obj == 3 else "")
                  + f"HV {rec['hypervolume']:12.2f} | {rec['seconds']:7.1f}s")

    # ------------------------------------------------------------------ run
    def run(self) -> tuple[list[Individual], list[Individual]]:
        """Return (final population, feasible Pareto front sorted by ATT)."""
        workers = self.cfg.workers or os.cpu_count() or 1
        if workers <= 1:
            return self._run()
        # On Windows the workers re-import the caller's main module, so scripts
        # using workers > 1 need an ``if __name__ == "__main__":`` guard.
        args = (self.net, self.cons.min_len, self.cons.max_len, self.cfg.transfer_penalty, self.cfg.equity)
        with mp.Pool(workers, initializer=_init_worker, initargs=args) as pool:
            self._pool, self._workers = pool, workers
            try:
                return self._run()
            finally:
                self._pool = None

    def _run(self) -> tuple[list[Individual], list[Individual]]:
        t0 = time.perf_counter()
        pop = self._evaluate_all([Individual(initial_route_set(self.net, self.cons, self.rng,
                                                               self.cfg.guided_init_prob))
                                  for _ in range(self.cfg.pop_size)])
        for front in fast_non_dominated_sort(pop):
            assign_crowding_distance(front)
        self._log(0, pop, t0)

        for gen in range(1, self.cfg.generations + 1):
            offspring = self._make_offspring(pop)
            pop = self._survivors(pop + offspring)
            self._log(gen, pop, t0)

        front, seen = [], set()
        for ind in sorted((i for i in pop if i.rank == 0 and i.feasible), key=lambda i: i.objectives):
            if ind.key not in seen:
                seen.add(ind.key)
                front.append(ind)
        return pop, front
