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

import math
import random
import time
from dataclasses import dataclass, field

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
    mutation_weights: dict[str, float] = field(default_factory=dict)
    verbose: bool = True
    log_every: int = 10


@dataclass
class Individual:
    routes: RouteSet
    ev: Evaluation | None = None
    rank: int = 0
    crowding: float = 0.0

    @property
    def objectives(self) -> tuple[float, float]:
        return self.ev.objectives

    @property
    def violation(self) -> float:
        return self.ev.violation

    @property
    def feasible(self) -> bool:
        return self.ev.violation <= EPS

    @property
    def key(self):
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


class NSGA2:
    def __init__(self, net: TransitNetwork, cfg: NSGA2Config):
        if cfg.min_route_len < 2 or cfg.max_route_len < cfg.min_route_len:
            raise ValueError("need 2 <= min_route_len <= max_route_len")
        self.net = net
        self.cfg = cfg
        self.rng = random.Random(cfg.seed)
        self.cons = RouteConstraints(cfg.n_routes, cfg.min_route_len, cfg.max_route_len)
        self._cache: dict = {}
        self.history: list[dict] = []
        self.hv_ref: tuple[float, float] | None = None

    # ------------------------------------------------------------ evaluation
    def _evaluate(self, ind: Individual) -> Individual:
        key = ind.key
        ev = self._cache.get(key)
        if ev is None:
            ev = evaluate(ind.routes, self.net, self.cons.min_len, self.cons.max_len,
                          self.cfg.transfer_penalty)
            self._cache[key] = ev
        ind.ev = ev
        return ind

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
                children.append(self._evaluate(Individual(child)))
        return children[:cfg.pop_size]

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
            self.hv_ref = (1.1 * max(i.objectives[0] for i in feas),
                           1.1 * max(i.objectives[1] for i in feas))
        rec = {
            "generation": gen,
            "feasible": len(feas),
            "front_size": len(front),
            "best_att": min((i.objectives[0] for i in front), default=math.nan),
            "best_trt": min((i.objectives[1] for i in front), default=math.nan),
            "hypervolume": hypervolume_2d([i.objectives for i in front], self.hv_ref) if self.hv_ref else math.nan,
            "evaluations": len(self._cache),
            "seconds": time.perf_counter() - t0,
        }
        self.history.append(rec)
        if self.cfg.verbose and (gen % self.cfg.log_every == 0 or gen == self.cfg.generations):
            print(f"gen {gen:4d} | feasible {rec['feasible']:4d} | front {rec['front_size']:3d} | "
                  f"best ATT {rec['best_att']:8.3f} | best TRT {rec['best_trt']:8.1f} | "
                  f"HV {rec['hypervolume']:12.2f} | {rec['seconds']:7.1f}s")

    # ------------------------------------------------------------------ run
    def run(self) -> tuple[list[Individual], list[Individual]]:
        """Return (final population, feasible Pareto front sorted by ATT)."""
        t0 = time.perf_counter()
        pop = [self._evaluate(Individual(initial_route_set(self.net, self.cons, self.rng,
                                                           self.cfg.guided_init_prob)))
               for _ in range(self.cfg.pop_size)]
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
