"""Equity objective f3: inequality of accessibility to opportunities across zones.

Four measures (``EquitySpec.measure``; ``MEASURES`` says which are maximised).
``worst20`` is the default (the adopted equity objective, docs/equity_objective.md
section 9); the other three are options:

* ``theil`` (minimised): the population-weighted Theil T index of A_z, below;
* ``log`` (maximised): f3_log = (1/P) sum_z p_z ln(A_z), the log of Atkinson's
  equally-distributed-equivalent accessibility with inequality aversion 1
  (EDE = exp(f3_log), the population-weighted geometric mean of A_z).  It equals
  ln(Abar) - MLD (mean log deviation, Theil L), so it rewards a higher mean and
  a more equal spread, and raising any populated zone's A_z raises it.  Per-zone
  contributions (p_z/P) ln(A_z) sum to f3_log.  A populated zone with A_z = 0
  (only possible in an infeasible route set) gives -inf.
* ``atk2`` (minimised): f3_atk2 = sum_z p_z / A_z, Atkinson with inequality
  aversion 2 (EDE_2 = P / f3_atk2, the population-weighted harmonic mean of A_z).
  Per-zone contributions p_z / A_z sum to it; raising any populated zone's A_z
  lowers it, and low-access zones weigh most.  A populated zone with A_z = 0 gives +inf.
* ``worst20`` (maximised, default): mean accessibility of the worst-served share q
  of the population (``EquitySpec.worst_q``, default 0.2; see :func:`worst_served`);
  contributions taken_z * A_z / (q P), taken_z the population of z inside the group,
  sum to it.  Raising any A_z never lowers it; only the zones in (or entering) the
  worst group move it.

All four measures, Abar and worst20 (always at q = 0.2, so it stays comparable across
runs) are computed for every solution; the measure only decides which one is the
third objective.

For a route set R, with tau_zk the passenger trip time from z to k (in-vehicle
time plus the transfer penalty per transfer, from the passenger assignment, plus the
walking access time at both ends when the network has access times):

* population of zone z:      p_z = sum_j d_zj   (outgoing demand, a proxy; a city with
                             census data passes its population to make_spec instead)
* opportunities at zone k:   O_k = sum_i d_ik   (attracted demand, a proxy)
* accessibility of zone z:   A_z = sum_{k != z} O_k exp(-beta tau_zk)
* population-weighted mean:  Abar = (1/P) sum_z p_z A_z,  P = sum_z p_z
* f3 = (1/P) sum_z p_z (A_z/Abar) ln(A_z/Abar)     (minimised; f3 >= 0, 0 = equal access)

f3 is the sum of the per-zone contributions c_z = (p_z/P)(A_z/Abar) ln(A_z/Abar);
zones below the mean contribute negatively.  A pair with no transit connection has
tau = inf and contributes nothing to A_z (exp(-inf) = 0); x ln x is taken as 0 at
x = 0.  Zones with p_z = 0 carry no weight.

beta defaults to ln 2 / (demand-weighted median street shortest-path time), so an
opportunity at the median trip time counts half.

Guard against levelling down: a route set must keep Abar >= guard * Abar(R_ref),
R_ref being a reference route set (the best-ATT solution of a 2-objective run).
The relative shortfall is added to the constraint violation.

See docs/equity_objective.md.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

WORST_SHARE = 0.2       # population share of the reported worst-served group
MEASURES = {"theil": False, "log": True, "atk2": False, "worst20": True}    # measure -> maximised?


@dataclass
class EquitySpec:
    """Instance data of the equity objective; picklable for the worker processes."""
    beta: float
    population: np.ndarray          # p_z
    opportunities: np.ndarray       # O_k
    abar_ref: float | None = None   # Abar of R_ref with this beta; None disables the guard
    guard: float = 0.9
    measure: str = "worst20"        # a key of MEASURES
    worst_q: float = WORST_SHARE    # population share of the worst20 objective

    @property
    def maximise(self) -> bool:
        return MEASURES[self.measure]


def median_street_time(net) -> float:
    """Demand-weighted (lower) median of the street shortest-path time over OD pairs
    with demand: the smallest t such that pairs with time <= t carry >= half the demand."""
    mask = net.demand > 0
    t, w = net.dist[mask], net.demand[mask]
    order = np.argsort(t, kind="stable")
    cum = np.cumsum(w[order])
    return float(t[order][np.searchsorted(cum, 0.5 * cum[-1])])


def default_beta(net) -> float:
    return math.log(2.0) / median_street_time(net)


def accessibility(time: np.ndarray, opportunities: np.ndarray, beta: float) -> np.ndarray:
    """A_z = sum_{k != z} O_k exp(-beta tau_zk); unreachable pairs (tau = inf) add 0."""
    w = np.exp(-beta * np.asarray(time, dtype=float))
    np.fill_diagonal(w, 0.0)
    return w @ opportunities


def theil(acc: np.ndarray, population: np.ndarray) -> tuple[float, np.ndarray, float]:
    """Population-weighted Theil index of ``acc``: (f3, per-zone contributions, Abar).
    The contributions sum to f3.  With Abar = 0 (nothing reachable) f3 is 0."""
    P = population.sum()
    abar = float(population @ acc / P)
    if abar <= 0.0:
        return 0.0, np.zeros_like(acc, dtype=float), abar
    x = acc / abar
    xlnx = np.where(x > 0, x * np.log(np.where(x > 0, x, 1.0)), 0.0)
    contrib = population / P * xlnx
    return float(contrib.sum()), contrib, abar


def log_mean(acc: np.ndarray, population: np.ndarray) -> tuple[float, np.ndarray]:
    """f3_log = (1/P) sum_z p_z ln(A_z) and its per-zone contributions (p_z/P) ln(A_z).
    Zones with p_z = 0 contribute 0; a populated zone with A_z = 0 contributes -inf."""
    w = population / population.sum()
    contrib = np.zeros(len(acc), dtype=float)
    pos = w > 0
    with np.errstate(divide="ignore"):
        contrib[pos] = w[pos] * np.log(acc[pos])
    return float(contrib.sum()), contrib


def accessibility_upper_bound(net, opportunities: np.ndarray, beta: float) -> np.ndarray:
    """A_z with street shortest-path times and no transfers: no route set can beat it."""
    return accessibility(net.dist, opportunities, beta)


def atkinson2(acc: np.ndarray, population: np.ndarray) -> tuple[float, np.ndarray]:
    """f3_atk2 = sum_z p_z / A_z and its per-zone contributions p_z / A_z.  Zones with
    p_z = 0 contribute 0; a populated zone with A_z = 0 contributes +inf."""
    contrib = np.zeros(len(acc), dtype=float)
    pos = population > 0
    with np.errstate(divide="ignore"):
        contrib[pos] = population[pos] / acc[pos]
    return float(contrib.sum()), contrib


def worst_served_contrib(acc: np.ndarray, population: np.ndarray,
                         share: float = WORST_SHARE) -> tuple[float, np.ndarray]:
    """Mean accessibility of the worst-served ``share`` of the population, and per-zone
    contributions taken_z * A_z / (share * P) that sum to it."""
    order = np.argsort(acc, kind="stable")
    a, p = acc[order], population[order]
    target = share * population.sum()
    before = np.cumsum(p) - p
    taken = np.clip(target - before, 0.0, p)
    contrib = np.zeros(len(acc), dtype=float)
    contrib[order] = taken * a / target
    return float(taken @ a / target), contrib


def worst_served(acc: np.ndarray, population: np.ndarray, share: float = WORST_SHARE) -> float:
    """Mean accessibility of the worst-served ``share`` of the population: zones sorted
    by A_z, population taken from the bottom up to share * P, the boundary zone partly."""
    return worst_served_contrib(acc, population, share)[0]


def guard_shortfall(abar: float, spec: EquitySpec) -> float:
    """max(0, guard * Abar_ref - Abar) / (guard * Abar_ref); 0 when the guard is off."""
    if spec.abar_ref is None or spec.guard <= 0:
        return 0.0
    floor = spec.guard * spec.abar_ref
    return max(0.0, floor - abar) / floor


# ----------------------------------------------------------- instance setup
def zone_weights(net) -> tuple[np.ndarray, np.ndarray]:
    """(p, O): outgoing and attracted demand of every node."""
    return net.demand.sum(axis=1), net.demand.sum(axis=0)


def mean_accessibility(routes, net, beta: float, transfer_penalty: float,
                       population: np.ndarray | None = None) -> float:
    from .evaluation import passenger_times
    p, opp = zone_weights(net)
    if population is not None:
        p = population
    time, _ = passenger_times(routes, net, transfer_penalty)
    return theil(accessibility(time, opp, beta), p)[2]


def make_spec(net, beta: float | None = None, guard: float = 0.9, ref_routes=None,
              transfer_penalty: float = 5.0, measure: str = "worst20",
              worst_q: float = WORST_SHARE, population: np.ndarray | None = None) -> EquitySpec:
    """Equity data for ``net``.  Abar_ref is recomputed from ``ref_routes`` with the
    given beta, so the guard stays consistent when beta is overridden.  ``worst_q`` is
    the population share of the worst20 objective (ignored by the other measures).
    ``population`` replaces the outgoing-demand proxy p_z (e.g. census population)."""
    if beta is None:
        beta = default_beta(net)
    if beta <= 0 or not math.isfinite(beta):
        raise ValueError(f"beta must be positive, not {beta}")
    if measure not in MEASURES:
        raise ValueError(f"equity measure must be one of {', '.join(MEASURES)}, not {measure!r}")
    if not 0.0 < worst_q <= 1.0:
        raise ValueError(f"worst_q must be in (0, 1], not {worst_q}")
    if guard < 0:
        raise ValueError("guard must be >= 0 (0 disables it)")
    if guard > 0 and ref_routes is None:
        raise ValueError("the accessibility guard needs a reference route set (or guard 0)")
    p, opp = zone_weights(net)
    if population is not None:
        p = np.array(population, dtype=float)
        if p.shape != (net.n,) or (p < 0).any() or p.sum() <= 0:
            raise ValueError(f"population must be {net.n} values >= 0 with a positive sum")
    abar_ref = mean_accessibility(ref_routes, net, beta, transfer_penalty, p) if guard > 0 else None
    return EquitySpec(beta=beta, population=p, opportunities=opp, abar_ref=abar_ref, guard=guard,
                      measure=measure, worst_q=worst_q)


def load_reference(path) -> dict:
    """Read a ``data/<name>_equity_ref.json`` file (see tools/equity_experiment.py ref)."""
    with open(path, encoding="utf-8") as f:
        ref = json.load(f)
    if "routes" not in ref.get("ref_solution", {}):
        raise ValueError(f"{path}: no ref_solution.routes")
    return ref


def default_reference_path(network_path) -> Path:
    """data/mandl_network.csv -> data/mandl_equity_ref.json"""
    p = Path(network_path)
    stem = p.stem[:-len("_network")] if p.stem.endswith("_network") else p.stem
    return p.with_name(f"{stem}_equity_ref.json")
