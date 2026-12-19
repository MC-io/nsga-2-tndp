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
time plus the transfer penalty per transfer, from the passenger assignment):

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
opportunity at the median trip time counts half (a city passes its own value).

Walking (a network with access/egress times, see TransitNetwork): a round trip from z
to k walks z -> stop (a_out), stop -> k, k -> stop and stop -> z (a_in); each walk counts
half, so with the walk term w = (a_out + a_in) / 2 of each end

    A_z = sum_{k != z} O_k exp(-beta (w_z + tau_zk + w_k))
        = exp(-beta w_z) * A''_z,   A''_z = sum_{k != z} O_k exp(-beta (tau_zk + w_k)).

With flat walks (a_out = a_in) this is tau plus the walk at both ends, as in ATT.

Units (``EquitySpec.unit_zone``): the measures are computed over zones, or over census
blocks inside the zones (``Blocks``).  Block b of zone z has its own walk term w_b and
A_b = exp(-beta w_b) * A''_z, so the transit part A''_z is computed once per zone and
the per-block factors exp(-beta w_b) once per instance.  Blocks with the same zone and
walk term are merged (identical A_b, populations summed; every measure is unchanged).
Per-zone contributions are the sums over the zone's blocks.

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


LEVELS = ("zone", "block")


@dataclass
class Blocks:
    """Census blocks of a city: zone, population and walk term w_b (minutes) per block."""
    zone: np.ndarray
    population: np.ndarray
    walk: np.ndarray


@dataclass
class EquitySpec:
    """Instance data of the equity objective; picklable for the worker processes."""
    beta: float
    population: np.ndarray          # p_u of every unit (zone, or block with unit_zone)
    opportunities: np.ndarray       # O_k
    abar_ref: float | None = None   # Abar of R_ref with this beta; None disables the guard
    guard: float = 0.9
    measure: str = "worst20"        # a key of MEASURES
    worst_q: float = WORST_SHARE    # population share of the worst20 objective
    level: str = "zone"             # a key of LEVELS
    unit_zone: np.ndarray | None = None           # zone of every unit; None = the units are the zones
    unit_factor: np.ndarray | None = None         # exp(-beta w_u); None = no walking (and zone units)
    dest_opportunities: np.ndarray | None = None  # O_k exp(-beta w_k), set with unit_factor

    @property
    def maximise(self) -> bool:
        return MEASURES[self.measure]

    def zone_sums(self, values: np.ndarray) -> np.ndarray:
        """Per-unit values summed per zone (unchanged at zone level)."""
        if self.unit_zone is None:
            return values
        return np.bincount(self.unit_zone, values, minlength=len(self.opportunities))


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


def unit_accessibility(time: np.ndarray, spec: EquitySpec) -> np.ndarray:
    """A_u of every unit of ``spec`` from the assignment's times (without walking)."""
    if spec.unit_factor is None:
        return accessibility(time, spec.opportunities, spec.beta)
    acc = accessibility(time, spec.dest_opportunities, spec.beta)       # A''_z
    if spec.unit_zone is not None:
        acc = acc[spec.unit_zone]
    return spec.unit_factor * acc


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


def mean_accessibility(routes, net, spec: EquitySpec, transfer_penalty: float) -> float:
    """Abar of ``routes`` under ``spec``."""
    from .evaluation import assign_passengers
    time, _ = assign_passengers(routes, net, transfer_penalty)
    return theil(unit_accessibility(time, spec), spec.population)[2]


def zone_walk(net) -> np.ndarray | None:
    """Walk term w_z = (access + egress) / 2 of every zone; None without walking times."""
    if getattr(net, "access", None) is None:
        return None
    return (net.access + net.egress) / 2.0


def make_spec(net, beta: float | None = None, guard: float = 0.9, ref_routes=None,
              transfer_penalty: float = 5.0, measure: str = "worst20",
              worst_q: float = WORST_SHARE, population: np.ndarray | None = None,
              blocks: Blocks | None = None) -> EquitySpec:
    """Equity data for ``net``.  Abar_ref is recomputed from ``ref_routes`` with the
    given beta, so the guard stays consistent when beta is overridden.  ``worst_q`` is
    the population share of the worst20 objective (ignored by the other measures).
    ``population`` replaces the outgoing-demand proxy p_z (e.g. census population).
    With ``blocks`` the units are census blocks (their own population and walk terms);
    the zones' walk terms come from the network's access/egress times."""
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
    spec = EquitySpec(beta=beta, population=p, opportunities=opp, guard=guard, measure=measure, worst_q=worst_q)
    walk = zone_walk(net)
    if walk is not None:
        spec.unit_factor = np.exp(-beta * walk)
        spec.dest_opportunities = opp * spec.unit_factor
    if blocks is not None:
        zone, bpop, bwalk = (np.asarray(x) for x in (blocks.zone, blocks.population, blocks.walk))
        if not zone.shape == bpop.shape == bwalk.shape or zone.ndim != 1:
            raise ValueError("blocks need one zone, population and walk term each")
        if len(zone) and ((zone < 0).any() or (zone >= net.n).any()):
            raise ValueError(f"block zones must be in 0..{net.n - 1}")
        if (bpop < 0).any() or bpop.sum() <= 0 or (bwalk < 0).any() or not np.isfinite(bwalk).all():
            raise ValueError("block populations must be >= 0 with a positive sum, walks finite and >= 0")
        keep = bpop > 0
        units, inverse = np.unique(np.column_stack((zone[keep], bwalk[keep])), axis=0, return_inverse=True)
        spec.level = "block"
        spec.unit_zone = units[:, 0].astype(np.intp)
        spec.population = np.bincount(inverse.ravel(), bpop[keep].astype(float), minlength=len(units))
        spec.unit_factor = np.exp(-beta * units[:, 1])
        if spec.dest_opportunities is None:
            spec.dest_opportunities = opp
    if guard > 0:
        spec.abar_ref = mean_accessibility(ref_routes, net, spec, transfer_penalty)
    return spec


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
