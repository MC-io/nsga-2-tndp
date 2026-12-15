"""Evaluate today's Arequipa network and time the optimizer on it (docs/arequipa_evaluator.md).

    python tools/arequipa_report.py evaluate [--city arequipa] [--od v1_central] [--out results/arequipa]
    python tools/arequipa_report.py timing [--pop 100] [--gens 20] [--seed 1] [--workers 12]

evaluate: today's network (routes_existing_coarse_final.json) under access none / flat /
tobler: ATT, TRT, d0-d_un, worst20 and the diagnostic equity measures; the zones it does
not serve; the 25 worst-served zones under tobler and how many zones are in the worst 20%
only because of slope.  Census population is p_z, attracted trips are O_k, beta is the
default (ln 2 / demand-weighted median street time), the same for every access mode.

timing: one short NSGA-II run (2 objectives) with the evaluation timed separately, then a
batch of evaluations in a process pool, and an estimate for 400k offspring.
"""

from __future__ import annotations

import argparse
import json
import multiprocessing as mp
import statistics
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import tndp.nsga2 as nsga2_mod  # noqa: E402
from tndp.city import ACCESS_MODES, load_city  # noqa: E402
from tndp.equity import (WORST_SHARE, accessibility, default_beta, make_spec,  # noqa: E402
                         median_street_time, worst_served_contrib)
from tndp.evaluation import canonical_route, evaluate, passenger_times  # noqa: E402
from tndp.network import read_matrix  # noqa: E402
from tndp.nsga2 import NSGA2, NSGA2Config  # noqa: E402

PENALTY = 5.0
N_WORST = 25
BUDGET = 400_000        # offspring of a Mumford3 run (docs/convergence.md)


def worst_group(acc: np.ndarray, pop: np.ndarray, share: float = WORST_SHARE) -> np.ndarray:
    """Zones with population inside the worst-served ``share`` (the boundary zone included),
    taken bottom-up by A_z as in :func:`tndp.equity.worst_served_contrib`."""
    order = np.argsort(acc, kind="stable")
    before = np.cumsum(pop[order]) - pop[order]
    inside = np.zeros(len(acc), dtype=bool)
    inside[order] = (before < share * pop.sum()) & (pop[order] > 0)
    return inside


def evaluate_today(a) -> dict:
    out = {"modes": {}}
    acc_by = {}
    for mode in ACCESS_MODES:
        city = load_city(a.city, a.od, mode)
        net, routes = city.net, city.existing_routes
        spec = make_spec(net, None, 0.0, None, PENALTY, "worst20", population=city.population)
        ev = evaluate(routes, net, city.min_len, city.max_len, PENALTY, spec)
        time_, _ = passenger_times(routes, net, PENALTY)
        acc_by[mode] = accessibility(time_, spec.opportunities, spec.beta)
        keys = [canonical_route(r) for r in routes]
        unique = {k: r for k, r in zip(keys, routes)}
        lengths = [len(r) for r in routes]
        out["modes"][mode] = {
            "ATT": ev.att, "TRT": ev.trt, "TRT_without_duplicates": sum(net.route_time(r) for r in unique.values()),
            "d0": ev.d0, "d1": ev.d1, "d2": ev.d2, "d_un": ev.d_un, "unserved_pct": ev.unserved,
            "worst20": ev.worst20, "theil": ev.theil, "f3_log": ev.f3_log, "atk2": ev.atk2, "Abar": ev.abar,
            "violation": ev.violation, "uncovered_zones": ev.uncovered_nodes,
            "duplicate_routes": len(keys) - len(unique),
            "routes": len(routes), "route_len_min": min(lengths), "route_len_max": max(lengths),
            "route_len_mean": float(np.mean(lengths)),
            "mean_access_per_end": None if net.access is None else float(net.access.mean()),
        }
        # log and atk2 are -inf / inf while populated zones have A_z = 0: also over served zones
        ok = acc_by[mode] > 0
        p_ok = city.population[ok]
        out["modes"][mode]["f3_log_served"] = float(p_ok @ np.log(acc_by[mode][ok]) / p_ok.sum())
        out["modes"][mode]["atk2_served"] = float((p_ok / acc_by[mode][ok]).sum())
        # the benchmark proxy p_z = trips produced, for comparison with census population
        proxy = make_spec(net, None, 0.0, None, PENALTY, "worst20")
        out["modes"][mode]["worst20_trip_proxy"] = worst_served_contrib(acc_by[mode], proxy.population)[0]
    city = load_city(a.city, a.od, "none")
    net, pop = city.net, city.population
    D = net.demand
    raw = read_matrix(city.od_file)
    out["instance"] = {
        "zones": net.n, "links": sum(len(x) for x in net.adj) // 2, "od": city.od, "od_check": city.od_check,
        "trips_in_file": float(raw.sum()), "intrazonal_trips": float(np.trace(raw)), "trips_used": net.total_demand,
        "population": float(pop.sum()), "beta": default_beta(net), "median_street_time": median_street_time(net),
    }
    # Demand-weighted access per trip end (= the ATT increase if all trips were served)
    for mode in ("flat", "tobler"):
        w = city.walk[mode]
        out["instance"][f"access_{mode}_trip_weighted"] = float((D.sum(1) @ w + D.sum(0) @ w) / D.sum())
        out["instance"][f"access_{mode}_pop_weighted"] = float(pop @ w / pop.sum())

    served = set().union(*map(set, city.existing_routes))
    out["unserved_zones"] = [{
        "zone": z, "district": city.district[z], "district_name": city.district_name(z),
        "population": float(pop[z]), "trips_from": float(D[z].sum()), "trips_to": float(D[:, z].sum()),
        "street_degree": len(net.adj[z]), "walk_flat": float(city.walk["flat"][z]),
        "walk_tobler": float(city.walk["tobler"][z]),
    } for z in range(net.n) if z not in served]

    groups = {m: worst_group(acc_by[m], pop) for m in ACCESS_MODES}
    acc_t, acc_f = acc_by["tobler"], acc_by["flat"]
    rank_t = np.argsort(acc_t, kind="stable")
    rank_f = {int(z): k + 1 for k, z in enumerate(np.argsort(acc_f, kind="stable"))}
    out["worst_tobler"] = [{
        "rank": k + 1, "zone": int(z), "district_name": city.district_name(int(z)), "population": float(pop[z]),
        "walk_flat": float(city.walk["flat"][z]), "walk_tobler": float(city.walk["tobler"][z]),
        "A_tobler": float(acc_t[z]), "A_flat": float(acc_f[z]), "rank_flat": rank_f[int(z)],
        "served": int(z) in served, "worst20_flat": bool(groups["flat"][z]), "worst20_tobler": bool(groups["tobler"][z]),
    } for k, z in enumerate(rank_t[:N_WORST])]
    only_slope = np.flatnonzero(groups["tobler"] & ~groups["flat"])
    only_flat = np.flatnonzero(groups["flat"] & ~groups["tobler"])
    out["worst20_groups"] = {
        m: {"zones": int(groups[m].sum()), "population": float(pop[groups[m]].sum())} for m in ACCESS_MODES}
    out["slope_only"] = [{
        "zone": int(z), "district_name": city.district_name(int(z)), "population": float(pop[z]),
        "walk_flat": float(city.walk["flat"][z]), "walk_tobler": float(city.walk["tobler"][z]),
        "rank_tobler": int(np.flatnonzero(rank_t == z)[0]) + 1, "rank_flat": rank_f[int(z)]} for z in only_slope]
    out["flat_only"] = [{"zone": int(z), "district_name": city.district_name(int(z)), "population": float(pop[z]),
                         "walk_flat": float(city.walk["flat"][z]), "walk_tobler": float(city.walk["tobler"][z])}
                        for z in only_flat]
    out["none_vs_flat_group_changes"] = int((groups["none"] ^ groups["flat"]).sum())
    return out


def print_report(r: dict) -> None:
    i = r["instance"]
    print(f"instance: {i['zones']} zones, {i['links']} links, O-D {i['od']} ({i['od_check']})")
    print(f"trips/h: {i['trips_in_file']:.1f} in the file, {i['intrazonal_trips']:.1f} "
          f"intrazonal (dropped), {i['trips_used']:.1f} used; population {i['population']:.0f}")
    print(f"beta = ln 2 / {i['median_street_time']:.3f} min = {i['beta']:.5f} per min (all access modes)")
    for m in ("flat", "tobler"):
        print(f"access {m}: {i[f'access_{m}_trip_weighted']:.3f} min per trip (both ends, demand-weighted), "
              f"{i[f'access_{m}_pop_weighted']:.3f} min per end population-weighted")
    print("\n| access | ATT | TRT | d0 | d1 | d2 | d_un | unserved | worst20 | Abar | Theil | f3_log | atk2 |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for m, e in r["modes"].items():
        print(f"| {m} | {e['ATT']:.3f} | {e['TRT']:.2f} | {e['d0']:.2f} | {e['d1']:.2f} | {e['d2']:.2f} | "
              f"{e['d_un']:.2f} | {e['unserved_pct']:.2f} | {e['worst20']:.1f} | {e['Abar']:.1f} | "
              f"{e['theil']:.5f} | {e['f3_log']:.4f} | {e['atk2']:.4g} |")
    e = r["modes"]["none"]
    print(f"\nviolation {e['violation']:.4f}: {e['uncovered_zones']} uncovered zones, {e['duplicate_routes']} duplicate "
          f"routes; TRT without duplicates {e['TRT_without_duplicates']:.2f}; routes {e['routes']}, "
          f"{e['route_len_min']}-{e['route_len_max']} zones (mean {e['route_len_mean']:.2f})")
    print("\nunserved zones:")
    for u in r["unserved_zones"]:
        print(f"  zone {u['zone']} ({u['district_name']}): pop {u['population']:.0f}, trips {u['trips_from']:.1f} out "
              f"/ {u['trips_to']:.1f} in, {u['street_degree']} links, walk {u['walk_flat']:.2f} / {u['walk_tobler']:.2f}")
    print(f"\n| rank | zone | district | population | walk flat | walk Tobler | A tobler | A flat | rank flat "
          f"| worst20 flat | worst20 Tobler |")
    print("|---|---|---|---|---|---|---|---|---|---|---|")
    for w in r["worst_tobler"]:
        print(f"| {w['rank']} | {w['zone']}{'' if w['served'] else ' *'} | {w['district_name']} | {w['population']:.0f} "
              f"| {w['walk_flat']:.2f} | {w['walk_tobler']:.2f} | {w['A_tobler']:.1f} | {w['A_flat']:.1f} "
              f"| {w['rank_flat']} | {'yes' if w['worst20_flat'] else 'no'} | {'yes' if w['worst20_tobler'] else 'no'} |")
    print("\nf3_log / atk2 over served zones: " + ", ".join(
        f"{m} {e['f3_log_served']:.4f} / {e['atk2_served']:.4g}" for m, e in r["modes"].items()))
    print("worst20 with p = trips produced (benchmark proxy): " + ", ".join(
        f"{m} {e['worst20_trip_proxy']:.1f}" for m, e in r["modes"].items()))
    print("worst-20% groups:", {m: g for m, g in r["worst20_groups"].items()})
    print(f"in the worst 20% with tobler but not with flat: {len(r['slope_only'])}")
    for s in r["slope_only"]:
        print(f"  {s}")
    print(f"with flat but not with tobler: {len(r['flat_only'])}")
    for s in r["flat_only"]:
        print(f"  {s}")


def run_timing(a) -> dict:
    city = load_city(a.city, a.od, "none")
    net = city.net
    out = {}
    # single evaluations of today's network
    for mode in ACCESS_MODES:
        c = load_city(a.city, a.od, mode)
        ts = []
        for _ in range(a.reps):
            t = time.perf_counter()
            evaluate(c.existing_routes, c.net, c.min_len, c.max_len, PENALTY)
            ts.append(time.perf_counter() - t)
        out[f"eval_today_{mode}_ms"] = 1000 * statistics.median(ts)

    # the NSGA-II run, evaluation timed apart from the operators
    spent = {"eval": 0.0, "n": 0}
    real_eval = nsga2_mod.evaluate

    def timed(*args, **kw):
        t = time.perf_counter()
        ev = real_eval(*args, **kw)
        spent["eval"] += time.perf_counter() - t
        spent["n"] += 1
        return ev

    nsga2_mod.evaluate = timed
    cfg = NSGA2Config(pop_size=a.pop, generations=a.gens, seed=a.seed, n_routes=city.n_routes,
                      min_route_len=city.min_len, max_route_len=city.max_len, transfer_penalty=PENALTY,
                      workers=1, verbose=True, log_every=5)
    algo = NSGA2(net, cfg)
    t0 = time.perf_counter()
    pop, front = algo.run()
    total = time.perf_counter() - t0
    nsga2_mod.evaluate = real_eval
    h = algo.history
    gen0 = h[0]["seconds"]
    out.update({
        "pop": a.pop, "gens": a.gens, "seed": a.seed, "total_s": total, "gen0_s": gen0,
        "per_gen_s": (h[-1]["seconds"] - gen0) / a.gens, "evaluations": spent["n"],
        "eval_ms": 1000 * spent["eval"] / spent["n"], "eval_share": spent["eval"] / total,
        "operators_per_gen_s": (total - gen0 - spent["eval"] * (1 - a.pop / spent["n"])) / a.gens,
        "front": len(front), "feasible_final": sum(i.feasible for i in pop),
        "best_att": min((i.ev.att for i in front), default=float("nan")),
        "best_trt": min((i.ev.trt for i in front), default=float("nan")),
        "first_feasible_gen": next((r["generation"] for r in h if r["feasible"] > 0), None),
    })
    # evaluation throughput in a pool (same route sets as the final population)
    sets = [i.routes for i in pop]
    with mp.Pool(a.workers, initializer=nsga2_mod._init_worker,
                 initargs=(net, city.min_len, city.max_len, PENALTY, None)) as pool:
        pool.map(nsga2_mod._evaluate_in_worker, sets[:a.workers])      # warm up
        t = time.perf_counter()
        for _ in range(3):
            pool.map(nsga2_mod._evaluate_in_worker, sets, chunksize=max(1, len(sets) // (4 * a.workers)))
        out["pool_workers"] = a.workers
        out["pool_eval_ms"] = 1000 * (time.perf_counter() - t) / (3 * len(sets))
    gens = BUDGET / a.pop
    ops = out["operators_per_gen_s"]
    out["estimate_1_worker_h"] = gens * (ops + a.pop * out["eval_ms"] / 1000) / 3600
    out["estimate_pool_h"] = gens * (ops + a.pop * out["pool_eval_ms"] / 1000) / 3600
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=["evaluate", "timing"])
    ap.add_argument("--city", default="arequipa")
    ap.add_argument("--od", default=None)
    ap.add_argument("--out", default="results/arequipa")
    ap.add_argument("--pop", type=int, default=100)
    ap.add_argument("--gens", type=int, default=20)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("--reps", type=int, default=20)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    if a.command == "evaluate":
        r = evaluate_today(a)
        print_report(r)
    else:
        r = run_timing(a)
        for k, v in r.items():
            print(f"{k}: {v:.4g}" if isinstance(v, float) else f"{k}: {v}")
    (out / f"{a.command}.json").write_text(json.dumps(r, indent=1, default=lambda o: o.item()), encoding="utf-8")
    print(f"\nwritten {out / (a.command + '.json')}")


if __name__ == "__main__":
    main()
