"""Evaluate today's Arequipa network, time the optimizer and size its memory (docs/arequipa_evaluator.md).

    python tools/arequipa_report.py evaluate [--city arequipa] [--od v1_central] [--out results/arequipa]
    python tools/arequipa_report.py timing [--pop 100] [--gens 20] [--seed 1] [--workers 12]
    python tools/arequipa_report.py memory [--pop 100] [--gens 30] [--seed 1] [--workers 12]

evaluate: today's network (routes_existing_coarse_final.json without its duplicate routes)
under access none / flat / tobler, with the equity measures over zones and over census
blocks and with both accessibility betas (the O-D model's, the default, and ln 2 / median
street time): ATT, TRT, d0-d_un, worst20 and the diagnostic measures; the zones it does
not serve; how many people are in the worst-served 20% only because of slope (Tobler but
not flat), and which districts the worst-20% blocks fall in.  Census population is p,
attracted trips are O_k.

timing: one short NSGA-II run (2 objectives) with the evaluation timed separately, then a
batch of evaluations in a process pool, and an estimate for 400k offspring.

memory: bytes per cached evaluation (2 and 3 objectives), peak memory of the main process
and of the pool workers, and the peak of a 400k-offspring run without and with a cache limit.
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
from tndp.equity import (LEVELS, WORST_SHARE, accessibility, default_beta, make_spec,  # noqa: E402
                         median_street_time, zone_walk)
from tndp.evaluation import assign_passengers, evaluate  # noqa: E402
from tndp.network import read_matrix  # noqa: E402
from tndp.nsga2 import NSGA2, NSGA2Config  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from convergence import process_memory_mb  # noqa: E402

PENALTY = 5.0
N_WORST = 25
BUDGET = 400_000        # offspring of a Mumford3 run (docs/convergence.md)


def taken(acc: np.ndarray, pop: np.ndarray, share: float = WORST_SHARE) -> np.ndarray:
    """Population of every unit inside the worst-served ``share``, taken bottom-up by A as in
    :func:`tndp.equity.worst_served_contrib` (the boundary unit partly)."""
    order = np.argsort(acc, kind="stable")
    before = np.cumsum(pop[order]) - pop[order]
    out = np.zeros(len(acc))
    out[order] = np.clip(share * pop.sum() - before, 0.0, pop[order])
    return out


def unit_acc(city, base: np.ndarray, beta: float, level: str) -> np.ndarray:
    """A of every zone, or of every (unmerged) census block, under the city's access mode."""
    net = city.net
    w = zone_walk(net)
    opp = net.demand.sum(axis=0)
    a2 = accessibility(base, opp if w is None else opp * np.exp(-beta * w), beta)       # A''_z
    if level == "zone":
        return a2 if w is None else np.exp(-beta * w) * a2
    b = city.blocks
    return np.exp(-beta * b.walk_term(city.access_mode)) * a2[b.zone]


def evaluate_today(a) -> dict:
    none = load_city(a.city, a.od, "none")
    betas = {"od": none.beta, "median": default_beta(none.net)}
    out = {"betas": betas, "results": [], "groups": {}}
    base, _ = assign_passengers(none.existing_routes, none.net, PENALTY)
    cities = {m: load_city(a.city, a.od, m) for m in ACCESS_MODES}
    for mode, city in cities.items():
        net = city.net
        for level in LEVELS:
            for bname, beta in betas.items():
                spec = make_spec(net, beta, 0.0, None, PENALTY, "worst20", population=city.population,
                                 blocks=city.equity_blocks() if level == "block" else None)
                ev = evaluate(city.existing_routes, net, city.min_len, city.max_len, PENALTY, spec)
                acc = unit_acc(city, base, beta, level)
                pop = city.population if level == "zone" else city.blocks.population
                t = taken(acc, pop)
                assert np.isclose(t @ acc / t.sum(), ev.worst20), (mode, level, bname)
                out["groups"][(mode, level, bname)] = (acc, t)
                out["results"].append({
                    "access": mode, "level": level, "beta_name": bname, "beta": beta, "units": len(spec.population),
                    "ATT": ev.att, "TRT": ev.trt, "d0": ev.d0, "d1": ev.d1, "d2": ev.d2, "d_un": ev.d_un,
                    "unserved_pct": ev.unserved, "worst20": ev.worst20, "Abar": ev.abar, "theil": ev.theil,
                    "f3_log": ev.f3_log, "atk2": ev.atk2, "violation": ev.violation,
                    "uncovered_zones": ev.uncovered_nodes,
                })
    net, pop, D = none.net, none.population, none.net.demand
    raw = read_matrix(none.od_file)
    out["instance"] = {
        "zones": net.n, "links": sum(len(x) for x in net.adj) // 2, "od": none.od, "od_check": none.od_check,
        "trips_in_file": float(raw.sum()), "intrazonal_trips": float(np.trace(raw)), "trips_used": net.total_demand,
        "population": float(pop.sum()), "blocks": len(none.blocks.zone), "median_street_time": median_street_time(net),
        "routes": len(none.existing_routes), "duplicates": none.duplicate_routes,
        "route_len_min": min(map(len, none.existing_routes)), "route_len_max": max(map(len, none.existing_routes)),
    }
    for mode in ("flat", "tobler"):
        to, back = none.walk_to_stop[mode], none.walk_from_stop[mode]
        b = none.blocks
        out["instance"][f"walk_{mode}"] = {
            "trip_weighted_both_ends": float((D.sum(1) @ to + D.sum(0) @ back) / D.sum()),
            "pop_to_stop": float(b.population @ b.walk_to_stop[mode] / b.population.sum()),
            "pop_from_stop": float(b.population @ b.walk_from_stop[mode] / b.population.sum()),
        }

    served = set().union(*map(set, none.existing_routes))
    out["unserved_zones"] = [{
        "zone": z, "district_name": none.district_name(z), "population": float(pop[z]),
        "trips_from": float(D[z].sum()), "trips_to": float(D[:, z].sum()), "street_degree": len(net.adj[z]),
        "walk_flat": float(none.walk_to_stop["flat"][z]), "walk_tobler_to": float(none.walk_to_stop["tobler"][z]),
        "walk_tobler_from": float(none.walk_from_stop["tobler"][z]),
    } for z in range(net.n) if z not in served]

    # slope: in the worst 20% with Tobler walks but not with flat ones (and the reverse)
    out["slope"] = {}
    blocks = none.blocks
    for bname in betas:
        for level in LEVELS:
            _, t_flat = out["groups"][("flat", level, bname)]
            _, t_tob = out["groups"][("tobler", level, bname)]
            _, t_none = out["groups"][("none", level, bname)]
            gain, loss = np.maximum(t_tob - t_flat, 0), np.maximum(t_flat - t_tob, 0)
            rec = {
                "group_people": float(t_tob.sum()),
                "slope_only_people": float(gain.sum()), "flat_only_people": float(loss.sum()),
                "slope_only_units": int(((t_tob > 0) & (t_flat == 0)).sum()),
                "flat_only_units": int(((t_flat > 0) & (t_tob == 0)).sum()),
                "units_flat": int((t_flat > 0).sum()), "units_tobler": int((t_tob > 0).sum()),
                "walk_only_people": float(np.maximum(t_flat - t_none, 0).sum()),
            }
            if level == "block":
                zones = np.bincount(blocks.zone, gain, minlength=net.n)
                rec["slope_only_by_zone"] = [{
                    "zone": int(z), "district_name": none.district_name(int(z)), "people": float(zones[z]),
                    "zone_population": float(pop[z]),
                    "walk_flat": float(none.walk_to_stop["flat"][z]),
                    "walk_tobler_to": float(none.walk_to_stop["tobler"][z]),
                    "walk_tobler_from": float(none.walk_from_stop["tobler"][z]),
                } for z in np.argsort(-zones, kind="stable") if zones[z] > 0.5]
                lost = np.bincount(blocks.zone, loss, minlength=net.n)
                rec["flat_only_by_zone"] = [{"zone": int(z), "district_name": none.district_name(int(z)),
                                             "people": float(lost[z])}
                                            for z in np.argsort(-lost, kind="stable") if lost[z] > 0.5]
                # the slope-only blocks: their walks against their zone's
                sel = (t_tob > 0) & (t_flat == 0)
                if sel.any():
                    w = blocks.population[sel]
                    rec["slope_only_blocks_walk"] = {
                        k: float(w @ v[sel] / w.sum()) for k, v in (
                            ("flat", blocks.walk_to_stop["flat"]), ("tobler_to", blocks.walk_to_stop["tobler"]),
                            ("tobler_from", blocks.walk_from_stop["tobler"]))}
            out["slope"][f"{level}_{bname}"] = rec

    # districts of the worst-20% blocks, flat vs tobler
    codes = sorted(set(blocks.district))
    index = {c: k for k, c in enumerate(codes)}
    bd = np.array([index[c] for c in blocks.district])
    district_pop = np.bincount(bd, blocks.population, minlength=len(codes))
    out["districts"] = {}
    for bname in betas:
        rows = []
        per = {m: np.bincount(bd, out["groups"][(m, "block", bname)][1], minlength=len(codes))
               for m in ("flat", "tobler")}
        for k, c in enumerate(codes):
            if per["flat"][k] > 0.5 or per["tobler"][k] > 0.5:
                rows.append({"district": c, "district_name": none.district_names.get(c, c),
                             "population": float(district_pop[k]), "flat": float(per["flat"][k]),
                             "tobler": float(per["tobler"][k])})
        out["districts"][bname] = sorted(rows, key=lambda r: -r["tobler"])

    # the worst-served zones with Tobler walks (beta od), with the block-level share inside the group
    acc_t, _ = out["groups"][("tobler", "zone", "od")]
    acc_f, _ = out["groups"][("flat", "zone", "od")]
    share_t = np.bincount(blocks.zone, out["groups"][("tobler", "block", "od")][1], minlength=net.n) / pop
    share_f = np.bincount(blocks.zone, out["groups"][("flat", "block", "od")][1], minlength=net.n) / pop
    rank_f = {int(z): k + 1 for k, z in enumerate(np.argsort(acc_f, kind="stable"))}
    out["worst_tobler"] = [{
        "rank": k + 1, "zone": int(z), "district_name": none.district_name(int(z)), "population": float(pop[z]),
        "walk_flat": float(none.walk_to_stop["flat"][z]), "walk_tobler_to": float(none.walk_to_stop["tobler"][z]),
        "walk_tobler_from": float(none.walk_from_stop["tobler"][z]), "A_tobler": float(acc_t[z]),
        "A_flat": float(acc_f[z]), "rank_flat": rank_f[int(z)], "served": int(z) in served,
        "block_share_flat": float(share_f[z]), "block_share_tobler": float(share_t[z]),
    } for k, z in enumerate(np.argsort(acc_t, kind="stable")[:N_WORST])]
    del out["groups"]
    return out


def print_report(r: dict) -> None:
    i = r["instance"]
    print(f"instance: {i['zones']} zones, {i['links']} links, {i['blocks']} census blocks, O-D {i['od']} ({i['od_check']})")
    print(f"trips/h: {i['trips_in_file']:.1f} in the file, {i['intrazonal_trips']:.1f} intrazonal (dropped), "
          f"{i['trips_used']:.1f} used; population {i['population']:.0f}")
    print(f"beta: od {r['betas']['od']:.6f} (default), median ln 2 / {i['median_street_time']:.3f} = "
          f"{r['betas']['median']:.5f} per min")
    print(f"today's network: {i['routes']} routes, {i['route_len_min']}-{i['route_len_max']} zones; "
          f"{len(i['duplicates'])} duplicates dropped (dropped -> kept): "
          + ", ".join(f"{d} -> {k}" for d, k in i["duplicates"]))
    for m in ("flat", "tobler"):
        w = i[f"walk_{m}"]
        print(f"walk {m}: {w['trip_weighted_both_ends']:.3f} min per trip (both ends, demand-weighted); "
              f"population-weighted per block {w['pop_to_stop']:.3f} to the stop, {w['pop_from_stop']:.3f} back")
    print("\n| beta | access | level | units | ATT | TRT | d0 | d1 | d2 | d_un | worst20 | Abar | Theil |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for e in r["results"]:
        print(f"| {e['beta_name']} | {e['access']} | {e['level']} | {e['units']} | {e['ATT']:.3f} | {e['TRT']:.2f} | "
              f"{e['d0']:.2f} | {e['d1']:.2f} | {e['d2']:.2f} | {e['d_un']:.2f} | {e['worst20']:.2f} | "
              f"{e['Abar']:.1f} | {e['theil']:.4f} |")
    e = r["results"][0]
    print(f"\nviolation {e['violation']:.4f}: {e['uncovered_zones']} uncovered zones; unserved trips {e['unserved_pct']:.2f}%")
    for u in r["unserved_zones"]:
        print(f"  zone {u['zone']} ({u['district_name']}): pop {u['population']:.0f}, trips {u['trips_from']:.1f} out "
              f"/ {u['trips_to']:.1f} in, {u['street_degree']} links, walk flat {u['walk_flat']:.2f}, "
              f"Tobler {u['walk_tobler_to']:.2f} / {u['walk_tobler_from']:.2f}")
    print("\nslope (worst 20% with Tobler but not with flat):")
    for k, s in r["slope"].items():
        print(f"  {k}: slope-only {s['slope_only_people']:.0f} people ({s['slope_only_units']} units), flat-only "
              f"{s['flat_only_people']:.0f} ({s['flat_only_units']}); group units flat {s['units_flat']}, Tobler "
              f"{s['units_tobler']}; flat vs no walk {s['walk_only_people']:.0f} people")
        for z in s.get("slope_only_by_zone", [])[:12]:
            print(f"     zone {z['zone']} ({z['district_name']}): {z['people']:.0f} of {z['zone_population']:.0f}; walk "
                  f"flat {z['walk_flat']:.2f}, Tobler {z['walk_tobler_to']:.2f} / {z['walk_tobler_from']:.2f}")
        if "slope_only_blocks_walk" in s:
            print(f"     slope-only blocks' walk: {s['slope_only_blocks_walk']}")
    for bname, rows in r["districts"].items():
        print(f"\nworst-20% blocks by district, beta {bname} (people):")
        print("| district | population | flat | Tobler | change |")
        print("|---|---|---|---|---|")
        for d in rows:
            print(f"| {d['district_name']} | {d['population']:.0f} | {d['flat']:.0f} | {d['tobler']:.0f} | "
                  f"{d['tobler'] - d['flat']:+.0f} |")
    print("\n| rank | zone | district | population | walk flat | Tobler to | Tobler back | A Tobler | A flat | rank flat "
          "| in worst 20% (blocks) flat | Tobler |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|")
    for w in r["worst_tobler"]:
        print(f"| {w['rank']} | {w['zone']}{'' if w['served'] else ' *'} | {w['district_name']} | {w['population']:.0f} "
              f"| {w['walk_flat']:.2f} | {w['walk_tobler_to']:.2f} | {w['walk_tobler_from']:.2f} | {w['A_tobler']:.1f} "
              f"| {w['A_flat']:.1f} | {w['rank_flat']} | {w['block_share_flat']:.0%} | {w['block_share_tobler']:.0%} |")


def equity_spec(city, level: str = "block"):
    """The default Arequipa equity objective: worst20, beta of the O-D model, census blocks."""
    return make_spec(city.net, city.beta, 0.0, None, PENALTY, "worst20", population=city.population,
                     blocks=city.equity_blocks() if level == "block" else None)


def run_timing(a) -> dict:
    city = load_city(a.city, a.od, "none")
    net = city.net
    out = {}
    # single evaluations of today's network, 2 objectives and with the block-level equity
    for mode in ACCESS_MODES:
        c = load_city(a.city, a.od, mode)
        for label, spec in (("2obj", None), ("3obj_block", equity_spec(c))):
            ts = []
            for _ in range(a.reps):
                t = time.perf_counter()
                evaluate(c.existing_routes, c.net, c.min_len, c.max_len, PENALTY, spec)
                ts.append(time.perf_counter() - t)
            out[f"eval_today_{mode}_{label}_ms"] = 1000 * statistics.median(ts)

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
        "pop": a.pop, "gens": a.gens, "seed": a.seed, "routes": city.n_routes, "total_s": total, "gen0_s": gen0,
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


def deep_size(obj, seen: set | None = None) -> int:
    """Bytes held by ``obj`` and everything it references (shared objects counted once)."""
    seen = set() if seen is None else seen
    if id(obj) in seen:
        return 0
    seen.add(id(obj))
    size = sys.getsizeof(obj)
    if isinstance(obj, np.ndarray):
        return size if obj.base is None else size + deep_size(obj.base, seen)
    if isinstance(obj, dict):
        return size + sum(deep_size(k, seen) + deep_size(v, seen) for k, v in obj.items())
    if isinstance(obj, (list, tuple, set, frozenset)):
        return size + sum(deep_size(x, seen) for x in obj)
    if hasattr(obj, "__dict__"):
        return size + deep_size(vars(obj), seen)
    return size


def _worker_memory(_):
    import os
    time.sleep(0.05)          # let every worker take a task
    return os.getpid(), process_memory_mb()


def run_memory(a) -> dict:
    """Memory of the evaluation cache measured on short runs, and the 400k-offspring peak."""
    city = load_city(a.city, a.od, "tobler")
    net = city.net
    out = {"pop": a.pop, "gens": a.gens, "seed": a.seed, "routes": city.n_routes, "start_mb": process_memory_mb(False)}
    for label, spec in (("2obj", None), ("3obj_block", equity_spec(city))):
        before = process_memory_mb(False)
        cfg = NSGA2Config(pop_size=a.pop, generations=a.gens, seed=a.seed, n_routes=city.n_routes,
                          min_route_len=city.min_len, max_route_len=city.max_len, transfer_penalty=PENALTY,
                          equity=spec, workers=1, verbose=False)
        algo = NSGA2(net, cfg)
        algo.run()
        after = process_memory_mb(False)
        entries = len(algo._cache)
        keys = list(algo._cache)
        sample = [(k, algo._cache[k]) for k in keys[:: max(1, len(keys) // 300)]]
        out[label] = {
            "entries": entries, "offspring": a.pop * (a.gens + 1), "rss_growth_mb": after - before,
            "rss_bytes_per_entry": (after - before) * 2**20 / entries,
            "deep_bytes_per_entry": float(np.mean([deep_size(x) for x in sample])),
            "peak_mb": process_memory_mb(),
        }
        del algo
    # the unique-evaluation counter of tools/convergence.py: a set of key hashes
    seen = set(np.random.default_rng(0).integers(0, 2**62, BUDGET).tolist())
    out["seen_set_400k_mb"] = deep_size(seen) / 2**20
    del seen
    # pool workers: each holds the network, numpy and scipy
    sets = [city.existing_routes] * (4 * a.workers)
    with mp.Pool(a.workers, initializer=nsga2_mod._init_worker,
                 initargs=(net, city.min_len, city.max_len, PENALTY, equity_spec(city))) as pool:
        pool.map(nsga2_mod._evaluate_in_worker, sets, chunksize=1)
        peaks = dict(pool.map(_worker_memory, range(4 * a.workers), chunksize=1))
    out["workers"] = a.workers
    out["worker_peak_mb"] = max(peaks.values())
    out["workers_seen"] = len(peaks)
    # estimates for 400k offspring: every offspring a new route set (an upper bound on entries)
    base = out["start_mb"]
    for label in ("2obj", "3obj_block"):
        per = max(out[label]["rss_bytes_per_entry"], out[label]["deep_bytes_per_entry"]) / 2**20
        est = {"unbounded": base + BUDGET * per}
        for limit in (100_000, 50_000, 20_000):
            est[f"limit_{limit}"] = base + (limit + a.pop) * per
        out[label]["estimate_400k_main_mb"] = est
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=["evaluate", "timing", "memory"])
    ap.add_argument("--city", default="arequipa")
    ap.add_argument("--od", default=None)
    ap.add_argument("--out", default="results/arequipa")
    ap.add_argument("--pop", type=int, default=100)
    ap.add_argument("--gens", type=int, default=None, help="default 20 (timing), 30 (memory)")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("--reps", type=int, default=20)
    a = ap.parse_args()
    a.gens = a.gens or (30 if a.command == "memory" else 20)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    if a.command == "evaluate":
        r = evaluate_today(a)
        print_report(r)
    else:
        r = run_timing(a) if a.command == "timing" else run_memory(a)
        for k, v in r.items():
            print(f"{k}: {v:.4g}" if isinstance(v, float) else f"{k}: {v}")
    (out / f"{a.command}.json").write_text(json.dumps(r, indent=1, default=lambda o: o.item()), encoding="utf-8")
    print(f"\nwritten {out / (a.command + '.json')}")


if __name__ == "__main__":
    main()
