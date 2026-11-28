"""Before/after experiment for the stop-selection operators.

Modes: ``random`` (original operators), ``demand`` (demand-gain stop selection)
and ``demand_restricted`` (demand plus ``restrict_init``: initial routes only from
OD pairs whose shortest path already has a valid length).

Runs NSGA-II for several seeds in each mode with the same budget, stores every
final front, and reports the comparison with ONE fixed hypervolume reference
point per instance (shared by all runs of that instance, all modes), unlike the
per-run reference logged in history.csv, plus pairwise Mann-Whitney U tests.
See docs/demand_guided_operators.md.

Run from the repo root::

    python tools/compare_operators.py run --name mandl --routes 6 --min-len 2 --max-len 8 \
        --gens 200 --seeds 1-10 --out results/compare/mandl
    python tools/compare_operators.py run --name mumford3 --routes 60 --min-len 12 --max-len 25 \
        --gens 100 --seeds 1-10 --workers 0 --modes random demand demand_restricted \
        --out results/compare/mumford3_10seeds
    python tools/compare_operators.py report results/compare/mandl results/compare/mumford3_10seeds \
        --hv-ref results/compare/mumford3_10seeds=36.6586,4496.80

``run`` skips runs whose result file already exists, so it can be resumed.  The
reference point defaults to 1.1 x the worst ATT and TRT over the union of all
final fronts of the instance; pass ``--hv-ref DIR=ATT,TRT`` to fix it instead.
"""
from __future__ import annotations

import argparse
import json
import os
import statistics
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from tndp import NSGA2, NSGA2Config, load_network  # noqa: E402
from tndp.nsga2 import hypervolume_2d  # noqa: E402

MODES = ("random", "demand", "demand_restricted")


def parse_seeds(text: str) -> list[int]:
    seeds = []
    for part in text.split(","):
        lo, _, hi = part.partition("-")
        seeds.extend(range(int(lo), int(hi or lo) + 1))
    return seeds


# ---------------------------------------------------------------------- run
def cmd_run(a) -> None:
    data = os.path.join(ROOT, "data")
    net = load_network(os.path.join(data, f"{a.name}_network.csv"), os.path.join(data, f"{a.name}_demand.txt"))
    os.makedirs(a.out, exist_ok=True)
    for seed in parse_seeds(a.seeds):
        for mode in a.modes:
            path = os.path.join(a.out, f"{mode}_seed{seed}.json")
            if os.path.exists(path):
                continue
            cfg = NSGA2Config(pop_size=a.pop, generations=a.gens, seed=seed, n_routes=a.routes,
                              min_route_len=a.min_len, max_route_len=a.max_len,
                              operators="random" if mode == "random" else "demand",
                              restrict_init=mode == "demand_restricted",
                              p_random=a.p_random, workers=a.workers, verbose=False)
            t0 = time.perf_counter()
            algo = NSGA2(net, cfg)
            _, front = algo.run()
            seconds = time.perf_counter() - t0
            rec = {
                "instance": a.name, "mode": mode, "seed": seed, "seconds": seconds,
                "config": {"pop": a.pop, "gens": a.gens, "routes": a.routes, "min_len": a.min_len,
                           "max_len": a.max_len, "p_random": a.p_random, "workers": a.workers,
                           "restrict_init": mode == "demand_restricted"},
                "front": [{"att": i.ev.att, "trt": i.ev.trt, "d0": i.ev.d0, "d1": i.ev.d1, "d2": i.ev.d2,
                           "d_un": i.ev.d_un, "routes": i.routes} for i in front],
                "history": [{k: h[k] for k in ("generation", "best_att", "best_trt", "front_size")}
                            for h in algo.history],
            }
            with open(path, "w") as f:
                json.dump(rec, f)
            best = front[0].ev if front else None
            print(f"{a.name} {mode:17s} seed {seed:3d}: {seconds:7.1f}s  front {len(front):3d}  "
                  + (f"ATT {best.att:.3f} @ {best.trt:.0f}  TRT {front[-1].ev.trt:.0f} @ {front[-1].ev.att:.3f}"
                     if best else "no feasible front"), flush=True)


# ------------------------------------------------------------------- report
def load_runs(folder: str) -> list[dict]:
    runs = []
    for fn in sorted(os.listdir(folder)):
        if fn.endswith(".json") and fn.split("_seed")[0] in MODES:
            with open(os.path.join(folder, fn)) as f:
                runs.append(json.load(f))
    return sorted(runs, key=lambda r: (r["mode"], r["seed"]))


def run_stats(run: dict, ref: tuple[float, float]) -> dict:
    front = run["front"]
    min_len = run["config"]["min_len"]
    lengths = [len(r) for s in front for r in s["routes"]]
    bp, bo = front[0], front[-1]
    return {
        "seed": run["seed"], "seconds": run["seconds"], "front_size": len(front),
        "best_att": bp["att"], "best_att_trt": bp["trt"], "best_trt": bo["trt"], "best_trt_att": bo["att"],
        "hv": hypervolume_2d([(s["att"], s["trt"]) for s in front], ref),
        "bp_d": (bp["d0"], bp["d1"], bp["d2"], bp["d_un"]),
        "bo_d0": bo["d0"],
        "front_d0": statistics.median(s["d0"] for s in front),
        "at_min": sum(L == min_len for L in lengths) / len(lengths),
        "mean_len": statistics.mean(lengths),
        "max_len": max(lengths),
        "bp_at_min": sum(len(r) == min_len for r in bp["routes"]) / len(bp["routes"]),
        "bo_at_min": sum(len(r) == min_len for r in bo["routes"]) / len(bo["routes"]),
        "bp_mean_len": statistics.mean(len(r) for r in bp["routes"]),
        "lengths": lengths,
    }


TESTED = (("hv", "HV (higher is better)"), ("best_att", "Best ATT"), ("best_trt", "Best TRT"),
          ("best_trt_att", "ATT at best TRT"))


def holm(pvalues: list[float]) -> list[float]:
    """Holm-Bonferroni adjusted p-values (same order as the input)."""
    order = sorted(range(len(pvalues)), key=lambda k: pvalues[k])
    adj, running = [0.0] * len(pvalues), 0.0
    for rank, k in enumerate(order):
        running = max(running, min(1.0, (len(pvalues) - rank) * pvalues[k]))
        adj[k] = running
    return adj


def print_pairwise_tests(stats: dict[str, list[dict]]) -> None:
    """Two-sided Mann-Whitney U for every pair of modes with >= 5 seeds each;
    Holm correction over the pairs of each metric."""
    modes = [m for m in MODES if len(stats[m]) >= 5]
    pairs = [(a, b) for i, a in enumerate(modes) for b in modes[i + 1:]]
    if not pairs:
        return
    try:
        from scipy.stats import mannwhitneyu
    except ImportError:
        print("\n(install scipy for the Mann-Whitney tests)")
        return
    print("\nMann-Whitney U, two-sided, per pair of modes (Holm-adjusted over the pairs of each metric):\n")
    print("| Metric | A vs B | Median A | Median B | U | p | p (Holm) |")
    print("|---" * 7 + "|")
    for key, label in TESTED:
        res = [mannwhitneyu([x[key] for x in stats[a]], [x[key] for x in stats[b]], alternative="two-sided")
               for a, b in pairs]
        for (a, b), r, p_adj in zip(pairs, res, holm([r.pvalue for r in res])):
            print(f"| {label} | {a} vs {b} | {statistics.median(x[key] for x in stats[a]):.3f} "
                  f"| {statistics.median(x[key] for x in stats[b]):.3f} | {r.statistic:.1f} "
                  f"| {r.pvalue:.4f} | {p_adj:.4f} |")


def report_instance(folder: str, ref: tuple[float, float] | None) -> dict:
    runs = [r for r in load_runs(folder) if r["front"]]
    if not runs:
        raise SystemExit(f"no feasible runs in {folder}")
    if ref is None:
        pts = [(s["att"], s["trt"]) for r in runs for s in r["front"]]
        ref = (1.1 * max(p[0] for p in pts), 1.1 * max(p[1] for p in pts))
    name, cfg = runs[0]["instance"], runs[0]["config"]
    stats = {m: [run_stats(r, ref) for r in runs if r["mode"] == m] for m in MODES}

    print(f"\n## {name}: {cfg['routes']} routes, {cfg['min_len']}-{cfg['max_len']} stops, "
          f"pop {cfg['pop']}, {cfg['gens']} gens, workers {cfg['workers']}")
    print(f"\nFixed HV reference point: ATT {ref[0]:.4f}, TRT {ref[1]:.2f}\n")
    print("| Mode | Seeds | Best ATT (TRT) | Median best ATT | Best TRT (ATT) | Median ATT at best TRT "
          "| HV median | HV best | Best-passenger d0/d1/d2/d_un | Routes at min_len | Mean len | Max len "
          "| Median time |")
    print("|---" * 13 + "|")
    for m in MODES:
        s = stats[m]
        if not s:
            continue
        ba = min(s, key=lambda x: (x["best_att"], x["best_att_trt"]))
        bt = min(s, key=lambda x: (x["best_trt"], x["best_trt_att"]))
        hv = [x["hv"] for x in s]
        print(f"| {m} | {len(s)} | {ba['best_att']:.3f} ({ba['best_att_trt']:.0f}) "
              f"| {statistics.median(x['best_att'] for x in s):.3f} "
              f"| {bt['best_trt']:.0f} ({bt['best_trt_att']:.3f}) "
              f"| {statistics.median(x['best_trt_att'] for x in s):.3f} "
              f"| {statistics.median(hv):.1f} | {max(hv):.1f} "
              f"| {' / '.join(f'{v:.1f}' for v in ba['bp_d'])} "
              f"| {100 * statistics.mean(x['at_min'] for x in s):.1f}% "
              f"| {statistics.mean(x['mean_len'] for x in s):.2f} | {max(x['max_len'] for x in s)} "
              f"| {statistics.median(x['seconds'] for x in s):.1f} s |")

    outside = sum(not (s["att"] < ref[0] and s["trt"] < ref[1]) for r in runs for s in r["front"])
    print(f"\nFront points outside the reference box (contribute no HV): {outside}")
    print_pairwise_tests(stats)

    print("\n| Mode | Median front size | Median d0 over front | Median best-operator d0 "
          "| Routes at min_len: best passenger / best operator |")
    print("|---" * 5 + "|")
    for m in MODES:
        s = stats[m]
        if s:
            print(f"| {m} | {statistics.median(x['front_size'] for x in s):.0f} "
                  f"| {statistics.median(x['front_d0'] for x in s):.1f}% "
                  f"| {statistics.median(x['bo_d0'] for x in s):.1f}% "
                  f"| {100 * statistics.mean(x['bp_at_min'] for x in s):.0f}% / "
                  f"{100 * statistics.mean(x['bo_at_min'] for x in s):.0f}% |")

    print("\nPer seed:\n")
    print("| Mode | Seed | Front | Best ATT (TRT) | Best TRT (ATT) | HV | Best-passenger d0/d1/d2/d_un "
          "| Best-op. d0 | At min_len (front / best pass. / best op.) | Max len | Time |")
    print("|---" * 11 + "|")
    for m in MODES:
        for x in stats[m]:
            print(f"| {m} | {x['seed']} | {x['front_size']} | {x['best_att']:.3f} ({x['best_att_trt']:.0f}) "
                  f"| {x['best_trt']:.0f} ({x['best_trt_att']:.3f}) | {x['hv']:.1f} "
                  f"| {' / '.join(f'{v:.1f}' for v in x['bp_d'])} | {x['bo_d0']:.1f} "
                  f"| {100 * x['at_min']:.0f}% /{100 * x['bp_at_min']:.0f}% / {100 * x['bo_at_min']:.0f}% "
                  f"| {x['max_len']} | {x['seconds']:.1f} s |")

    lo, hi = cfg["min_len"], cfg["max_len"]
    print("\nRoute-length distribution over all routes on the final fronts (share of routes):\n")
    print("| Mode | " + " | ".join(str(L) for L in range(lo, hi + 1)) + " |")
    print("|---" * (hi - lo + 2) + "|")
    for m in MODES:
        if stats[m]:
            allL = [L for x in stats[m] for L in x["lengths"]]
            print(f"| {m} | " + " | ".join(f"{100 * allL.count(L) / len(allL):.1f}" for L in range(lo, hi + 1))
                  + " |")
    return {"instance": name, "ref": ref}


def cmd_report(a) -> None:
    refs = {}
    for item in a.hv_ref or []:
        folder, _, val = item.partition("=")
        att, trt = map(float, val.split(","))
        refs[os.path.normpath(folder)] = (att, trt)
    for folder in a.folders:
        report_instance(folder, refs.get(os.path.normpath(folder)))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--name", required=True, help="instance prefix in data/, e.g. mandl")
    r.add_argument("--routes", type=int, required=True)
    r.add_argument("--min-len", type=int, required=True)
    r.add_argument("--max-len", type=int, required=True)
    r.add_argument("--gens", type=int, required=True)
    r.add_argument("--pop", type=int, default=100)
    r.add_argument("--seeds", default="1-10", help="e.g. 1-10 or 1,3,5")
    r.add_argument("--modes", nargs="+", default=["random", "demand"], choices=MODES)
    r.add_argument("--p-random", type=float, default=0.2)
    r.add_argument("--workers", type=int, default=1)
    r.add_argument("--out", required=True)
    q = sub.add_parser("report")
    q.add_argument("folders", nargs="+")
    q.add_argument("--hv-ref", action="append", metavar="DIR=ATT,TRT")
    a = p.parse_args()
    cmd_run(a) if a.cmd == "run" else cmd_report(a)


if __name__ == "__main__":
    main()
