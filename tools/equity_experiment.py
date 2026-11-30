"""Experiment for the equity objective f3 (Theil index or mean log accessibility).

Three steps, run from the repo root::

    # 1. reference route set for the accessibility guard: best-ATT solution of a
    #    standard 2-objective run (seed 1), saved as data/<name>_equity_ref.json
    python tools/equity_experiment.py ref --name mandl --routes 6 --min-len 2 --max-len 8 --gens 300

    # 2. runs; variants are 2obj, 3obj and 3obj with _log (f3_log instead of Theil; guard off
    #    unless _guardY), _betaX (beta x X), _guardY (guard Y), _popN (population N)
    python tools/equity_experiment.py run --name mandl --routes 6 --min-len 2 --max-len 8 --gens 300 \
        --seeds 1-10 --variants 2obj 3obj --jobs 10 --out results/equity/mandl
    python tools/equity_experiment.py run --name mandl --routes 6 --min-len 2 --max-len 8 --gens 300 \
        --seeds 1-3 --variants 3obj_beta0.5 3obj_beta2 3obj_guard0.8 3obj_guard1.0 --jobs 12 \
        --out results/equity/mandl

    # 3. report (markdown tables) and the trade-off plot
    python tools/equity_experiment.py report results/equity/mandl --name mandl \
        --plot docs/img/equity_tradeoff_mandl.png

    # four measures side by side (theil+guard, log, atk2, worst20) against a 2obj baseline
    python tools/equity_experiment.py compare results/equity/mandl --name mandl --baseline 2obj_pop200 \
        --variants 3obj_pop200 3obj_log_pop200 3obj_atk2_pop200 3obj_worst20_pop200

    # worst20 share q (variants 3obj_worst20_q0.1_pop200, ...; q 0.2 is 3obj_worst20_pop200)
    python tools/equity_experiment.py report-worstq results/equity/mandl --name mandl --seeds 1-3 \
        --variants 3obj_worst20_q0.1_pop200 3obj_worst20_pop200 3obj_worst20_q0.3_pop200

    # f3_log experiment (variants 3obj_log, 3obj_log_pop200, 3obj_pop200, 3obj_log_beta0.5, ...)
    python tools/equity_experiment.py report-log results/equity/mandl --name mandl \
        --plot docs/img/equity_log_tradeoff_mandl.png --plot-compare docs/img/equity_log_vs_theil_mandl.png

``run`` skips runs whose result file exists.  The report re-evaluates every stored
route set, so f3 of the 2-objective fronts is computed with exactly the spec
(beta, guard) it is compared under.  3-D hypervolume uses normalised objectives:
ideal = (LB_ATT, MST weight, 0) -> 0 and one fixed covering reference point -> 1
(stored in the instance's equity_ref.json with ``report --store-hv-ref``).
See docs/equity_objective.md.
"""
from __future__ import annotations

import argparse
import heapq
import json
import math
import multiprocessing as mp
import os
import statistics
import sys
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from tndp import NSGA2, NSGA2Config, evaluate, load_network  # noqa: E402
from tndp.equity import (accessibility, accessibility_upper_bound, default_beta, log_mean,  # noqa: E402
                         make_spec, median_street_time, worst_served)
from tndp.evaluation import assign_passengers  # noqa: E402
from tndp.nsga2 import hypervolume_2d, hypervolume_3d, normalise  # noqa: E402

try:
    from scipy.stats import mannwhitneyu, spearmanr
except ImportError:  # pragma: no cover
    mannwhitneyu = spearmanr = None

PENALTY = 5.0
Q_GRID = (0.1, 0.2, 0.3)    # worst-served shares scored for every stored route set
# Fixed 2-D (ATT, TRT) HV reference points (docs/convergence.md; Mumford0: 1.1 x the worst ATT and
# TRT over the fronts compared in section 7 of docs/equity_objective.md).
HV2_REF = {"mandl": (16.3474, 249.70), "mumford3": (45.4944, 7536.10),
           "mumford0": (32.3791, 854.70)}
# Mumford (2013), IEEE CEC, Table III: best-passenger 6-route Mandl set (1-based ids).
MUMFORD13_MANDL6_PASSENGER = ["1-2-3-6-15-7-10-11", "12-11-13-14-10-7-15-9", "1-2-5-4-6-8-10-11",
                              "1-2-3-6-8-10-13-11", "1-2-4-12-11-10-14-13", "1-2-5-4-6-8-15-7"]


def parse_seeds(text: str) -> list[int]:
    seeds = []
    for part in text.split(","):
        lo, _, hi = part.partition("-")
        seeds.extend(range(int(lo), int(hi or lo) + 1))
    return seeds


def variant_info(name: str) -> dict:
    """'3obj_log_pop200' -> {n_obj 3, measure log, scale 1, guard 0, pop 200, q 0.2}.  A bare
    '3obj' is Theil (the stored runs of sections 4-5 use that name), unlike main.py, whose
    default is worst20.  The guard defaults to 0.9 for Theil and to off otherwise; _qX sets
    the worst20 share; pop None = the --pop of the run."""
    base, *mods = name.split("_")
    if base not in ("2obj", "3obj"):
        raise ValueError(f"unknown variant {name!r}")
    if base == "2obj" and any(not m.startswith("pop") for m in mods):
        raise ValueError("2obj takes only a _popN modifier")
    info = {"n_obj": int(base[0]), "measure": "theil", "scale": 1.0, "guard": None, "pop": None, "q": 0.2}
    for m in mods:
        if m in ("log", "atk2", "worst20"):
            info["measure"] = m
        elif m.startswith("beta"):
            info["scale"] = float(m[4:])
        elif m.startswith("guard"):
            info["guard"] = float(m[5:])
        elif m.startswith("pop"):
            info["pop"] = int(m[3:])
        elif m.startswith("q"):
            info["q"] = float(m[1:])
        else:
            raise ValueError(f"unknown modifier {m!r} in {name!r}")
    if info["guard"] is None:
        info["guard"] = 0.9 if info["measure"] == "theil" else 0.0
    if info["q"] != 0.2 and info["measure"] != "worst20":
        raise ValueError(f"_q applies only to worst20 variants, not {name!r}")
    return info


def parse_variant(name: str) -> tuple[int, float, float]:
    """'3obj_beta0.5' -> (3 objectives, beta scale 0.5, guard 0.9)."""
    i = variant_info(name)
    return i["n_obj"], i["scale"], i["guard"]


def data_paths(name: str) -> tuple[str, str, str]:
    data = os.path.join(ROOT, "data")
    return (os.path.join(data, f"{name}_network.csv"), os.path.join(data, f"{name}_demand.txt"),
            os.path.join(data, f"{name}_equity_ref.json"))


def load_instance(name: str):
    net_path, dem_path, ref_path = data_paths(name)
    net = load_network(net_path, dem_path)
    ref = None
    if os.path.exists(ref_path):
        with open(ref_path, encoding="utf-8") as f:
            ref = json.load(f)
    return net, ref, ref_path


def spec_for(net, ref: dict, scale: float, guard: float, measure: str = "theil", q: float = 0.2):
    return make_spec(net, default_beta(net) * scale, guard,
                     ref["ref_solution"]["routes"] if guard > 0 else None, PENALTY, measure, q)


def lower_bounds(net) -> tuple[float, float]:
    """(LB on ATT: demand-weighted street shortest path, LB on TRT: MST weight).  Any
    feasible route set covers all nodes with a connected union of links, so its
    TRT is at least the minimum spanning tree weight."""
    D = net.demand
    lb_att = float((D * net.dist).sum() / D.sum())
    seen, mst, heap = {0}, 0.0, [(t, v) for v, t in net.adj[0].items()]
    heapq.heapify(heap)
    while heap:
        t, v = heapq.heappop(heap)
        if v in seen:
            continue
        seen.add(v)
        mst += t
        for w, tw in net.adj[v].items():
            if w not in seen:
                heapq.heappush(heap, (tw, w))
    return lb_att, mst


def ev_record(ev, routes) -> dict:
    rec = {"att": ev.att, "trt": ev.trt, "d0": ev.d0, "d1": ev.d1, "d2": ev.d2, "d_un": ev.d_un}
    if ev.equity is not None:
        rec |= {"f3": ev.equity, "measure": ev.equity_measure, "theil": ev.theil,
                "f3_log": ev.f3_log, "atk2": ev.atk2, "abar": ev.abar, "worst20": ev.worst20,
                "f3_zone_contributions": ev.equity_contrib.tolist()}
    return rec | {"routes": routes}


# ---------------------------------------------------------------------- ref
def cmd_ref(a) -> None:
    net, _, ref_path = load_instance(a.name)
    cfg = NSGA2Config(pop_size=a.pop, generations=a.gens, seed=a.seed, n_routes=a.routes,
                      min_route_len=a.min_len, max_route_len=a.max_len, transfer_penalty=PENALTY,
                      workers=a.workers, verbose=False)
    _, front = NSGA2(net, cfg).run()
    best = front[0]
    spec = make_spec(net, None, 0.9, best.routes, PENALTY, "theil")
    ev = evaluate(best.routes, net, a.min_len, a.max_len, PENALTY, spec)
    rec = {
        "instance": a.name,
        "description": "Reference route set R_ref of the accessibility guard (docs/equity_objective.md): "
                       "the best-ATT solution of a standard 2-objective run. Node ids 0-based.",
        "transfer_penalty": PENALTY,
        "median_street_time": median_street_time(net),
        "beta": spec.beta,
        "ref_solution": {
            "source": {"objectives": "att,trt", "operators": "random", "seed": a.seed, "pop": a.pop,
                       "gens": a.gens, "routes": a.routes, "min_len": a.min_len, "max_len": a.max_len},
            "att": ev.att, "trt": ev.trt, "abar": ev.abar, "f3": ev.equity, "worst20": ev.worst20,
            "routes": best.routes,
        },
    }
    with open(ref_path, "w", encoding="utf-8", newline="\n") as f:
        json.dump(rec, f, indent=1)
        f.write("\n")
    print(f"{ref_path}: R_ref ATT {ev.att:.3f} TRT {ev.trt:.0f}  Abar {ev.abar:.2f}  f3 {ev.equity:.5f}  "
          f"beta {spec.beta:.5f} (median street time {rec['median_street_time']:g})")


# ---------------------------------------------------------------------- run
def run_one(task: dict) -> str:
    net, ref, _ = load_instance(task["name"])
    info = variant_info(task["variant"])
    n_obj, scale, guard = info["n_obj"], info["scale"], info["guard"]
    spec = spec_for(net, ref, scale, guard, info["measure"], info["q"]) if n_obj == 3 else None
    pop = info["pop"] or task["pop"]
    cfg = NSGA2Config(pop_size=pop, generations=task["gens"], seed=task["seed"],
                      n_routes=task["routes"], min_route_len=task["min_len"], max_route_len=task["max_len"],
                      transfer_penalty=PENALTY, equity=spec, workers=1, verbose=False)
    t0 = time.perf_counter()
    algo = NSGA2(net, cfg)
    _, front = algo.run()
    seconds = time.perf_counter() - t0
    rec = {
        "instance": task["name"], "variant": task["variant"], "seed": task["seed"], "seconds": seconds,
        "config": {k: task[k] for k in ("gens", "routes", "min_len", "max_len")}
                  | {"pop": pop, "objectives": n_obj, "measure": info["measure"] if spec else None,
                     "worst_q": info["q"] if spec and info["measure"] == "worst20" else None,
                     "beta": spec.beta if spec else None,
                     "guard": guard if spec else None, "abar_ref": spec.abar_ref if spec else None},
        "front": [ev_record(i.ev, i.routes) for i in front],
        "history": [{k: h[k] for k in ["generation", "feasible", "front_size", "best_att", "best_trt"]
                     + (["best_equity"] if spec else [])} for h in algo.history],
    }
    with open(task["path"], "w") as f:
        json.dump(rec, f)
    best = front[0].ev if front else None
    return (f"{task['name']} {task['variant']:14s} seed {task['seed']:3d}: {seconds:6.1f}s  front {len(front):3d}  "
            + (f"ATT {best.att:.3f} @ {best.trt:.0f}" if best else "no feasible front")
            + (f"  best f3 {(max if spec.maximise else min)(i.ev.equity for i in front):.5f}"
               if spec and front else ""))


def cmd_run(a) -> None:
    for v in a.variants:
        parse_variant(v)
    _, ref, ref_path = load_instance(a.name)
    if ref is None and any(parse_variant(v)[0] == 3 and parse_variant(v)[2] > 0 for v in a.variants):
        raise SystemExit(f"{ref_path} missing: run the 'ref' step first")
    os.makedirs(a.out, exist_ok=True)
    tasks = []
    for seed in parse_seeds(a.seeds):
        for v in a.variants:
            path = os.path.join(a.out, f"{v}_seed{seed}.json")
            if not os.path.exists(path):
                tasks.append({"name": a.name, "variant": v, "seed": seed, "path": path, "pop": a.pop,
                              "gens": a.gens, "routes": a.routes, "min_len": a.min_len, "max_len": a.max_len})
    if a.jobs <= 1:
        for t in tasks:
            print(run_one(t), flush=True)
        return
    with mp.Pool(min(a.jobs, len(tasks)) or 1) as pool:
        for line in pool.imap_unordered(run_one, tasks):
            print(line, flush=True)


# ------------------------------------------------------------------- report
class Scorer:
    """Re-evaluates stored route sets under a given spec (memoised)."""

    def __init__(self, net, ref, min_len, max_len):
        self.net, self.ref, self.min_len, self.max_len = net, ref, min_len, max_len
        self.specs, self.memo = {}, {}

    def spec(self, scale=1.0, guard=0.9):
        if (scale, guard) not in self.specs:
            self.specs[scale, guard] = spec_for(self.net, self.ref, scale, guard)
        return self.specs[scale, guard]

    def __call__(self, routes, scale=1.0, guard=0.9) -> dict:
        key = (tuple(sorted(min(tuple(r), tuple(r)[::-1]) for r in routes)), scale, guard)
        if key not in self.memo:
            ev = evaluate(routes, self.net, self.min_len, self.max_len, PENALTY, self.spec(scale, guard))
            spec = self.spec(scale, guard)
            acc = accessibility(assign_passengers(routes, self.net, PENALTY)[0], spec.opportunities, spec.beta)
            self.memo[key] = {"att": ev.att, "trt": ev.trt, "f3": ev.equity, "abar": ev.abar,
                              "theil": ev.theil, "f3log": ev.f3_log, "atk2": ev.atk2,
                              "worst20": ev.worst20, "shortfall": ev.guard_shortfall,
                              "feasible": ev.violation <= 1e-9,
                              "worst_q": {q: worst_served(acc, spec.population, q) for q in Q_GRID}}
        return self.memo[key]


def load_runs(folder: str) -> dict[str, dict[int, dict]]:
    runs: dict[str, dict[int, dict]] = {}
    for fn in sorted(os.listdir(folder)):
        if fn.endswith(".json") and "_seed" in fn:
            with open(os.path.join(folder, fn)) as f:
                r = json.load(f)
            runs.setdefault(r["variant"], {})[r["seed"]] = r
    return runs


def rho(x, y) -> tuple[float, float]:
    if len(x) < 3 or len(set(x)) < 2 or len(set(y)) < 2:
        return math.nan, math.nan
    r = spearmanr(x, y)
    return float(r.statistic), float(r.pvalue)


def fmt_p(p: float) -> str:
    return "–" if not math.isfinite(p) else ("< 0.0001" if p < 1e-4 else f"{p:.4f}")


def med(xs) -> float:
    xs = [x for x in xs if x is not None and math.isfinite(x)]
    return statistics.median(xs) if xs else math.nan


def mwu(x, y) -> float:
    if len(x) < 3 or len(y) < 3:
        return math.nan
    return float(mannwhitneyu(x, y, alternative="two-sided").pvalue)


def scored_fronts(runs, variant, seeds, score, scale, guard):
    """{seed: [scored point, ...]} for the stored fronts of ``variant`` under spec (scale, guard)."""
    return {s: [score(p["routes"], scale, guard) for p in runs[variant][s]["front"]]
            for s in seeds if s in runs.get(variant, {})}


def bin_table(f2, f3, width: float, lo: float) -> None:
    """Per ATT bin: per-seed minimum f3 (and that point's worst20 and TRT) of each formulation."""
    def per_seed(fronts, b, only_feasible):
        out = []
        for pts in fronts.values():
            inb = [p for p in pts if lo + b * width <= p["att"] < lo + (b + 1) * width
                   and (p["feasible"] or not only_feasible)]
            if inb:
                out.append(min(inb, key=lambda p: p["f3"]))
        return out
    nb = int(math.ceil((max(p["att"] for pts in list(f2.values()) + list(f3.values()) for p in pts) - lo) / width))
    print(f"| ATT bin | 2obj seeds (feasible) | 2obj min f3 | 2obj min f3, guard-feasible | 3obj seeds | "
          f"3obj min f3 | f3 gap | p (MWU, feasible 2obj vs 3obj) | worst20 2obj feas. / 3obj | "
          f"TRT 2obj feas. / 3obj |")
    print("|---" * 10 + "|")
    for b in range(nb):
        a2, a2f, a3 = per_seed(f2, b, False), per_seed(f2, b, True), per_seed(f3, b, False)
        if not (a2 or a3):
            continue
        m2, m2f, m3 = (med(p["f3"] for p in x) for x in (a2, a2f, a3))
        gap = (m2f - m3) / m2f if a2f and a3 else math.nan
        print(f"| {lo + b * width:.1f}–{lo + (b + 1) * width:.1f} | {len(a2)} ({len(a2f)}) | {m2:.5f} | "
              f"{m2f:.5f} | {len(a3)} | {m3:.5f} | {100 * gap:+.1f}% | "
              f"{fmt_p(mwu([p['f3'] for p in a2f], [p['f3'] for p in a3]))} | "
              f"{med(p['worst20'] for p in a2f):.1f} / {med(p['worst20'] for p in a3):.1f} | "
              f"{med(p['trt'] for p in a2f):.0f} / {med(p['trt'] for p in a3):.0f} |")


def matched_gap(f2: dict, f3: dict, width: float, lo: float) -> float:
    """Median over seeds and ATT bins (both formulations present, 2obj guard-feasible) of
    the relative f3 reduction of the 3obj minimum against the 2obj minimum."""
    gaps = []
    for s in f3:
        for b in range(200):
            lo_b, hi_b = lo + b * width, lo + (b + 1) * width
            m3 = [p["f3"] for p in f3[s] if lo_b <= p["att"] < hi_b]
            m2 = [p["f3"] for p in f2.get(s, []) if lo_b <= p["att"] < hi_b and p["feasible"]]
            if m3 and m2:
                gaps.append((min(m2) - min(m3)) / min(m2))
    return med(gaps)


def nondominated_2d(pts, kx: str, ky: str) -> list[dict]:
    """Points not dominated in (kx, ky) alone, sorted by kx."""
    out, best = [], math.inf
    for p in sorted(pts, key=lambda p: (p[kx], p[ky])):
        if p[ky] < best:
            out.append(p)
            best = p[ky]
    return out


def free_equity(f2: dict, f3: dict, att_tol: float = 0.0, trt_tol: float = 0.0) -> tuple[int, int, float]:
    """For every guard-feasible 2obj point: the lowest f3 among 3obj points of the same seed with
    ATT <= att * (1 + att_tol) and TRT <= trt * (1 + trt_tol).  Returns (points with such a 3obj
    point, points, median relative f3 reduction over those points)."""
    hits, total, red = 0, 0, []
    for s in f3:
        for p in f2.get(s, []):
            if not p["feasible"]:
                continue
            total += 1
            cands = [q["f3"] for q in f3[s] if q["att"] <= p["att"] * (1 + att_tol) + 1e-9
                     and q["trt"] <= p["trt"] * (1 + trt_tol) + 1e-9]
            if cands:
                hits += 1
                red.append((p["f3"] - min(cands)) / p["f3"])
    return hits, total, med(red)


def cmd_report(a) -> None:
    if spearmanr is None:
        raise SystemExit("the report needs scipy (spearmanr, mannwhitneyu)")
    net, ref, ref_path = load_instance(a.name)
    runs = load_runs(a.folder)
    any_run = next(iter(next(iter(runs.values())).values()))
    cfg = any_run["config"]
    score = Scorer(net, ref, cfg["min_len"], cfg["max_len"])
    s0 = score.spec()
    lb_att, mst = lower_bounds(net)
    width, lo = a.bin_width, math.floor(lb_att * 2) / 2

    # ---- 0. instance and reference
    rr = score(ref["ref_solution"]["routes"])
    print(f"## {a.name}: {net.n} zones, {cfg['routes']} routes, {cfg['min_len']}–{cfg['max_len']} stops, "
          f"pop {cfg['pop']}, {cfg['gens']} generations\n")
    print(f"- median street time {median_street_time(net):g} -> beta = ln 2 / median = {s0.beta:.5f}")
    print(f"- lower bounds: ATT {lb_att:.4f}, TRT (MST) {mst:g}")
    print("\n| Route set | ATT | TRT | Abar | Abar / Abar_ref | f3 | worst20 | worst20 / Abar | guard 0.9 |")
    print("|---|---|---|---|---|---|---|---|---|")
    rows = [("R_ref (2obj seed 1 best ATT)", ref["ref_solution"]["routes"])]
    if a.name == "mandl":
        rows.append(("Mumford (2013) Table III, 6 routes, best passenger",
                     [[int(x) - 1 for x in r.split("-")] for r in MUMFORD13_MANDL6_PASSENGER]))
    for label, routes in rows:
        p = score(routes)
        print(f"| {label} | {p['att']:.3f} | {p['trt']:.0f} | {p['abar']:.2f} | {p['abar'] / s0.abar_ref:.4f} | "
              f"{p['f3']:.5f} | {p['worst20']:.2f} | {p['worst20'] / p['abar']:.3f} | "
              f"{'pass' if p['shortfall'] == 0 else 'fail'} |")
    assert abs(rr["abar"] - s0.abar_ref) < 1e-9

    seeds = sorted(set(runs.get("2obj", {})) & set(runs.get("3obj", {})))
    f2 = scored_fronts(runs, "2obj", seeds, score, 1.0, 0.9)
    f3 = scored_fronts(runs, "3obj", seeds, score, 1.0, 0.9)
    for s in seeds:          # stored 3obj values must match the re-evaluation
        for stored, p in zip(runs["3obj"][s]["front"], f3[s]):
            assert abs(stored["f3"] - p["f3"]) < 1e-12 and p["feasible"]

    # ---- 1. conflict check
    print(f"\n### 1. Conflict check: Spearman rho on the final fronts (seeds {seeds[0]}–{seeds[-1]})\n")
    print("| Seed | 3obj front | rho(ATT, f3) | p | rho(TRT, f3) | rho(ATT, TRT) | rho(ATT, worst20) "
          "| 2obj front | 2obj rho(ATT, f3) |")
    print("|---" * 9 + "|")
    stats = []
    for s in seeds:
        P, Q = f3[s], f2[s]
        r_af, p_af = rho([p["att"] for p in P], [p["f3"] for p in P])
        r_tf, _ = rho([p["trt"] for p in P], [p["f3"] for p in P])
        r_at, _ = rho([p["att"] for p in P], [p["trt"] for p in P])
        r_aw, _ = rho([p["att"] for p in P], [p["worst20"] for p in P])
        r2, _ = rho([p["att"] for p in Q], [p["f3"] for p in Q])
        stats.append((r_af, r_tf, r_at, r_aw, r2))
        print(f"| {s} | {len(P)} | {r_af:+.3f} | {fmt_p(p_af)} | {r_tf:+.3f} | {r_at:+.3f} | {r_aw:+.3f} | "
              f"{len(Q)} | {r2:+.3f} |")
    allP = [p for s in seeds for p in f3[s]]
    allQ = [p for s in seeds for p in f2[s]]
    pooled = [rho([p["att"] for p in X], [p[k] for p in X]) for X, k in
              ((allP, "f3"), (allP, "trt"), (allP, "worst20"), (allQ, "f3"))]
    print(f"| median | {med(len(f3[s]) for s in seeds):.0f} | {med(x[0] for x in stats):+.3f} | | "
          f"{med(x[1] for x in stats):+.3f} | {med(x[2] for x in stats):+.3f} | {med(x[3] for x in stats):+.3f} | "
          f"{med(len(f2[s]) for s in seeds):.0f} | {med(x[4] for x in stats):+.3f} |")
    print(f"\nPooled 3obj points ({len(allP)}): rho(ATT, f3) {pooled[0][0]:+.3f} (p {fmt_p(pooled[0][1])}), "
          f"rho(ATT, TRT) {pooled[1][0]:+.3f}, rho(ATT, worst20) {pooled[2][0]:+.3f}. "
          f"Pooled 2obj points ({len(allQ)}): rho(ATT, f3) {pooled[3][0]:+.3f} (p {fmt_p(pooled[3][1])}).")

    print("\nPoints of each 3obj front that are non-dominated in (ATT, f3) alone, ignoring TRT. If ATT and "
          "f3 did not conflict this set would be a single point.\n")
    print("| Seed | (ATT, f3) non-dominated | ATT range | f3 range | TRT range | f3 at best ATT | ATT at best f3 |")
    print("|---" * 7 + "|")
    for s in seeds:
        nd = nondominated_2d(f3[s], "att", "f3")
        print(f"| {s} | {len(nd)} | {nd[0]['att']:.3f}–{nd[-1]['att']:.3f} | {nd[-1]['f3']:.5f}–{nd[0]['f3']:.5f} | "
              f"{min(p['trt'] for p in nd):.0f}–{max(p['trt'] for p in nd):.0f} | {nd[0]['f3']:.5f} | {nd[-1]['att']:.3f} |")
    nd_all = nondominated_2d(allP, "att", "f3")
    print(f"| pooled | {len(nd_all)} | {nd_all[0]['att']:.3f}–{nd_all[-1]['att']:.3f} | "
          f"{nd_all[-1]['f3']:.5f}–{nd_all[0]['f3']:.5f} | {min(p['trt'] for p in nd_all):.0f}–"
          f"{max(p['trt'] for p in nd_all):.0f} | {nd_all[0]['f3']:.5f} | {nd_all[-1]['att']:.3f} |")
    print("\nPooled 3obj points by TRT band: Spearman rho(ATT, f3) within the band (TRT held roughly fixed).\n")
    print("| TRT band | points | rho(ATT, f3) | p |")
    print("|---|---|---|---|")
    if a.trt_bands:
        edges = [0.0] + [float(x) for x in a.trt_bands.split(",")] + [math.inf]
    else:       # six bands with equal numbers of points
        trts = sorted(p["trt"] for p in allP)
        edges = [0.0] + sorted({trts[len(trts) * k // 6] for k in range(1, 6)}) + [math.inf]
    for lo_t, hi_t in zip(edges, edges[1:]):
        band = [p for p in allP if lo_t <= p["trt"] < hi_t]
        if len(band) >= 5:
            r, pv = rho([p["att"] for p in band], [p["f3"] for p in band])
            label = f"{lo_t:g}–{hi_t:g}" if lo_t > 0 and hi_t < math.inf else (
                f"< {hi_t:g}" if hi_t < math.inf else f">= {lo_t:g}")
            print(f"| {label} | {len(band)} | {r:+.3f} | {fmt_p(pv)} |")

    # ---- 2. standard vs proposed
    hv_pts = allP + [p for p in allQ if p["feasible"]]
    covering = tuple(1.1 * max(p[k] for p in hv_pts) for k in ("att", "trt", "f3"))
    ideal = (lb_att, mst, 0.0)
    stored = (ref or {}).get("hv3")
    hv_ref = tuple(stored["ref"]) if stored and not a.store_hv_ref else covering
    if a.store_hv_ref:
        ref["hv3"] = {"ideal": list(ideal), "ref": list(covering),
                      "rule": "ideal = (LB_ATT, MST weight, 0); ref = 1.1 x worst ATT, TRT, f3 over the "
                              f"3obj fronts and guard-feasible 2obj fronts of {a.folder} (seeds "
                              f"{seeds[0]}-{seeds[-1]}, default beta, guard 0.9)"}
        with open(ref_path, "w", encoding="utf-8", newline="\n") as f:
            json.dump(ref, f, indent=1)
            f.write("\n")
        print(f"\n(stored the covering HV reference in {ref_path})")
    outside = sum(not all(x < r for x, r in zip((p["att"], p["trt"], p["f3"]), hv_ref)) for p in hv_pts)

    def hv(pts):
        return hypervolume_3d(normalise([(p["att"], p["trt"], p["f3"]) for p in pts], ideal, hv_ref), (1, 1, 1))

    print("\n### 2. Standard (2obj) vs proposed (3obj) formulation\n")
    print(f"Normalised 3-D HV: ideal {tuple(round(x, 4) for x in ideal)} -> 0, reference "
          f"({hv_ref[0]:.4f}, {hv_ref[1]:.2f}, {hv_ref[2]:.6f}) -> 1; {outside} scored points outside. "
          f"2obj fronts are scored with their guard-feasible points only.\n")
    print("| Seed | 2obj front | 2obj guard-feasible | 2obj ATT range | 2obj f3 range (feasible) | 3obj front "
          "| 3obj ATT range | 3obj f3 range | 3obj TRT range | HV 2obj | HV 3obj |")
    print("|---" * 11 + "|")
    hv2, hv3 = [], []
    for s in seeds:
        Q, Qf, P = f2[s], [p for p in f2[s] if p["feasible"]], f3[s]
        hv2.append(hv(Qf))
        hv3.append(hv(P))
        print(f"| {s} | {len(Q)} | {len(Qf)} | {min(p['att'] for p in Q):.3f}–{max(p['att'] for p in Q):.3f} | "
              f"{min(p['f3'] for p in Qf):.5f}–{max(p['f3'] for p in Qf):.5f} | {len(P)} | "
              f"{min(p['att'] for p in P):.3f}–{max(p['att'] for p in P):.3f} | "
              f"{min(p['f3'] for p in P):.5f}–{max(p['f3'] for p in P):.5f} | "
              f"{min(p['trt'] for p in P):.0f}–{max(p['trt'] for p in P):.0f} | {hv2[-1]:.4f} | {hv3[-1]:.4f} |")
    print(f"\nMedian HV 2obj {med(hv2):.4f}, 3obj {med(hv3):.4f} ({100 * (med(hv3) / med(hv2) - 1):+.1f}%), "
          f"Mann-Whitney p = {fmt_p(mwu(hv2, hv3))}.")
    worst_guard = [p for p in allQ if not p["feasible"]]
    if worst_guard:
        print(f"2obj points failing the 0.9 guard: {len(worst_guard)} of {len(allQ)}; their ATT "
              f"{min(p['att'] for p in worst_guard):.3f}–{max(p['att'] for p in worst_guard):.3f}, "
              f"Abar/Abar_ref {min(p['abar'] for p in worst_guard) / s0.abar_ref:.3f}–"
              f"{max(p['abar'] for p in worst_guard) / s0.abar_ref:.3f}.")
    feas2 = [p for p in allQ if p["feasible"]]
    print(f"Abar / Abar_ref: 2obj guard-feasible {min(p['abar'] for p in feas2) / s0.abar_ref:.3f}–"
          f"{max(p['abar'] for p in feas2) / s0.abar_ref:.3f}, 3obj {min(p['abar'] for p in allP) / s0.abar_ref:.3f}–"
          f"{max(p['abar'] for p in allP) / s0.abar_ref:.3f}.")
    dominated = sum(any(q["att"] <= p["att"] and q["trt"] <= p["trt"] and q["f3"] <= p["f3"]
                        and (q["att"], q["trt"], q["f3"]) != (p["att"], p["trt"], p["f3"]) for q in f3[s])
                    for s in seeds for p in f2[s] if p["feasible"])
    print(f"Guard-feasible 2obj points dominated in (ATT, TRT, f3) by the 3obj front of the same seed: "
          f"{dominated} of {len(feas2)}.")
    for att_tol, trt_tol in ((0.0, 0.0), (0.01, 0.05)):
        hits, total, red = free_equity(f2, f3, att_tol, trt_tol)
        print(f"2obj guard-feasible points with a same-seed 3obj point at ATT <= {100 * (1 + att_tol):g}% and "
              f"TRT <= {100 * (1 + trt_tol):g}% of theirs: {hits} of {total}; median f3 reduction there "
              f"{100 * red:.1f}%.")
    ref2, source = HV2_REF.get(a.name), "fixed, HV2_REF"
    if ref2 is None:
        ref2 = (round(1.1 * max(p["att"] for p in allP + allQ), 4), round(1.1 * max(p["trt"] for p in allP + allQ), 2))
        source = "1.1 x worst over these fronts"
    if ref2:
        h2 = [hypervolume_2d([(p["att"], p["trt"]) for p in f2[s]], ref2) for s in seeds]
        h2f = [hypervolume_2d([(p["att"], p["trt"]) for p in f2[s] if p["feasible"]], ref2) for s in seeds]
        h3 = [hypervolume_2d([(p["att"], p["trt"]) for p in f3[s]], ref2) for s in seeds]
        print(f"\n2-D (ATT, TRT) HV, reference {ref2} ({source}), median over seeds: 2obj {med(h2):.1f}, "
              f"2obj guard-feasible points {med(h2f):.1f}, 3obj {med(h3):.1f} "
              f"(3obj vs 2obj guard-feasible {100 * (med(h3) / med(h2f) - 1):+.1f}%, p = {fmt_p(mwu(h2f, h3))}).")
    for label, F in (("2obj", f2), ("2obj guard-feasible", {s: [p for p in f2[s] if p["feasible"]] for s in seeds}),
                     ("3obj", f3)):
        ba = [min(p["att"] for p in F[s]) for s in seeds]
        bt = [min(p["trt"] for p in F[s]) for s in seeds]
        print(f"{label}: best ATT median {med(ba):.3f} (range {min(ba):.3f}–{max(ba):.3f}); "
              f"best TRT median {med(bt):.0f} (range {min(bt):.0f}–{max(bt):.0f})")
    print()
    print(f"Per ATT bin of width {width}: per-seed minimum f3, median over seeds; f3 gap = "
          f"(2obj feasible - 3obj) / 2obj feasible.\n")
    bin_table(f2, f3, width, lo)
    print(f"\nMedian matched-ATT f3 reduction (seed by seed, bins where both exist): "
          f"{100 * matched_gap(f2, f3, width, lo):.1f}%")

    w_ref = rr["worst20"]
    print(f"Levelling up or down? The minimum-f3 point of each 3obj front against R_ref (Abar {rr['abar']:.1f}, "
          f"worst20 {w_ref:.1f}), and the best worst20 each formulation reaches.\n")
    print("| Seed | min-f3 point: ATT | TRT | f3 | f3 / f3(R_ref) | Abar / Abar_ref | worst20 / worst20(R_ref) "
          "| best worst20 / worst20(R_ref): 2obj | 3obj |")
    print("|---" * 9 + "|")
    for s in seeds:
        b = min(f3[s], key=lambda p: p["f3"])
        print(f"| {s} | {b['att']:.3f} | {b['trt']:.0f} | {b['f3']:.5f} | {b['f3'] / rr['f3']:.3f} | "
              f"{b['abar'] / rr['abar']:.3f} | {b['worst20'] / w_ref:.3f} | "
              f"{max(p['worst20'] for p in f2[s]) / w_ref:.3f} | {max(p['worst20'] for p in f3[s]) / w_ref:.3f} |")
    print()

    hist = {s: runs["3obj"][s]["history"] for s in seeds}
    gens = [g for g in (25, 50, 100, 150, 200, 250, 300, 400, 500, 1000) if g <= cfg["gens"]]
    print("Best f3 on the 3obj front by generation (median over seeds; range):\n")
    print("| Generation | " + " | ".join(str(g) for g in gens) + " |")
    print("|---" * (len(gens) + 1) + "|")
    vals = [[hist[s][g]["best_equity"] for s in seeds] for g in gens]
    print("| best f3 | " + " | ".join(f"{med(v):.5f} ({min(v):.5f}–{max(v):.5f})" for v in vals) + " |")

    # ---- 3. plot
    if a.plot:
        from tndp.plots import plot_equity_tradeoff
        plot_equity_tradeoff([(p["att"], p["trt"], p["f3"], p["worst20"]) for p in allP], a.plot,
                             comparison=[(p["att"], p["trt"], p["f3"], p["worst20"]) for p in allQ],
                             title=f"{a.name.capitalize()}: ATT against equity, final fronts of "
                                   f"{len(seeds)} seeds")
        print(f"\n(plot: {a.plot})")

    # ---- 4. sensitivity
    sens = [v for v in ("3obj", "3obj_beta0.5", "3obj_beta2", "3obj_guard0.8", "3obj_guard1.0") if v in runs]
    sseeds = sorted(set.intersection(*(set(runs[v]) for v in sens)) & set(runs["2obj"]))
    if len(sens) > 1 and sseeds:
        print(f"\n### 4. Sensitivity (seeds {sseeds[0]}–{sseeds[-1]}); 2obj fronts re-scored with each "
              f"variant's beta and guard\n")
        print("| Variant | beta | guard | Abar_ref | front (median) | rho(ATT, f3) per seed | ATT range | TRT range "
              "| f3 range | worst20 range | 2obj points guard-feasible | matched-ATT f3 reduction |")
        print("|---" * 12 + "|")
        for v in sens:
            _, scale, guard = parse_variant(v)
            sp = score.spec(scale, guard)
            P = scored_fronts(runs, v, sseeds, score, scale, guard)
            Q = scored_fronts(runs, "2obj", sseeds, score, scale, guard)
            allv = [p for s in sseeds for p in P[s]]
            allq = [p for s in sseeds for p in Q[s]]
            rhos = ", ".join(f"{rho([p['att'] for p in P[s]], [p['f3'] for p in P[s]])[0]:+.2f}" for s in sseeds)
            print(f"| {v} | {sp.beta:.4f} | {guard:g} | {sp.abar_ref:.1f} | {med(len(P[s]) for s in sseeds):.0f} | "
                  f"{rhos} | {min(p['att'] for p in allv):.3f}–{max(p['att'] for p in allv):.3f} | "
                  f"{min(p['trt'] for p in allv):.0f}–{max(p['trt'] for p in allv):.0f} | "
                  f"{min(p['f3'] for p in allv):.5f}–{max(p['f3'] for p in allv):.5f} | "
                  f"{min(p['worst20'] for p in allv):.1f}–{max(p['worst20'] for p in allv):.1f} | "
                  f"{sum(p['feasible'] for p in allq)} / {len(allq)} | {100 * matched_gap(Q, P, width, lo):.1f}% |")
        pool = [p["routes"] for s in seeds for v in ("2obj", "3obj") for p in runs[v][s]["front"]]
        base = [score(r)["f3"] for r in pool]
        print(f"\nDoes beta change the ranking? Spearman rho between f3 at the default beta and at another beta, "
              f"over the {len(pool)} route sets of all 2obj and 3obj fronts (seeds {seeds[0]}–{seeds[-1]}):")
        for scale in (0.5, 2.0):
            other = [score(r, scale, 0.9)["f3"] for r in pool]
            print(f"- beta x {scale:g}: rho {rho(base, other)[0]:+.3f}")


def ede_pct(delta: float) -> float:
    """A difference in f3_log as the % difference of the equally-distributed equivalent
    accessibility EDE = exp(f3_log)."""
    return 100.0 * (math.exp(delta) - 1.0)


def trt_edges(pts, bands: str | None) -> list[float]:
    if bands:
        return [0.0] + [float(x) for x in bands.split(",")] + [math.inf]
    trts = sorted(p["trt"] for p in pts)
    return [0.0] + sorted({trts[len(trts) * k // 6] for k in range(1, 6)}) + [math.inf]


def band_label(lo_t: float, hi_t: float) -> str:
    if lo_t > 0 and hi_t < math.inf:
        return f"{lo_t:g}–{hi_t:g}"
    return f"< {hi_t:g}" if hi_t < math.inf else f">= {lo_t:g}"


def within_band_rho(pts, edges, ky="f3log") -> list[tuple[str, int, float, float]]:
    out = []
    for lo_t, hi_t in zip(edges, edges[1:]):
        band = [p for p in pts if lo_t <= p["trt"] < hi_t]
        if len(band) >= 5:
            r, pv = rho([p["att"] for p in band], [p[ky] for p in band])
            out.append((band_label(lo_t, hi_t), len(band), r, pv))
    return out


def log_view(pts):
    """Copies with g = -f3_log (the minimised form) for the generic 2-D helpers."""
    return [dict(p, g=-p["f3log"]) for p in pts]


def cmd_report_log(a) -> None:
    if spearmanr is None:
        raise SystemExit("the report needs scipy (spearmanr, mannwhitneyu)")
    net, ref, ref_path = load_instance(a.name)
    runs = load_runs(a.folder)
    for need in ("2obj", "3obj_log"):
        if need not in runs:
            raise SystemExit(f"{a.folder}: no {need} runs")
    cfg = runs["3obj_log"][min(runs["3obj_log"])]["config"]
    score = Scorer(net, ref, cfg["min_len"], cfg["max_len"])
    s0 = score.spec(1.0, 0.9)
    lb_att, mst = lower_bounds(net)
    width, lo = a.bin_width, math.floor(lb_att * 2) / 2
    ub = log_mean(accessibility_upper_bound(net, s0.opportunities, s0.beta), s0.population)[0]
    seeds = sorted(set(runs["2obj"]) & set(runs["3obj_log"]))
    names = [v for v in ("2obj", "3obj", "3obj_pop200", "3obj_log", "3obj_log_pop200") if v in runs]
    # Scored with guard 0.9 only to flag points that would fail it; f3_log, Theil, Abar and
    # worst20 do not depend on the guard.
    V = {v: scored_fronts(runs, v, seeds, score, 1.0, 0.9) for v in names}
    label = {"2obj": "2obj", "3obj": "Theil, pop 100", "3obj_pop200": "Theil, pop 200",
             "3obj_log": "log, pop 100", "3obj_log_pop200": "log, pop 200"}
    rr = score(ref["ref_solution"]["routes"])
    L = V["3obj_log"]

    # ---- 0. reference
    print(f"## {a.name}: f3_log experiment, {cfg['routes']} routes, {cfg['min_len']}–{cfg['max_len']} stops, "
          f"{cfg['gens']} generations, seeds {seeds[0]}–{seeds[-1]}\n")
    print(f"- beta {s0.beta:.5f}; f3_log upper bound (street times, no transfers) {ub:.5f}, "
          f"EDE {math.exp(ub):.1f}; R_ref reaches {100 * math.exp(rr['f3log'] - ub):.1f}% of that EDE")
    print("\n| Route set | ATT | TRT | f3_log | EDE | Theil | Abar | worst20 | worst20 / Abar |")
    print("|---|---|---|---|---|---|---|---|---|")
    rows = [("R_ref", ref["ref_solution"]["routes"])]
    if a.name == "mandl":
        rows.append(("Mumford (2013) Table III, 6 routes, best passenger",
                     [[int(x) - 1 for x in r.split("-")] for r in MUMFORD13_MANDL6_PASSENGER]))
    for lab, routes in rows:
        q = score(routes)
        print(f"| {lab} | {q['att']:.3f} | {q['trt']:.0f} | {q['f3log']:.5f} | {math.exp(q['f3log']):.1f} | "
              f"{q['theil']:.5f} | {q['abar']:.1f} | {q['worst20']:.1f} | {q['worst20'] / q['abar']:.3f} |")

    # ---- 1. conflict
    print(f"\n### 1. Conflict check on the log fronts (pop 100). f3_log is maximised, so a POSITIVE "
          f"rho(ATT, f3_log) is a conflict (lower ATT goes with lower f3_log).\n")
    print("| Seed | Front | rho(ATT, f3_log) | p | rho(TRT, f3_log) | rho(ATT, TRT) | rho(f3_log, worst20) "
          "| rho(f3_log, Theil) | best-ATT point is the best-f3_log point |")
    print("|---" * 9 + "|")
    st = []
    for sd in seeds:
        P = L[sd]
        r1, p1 = rho([q["att"] for q in P], [q["f3log"] for q in P])
        r2, _ = rho([q["trt"] for q in P], [q["f3log"] for q in P])
        r3, _ = rho([q["att"] for q in P], [q["trt"] for q in P])
        r4, _ = rho([q["f3log"] for q in P], [q["worst20"] for q in P])
        r5, _ = rho([q["f3log"] for q in P], [q["theil"] for q in P])
        same = min(P, key=lambda q: (q["att"], -q["f3log"])) is max(P, key=lambda q: (q["f3log"], -q["att"]))
        st.append((len(P), r1, r2, r3, r4, r5, same))
        print(f"| {sd} | {len(P)} | {r1:+.3f} | {fmt_p(p1)} | {r2:+.3f} | {r3:+.3f} | {r4:+.3f} | {r5:+.3f} | "
              f"{'yes' if same else 'no'} |")
    print(f"| median | {med(x[0] for x in st):.0f} | {med(x[1] for x in st):+.3f} | | {med(x[2] for x in st):+.3f} | "
          f"{med(x[3] for x in st):+.3f} | {med(x[4] for x in st):+.3f} | {med(x[5] for x in st):+.3f} | "
          f"{sum(x[6] for x in st)} of {len(st)} |")
    for v in ("3obj_log", "3obj_log_pop200"):
        if v not in V:
            continue
        pts = [q for sd in V[v] for q in V[v][sd]]
        edges = trt_edges(pts, a.trt_bands)
        print(f"\nWithin TRT bands, pooled {label[v]} points (rho(ATT, f3_log); positive = conflict):\n")
        print("| TRT band | Points | rho(ATT, f3_log) | p |")
        print("|---|---|---|---|")
        for lab, n, r, pv in within_band_rho(pts, edges):
            print(f"| {lab} | {n} | {r:+.3f} | {fmt_p(pv)} |")
        print(f"\nPoints non-dominated in (ATT, f3_log) alone, ignoring TRT ({label[v]}): a single point means "
              f"no ATT-f3_log trade-off.\n")
        print("| Seed | Points | ATT range | f3_log range | EDE spread | TRT range |")
        print("|---|---|---|---|---|---|")
        for sd in seeds:
            if sd not in V[v]:
                continue
            nd = nondominated_2d(log_view(V[v][sd]), "att", "g")
            print(f"| {sd} | {len(nd)} | {nd[0]['att']:.3f}–{nd[-1]['att']:.3f} | "
                  f"{nd[0]['f3log']:.5f}–{nd[-1]['f3log']:.5f} | {ede_pct(nd[-1]['f3log'] - nd[0]['f3log']):.2f}% | "
                  f"{min(q['trt'] for q in nd):.0f}–{max(q['trt'] for q in nd):.0f} |")

    # ---- 2. standard vs proposed
    pooled = [q for v in ("2obj", "3obj_log", "3obj_log_pop200") if v in V for sd in V[v] for q in V[v][sd]]
    worst_g = max(-q["f3log"] for q in pooled)
    covering = (1.1 * max(q["att"] for q in pooled), 1.1 * max(q["trt"] for q in pooled),
                worst_g + 0.1 * (worst_g + ub))
    ideal = (lb_att, mst, -ub)
    stored = (ref or {}).get("hv3_log")
    hv_ref = tuple(stored["ref"]) if stored and not a.store_hv_ref else covering
    if a.store_hv_ref:
        ref["hv3_log"] = {"ideal": list(ideal), "ref": list(covering),
                          "rule": "objectives (ATT, TRT, -f3_log); ideal = (LB_ATT, MST weight, -f3_log upper "
                                  "bound with street times); ref = 1.1 x worst ATT and TRT, worst -f3_log + 0.1 x "
                                  f"(worst - ideal), over the 2obj and log fronts of {a.folder}"}
        with open(ref_path, "w", encoding="utf-8", newline="\n") as f:
            json.dump(ref, f, indent=1)
            f.write("\n")
        print(f"\n(stored the covering f3_log HV reference in {ref_path})")

    def hv_log(pts):
        return hypervolume_3d(normalise([(q["att"], q["trt"], -q["f3log"]) for q in pts], ideal, hv_ref), (1, 1, 1))

    t3 = (ref or {}).get("hv3")

    def hv_theil(pts):      # Theil space: only points that pass the 0.9 guard are feasible there
        if not t3:
            return math.nan
        return hypervolume_3d(normalise([(q["att"], q["trt"], q["theil"]) for q in pts if q["feasible"]],
                                        t3["ideal"], t3["ref"]), (1, 1, 1))

    ref2, src2 = HV2_REF.get(a.name), "fixed, HV2_REF"
    if ref2 is None:
        ref2 = (round(1.1 * max(q["att"] for q in pooled), 4), round(1.1 * max(q["trt"] for q in pooled), 2))
        src2 = "1.1 x worst over the 2obj and log fronts"
    out_log = sum(not all(x < r for x, r in zip((q["att"], q["trt"], -q["f3log"]), hv_ref)) for q in pooled)
    print(f"\n### 2. Standard (2obj) vs proposed (log)\n")
    print(f"f3_log 3-D HV on (ATT, TRT, -f3_log): ideal ({ideal[0]:.4f}, {ideal[1]:g}, {ideal[2]:.5f}) -> 0, "
          f"reference ({hv_ref[0]:.4f}, {hv_ref[1]:.2f}, {hv_ref[2]:.5f}) -> 1; {out_log} points outside. The guard "
          f"is off, so every 2obj point is feasible here.\n")
    print("| Seed | 2obj HV_log | log pop 100 HV_log | log pop 200 HV_log | Theil pop 100 HV_log |")
    print("|---|---|---|---|---|")
    H = {v: [hv_log(V[v][sd]) for sd in seeds if sd in V[v]] for v in V}
    for k, sd in enumerate(seeds):
        cells = [f"{H[v][k]:.4f}" if v in H and k < len(H[v]) else "–" for v in ("2obj", "3obj_log",
                                                                                 "3obj_log_pop200", "3obj")]
        print(f"| {sd} | " + " | ".join(cells) + " |")
    print(f"\nMedian HV_log: 2obj {med(H['2obj']):.4f}, log pop 100 {med(H['3obj_log']):.4f} "
          f"({100 * (med(H['3obj_log']) / med(H['2obj']) - 1):+.1f}%, p = {fmt_p(mwu(H['2obj'], H['3obj_log']))})"
          + (f", log pop 200 {med(H['3obj_log_pop200']):.4f}" if "3obj_log_pop200" in H else "")
          + (f", Theil pop 100 {med(H['3obj']):.4f}" if "3obj" in H else "") + ".")

    print(f"\nPer ATT bin of width {width}: per-seed maximum f3_log, median over seeds; EDE gain = "
          f"exp(log - 2obj) - 1.\n")
    print("| ATT bin | 2obj seeds | 2obj max f3_log | log seeds | log max f3_log | EDE gain | p (MWU) "
          "| worst20 2obj / log | TRT 2obj / log |")
    print("|---" * 9 + "|")
    nb = int(math.ceil((max(q["att"] for q in pooled) - lo) / width))
    gains = []
    for b in range(nb):
        lo_b, hi_b = lo + b * width, lo + (b + 1) * width

        def best_in(fronts):
            out = {}
            for sd, pts in fronts.items():
                inb = [q for q in pts if lo_b <= q["att"] < hi_b]
                if inb:
                    out[sd] = max(inb, key=lambda q: q["f3log"])
            return out
        b2, b3 = best_in(V["2obj"]), best_in(L)
        if not (b2 or b3):
            continue
        gains += [b3[sd]["f3log"] - b2[sd]["f3log"] for sd in b3 if sd in b2]
        m2, m3 = med(q["f3log"] for q in b2.values()), med(q["f3log"] for q in b3.values())
        print(f"| {lo_b:.1f}–{hi_b:.1f} | {len(b2)} | {m2:.5f} | {len(b3)} | {m3:.5f} | "
              f"{ede_pct(m3 - m2) if b2 and b3 else math.nan:+.2f}% | "
              f"{fmt_p(mwu([q['f3log'] for q in b2.values()], [q['f3log'] for q in b3.values()]))} | "
              f"{med(q['worst20'] for q in b2.values()):.1f} / {med(q['worst20'] for q in b3.values()):.1f} | "
              f"{med(q['trt'] for q in b2.values()):.0f} / {med(q['trt'] for q in b3.values()):.0f} |")
    print(f"\nMedian matched-ATT EDE gain, seed by seed over bins where both exist: {ede_pct(med(gains)):+.2f}%")
    for att_tol, trt_tol in ((0.0, 0.0), (0.01, 0.05)):
        hits, tot, gl = 0, 0, []
        for sd in seeds:
            for q in V["2obj"][sd]:
                tot += 1
                c = [r["f3log"] for r in L[sd] if r["att"] <= q["att"] * (1 + att_tol) + 1e-9
                     and r["trt"] <= q["trt"] * (1 + trt_tol) + 1e-9]
                if c:
                    hits += 1
                    gl.append(max(c) - q["f3log"])
        print(f"2obj points with a same-seed log point at ATT <= {100 * (1 + att_tol):g}% and TRT <= "
              f"{100 * (1 + trt_tol):g}% of theirs: {hits} of {tot}; median EDE gain there {ede_pct(med(gl)):+.2f}%"
              f" (share with a gain > 0: {sum(g > 1e-12 for g in gl)} of {len(gl)})")

    # ---- 3. worst-served
    w_ref = rr["worst20"]
    print(f"\n### 3. Does the best-equity network lift the worst-served 20%? (R_ref: worst20 {w_ref:.1f}, "
          f"Abar {rr['abar']:.1f}, Theil {rr['theil']:.5f}, f3_log {rr['f3log']:.5f})\n")
    print("| Seed | best-f3_log network: ATT | TRT | EDE vs R_ref | Theil / R_ref | Abar / R_ref | worst20 / R_ref "
          "| passes 0.9 guard | best worst20 / R_ref: 2obj | Theil | log | log pop 200 |")
    print("|---" * 12 + "|")
    lifts = []
    for sd in seeds:
        b = max(L[sd], key=lambda q: q["f3log"])
        lifts.append(b["worst20"] / w_ref)
        bw = [max(q["worst20"] for q in V[v][sd]) / w_ref if v in V and sd in V[v] else math.nan
              for v in ("2obj", "3obj", "3obj_log", "3obj_log_pop200")]
        print(f"| {sd} | {b['att']:.3f} | {b['trt']:.0f} | {ede_pct(b['f3log'] - rr['f3log']):+.2f}% | "
              f"{b['theil'] / rr['theil']:.3f} | {b['abar'] / rr['abar']:.3f} | {b['worst20'] / w_ref:.3f} | "
              f"{'yes' if b['feasible'] else 'no'} | " + " | ".join(f"{x:.3f}" for x in bw) + " |")
    allL = [q for sd in seeds for q in L[sd]]
    print(f"\nPooled log points: rho(f3_log, worst20) {rho([q['f3log'] for q in allL], [q['worst20'] for q in allL])[0]:+.3f}, "
          f"rho(f3_log, Abar) {rho([q['f3log'] for q in allL], [q['abar'] for q in allL])[0]:+.3f}, "
          f"rho(f3_log, Theil) {rho([q['f3log'] for q in allL], [q['theil'] for q in allL])[0]:+.3f}.")

    # ---- 4. log vs Theil, pop 100 vs 200
    print("\n### 4. Fronts compared: Theil vs log, pop 100 vs 200 (medians over seeds of per-seed values)\n")
    print("| Variant | Seeds | Front | ATT range | TRT range | min Abar / R_ref | fail 0.9 guard | best ATT | best TRT "
          "| best Theil | best EDE vs R_ref | best worst20 / R_ref | 2-D HV | HV Theil space | HV log space |")
    print("|---" * 15 + "|")
    comp = {}
    for v in names:
        F = V[v]
        ss = sorted(F)
        row = {
            "front": [len(F[sd]) for sd in ss],
            "fail": [sum(not q["feasible"] for q in F[sd]) / len(F[sd]) for sd in ss],
            "abar": [min(q["abar"] for q in F[sd]) / rr["abar"] for sd in ss],
            "batt": [min(q["att"] for q in F[sd]) for sd in ss],
            "btrt": [min(q["trt"] for q in F[sd]) for sd in ss],
            "bth": [min(q["theil"] for q in F[sd]) for sd in ss],
            "bede": [max(q["f3log"] for q in F[sd]) - rr["f3log"] for sd in ss],
            "bw": [max(q["worst20"] for q in F[sd]) / w_ref for sd in ss],
            "hv2": [hypervolume_2d([(q["att"], q["trt"]) for q in F[sd]], ref2) for sd in ss],
            "hvt": [hv_theil(F[sd]) for sd in ss],
            "hvl": [hv_log(F[sd]) for sd in ss],
        }
        comp[v] = row
        allp = [q for sd in ss for q in F[sd]]
        print(f"| {label[v]} | {len(ss)} | {med(row['front']):.0f} | {min(q['att'] for q in allp):.3f}–"
              f"{max(q['att'] for q in allp):.3f} | {min(q['trt'] for q in allp):.0f}–{max(q['trt'] for q in allp):.0f} | "
              f"{med(row['abar']):.3f} | {100 * med(row['fail']):.0f}% | {med(row['batt']):.3f} | {med(row['btrt']):.0f} | "
              f"{med(row['bth']):.5f} | {ede_pct(med(row['bede'])):+.2f}% | {med(row['bw']):.3f} | {med(row['hv2']):.1f} | "
              f"{med(row['hvt']):.4f} | {med(row['hvl']):.4f} |")
    print(f"\n2-D HV reference {ref2} ({src2}). HV Theil space uses the stored Theil reference and only the points "
          f"that pass the 0.9 guard.")
    for x, y in (("3obj", "3obj_log"), ("3obj_pop200", "3obj_log_pop200"), ("3obj_log", "3obj_log_pop200"),
                 ("3obj", "3obj_pop200")):
        if x in comp and y in comp:
            print(f"- {label[x]} vs {label[y]}: Mann-Whitney p for 2-D HV {fmt_p(mwu(comp[x]['hv2'], comp[y]['hv2']))}, "
                  f"HV Theil space {fmt_p(mwu(comp[x]['hvt'], comp[y]['hvt']))}, "
                  f"HV log space {fmt_p(mwu(comp[x]['hvl'], comp[y]['hvl']))}, "
                  f"best worst20 {fmt_p(mwu(comp[x]['bw'], comp[y]['bw']))}")
    for v in ("3obj", "3obj_pop200", "3obj_log", "3obj_log_pop200"):
        if v in runs:
            secs = [runs[v][sd]["seconds"] for sd in runs[v]]
            print(f"- {label[v]}: run time {min(secs):.0f}–{max(secs):.0f} s")

    # ---- convergence
    gens = [g for g in (25, 50, 100, 200, 300, 500, 1000, 2000) if g <= cfg["gens"]]
    print("\nBest f3_log on the front by generation (median over seeds; EDE vs R_ref):\n")
    print("| Variant | " + " | ".join(str(g) for g in gens) + " |")
    print("|---" * (len(gens) + 1) + "|")
    for v in ("3obj_log", "3obj_log_pop200"):
        if v in runs:
            vals = [[runs[v][sd]["history"][g]["best_equity"] for sd in runs[v]] for g in gens]
            print(f"| {label[v]} | " + " | ".join(f"{med(x):.5f} ({ede_pct(med(x) - rr['f3log']):+.2f}%)"
                                                for x in vals) + " |")

    # ---- plots
    if a.plot:
        from tndp.plots import LOG_LABEL, plot_equity_tradeoff
        plot_equity_tradeoff([(q["att"], q["trt"], q["f3log"], q["worst20"]) for q in allL], a.plot,
                             comparison=[(q["att"], q["trt"], q["f3log"], q["worst20"])
                                         for sd in seeds for q in V["2obj"][sd]],
                             title=f"{a.name.capitalize()}: ATT against f3_log, final fronts of {len(seeds)} seeds",
                             labels=("ATT, TRT, f3_log", "ATT, TRT (f3_log evaluated afterwards)"),
                             f3_label=LOG_LABEL)
        print(f"\n(plot: {a.plot})")
    if a.plot_compare and "3obj" in V:
        from tndp.plots import plot_front_comparison
        plot_front_comparison({label[v]: [(q["att"], q["trt"], q["worst20"]) for sd in seeds for q in V[v][sd]]
                               for v in ("3obj", "3obj_log")},
                              a.plot_compare, w_ref,
                              title=f"{a.name.capitalize()}: Theil and log fronts (pop 100, {len(seeds)} seeds)")
        print(f"(plot: {a.plot_compare})")

    # ---- 5. sensitivity
    sens = [v for v in ("3obj_log", "3obj_log_beta0.5", "3obj_log_beta2", "3obj_log_guard0.9") if v in runs]
    sseeds = sorted(set.intersection(*(set(runs[v]) for v in sens)) & set(runs["2obj"])) if sens else []
    if len(sens) > 1 and sseeds:
        print(f"\n### 5. Sensitivity (seeds {sseeds[0]}–{sseeds[-1]}); 2obj fronts and R_ref re-scored with each "
              f"variant's beta\n")
        print("| Variant | beta | guard | Front | rho(ATT, f3_log) per seed | within-band rho range | ATT range "
              "| TRT range | best EDE vs R_ref | best worst20 / R_ref | best-f3_log net: worst20 / R_ref "
              "| matched-ATT EDE gain |")
        print("|---" * 12 + "|")
        for v in sens:
            info = variant_info(v)
            sc, gd = info["scale"], max(info["guard"], 0.0)
            P = scored_fronts(runs, v, sseeds, score, sc, 0.9)
            Q = scored_fronts(runs, "2obj", sseeds, score, sc, 0.9)
            rq = score(ref["ref_solution"]["routes"], sc, 0.9)
            allv = [q for sd in sseeds for q in P[sd]]
            wb = [r for _, _, r, _ in within_band_rho(allv, trt_edges(allv, None))]
            g2 = []
            for sd in sseeds:
                for b in range(nb):
                    lo_b, hi_b = lo + b * width, lo + (b + 1) * width
                    m3 = [q["f3log"] for q in P[sd] if lo_b <= q["att"] < hi_b]
                    m2 = [q["f3log"] for q in Q[sd] if lo_b <= q["att"] < hi_b]
                    if m3 and m2:
                        g2.append(max(m3) - max(m2))
            bests = [max(P[sd], key=lambda q: q["f3log"]) for sd in sseeds]
            print(f"| {v} | {score.spec(sc, 0.9).beta:.4f} | {gd:g} | {med(len(P[sd]) for sd in sseeds):.0f} | "
                  + ", ".join(f"{rho([q['att'] for q in P[sd]], [q['f3log'] for q in P[sd]])[0]:+.2f}" for sd in sseeds)
                  + f" | {min(wb):+.2f} to {max(wb):+.2f} | {min(q['att'] for q in allv):.3f}–{max(q['att'] for q in allv):.3f} | "
                  f"{min(q['trt'] for q in allv):.0f}–{max(q['trt'] for q in allv):.0f} | "
                  f"{ede_pct(max(q['f3log'] for q in allv) - rq['f3log']):+.2f}% | "
                  f"{max(q['worst20'] for q in allv) / rq['worst20']:.3f} | "
                  + ", ".join(f"{b['worst20'] / rq['worst20']:.3f}" for b in bests)
                  + f" | {ede_pct(med(g2)):+.2f}% |")
        pool = [q["routes"] for sd in seeds for v in ("2obj", "3obj_log") for q in runs[v][sd]["front"]]
        base = [score(r)["f3log"] for r in pool]
        print(f"\nDoes beta change the f3_log ranking? Spearman rho with f3_log at the default beta over the "
              f"{len(pool)} route sets of the 2obj and log fronts:")
        for sc in (0.5, 2.0):
            print(f"- beta x {sc:g}: rho {rho(base, [score(r, sc, 0.9)['f3log'] for r in pool])[0]:+.3f}")


# scored-point key and sign of each measure's minimised form g (g = sign * value)
MEASURE_KEY = {"theil": ("theil", 1.0), "log": ("f3log", -1.0), "atk2": ("atk2", 1.0), "worst20": ("worst20", -1.0)}


def g_value(p: dict, info: dict) -> float:
    """A scored point's equity objective of variant ``info`` in minimised form."""
    if info["measure"] == "worst20":
        return -p["worst_q"][info["q"]]
    key, sign = MEASURE_KEY[info["measure"]]
    return sign * p[key]


def cmd_compare(a) -> None:
    """The four comparison metrics for several 3obj variants against a 2obj baseline:
    best-equity network vs R_ref on worst20, conflict with ATT within TRT bands,
    (ATT, f3) trade-off networks per seed, and the ATT-TRT hypervolume cost."""
    if spearmanr is None:
        raise SystemExit("the report needs scipy (spearmanr, mannwhitneyu)")
    net, ref, _ = load_instance(a.name)
    runs = load_runs(a.folder)
    for v in [a.baseline] + a.variants:
        if v not in runs:
            raise SystemExit(f"{a.folder}: no {v} runs")
    cfg = runs[a.variants[0]][min(runs[a.variants[0]])]["config"]
    score = Scorer(net, ref, cfg["min_len"], cfg["max_len"])
    seeds = sorted(set.intersection(*(set(runs[v]) for v in [a.baseline] + a.variants)))
    V = {v: scored_fronts(runs, v, seeds, score, 1.0, 0.9) for v in [a.baseline] + a.variants}
    rr = score(ref["ref_solution"]["routes"])
    w_ref = rr["worst20"]
    pts_all = [q for v in V for sd in seeds for q in V[v][sd]]
    ref2, src2 = HV2_REF.get(a.name), "fixed, HV2_REF"
    if ref2 is None:
        ref2 = (round(1.1 * max(q["att"] for q in pts_all), 4), round(1.1 * max(q["trt"] for q in pts_all), 2))
        src2 = "1.1 x worst over all compared fronts"
    hv2 = {v: [hypervolume_2d([(q["att"], q["trt"]) for q in V[v][sd]], ref2) for sd in seeds] for v in V}
    base_hv = med(hv2[a.baseline])

    print(f"## {a.name}: {cfg['routes']} routes, {cfg['min_len']}–{cfg['max_len']} stops, pop {cfg['pop']}, "
          f"{cfg['gens']} generations, seeds {seeds[0]}–{seeds[-1]}\n")
    print(f"R_ref: ATT {rr['att']:.3f}, TRT {rr['trt']:.0f}, worst20 {w_ref:.1f}, Abar {rr['abar']:.1f}. "
          f"2-D HV reference {ref2} ({src2}); baseline {a.baseline} median 2-D HV {base_hv:.1f}.\n")
    print("| Variant | Guard | Front | Best-equity network: worst20 / R_ref, median (range) | > R_ref | its ATT | "
          "its TRT | its Abar / R_ref | Best worst20 on front / R_ref | Within-band rho(ATT, g) | Bands in conflict "
          "| Trade-off networks per seed | Best ATT | Best TRT | 2-D HV vs baseline | p | Fail 0.9 guard |")
    print("|---" * 17 + "|")
    for v in a.variants:
        info = variant_info(v)
        F = V[v]
        bests = [min(F[sd], key=lambda q: g_value(q, info)) for sd in seeds]
        lift = [b["worst20"] / w_ref for b in bests]
        pooled = [dict(q, g=g_value(q, info)) for sd in seeds for q in F[sd]]
        bands = within_band_rho(pooled, trt_edges(pooled, None), "g")
        conflict = sum(r < 0 and pv < 0.05 for _, _, r, pv in bands)
        nd = [len(nondominated_2d([dict(q, g=g_value(q, info)) for q in F[sd]], "att", "g")) for sd in seeds]
        print(f"| {v} | {info['guard']:g} | {med(len(F[sd]) for sd in seeds):.0f} | {med(lift):.3f} "
              f"({min(lift):.3f}–{max(lift):.3f}) | {sum(x > 1.0 for x in lift)} of {len(lift)} | "
              f"{med(b['att'] for b in bests):.3f} | {med(b['trt'] for b in bests):.0f} | "
              f"{med(b['abar'] / rr['abar'] for b in bests):.3f} | "
              f"{med(max(q['worst20'] for q in F[sd]) / w_ref for sd in seeds):.3f} | "
              f"{min(r for _, _, r, _ in bands):+.2f} to {max(r for _, _, r, _ in bands):+.2f} | "
              f"{conflict} of {len(bands)} | {med(nd):.0f} ({min(nd)}–{max(nd)}) | "
              f"{med(min(q['att'] for q in F[sd]) for sd in seeds):.3f} | "
              f"{med(min(q['trt'] for q in F[sd]) for sd in seeds):.0f} | "
              f"{100 * (med(hv2[v]) / base_hv - 1):+.1f}% | {fmt_p(mwu(hv2[a.baseline], hv2[v]))} | "
              f"{100 * med(sum(not q['feasible'] for q in F[sd]) / len(F[sd]) for sd in seeds):.0f}% |")
    B = V[a.baseline]
    print(f"| {a.baseline} (baseline) | – | {med(len(B[sd]) for sd in seeds):.0f} | – | – | – | – | – | "
          f"{med(max(q['worst20'] for q in B[sd]) / w_ref for sd in seeds):.3f} | – | – | – | "
          f"{med(min(q['att'] for q in B[sd]) for sd in seeds):.3f} | {med(min(q['trt'] for q in B[sd]) for sd in seeds):.0f} "
          f"| 0 | – | {100 * med(sum(not q['feasible'] for q in B[sd]) / len(B[sd]) for sd in seeds):.0f}% |")
    print("\ng is each variant's equity objective in minimised form (Theil, -f3_log, f3_atk2, -worst20), so a "
          "NEGATIVE within-band rho(ATT, g) is a conflict (lower ATT goes with worse equity); 'bands in conflict' "
          "counts bands with rho < 0 at p < 0.05 (six equal-count TRT bands of the pooled points). Trade-off networks: "
          "front points non-dominated in (ATT, g) alone.")
    for v in [a.baseline] + a.variants:
        secs = [runs[v][sd]["seconds"] for sd in seeds]
        print(f"- {v}: run time {min(secs):.0f}–{max(secs):.0f} s")


def cmd_report_worstq(a) -> None:
    """Sensitivity of the worst20 objective to its population share q: for each worst20
    variant, the best-equity network (highest worst-q) against R_ref at q = 0.1, 0.2, 0.3,
    its cost in ATT and Abar, conflict with ATT, trade-off networks and the ATT-TRT HV cost."""
    if spearmanr is None:
        raise SystemExit("the report needs scipy (spearmanr, mannwhitneyu)")
    net, ref, _ = load_instance(a.name)
    runs = load_runs(a.folder)
    wanted = set(parse_seeds(a.seeds))
    for v in [a.baseline] + a.variants:
        if v not in runs:
            raise SystemExit(f"{a.folder}: no {v} runs")
        if variant_info(v)["measure"] != "worst20" and v != a.baseline:
            raise SystemExit(f"{v} is not a worst20 variant")
    cfg = runs[a.variants[0]][min(runs[a.variants[0]])]["config"]
    score = Scorer(net, ref, cfg["min_len"], cfg["max_len"])
    seeds = sorted(wanted.intersection(*(set(runs[v]) for v in [a.baseline] + a.variants)))
    V = {v: scored_fronts(runs, v, seeds, score, 1.0, 0.9) for v in [a.baseline] + a.variants}
    rr = score(ref["ref_solution"]["routes"])
    pts_all = [q for v in V for sd in seeds for q in V[v][sd]]
    ref2 = HV2_REF.get(a.name) or (round(1.1 * max(q["att"] for q in pts_all), 4),
                                   round(1.1 * max(q["trt"] for q in pts_all), 2))
    hv2 = {v: [hypervolume_2d([(q["att"], q["trt"]) for q in V[v][sd]], ref2) for sd in seeds] for v in V}
    base_hv = med(hv2[a.baseline])

    print(f"## {a.name}: worst20 share q, pop {cfg['pop']}, {cfg['gens']} generations, seeds "
          f"{', '.join(map(str, seeds))}\n")
    print("R_ref: ATT {:.3f}, TRT {:.0f}, Abar {:.1f}, ".format(rr["att"], rr["trt"], rr["abar"])
          + ", ".join(f"worst{100 * q:g} {rr['worst_q'][q]:.1f}" for q in Q_GRID)
          + f". 2-D HV reference {ref2}; baseline {a.baseline} median 2-D HV {base_hv:.1f}.\n")
    print("| Variant | q | Best-equity network: worst-q / R_ref, median (range) | > R_ref | "
          + " | ".join(f"its worst{100 * q:g} / R_ref" for q in Q_GRID)
          + " | its Abar / R_ref | its ATT / R_ref | its TRT | Within-band rho(ATT, -worst-q); bands in conflict "
          "| Trade-off networks per seed | 2-D HV vs baseline | p |")
    print("|---" * (11 + len(Q_GRID)) + "|")
    for v in a.variants:
        info = variant_info(v)
        qv, F = info["q"], V[v]
        bests = [min(F[sd], key=lambda p: g_value(p, info)) for sd in seeds]
        lift = [b["worst_q"][qv] / rr["worst_q"][qv] for b in bests]
        pooled = [dict(p, g=g_value(p, info)) for sd in seeds for p in F[sd]]
        bands = within_band_rho(pooled, trt_edges(pooled, None), "g")
        conflict = sum(r < 0 and pv < 0.05 for _, _, r, pv in bands)
        nd = [len(nondominated_2d([dict(p, g=g_value(p, info)) for p in F[sd]], "att", "g")) for sd in seeds]
        print(f"| {v} | {qv:g} | {med(lift):.3f} ({min(lift):.3f}–{max(lift):.3f}) | "
              f"{sum(x > 1.0 for x in lift)} of {len(lift)} | "
              + " | ".join(f"{med(b['worst_q'][q] / rr['worst_q'][q] for b in bests):.3f}" for q in Q_GRID)
              + f" | {med(b['abar'] / rr['abar'] for b in bests):.3f} | {med(b['att'] / rr['att'] for b in bests):.3f} | "
              f"{med(b['trt'] for b in bests):.0f} | "
              f"{min(r for _, _, r, _ in bands):+.2f} to {max(r for _, _, r, _ in bands):+.2f}; "
              f"{conflict} of {len(bands)} | {med(nd):.0f} ({min(nd)}–{max(nd)}) | "
              f"{100 * (med(hv2[v]) / base_hv - 1):+.1f}% | {fmt_p(mwu(hv2[a.baseline], hv2[v]))} |")
    print("\nworst-q / R_ref compares each variant's own measure; the worst10/20/30 columns show how the "
          "same networks do at the other shares. With 3 seeds the Mann-Whitney p cannot go below 0.1.")
    for v in a.variants:
        secs = [runs[v][sd]["seconds"] for sd in seeds]
        print(f"- {v}: run time {min(secs):.0f}–{max(secs):.0f} s")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    for name in ("ref", "run"):
        q = sub.add_parser(name)
        q.add_argument("--name", required=True, help="instance prefix in data/, e.g. mandl")
        q.add_argument("--routes", type=int, required=True)
        q.add_argument("--min-len", type=int, required=True)
        q.add_argument("--max-len", type=int, required=True)
        q.add_argument("--pop", type=int, default=100)
        q.add_argument("--gens", type=int, default=300)
    sub.choices["ref"].add_argument("--seed", type=int, default=1)
    sub.choices["ref"].add_argument("--workers", type=int, default=1)
    r = sub.choices["run"]
    r.add_argument("--seeds", default="1-10")
    r.add_argument("--variants", nargs="+", default=["2obj", "3obj"])
    r.add_argument("--jobs", type=int, default=1, help="runs in parallel (each single-process)")
    r.add_argument("--out", required=True)
    q = sub.add_parser("report")
    q.add_argument("folder")
    q.add_argument("--name", required=True)
    q.add_argument("--bin-width", type=float, default=0.5, help="ATT bin width (minutes)")
    q.add_argument("--trt-bands", help="inner TRT band edges for the within-band correlation, e.g. "
                   "100,125,150 (default: six equal-count bands)")
    q.add_argument("--plot", help="write the ATT-f3 trade-off plot here")
    q.add_argument("--store-hv-ref", action="store_true",
                   help="store the covering 3-D HV reference of this folder in data/<name>_equity_ref.json")
    q = sub.add_parser("compare")
    q.add_argument("folder")
    q.add_argument("--name", required=True)
    q.add_argument("--baseline", default="2obj_pop200", help="2obj variant for the ATT-TRT HV cost")
    q.add_argument("--variants", nargs="+", required=True, help="3obj variants to compare")
    q = sub.add_parser("report-worstq")
    q.add_argument("folder")
    q.add_argument("--name", required=True)
    q.add_argument("--seeds", default="1-3")
    q.add_argument("--baseline", default="2obj_pop200", help="2obj variant for the ATT-TRT HV cost")
    q.add_argument("--variants", nargs="+", required=True, help="worst20 variants, e.g. 3obj_worst20_q0.1_pop200")
    q = sub.add_parser("report-log")
    q.add_argument("folder")
    q.add_argument("--name", required=True)
    q.add_argument("--bin-width", type=float, default=0.5, help="ATT bin width (minutes)")
    q.add_argument("--trt-bands", help="inner TRT band edges (default: six equal-count bands)")
    q.add_argument("--plot", help="write the ATT-f3_log trade-off plot here")
    q.add_argument("--plot-compare", help="write the Theil-vs-log front comparison plot here")
    q.add_argument("--store-hv-ref", action="store_true",
                   help="store the covering f3_log HV reference (hv3_log) in data/<name>_equity_ref.json")
    a = p.parse_args()
    sys.stdout.reconfigure(line_buffering=True)
    {"ref": cmd_ref, "run": cmd_run, "report": cmd_report, "report-log": cmd_report_log,
     "compare": cmd_compare, "report-worstq": cmd_report_worstq}[a.cmd](a)


if __name__ == "__main__":
    main()
