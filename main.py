"""Run NSGA-II on a transit network design instance.

Examples
--------
Synthetic 6x6 grid city::

    python main.py --synthetic 6x6 --routes 8 --min-len 3 --max-len 10 --gens 100

Your own city (travel-time matrix or edge list + OD matrix)::

    python main.py --network data/example_network.csv --demand data/example_demand.txt \
        --routes 6 --min-len 2 --max-len 8 --pop 100 --gens 200 --seed 1

Third objective, equity of accessibility (the accessibility guard needs
data/<name>_equity_ref.json, see tools/equity_experiment.py, or --guard 0)::

    python main.py --network data/mandl_network.csv --demand data/mandl_demand.txt \
        --routes 6 --min-len 2 --max-len 8 --gens 300 --seed 1 --objectives att,trt,equity

    (default --equity worst20: maximise the mean accessibility of the worst-served
    20% of the population, --worst-q changes the share; --equity theil|log|atk2 are
    alternatives, the guard is on by default only with theil)

A real city (data/<name>/city.json; route constraints and the accessibility beta
default to the city's), with the walk between home and stop at both ends of every trip
and equity over census blocks (see docs/arequipa_evaluator.md)::

    python main.py --city arequipa --access tobler --gens 20 --seed 1 --objectives att,trt,equity
"""

from __future__ import annotations

import argparse
import csv
import json
import random
import sys
from pathlib import Path

from tndp import NSGA2, NSGA2Config, grid_instance, load_network
from tndp.city import load_city
from tndp.equity import default_beta, default_reference_path, load_reference, make_spec, median_street_time


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    src = p.add_argument_group("instance")
    src.add_argument("--network", help="travel-time matrix or edge-list CSV (from,to,time)")
    src.add_argument("--demand", help="n x n OD demand matrix")
    src.add_argument("--format", default="auto", choices=["auto", "matrix", "edges"])
    src.add_argument("--coords", help="optional n x 2 node coordinates for the route map "
                     "(without it a layout is computed from travel times)")
    src.add_argument("--synthetic", metavar="RxC", help="use a random grid city instead, e.g. 6x6")
    src.add_argument("--city", help="a real city instead: a name under data/ (e.g. arequipa) or a folder "
                     "with city.json; --routes/--min-len/--max-len default to the city's values")
    src.add_argument("--od", help="--city: O-D matrix name (default: the city's, v1_central for Arequipa; "
                     "e.g. v1_beta1.35_draw03 for an ensemble member in the city folder) or a *_demand.txt file")
    src.add_argument("--access", default="none", choices=["none", "flat", "tobler"],
                     help="--city: walking time between zone and stop, home to stop at a trip's origin and "
                     "stop to home at its destination (in ATT and in the accessibility of the equity "
                     "objective): none (default), flat (5 km/h) or tobler (with slope)")

    ga = p.add_argument_group("NSGA-II")
    ga.add_argument("--pop", type=int, default=100)
    ga.add_argument("--gens", type=int, default=200)
    ga.add_argument("--pc", type=float, default=0.9, help="crossover probability")
    ga.add_argument("--pm", type=float, default=0.9, help="mutation probability per offspring")
    ga.add_argument("--seed", type=int, default=None, help="random if omitted")
    ga.add_argument("--workers", type=int, default=1,
                    help="parallel processes for evaluation (0 = all CPU cores); worth it on large instances")
    ga.add_argument("--cache-limit", type=int, default=0,
                    help="max cached evaluations (0 = unbounded, the default); results do not change. "
                    "A 400k-offspring Arequipa run needs a limit, see docs/arequipa_evaluator.md")

    tn = p.add_argument_group("transit network")
    tn.add_argument("--routes", type=int, default=None, help="number of routes (default 6, or the city's)")
    tn.add_argument("--min-len", type=int, default=None, help="min stops per route (default 2, or the city's)")
    tn.add_argument("--max-len", type=int, default=None, help="max stops per route (default 8, or the city's)")
    tn.add_argument("--transfer-penalty", type=float, default=5.0)
    tn.add_argument("--operators", default="random", choices=["random", "demand"],
                    help="how stops are added when routes grow: uniformly at random (the original "
                    "operators) or by demand gain (no measurable gain, see docs/demand_guided_operators.md)")
    tn.add_argument("--p-random", type=float, default=0.2,
                    help="demand operators: probability of a uniform stop pick instead of a gain-weighted one")
    tn.add_argument("--restrict-init", action="store_true",
                    help="demand operators: draw initial demand-guided routes only from OD pairs whose "
                    "shortest path already has min-len..max-len stops (off by default; hurts Mumford3)")

    eq = p.add_argument_group("equity objective (see docs/equity_objective.md)")
    eq.add_argument("--objectives", default="att,trt", choices=["att,trt", "att,trt,equity"],
                    help="att,trt (default) or att,trt,equity: add f3, an equity measure of zone accessibility")
    eq.add_argument("--equity", default="worst20", choices=["worst20", "theil", "log", "atk2"],
                    help="worst20 (default): maximise the mean accessibility of the worst-served share "
                    "--worst-q of the population; theil: minimise the Theil index; log: maximise f3_log, the "
                    "mean log accessibility (Atkinson, aversion 1); atk2: minimise sum p_z/A_z (Atkinson, aversion 2)")
    eq.add_argument("--worst-q", type=float, default=0.2,
                    help="--equity worst20: population share of the worst-served group (default 0.2)")
    eq.add_argument("--beta", default=None,
                    help="decay of the accessibility weight exp(-beta*time): a number, or 'median' = ln 2 / "
                    "the demand-weighted median street travel time; default the city's (O-D model) value, "
                    "else median")
    eq.add_argument("--equity-level", default=None, choices=["zone", "block"],
                    help="units of the equity measures: block (census blocks, the default with a city that "
                    "has them) or zone")
    eq.add_argument("--guard", type=float, default=None,
                    help="require mean accessibility >= GUARD x that of the reference route set "
                    "(0 = off; default 0.9 with --equity theil, off otherwise)")
    eq.add_argument("--equity-ref", help="reference route set for the guard (default: "
                    "<name>_equity_ref.json next to the <name>_network file)")

    p.add_argument("--out", default="results", help="output directory")
    p.add_argument("--quiet", action="store_true")
    return p.parse_args()


def save_results(out: Path, front, history, net) -> None:
    out.mkdir(parents=True, exist_ok=True)
    equity = front[0].ev.equity is not None
    # worst20 objective with q != 0.2: one more column with the optimised value
    q = front[0].ev.worst_q if equity and front[0].ev.equity_measure == "worst20" else 0.2
    worst_q_col = [f"worst_q{q:g}"] if q != 0.2 else []
    with open(out / "pareto_front.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["id", "ATT", "TRT"] + (["f3_theil", "f3_log", "f3_atk2", "Abar", "worst20"] if equity else [])
                   + worst_q_col + ["d0", "d1", "d2", "d_un", "routes"])
        for k, ind in enumerate(front):
            e = ind.ev
            w.writerow([k, f"{e.att:.4f}", f"{e.trt:.2f}"]
                       + ([f"{e.theil:.6f}", f"{e.f3_log:.6f}", f"{e.atk2:.8g}", f"{e.abar:.2f}", f"{e.worst20:.2f}"]
                          if equity else [])
                       + ([f"{e.equity:.2f}"] if worst_q_col else [])
                       + [f"{e.d0:.2f}", f"{e.d1:.2f}", f"{e.d2:.2f}", f"{e.d_un:.2f}",
                          " | ".join("-".join(map(str, r)) for r in ind.routes)])
    with open(out / "pareto_front.json", "w") as f:
        json.dump([{"ATT": i.ev.att, "TRT": i.ev.trt}
                   | ({"equity_measure": i.ev.equity_measure, "f3": i.ev.equity,
                       "f3_theil": i.ev.theil, "f3_log": i.ev.f3_log, "f3_atk2": i.ev.atk2, "Abar": i.ev.abar,
                       "worst20": i.ev.worst20}
                      | ({"worst_q": i.ev.worst_q} if i.ev.equity_measure == "worst20" else {})
                      | {"f3_zone_contributions": i.ev.equity_contrib.tolist()} if equity else {})
                   | {"d0": i.ev.d0, "d1": i.ev.d1, "d2": i.ev.d2, "d_un": i.ev.d_un, "routes": i.routes}
                   for i in front], f, indent=1)
    if equity:
        # Per-zone contributions of the optimised measure, per solution (rows) and zone
        # (columns); each row sums to that solution's f3 of the optimised measure.
        with open(out / "zone_contributions.csv", "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["id", f"f3_{front[0].ev.equity_measure}" + (f"_q{q:g}" if worst_q_col else "")]
                       + [f"zone_{z}" for z in range(net.n)])
            for k, ind in enumerate(front):
                w.writerow([k, f"{ind.ev.equity:.8g}"] + [f"{c:.8g}" for c in ind.ev.equity_contrib])
    with open(out / "history.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(history[0]))
        w.writeheader()
        w.writerows(history)

    try:
        from tndp.plots import save_all_plots
    except ImportError:
        print("(install matplotlib to also get the plots)")
        return
    for path in save_all_plots(out, net, front, history):
        print(f"plot: {path.name}")


def resolve_beta(arg, net, city) -> tuple[float, str]:
    """(beta, where it comes from) for --beta: a number, 'median', or None = city or median."""
    if arg is None and city is not None and city.beta is not None:
        return float(city.beta), f"{city.name} O-D model"
    if arg is None or arg == "median":
        return default_beta(net), f"ln 2 / median street time {median_street_time(net):g}"
    try:
        return float(arg), "--beta"
    except ValueError:
        raise SystemExit(f"error: --beta must be a number or 'median', not {arg!r}")


def main():
    sys.stdout.reconfigure(line_buffering=True)  # show progress live even when redirected
    a = parse_args()
    city = None
    if (a.od or a.access != "none" or a.equity_level == "block") and not a.city:
        raise SystemExit("error: --od, --access and --equity-level block need --city")
    if a.city:
        if a.synthetic or a.network or a.demand:
            raise SystemExit("error: give --city or --network/--demand or --synthetic, not several")
        try:
            city = load_city(a.city, a.od, a.access)
        except (ValueError, OSError, KeyError) as e:
            raise SystemExit(f"error: {e}")
        net = city.net
    elif a.synthetic:
        r, c = map(int, a.synthetic.lower().split("x"))
        net = grid_instance(r, c, seed=a.seed or 0)
    elif a.network and a.demand:
        try:
            net = load_network(a.network, a.demand, a.format, a.coords)
        except (ValueError, OSError) as e:
            raise SystemExit(f"error: {e}")
    else:
        raise SystemExit("give --network and --demand, --city NAME, or --synthetic RxC")
    defaults = (city.n_routes, city.min_len, city.max_len) if city else (6, 2, 8)
    a.routes, a.min_len, a.max_len = (d if v is None else v
                                      for v, d in zip((a.routes, a.min_len, a.max_len), defaults))
    if city:
        print(f"city: {city.name} ({city.folder})  O-D {city.od} ({city.od_check})  access {city.access_mode}"
              + (f" (mean {net.access.mean():.2f} min to the stop, {net.egress.mean():.2f} back)"
                 if net.access is not None else "")
              + f"  routes {a.routes}, {a.min_len}-{a.max_len} zones")
        if city.duplicate_routes:
            print(f"today's network: {len(city.existing_routes)} routes ({len(city.duplicate_routes)} duplicates dropped)")
    n_edges = sum(len(x) for x in net.adj) // 2
    print(f"instance: {net.n} nodes, {n_edges} links, total demand {net.total_demand:.0f}")
    if a.seed is None:
        a.seed = random.SystemRandom().randrange(1_000_000)
    print(f"seed: {a.seed}  (rerun with --seed {a.seed} to reproduce)")
    print(f"operators: {a.operators}" + (f" (p_random {a.p_random}"
                                         + (", restricted init" if a.restrict_init else "") + ")"
                                         if a.operators == "demand" else ""))

    equity = None
    if a.objectives == "att,trt,equity":
        if a.worst_q != 0.2 and a.equity != "worst20":
            raise SystemExit("error: --worst-q applies only to --equity worst20")
        if a.guard is None:
            a.guard = 0.9 if a.equity == "theil" else 0.0
        ref_routes, ref_path = None, None
        if a.guard > 0:
            ref_path = Path(a.equity_ref) if a.equity_ref else (
                default_reference_path(a.network) if a.network else
                city.folder / f"{city.name}_equity_ref.json" if city else None)
            if ref_path is None or not ref_path.exists():
                raise SystemExit("error: the accessibility guard needs a reference route set: give "
                                 "--equity-ref (see tools/equity_experiment.py ref) or --guard 0")
            try:
                ref_routes = load_reference(ref_path)["ref_solution"]["routes"]
            except (ValueError, OSError) as e:
                raise SystemExit(f"error: {e}")
        level = a.equity_level or ("block" if city and city.blocks is not None else "zone")
        if level == "block" and (city is None or city.blocks is None):
            raise SystemExit("error: --equity-level block needs a city with census blocks")
        beta, beta_source = resolve_beta(a.beta, net, city)
        try:
            equity = make_spec(net, beta, a.guard, ref_routes, a.transfer_penalty, a.equity, a.worst_q,
                               population=city.population if city else None,
                               blocks=city.equity_blocks() if level == "block" else None)
        except ValueError as e:
            raise SystemExit(f"error: {e}")
        print(f"objectives: ATT, TRT, f3 {equity.measure}"
              + (f" q={equity.worst_q:g}" if equity.measure == "worst20" else "") + " (equity, "
              + ("maximised" if equity.maximise else "minimised") + f")  beta {equity.beta:.5f} ({beta_source})"
              + (f"  over {len(equity.population)} block units" if equity.level == "block" else "")
              + (f"  guard Abar >= {a.guard:g} x {equity.abar_ref:.2f} ({ref_path.name})" if a.guard > 0
                 else "  guard off"))

    cfg = NSGA2Config(pop_size=a.pop, generations=a.gens, crossover_prob=a.pc, mutation_prob=a.pm,
                      seed=a.seed, n_routes=a.routes, min_route_len=a.min_len, max_route_len=a.max_len,
                      transfer_penalty=a.transfer_penalty, operators=a.operators, p_random=a.p_random,
                      restrict_init=a.restrict_init, equity=equity,
                      workers=a.workers, cache_limit=a.cache_limit, verbose=not a.quiet)
    try:
        algo = NSGA2(net, cfg)
    except ValueError as e:
        raise SystemExit(f"error: {e}")
    _, front = algo.run()

    if not front:
        print("no feasible route set found - try more routes or a larger max length")
        return
    print(f"\nPareto front: {len(front)} route sets")
    extremes = [("best for passengers", front[0]), ("best for operator", front[-1])]
    if equity is not None:
        extremes[1] = ("best for operator", min(front, key=lambda i: (i.ev.trt, i.ev.att)))
        extremes.append(("best for equity", min(front, key=lambda i: i.objectives[2])))
    for label, ind in extremes:
        e = ind.ev
        print(f"\n{label}: ATT={e.att:.3f}  TRT={e.trt:.1f}  "
              + (f"Theil={e.theil:.5f}  f3_log={e.f3_log:.5f}  atk2={e.atk2:.6g}  Abar={e.abar:.1f}  "
                 f"worst20={e.worst20:.1f}  "
                 + (f"worst_q{e.worst_q:g}={e.equity:.1f}  " if e.equity_measure == "worst20" and e.worst_q != 0.2
                    else "")
                 if equity is not None else "")
              + f"d0={e.d0:.1f}% d1={e.d1:.1f}% d2={e.d2:.1f}% d_un={e.d_un:.1f}%")
        for r in ind.routes:
            print("   ", "-".join(map(str, r)))
    save_results(Path(a.out), front, algo.history, net)
    print(f"\nresults written to {Path(a.out).resolve()}")


if __name__ == "__main__":
    main()
