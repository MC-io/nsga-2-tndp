"""Run NSGA-II on a transit network design instance.

Examples
--------
Synthetic 6x6 grid city::

    python main.py --synthetic 6x6 --routes 8 --min-len 3 --max-len 10 --gens 100

Your own city (travel-time matrix or edge list + OD matrix)::

    python main.py --network data/example_network.csv --demand data/example_demand.txt \
        --routes 6 --min-len 2 --max-len 8 --pop 100 --gens 200 --seed 1
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

from tndp import NSGA2, NSGA2Config, grid_instance, load_network


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    src = p.add_argument_group("instance")
    src.add_argument("--network", help="travel-time matrix or edge-list CSV (from,to,time)")
    src.add_argument("--demand", help="n x n OD demand matrix")
    src.add_argument("--format", default="auto", choices=["auto", "matrix", "edges"])
    src.add_argument("--synthetic", metavar="RxC", help="use a random grid city instead, e.g. 6x6")

    ga = p.add_argument_group("NSGA-II")
    ga.add_argument("--pop", type=int, default=100)
    ga.add_argument("--gens", type=int, default=200)
    ga.add_argument("--pc", type=float, default=0.9, help="crossover probability")
    ga.add_argument("--pm", type=float, default=0.9, help="mutation probability per offspring")
    ga.add_argument("--seed", type=int, default=None)

    tn = p.add_argument_group("transit network")
    tn.add_argument("--routes", type=int, default=6, help="number of routes")
    tn.add_argument("--min-len", type=int, default=2, help="min stops per route")
    tn.add_argument("--max-len", type=int, default=8, help="max stops per route")
    tn.add_argument("--transfer-penalty", type=float, default=5.0)

    p.add_argument("--out", default="results", help="output directory")
    p.add_argument("--quiet", action="store_true")
    return p.parse_args()


def save_results(out: Path, front, history, net) -> None:
    out.mkdir(parents=True, exist_ok=True)
    with open(out / "pareto_front.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["id", "ATT", "TRT", "d0", "d1", "d2", "d_un", "routes"])
        for k, ind in enumerate(front):
            e = ind.ev
            w.writerow([k, f"{e.att:.4f}", f"{e.trt:.2f}", f"{e.d0:.2f}", f"{e.d1:.2f}",
                        f"{e.d2:.2f}", f"{e.d_un:.2f}", " | ".join("-".join(map(str, r)) for r in ind.routes)])
    with open(out / "pareto_front.json", "w") as f:
        json.dump([{"ATT": i.ev.att, "TRT": i.ev.trt, "d0": i.ev.d0, "d1": i.ev.d1, "d2": i.ev.d2,
                    "d_un": i.ev.d_un, "routes": i.routes} for i in front], f, indent=1)
    with open(out / "history.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(history[0]))
        w.writeheader()
        w.writerows(history)

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("(install matplotlib to also get pareto_front.png)")
        return
    fig, ax = plt.subplots(figsize=(6, 4.5))
    ax.plot([i.ev.trt for i in front], [i.ev.att for i in front], "o-", ms=4)
    ax.set_xlabel("Operator cost: total route time (TRT)")
    ax.set_ylabel("Passenger cost: average travel time (ATT)")
    ax.set_title("NSGA-II Pareto front")
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(out / "pareto_front.png", dpi=150)
    plt.close(fig)


def main():
    a = parse_args()
    if a.synthetic:
        r, c = map(int, a.synthetic.lower().split("x"))
        net = grid_instance(r, c, seed=a.seed or 0)
    elif a.network and a.demand:
        net = load_network(a.network, a.demand, a.format)
    else:
        raise SystemExit("give --network and --demand, or --synthetic RxC")
    n_edges = sum(len(x) for x in net.adj) // 2
    print(f"instance: {net.n} nodes, {n_edges} links, total demand {net.total_demand:.0f}")

    cfg = NSGA2Config(pop_size=a.pop, generations=a.gens, crossover_prob=a.pc, mutation_prob=a.pm,
                      seed=a.seed, n_routes=a.routes, min_route_len=a.min_len, max_route_len=a.max_len,
                      transfer_penalty=a.transfer_penalty, verbose=not a.quiet)
    algo = NSGA2(net, cfg)
    _, front = algo.run()

    if not front:
        print("no feasible route set found - try more routes or a larger max length")
        return
    print(f"\nPareto front: {len(front)} route sets")
    for label, ind in (("best for passengers", front[0]), ("best for operator", front[-1])):
        e = ind.ev
        print(f"\n{label}: ATT={e.att:.3f}  TRT={e.trt:.1f}  "
              f"d0={e.d0:.1f}% d1={e.d1:.1f}% d2={e.d2:.1f}% d_un={e.d_un:.1f}%")
        for r in ind.routes:
            print("   ", "-".join(map(str, r)))
    save_results(Path(a.out), front, algo.history, net)
    print(f"\nresults written to {Path(a.out).resolve()}")


if __name__ == "__main__":
    main()
