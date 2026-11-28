"""Long convergence run with a fixed hypervolume reference point.

Records, every generation, the hypervolume of the feasible first front against
ONE fixed reference point (unlike the per-run reference in history.csv), and
reports when the gain over the previous ``--window`` generations first falls
below ``--threshold`` (relative), and from when on it stays below.

Run from the repo root::

    python tools/convergence.py --name mandl --routes 6 --min-len 2 --max-len 8 --gens 1000 \
        --seed 1 --hv-ref 16.3474,249.70 --out results/convergence/mandl
    python tools/convergence.py --name mumford3 --routes 60 --min-len 12 --max-len 25 --gens 1000 \
        --seed 1 --workers 0 --hv-ref 36.6586,4496.80 --out results/convergence/mumford3
    python tools/convergence.py --analyze results/convergence/mandl

The reference points are those of docs/demand_guided_operators.md.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from tndp import NSGA2, NSGA2Config, load_network  # noqa: E402
from tndp.nsga2 import hypervolume_2d  # noqa: E402

FIELDS = ["generation", "seconds", "hv_fixed", "best_att", "best_att_trt", "best_trt", "best_trt_att",
          "front_size", "outside_ref", "evaluations"]


class FixedRefNSGA2(NSGA2):
    """NSGA-II that additionally logs the fixed-reference hypervolume (no change to the search)."""

    def __init__(self, net, cfg, ref):
        super().__init__(net, cfg)
        self.ref = ref
        self.trace: list[dict] = []

    def _log(self, gen, pop, t0):
        super()._log(gen, pop, t0)
        front = sorted((i for i in pop if i.rank == 0 and i.feasible), key=lambda i: i.objectives)
        pts = [i.objectives for i in front]
        self.trace.append({
            "generation": gen,
            "seconds": time.perf_counter() - t0,
            "hv_fixed": hypervolume_2d(pts, self.ref),
            "best_att": front[0].ev.att if front else float("nan"),
            "best_att_trt": front[0].ev.trt if front else float("nan"),
            "best_trt": front[-1].ev.trt if front else float("nan"),
            "best_trt_att": front[-1].ev.att if front else float("nan"),
            "front_size": len({i.key for i in front}),
            "outside_ref": sum(not (a < self.ref[0] and t < self.ref[1]) for a, t in pts),
            "evaluations": len(self._cache),
        })


def analyze(folder: str, window: int, threshold: float) -> None:
    with open(os.path.join(folder, "convergence.csv")) as f:
        rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]
    with open(os.path.join(folder, "run.json")) as f:
        meta = json.load(f)
    hv = [r["hv_fixed"] for r in rows]
    gains = {g: (hv[g] - hv[g - window]) / hv[g - window]
             for g in range(window, len(hv)) if hv[g - window] > 0}
    first = next((g for g in sorted(gains) if gains[g] < threshold), None)
    stays = next((g for g in sorted(gains) if all(gains[h] < threshold for h in gains if h >= g)), None)
    last = rows[-1]
    print(f"{meta['instance']}: {meta['gens']} gens, seed {meta['seed']}, pop {meta['pop']}, "
          f"ref ({meta['ref'][0]}, {meta['ref'][1]}), {last['seconds']:.0f} s, {last['evaluations']:.0f} evaluations")
    print(f"  HV gain over {window} gens first < {100 * threshold:g}% at gen {first}; "
          f"stays below from gen {stays}")
    for g in sorted({50, 100, 200, 300, 500, 700, int(last['generation'])}):
        if g < len(rows):
            r = rows[g]
            print(f"  gen {g:5d}: HV {r['hv_fixed']:10.2f} ({100 * r['hv_fixed'] / hv[-1]:5.1f}% of final)  "
                  f"best ATT {r['best_att']:.3f} ({r['best_att_trt']:.0f})  "
                  f"best TRT {r['best_trt']:.0f} ({r['best_trt_att']:.3f})  front {r['front_size']:.0f}  "
                  f"outside ref {r['outside_ref']:.0f}  {r['seconds']:.0f} s")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--analyze", metavar="DIR", help="only analyse an existing run folder")
    p.add_argument("--name", help="instance prefix in data/, e.g. mandl")
    p.add_argument("--routes", type=int)
    p.add_argument("--min-len", type=int)
    p.add_argument("--max-len", type=int)
    p.add_argument("--gens", type=int, default=1000)
    p.add_argument("--pop", type=int, default=100)
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--operators", default="random", choices=["random", "demand"])
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--hv-ref", help="ATT,TRT")
    p.add_argument("--out")
    p.add_argument("--window", type=int, default=50)
    p.add_argument("--threshold", type=float, default=0.001, help="relative HV gain per window (0.001 = 0.1%%)")
    a = p.parse_args()
    if a.analyze:
        analyze(a.analyze, a.window, a.threshold)
        return

    ref = tuple(map(float, a.hv_ref.split(",")))
    data = os.path.join(ROOT, "data")
    net = load_network(os.path.join(data, f"{a.name}_network.csv"), os.path.join(data, f"{a.name}_demand.txt"))
    cfg = NSGA2Config(pop_size=a.pop, generations=a.gens, seed=a.seed, n_routes=a.routes,
                      min_route_len=a.min_len, max_route_len=a.max_len, operators=a.operators,
                      workers=a.workers, log_every=50)
    algo = FixedRefNSGA2(net, cfg, ref)
    _, front = algo.run()
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, "convergence.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(algo.trace)
    with open(os.path.join(a.out, "run.json"), "w") as f:
        json.dump({"instance": a.name, "gens": a.gens, "pop": a.pop, "seed": a.seed, "operators": a.operators,
                   "routes": a.routes, "min_len": a.min_len, "max_len": a.max_len, "ref": ref,
                   "front": [{"att": i.ev.att, "trt": i.ev.trt, "d0": i.ev.d0, "d1": i.ev.d1, "d2": i.ev.d2,
                              "d_un": i.ev.d_un, "routes": i.routes} for i in front]}, f)
    analyze(a.out, a.window, a.threshold)


if __name__ == "__main__":
    main()
