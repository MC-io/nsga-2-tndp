"""Long convergence run with a fixed hypervolume reference point.

Records, every generation, the hypervolume of the feasible first front against
ONE fixed reference point (unlike the per-run reference in history.csv), and
reports when the gain over the previous ``--window`` generations first falls
below ``--threshold`` (relative), and from when on it stays below.  The
objectives of every generation's front are saved too (``fronts.json``), so the
curve can be recomputed for another reference point without rerunning.

Run from the repo root::

    python tools/convergence.py --name mandl --routes 6 --min-len 2 --max-len 8 --gens 1000 \
        --seed 1 --hv-ref 16.3474,249.70 --out results/convergence/mandl
    python tools/convergence.py --name mumford3 --routes 60 --min-len 12 --max-len 25 --gens 1000 \
        --seed 1 --workers 0 --hv-ref 38.1715,5013.80 --out results/convergence/mumford3
    python tools/convergence.py --city arequipa --access tobler --gens 4000 --seed 1 --workers 0 \
        --hv-ref ATT,TRT --out results/convergence/arequipa          # routes etc. default to the city's
    python tools/convergence.py --analyze results/convergence/mandl
    python tools/convergence.py --analyze DIR --hv-ref ATT,TRT        # recompute with another reference
    python tools/convergence.py --compare DIR1 DIR2 ... --hv-ref ATT,TRT   # equal-evaluation comparison

The reference points are documented in docs/convergence.md.  The evaluation cache is
bounded by ``--cache-limit`` (NSGA2Config.cache_limit; results unchanged), and run.json
records the process's peak memory (``peak_memory_mb``, main process only).
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from tndp import NSGA2, NSGA2Config, load_network  # noqa: E402
from tndp.city import ACCESS_MODES, load_city  # noqa: E402
from tndp.nsga2 import hypervolume_2d  # noqa: E402

FIELDS = ["generation", "seconds", "hv_fixed", "best_att", "best_att_trt", "best_trt", "best_trt_att",
          "front_size", "outside_ref", "evaluations"]


def process_memory_mb(peak: bool = True) -> float:
    """Peak (or current) resident memory of this process in MB (working set on Windows)."""
    if sys.platform == "win32":
        import ctypes
        from ctypes import wintypes

        class Counters(ctypes.Structure):
            _fields_ = [("cb", wintypes.DWORD), ("PageFaultCount", wintypes.DWORD)] + [
                (f, ctypes.c_size_t) for f in ("PeakWorkingSetSize", "WorkingSetSize", "QuotaPeakPagedPoolUsage",
                                               "QuotaPagedPoolUsage", "QuotaPeakNonPagedPoolUsage",
                                               "QuotaNonPagedPoolUsage", "PagefileUsage", "PeakPagefileUsage")]

        c = Counters()
        c.cb = ctypes.sizeof(c)
        psapi, kernel32 = ctypes.WinDLL("psapi"), ctypes.WinDLL("kernel32")
        kernel32.GetCurrentProcess.restype = wintypes.HANDLE
        psapi.GetProcessMemoryInfo.argtypes = [wintypes.HANDLE, ctypes.POINTER(Counters), wintypes.DWORD]
        psapi.GetProcessMemoryInfo(kernel32.GetCurrentProcess(), ctypes.byref(c), c.cb)
        return (c.PeakWorkingSetSize if peak else c.WorkingSetSize) / 2**20
    if not peak and os.path.exists("/proc/self/statm"):
        with open("/proc/self/statm") as f:
            return int(f.read().split()[1]) * os.sysconf("SC_PAGE_SIZE") / 2**20
    import resource
    kb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return kb / 2**20 if sys.platform == "darwin" else kb / 2**10     # bytes on macOS, kB on Linux


class FixedRefNSGA2(NSGA2):
    """NSGA-II that additionally logs the fixed-reference hypervolume (no change to the search).

    Long runs would keep every evaluated route set in the evaluation cache (about
    10 kB each on Mumford3, so gigabytes after 400k evaluations); ``cfg.cache_limit``
    bounds it (see NSGA2._evaluate_all).  Unique evaluations are counted with a set of
    key hashes instead of the cache size."""

    def __init__(self, net, cfg, ref):
        super().__init__(net, cfg)
        self.ref = ref
        self.trace: list[dict] = []
        self.fronts: list[list[tuple[float, float]]] = []
        self._seen: set[int] = set()

    def _evaluate_all(self, inds):
        inds = super()._evaluate_all(inds)
        self._seen.update(hash(i.key) for i in inds)
        return inds

    def _log(self, gen, pop, t0):
        super()._log(gen, pop, t0)
        front, seen = [], set()
        for i in sorted((i for i in pop if i.rank == 0 and i.feasible), key=lambda i: i.objectives):
            if i.key not in seen:
                seen.add(i.key)
                front.append(i)
        pts = [i.objectives for i in front]
        self.fronts.append(pts)
        self.trace.append({
            "generation": gen,
            "seconds": time.perf_counter() - t0,
            "hv_fixed": hypervolume_2d(pts, self.ref),
            "best_att": front[0].ev.att if front else math.nan,
            "best_att_trt": front[0].ev.trt if front else math.nan,
            "best_trt": front[-1].ev.trt if front else math.nan,
            "best_trt_att": front[-1].ev.att if front else math.nan,
            "front_size": len(front),
            "outside_ref": sum(not (a < self.ref[0] and t < self.ref[1]) for a, t in pts),
            "evaluations": len(self._seen),
        })


def load_run(folder: str, ref: tuple[float, float] | None = None) -> tuple[dict, list[dict]]:
    """Run metadata and per-generation rows; with ``ref``, HV and the outside count
    are recomputed from the saved fronts."""
    with open(os.path.join(folder, "convergence.csv")) as f:
        rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]
    with open(os.path.join(folder, "run.json")) as f:
        meta = json.load(f)
    if ref is not None and tuple(ref) != tuple(meta["ref"]):
        path = os.path.join(folder, "fronts.json")
        if not os.path.exists(path):
            raise SystemExit(f"{folder}: no fronts.json, cannot recompute HV for another reference")
        with open(path) as f:
            fronts = json.load(f)
        for r, pts in zip(rows, fronts):
            r["hv_fixed"] = hypervolume_2d([tuple(p) for p in pts], ref)
            r["outside_ref"] = sum(not (a < ref[0] and t < ref[1]) for a, t in pts)
        meta = dict(meta, ref=list(ref))
    return meta, rows


def analyze(folder: str, window: int, threshold: float, ref=None) -> None:
    meta, rows = load_run(folder, ref)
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
    print(f"  max points outside the reference box in any generation: {max(r['outside_ref'] for r in rows):.0f}")
    n = int(last["generation"])
    marks = [50, 100, 200, 300, 500, 700, 1000, 1500, 2000, 3000, 4000]
    for g in sorted({m for m in marks if m < n} | {n}):
        r = rows[g]
        print(f"  gen {g:5d}: HV {r['hv_fixed']:10.2f} ({100 * r['hv_fixed'] / hv[-1]:5.1f}% of final)  "
              f"50-gen gain {100 * gains.get(g, math.nan):5.2f}%  "
              f"best ATT {r['best_att']:.3f} ({r['best_att_trt']:.0f})  "
              f"best TRT {r['best_trt']:.0f} ({r['best_trt_att']:.3f})  front {r['front_size']:.0f}  "
              f"outside ref {r['outside_ref']:.0f}  {r['seconds']:.0f} s")


def compare(folders: list[str], ref, checkpoints: list[int]) -> None:
    """Runs side by side at equal numbers of offspring (pop x generations)."""
    runs = [load_run(f, ref) for f in folders]
    print(f"Reference point: {ref}\n")
    print("| Offspring | Run | Generation | HV | Best ATT (TRT) | Best TRT (ATT) | Front | Unique evaluations "
          "| Outside ref | Time |")
    print("|---" * 10 + "|")
    for k in checkpoints:
        for meta, rows in runs:
            g = k // meta["pop"]
            if g >= len(rows):
                continue
            r = rows[g]
            print(f"| {k:,} | pop {meta['pop']}, seed {meta['seed']} | {g} | {r['hv_fixed']:.1f} "
                  f"| {r['best_att']:.3f} ({r['best_att_trt']:.0f}) | {r['best_trt']:.0f} ({r['best_trt_att']:.3f}) "
                  f"| {r['front_size']:.0f} | {r['evaluations']:,.0f} | {r['outside_ref']:.0f} | {r['seconds']:.0f} s |")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--analyze", metavar="DIR", help="only analyse an existing run folder")
    p.add_argument("--compare", metavar="DIR", nargs="+", help="compare run folders at equal offspring counts")
    p.add_argument("--checkpoints", default="50000,100000,200000,300000,400000",
                   help="offspring counts for --compare")
    p.add_argument("--name", help="instance prefix in data/, e.g. mandl")
    p.add_argument("--city", help="a city under data/ instead (e.g. arequipa); routes/min/max default to its values")
    p.add_argument("--od", help="--city: O-D matrix name (default the city's)")
    p.add_argument("--access", default="none", choices=ACCESS_MODES, help="--city: walking time (default none)")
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
    p.add_argument("--log-every", type=int, default=50)
    p.add_argument("--cache-limit", type=int, default=100_000,
                   help="max cached evaluations (0 = unbounded); does not change results")
    a = p.parse_args()
    sys.stdout.reconfigure(line_buffering=True)  # progress visible when redirected
    ref = tuple(map(float, a.hv_ref.split(","))) if a.hv_ref else None
    if a.compare:
        compare(a.compare, ref, [int(x) for x in a.checkpoints.split(",")])
        return
    if a.analyze:
        analyze(a.analyze, a.window, a.threshold, ref)
        return

    if ref is None:
        raise SystemExit("error: a run needs --hv-ref ATT,TRT")
    if bool(a.city) == bool(a.name) or ((a.od or a.access != "none") and not a.city):
        raise SystemExit("error: give --name or --city (--od/--access only with --city)")
    if a.city:
        city = load_city(a.city, a.od, a.access)
        net, a.name = city.net, city.name
        a.routes, a.min_len, a.max_len = (d if v is None else v for v, d in zip(
            (a.routes, a.min_len, a.max_len), (city.n_routes, city.min_len, city.max_len)))
    else:
        data = os.path.join(ROOT, "data")
        net = load_network(os.path.join(data, f"{a.name}_network.csv"), os.path.join(data, f"{a.name}_demand.txt"))
    cfg = NSGA2Config(pop_size=a.pop, generations=a.gens, seed=a.seed, n_routes=a.routes,
                      min_route_len=a.min_len, max_route_len=a.max_len, operators=a.operators,
                      workers=a.workers, log_every=a.log_every, cache_limit=a.cache_limit)
    algo = FixedRefNSGA2(net, cfg, ref)
    _, front = algo.run()
    peak = process_memory_mb()
    print(f"peak memory {peak:.0f} MB (main process), {len(algo._seen)} unique evaluations, "
          f"cache limit {a.cache_limit or 'none'}")
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, "convergence.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(algo.trace)
    with open(os.path.join(a.out, "fronts.json"), "w") as f:
        json.dump(algo.fronts, f, separators=(",", ":"))
    with open(os.path.join(a.out, "run.json"), "w") as f:
        json.dump({"instance": a.name, "gens": a.gens, "pop": a.pop, "seed": a.seed, "operators": a.operators,
                   "routes": a.routes, "min_len": a.min_len, "max_len": a.max_len, "ref": ref,
                   "workers": a.workers, "cache_limit": a.cache_limit, "peak_memory_mb": peak,
                   "unique_evaluations": len(algo._seen)}
                  | ({"city": a.city, "od": city.od, "access": a.access} if a.city else {})
                  | {"front": [{"att": i.ev.att, "trt": i.ev.trt, "d0": i.ev.d0, "d1": i.ev.d1, "d2": i.ev.d2,
                                "d_un": i.ev.d_un, "routes": i.routes} for i in front]}, f)
    analyze(a.out, a.window, a.threshold)


if __name__ == "__main__":
    main()
