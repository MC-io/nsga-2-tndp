# Demand-guided operators: random vs demand stop selection

**Summary.**
- **Mandl:** demand-guided stop selection makes no measurable difference (fixed-reference hypervolume p = 0.97 over 10 seeds).
- **Operator-end gap on Mandl:** it was a seed-1 artifact, not an operator weakness. Over 10 seeds the original operators already reach ATT 13.48 at TRT 63, the value of Mumford (2013) Table III and John et al. (2014).
- **Mumford3, routes:** routes do get longer and slightly more passengers travel direct, but only modestly. Best-passenger solutions have 19% of routes at `min_len` instead of 52%, and best-passenger d0 is 29.0% vs 27.3% (medians over seeds).
- **Mumford3, front:** the front moves toward higher TRT, the operator end gets worse and hypervolume drops 3.6%. An ablation traces this to the initialisation rule (OD pairs restricted to paths that already have ≥ `min_len` stops). With that rule off and demand-gain selection kept, Mumford3 hypervolume is 3.0% *above* random, with the best ATT of all runs (29.974). That ablation has only 3 seeds.

The evaluator, the objectives, the constraints and the NSGA-II core are unchanged.

## 1. What changed

### Demand gain

Take a route *r* of solution *S* and a candidate stop *v* adjacent to one of *r*'s terminals. The gain of *v* is

  gain(v) = Σ_{s ∈ r} (D[v,s] + D[s,v]) · [no route of S contains both v and s]

That is the demand between *v* and the stops already on *r*, in both directions, that no other route serves directly (with zero transfers). Because *v* is not on *r*, any route through both *v* and *s* is another route. A single boolean matrix `direct_pairs(S)` (pairs that share a route) is therefore enough, whether or not *r* itself is included. `D + Dᵀ` is precomputed once (`TransitNetwork.pair_demand`). One gain costs one fancy-indexed row slice of length |r|.

Code: `tndp/operators.py`, functions `direct_pairs`, `demand_gain`, `pick_extension` and `extend_guided`. Unit tests on a 6-node hand-checked example are in `tests/test_demand_gain.py` (`python -m unittest discover tests`). They check that the gain is 18 and 7 for the two candidates, that pairs served directly are excluded, that the result does not depend on whether *r* is in `direct`, that the pick frequency is proportional to gain, that `p_random = 1` gives a uniform pick, that zero-gain candidates keep a chance, that extended routes stay simple paths, and that results are reproducible.

### Sampling rule (keeps diversity)

`pick_extension` works in two steps:
- With probability `p_random` (default 0.2) it picks a candidate (terminal, stop) uniformly at random.
- Otherwise it picks with probability ∝ gain + ε. ε is 10⁻³ × the mean candidate gain, so a zero-gain stop is never impossible. If all gains are 0 the pick is uniform.

All draws use the run's seeded `random.Random`.

### Where it is applied (`--operators demand`)

| Place | Random mode (original) | Demand mode |
|---|---|---|
| Initialisation, demand-guided routes (50%) | OD pair ∝ demand; shortest path padded to `min_len` with random stops | OD pair ∝ demand **among pairs whose shortest path has `min_len`–`max_len` stops** (`TransitNetwork.od_cum_by_length`; falls back to all pairs if those carry no demand); any padding by demand gain against the routes built so far |
| `grow_shrink`, grow half | random terminal neighbour | candidate (end, stop) by demand gain; `direct` updated after every added stop |
| `repair`, too-short routes | random extension per route | first cut all too-long routes, then extend each short route by demand gain against the whole set |
| `replace_route`, padding of the new route | random | demand gain against the kept routes (same helper as initialisation; not listed in the task, but it is the same padding mechanism) |

Not changed, and still random: the random-walk half of the initialisation, routes added by repair to refill `n_routes`, the detours of `reroute`, and the shrink half of `grow_shrink`.

### Switch and reproducibility

- `--operators {demand,random}` (default `demand`) and `--p-random` (default 0.2); also exposed as `NSGA2Config.operators` and `NSGA2Config.p_random`.
- In random mode every operator follows exactly the original code path and RNG call sequence. Verified:
  - **Mandl** (seed 1, 6 routes, 2–8 stops, 200 gens): `pareto_front.csv` is byte-identical to the pre-change output. `history.csv` is identical except for wall-clock seconds. Best ATT 10.281 @ TRT 177, best TRT 63 @ ATT 14.588.
  - **Mumford3** (seed 262283, 100 gens, all cores): reproduces the earlier logged run exactly. Best ATT 30.130 @ 3348, best TRT 2733 @ 31.473, front of 31.
- `tools/verify_mandl.py` still reproduces all published Mandl values (the evaluator is untouched).

## 2. Experiment

| Instance | Routes | Stops | Pop | Generations | Seeds | Workers | Machine |
|---|---|---|---|---|---|---|---|
| Mandl | 6 | 2–8 | 100 | 200 | 1–10 | 1 | 12 cores, Windows 11, Python 3.13, scipy 1.18 |
| Mumford3 | 60 | 12–25 | 100 | 100 | 1–3 | 0 (12) | same |

Both modes use the same seeds and budget. Runs were sequential, so the timings are comparable.

**Hypervolume** uses **one fixed reference point per instance**, shared by all runs and both modes: 1.1 × the worst ATT and TRT over the union of all final fronts of that instance.
- Mandl: (ATT 16.3474, TRT 249.70).
- Mumford3: (ATT 36.6586, TRT 4496.80).

These values are fixed here, so further runs can be scored against the same point with `--hv-ref`. The per-run HV in `history.csv` is a different quantity and not comparable.

"Routes at min_len" counts every route of every solution on the final fronts. Medians and means are taken over seeds.

Reproduce:

```
python tools/compare_operators.py run --name mandl --routes 6 --min-len 2 --max-len 8 --gens 200 --seeds 1-10 --out results/compare/mandl
python tools/compare_operators.py run --name mumford3 --routes 60 --min-len 12 --max-len 25 --gens 100 --seeds 1-3 --workers 0 --out results/compare/mumford3
python tools/compare_operators.py report results/compare/mandl results/compare/mumford3
```

### 2.1 Mandl (10 seeds)

| Mode | Best ATT (TRT) | Median best ATT | Best TRT (ATT) | Median ATT at TRT 63 | HV median | HV best | Best-passenger d0 / d1 / d2 / d_un | Routes at min_len | Mean / max route length | Median time |
|---|---|---|---|---|---|---|---|---|---|---|
| random | 10.192 (214) | 10.281 | 63 (13.480) | 13.516 | 1054.9 | 1063.2 | 96.8 / 3.2 / 0.0 / 0.0 | 31.2% | 4.82 / 8 | 13.8 s |
| demand | 10.181 (217) | 10.292 | 63 (13.480) | 13.516 | 1054.7 | 1059.7 | 97.1 / 2.9 / 0.0 / 0.0 | 28.1% | 4.85 / 8 | 14.5 s |

- **Hypervolume:** Mann-Whitney U = 49, p = 0.97, so there is no difference.
- **d0:** the median best-passenger d0 is 95.6% in both modes. The median d0 over the whole front is 87.6% in both modes.
- **Operator end:** both modes reach 13.480 at TRT 63 on 2 seeds each, and the median is 13.516.
  - Demand mode has two weak seeds at the operator end: 14.357 (seed 8) and 14.861 (seed 9).
  - Random mode has one: 14.588 (seed 1, the regression seed).
  - Demand seed 4 has no TRT-63 solution; its minimum TRT is 64 at ATT 13.405.

Route-length distribution (all routes on the final fronts, %):

| Mode | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|
| random | 31.3 | 13.3 | 8.5 | 1.6 | 7.1 | 11.0 | 27.3 |
| demand | 28.1 | 13.3 | 11.1 | 2.5 | 7.5 | 12.9 | 24.6 |

No effect is expected on Mandl:
- `min_len` = 2, so padding almost never happens and the initialisation restriction removes nothing that matters.
- Lengths are already bimodal: short routes on the operator end, 8-stop routes on the passenger end. Best-passenger solutions have 0% of routes at `min_len` in both modes.

### 2.2 Mumford3 (3 seeds)

| Mode | Best ATT (TRT) | Median best ATT | Best TRT (ATT) | Median ATT at best TRT | HV median | HV best | Best-passenger d0 / d1 / d2 / d_un | Routes at min_len (front / best passenger / best operator) | Mean / max route length | Median time |
|---|---|---|---|---|---|---|---|---|---|---|
| random | 30.039 (3246) | 30.307 | 2724 (32.453) | 32.303 | 11012.2 | 11453.8 | 29.1 / 62.5 / 8.4 / 0.1 | 91.4% / 52% / 100% | 12.17 / 25 | 47.9 s |
| demand | 30.071 (4088) | 30.144 | 2790 (33.326) | 32.975 | 10616.8 | 10838.2 | 29.4 / 59.4 / 11.0 / 0.2 | 81.5% / 19% / 100% | 12.67 / 25 | 55.8 s |
| demand, no init restriction (ablation) | **29.974** (3899) | **30.048** | **2723** (31.948) | **32.079** | **11338.2** | 11422.3 | 31.2 / 58.4 / 10.2 / 0.2 | 83.1% / 30% / 99% | 12.40 / 25 | 53.0 s |

Per seed:

| Mode | Seed | Front | Best ATT (TRT) | Best TRT (ATT) | HV | Best-passenger d0 | Best-operator d0 |
|---|---|---|---|---|---|---|---|
| random | 1 | 37 | 30.307 (3165) | 2736 (32.096) | 11012.2 | 27.2 | 23.3 |
| random | 2 | 37 | 30.039 (3246) | 2733 (32.303) | 11453.8 | 29.1 | 23.6 |
| random | 3 | 32 | 30.338 (3450) | 2724 (32.453) | 11006.4 | 27.3 | 23.2 |
| demand | 1 | 35 | 30.144 (3842) | 2823 (31.604) | 10616.8 | 29.0 | 23.5 |
| demand | 2 | 38 | 30.071 (4088) | 2790 (33.326) | 10838.2 | 29.4 | 20.1 |
| demand | 3 | 35 | 30.295 (3986) | 2821 (32.975) | 10182.2 | 27.4 | 21.4 |
| ablation | 1 | 33 | 30.048 (3314) | 2733 (32.079) | 11422.3 | 29.4 | 24.8 |
| ablation | 2 | 36 | 30.171 (3344) | 2723 (31.948) | 11302.4 | 28.6 | 23.5 |
| ablation | 3 | 42 | 29.974 (3899) | 2744 (32.662) | 11338.2 | 31.2 | 24.0 |

Route-length distribution (all routes on the final fronts, %):

| Mode | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 21 | 22 | 23 | 24 | 25 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| random | 91.5 | 5.4 | 1.6 | 0.3 | 0.4 | 0.2 | 0.3 | 0.2 | 0.1 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| demand | 81.5 | 6.5 | 2.9 | 2.4 | 1.3 | 1.5 | 0.9 | 0.8 | 0.3 | 0.4 | 0.7 | 0.5 | 0.3 | 0.2 |
| ablation | 82.3 | 8.6 | 3.8 | 1.9 | 1.3 | 0.6 | 0.3 | 0.3 | 0.3 | 0.1 | 0.1 | 0.2 | 0.0 | 0.2 |

**Do the longer routes pay off?** For each route of the best-passenger solutions, take its *exclusive* direct demand: demand between two of its stops that no other route of the solution serves directly.
- In all modes, routes above `min_len` carry about twice as much as routes at `min_len`: 0.50–0.54% vs 0.25–0.33% of total demand per route.
- The correlation between route length and exclusive direct demand is 0.65–0.82.
- So routes are lengthened where demand justifies it. The effect on d0 is small, though: about +2 points.

**Ablation.** In the "no init restriction" run, everything is in demand mode except that the initial demand-guided routes are drawn from all OD pairs, as in random mode. It was run with the same seeds and budget, scored against the same reference point, and implemented as a one-off monkeypatch of `od_cum_by_length`, so no repository code changed. With only 3 seeds it is an indication, not a result.

Run time: demand mode is about 5% slower on Mandl and about 16% slower on Mumford3. The operators run serially, so their extra cost shows more when evaluation is parallel.

## 3. Comparison with the literature (verified values, `docs/mandl_verification.md`)

Our figures are the **best over our seeds**, which matches how the papers report the best over their runs.

Budget, as offspring evaluations per instance (pop × generations × runs):

| | Ours | M13 Tab. IV | M13 Tab. III | JML14 Tab. 2 Alg. B |
|---|---|---|---|---|
| Mandl | 100 × 200 × 10 = 0.2 M | 200 × 200 × 20 = 0.8 M | 200 × 3000 × 10 = 6 M | 200 × 200 × 20 = 0.8 M |
| Mumford3 | 100 × 100 × 3 = 0.03 M | 0.8 M | – | 0.8 M |

**Mandl, 6 routes**

| Source (budget) | Best ATT (TRT) | Best TRT (ATT) | Best-passenger d0 / d1 / d2 / d_un |
|---|---|---|---|
| M13 Table IV (0.8 M) | 10.33 (224) | 63 (15.13) | 94.54 / 5.14 / 0.32 / 0.00 |
| M13 Table III (6 M) | 10.27 (221) | 63 (13.48) | 95.38 / 4.56 / 0.06 / 0.00 |
| JML14 Table 2, Alg. B (0.8 M) | 10.25 (212) | 63 (13.48) | not reported |
| Ours, random (0.2 M) | 10.192 (214) | 63 (13.480) | 96.8 / 3.2 / 0.0 / 0.0 |
| Ours, demand (0.2 M) | 10.181 (217) | 63 (13.480) | 97.1 / 2.9 / 0.0 / 0.0 |

**Mumford3**

| Source (budget) | Best ATT (TRT) | Best TRT (ATT) |
|---|---|---|
| M13 Table IV (0.8 M) | 31.44 (6665) | 2830 (36.92) |
| JML14 Table 2, Alg. B (0.8 M) | 29.50 (6320) | 2301 (36.12) |
| Ours, random (0.03 M) | 30.039 (3246) | 2724 (32.453) |
| Ours, demand (0.03 M) | 30.071 (4088) | 2790 (33.326) |
| Ours, demand without init restriction (0.03 M) | 29.974 (3899) | 2723 (31.948) |

Caveats:
- The two ends of a front are not single comparable numbers. A best ATT reached at a different TRT is a different trade-off, and our Mumford3 fronts span only TRT ≈ 2720–4100, while JML14's spans 2301–6320.
- At 1/27 of JML14's budget, our Mumford3 runs beat M13 Table IV at both ends but do not reach JML14's ATT 29.50 or its TRT 2301.

## 4. Conclusion

- **Did routes get longer where useful?** Yes, on Mumford3:
  - The share at `min_len` falls from 91% to 82% over the whole front and from 52% to 19% in best-passenger solutions.
  - The longer routes are the ones that carry the most exclusive direct demand.
  - The operator end stays at 100% minimum-length routes. That is the constraint binding where TRT is minimised, not a weakness. Part of the original "93% at min_len" diagnosis simply reflects that most front solutions lie near the operator end.
  - On Mandl the distribution barely moves (31% → 28%), as expected with `min_len` = 2.
- **Did d0 rise?** Only slightly. Best-passenger d0 rises 1.7 points with full demand mode and 2.1 with the ablation on Mumford3 (median over 3 seeds); on Mandl it is unchanged. Lengthening routes by demand gain alone does not change the transfer structure much.
- **Did the operator-end gap close?**
  - **Mandl:** there was no operator gap to close. Seed 1's 14.588 was an unlucky run; over 10 seeds the original operators reach 13.480 at TRT 63, equal to M13 Table III and JML14, with a median of 13.516. Demand mode is equal on this point, and its fixed-reference HV is statistically indistinguishable from random.
  - **Mumford3:** demand mode *as specified* widens the operator-end gap: best TRT 2724 → 2790 and median ATT at best TRT 32.30 → 32.98, with HV −3.6%.
    - The cause is the initialisation restriction. With `min_len` = 12, only long-distance OD pairs qualify, so the initial routes run between distant nodes and the population starts, and largely stays, at higher TRT.
    - Without that restriction, demand-gain selection improves on random at both ends in this small sample: HV median +3.0%, best ATT 29.974, ATT at best TRT 32.08 vs 32.30.
    - The gap to JML14 (ATT 29.50; TRT 2301) remains and is most plausibly a budget and algorithm difference, not an operator one.

**Recommended next steps** (not done):
- make the initialisation restriction optional and off by default;
- confirm the ablation with ≥ 10 Mumford3 seeds;
- try a gain per minute of added route time, because the current gain ignores the TRT cost of a stop;
- check sensitivity to `p_random`.
