# Demand-guided operators: random vs demand stop selection

**Summary** (Mandl 10 seeds; Mumford3 10 seeds × 3 variants; same budget; fixed hypervolume reference):
- **Demand-gain stop selection on its own changes nothing measurable.**
  - Mandl: HV p = 0.97.
  - Mumford3: HV p = 0.97; best ATT, best TRT and ATT at best TRT are all non-significant after Holm correction.
  - On Mumford3 it does not make routes longer either: 87% of front routes sit at `min_len`, against 86% with random selection.
  - It costs about 5% (Mandl) to 12% (Mumford3) more run time.
- **The initialisation restriction** (`--restrict-init`: initial demand-guided routes only from OD pairs whose shortest path already has ≥ `min_len` stops) is what lengthens routes on Mumford3: 76% at `min_len`. It is also significantly **worse**:
  - HV −4.8% vs random (p = 0.0005, Holm-adjusted);
  - best TRT 2810 vs 2730 (p = 0.0005).

  On Mumford3 those long OD pairs carry only 0.6% of the demand. The flag is now off by default.
- **The Mandl operator-end gap** was a seed-1 artifact. Over 10 seeds the original operators already reach ATT 13.480 at TRT 63, the value of Mumford (2013) Table III and John et al. (2014).
- **The 3-seed Mumford3 indication** in the first version of this note ("demand without the restriction: HV +3.0% vs random") **does not hold** at 10 seeds (+0.5%, p = 0.97). Random seeds 1–3 happened to be weak.

The evaluator, the objectives, the constraints and the NSGA-II core are unchanged.

## 1. What changed

### Demand gain

Take a route *r* of solution *S* and a candidate stop *v* adjacent to one of *r*'s terminals. The gain of *v* is

  gain(v) = Σ_{s ∈ r} (D[v,s] + D[s,v]) · [no route of S contains both v and s]

That is the demand between *v* and the stops already on *r*, in both directions, that no other route serves directly (with zero transfers). Because *v* is not on *r*, any route through both *v* and *s* is another route. A single boolean matrix `direct_pairs(S)` (pairs that share a route) is therefore enough, whether or not *r* itself is included. `D + Dᵀ` is precomputed once (`TransitNetwork.pair_demand`). One gain costs one fancy-indexed row slice of length |r|.

Code: `tndp/operators.py`, functions `direct_pairs`, `demand_gain`, `pick_extension` and `extend_guided`. Unit tests are in `tests/test_demand_gain.py` (`python -m unittest discover tests`). On a 6-node hand-checked example they check:
- the gains are 18 and 7 for the two candidates, and pairs already served directly are excluded;
- the gain does not depend on whether *r* itself is in `direct`;
- the pick frequency is proportional to gain, `p_random = 1` gives a uniform pick, and zero-gain candidates keep a chance;
- extended routes stay simple paths, and results are reproducible.

Further tests check that `restrict_init` has no effect in random mode and does change the demand-mode initialisation.

### Sampling rule (keeps diversity)

`pick_extension` works in two steps:
- With probability `p_random` (default 0.2) it picks a candidate (terminal, stop) uniformly at random.
- Otherwise it picks with probability ∝ gain + ε. ε is 10⁻³ × the mean candidate gain, so a zero-gain stop is never impossible. If all gains are 0 the pick is uniform.

All draws use the run's seeded `random.Random`.

### Where it is applied (`--operators demand`)

| Place | Random mode (original) | Demand mode |
|---|---|---|
| Initialisation, demand-guided routes (50%) | OD pair ∝ demand; shortest path padded to `min_len` with random stops | Padding by demand gain against the routes built so far. With `--restrict-init` (off by default), the OD pair is drawn ∝ demand **only among pairs whose shortest path has `min_len`–`max_len` stops** (`TransitNetwork.od_cum_by_length`; falls back to all pairs if those carry no demand). |
| `grow_shrink`, grow half | random terminal neighbour | candidate (end, stop) by demand gain; `direct` updated after every added stop |
| `repair`, too-short routes | random extension per route | first cut all too-long routes, then extend each short route by demand gain against the whole set |
| `replace_route`, padding of the new route | random | demand gain against the kept routes (same helper as initialisation; not listed in the task, but it is the same padding mechanism) |

Not changed, and still random: the random-walk half of the initialisation, routes added by repair to refill `n_routes`, the detours of `reroute`, and the shrink half of `grow_shrink`.

### Switch and reproducibility

- **Flags:**
  - `--operators {random,demand}` (default `random` since this experiment; it was `demand` while the runs below were made, and every run sets the mode explicitly);
  - `--p-random` (default 0.2);
  - `--restrict-init` (default off).

  These are also exposed as `NSGA2Config.operators`, `p_random` and `restrict_init`.
- In random mode every operator follows exactly the original code path and RNG call sequence. Verified:
  - **Mandl** (seed 1, 6 routes, 2–8 stops, 200 gens): `pareto_front.csv` is byte-identical to the pre-change output. `history.csv` is identical except for wall-clock seconds. Best ATT 10.281 @ TRT 177, best TRT 63 @ ATT 14.588.
  - **Mumford3** (seed 262283, 100 gens, all cores): reproduces the earlier logged run exactly. Best ATT 30.130 @ 3348, best TRT 2733 @ 31.473, front of 31.
- **Making the restriction a flag changed nothing else:**
  - Mandl demand mode reproduces its earlier front byte for byte. Every Mandl shortest path has ≤ 7 stops, so the restriction never removed a pair there, and the Mandl demand results below hold for either setting.
  - On Mumford3, seeds 1–3 of `demand_restricted` and of `demand` reproduce the earlier restricted runs and the earlier monkeypatched ablation exactly.
- `tools/verify_mandl.py` still reproduces all published Mandl values (the evaluator is untouched).

## 2. Experiment

| Instance | Routes | Stops | Pop | Generations | Seeds | Variants | Workers |
|---|---|---|---|---|---|---|---|
| Mandl | 6 | 2–8 | 100 | 200 | 1–10 | random, demand | 1 |
| Mumford3 | 60 | 12–25 | 100 | 100 | 1–10 | random, demand, demand_restricted | 0 (12 cores) |

All runs used the same machine (12 cores, Windows 11, Python 3.13, scipy 1.18). They ran sequentially, interleaved by seed, so the timings are comparable.

**Hypervolume** uses **one fixed reference point per instance**, shared by all runs and variants:
- Mandl: (ATT 16.3474, TRT 249.70).
- Mumford3: (ATT 36.6586, TRT 4496.80).

Later long runs outgrew the Mumford3 box, and `docs/convergence.md` introduces wider points. Re-scored with the widened point (38.1715, 5013.80), the 10-seed Mumford3 conclusions below are unchanged: random vs demand HV p = 1.00; demand_restricted HV −3.6%, Holm p = 0.0005 against both.

Each point is 1.1 × the worst ATT and TRT over the union of the final fronts of the first experiment (Mandl 20 runs, Mumford3 6 runs). They are kept fixed for all later runs. Every front point of the 30 Mumford3 runs lies inside the Mumford3 box. The per-run HV in `history.csv` is a different quantity and not comparable.

**Statistics.** Two-sided Mann-Whitney U per pair of variants, with Holm correction over the three pairs of each metric. "Routes at min_len" counts every route of every solution on the final fronts (mean over seeds). Medians are over seeds.

Reproduce:

```
python tools/compare_operators.py run --name mandl --routes 6 --min-len 2 --max-len 8 --gens 200 --seeds 1-10 --out results/compare/mandl
python tools/compare_operators.py run --name mumford3 --routes 60 --min-len 12 --max-len 25 --gens 100 --seeds 1-10 \
    --workers 0 --modes random demand demand_restricted --out results/compare/mumford3_10seeds
python tools/compare_operators.py report results/compare/mandl results/compare/mumford3_10seeds \
    --hv-ref results/compare/mumford3_10seeds=36.6586,4496.80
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
- `min_len` = 2, so padding almost never happens, and the initialisation restriction is a no-op.
- Lengths are already bimodal: short routes on the operator end, 8-stop routes on the passenger end. Best-passenger solutions have 0% of routes at `min_len` in both modes.

### 2.2 Mumford3 (10 seeds)

| Variant | Best ATT (TRT) | Median best ATT | Best TRT (ATT) | Median best TRT | Median ATT at best TRT | HV median | HV best | Best-passenger d0 / d1 / d2 / d_un (best run) | Median best-passenger d0 | Median time |
|---|---|---|---|---|---|---|---|---|---|---|
| random | **29.877** (3560) | 30.177 | **2717** (32.484) | **2730.5** | 32.368 | 11093.0 | **11733.6** | 29.0 / 62.3 / 8.7 / 0.0 | 28.4% | **49.7 s** |
| demand | 29.974 (3899) | 30.175 | 2721 (31.906) | 2739.0 | **32.024** | **11153.8** | 11459.4 | 31.2 / 58.4 / 10.2 / 0.2 | 28.7% | 55.6 s |
| demand_restricted | 30.011 (3999) | **30.153** | 2756 (32.556) | 2809.5 | 32.149 | 10564.1 | 10838.1 | 29.3 / 59.1 / 11.5 / 0.1 | 29.0% | 57.2 s |

Pairwise tests (two-sided Mann-Whitney U, n = 10 per variant, Holm-adjusted p over the three pairs of each metric):

| Metric | random vs demand | random vs demand_restricted | demand vs demand_restricted |
|---|---|---|---|
| HV | 11093 vs 11154; U = 49, p = 0.97 (Holm 0.97) | 11093 vs 10564; U = 100, p = 0.0002 (**Holm 0.0005**) | 11154 vs 10564; U = 100, p = 0.0002 (**Holm 0.0005**) |
| Best ATT | 30.177 vs 30.175; U = 52, p = 0.91 (Holm 1.0) | 30.177 vs 30.153; U = 52, p = 0.91 (Holm 1.0) | 30.175 vs 30.153; U = 45, p = 0.73 (Holm 1.0) |
| Best TRT | 2730.5 vs 2739; U = 30.5, p = 0.15 (Holm 0.15) | 2730.5 vs 2809.5; U = 0, p = 0.0002 (**Holm 0.0005**) | 2739 vs 2809.5; U = 2, p = 0.0003 (**Holm 0.0007**) |
| ATT at best TRT | 32.368 vs 32.024; U = 74, p = 0.076 (Holm 0.23) | 32.368 vs 32.149; U = 56, p = 0.68 (Holm 1.0) | 32.024 vs 32.149; U = 42, p = 0.57 (Holm 1.0) |

The separation is complete:
- Every `demand_restricted` run has a lower HV than every run of the other two variants (U = 100 of 100).
- Every `demand_restricted` run has a higher best TRT than every random run: 2756–2832 vs 2717–2740.
- Against demand, the restricted variant's best TRT is higher in 98 of 100 run pairs.

Unrestricted `demand` has a lower operator-end ATT than random for 7 of the 10 seeds (32.02 vs 32.37 median). That is not significant (p = 0.076 raw, 0.23 after Holm).

Route lengths:

| Variant | Routes at min_len: whole front / best passenger / best operator | Mean length of best-passenger routes | Max length on the fronts |
|---|---|---|---|
| random | 86.0% / 30% / 99% | 13.92 | 25 |
| demand | 87.5% / 43% / 99% | 13.37 | 25 |
| demand_restricted | 76.0% / 24% / 99% | 14.96 | 25 |

| Variant | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 21 | 22 | 23 | 24 | 25 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| random | 85.7 | 7.6 | 3.0 | 1.2 | 0.7 | 0.4 | 0.3 | 0.2 | 0.2 | 0.1 | 0.1 | 0.0 | 0.1 | 0.1 |
| demand | 87.1 | 6.8 | 2.8 | 1.1 | 0.7 | 0.4 | 0.3 | 0.2 | 0.2 | 0.1 | 0.1 | 0.1 | 0.0 | 0.1 |
| demand_restricted | 75.9 | 9.2 | 4.1 | 3.0 | 1.6 | 1.8 | 1.0 | 0.9 | 0.7 | 0.4 | 0.4 | 0.5 | 0.3 | 0.2 |

(share of all routes on the final fronts, %)

**Do longer routes pay off?** For each route of the best-passenger solutions (600 routes per variant), take its *exclusive* direct demand: demand between two of its stops that no other route of the solution serves directly.
- In every variant, routes above `min_len` carry 0.50–0.51% of total demand each, against 0.27–0.36% for routes at `min_len`.
- The correlation between length and exclusive direct demand is 0.66–0.78.
- So selection keeps long routes where they carry demand, in all three variants. Demand-gain stop selection does not produce more of them.

Run time: demand mode is 12% and demand_restricted 15% slower than random. The operators run serially, so their extra cost shows when evaluation is parallel.

The full per-seed table is printed by the `report` command above.

## 3. Comparison with the literature (verified values, `docs/mandl_verification.md`)

Our figures are the **best over our seeds**, which matches how the papers report the best over their runs.

Budget, as offspring evaluations per instance (pop × generations × runs):

| | Ours | M13 Tab. IV | M13 Tab. III | JML14 Tab. 2 Alg. B |
|---|---|---|---|---|
| Mandl | 100 × 200 × 10 = 0.2 M | 200 × 200 × 20 = 0.8 M | 200 × 3000 × 10 = 6 M | 200 × 200 × 20 = 0.8 M |
| Mumford3 | 100 × 100 × 10 = 0.1 M per variant | 0.8 M | – | 0.8 M |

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
| Ours, random (0.1 M) | 29.877 (3560) | 2717 (32.484) |
| Ours, demand (0.1 M) | 29.974 (3899) | 2721 (31.906) |
| Ours, demand_restricted (0.1 M) | 30.011 (3999) | 2756 (32.556) |

Caveats:
- The two ends of a front are not single comparable numbers. A best ATT reached at a different TRT is a different trade-off, and our Mumford3 fronts span only TRT ≈ 2720–4100, while JML14's spans 2301–6320.
- With all three variants, at 1/8 of JML14's budget, our Mumford3 runs beat M13 Table IV at both ends. They do not reach JML14's ATT 29.50 (our best is 29.877) or its TRT 2301.

## 4. Conclusion

- **Did routes get longer where useful?**
  - Only with the initialisation restriction: 76% of front routes at `min_len` instead of 86%.
  - Demand-gain stop selection alone leaves the length distribution unchanged (87%).
  - In all variants, the routes that are longer are the ones carrying more exclusive direct demand. Selection already keeps long routes where they pay off; random padding was not what held them back.
  - The operator end stays at 99% minimum-length routes in every variant. That is the constraint binding where TRT is minimised, not a weakness.
  - The original "93% at min_len" figure came from a single front that lay mostly near the operator end. Over 10 random-mode seeds the share is 86%, and 30% for best-passenger solutions.
- **Did d0 rise?** No, not meaningfully. Median best-passenger d0 on Mumford3 is 28.4% (random), 28.7% (demand) and 29.0% (restricted). On Mandl it is unchanged at 95.6%.
- **Did the operator-end gap close?**
  - **Mandl:** there was no operator gap to close. Seed 1's 14.588 was an unlucky run; over 10 seeds the original operators reach 13.480 at TRT 63, equal to M13 Table III and JML14.
  - **Mumford3:** no variant closes the gap to JML14 (TRT 2301, ATT 29.50).
    - The restriction makes the operator end significantly worse (best TRT +79).
    - Unrestricted demand mode only shows a non-significant trend toward lower ATT at the operator end.
    - The remaining gap is most plausibly a budget (1/8) and algorithm difference, not a stop-selection one.
- **For the thesis:** demand-gain stop selection is a negative result. It is cheap and does no harm, but it brings no measurable gain on either instance. Restricting the initialisation to OD pairs whose paths already have a valid length is clearly harmful on instances with a large `min_len`.

**Open choices and next steps** (not done):
- The default was switched to `--operators random` after this experiment: equivalent quality, about 12% faster on Mumford3. Demand mode remains available as `--operators demand`.
- A gain per minute of added route time remains untested. The current gain ignores the TRT cost of a stop.
- `p_random` sensitivity is untested.
- Longer Mumford3 runs are needed: these fronts are not converged at 100 generations.
