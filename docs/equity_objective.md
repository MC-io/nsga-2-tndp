# Equity objective f3: Theil index of accessibility

A third objective that measures how unevenly access to opportunities is spread over the zones, added to ATT and TRT. Option `--objectives att,trt,equity`; the default `att,trt` is unchanged and bit-identical to the code before this change.

**Summary (Mandl, 6 routes, 2–8 stops, pop 100, 300 generations, seeds 1–10)**
- **f3 conflicts with ATT, but the conflict is hidden by TRT.** Over the whole 3-objective front ρ(ATT, f3) is +0.38 (median), because high-TRT networks are good at both. Within a TRT band, ρ(ATT, f3) is −0.49 to −0.97 for every band above TRT 100. Each front holds 10–17 points that trade ATT against f3 alone: from best ATT (about 10.25) to best f3 (ATT about 11.3) costs about 1 minute of ATT (median +10%) and buys about 22% lower f3 (median). f3 conflicts strongly with TRT (ρ −0.83).
- **The standard formulation leaves equity on the table, but mostly at a price in TRT.** At matched ATT the 3-objective fronts reach 13–44% lower f3 (median 31%, all bins p ≤ 0.04), using more route time. At no worse ATT and TRT only 22 of 568 standard-front points have a lower-f3 counterpart (median −2.6%). Allowing ATT +1% and TRT +5%, 419 of 568 do (median −10.7%).
- **Lower f3 comes from levelling down the over-served zones, not from lifting the worst-served.** The lowest-f3 network of every seed has f3 26–28% below R_ref, but its mean accessibility is 92–93% of R_ref, close to the guard floor, and its worst-served 20% are at 0.98–1.00 of R_ref. The 3-objective fronts do contain networks that serve the worst 20% better (best: 1.014–1.028 × R_ref, against 0.989–1.018 on the standard fronts), but those are not the low-f3 ones.
- **The guard removes the operator end of the front.** Every standard-front point with TRT below 75 has mean accessibility 0.79–0.90 of R_ref and fails the 0.9 guard (124 of 692 points). The 3-objective fronts span TRT 76–240 and ATT 10.23–12.37.
- **Cost to the classic trade-off: small.** The 2-D (ATT, TRT) hypervolume of the 3-objective fronts is 1.8% below that of the guard-feasible standard fronts (p = 0.0002). Best ATT is the same (median 10.279 vs 10.281).
- **f3 is sensitive enough to guide the search.** f3 varies by a factor of 2 along the front. The best f3 of each seed lies within 3% of the others (0.01502–0.01547) and has converged by generation 200. The 3-D hypervolume of the 3-objective fronts is 29% above that of the standard fronts (p = 0.0002). β changes f3's scale but hardly its ranking (Spearman 0.98 for β × 0.5, 0.997 for β × 2). The guard level matters much more than β: guard 1.0 leaves a narrow front (37–92 points, ATT ≤ 10.43, TRT ≥ 145).

**Mumford0 (12 routes, 2–15 stops, pop 100, 1000 generations, seeds 1–10) shows the same pattern, more strongly.**
- Within TRT bands, ρ(ATT, f3) is −0.57 to −0.92, and the overall front ρ is −0.17.
- At matched ATT, f3 is 44–78% lower (median 58%).
- Minimum-f3 networks sit at the guard floor (Ā 0.900–0.913 × R_ref), with worst20 at 0.98–1.00 × R_ref.
- The guard is far more binding here: 535 of 994 standard-front points fail it, and the 3-objective front starts at TRT about 240 instead of 94.
- Best f3 is still improving at generation 1000, so Mumford0 needs a longer budget for f3 than the 2-objective HV criterion suggests.

**How large are these differences?** For small dispersions the Theil index is ≈ CV²/2 (checked: within 1% on these networks).
- Mandl's R_ref has a coefficient of variation of accessibility of 0.20, and the minimum-f3 networks 0.18.
- Mumford0 goes from 0.11 to 0.05–0.07.
- The populated zones' accessibility spans 0.69–1.32 × Ā (Mandl R_ref) and 0.78–1.20 × Ā (Mumford0 R_ref).

## 1. Definition

For a route set R and zones (nodes) z, k:

| Quantity | Definition |
|---|---|
| Travel time τ_zk | the passenger trip time from z to k of the existing assignment: in-vehicle time + 5 min per transfer, for **all** pairs (also pairs without demand) |
| Population | p_z = Σ_j d_zj (outgoing demand) |
| Opportunities | O_k = Σ_i d_ik (attracted demand) |
| Accessibility | A_z = Σ_{k ≠ z} O_k · exp(−β τ_zk) |
| Mean accessibility | Ā = (1/P) Σ_z p_z A_z, P = Σ_z p_z |
| **f3** (minimised) | (1/P) Σ_z p_z (A_z/Ā) ln(A_z/Ā) |
| Per-zone contribution | c_z = (p_z/P)(A_z/Ā) ln(A_z/Ā), with Σ_z c_z = f3 |
| Decay β | ln 2 / (demand-weighted median street shortest-path time), once per instance |
| Guard | Ā(R) ≥ guard · Ā(R_ref); shortfall max(0, guard·Ā_ref − Ā)/(guard·Ā_ref) is added to the violation |
| Reported only | worst20: mean accessibility of the worst-served 20% of the population |

Notes on the definition:
- f3 is the population-weighted Theil T index. It is ≥ 0, and 0 exactly when every populated zone has the same accessibility. It is scale-free: multiplying all A_z by a constant leaves it unchanged.
- c_z is negative for zones below the mean and positive above it. A negative c_z marks an under-served zone, a large positive one an over-served zone. The contributions are exported per solution: `zone_contributions.csv` and `f3_zone_contributions` in `pareto_front.json` (main.py), and in the run files of `tools/equity_experiment.py`.
- **Demand-weighted median:** over ordered pairs (i, j) with d_ij > 0, the smallest time t such that pairs with street time ≤ t carry at least half of all demand. An opportunity at the median trip time is weighted ½, at twice the median ¼.
- **worst20:** zones sorted by A_z, population taken from the bottom up to 20% of P (the boundary zone partially), and the population-weighted mean A over that group.

## 2. Assumptions

- **Proxies.** There are no zone populations or land-use data, so population is outgoing demand and opportunities are attracted demand. The Mandl and Mumford0 demand matrices are **symmetric**, so on both instances p_z = O_z exactly. Accessibility then measures how much of the other zones' "trip mass" a zone reaches, weighted by its own trip mass.
- **Zones without demand.** Mandl node 14 (0-based) has no demand at all, so p_14 = O_14 = 0. It carries no weight in f3, Ā or worst20 and is no opportunity for others. Its A_z is 0 in the exported tables because its row of τ is not computed.
- **Travel time.** τ is exactly the time the ATT objective uses: in-vehicle time plus the 5-minute transfer penalty, with no waiting time, frequencies or capacity.
- **Unreachable pairs** have τ = ∞ and contribute exp(−∞) = 0 to A_z. There is no other special case. They cannot occur in a feasible route set: feasibility already requires every node to be covered and the route set to be connected, so every pair is reachable. They only appear in infeasible solutions, whose objectives are not compared (Deb's constrained domination ranks those by violation).
- **β** is computed from the street graph, not from the route set, so it is the same for all solutions: Mandl median 10 min, β = 0.06931; Mumford0 median 13 min, β = 0.05332. It is stored in `data/<name>_equity_ref.json` and can be overridden with `--beta`.
- **Guard and R_ref.** R_ref is the best-ATT solution of a standard 2-objective run: seed 1, `--operators random`, pop 100, and the generation budget below. It is saved in `data/<name>_equity_ref.json`. Ā_ref is **recomputed from R_ref's routes with the β in use**, so the guard stays consistent when β is overridden. `--guard` (default 0.9) sets the factor, and 0 turns the guard off.
  - Mandl: 300 generations, the upper end of the 200–300 recommended in `docs/convergence.md`. R_ref has ATT 10.281, TRT 177, Ā 6148.03.
  - Mumford0: `docs/convergence.md` has no budget, so one was measured here (section 5): 1000 generations.
- **Population size.** Kept at 100, as in the 2-objective experiments. The 3-objective front fills the whole population from about generation 30. After that, crowding truncation decides which non-dominated points survive, so the fronts below are capped at 100 points. Pop 200 would keep a denser front (see `docs/convergence.md`, section 2).
- **3-D hypervolume.** Exact, by slicing along f3 and summing 2-D hypervolumes (`tndp.nsga2.hypervolume_3d`, O(n² log n)). It is computed on normalised objectives: the ideal point (LB_ATT, LB_TRT, 0) maps to 0 and one fixed covering reference point per instance maps to 1, so HV is the dominated share of that box. LB_ATT is the demand-weighted street shortest-path time. LB_TRT is the minimum spanning tree weight: a feasible route set's links form a connected spanning subgraph, so its TRT is at least the MST weight. Both points are stored in `data/<name>_equity_ref.json` (`hv3`). The `hypervolume` column of `history.csv` in 3-objective mode uses the per-run, unnormalised reference, like the 2-objective one, and is not comparable across runs.

## 3. Implementation and verification

- `tndp/equity.py`: `accessibility`, `theil` (f3, c_z, Ā), `worst_served`, `guard_shortfall`, `default_beta`/`median_street_time`, and `make_spec`, which builds the `EquitySpec` and recomputes Ā_ref for the given β.
- `tndp/evaluation.py`: `evaluate(..., equity=spec)` adds f3 and the guard shortfall. Without a spec, the code path and every result are unchanged. `Evaluation.objectives` is (ATT, TRT) or (ATT, TRT, f3).
- `tndp/nsga2.py`: `NSGA2Config.equity`. Sorting and crowding were already generic in the number of objectives. `history.csv` gets a `best_equity` column in 3-objective mode only. Adds `hypervolume_3d` and `normalise`.
- `main.py`: `--objectives`, `--beta`, `--guard`, `--equity-ref`. 3-objective runs also write f3/Ā/worst20 columns, `zone_contributions.csv` and `equity_tradeoff.png`, and print the best-for-equity solution.
- `tools/equity_experiment.py`: `ref` (builds R_ref), `run` (variants × seeds, in parallel), `report` (all tables below, the plot, and `--store-hv-ref`). The report **re-evaluates** every stored route set under the spec it is compared under. The stored 3-objective values match the re-evaluation to 1e-12.
- `tests/test_equity.py` (19 tests):
  - equal accessibility gives f3 = 0, also through `evaluate`;
  - a hand-checked 3-zone example (f3 = 0.0814479, Ā = 9.5/3), plus a variant with a transfer;
  - unreachable pairs add 0;
  - Σ c_z = f3 on random data and on a grid network;
  - worst20 with a split boundary zone;
  - the weighted median;
  - the guard: the reference itself passes, the exact shortfall, the threshold, guard 0;
  - 2-objective mode unchanged;
  - 3-D HV against a brute-force grid computation on 300 random fronts of up to 9 points, including tied coordinates.
- **Regression:** `--operators random --seed 1 --routes 6 --min-len 2 --max-len 8 --gens 200` on Mandl gives byte-identical `pareto_front.json` and `pareto_front.csv`, and identical `history.csv` apart from the timing column (front of 48, 10.281 @ 177, 63 @ 14.588). `tools/verify_mandl.py` still reproduces all published values (max |diff| 0.0048). f3 from the scipy and pure-Python assignments agrees to 3e-16.

## 4. Mandl results

Setup: 6 routes, 2–8 stops, pop 100, 300 generations, seeds 1–10, `--operators random`, for `att,trt` (2obj) and `att,trt,equity` (3obj, β = 0.06931, guard 0.9). The f3 of the 2obj fronts is evaluated afterwards with the same β and guard. Covering 3-D reference: ideal (10.0058, 63, 0), reference (13.6048, 264.00, 0.037688). It covers every 3obj point and every guard-feasible 2obj point, with none outside.

### 4.0 Reference route sets

| Route set | ATT | TRT | Ā | Ā / Ā_ref | f3 | worst20 | worst20 / Ā | guard 0.9 |
|---|---|---|---|---|---|---|---|---|
| R_ref (2obj seed 1, best ATT) | 10.281 | 177 | 6148.03 | 1.000 | 0.02089 | 4568.0 | 0.743 | pass |
| Mumford (2013) Table III, 6 routes, best passenger | 10.273 | 221 | 6154.52 | 1.001 | 0.02142 | 4579.2 | 0.744 | pass |

The published best-passenger network has almost the same mean accessibility as R_ref (+0.1%) and slightly higher inequality (+2.5% f3). As R_ref it would give practically the same guard.

### 4.1 Conflict check: Spearman correlation on the final 3obj fronts

| Seed | 3obj front | ρ(ATT, f3) | p | ρ(TRT, f3) | ρ(ATT, TRT) | ρ(ATT, worst20) | 2obj front | 2obj ρ(ATT, f3) |
|---|---|---|---|---|---|---|---|---|
| 1 | 100 | +0.568 | < 0.0001 | −0.886 | −0.824 | −0.866 | 62 | +0.938 |
| 2 | 100 | +0.502 | < 0.0001 | −0.882 | −0.794 | −0.822 | 75 | +0.973 |
| 3 | 100 | +0.284 | 0.0042 | −0.840 | −0.710 | −0.745 | 60 | +0.955 |
| 4 | 100 | +0.351 | 0.0003 | −0.803 | −0.764 | −0.748 | 75 | +0.965 |
| 5 | 100 | +0.150 | 0.1358 | −0.829 | −0.571 | −0.694 | 61 | +0.950 |
| 6 | 100 | +0.316 | 0.0014 | −0.831 | −0.677 | −0.762 | 89 | +0.966 |
| 7 | 100 | +0.164 | 0.1024 | −0.699 | −0.722 | −0.805 | 68 | +0.971 |
| 8 | 100 | +0.401 | < 0.0001 | −0.802 | −0.810 | −0.844 | 77 | +0.957 |
| 9 | 100 | +0.409 | < 0.0001 | −0.825 | −0.783 | −0.843 | 53 | +0.974 |
| 10 | 100 | +0.439 | < 0.0001 | −0.823 | −0.815 | −0.834 | 72 | +0.964 |
| **median** | 100 | **+0.376** | | **−0.827** | −0.774 | −0.813 | 70 | +0.964 |

Taken alone, a positive ρ(ATT, f3) would suggest that f3 is redundant with ATT. It is not: TRT drives both. Networks with more route time have both lower ATT and lower f3. Two further checks separate the effects.

**Within a TRT band** (pooled 3obj points, all seeds):

| TRT band | Points | ρ(ATT, f3) | p |
|---|---|---|---|
| < 100 | 269 | +0.166 | 0.0064 |
| 100–125 | 170 | −0.490 | < 0.0001 |
| 125–150 | 158 | −0.838 | < 0.0001 |
| 150–175 | 139 | −0.899 | < 0.0001 |
| 175–200 | 131 | −0.932 | < 0.0001 |
| 200–225 | 102 | −0.973 | < 0.0001 |
| ≥ 225 | 31 | −0.969 | < 0.0001 |

At a given operator budget above TRT 100, a lower ATT goes with a higher f3. That is a strong conflict. Only the cheapest networks (TRT < 100, close to the guard floor) show a weak positive association.

**(ATT, f3) trade-off ignoring TRT:** the 3obj front points that are non-dominated in (ATT, f3) alone. Without a conflict this set would be a single point.

| Seed | Points | ATT range | f3 range | TRT range |
|---|---|---|---|---|
| 1 | 11 | 10.292–11.220 | 0.01533–0.01923 | 193–237 |
| 2 | 11 | 10.274–11.323 | 0.01522–0.01909 | 194–226 |
| 3 | 10 | 10.311–11.197 | 0.01513–0.01917 | 183–224 |
| 4 | 13 | 10.292–11.197 | 0.01513–0.02007 | 182–226 |
| 5 | 17 | 10.283–11.257 | 0.01502–0.02071 | 185–235 |
| 6 | 12 | 10.289–11.295 | 0.01504–0.01948 | 188–231 |
| 7 | 15 | 10.252–11.373 | 0.01534–0.01967 | 175–231 |
| 8 | 13 | 10.249–11.383 | 0.01547–0.01918 | 194–238 |
| 9 | 13 | 10.275–11.326 | 0.01524–0.02016 | 187–226 |
| 10 | 12 | 10.233–11.386 | 0.01539–0.01963 | 170–240 |
| pooled | 28 | 10.233–11.257 | 0.01502–0.01963 | 197–238 |

Moving from the best-ATT to the best-f3 end of this curve costs 0.89–1.15 minutes of ATT (+8.6–11.3%) and lowers f3 by 19–27%, all at high TRT (170–240). **f3 and ATT conflict, and the conflict lives among the high-TRT networks.**

### 4.2 Standard (2obj) vs proposed (3obj) formulation

**Per seed.** The 2obj fronts are scored in 3-D with their guard-feasible points only, since the others are infeasible in the 3-objective problem.

| Seed | 2obj front | Guard-feasible | 2obj f3 range (feasible) | 3obj ATT range | 3obj f3 range | 3obj TRT range | 3-D HV 2obj | 3-D HV 3obj |
|---|---|---|---|---|---|---|---|---|
| 1 | 62 | 49 | 0.02071–0.02963 | 10.292–11.955 | 0.01533–0.03073 | 76–237 | 0.3421 | 0.4179 |
| 2 | 75 | 61 | 0.01923–0.03426 | 10.274–12.010 | 0.01522–0.03057 | 76–226 | 0.3395 | 0.4136 |
| 3 | 60 | 48 | 0.02091–0.03341 | 10.311–11.955 | 0.01513–0.03084 | 76–224 | 0.3260 | 0.4227 |
| 4 | 75 | 61 | 0.02013–0.03426 | 10.292–12.075 | 0.01513–0.02759 | 80–226 | 0.3392 | 0.4216 |
| 5 | 61 | 49 | 0.02044–0.03383 | 10.283–12.010 | 0.01502–0.02953 | 76–235 | 0.3337 | 0.4260 |
| 6 | 89 | 76 | 0.02140–0.03383 | 10.289–12.001 | 0.01504–0.02868 | 76–231 | 0.3269 | 0.4166 |
| 7 | 68 | 57 | 0.02142–0.03341 | 10.252–11.839 | 0.01534–0.02854 | 78–231 | 0.3259 | 0.4276 |
| 8 | 77 | 62 | 0.02181–0.03426 | 10.249–11.955 | 0.01547–0.02845 | 78–238 | 0.3193 | 0.4287 |
| 9 | 53 | 43 | 0.02215–0.03341 | 10.275–12.368 | 0.01524–0.03004 | 76–226 | 0.3121 | 0.4300 |
| 10 | 72 | 62 | 0.02133–0.03383 | 10.233–11.955 | 0.01539–0.02931 | 76–240 | 0.3307 | 0.4256 |

- **3-D HV:** median 0.3288 (2obj) against 0.4241 (3obj), +29.0%, Mann-Whitney p = 0.0002. This is expected, since only 3obj optimises f3, but it confirms the search uses the objective.
- **Guard:** 124 of 692 2obj points fail it. These are the whole operator end: ATT 12.085–14.283, Ā 0.786–0.898 of Ā_ref. The best TRT among guard-feasible 2obj points is 75–76, and the 3obj fronts reach 76–80.
- **2-D (ATT, TRT) HV** against the fixed Mandl reference (16.3474, 249.70), median: 2obj 1057.4, 2obj guard-feasible 1011.3, 3obj 992.9 (−1.8% against guard-feasible 2obj, p = 0.0002). Best ATT median 10.281 (2obj) vs 10.279 (3obj).

**At matched ATT** (bins of 0.5 min; per seed the minimum f3 in the bin, median over seeds; Mann-Whitney over the 10 + 10 per-seed values):

| ATT bin | 2obj min f3 (guard-feasible) | 3obj min f3 | f3 lower by | p | worst20, 2obj / 3obj | TRT, 2obj / 3obj |
|---|---|---|---|---|---|---|
| 10.0–10.5 | 0.02112 | 0.01828 | 13.5% | 0.0002 | 4547 / 4633 | 162 / 209 |
| 10.5–11.0 | 0.02224 | 0.01584 | 28.8% | 0.0002 | 4344 / 4607 | 122 / 224 |
| 11.0–11.5 | 0.02628 | 0.01523 | 42.0% | 0.0002 | 4154 / 4543 | 95 / 206 |
| 11.5–12.0 | 0.02945 | 0.01642 | 44.2% | 0.0001 | 3797 / 4305 | 78 / 136 |
| 12.0–12.5 | 0.03040 (3 seeds) | 0.02652 (5 seeds) | 12.7% | 0.036 | 3692 / 3805 | 75 / 81 |
| 12.5–14.5 | (no guard-feasible points) | – | – | – | – | – |

Seed by seed, the median reduction over bins where both formulations have points is 30.8%. In every bin, the 3obj minimum-f3 network also serves the worst 20% better (by 2–13%). It also uses much more route time: at ATT 11.0–11.5, TRT is 206 against 95.

**At (almost) no extra cost:**
- 16 of 568 guard-feasible 2obj points are dominated in (ATT, TRT, f3) by the same seed's 3obj front.
- 22 of 568 have a 3obj point that is no worse in ATT and TRT, with a median f3 reduction of 2.6%.
- Allowing ATT +1% and TRT +5%, 419 of 568 have one, with a median reduction of 10.7%.

The 3obj front has only 100 points spread over three objectives, so the strict count also reflects how sparse it is.

**Levelling up or down?** Every seed's minimum-f3 network compared with R_ref:

| Seed | ATT | TRT | f3 / f3(R_ref) | Ā / Ā_ref | worst20 / worst20(R_ref) | Best worst20 on the front / R_ref: 2obj | 3obj |
|---|---|---|---|---|---|---|---|
| 1 | 11.220 | 216 | 0.734 | 0.931 | 1.000 | 1.005 | 1.022 |
| 2 | 11.323 | 202 | 0.729 | 0.923 | 0.995 | 1.018 | 1.018 |
| 3 | 11.197 | 209 | 0.724 | 0.932 | 1.001 | 0.997 | 1.016 |
| 4 | 11.197 | 195 | 0.725 | 0.932 | 1.001 | 0.997 | 1.023 |
| 5 | 11.257 | 233 | 0.719 | 0.925 | 0.996 | 0.999 | 1.022 |
| 6 | 11.295 | 209 | 0.720 | 0.920 | 0.979 | 1.015 | 1.014 |
| 7 | 11.373 | 211 | 0.735 | 0.922 | 0.983 | 0.998 | 1.023 |
| 8 | 11.383 | 194 | 0.741 | 0.920 | 0.982 | 0.989 | 1.026 |
| 9 | 11.326 | 197 | 0.730 | 0.922 | 0.994 | 0.989 | 1.016 |
| 10 | 11.386 | 170 | 0.737 | 0.921 | 0.981 | 1.010 | 1.028 |

f3 falls by 26–28%, but the worst-served 20% end up 0–2% *worse* off than in R_ref. The reduction comes from bringing the best-served zones down towards the mean, using most of the 10% loss of mean accessibility the guard permits.

Seed 1 shows the mechanism: the minimum-f3 network lowers zone 3 from 1.19 to 0.91 × Ā and zone 6 from 1.18 to 1.07 × Ā. It raises zones 11–13 from 0.76–0.94 to 0.83–1.03 × Ā, by about 2% in absolute terms but mostly because Ā itself is 7% lower. The same zones dominate c_z in both networks: zones 9 and 0 are under-served (−0.039/−0.031 and −0.022/−0.019), zones 5 and 7 over-served.

The 3obj fronts do contain networks that serve the worst 20% better than any 2obj network (up to 1.028 × R_ref), but these are not the low-f3 ones. **f3 rewards compressing the distribution from both sides, and the cheaper side is the top.**

**Convergence of f3** (best f3 on the 3obj front, median over seeds, with range):

| Generation | 25 | 50 | 100 | 150 | 200 | 250 | 300 |
|---|---|---|---|---|---|---|---|
| Best f3 | 0.01629 | 0.01594 | 0.01552 | 0.01533 | 0.01523 | 0.01523 | 0.01523 |
| Range | 0.01591–0.01698 | 0.01541–0.01641 | 0.01532–0.01595 | 0.01502–0.01575 | 0.01502–0.01559 | 0.01502–0.01547 | 0.01502–0.01547 |

### 4.3 Trade-off plot

![Mandl: ATT against f3 and against the worst-served 20% accessibility, coloured by TRT](img/equity_tradeoff_mandl.png)

The plot pools the final fronts of all 10 seeds. Filled points are 3obj, coloured by TRT. Hollow grey points are the 2obj fronts with f3 evaluated afterwards, including the guard-infeasible operator end (ATT > 12).

- **Left panel:** the 2obj fronts trace the upper-left edge of the 3obj cloud. At every ATT, the 3obj search finds lower f3, and the lowest f3 values (dark, high TRT) sit at ATT 10.7–11.4, not at the lowest ATT.
- **Right panel:** worst20 falls almost linearly with ATT for both formulations (ρ −0.80). At a given ATT, the 3obj networks are on or above the 2obj ones.

Generate with `report --plot`; `main.py` writes the same figure for a single 3-objective run (`equity_tradeoff.png`).

### 4.4 Sensitivity (seeds 1–3)

β × 0.5 and × 2 (guard 0.9), and guard 0.8 and 1.0 (default β). Ā_ref is recomputed with each β. The 2obj fronts of seeds 1–3 are re-scored with each variant's β and guard. f3 values are not comparable across β, since β changes the scale, so the last column compares each variant with the 2obj fronts under its own β.

| Variant | β | Guard | Ā_ref | Front | ρ(ATT, f3) per seed | ATT range | TRT range | f3 range | worst20 range | 2obj points guard-feasible | Matched-ATT f3 reduction |
|---|---|---|---|---|---|---|---|---|---|---|---|
| default | 0.0693 | 0.9 | 6148.0 | 100 | +0.57, +0.50, +0.28 | 10.274–12.010 | 76–237 | 0.01513–0.03084 | 3700–4667 | 158 / 197 | 29.9% |
| β × 0.5 | 0.0347 | 0.9 | 8940.4 | 100 | −0.00, −0.05, +0.32 | 10.235–13.296 | 64–237 | 0.00613–0.01331 | 6438–7578 | 180 / 197 | 35.2% |
| β × 2 | 0.1386 | 0.9 | 3272.5 | 100 | +0.61, +0.53, +0.59 | 10.285–12.415 | 78–233 | 0.04614–0.08539 | 1286–1862 | 153 / 197 | 16.7% |
| guard 0.8 | 0.0693 | 0.8 | 6148.0 | 100 | +0.26, +0.28, +0.33 | 10.285–13.789 | 63–245 | 0.01328–0.03863 | 3106–4673 | 196 / 197 | 40.8% |
| guard 1.0 | 0.0693 | 1.0 | 6148.0 | 51 (37, 51, 92) | +0.59, +0.21, +0.55 | 10.196–10.425 | 145–231 | 0.01919–0.02391 | 4450–4716 | 6 / 197 | 4.3% |

- **β changes the scale of f3, not the ranking.** Over the 1692 route sets of all Mandl fronts, f3 at β × 0.5 and at β × 2 has Spearman ρ +0.980 and +0.997 with f3 at the default β.
  - A slower decay (β × 0.5) flattens accessibility: f3 falls to about 40% of its default-β value, and the guard binds less, so the front reaches TRT 64.
  - A faster decay (β × 2) triples f3 and binds the guard more.
  - The 3obj search lowers f3 at matched ATT by 17–35% for every β.
- **The guard level shapes the front far more than β.**
  - At 0.8 almost the whole 2obj front is feasible (196 of 197 points), the 3obj front reaches TRT 63, and the matched-ATT reduction is largest (41%). The extra room is used to level down further: f3 reaches 0.0133.
  - At 1.0 the front collapses to the neighbourhood of R_ref: ATT ≤ 10.43, TRT ≥ 145, 37–92 points, and only 6 of 197 2obj points are feasible. The remaining f3 reduction (4%) is small, but worst20 reaches 4716, 1.032 × R_ref.
  - A side effect: guard 1.0 finds better best-ATT networks (10.196–10.234) than the 2obj runs with the same seeds (10.281–10.311), because the guard concentrates the search near the passenger end.

## 5. Mumford0 results

Setup: 12 routes, 2–15 stops (`data/README.md`), pop 100, seeds 1–10, `--operators random`. Median street time 13 min, so β = 0.05332. Mumford0's demand is more uniform than Mandl's: every zone has population 9690–13375.

**Budget.** `docs/convergence.md` has no Mumford0 budget, so a 1000-generation seed-1 2obj run was made with `tools/convergence.py` (`results/convergence/mumford0`). Against the covering reference (39.0244, 781.00), 1.1 × the worst values over every generation's front, the 50-generation HV gain first falls below 0.1% at generation 573 and stays below from generation 944. Best ATT is still improving: 15.375 at generation 500, 15.079 at 1000. The budget is therefore **1000 generations**, the point from which the criterion holds.
- R_ref, the best-ATT solution of that run: ATT 15.079, TRT 710, Ā 162395.0, f3 0.00569, worst20 136449.9 (0.840 × Ā).
- Covering 3-D reference: ideal (13.0121, 94, 0), reference (19.5138, 849.20, 0.011534).
- With 12 runs in parallel, a run took 168–276 s.

**Conflict check** (Spearman ρ on the final 3obj fronts, median over 10 seeds):
- ρ(ATT, f3) = −0.17 (per seed −0.40 to +0.10, significant at p < 0.05 for 3 seeds);
- ρ(TRT, f3) = −0.71;
- ρ(ATT, TRT) = −0.55;
- ρ(ATT, worst20) = −0.61;
- on the 2obj fronts, ρ(ATT, f3) = +0.98.

Within TRT bands (six equal-count bands of the pooled 3obj points):

| TRT band | Points | ρ(ATT, f3) | p |
|---|---|---|---|
| < 320 | 166 | +0.133 | 0.088 |
| 320–395 | 167 | −0.573 | < 0.0001 |
| 395–478 | 167 | −0.879 | < 0.0001 |
| 478–557 | 166 | −0.922 | < 0.0001 |
| 557–648 | 167 | −0.917 | < 0.0001 |
| ≥ 648 | 167 | −0.892 | < 0.0001 |

The (ATT, f3) non-dominated subsets have 12–25 points per seed. Going from best ATT to best f3 costs 1.96–2.72 minutes of ATT (+13–18%, median +16%) and lowers f3 by 51–77% (median 64%), at TRT 466–772.

**Standard vs proposed:**
- 3-D HV median 0.2422 (2obj, guard-feasible points) against 0.3331 (3obj), +37.5%, p = 0.0002.
- 535 of 994 2obj points fail the guard: ATT 16.892–31.210, Ā 0.564–0.900 × Ā_ref. The best TRT among guard-feasible 2obj points is 225–250, against 94 for the full 2obj fronts. The 3obj fronts span ATT 14.800–17.740 and TRT 242–772.
- 2-D (ATT, TRT) HV against (34.3313, 849.2), 1.1 × the worst over these fronts since there is no fixed Mumford0 point yet: 3obj is 2.5% below guard-feasible 2obj (p = 0.0003). Best ATT median 14.996 (3obj) against 15.031 (2obj).
- No worse in ATT and TRT: 13 of 459 guard-feasible 2obj points have a lower-f3 3obj counterpart (median −27.4%). With ATT +1% and TRT +5%: 113 of 459 (median −8.0%).

| ATT bin | 2obj min f3 (guard-feasible) | 3obj min f3 | f3 lower by | p | worst20, 2obj / 3obj | TRT, 2obj / 3obj |
|---|---|---|---|---|---|---|
| 14–15 | 0.00576 (3 seeds) | 0.00522 (5 seeds) | 9.4% | 0.25 | 136856 / 138586 | 608 / 675 |
| 15–16 | 0.00564 | 0.00316 | 44.0% | 0.0002 | 136320 / 138587 | 596 / 712 |
| 16–17 | 0.00680 | 0.00240 | 64.7% | 0.0002 | 128081 / 135629 | 315 / 586 |
| 17–18 | 0.00824 (3 seeds) | 0.00180 | 78.1% | 0.007 | 121313 / 134424 | 238 / 533 |
| 18–32 | (no guard-feasible points) | – | – | – | – | – |

Median matched-ATT reduction, seed by seed: 58.0%.

**Levelling up or down?** The minimum-f3 network of each seed:
- f3 is 0.23–0.41 × f3(R_ref);
- Ā is 0.900–0.913 × Ā_ref, practically at the guard floor;
- worst20 is 0.980–1.004 × that of R_ref.

The best worst20 on each front is 0.996–1.017 × R_ref for 2obj and 1.017–1.039 for 3obj. As on Mandl, the low-f3 networks are not the ones that serve the worst-off best.

**Convergence of best f3** (median over seeds, range at generation 1000 in brackets):

| Generation | 100 | 200 | 300 | 500 | 1000 |
|---|---|---|---|---|---|
| Best f3 | 0.00326 | 0.00273 | 0.00262 | 0.00225 | 0.00180 (0.00129–0.00231) |

Unlike Mandl, best f3 still falls by 20% between generations 500 and 1000, and the seeds end 1.8× apart. The 2-objective HV criterion that fixed the budget does not cover f3.

**Sensitivity** (seeds 1–3):

| Variant | β | Guard | Front | ρ(ATT, f3) per seed | ATT range | TRT range | f3 range | worst20 range | 2obj points guard-feasible | Matched-ATT f3 reduction |
|---|---|---|---|---|---|---|---|---|---|---|
| default | 0.0533 | 0.9 | 100 | +0.08, −0.06, −0.16 | 14.853–17.740 | 248–749 | 0.00180–0.01049 | 116249–141705 | 143 / 298 | 62.1% |
| β × 0.5 | 0.0267 | 0.9 | 100 | +0.10, −0.02, +0.08 | 15.149–19.799 | 158–773 | 0.00035–0.00374 | 178674–209877 | 204 / 298 | 68.6% |
| β × 2 | 0.1066 | 0.9 | 100 | +0.22, −0.34, −0.23 | 14.866–16.736 | 324–770 | 0.00544–0.02921 | 52660–71228 | 96 / 298 | 56.8% |
| guard 0.8 | 0.0533 | 0.8 | 100 | −0.06, −0.23, +0.02 | 15.037–20.844 | 147–744 | 0.00075–0.01274 | 101303–138793 | 218 / 298 | 60.5% |
| guard 1.0 | 0.0533 | 1.0 | 100 (100, 31, 100) | −0.30, +0.12, −0.16 | 14.636–15.061 | 559–738 | 0.00402–0.00592 | 137945–141763 | 2 / 298 | 19.5% |

- f3 at β × 0.5 and β × 2 ranks the 1994 route sets of all fronts like f3 at the default β: Spearman +0.999 and +0.997.
- As on Mandl, guard 1.0 finds better best-ATT networks (14.636–14.898) than the 2obj runs with the same seeds (15.030–15.079).

![Mumford0: ATT against f3 and against the worst-served 20% accessibility, coloured by TRT](img/equity_tradeoff_mumford0.png)

The guard confines the 3obj fronts to ATT ≤ 17.7. Beyond that, the 2obj fronts (grey) lose up to 44% of the mean accessibility and their f3 rises to 0.03.

## 6. Conclusion

**Does f3 conflict with ATT? Yes, once TRT is held fixed.**
- On both instances, at a given operator budget, the network with lower ATT has higher f3. Within TRT bands ρ is −0.49 to −0.97 on Mandl and −0.57 to −0.92 on Mumford0, everywhere except the cheapest band.
- On the front as a whole the correlation is weak and of either sign: +0.38 on Mandl, −0.17 on Mumford0. More route time improves both ATT and equity, which masks the conflict.
- The (ATT, f3) trade-off is real but short:
  - Mandl: about 1 minute of ATT (+10%) for about 22% lower f3.
  - Mumford0: about 2.4 minutes (+16%) for about 64% lower f3.
- f3 conflicts clearly with TRT (ρ −0.71 to −0.83), and ATT and TRT conflict too, so the three objectives are not redundant.

**Is f3 sensitive enough to guide the search? Yes.**
- It varies about 2× (Mandl) to 4–7× (Mumford0) along a front.
- The 3-objective search finds 31% (Mandl) and 58% (Mumford0) lower f3 than the standard fronts at matched ATT.
- The 3-D HV gain is 29–38% (p = 0.0002 on both instances).
- The ranking of solutions is almost independent of β (Spearman ≥ 0.98 for β halved or doubled).
- Including f3 costs the classic ATT–TRT trade-off only about 2% of 2-D HV, with the same best ATT.
- On Mandl the best f3 is reproducible across seeds and converged by generation 200. On Mumford0 it is not converged at 1000 generations.

**But what f3 rewards needs care before it is used to train a learned operator.**
1. **Levelling down.** The lowest-f3 networks reach their low inequality mainly by lowering the best-served zones' accessibility, down to the guard floor. The worst-served 20% end up 0–2% *worse* off than in R_ref. The guard decides how much levelling down is allowed:
   - at 0.9 the search uses 7–10% of mean accessibility;
   - at 0.8 it uses more, and f3 falls further;
   - at 1.0 the front shrinks to the neighbourhood of R_ref, and most of the f3 reduction disappears (4% on Mandl, 20% on Mumford0 at matched ATT).

   Networks that lift the worst-served 20% do exist on the 3-objective fronts (up to +2.8% on Mandl and +3.9% on Mumford0 over R_ref, more than any standard-front network), but they are not the low-f3 ones.

   If the thesis wants equity in the sense of lifting the worst-off, worst20 (or another minimum-type measure) should be reported next to f3 throughout, or replace it. The per-zone contributions c_z should be read with this in mind: a large positive c_z marks an over-served zone, and reducing it lowers f3 without helping anyone.
2. **The guard removes the operator end of the front:** TRT below 75 on Mandl and below about 240 on Mumford0. The 3-objective formulation therefore answers a different question from the standard one: what is the fairest network for a given ATT and TRT, among networks with at least 90% of R_ref's mean accessibility.
3. **The proxies coincide.** On these symmetric benchmark matrices population equals opportunities (p_z = O_z), so f3 measures how evenly zones reach the other zones' trip mass. With real population and land-use data the results may differ.
4. **Population 100 is tight for three objectives.** The front fills the population by about generation 30, so the 100 points are a crowding-truncated sample of the 3-D front. This also limits the strict "no worse in ATT and TRT" comparisons.

## Reproduce

```
python -m unittest discover tests
python tools/equity_experiment.py ref --name mandl --routes 6 --min-len 2 --max-len 8 --gens 300
python tools/equity_experiment.py run --name mandl --routes 6 --min-len 2 --max-len 8 --gens 300 \
    --seeds 1-10 --variants 2obj 3obj --jobs 12 --out results/equity/mandl
python tools/equity_experiment.py run --name mandl --routes 6 --min-len 2 --max-len 8 --gens 300 \
    --seeds 1-3 --variants 3obj_beta0.5 3obj_beta2 3obj_guard0.8 3obj_guard1.0 --jobs 12 --out results/equity/mandl
python tools/equity_experiment.py report results/equity/mandl --name mandl --trt-bands 100,125,150,175,200,225 \
    --plot docs/img/equity_tradeoff_mandl.png
#   Mumford0: the same with --name mumford0 --routes 12 --min-len 2 --max-len 15 --gens 1000,
#   and report with --bin-width 1 (default TRT bands); budget check:
#   python tools/convergence.py --name mumford0 --routes 12 --min-len 2 --max-len 15 --gens 1000 --seed 1 \
#       --hv-ref 60,1500 --out results/convergence/mumford0
#   python tools/convergence.py --analyze results/convergence/mumford0 --hv-ref 39.0244,781.00
#   Single run: python main.py --network data/mandl_network.csv --demand data/mandl_demand.txt \
#       --routes 6 --min-len 2 --max-len 8 --gens 300 --seed 1 --objectives att,trt,equity
```

`ref` must be run before `run` for any variant with a guard. `report --store-hv-ref` (re)computes the covering 3-D reference from a folder and stores it. The stored points were computed from the Mandl and Mumford0 folders above and are used by default afterwards. With 12 runs in parallel on 12 cores, Mandl runs took 37–48 s for 3obj and 37–47 s for 2obj. f3 costs one n × n exp and a matrix-vector product on top of the assignment.
