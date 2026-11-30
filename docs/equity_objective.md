# Equity objective f3: worst-served accessibility (with Theil, log and atk2 as options)

A third objective that measures how unevenly access to opportunities is spread over the zones, added to ATT and TRT. Option `--objectives att,trt,equity`; the default `att,trt` is unchanged and bit-identical to the code before this change.

There are four measures:
- `--equity worst20` (**default**, the adopted equity objective): the mean accessibility of the worst-served 20% of the population, maximised, guard off by default. `--worst-q` (default 0.2) sets the population share. Sections 7 and 9.
- `--equity theil`: the Theil index, minimised, with an accessibility guard on by default. Sections 4–5. It was the first default; the results of sections 4–5 are Theil runs.
- `--equity log`: f3_log, the mean log accessibility, maximised, with the guard off by default. Section 6.
- `--equity atk2`: Σ p_z / A_z (Atkinson, inequality aversion 2), minimised, guard off by default. Section 7.

All four measures, mean accessibility Ā and worst20 are computed and reported for every solution, whichever one is optimised. Section 7 has one table comparing all four.

**Final choice (section 9): worst20.** It is the only measure whose best network lifts the worst-served 20% above R_ref in every seed on both instances. It needs no guard, because it has no levelling-down incentive, and it costs at most 1.5% of the ATT–TRT hypervolume. A sensitivity check with q = 0.1 and 0.3 (3 seeds) shows that every share lifts its own group. q = 0.2 is the only share that lifts the worst 10%, 20% and 30% together on both instances without raising ATT. Its main limitation is a weak conflict with ATT, so the front holds few ATT–equity trade-off networks.

**Four measures in one line (section 7, pop 200, 10 seeds).** Only `worst20` reliably lifts the worst-served 20% above R_ref:
- `worst20`: +2.7% (Mandl) and +3.0% (Mumford0), in every seed, at 0.5–1.5% ATT–TRT hypervolume cost.
- `atk2`: +1.1% and +1.2%.
- `log`: +0.2% and +1.1%.
- `theil` with the guard: −0.4% and −0.3%.

Theil is the only measure that conflicts with ATT at equal route time, and the only one with many trade-off networks per seed (20–26). It also has the largest hypervolume cost, because its guard removes the operator end of the front.

**f3_log in one paragraph (Mandl 300 and Mumford0 1000 generations, seeds 1–10, pop 100 and 200).** f3_log does **not** behave as an equity objective on these instances; it behaves as a second efficiency objective.
- It equals ln Ā − MLD (mean log deviation). Across the fronts ln Ā varies 10× (Mandl) to 23× (Mumford0) more than MLD, so f3_log is almost exactly mean accessibility: ρ(f3_log, Ā) = +0.999 and +1.000.
- **No conflict with ATT at equal route time.** Within every TRT band ρ(ATT, f3_log) is negative, −0.41 to −0.95 (Mandl) and −0.97 to −0.98 (Mumford0), so a lower ATT goes with a *higher* f3_log. The (ATT, f3_log) trade-off sets have 1–4 points spanning at most 0.24% of the equally-distributed-equivalent accessibility (EDE).
- **The best-equity network does not lift the worst-served 20%.** Its worst20 is 0.98–1.02 × R_ref (median 1.002 on Mandl, 1.004 on Mumford0). In 6 of 10 seeds on both instances it is simply the best-ATT network.
- **Compared with the Theil fronts,** the log fronts are essentially the 2-objective fronts:
  - they span the full TRT range, including the 20% (Mandl) and 56% (Mumford0) of points that the 0.9 guard would reject;
  - their 2-D (ATT, TRT) hypervolume is 6% (Mandl) and 23% (Mumford0) higher than Theil's;
  - but the Theil fronts reach lower inequality (Theil 0.0152 vs 0.0209 on Mandl, 0.0018 vs 0.0055 on Mumford0) and serve the worst 20% better (best worst20 1.022 vs 1.005 and 1.024 vs 1.006 × R_ref, p ≤ 0.001).
- **Population 200** keeps the front from being capped (194–200 points instead of 100). It raises the 3-D hypervolume of both formulations: Theil +3.4% (Mandl) and +8.2% (Mumford0), log +1.1% and +2.5%. This costs 2× the evaluations and 2–3× the run time, and leaves the conclusions above unchanged.

**Theil summary (Mandl, 6 routes, 2–8 stops, pop 100, 300 generations, seeds 1–10)**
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
| **f3_log** (`--equity log`, maximised) | (1/P) Σ_z p_z ln A_z = ln EDE |
| Per-zone contribution (log) | (p_z/P) ln A_z, with Σ_z = f3_log |
| EDE | exp(f3_log): Atkinson's equally-distributed-equivalent accessibility with inequality aversion ε = 1, the population-weighted geometric mean of A_z |
| **f3_atk2** (`--equity atk2`, minimised) | Σ_z p_z / A_z; per-zone contributions p_z / A_z sum to it. EDE_2 = P / f3_atk2 is the population-weighted harmonic mean of A_z (Atkinson, ε = 2) |
| **worst20** (`--equity worst20`, maximised) | the worst20 above; per-zone contributions taken_z · A_z / (0.2 P), with taken_z the population of z inside the worst group, sum to it |

Notes on the definition:
- f3 is the population-weighted Theil T index. It is ≥ 0, and 0 exactly when every populated zone has the same accessibility. It is scale-free: multiplying all A_z by a constant leaves it unchanged.
- c_z is negative for zones below the mean and positive above it. A negative c_z marks an under-served zone, a large positive one an over-served zone. The contributions are exported per solution: `zone_contributions.csv` and `f3_zone_contributions` in `pareto_front.json` (main.py), and in the run files of `tools/equity_experiment.py`.
- **Demand-weighted median:** over ordered pairs (i, j) with d_ij > 0, the smallest time t such that pairs with street time ≤ t carry at least half of all demand. An opportunity at the median trip time is weighted ½, at twice the median ¼.
- **worst20:** zones sorted by A_z, population taken from the bottom up to 20% of P (the boundary zone partially), and the population-weighted mean A over that group.
- **f3_log** = ln Ā − MLD, where MLD = (1/P) Σ p_z ln(Ā/A_z) is the mean log deviation (Theil L). It rewards a higher mean and a more equal spread at the same time. Raising any populated zone's A_z raises f3_log, which Theil does not guarantee: raising the best-served zone raises Theil, so Theil gets worse. There is therefore no levelling-down incentive, and the guard is off by default with `--equity log`. Internally NSGA-II minimises −f3_log. Differences in f3_log are reported as EDE changes, exp(Δ) − 1.
- **f3_atk2:** raising any populated zone's A_z lowers it strictly, and a gain at a low-access zone counts more than the same gain at a high-access one, more so than for f3_log (both are tested). A populated zone with A_z = 0 gives +∞, which only happens in an infeasible set.
- **worst20 as objective:** weakly monotone. Raising A_z never lowers it, and raises it only for zones inside, or entering, the worst-served group; the rest of the distribution is ignored. Internally NSGA-II minimises −worst20.

## 2. Assumptions

- **Proxies.** There are no zone populations or land-use data, so population is outgoing demand and opportunities are attracted demand. The Mandl and Mumford0 demand matrices are **symmetric**, so on both instances p_z = O_z exactly. Accessibility then measures how much of the other zones' "trip mass" a zone reaches, weighted by its own trip mass.
- **Zones without demand.** Mandl node 14 (0-based) has no demand at all, so p_14 = O_14 = 0. It carries no weight in f3, Ā or worst20 and is no opportunity for others. Its A_z is 0 in the exported tables because its row of τ is not computed.
- **Travel time.** τ is exactly the time the ATT objective uses: in-vehicle time plus the 5-minute transfer penalty, with no waiting time, frequencies or capacity.
- **Unreachable pairs** have τ = ∞ and contribute exp(−∞) = 0 to A_z. There is no other special case for Theil. For f3_log, a populated zone with A_z = 0 gives ln 0 = −∞ (objective +∞); zones with p_z = 0 contribute 0. They cannot occur in a feasible route set: feasibility already requires every node to be covered and the route set to be connected, so every pair is reachable. They only appear in infeasible solutions, whose objectives are not compared (Deb's constrained domination ranks those by violation).
- **β** is computed from the street graph, not from the route set, so it is the same for all solutions: Mandl median 10 min, β = 0.06931; Mumford0 median 13 min, β = 0.05332. It is stored in `data/<name>_equity_ref.json` and can be overridden with `--beta`.
- **Guard and R_ref.** R_ref is the best-ATT solution of a standard 2-objective run: seed 1, `--operators random`, pop 100, and the generation budget below. It is saved in `data/<name>_equity_ref.json`. Ā_ref is **recomputed from R_ref's routes with the β in use**, so the guard stays consistent when β is overridden. `--guard` sets the factor (default 0.9 with `--equity theil`, off with the other measures), and 0 turns the guard off.
  - Mandl: 300 generations, the upper end of the 200–300 recommended in `docs/convergence.md`. R_ref has ATT 10.281, TRT 177, Ā 6148.03.
  - Mumford0: `docs/convergence.md` has no budget, so one was measured here (section 5): 1000 generations.
- **Population size.** Kept at 100, as in the 2-objective experiments. The 3-objective front fills the whole population from about generation 30. After that, crowding truncation decides which non-dominated points survive, so the fronts below are capped at 100 points. Pop 200 would keep a denser front (see `docs/convergence.md`, section 2).
- **3-D hypervolume.** Exact, by slicing along f3 and summing 2-D hypervolumes (`tndp.nsga2.hypervolume_3d`, O(n² log n)). It is computed on normalised objectives: the ideal point (LB_ATT, LB_TRT, 0) maps to 0 and one fixed covering reference point per instance maps to 1, so HV is the dominated share of that box. LB_ATT is the demand-weighted street shortest-path time. LB_TRT is the minimum spanning tree weight: a feasible route set's links form a connected spanning subgraph, so its TRT is at least the MST weight. Both points are stored in `data/<name>_equity_ref.json` (`hv3`).
  - For f3_log the third objective is −f3_log. Its ideal is −(f3_log of the street-time upper bound of A_z: shortest street paths, no transfers), which no route set can reach. Its reference is the worst −f3_log + 10% of (worst − ideal), because 1.1 × a negative value would lie inside the front. This point is stored as `hv3_log`. The `hypervolume` column of `history.csv` in 3-objective mode uses the per-run, unnormalised reference, like the 2-objective one, and is not comparable across runs.

## 3. Implementation and verification

- `tndp/equity.py`: `accessibility`, `theil` (f3, c_z, Ā), `log_mean` (f3_log and its contributions), `accessibility_upper_bound`, `worst_served`, `guard_shortfall`, `default_beta`/`median_street_time`, and `make_spec(..., measure)`, which builds the `EquitySpec` and recomputes Ā_ref for the given β.
- `tndp/evaluation.py`: `evaluate(..., equity=spec)` adds the guard shortfall and computes `theil`, `f3_log`, `abar` and `worst20` for every solution. `equity`/`equity_contrib` hold the optimised measure. Without a spec, the code path and every result are unchanged. `Evaluation.objectives` is (ATT, TRT), (ATT, TRT, Theil) or (ATT, TRT, −f3_log). The refactor leaves Theil runs bit-identical: a fresh Mandl seed-1 Theil run reproduces the stored front exactly.
- `tndp/nsga2.py`: `NSGA2Config.equity`. Sorting and crowding were already generic in the number of objectives. `history.csv` gets a `best_equity` column in 3-objective mode only. Adds `hypervolume_3d` and `normalise`.
- `main.py`: `--objectives`, `--equity {worst20,theil,log,atk2}` (default worst20), `--worst-q` (default 0.2, worst20 only), `--beta`, `--guard` (default 0.9 with theil, 0 otherwise), `--equity-ref`. 3-objective runs also write `f3_theil`, `f3_log`, `f3_atk2`, `Abar` and `worst20` columns (`worst20` always at q = 0.2; with `--worst-q` ≠ 0.2 the optimised value is an extra `worst_q<q>` column) (and `equity_measure`, `f3`, `worst_q` in `pareto_front.json`), `zone_contributions.csv` (contributions of the optimised measure) and `equity_tradeoff.png`, and print the best-for-equity solution.
- `tools/equity_experiment.py`: `ref` (builds R_ref), `run` (variants × seeds, in parallel; modifiers `_log`, `_atk2`, `_worst20`, `_qX` (worst20 share), `_popN` (also on `2obj`), `_betaX`, `_guardY`; a bare `3obj` stays Theil, as in the stored runs), `report` (the Theil tables of sections 4–5), `report-log` (section 6, with `--plot` and `--plot-compare`), `compare` (section 7), `report-worstq` (section 9.1), and `--store-hv-ref`. The report **re-evaluates** every stored route set under the spec it is compared under. The stored 3-objective values match the re-evaluation to 1e-12.
- `tests/test_equity.py` (43 tests):
  - equal accessibility gives f3 = 0, also through `evaluate`;
  - a hand-checked 3-zone example (f3 = 0.0814479, Ā = 9.5/3), plus a variant with a transfer;
  - unreachable pairs add 0;
  - Σ c_z = f3 on random data and on a grid network;
  - worst20 with a split boundary zone;
  - the weighted median;
  - the guard: the reference itself passes, the exact shortfall, the threshold, guard 0;
  - 2-objective mode unchanged;
  - 3-D HV against a brute-force grid computation on 300 random fronts of up to 9 points, including tied coordinates;
  - f3_log:
    - hand-checked example, with EDE equal to the geometric mean;
    - contributions sum to it, also with unpopulated zones;
    - **monotonicity:** raising any populated A_z raises f3_log (200 random cases × every zone), with the contrasting case where Theil gets worse;
    - an equal split beats an unequal one at the same mean;
    - −∞ without NaN for a populated unreachable zone;
    - the upper bound holds;
    - both measures are reported in both modes;
    - an invalid measure is rejected;
    - a short NSGA-II run in log mode;
  - f3_atk2:
    - hand-checked value, with EDE_2 equal to the harmonic mean;
    - contributions p_z/A_z sum to it;
    - **monotonicity:** raising any populated A_z lowers it strictly (200 random cases × every zone);
    - a gain at the poorer zone is worth relatively more than under f3_log;
    - +∞ for a populated unreachable zone;
  - worst20 as objective:
    - its value and contributions through `evaluate`;
    - contributions sum to it;
    - weak monotonicity, with a strict increase for zones in the worst group;
    - zones outside the group do not move it;
  - all four measures are reported identically in every mode, and short NSGA-II runs work for atk2 and worst20;
  - worst-q:
    - worst20 is the default measure, with q = 0.2;
    - an explicit q = 0.2 is identical to the default;
    - a hand-checked q = 0.5 value, with its contributions, while the reported worst20 stays at q = 0.2;
    - q is ignored by the other measures;
    - invalid shares are rejected.
- **Regression:** `--operators random --seed 1 --routes 6 --min-len 2 --max-len 8 --gens 200` on Mandl gives byte-identical `pareto_front.json` and `pareto_front.csv`, and identical `history.csv` apart from the timing column (front of 48, 10.281 @ 177, 63 @ 14.588). `tools/verify_mandl.py` still reproduces all published values (max |diff| 0.0048). After the default change, a fresh Mandl seed-1 `3obj_worst20_pop200` run reproduces the stored section 7 front exactly. f3 from the scipy and pure-Python assignments agrees to 3e-16.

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

## 6. Alternative measure: f3_log (`--equity log`)

Setup: the same instances, budgets and seeds as sections 4–5, with these variants:

| Variant | Measure | Guard | Population | Seeds |
|---|---|---|---|---|
| log, pop 100 | f3_log | off | 100 | 1–10 |
| log, pop 200 | f3_log | off | 200 | 1–10 |
| Theil, pop 200 | Theil | 0.9 | 200 | 1–10 |
| log sensitivity (β × 0.5, β × 2, guard 0.9) | f3_log | off unless stated | 100 | 1–3 |

- The 2obj and Theil-pop-100 runs are those of sections 4–5, re-scored. Neither depends on the measure.
- Pop 200 uses the **same number of generations**, so it gets twice the evaluations.
- Run times with 12 runs in parallel:
  - Mandl: Theil 37–48 s (pop 100) and 110–148 s (pop 200); log 48–52 s and 118–161 s.
  - Mumford0: Theil 190–272 s and 532–759 s; log 240–283 s and 526–771 s.
- f3_log 3-D HV references: Mandl ideal (10.0058, 63, −8.72625), reference (17.3612, 246.40, −8.32467). Mumford0 ideal (13.0121, 94, −12.07440), reference (34.3313, 822.80, −11.32672). No scored point lies outside.

| Route set | ATT | TRT | f3_log | EDE | EDE / upper bound | Theil | worst20 |
|---|---|---|---|---|---|---|---|
| Mandl R_ref | 10.281 | 177 | 8.70258 | 6018.4 | 97.7% | 0.02089 | 4568.0 |
| Mandl, Mumford (2013) 6-route best passenger | 10.273 | 221 | 8.70310 | 6021.5 | 97.7% | 0.02142 | 4579.2 |
| Mumford0 R_ref | 15.079 | 710 | 11.99198 | 161454.6 | 92.1% | 0.00569 | 136449.9 |

### 6.1 Why f3_log behaves like an efficiency objective

f3_log = ln Ā − MLD. The two terms vary very differently across the final fronts:

| Fronts | Points | sd(ln Ā) | sd(MLD) | Ratio | Range ln Ā | Range MLD | ρ(ATT, MLD) |
|---|---|---|---|---|---|---|---|
| Mandl, log | 994 | 0.0525 | 0.0054 | 9.8 | 0.332 | 0.023 | +0.934 |
| Mandl, Theil | 1000 | 0.0291 | 0.0043 | 6.8 | 0.107 | 0.018 | +0.359 |
| Mumford0, log | 1000 | 0.1298 | 0.0057 | 22.6 | 0.550 | 0.031 | +0.975 |
| Mumford0, Theil | 1000 | 0.0304 | 0.0020 | 15.3 | 0.112 | 0.010 | −0.133 |

Accessibility inequality is small on these instances (coefficient of variation 0.05–0.20, section "How large are these differences?"). An aversion of 1 therefore weights inequality far less than the mean. On the log fronts, MLD also rises with ATT (ρ +0.93 and +0.98), so both terms favour the same networks. The inequality part ranks networks almost exactly like Theil (ρ(MLD, Theil) = +0.998 on the Mandl log fronts); only its weight relative to the mean is small.

### 6.2 Conflict with ATT at equal route time

f3_log is maximised, so a **positive** ρ(ATT, f3_log) would be a conflict.

| Instance (log, pop 100) | ρ(ATT, f3_log) per seed | ρ(TRT, f3_log) | ρ(f3_log, Ā) pooled | ρ(f3_log, worst20) | ρ(f3_log, Theil) | Best-ATT network = best-f3_log network |
|---|---|---|---|---|---|---|
| Mandl | −0.982 to −0.994 (median −0.989) | +0.997 | +0.999 | +0.987 | −0.936 | 6 of 10 seeds |
| Mumford0 | −0.999 to −1.000 (median −0.999) | +1.000 | +1.000 | +0.997 | −0.983 | 6 of 10 seeds |

Within TRT bands (pooled points; the same Mandl bands as section 4.1, equal-count bands for Mumford0):

| Mandl band | < 100 | 100–125 | 125–150 | 150–175 | 175–200 | 200–225 |
|---|---|---|---|---|---|---|
| pop 100: ρ(ATT, f3_log) | −0.949 | −0.904 | −0.861 | −0.407 | −0.437 | −0.639 (14 points) |
| pop 200: ρ(ATT, f3_log) | −0.901 | −0.771 | −0.875 | −0.331 | −0.350 | −0.095 (14 points, p = 0.75) |

| Mumford0 band (pop 100) | < 112 | 112–143 | 143–202 | 202–304 | 304–465 | ≥ 465 |
|---|---|---|---|---|---|---|
| ρ(ATT, f3_log) | −0.976 | −0.984 | −0.984 | −0.983 | −0.979 | −0.970 |

(Pop 200 on Mumford0: −0.943 to −0.990.) Every band is negative, and all are significant except the 14-point top band of Mandl at pop 200. **The conflict with ATT at equal route time is gone:** lower ATT goes with higher f3_log.

The points non-dominated in (ATT, f3_log) alone, ignoring TRT, confirm it:
- Mandl: 1–4 points per seed (a single point in 6 of 10), spanning at most 0.24% of EDE.
- Mumford0: 1–3 points (single in 6 of 10), at most 0.11%.
- At pop 200: 1–4 points, at most 0.16%.

Compare Theil, where these sets had 10–25 points spanning 19–77% of f3.

### 6.3 Does the best-equity network lift the worst-served 20%?

The best-f3_log network of each seed (log, pop 100) against R_ref:

| Instance | ATT | TRT | EDE vs R_ref | Ā / Ā_ref | Theil / Theil(R_ref) | worst20 / worst20(R_ref) | Passes the 0.9 guard |
|---|---|---|---|---|---|---|---|
| Mandl | 10.245–10.338 | 175–215 | +0.07% to +0.69% | 1.002–1.009 | 1.001–1.116 | 0.982–1.018 (median 1.002) | 10 of 10 |
| Mumford0 | 14.932–15.371 | 608–727 | −1.48% to +0.45% | 0.986–1.004 | 0.955–1.108 | 0.980–1.014 (median 1.004) | 10 of 10 |

**No.**
- The best-f3_log network is a passenger-end network with marginally higher mean accessibility.
- Its inequality is about that of R_ref, or higher: Theil up to +12%.
- Its worst-served 20% are within ±2% of R_ref.
- On Mumford0 it does not even reach R_ref's EDE in 8 of 10 seeds. The log runs' best ATT (median 15.088) is slightly worse than R_ref's 15.079, and than the 2obj runs' median of 15.031.

Best worst20 anywhere on the front, × R_ref, median over seeds:

| Instance | 2obj | Theil, pop 100 | Theil, pop 200 | log, pop 100 | log, pop 200 |
|---|---|---|---|---|---|
| Mandl | 0.999 | **1.022** | 1.019 | 1.005 | 1.005 |
| Mumford0 | 1.004 | 1.024 | **1.028** | 1.006 | 1.012 |

The Theil fronts contain networks that serve the worst 20% better than any log front: Theil vs log at pop 100, p = 0.001 (Mandl) and 0.0002 (Mumford0). As section 4.2 showed, those are not the minimum-Theil networks either. Neither measure, as optimised here, makes "lift the worst-served" its target.

The only log variant whose best-f3_log networks do lift worst20 is **log with the 0.9 guard** on Mumford0, where they reach 1.018, 1.027 and 1.033 × R_ref (section 6.6). The guard confines the search to the passenger end, where f3_log keeps improving. On Mandl the same variant gives 0.997–1.005.

### 6.4 Standard vs proposed, and the log fronts against the Theil fronts

Medians over seeds of per-seed values. HV Theil space scores only the points that pass the 0.9 guard (the Theil problem's feasible set); HV log space uses the f3_log reference above. Best EDE is relative to R_ref.

**Mandl** (2-D HV reference (16.3474, 249.70)):

| Variant | Front | ATT range | TRT range | Min Ā / Ā_ref | Fail 0.9 guard | Best ATT | Best TRT | Best Theil | Best EDE | Best worst20 | 2-D HV | HV Theil space | HV log space |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2obj | 70 | 10.192–14.283 | 63–214 | 0.819 | 19% | 10.281 | 63 | 0.02112 | +0.10% | 0.999 | 1057.4 | 0.3288 | 0.8018 |
| Theil, pop 100 | 100 | 10.233–12.368 | 76–240 | 0.902 | 0% | 10.279 | 76 | 0.01523 | −0.04% | 1.022 | 992.9 | 0.4241 | 0.7530 |
| Theil, pop 200 | 200 | 10.250–12.678 | 76–245 | 0.900 | 0% | 10.268 | 76 | 0.01507 | −0.04% | 1.019 | 1002.6 | 0.4386 | 0.7663 |
| log, pop 100 | 100 | 10.245–15.783 | 63–224 | 0.817 | 20% | 10.289 | 63 | 0.02094 | +0.40% | 1.005 | 1054.2 | 0.3370 | 0.8058 |
| log, pop 200 | 194 | 10.222–13.596 | 63–214 | 0.818 | 12% | 10.270 | 63 | 0.02150 | +0.47% | 1.005 | 1060.7 | 0.3367 | 0.8144 |

**Mumford0** (2-D HV reference (34.3313, 822.80), 1.1 × the worst over the 2obj and log fronts, so not comparable with section 5's 2-D numbers):

| Variant | Front | ATT range | TRT range | Min Ā / Ā_ref | Fail 0.9 guard | Best ATT | Best TRT | Best Theil | Best EDE | Best worst20 | 2-D HV | HV Theil space | HV log space |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2obj | 100 | 14.927–31.210 | 94–710 | 0.627 | 54% | 15.031 | 94 | 0.00564 | −0.49% | 1.004 | 13190.8 | 0.2422 | 0.6951 |
| Theil, pop 100 | 100 | 14.800–17.740 | 242–772 | 0.900 | 0% | 14.996 | 252 | 0.00180 | −0.21% | 1.024 | 10694.0 | 0.3331 | 0.5824 |
| Theil, pop 200 | 200 | 14.780–17.724 | 235–777 | 0.900 | 0% | 14.945 | 251 | 0.00152 | −0.19% | 1.028 | 10771.5 | 0.3604 | 0.5917 |
| log, pop 100 | 100 | 14.932–30.546 | 94–727 | 0.627 | 56% | 15.088 | 94 | 0.00551 | −0.44% | 1.006 | 13120.9 | 0.2420 | 0.6897 |
| log, pop 200 | 200 | 14.854–28.896 | 94–748 | 0.621 | 49% | 14.958 | 94 | 0.00531 | +0.23% | 1.012 | 13252.6 | 0.2667 | 0.7069 |

Theil vs log differs at p ≤ 0.001 on every one of 2-D HV, HV Theil space, HV log space and best worst20, at both population sizes and on both instances.

- **The log front is the 2obj front, slightly reshuffled.** It spans the same ATT and TRT ranges, keeps the operator end that the Theil guard removes, and has the same share of points that would fail that guard. Its inequality is the same as on the 2obj front (best Theil 0.0209 vs 0.0211; 0.0055 vs 0.0056).
- **Standard vs proposed in f3_log terms:**
  - Mandl log pop 100 is 0.5% above 2obj in HV log space (p = 0.007). Mumford0 log pop 100 is 0.8% **below** it (p = 0.026): adding an objective that is almost a copy of ATT spreads the search without adding information.
  - At matched ATT, log fronts have a median EDE gain of +1.27% (Mandl) and +0.77% (Mumford0).
  - At no worse ATT and TRT, 283 of 692 (Mandl) and 266 of 994 (Mumford0) 2obj points have a log counterpart, with median EDE gains of +0.10% and +1.30%.
- **Against Theil:** the log fronts are better in 2-D (ATT, TRT) HV (+6% Mandl, +23% Mumford0) because they keep the operator end. The Theil fronts are far better in Theil space (0.424 vs 0.337 and 0.333 vs 0.242) and serve the worst 20% better.

![Mandl: Theil and log fronts, worst-served 20% accessibility against ATT, and ATT against TRT](img/equity_log_vs_theil_mandl.png)

![Mumford0: Theil and log fronts](img/equity_log_vs_theil_mumford0.png)

In both figures the log fronts (orange) run along the lower edge of the ATT–TRT plane and along the 2obj trend in worst20. The Theil fronts (blue) are truncated by the guard and lie above R_ref in worst20 for part of their passenger end.

![Mandl: ATT against f3_log and worst20, coloured by TRT](img/equity_log_tradeoff_mandl.png)

![Mumford0: ATT against f3_log and worst20, coloured by TRT](img/equity_log_tradeoff_mumford0.png)

f3_log falls almost linearly with ATT for both formulations, with the 2obj points (grey) on the same line.

### 6.5 Population 200

| Instance | Variant | Front pop 100 → 200 | HV own space | p | Best of own measure | Best worst20 | p (best worst20) |
|---|---|---|---|---|---|---|---|
| Mandl | Theil | 100 → 200 | 0.4241 → 0.4386 (+3.4%) | 0.0002 | 0.01523 → 0.01507 | 1.022 → 1.019 | 0.52 |
| Mandl | log | 100 → 194 | 0.8058 → 0.8144 (+1.1%) | 0.003 | EDE +0.40% → +0.47% | 1.005 → 1.005 | 0.85 |
| Mumford0 | Theil | 100 → 200 | 0.3331 → 0.3604 (+8.2%) | 0.0003 | 0.00180 → 0.00152 | 1.024 → 1.028 | 0.14 |
| Mumford0 | log | 100 → 200 | 0.6897 → 0.7069 (+2.5%) | 0.0002 | EDE −0.44% → +0.23% | 1.006 → 1.012 | 0.064 |

- Pop 200 removes the front cap: 194–200 points survive instead of 100.
- It improves every formulation's own hypervolume, by more on Mumford0, where f3 is not converged (section 5).
- Pop 200 also has twice the evaluations, so this is not a test at equal budget like `docs/convergence.md`.
- None of the answers above change at pop 200: the conflict test, the worst20 test and the Theil–log ranking all hold.

Best f3_log by generation, median EDE vs R_ref:

| Instance | Variant | Gen 100 | Gen 200 | Gen 300 | Gen 500 | Gen 1000 |
|---|---|---|---|---|---|---|
| Mandl | pop 100 | −0.19% | +0.21% | +0.40% | | |
| Mandl | pop 200 | +0.04% | +0.37% | +0.47% | | |
| Mumford0 | pop 100 | −5.33% | −3.99% | −3.17% | −1.67% | −0.44% |
| Mumford0 | pop 200 | −4.31% | −3.02% | −2.40% | −1.11% | +0.23% |

On Mumford0 the best f3_log, which is essentially the best ATT, is still rising at generation 1000, like the best Theil.

### 6.6 Sensitivity (log, seeds 1–3)

| Instance | Variant | Front | Within-band ρ(ATT, f3_log) | ATT range | TRT range | Best EDE vs R_ref | Best worst20 / R_ref | Best-f3_log network: worst20 / R_ref | Matched-ATT EDE gain vs 2obj |
|---|---|---|---|---|---|---|---|---|---|
| Mandl | default | 98 | −0.95 to −0.69 | 10.288–14.279 | 63–224 | +0.43% | 1.018 | 0.992, 0.982, 1.018 | +1.16% |
| Mandl | β × 0.5 | 100 | −0.95 to −0.66 | 10.213–13.710 | 63–220 | +0.29% | 1.003 | 0.994, 0.998, 1.000 | +1.09% |
| Mandl | β × 2 | 100 | −0.97 to −0.65 | 10.243–13.596 | 63–217 | +1.14% | 1.004 | 0.995, 1.003, 0.989 | +1.09% |
| Mandl | guard 0.9 | 100 | −0.87 to +0.05 | 10.240–12.310 | 73–202 | +0.70% | 1.026 | 0.999, 0.997, 1.005 | +0.79% |
| Mumford0 | default | 100 | −0.99 to −0.97 | 15.059–29.215 | 94–676 | −0.07% | 1.014 | 1.014, 0.994, 1.006 | +0.19% |
| Mumford0 | β × 0.5 | 100 | −0.99 to −0.95 | 15.105–27.844 | 94–731 | −0.21% | 1.007 | 1.003, 1.007, 1.003 | +0.05% |
| Mumford0 | β × 2 | 100 | −0.97 to −0.86 | 15.089–27.929 | 94–723 | −0.49% | 1.009 | 0.989, 1.001, 1.003 | +3.39% |
| Mumford0 | guard 0.9 | 100 | −0.98 to −0.84 | 14.695–17.335 | 222–739 | +1.22% | 1.033 | 1.027, 1.018, 1.033 | +0.26% |

- β does not change the f3_log ranking. Spearman between f3_log at the default β and at β × 0.5 / × 2, over all 2obj and log front route sets, is +0.999 / +0.997 on Mandl and +1.000 / +1.000 on Mumford0.
- β also does not change any conclusion. Within-band ρ stays negative throughout, apart from a single +0.05 band on Mandl with the guard.
- **The guard is what changes the picture**, not the measure. With the 0.9 guard the log front is truncated at the operator end, like Theil. Its best networks then reach the highest worst20 values of all variants on Mumford0 (1.018–1.033), and the best ATT improves (14.695 against 15.059 without the guard). The same focusing effect was seen for Theil at guard 1.0 in sections 4.4 and 5.

## 7. Four measures compared (pop 200)

**Setup.**
- All four variants run at population 200 with the instance budgets of sections 4–5 (Mandl 300 generations, Mumford0 1000), seeds 1–10.
- theil + guard 0.9 and log are the pop-200 runs of section 6; atk2 and worst20 (guard off) are new.
- The baseline for the hypervolume cost is a new 2-objective run, also at pop 200 with the same generations and seeds, so every row has the same evaluation budget.

**Metrics.**
- **Best-equity network:** the front point that is best on the variant's own measure. Its worst20 is compared with R_ref's (Mandl 4568.0, Mumford0 136449.9).
- **Conflict with ATT at equal route time:** Spearman ρ(ATT, g) within six equal-count TRT bands of the pooled front points. Here g is the measure in minimised form (Theil, −f3_log, f3_atk2, −worst20), so a negative ρ is a conflict. "Bands in conflict" counts bands with ρ < 0 at p < 0.05.
- **Trade-off networks per seed:** front points that are non-dominated in (ATT, g) alone. 1 means the best-ATT network is also the best-equity one.
- **ATT–TRT hypervolume cost:** median 2-D hypervolume against the 2obj pop-200 median, with a Mann-Whitney p.
  - Mandl reference: (16.3474, 249.70).
  - Mumford0 reference: (32.3791, 854.70), 1.1 × the worst ATT and TRT over all compared fronts.

| Instance | Measure (guard) | Best-equity network: worst20 / R_ref, median (range) | Seeds above R_ref | Within-band ρ(ATT, g); bands in conflict | Trade-off networks per seed, median (range) | ATT–TRT HV vs 2obj pop 200 | p |
|---|---|---|---|---|---|---|---|
| Mandl | theil (0.9) | 0.996 (0.970–1.000) | 0 of 10 | −0.98 to −0.10; **5 of 6** | **20 (12–21)** | −5.5% | 0.0002 |
| Mandl | log (off) | 1.002 (0.997–1.019) | 7 of 10 | +0.03 to +0.90; 0 of 6 | 2 (1–4) | −0.0% | 0.47 |
| Mandl | atk2 (off) | 1.011 (0.996–1.020) | 9 of 10 | +0.04 to +0.96; 0 of 6 | 1 (1–3) | +0.0% | 0.79 |
| Mandl | worst20 (off) | **1.027 (1.025–1.032)** | **10 of 10** | −0.44 to +0.23; 2 of 6 | 4 (1–8) | −0.5% | 0.0002 |
| Mumford0 | theil (0.9) | 0.997 (0.982–1.002) | 2 of 10 | −0.95 to +0.15; **5 of 6** | **26 (15–32)** | −18.0% | 0.0002 |
| Mumford0 | log (off) | 1.011 (1.001–1.018) | 10 of 10 | +0.94 to +0.99; 0 of 6 | 1 (1–4) | −0.5% | 0.001 |
| Mumford0 | atk2 (off) | 1.012 (1.002–1.017) | 10 of 10 | +0.96 to +0.99; 0 of 6 | 2 (1–4) | −0.6% | 0.0002 |
| Mumford0 | worst20 (off) | **1.030 (1.024–1.044)** | **10 of 10** | +0.23 to +0.87; 0 of 6 | 4 (2–7) | −1.5% | 0.0002 |

Details from `tools/equity_experiment.py compare`, as medians over seeds:

| Instance | Measure | Front | Best-equity network: ATT / TRT / Ā vs R_ref | Best worst20 anywhere on the front / R_ref | Best ATT | Best TRT | Fails the 0.9 guard |
|---|---|---|---|---|---|---|---|
| Mandl | theil | 200 | 11.253 / 213 / 0.926 | 1.019 | 10.268 | 76 | 0% |
| Mandl | log | 194 | 10.287 / 202 / 1.006 | 1.005 | 10.270 | 63 | 12% |
| Mandl | atk2 | 172 | 10.266 / 198 / 1.006 | 1.012 | 10.251 | 63 | 13% |
| Mandl | worst20 | 200 | 10.308 / 216 / 0.999 | 1.027 | 10.241 | 63 | 27% |
| Mandl | 2obj (baseline) | 87 | – | 1.004 | 10.259 | 63 | 17% |
| Mumford0 | theil | 200 | 17.409 / 566 / 0.906 | 1.028 | 14.945 | 251 | 0% |
| Mumford0 | log | 200 | 14.962 / 700 / 1.002 | 1.012 | 14.958 | 94 | 49% |
| Mumford0 | atk2 | 200 | 15.026 / 692 / 0.999 | 1.014 | 15.004 | 94 | 52% |
| Mumford0 | worst20 | 200 | 15.230 / 675 / 0.988 | 1.030 | 15.020 | 94 | 56% |
| Mumford0 | 2obj (baseline) | 182 | – | 1.006 | 14.871 | 94 | 45% |

Reading:
- **Lifting the worst-served.** worst20 is the only measure whose best network lifts the worst 20% in every seed on both instances, by 2.4–4.4%. It does this at a small price:
  - ATT +0.3% (Mandl) and +1.0% (Mumford0) against R_ref;
  - mean accessibility at 0.99–1.00 × R_ref, i.e. no levelling down without a guard.

  atk2 lifts by about 1% (9–10 of 10 seeds). log lifts by 0.2% on Mandl and 1.1% on Mumford0. Theil's minimum-Theil network sits at 0.97–1.00: it levels down to the guard floor (Ā 0.91–0.93 × R_ref).
- **Conflict with ATT at equal route time.** Only Theil conflicts clearly, in 5 of 6 bands on both instances.
  - log and atk2 run the other way in every band (ρ up to +0.99): lower ATT means better equity, so they add little beyond ATT.
  - worst20 is mixed on Mandl (2 of 6 bands weakly in conflict, ρ down to −0.44) and harmonious on Mumford0.
- **Trade-off networks per seed.** Theil offers a real menu (20–26 networks spanning ATT against equity). log, atk2 and worst20 collapse to 1–4, so their best-equity network is the best-ATT network, or within a few networks of it.
- **ATT–TRT hypervolume cost.**
  - log and atk2: 0–0.6%.
  - worst20: 0.5–1.5%.
  - Theil: 5.5% (Mandl) and 18% (Mumford0). This is mostly the guard: the 0.9 guard removes every network with TRT below 75 (Mandl) or about 250 (Mumford0). Against the guard-feasible part of the 2obj front, the pop-100 cost was 1.8% on Mandl (section 4.2).

## 8. Conclusion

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
4. **Population 100 is tight for three objectives.** The front fills the population by about generation 30, so the 100 points are a crowding-truncated sample of the 3-D front. This also limits the strict "no worse in ATT and TRT" comparisons. Pop 200 (section 6.5) keeps 194–200 points and raises each formulation's own hypervolume by 1–8%, at twice the evaluations, without changing any conclusion.

**f3_log (`--equity log`): monotone, but not an equity objective on these instances.**
- It removes the levelling-down incentive by construction (tested: raising any A_z raises it).
- Because accessibility inequality is small (CV 0.05–0.20), aversion ε = 1 lets the mean dominate: ln Ā varies 10–23× more than the inequality term across the fronts.
- As a result:
  - there is no conflict with ATT at equal route time (within-band ρ −0.41 to −0.98, all in the harmonious direction);
  - the best-equity network is the best-ATT network in 6 of 10 seeds, and does not lift the worst-served 20% (0.98–1.02 × R_ref);
  - the 3-objective front is the 2-objective front with an f3_log value attached. On Mumford0 at pop 100 the redundant objective even costs 0.8% hypervolume.
- For the thesis, f3_log is useful as a **reported** summary of accessibility, or for comparison with Theil. It is not useful as a third objective that changes the search.

**If the goal is to lift the worst-served**, neither measure targets it directly:
- Theil levels down;
- f3_log follows ATT;
- the networks with the best worst20 (+2–3% over R_ref) appear on the Theil fronts and in the guarded log runs, but not at either measure's optimum.

Options (atk2 and worst20 were implemented afterwards, section 7):
- a stronger inequality aversion (Atkinson ε = 2, the harmonic mean, or higher);
- a minimum-type objective such as worst20 itself;
- f3_log with the guard, which on Mumford0 was the only variant whose best networks lifted worst20 (to 1.018–1.033).

**Four measures (section 7):** if equity is meant as "the worst-served are better off than in the efficient reference network", `--equity worst20` is the measure that delivers it:
- +2.4% to +4.4% for the worst 20% in every seed of both instances;
- no levelling down;
- ≤ 1.5% ATT–TRT hypervolume cost.

Its weakness is that it hardly conflicts with ATT, so the 3-objective front offers only 1–8 equity trade-off networks per seed. atk2 behaves like a milder worst20 (+1%). log behaves like ATT. Theil gives the richest ATT–equity trade-off, but its low-Theil networks do not help the worst-off.

## 9. Final choice: worst20 is the equity objective

**Decision.** `--equity worst20`, the mean accessibility of the worst-served 20% of the population (maximised), is the default and the equity objective used from here on. It is also the default of `make_spec`/`EquitySpec`. `--worst-q` (default 0.2) sets the population share, and the guard is off. Theil (`--equity theil`, with its 0.9 guard), log and atk2 stay available as options, and all four measures, Ā and worst20 at q = 0.2 are still reported for every solution. With `--worst-q` ≠ 0.2 the optimised value is written as an extra `worst_q<q>` column, so the `worst20` column stays comparable across runs.

**Justification** (sections 4–7, 10 seeds at pop 200 unless stated):
1. **It measures the equity the thesis asks for, and it delivers it.** Equity here means "the worst-served are better off than in the efficient reference network R_ref". worst20 is the only one of the four measures whose best network does that in every seed on both instances:
   - +2.7% (Mandl) and +3.0% (Mumford0) median, range +2.4% to +4.4%;
   - atk2 manages about +1%, log +0.2–1.1%, and Theil's minimum-Theil networks are 0.3–0.4% *worse* off than R_ref.
2. **No levelling down, so no guard.** Raising any zone's accessibility never lowers worst20 (tested), and its best networks keep mean accessibility at 0.99–1.00 × R_ref without a guard. Theil needs the 0.9 guard to stop it from cutting the best-served zones, and that guard removes the whole low-TRT end of the front.
3. **Low cost to the classic trade-off.** Its ATT–TRT hypervolume is 0.5% (Mandl) and 1.5% (Mumford0) below the 2-objective pop-200 fronts, against 5.5% and 18% for Theil with the guard. The best-equity network's ATT is within 1% of R_ref's (+0.3%, +1.0%).
4. **Readable.** It is an accessibility level, in the same units as A_z, with a direct meaning: what the worst-off fifth of the population can reach. Its per-zone contributions (`zone_contributions.csv`) are non-zero only for the zones in that group, so they name the zones that a better network has to serve.
5. **The share is robust (section 9.1).** q = 0.2 is the only share whose best networks lift the worst 10%, 20% and 30% at once on both instances, at no ATT cost against R_ref.

**What to keep in mind when using it.**
- **Little conflict with ATT.** At equal route time, lower ATT mostly goes with a better worst20. Mandl shows a weak conflict in 2 of 6 TRT bands; Mumford0 shows none. Each front therefore holds only 1–8 networks that trade ATT against equity alone. The third objective mainly adds a short, targeted equity end to the ATT–TRT front, not a long new trade-off. Theil is the measure to use if a rich ATT–equity menu is the goal, at the price of levelling down.
- **It ignores everyone outside the group.** A change that helps only better-served zones leaves worst20 unchanged. That is why Theil, f3_log, atk2 and Ā are still reported next to it.
- **It is piecewise.** Which zones form the worst 20% changes from network to network. This does not trouble NSGA-II, which only compares values, but it would matter for any gradient-based or learned surrogate.
- **Proxies.** On these symmetric benchmark matrices, population and opportunities are both trip ends (p_z = O_z, section 2). With real population and land-use data, the worst-served group may be different zones.

### 9.1 Sensitivity to the share q (seeds 1–3, pop 200)

Runs: `3obj_worst20_q0.1_pop200` and `3obj_worst20_q0.3_pop200` (Mandl 300 generations, Mumford0 1000), seeds 1–3, compared with seeds 1–3 of the q = 0.2 runs of section 7.
- **Best-equity network:** the front point with the highest worst-q, i.e. the best network on the variant's own measure.
- The worst10/20/30 columns show how that same network does at each share, against R_ref:
  - Mandl R_ref: worst10 4282.1, worst20 4568.0, worst30 4769.7;
  - Mumford0 R_ref: worst10 129979.3, worst20 136449.9, worst30 141353.6.
- **Conflict and trade-off networks:** as in section 7, with g = −worst-q.
- **ATT–TRT HV:** against the 2obj pop-200 fronts of the same seeds, with the section 7 references. With 3 seeds per side, a Mann-Whitney p cannot go below 0.1, so these HV differences are indicative only.

| Instance | q | Best-equity network: worst-q / R_ref, median (range) | Seeds above R_ref | Its worst10 / worst20 / worst30, × R_ref | Its Ā / R_ref | Its ATT / R_ref | Within-band ρ(ATT, g); bands in conflict | Trade-off networks per seed | ATT–TRT HV vs 2obj |
|---|---|---|---|---|---|---|---|---|---|
| Mandl | 0.1 | 1.015 (1.015–1.020) | 3 of 3 | **1.015** / 1.018 / 1.003 | 0.991 | 1.017 | −0.64 to +0.34; 4 of 6 | 4 (2–4) | −0.9% |
| Mandl | **0.2** | 1.030 (1.026–1.032) | 3 of 3 | 1.010 / **1.030** / 1.019 | 1.003 | 0.998 | −0.36 to +0.30; 1 of 6 | 4 (1–5) | −0.6% |
| Mandl | 0.3 | 1.016 (1.015–1.018) | 3 of 3 | 1.003 / 1.025 / **1.016** | 0.999 | 1.002 | +0.02 to +0.68; 0 of 6 | 4 (3–4) | −0.2% |
| Mumford0 | 0.1 | 1.062 (1.055–1.065) | 3 of 3 | **1.062** / 1.025 / 1.008 | 0.983 | 1.017 | −0.38 to +0.78; 1 of 6 | 7 (6–7) | −1.7% |
| Mumford0 | **0.2** | 1.030 (1.024–1.044) | 3 of 3 | 1.046 / **1.030** / 1.014 | 0.993 | 1.001 | +0.31 to +0.87; 0 of 6 | 3 (2–4) | −1.2% |
| Mumford0 | 0.3 | 1.013 (1.011–1.025) | 3 of 3 | 1.035 / 1.019 / **1.013** | 0.987 | 1.013 | +0.55 to +0.90; 0 of 6 | 3 (3–3) | −1.3% |

Bold marks each variant's own measure.

Reading:
- **Every share lifts its own group in every seed.** None of the 18 runs has a best network below R_ref, so the qualitative result of section 7 does not depend on q.
- **q = 0.1 concentrates on very few zones.** On Mandl the worst 10% of the population is one or two of the 15 zones, and there is little to gain: +1.5%, less than the +3.0% that q = 0.2 gives its own group. On Mumford0 it gives the very worst the largest gain (+6.2%), but most of it stays inside that group: worst30 rises only 0.8%. It costs more than q = 0.2 on both instances:
  - ATT +1.7% over R_ref;
  - Ā down to 0.98–0.99;
  - on Mandl, conflict with ATT in 4 of 6 bands.

  Its stronger conflict with ATT gives Mumford0 more trade-off networks (7 per seed).
- **q = 0.3 moves towards the mean.** It lifts its own group least (+1.3% to +1.6%), conflicts with ATT nowhere, and its best networks look more like the log and atk2 optima of section 7: close to R_ref, with a small general gain.
- **q = 0.2 is the robust middle.** On both instances its best networks lift all three groups:
  - worst10 +1.0% and +4.6%, worst20 +3.0%, worst30 +1.9% and +1.4%;
  - ATT 0.998 and 1.001 × R_ref, and Ā 0.99–1.00.

  No other share does this on both instances, which is why the default stays at 0.2.
- Run time does not depend on q: Mandl 168–182 s, Mumford0 518–528 s per run, with 6–12 runs in parallel.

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
#       --routes 6 --min-len 2 --max-len 8 --gens 300 --seed 1 --objectives att,trt,equity --equity theil

# section 6 (f3_log and pop 200); Mumford0 as above with --bin-width 1 and default TRT bands
python tools/equity_experiment.py run --name mandl --routes 6 --min-len 2 --max-len 8 --gens 300 \
    --seeds 1-10 --variants 3obj_log_pop200 3obj_pop200 3obj_log --jobs 12 --out results/equity/mandl
python tools/equity_experiment.py run --name mandl --routes 6 --min-len 2 --max-len 8 --gens 300 \
    --seeds 1-3 --variants 3obj_log_beta0.5 3obj_log_beta2 3obj_log_guard0.9 --jobs 12 --out results/equity/mandl
python tools/equity_experiment.py report-log results/equity/mandl --name mandl \
    --trt-bands 100,125,150,175,200,225 --plot docs/img/equity_log_tradeoff_mandl.png \
    --plot-compare docs/img/equity_log_vs_theil_mandl.png

# section 7 (four measures at pop 200; Mumford0 the same with its arguments and --gens 1000)
python tools/equity_experiment.py run --name mandl --routes 6 --min-len 2 --max-len 8 --gens 300 \
    --seeds 1-10 --variants 3obj_atk2_pop200 3obj_worst20_pop200 2obj_pop200 --jobs 12 --out results/equity/mandl
python tools/equity_experiment.py compare results/equity/mandl --name mandl --baseline 2obj_pop200 \
    --variants 3obj_pop200 3obj_log_pop200 3obj_atk2_pop200 3obj_worst20_pop200

# section 9.1 (worst20 share q; Mumford0 the same with its arguments and --gens 1000)
python tools/equity_experiment.py run --name mandl --routes 6 --min-len 2 --max-len 8 --gens 300 \
    --seeds 1-3 --variants 3obj_worst20_q0.1_pop200 3obj_worst20_q0.3_pop200 --jobs 6 --out results/equity/mandl
python tools/equity_experiment.py report-worstq results/equity/mandl --name mandl --seeds 1-3 \
    --variants 3obj_worst20_q0.1_pop200 3obj_worst20_pop200 3obj_worst20_q0.3_pop200

# single run with the adopted objective (worst20, q = 0.2, guard off)
python main.py --network data/mandl_network.csv --demand data/mandl_demand.txt \
    --routes 6 --min-len 2 --max-len 8 --gens 300 --pop 200 --seed 1 --objectives att,trt,equity
```

`ref` must be run before `run` for any variant with a guard. `report --store-hv-ref` (re)computes the covering 3-D reference from a folder and stores it. The stored points were computed from the Mandl and Mumford0 folders above and are used by default afterwards. With 12 runs in parallel on 12 cores, Mandl runs took 37–48 s for 3obj and 37–47 s for 2obj. f3 costs one n × n exp and a matrix-vector product on top of the assignment.
