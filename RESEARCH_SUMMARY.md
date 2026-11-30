# NSGA-II for the Transit Network Design Problem: project summary

Handoff note for the thesis research assistant. This is one component of the
thesis: a working, validated multi-objective optimiser for **bus route set
design**. Code: Python + numpy (scipy and matplotlib optional). Repository:
`nsga-2-test/` (`tndp/` package, `main.py` CLI, `data/` instances).

## 1. Purpose and scope

The program designs a set of bus routes on a city street network that trades off
passenger cost against operator cost, using NSGA-II (Deb et al., 2002).

- **Inputs**
  - Street network: an undirected graph with link travel times in minutes, given as an edge list (`from,to,time`, 0-based node ids) or an n×n travel-time matrix.
  - OD demand matrix: n×n, trips from i to j.
  - NSGA-II parameters: population (100), generations, crossover probability (0.9), mutation probability (0.9), seed (random and printed if omitted).
  - Route parameters: number of routes, minimum and maximum stops per route, transfer penalty (5 minutes).
- **Outputs**
  - The feasible Pareto front, as `pareto_front.csv` and `pareto_front.json` (route sets with their metrics).
  - `history.csv` with per-generation convergence: feasible count, front size, best ATT, best TRT, hypervolume, evaluations, time.
  - Three plots: Pareto front, convergence, and route maps of the two extreme solutions. Above 12 routes the map shows routes per street link instead of individual routes.

## 2. Model

- **Chromosome**: a list of `n_routes` routes. Each route is a simple path (no repeated stops) in the street graph and is operated in both directions.
- **Objectives** (both minimised, following Mumford 2013):
  - **ATT**: demand-weighted average passenger travel time, in-vehicle time plus 5 minutes per transfer.
  - **TRT**: sum of the one-way travel times of all routes, a proxy for operator cost.
  - **f3** (optional, `--objectives att,trt,equity`): equity, by default the mean accessibility of the worst-served 20% of the population (maximised), with zone accessibility A_z = Σ_k O_k exp(−β τ_zk). The Theil index (with a guard that mean accessibility stays ≥ 0.9 × that of a reference network), the mean log accessibility and Σ p_z/A_z remain options. See `docs/equity_objective.md`.
- **Constraints**:
  - every route has between `min_len` and `max_len` stops;
  - every node is covered;
  - all demand is reachable (the route set is connected);
  - no duplicate routes.
- **Constraint handling**: violations are aggregated into one scalar, `uncovered/n + unserved/total + length_violation/max_len + duplicates`, and handled with **Deb's constrained domination**. A feasible solution beats an infeasible one; between infeasible ones the lower violation wins; between feasible ones Pareto dominance applies.
- **Passenger assignment**: all-or-nothing. Every passenger takes the fastest itinerary, computed by Dijkstra on a **route-expanded graph**:
  - one node per (route, stop) pair plus one node per stop;
  - boarding costs the transfer penalty, alighting is free, and the first boarding is free;
  - ties go to the itinerary with fewer transfers.
- **Reported per solution**: d0, d1 and d2 are the percentages of demand served with 0, 1 or 2 transfers. d_un is the percentage that is unserved or needs more than 2 transfers.

## 3. Algorithm and operators

| Step | What it does |
|---|---|
| Initialisation | Each route is either demand-guided (50%) or a random walk (50%). A demand-guided route is the shortest path of an OD pair sampled in proportion to demand; if it has too few stops it is padded (random or demand mode, see below). With `--restrict-init` (demand mode, off by default) only OD pairs whose shortest path already has `min_len`–`max_len` stops are drawn. A random walk starts from a stop already covered, preferably one next to an uncovered node. The set then goes through repair. |
| Stop selection (`--operators`) | `random` (default; the original operators): stops added at a route terminal are drawn uniformly. `demand` (option): drawn ∝ *demand gain* + ε, the demand between the candidate and the route's stops that no other route serves directly, or uniformly with probability `--p-random` (0.2). Applies to padding (initialisation, replace_route), the grow mutation and repair of too-short routes. Details and results: `docs/demand_guided_operators.md`. |
| Selection | Binary tournament on rank, then crowding distance. |
| Crossover (p=0.9) | Mumford (2013). Each child alternately takes a route from each parent, choosing the route that shares a stop with the child and adds the largest proportion of uncovered stops. Two children are produced (A-first and B-first). |
| Mutation (p=0.9, one picked uniformly) | **grow_shrink**: add or remove 1…n_routes/2 terminal stops (added stops by stop selection, above). **reroute**: replace a segment between two stops with the shortest path, or with a random detour (5 attempts). **replace_route**: drop the route with the least direct demand per minute (or, half the time, a random route) and add the shortest path of a high-demand OD pair that currently needs a transfer. **exchange_tails**: two routes crossing at a stop swap their tails. |
| Repair (every child) | Remove loops; enforce length bounds (a random window if too long, extension by stop selection if too short); remove duplicates; refill to `n_routes`; cover missing nodes by insertion or terminal extension; extend routes to join disconnected components. Whatever repair cannot fix remains as violation. |
| Survival | Elitist (μ+λ): non-dominated sorting plus crowding over parents and offspring. Duplicate route sets are ranked behind all distinct ones. |
| Evaluation cache | Results are keyed by the canonical (order-independent) route set, so repeated sets are never re-evaluated. |
| Hypervolume (2-D) | Logged every generation. The reference point is 1.1 × the worst objective values of the first feasible generation, so it is **per run and not comparable across runs or seeds**. |

## 4. Data (`data/`)

| Instance | Nodes | Links | Total demand | Literature parameters (routes, stops) |
|---|---|---|---|---|
| Mandl | 15 | 21 | 15,570 | 4/6/7/8 routes, 2–8 stops |
| Mumford0 | 30 | 90 | 342,160 | 12 routes, 2–15 stops |
| Mumford1 | 70 | 210 | 1,926,170 | 15 routes, 10–30 stops |
| Mumford2 | 110 | 385 | 4,847,900 | 56 routes, 10–22 stops |
| Mumford3 | 127 | 425 | 6,394,950 | 60 routes, 12–25 stops |

- **Source**: github.com/RenatoArbex/TransitNetworkDesign (MIT licence, © 2018 Renato Arbex), converted with `tools/convert_arbex.py`. Each instance has three files: network, demand and coordinates.
- **Node ids**: 0-based (node k in a paper is node k-1 here).
- **Mandl2** is excluded, because it restricts which nodes may be route terminals and that is not modelled.
- **`mandl_literature_solutions.txt`** holds published Mandl route sets with 1-based ids.
- **Synthetic cities**: `grid_instance(rows, cols)` generates a grid city with random link times, some links removed and gravity-model demand. The `example_*` files in `data/` are a 5×5 grid made this way.

## 5. Validation and results so far

Full details, sources and definitions: `docs/mandl_verification.md`. To re-run the check: `python tools/verify_mandl.py`.

- **Evaluator validated against the literature.** The 8 Mandl route sets in Mumford (2013), IEEE CEC, **Table III** (4/6/7/8 routes, best passenger and best operator) were re-evaluated with this code.
  - All 48 published values (ATT, TRT, d0, d1, d2, d_un) reproduce within the paper's 2-decimal rounding (≤ 0.005).
  - Best-passenger ATT is **10.57 / 10.27 / 10.22 / 10.17**, and best-operator TRT is **63**.
  - The passenger lower bound 10.0058 (Table II) also reproduces.
  - Definitions match: 5-minute penalty, ATT over all passengers including trips with more than 2 transfers, TRT one way.
  - Open: the paper lists Mandl with 20 links, while our data has 21. This cannot affect any of the reproduced values.
- **Mandl run** (6 routes, 2–8 stops, 200 generations, pop 100, seed 1, about 15 s):

  | Solution | Ours | Mumford 2013 Tab. IV (20 runs × 200 gens) | Mumford 2013 Tab. III (10 runs × 3000 gens) | John et al. 2014 Tab. 2 Alg. B |
  |---|---|---|---|---|
  | Best for passengers: ATT (TRT) | 10.281 (177) | 10.33 (224) | 10.27 (221) | 10.25 (212) |
  | Best for operator: ATT at TRT 63 | 14.588 | 15.13 | 13.48 | 13.48 |

  The front has 48 solutions. Under the same 200-generation budget, this single run beats Mumford's Table IV at both ends. The operator-end gap (14.59 vs 13.48) is against Mumford's much longer runs and against John et al.'s improved algorithm. The comparison is not like for like: the papers report the best of 10–20 runs with pop 200.
- **Mumford3 runs** (60 routes, 12–25 stops, pop 100, 100 generations):

  | Seed | Time | Front | Best ATT (TRT) | Best TRT (ATT) | Best-passenger d0 / d1 / d2 / d_un |
  |---|---|---|---|---|---|
  | 635075 (old code) | 910 s | 42 | 30.226 (3295) | 2717 (32.938) | 26.8 / 61.4 / 11.6 / 0.2 % |
  | 262283 (new code, 1 worker) | 159 s | 31 | 30.130 (3348) | 2733 (31.473) | 28.5 / 60.7 / 10.7 / 0.1 % |

  - **Not converged** in either run: hypervolume still rose by about 150–250 per 10 generations at generation 100.
  - Published Mumford3 extremes:
    - Mumford 2013 Tab. IV: best ATT 31.44 (TRT 6665), best TRT 2830 (ATT 36.92).
    - John et al. 2014 Tab. 2 Alg. B: best ATT 29.50 (TRT 6320), best TRT 2301.
    - The ATT lower bound is 24.7453. The earlier note "published ATT in the mid-20s" was wrong; that figure is the lower bound.
  - Our single 100-generation runs therefore beat Mumford 2013's extremes at both ends and sit between Mumford 2013 and John et al. 2014. This compares extremes only, and our fronts cover a narrower TRT range.
- **Route-length finding** (seed 635075 front): 93% of routes have exactly 12 stops, the minimum.
  - The best-operator solution has all 60 routes at 12 stops, and the longest route on the whole front has 22 of the 25 allowed.
  - Direct trips (d0) are only about 27%.
  - Likely cause: short demand-guided paths are padded to `min_len` with *random* stops, and grow mutation adds *random* neighbours. Lengthening a route therefore rarely helps, so selection drives routes to the minimum length.
- **Demand-guided operators: before vs after** (`docs/demand_guided_operators.md`). Same seeds and budget for all variants, hypervolume with one fixed reference point per instance, pairwise Mann-Whitney U tests with Holm correction.
  - **Mandl** (10 seeds): no difference; hypervolume Mann-Whitney p = 0.97. Over 10 seeds the *original* operators already reach ATT 13.480 at TRT 63, equal to Mumford 2013 Table III and John et al. 2014. The earlier operator-end gap (14.588) was a seed-1 artifact. Best ATT over 10 seeds: 10.192 (random) and 10.181 (demand).
  - **Mumford3** (10 seeds × 3 variants, 100 gens):
    - **Demand-gain selection alone vs random: no significant difference** on any metric. HV 11154 vs 11093 (p = 0.97); median best ATT 30.175 vs 30.177; median best TRT 2739 vs 2730.5. Routes are not longer either: 87% vs 86% at `min_len`. It is 12% slower.
    - **With `--restrict-init`, the result is significantly worse.** HV is 10564, −4.8% (Holm p = 0.0005), and median best TRT is 2809.5 (p = 0.0005). Routes are longer (76% at `min_len`), but median best-passenger d0 barely moves: 29.0% vs 28.4%. The flag is off by default.
    - An earlier 3-seed indication that unrestricted demand mode beats random by 3% HV did not hold at 10 seeds.
    - Best over 10 seeds: random 29.877 (3560) and 2717 (32.484); demand 29.974 (3899) and 2721 (31.906). Both beat Mumford 2013 Table IV at both ends at 1/8 of its budget, but stay behind John et al. 2014 (29.50; 2301).
  - **Interpretation**: random padding was not what kept routes at `min_len`. In every variant the longer routes are the ones carrying more exclusive direct demand, so selection already keeps long routes where they pay. Over 10 random-mode seeds, 86% of front routes and 30% of best-passenger routes sit at `min_len`; the earlier "93%" came from a single front lying mostly near the operator end.
- **Equity objective f3** (`docs/equity_objective.md`, Mandl 10 seeds × 300 gens; Mumford0 10 seeds × 1000 gens): f3 conflicts with ATT at fixed TRT (within-band ρ −0.49 to −0.97) and with TRT (ρ −0.71 to −0.83). The 3-objective search finds 31% (Mandl) / 58% (Mumford0) lower f3 at matched ATT, at about 2% loss of 2-D HV, but mostly by spending TRT. Low f3 is reached by levelling down the best-served zones (mean accessibility at the 0.9 guard floor, worst-served 20% 0–2% worse than the reference); the guard removes the operator end of the front. β changes f3's scale, not the ranking (Spearman ≥ 0.98). On Mumford0 f3 is not converged at 1000 generations. The alternative f3_log = mean log accessibility (`--equity log`, Atkinson ε = 1, maximised, guard off) is monotone in every zone but on both instances is ≈ ln Ā (ρ(f3_log, Ā) ≥ 0.999): no conflict with ATT at equal route time, its best network is the best-ATT network in 6 of 10 seeds and does not lift the worst-served 20% (0.98–1.02 × R_ref), and its front is the 2-objective front. Pop 200 keeps 194–200 front points and adds 1–8% HV at 2× evaluations. Four measures compared at pop 200 (theil + guard, log, atk2 = Σ p_z/A_z, worst20): only worst20 lifts the worst-served 20% above R_ref in every seed (+2.7% Mandl, +3.0% Mumford0, ≤ 1.5% ATT–TRT HV cost); atk2 +1%, log +0.2–1.1%, Theil −0.3%; only Theil conflicts with ATT at equal route time and offers many trade-off networks (20–26 per seed vs 1–4). **worst20 is adopted as the equity objective** (default of `--equity`, `--worst-q` 0.2): monotone, no guard needed, and the only measure that lifts the worst-served. Sensitivity (3 seeds): q = 0.1 gives the very worst more on Mumford0 (+6.2%), but costs ATT +1.7% and lifts the worst 30% by only 0.8%; q = 0.3 moves towards the mean (+1.3–1.6%); q = 0.2 is the only share that lifts the worst 10%, 20% and 30% together on both instances, at ATT 0.998–1.001 × R_ref.

## 6. Performance work

Profiling showed that passenger assignment took about 93% of run time. The following changes were made, and **all are pure speedups**: with the same seed, the Pareto fronts are bit-identical to the old code. This was verified on Mandl (200 generations) and on Mumford3 (20 generations, logs identical). The scipy and Python assignments agree to about 1e-14 with identical transfer counts.

- **scipy assignment**: compiled Dijkstra (`scipy.sparse.csgraph`). Ties are broken by a 1e-6 penalty per boarding and per alighting, and transfers are counted by pointer jumping on the predecessor tree. It is about 5× faster on Mumford3. The pure-Python version remains as a fallback and reference.
- **`--workers N`** (0 = all cores): offspring are evaluated in parallel with `multiprocessing`. Results are identical for any worker count.
- **Repair speedup**: when extending routes to reach a target, terminals are tried in order of a lower bound from the precomputed all-pairs distance matrix, with early stopping. The chosen extension is identical. Building one initial route set on 1024 nodes dropped from 12.4 s to 0.08 s.
- **Smaller fixes**: crossover precomputes route keys and sets, and the route-set key is cached.

| Instance (pop 100) | Before | After |
|---|---|---|
| Mumford3, per generation | 9.1 s | 1.7 s (1 worker), ~0.5 s (12 workers) |
| 1024-node grid, 100 routes, 10–30 stops | ~25 h per 100 gens (estimate) | ~10 s/gen with 12 workers, so ~17 min per 100 gens (measured over 10 gens) |

- **Scaling**: run time is roughly linear in the number of generations. About half of the time per generation is serial (operators and sorting), so more than ~12 cores helps a single run little.
- **Cloud**: worthwhile mainly for running many seeds or instances in parallel. GPUs don't help this code.
  - Best options: a university HPC cluster (usually free) or student cloud credits.
  - Rough estimate: 10 seeds × 1000 generations on 1000 nodes is about 340 core-hours, roughly $10–20 on-demand or $3–8 on spot instances (approximate; check current pricing).

## 7. Known limitations and open next steps

**Not implemented.** Each of these was proposed to the user and not yet requested:

1. **Route-length weakness**: investigated (`--operators`, `--restrict-init`, `docs/demand_guided_operators.md`). The result is negative: demand-gain stop selection gives no measurable gain. Open:
   - the default is now `random` (equivalent quality, about 12% faster on Mumford3); `demand` remains an option;
   - gain per minute of added route time;
   - `p_random` sensitivity.
2. **Generation budget, convergence and population size**: measured in `docs/convergence.md` (`tools/convergence.py`, fixed HV reference, every generation's front saved).
   - Mandl: the 50-generation HV gain first falls below 0.1% at generation 259 and stays there from 725. 200 generations give 99.1% of the final HV, and multiple seeds beat one long run at the extremes.
   - Mumford3: pop 100 × 4000 vs pop 200 × 2000 generations, 2 seeds each (400k offspring per run). Pop 200 is not better at equal evaluations: pop 100's median HV is 0.5–1.9% higher at every checkpoint and its extremes are better. Pop 200 keeps a larger and steadier front; pop 100's HV drops in about 17% of generations once its front fills the population.
   - The 0.1% criterion is unreliable on Mumford3: it depends on the reference point and on HV dips. Growth falls under 0.1% per 50 generations at about 400k offspring.
   - All four 400k runs dominate both published extremes of John et al. 2014 (29.50 @ 6320 and 2301 @ 36.12). Best ATT 28.367 and best TRT 2020. At their 40k-per-run budget our best ATT is level (29.42–29.78) but best TRT is behind (2579–2611).
   - Mumford3 HV reference now (45.4944, 7536.10), which covers every front point of every run; the widened (38.1715, 5013.80) covers all runs before the long ones.
3. **Early stopping** (`--patience`) based on hypervolume stagnation.
4. **Multi-seed batch script**: partly done. `tools/compare_operators.py` runs seeds × operator modes sequentially and reports with one fixed hypervolume reference per instance (`--hv-ref DIR=ATT,TRT`), plus Mann-Whitney U on HV. Still missing: other parameter sweeps and parallel runs of independent seeds.
5. **Checkpointing and resume**: a finished or interrupted run cannot be continued. This matters for long or cloud runs on spot instances.
6. **Mandl operator-end gap**: resolved. The 14.59 at TRT 63 was seed 1; over 10 seeds both operator modes reach 13.480, the published value (`docs/demand_guided_operators.md`).

**Other modelling limits:**
- all-or-nothing assignment: no frequencies, capacities, waiting times or vehicle fleet;
- terminal restrictions are not modelled (hence no Mandl2);
- routes are bidirectional simple paths.

## 8. How to run

```
# quick sanity check (synthetic 5x5 grid city, seconds)
python main.py --synthetic 5x5 --routes 6 --min-len 3 --max-len 8 --gens 5 --seed 1

# Mandl benchmark (regression check with the original operators: seed 1 must give ATT 10.281 @ TRT 177 and TRT 63 @ ATT 14.588)
python main.py --network data/mandl_network.csv --demand data/mandl_demand.txt \
    --coords data/mandl_coords.txt --routes 6 --min-len 2 --max-len 8 --gens 200 --seed 1 --operators random

# operator comparison (multi-seed, fixed hypervolume reference) and unit tests
python tools/compare_operators.py run --name mandl --routes 6 --min-len 2 --max-len 8 --gens 200 --seeds 1-10 --out results/compare/mandl
python tools/compare_operators.py report results/compare/mandl
python -m unittest discover tests

# Mumford3, all cores
python main.py --network data/mumford3_network.csv --demand data/mumford3_demand.txt \
    --coords data/mumford3_coords.txt --routes 60 --min-len 12 --max-len 25 --gens 500 --workers 0
```

Results are written to `results/` (or `--out DIR`).
