# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

NSGA-II for the Transit Network Design Problem (TNDP), written for a thesis. Python + `numpy`; `scipy` is optional (compiled Dijkstra for evaluation, pure-Python fallback otherwise) and `matplotlib` is optional (plots are skipped with a notice if missing). No build step, no linter config; unit tests (stdlib `unittest`, no pytest) in `tests/`.

## Commands

```
# quick sanity run (synthetic grid city, seconds)
python main.py --synthetic 5x5 --routes 6 --min-len 3 --max-len 8 --gens 5 --seed 1

# benchmark instances (data/<name>_network.csv + _demand.txt + optional _coords.txt)
python main.py --network data/mandl_network.csv --demand data/mandl_demand.txt \
    --coords data/mandl_coords.txt --routes 6 --min-len 2 --max-len 8 --gens 200 --seed 1

# re-convert the upstream benchmark files (github.com/RenatoArbex/TransitNetworkDesign)
python tools/convert_arbex.py <source_folder> data

# unit tests (demand gain, guided extension, network helpers)
python -m unittest discover tests

# random-vs-demand operator experiment (multi-seed, fixed HV reference); see docs/demand_guided_operators.md
python tools/compare_operators.py run --name mandl --routes 6 --min-len 2 --max-len 8 --gens 200 --seeds 1-10 --out results/compare/mandl
python tools/compare_operators.py report results/compare/mandl

# equity objective f3 (3 objectives); see docs/equity_objective.md
python main.py --network data/mandl_network.csv --demand data/mandl_demand.txt \
    --routes 6 --min-len 2 --max-len 8 --gens 300 --seed 1 --objectives att,trt,equity
python tools/equity_experiment.py ref|run|report ...   # R_ref, multi-seed runs, report + plot

# Arequipa (real city, data/arequipa); see docs/arequipa_evaluator.md
python main.py --city arequipa --access tobler --gens 20 --seed 1 --workers 0
python tools/arequipa_report.py evaluate|timing          # today's network / run time
python tools/import_arequipa.py ../../SCRIPTS/graph_construction   # re-import after graph_construction changes
```

- `--seed` omitted → a random seed is drawn and printed so the run can be reproduced.
- Outputs go to `--out` (default `results/`, gitignored): `pareto_front.csv/json`, `history.csv`, `pareto_front.png`, `convergence.png`, `route_maps.png`.
- `--workers N` (0 = all cores) evaluates offspring in parallel; results are identical to `--workers 1`.
- Timings at pop 100 with scipy: Mandl 200 gens ~15 s; Mumford3 ~1.7 s/gen (1 worker), ~0.5 s/gen (12 workers); 1024-node synthetic grid with 100 routes ~10 s/gen (12 workers).
- `--objectives att,trt,equity` adds f3 (`tndp/equity.py`); default `att,trt` must stay bit-identical to the 2-objective code (the regression check below covers it). `--equity worst20` (default, the adopted equity objective: mean accessibility of the worst-served share `--worst-q` (default 0.2) of the population, maximised), `theil` (minimised), `log` (f3_log = mean log accessibility, maximised) or `atk2` (Σ p_z/A_z, minimised); maximised measures enter NSGA-II negated (`MEASURES` in `tndp/equity.py`). `make_spec`/`EquitySpec` also default to worst20, but `tools/equity_experiment.py` variant names keep a bare `3obj` = Theil (the stored runs use that name). `--beta` (default ln 2 / demand-weighted median street time), `--guard` (default 0.9 with theil, off otherwise; 0 = off): mean accessibility ≥ guard × that of R_ref, read from `data/<name>_equity_ref.json` (built by `tools/equity_experiment.py ref`; Mandl and Mumford0 exist). All four measures and Abar are computed for every solution; the reported `worst20` is always at q = 0.2 (with `--worst-q` ≠ 0.2 the optimised value is an extra `worst_q<q>` column). Extra outputs: f3_theil/f3_log/f3_atk2/Abar/worst20 columns, `zone_contributions.csv` (contributions of the optimised measure, sum to it), `equity_tradeoff.png`.
- `--operators {random,demand}` (default `random`) selects how stops are added to routes; `demand` is a documented option that showed no measurable gain (`docs/demand_guided_operators.md`); `--p-random` (default 0.2) is the share of uniform picks in demand mode. `--restrict-init` (off by default; `NSGA2Config.restrict_init`) draws demand-mode initial routes only from OD pairs whose shortest path already has `min_len`–`max_len` stops. It is a no-op on Mandl, where every path has ≤ 7 stops, and hurts Mumford3. `random` is the original operator set and must stay bit-identical to it.
- Verify changes with a short Mandl run. Regression check: `--operators random --seed 1 --routes 6 --min-len 2 --max-len 8 --gens 200` on Mandl gives best ATT 10.281 at TRT 177 and best TRT 63 at ATT 14.588 (front of 48) — performance-only changes must reproduce this exactly. Demand mode has no frozen reference yet beyond the values in `docs/demand_guided_operators.md`.
- `--city NAME` (folder `data/NAME/` with `city.json`) replaces `--network/--demand`; route constraints default to the city's (Arequipa 153 routes, 3–23 zones). `--od NAME` picks the O-D matrix (default `v1_central`; ensemble members by name, must match the manifest's SHA-1, which hashes LF text). `--access none|flat|tobler` (default none, city only) adds the zone's walk to its stop at both ends of every trip, in ATT and in A_z; with a city, p_z = census population. β stays the street-time default, so it is the same for every access mode. Today's network (`City.existing_routes`) is infeasible: 4 unserved zones, 16 duplicate routes. A 400k run through `main.py` would cache ~6–7 GB (no `--cache-limit` there).
- Literature route parameters per instance (routes / min / max stops) are in `data/README.md`. Mandl 6 routes, 2–8; Mumford0 12, 2–15; Mumford1 15, 10–30; Mumford2 56, 10–22; Mumford3 60, 12–25.

## Architecture

The generic NSGA-II core and the problem-specific parts are deliberately separated:

- `tndp/network.py` — `TransitNetwork`: undirected street graph (`adj[u][v] = time`), demand matrix (diagonal zeroed), `sym_demand` (upper-triangular D + Dᵀ, used to sample OD pairs ∝ demand), and all-pairs Dijkstra (`dist`, `shortest_path`). `load_network` auto-detects edge-list vs travel-time-matrix format and checks that network/demand/coords sizes match.
- `tndp/evaluation.py` — `evaluate(routes, ...)` → `Evaluation` (ATT, TRT, violation, d0/d1/d2/d_un). Passenger assignment is Dijkstra on a **route-expanded graph** (nodes = (route, stop) plus stop nodes; boarding costs the transfer penalty, alighting is free; ties broken by fewer transfers). This is ~90% of run time. Two implementations that must agree: `_assign_scipy` (scipy csgraph, tie-break via a tiny eps per boarding/alighting, transfers counted by pointer jumping on the predecessor tree) and `_assign_python` (reference). All constraints are folded into one scalar `violation` (0 = feasible).
- `tndp/operators.py` — chromosome is `RouteSet = list[list[int]]` (each route a simple path, operated both ways). Initialisation, Mumford (2013) crossover, four mutations (`MUTATIONS` dict: grow_shrink, reroute, replace_route, exchange_tails), and `repair`. The operator mode lives on `RouteConstraints` (`operators`, `p_random`, `restrict_init`, `guided`), so every operator sees it via `c`. In demand mode every terminal extension (padding in `fit_length`, grow, repair of short routes) goes through `pick_extension`/`demand_gain`, which use a `direct_pairs` matrix of the route set (pairs sharing a route); random mode must keep the exact original RNG call sequence, so new behaviour goes in `if c.guided` branches, never by changing the random path. **Every offspring passes through `repair`**, which enforces length bounds, removes duplicates/cycles, refills to `n_routes`, covers missing nodes and connects components — operators may produce invalid sets and rely on it.
- `tndp/equity.py` — f3 = population-weighted Theil index (`measure="theil"`) or f3_log = (1/P) Σ p_z ln A_z (`measure="log"`, maximised, so the objective is −f3_log) of A_z = Σ_k O_k exp(−β τ_zk), τ = the assignment's passenger times (incl. transfer penalty), p = row sums and O = column sums of demand (identical on the symmetric benchmark matrices). `make_spec` builds an `EquitySpec` (β, p, O, Ā_ref recomputed from R_ref with that β, guard); `evaluate(..., equity=spec)` adds f3 and the guard shortfall to `violation`; without a spec nothing changes and `Evaluation.objectives` stays (ATT, TRT).
- `tndp/nsga2.py` — `NSGA2Config` + `NSGA2.run()` → `(population, front)`. Deb's constrained domination, crowding distance, elitist (μ+λ) survival where duplicate route sets are pushed behind unique ones. Offspring are generated first, then evaluated as a batch (`_evaluate_all`), optionally in a `multiprocessing` pool whose workers get the network once via an initializer; evaluation uses no RNG, so worker count doesn't affect results. Evaluations are cached by the canonical route set (`Individual.key`, a `cached_property` — don't mutate an Individual's routes in place). The constructor rejects configs where `n_routes * max_len - (n_routes - 1) < n` (no feasible route set can exist).
- `tndp/plots.py` — matplotlib (Agg). Uses a fixed colour palette (`SERIES`, surface `#fcfcfb`); above `MAX_ROUTES_DRAWN = 12` routes the route map switches from per-route lines to a routes-per-link load map. Node layout comes from coords if given, otherwise classical MDS on travel times.
- `tndp/city.py` — `load_city(city, od, access)` → `City` (net with `access`, census population, flat/Tobler walks, districts, today's routes, route constraints). `TransitNetwork.access` (None on benchmarks) is added by `evaluation.passenger_times`, which `evaluate` and `equity.mean_accessibility` use; with `access=None` it is exactly `assign_passengers`, so benchmarks stay byte-identical.
- `main.py` — argparse CLI; wraps loading/config errors into `error: ...` exits; writes results and calls `save_all_plots`.

## Conventions and gotchas

- Node ids are **0-based** everywhere (files and code). `data/mandl_literature_solutions.txt` is the one exception (1-based, as published).
- Hypervolume in `history.csv` uses a per-run reference point (1.1 × worst objectives of the first feasible generation), so those HV values are **not comparable across runs**. For comparisons use a fixed reference: `tools/compare_operators.py report --hv-ref` or `tools/convergence.py --analyze/--compare --hv-ref`. Current points: Mandl (16.3474, 249.70); Mumford3 (45.4944, 7536.10), which covers every front point of every run so far. Older Mumford3 points (36.6586, 4496.80) and (38.1715, 5013.80) appear in earlier reports; see `docs/convergence.md`. `tools/convergence.py` saves every generation's front (`fronts.json`) so curves can be rescored, and bounds the evaluation cache (`--cache-limit`, results unchanged); an unbounded 400k-evaluation Mumford3 run needs about 4–5 GB.
- Equity (Mandl, 10 seeds, `docs/equity_objective.md`): f3 conflicts with ATT at fixed TRT and strongly with TRT; the guard removes the operator end (TRT < 75 fails 0.9); low f3 is reached by levelling *down* the best-served zones (min-f3 networks: Ā 0.92–0.93, worst20 0.98–1.00 × R_ref), so report worst20 next to f3. f3_log (`--equity log`, section 6) is monotone but on Mandl/Mumford0 it is ≈ ln Ā (ρ ≥ 0.999): no conflict with ATT at fixed TRT, best-f3_log network ≈ best-ATT network, worst20 not lifted (0.98–1.02 × R_ref); of the four measures at pop 200 (section 7) only `worst20` lifts the worst-served 20% in every seed (+2.4–4.4%, ≤ 1.5% ATT–TRT HV cost), and only Theil conflicts with ATT at equal TRT, so worst20 became the default (section 9: monotone, no guard needed; weak conflict with ATT, 1–8 trade-off networks per seed; q 0.1/0.3 sensitivity in 9.1, q = 0.2 the only share lifting worst10/20/30 together on both instances); the log 3-D HV reference is `hv3_log` (third objective −f3_log, ideal from `accessibility_upper_bound`). 3-D HV uses normalised objectives, ideal (LB_ATT, MST, 0) → 0 and the covering reference stored as `hv3` in `data/<name>_equity_ref.json` → 1. The 3-objective front fills pop 100 by about generation 30.
- `python tools/verify_mandl.py` re-evaluates the 8 Mandl route sets of Mumford (2013) Table III and must reproduce all published ATT/TRT/d0–d_un within 0.005 (e.g. best-passenger ATT 10.57/10.27/10.22/10.17 for 4/6/7/8 routes) — run it after any change to `evaluation.py`. Details, sources and definition comparison: `docs/mandl_verification.md`. When citing "Mumford's Mandl result", say which table: Table III (long runs: 10.27 @ 221, 13.48 @ 63) and Table IV (200 gens: 10.33 @ 224, 15.13 @ 63) differ.
- Route length (Mumford3, 10 seeds): 86% of front routes sit at exactly `min_len` with `--operators random`, and 87% with `demand`, which is no better than random on any metric (HV p = 0.97). `--restrict-init` lowers this to 76%, but pushes the front to higher TRT and lowers HV by 4.8% (p = 0.0005); its OD pairs (≥ `min_len`-stop paths) carry only 0.6% of Mumford3 demand, so it is off by default. See `docs/demand_guided_operators.md` before changing these operators.
- The old Mandl "operator-end gap" (14.588 at TRT 63) is specific to seed 1; over seeds 1–10 both modes reach the published 13.480. Don't cite the seed-1 value as the method's operator-end result.
- Line endings are mixed: `main.py` is CRLF in the working copy, `README.md` is LF. Preserve the existing ending when rewriting a file (Python on Windows writes CRLF in text mode; use `newline=` explicitly), and use `encoding="utf-8"` when reading files with non-ASCII characters.
