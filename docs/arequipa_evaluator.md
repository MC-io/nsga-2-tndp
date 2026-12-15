# Arequipa evaluator

The optimizer now loads the real-city instance of Arequipa (Peru) built by the graph_construction repository. It can add the walking time between a zone and its stop at both ends of every trip. Using the same evaluation code, it scores today's network. This document covers the instance, the model choices, today's network under three access modes, the worst-served zones, and the run time. **No optimization results are reported**: the only run is a 20-generation smoke test with one seed.

**Summary**
- **Benchmarks are unchanged.** With default flags, Mandl (2 objectives, seed 1, 200 generations) and Mumford0 (3 objectives, seed 2, 30 generations) give byte-identical `pareto_front.csv/json`, `zone_contributions.csv` and `history.csv` (apart from the timing column) to the previous commit. `tools/verify_mandl.py` and all unit tests pass.
- **Today's network is infeasible under the optimizer's constraints.**
  - 4 zones are not served (47, 95, 111, 112; 23,968 people, 3.18% of trips).
  - 16 routes duplicate another route's zone sequence.
  - ATT is 43.20 min without access, 48.21 with flat access and 48.42 with Tobler access. TRT is 21,016 min (19,226 without the duplicates).
- **Walking access adds about 5 min to ATT and lowers worst20 by 12–13%.** Slope (Tobler instead of flat) accounts for only 0.22 min of ATT and 0.6% of worst20.
- **Slope does not change who is worst-served.** The worst-served 20% is the same 34 zones under none, flat and Tobler. **0 zones are in the worst 20% only because of slope.** Among the 25 worst-served zones, only one pair of neighbouring ranks swaps between flat and Tobler.
- **The worst-served zones are mostly in the northwest periphery.** Of the 25 worst-served zones, 10 are in Cerro Colorado and 5 in Yura; the 4 unserved zones are among them.
- **Run time.** One evaluation takes 22 ms, and one generation at pop 100 takes 2.8 s on 1 worker (Mumford3: 1.7 s). A 400k-offspring run is estimated at **about 3.2 h on 1 worker, or about 1.1 h with 12 workers**. With 12 workers the serial operators (0.70 s per generation) take about 70% of the time. Through `main.py` the evaluation cache would need about 6–7 GB (see section 6).

## 1. Instance and provenance

`python tools/import_arequipa.py ../../SCRIPTS/graph_construction` copies the files byte for byte into `data/arequipa/`. It also writes `city.json` (file names, defaults, district names) and `README.md` (source commit and SHA-1 of every file).

- **Source:** graph_construction `main` at commit `3dd5a4d519a9e60e3c0ec25a1ace7ae26d126541` (the merge of the O-D matrix PR). The pull was already up to date.
- `.gitattributes` marks `data/arequipa/**` as `-text`, so git never changes line endings and the recorded hashes stay valid on any checkout.

| File | Content | Used for |
|---|---|---|
| `zones_coarse.json` | 125 zones: district (INEI code), census 2017 population (1,022,292 in total), walk from the zone's blocks to its stop (`mean_walk_min` flat at 5 km/h, `mean_walk_tobler_min` with slope) | nodes, p_z, access times |
| `graph_coarse.json` | 293 undirected links, bus in-vehicle minutes (PMUS speed 7.3 km/h) | street graph |
| `routes_existing_coarse_final.json` | today's network: 153 simple routes from 126 lines, 3–23 zones (mean 12.1) | evaluation of today's network |
| `od_v1_central.json`, `od_v1_central_demand.txt` | O-D matrix v1 (2017 base), 125 × 125, 98,010 public-transport trips/h, AM peak | demand |
| `od_v1_ensemble.json` | manifest of the 44 ensemble members and the sensitivity variant | names and SHA-1 checks |
| `walk_links_coarse.json` | walking between neighbouring zones | not used yet |

The loader checks the data:
- zone ids are 0–124 in order;
- the demand matrix matches the zone count;
- every pair of consecutive zones on an existing route is a link of the graph (all 153 routes pass, and their link times sum to the file's `time_min` within 0.006 min);
- the O-D file matches the manifest's SHA-1.

**Intrazonal trips.** 10,000.6 trips/h (10.2%) are on the diagonal of the O-D matrix. `TransitNetwork` drops them, as it does for every instance, so the optimizer sees 88,009.3 trips/h.

## 2. Usage

```
python main.py --city arequipa [--od v1_central] [--access none|flat|tobler] [--objectives att,trt,equity] ...
python tools/arequipa_report.py evaluate          # today's network, sections 4-5
python tools/arequipa_report.py timing            # section 6 (pop 100, 20 generations, seed 1, 12-worker pool)
```

- `--city NAME` reads `data/NAME/city.json`; a folder path also works. `--routes`, `--min-len` and `--max-len` default to the city's values: **153 routes, 3–23 zones**, which is today's route count and today's range of zones per route. All three can be overridden. Every zone must be served, because coverage is already a constraint of the evaluation.
- `--od NAME` selects an O-D matrix by name. The default is `v1_central`. For an ensemble member such as `v1_beta1.35_draw03`, the loader looks for `od_v1_beta1.35_draw03_demand.txt` in the city folder. A path to a `*_demand.txt` file also works.
  - A matrix listed in the manifest must match its SHA-1, or loading stops with an error.
  - The members are not committed in graph_construction. Build them there with `python od/build_od.py`, which needs the ESCALE school file, and copy them in. If a member is missing, the error message says this.
- `--access` (default `none`) applies only with `--city`.
- With `--city`, the equity objective uses census population as p_z.

## 3. Model choices

**Walking access.** With `--access flat|tobler`, the trip time from o to d is a_o + in-vehicle time + 5 min × transfers + a_d. The access times a_z are the zone's `mean_walk_min` or `mean_walk_tobler_min` (`tndp/evaluation.py: passenger_times`).
- a_o and a_d are the same whatever itinerary is chosen, so access does not change route choice, transfers or d0/d1/d2/d_un. It shifts each O-D pair's time by a constant.
- The shifted time enters ATT and the τ_zk of the accessibility A_z, and so worst20 and the diagnostic measures.
- With `--access none`, or on any benchmark, `net.access` is `None` and the evaluation is exactly the previous one.

**Population and opportunities.**
- p_z is the census population of the zone, not the benchmark proxy (trips produced). worst20 then means "the worst-served 20% of the *people*", as defined. For comparison, with the trip proxy today's worst20 would be 6,934 / 6,096 / 6,060 for none / flat / Tobler, against 6,649 / 5,840 / 5,806 with census population.
- O_k = trips attracted to zone k, the column sums of the O-D matrix. These are the column sums after the diagonal is dropped, so intrazonal trips are not counted as opportunities. Since A_z already excludes k = z, this only matters through other zones' O_k.

**β.** The existing default is used: ln 2 / the demand-weighted median street shortest-path time = ln 2 / 31.411 min = **0.02207 per min**.
- It depends only on the street graph and the demand, so it is **the same for all three access modes**, and their accessibilities can be compared directly.
- It is 2.7 times flatter than the gravity model's own β (0.0594 per min, calibrated to the PMUS mean trip time of 34 min). An opportunity 31 min away counts 0.50 here, against 0.16 in the O-D model.

## 4. Today's network

`routes_existing_coarse_final.json`, evaluated with the optimizer's code: transfer penalty 5 min, O-D `v1_central`, census population, β = 0.02207.

| Access | ATT (min) | TRT (min) | d0 % | d1 % | d2 % | d_un % | worst20 | Ā | Theil | f3_log | atk2 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| none | 43.195 | 21,016.48 | 59.01 | 31.33 | 5.62 | 4.05 | 6,649.3 | 19,893.9 | 0.1303 | −∞ (9.7938) | ∞ (67.32) |
| flat | 48.205 | 21,016.48 | 59.01 | 31.33 | 5.62 | 4.05 | 5,839.6 | 17,908.5 | 0.1333 | −∞ (9.6837) | ∞ (76.28) |
| Tobler | 48.424 | 21,016.48 | 59.01 | 31.33 | 5.62 | 4.05 | 5,806.4 | 17,848.7 | 0.1343 | −∞ (9.6793) | ∞ (76.70) |

- **ATT** is the mean over served trips.
  - Flat access adds 5.01 min. Its demand-weighted mean over all trips is 5.10 min (both ends); the served trips have slightly shorter walks.
  - Tobler adds another 0.22 min.
  - The mean access is 2.89 min (flat) and 3.08 min (Tobler) per zone and trip end, and 2.64 / 2.80 min population-weighted.
- **d_un 4.05%** is the 3.18% of trips to or from the 4 unserved zones, plus 0.87% that need 3 or more transfers.
- **worst20** falls by 12.2% with flat access and 12.7% with Tobler. Ā falls by 10.0% and 10.3%. Theil rises slightly, because a long walk hurts the already badly served zones relatively more.
- **f3_log and atk2 are −∞ and ∞**, because 4 populated zones have A_z = 0. The values in brackets are over the 121 served zones. Any route set that serves every zone, as the optimizer's feasible ones do, has finite values.

**Today's network breaks two constraints** (violation 16.06):

- **4 zones are not on any route.** Together they hold 23,968 people, and about 2,800 trips/h (3.18%) start or end there.

| Zone | District | Population | Trips out / in per h | Links | Walk flat / Tobler (min) |
|---|---|---|---|---|---|
| 47 | Cerro Colorado | 6,046 | 545.8 / 115.8 | 5 | 3.16 / 3.24 |
| 95 | Socabaya | 9,326 | 809.1 / 566.8 | 4 | 2.31 / 2.52 |
| 111 | Yura | 6,682 | 514.0 / 59.9 | 1 | 12.08 / 13.92 |
| 112 | Yura | 1,914 | 180.8 / 22.8 | 2 | 3.39 / 3.40 |

- **16 duplicate routes.** These are 16 routes whose coarse zone sequence (in either direction) equals another route's: different lines that the coarsening maps onto the same zones. They count in TRT (21,016 min with them, 19,226 without) but cannot change any passenger time. The optimizer's `repair` would remove them, so they are a property of the coarse instance rather than of the real network. graph_construction may want to merge them, or keep them and give them a frequency once frequencies are modelled.

**Observation, not a result.** Randomly initialised feasible route sets already reach a lower ATT than today's network at about the same TRT, after a couple of generations.
- After 2 generations (`--access tobler`, 3 objectives, seed 1), the best-ATT network has ATT 45.21 at TRT 20,797, against today's 48.42 at TRT 21,016.
- This is one seed of a smoke run, and today's network is infeasible, so it is not a comparison. Part of the gap is expected: the optimizer's routes are free paths on the coarse graph, while today's routes keep the geometry of real lines.
- Comparing optimized networks with today's needs the usual 10 seeds at an equal budget.

## 5. Worst-served zones under Tobler access

Zones are ranked by A_z under Tobler access (today's network). "In worst 20%" means the zone holds part of the population taken from the bottom up to 20% of the total (204,458 people): 34 zones, 207,334 people, with the last zone only partly inside. `*` = not served (A_z = 0).

| Rank | Zone | District | Population | Walk flat (min) | Walk Tobler (min) | A_z Tobler | A_z flat | Rank flat | Worst 20% flat | Worst 20% Tobler |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 47 * | Cerro Colorado | 6,046 | 3.16 | 3.24 | 0 | 0 | 1 | yes | yes |
| 2 | 95 * | Socabaya | 9,326 | 2.31 | 2.52 | 0 | 0 | 2 | yes | yes |
| 3 | 111 * | Yura | 6,682 | 12.08 | 13.92 | 0 | 0 | 3 | yes | yes |
| 4 | 112 * | Yura | 1,914 | 3.39 | 3.40 | 0 | 0 | 4 | yes | yes |
| 5 | 44 | Cerro Colorado | 2,306 | 9.43 | 9.75 | 797.5 | 804.5 | 5 | yes | yes |
| 6 | 110 | Yura | 1,607 | 11.63 | 11.48 | 1,539.9 | 1,538.7 | 6 | yes | yes |
| 7 | 46 | Cerro Colorado | 2,503 | 4.09 | 4.48 | 2,870.1 | 2,902.0 | 7 | yes | yes |
| 8 | 104 | Uchumayo | 1,874 | 3.69 | 4.10 | 3,518.8 | 3,554.0 | 8 | yes | yes |
| 9 | 45 | Cerro Colorado | 4,443 | 5.60 | 6.06 | 3,655.3 | 3,699.4 | 9 | yes | yes |
| 10 | 99 | Socabaya | 6,237 | 2.74 | 2.74 | 4,087.4 | 4,092.0 | 10 | yes | yes |
| 11 | 29 | Cerro Colorado | 8,225 | 2.66 | 2.74 | 4,130.3 | 4,145.8 | 11 | yes | yes |
| 12 | 108 | Yura | 9,102 | 8.72 | 9.00 | 4,592.1 | 4,629.6 | 12 | yes | yes |
| 13 | 102 | Uchumayo | 6,744 | 2.48 | 2.51 | 4,914.9 | 4,925.5 | 13 | yes | yes |
| 14 | 30 | Cerro Colorado | 9,743 | 2.62 | 2.72 | 5,109.0 | 5,130.5 | 14 | yes | yes |
| 15 | 72 | Mollebaya | 4,253 | 5.56 | 5.89 | 5,151.5 | 5,194.6 | 15 | yes | yes |
| 16 | 103 | Uchumayo | 5,095 | 3.51 | 4.23 | 6,267.4 | 6,374.3 | 16 | yes | yes |
| 17 | 54 | Jacobo Hunter | 3,043 | 8.91 | 9.67 | 6,383.6 | 6,497.3 | 18 | yes | yes |
| 18 | 49 | Characato | 7,694 | 2.45 | 2.50 | 6,392.3 | 6,406.7 | 17 | yes | yes |
| 19 | 98 | Socabaya | 5,153 | 2.24 | 2.23 | 6,551.9 | 6,557.1 | 19 | yes | yes |
| 20 | 109 | Yura | 12,489 | 2.81 | 3.01 | 6,680.0 | 6,722.2 | 20 | yes | yes |
| 21 | 61 | Mariano Melgar | 5,927 | 2.55 | 3.20 | 7,051.5 | 7,161.2 | 21 | yes | yes |
| 22 | 33 | Cerro Colorado | 9,221 | 3.52 | 3.57 | 7,152.6 | 7,171.6 | 22 | yes | yes |
| 23 | 28 | Cerro Colorado | 3,855 | 2.46 | 2.60 | 7,182.1 | 7,218.0 | 23 | yes | yes |
| 24 | 32 | Cerro Colorado | 6,535 | 2.18 | 2.33 | 7,213.6 | 7,251.8 | 24 | yes | yes |
| 25 | 27 | Cerro Colorado | 7,142 | 2.83 | 2.99 | 7,344.5 | 7,385.4 | 25 | yes | yes |

**In the worst 20% only because of slope (Tobler but not flat): 0 zones.** No zone is in the flat group but not the Tobler group either. The group is also identical with no access at all.

**Why slope changes so little here:**
- The access times are short walks inside a zone to that zone's own stop. Tobler adds 0.19 min per zone on average (0.17 min population-weighted). The extra is more than 0.5 min in only 14 zones and more than 1 min in 2: zone 111 (+1.84, unserved anyway) and zone 81 (+1.05).
- At β = 0.022, one extra minute at one end lowers A_z by 2.2%. The spread of A_z between the worst-served zones and the 20% boundary is set by in-vehicle distance and transfers, and is much larger.
- The 25 worst-served zones are the same set, in nearly the same order, under all three modes. The only swap is zones 54 and 49 (ranks 17 and 18). Zone 54 (Jacobo Hunter) has a long walk that slope lengthens more than any other in the list apart from the unserved zone 111 (8.91 → 9.67 min).

So, **with these access times**, slope does not explain who is worst-served. It does not follow that slope is unimportant for the hillside peripheries. The zone-level mean walk hides the worst blocks inside a zone, and the Tobler walk to a stop on another zone (`walk_links_coarse.json`, not used) is where slopes would weigh more.

## 6. Run time

`tools/arequipa_report.py timing`: one NSGA-II run with 2 objectives, pop 100, 20 generations, seed 1, `--access none`, 1 worker, with the evaluation timed separately. A batch of evaluations then runs in a 12-process pool on the final population's route sets. Machine: 12 logical cores, scipy assignment.

| Quantity | Value |
|---|---|
| One evaluation of today's network (153 routes, 1,853 route stops) | 31.9 ms (31.8 flat, 31.6 Tobler: access costs nothing) |
| One evaluation during the run (mean of 2,078) | 21.6 ms |
| Initial population (generation 0, incl. 100 evaluations) | 3.1 s |
| One generation, 1 worker | 2.83 s: about 2.16 s evaluation + 0.70 s operators (selection, crossover, mutation, repair, sorting) |
| Evaluation in a 12-process pool | 3.06 ms per route set (7.0× speed-up) |
| Smoke run | 59.8 s; all 100 initial route sets feasible; front of 31; best ATT 39.56, best TRT 10,349 after 20 generations (front still moving fast) |

**Estimate for 400k offspring** (the Mumford3 budget, 4,000 generations at pop 100):
- 1 worker: 4,000 × (0.70 + 100 × 0.0216) s ≈ **3.2 h**.
- 12 workers: 4,000 × (0.70 + 100 × 0.0031) s ≈ **1.1 h**.

For comparison, Mumford3 takes 1.7 s per generation on 1 worker and 0.5 s on 12.

Caveats on the estimate:
- **The serial operators dominate once evaluation is parallel** (0.70 of about 1.0 s per generation). Each repair handles 153 routes, so more workers help little beyond 12. Speeding up `repair` and the operators is where time would be gained.
- **Route sets change during a run.** The 20-generation route sets are near random initialisation, and TRT is already falling (16,305 → 10,349). Shorter networks probably evaluate faster, so the estimate is more likely high than low. 3 objectives add the accessibility computation (a 125 × 125 exponential, small next to the assignment).
- **Memory.** One cached evaluation of an Arequipa route set takes about 16 KB (the key alone is 153 tuples of zone ids). `main.py` keeps every evaluation, so a 400k run would hold about 6–7 GB. Long runs should go through `tools/convergence.py`, which has `--cache-limit` but no `--city` yet, or get the same bound in `main.py`. Neither change is made here.

## 7. Problems found

1. **The manifest's SHA-1 values hash the text with LF endings, but the files on disk have CRLF** (Windows). The raw SHA-1 of `od_v1_central_demand.txt` is `66fc0496…`, while the manifest lists `14340600…`. `tndp.city` normalises CRLF to LF before comparing, and `data/arequipa/README.md` records the raw hashes of the copied bytes. Hashing the bytes as written in graph_construction would avoid the ambiguity.
2. **`od_v1_central` is identical to the ensemble member `v1_beta1_draw00`** (same SHA-1). This is probably intended (multiplier 1, draw 0), but it means the ensemble has 43 matrices that differ from the central one, not 44.
3. **The ensemble members are not in git.** Rebuilding them needs the ESCALE `Padron.dbf`. Their manifest hashes make a rebuild verifiable, and the loader checks them.
4. **Today's network is infeasible as an optimizer solution:** 4 unserved zones and 16 duplicate routes (section 4). It can be evaluated and reported, but not used as-is as a reference route set (`--guard` with `--equity-ref`) or seeded into a population without repair.
5. **Tobler access is block → stop and is used at both ends.** `mean_walk_tobler_min` is the population-weighted walk from the blocks to the zone's stop. At the destination the walk is stop → block, which runs the other way on a slope, and should be weighted by where trips end, not by population. graph_construction has neither the reverse direction nor an attraction weighting. The error is at most the uphill/downhill asymmetry of a walk of a few minutes, but it is systematic for hillside zones: arriving home means walking uphill.
6. **10.2% of the trips are intrazonal** and are dropped, as on every instance. If the thesis reports ridership, report 88,009 trips/h as the modelled total, not 98,010.
7. **f3_log and atk2 are infinite for any route set that leaves a populated zone unserved** (A_z = 0). They are diagnostics, and feasible solutions serve every zone, so this affects only today's network.
8. **Memory for long runs through `main.py`** (section 6).

## 8. Code

- `tndp/city.py` (new): `load_city(city, od, access)` returns a `City` with the `TransitNetwork`, census population, flat and Tobler walks, districts and their names, today's routes and the route constraints. O-D matrices are resolved by name or path and checked against the manifest (`text_sha1`, `manifest_hashes`).
- `tndp/network.py`: `TransitNetwork(..., access=None)` stores the validated access times (shape n, finite, ≥ 0).
- `tndp/evaluation.py`: `passenger_times` = `assign_passengers` plus a_o + a_d (unchanged without access); `evaluate` uses it.
- `tndp/equity.py`: `make_spec(..., population=None)` replaces the trip proxy p_z; `mean_accessibility` (the guard's Ā_ref) uses the same access and population.
- `main.py`: `--city`, `--od` and `--access`. Route constraints default to the city's values, and the run prints which O-D matrix and access mode are used and the β value.
- `tools/import_arequipa.py` (new): copies the files and writes `city.json` and the provenance README.
- `tools/arequipa_report.py` (new): `evaluate` (sections 4–5, `results/arequipa/evaluate.json`) and `timing` (section 6).
- `tests/test_city.py` (new, 10 tests):
  - access at both ends and its exact effect on ATT and Ā;
  - unchanged transfer shares;
  - zero access is identical to no access;
  - the population override;
  - the Arequipa loader;
  - O-D name resolution, SHA-1 mismatch and the CRLF normalisation.
