# Arequipa evaluator

The optimizer loads the real-city instance of Arequipa (Peru) built by the graph_construction repository and scores today's network with the same evaluation code. This document covers the instance, the model choices, today's network under three walking modes with equity over zones and over census blocks, who is worst-served and how much of that is slope, and the run time and memory of a long run. **No optimization results are reported**: the only runs are short smoke and timing runs with one seed.

This is the second version. Changes from the first, as decided after its review:
- worst20 keeps weighting by census population.
- **β is now the O-D model's calibrated value, 0.059429 per min** (`--beta median` gives the old ln 2 / median street time, 0.02207). Both are reported.
- **Today's network drops its 16 duplicate routes: 137 routes**, and Arequipa defaults to 137 routes. The 4 unserved zones stay, and d_un is reported.
- **Tobler direction fixed.** The walk at a trip's destination is now the walk from the stop to the blocks, computed in graph_construction.
- **Equity over census blocks**, with the zone version kept for comparison.
- **The evaluation cache can be bounded** in `main.py` and in `tools/convergence.py`, which now takes `--city`.

**Summary**
- **Benchmarks are unchanged.** With default flags, Mandl (2 objectives, seed 1, 200 generations) and Mumford0 (3 objectives, seed 2, 30 generations, worst20 and Theil with guard) give byte-identical `pareto_front.csv/json` and `zone_contributions.csv`, and `history.csv` identical apart from its wall-clock column, to the previous commit. The Mandl regression gives 10.281 @ 177 and 63 @ 14.588 (front of 48). All 74 unit tests pass.
- **Today's network (137 routes):** TRT 19,226 min; d0/d1/d2/d_un 59.01 / 31.33 / 5.62 / 4.05%; 4 unserved zones (3.18% of trips). ATT is 43.20 min without walking, 48.21 with flat walks and **48.46 with Tobler walks**. The direction fix adds 0.035 min to the first version's Tobler value.
- **worst20 (β = 0.0594, blocks): 635.4 without walking, 444.4 flat, 434.2 Tobler.** Walking lowers it by 30% (12% with the flatter median β), and slope lowers it by another 2.3%.
- **Slope changes who is worst-served only at block level, and only a little.**
  - With zones as units, 0 people are in the worst 20% only because of slope, at either β.
  - With blocks as units, **2,329 people (136 blocks)** are, at β = 0.0594. That is 1.1% of the 204,458-person group, and the same number leave it. At the median β the figure is 835 people (76 blocks).
  - The slope-only blocks have long walks: 4.7 min flat, against 7.3 min uphill to the stop and 7.9 min back.
  - They are mostly in Tiabaya (zone 100: 1,055 people) and Paucarpata (zone 81: 467). The people they displace are mostly in Cerro Colorado.
- **Where the worst-20% blocks are:**
  - Cerro Colorado (61,000–63,000 people), Socabaya (33,000), all of Yura (31,794), Uchumayo and Characato, then Mariano Melgar, Cayma and Alto Selva Alegre.
  - Flat vs Tobler moves about 2,300 people between districts: Cerro Colorado −1,978, Tiabaya +1,048, Paucarpata +637, Socabaya +260, Chiguata −241.
- **Run time and memory (400k offspring, pop 100).**
  - Run time: about 2.9 h on 1 worker and about 1.0 h on 12.
  - Memory: without a cache limit the main process would grow to **6–8 GB**. With `--cache-limit 100000` (the convergence.py default) the peak is 1.5–2.1 GB, and with **20,000 it is 0.36–0.47 GB**, plus about 67 MB per pool worker. 99% of offspring are new route sets, so a limit costs no time. I recommend `--cache-limit 20000` for Arequipa.

## 1. Instance and provenance

`python tools/import_arequipa.py ../../SCRIPTS/graph_construction` copies the files byte for byte into `data/arequipa/`. It also writes `city.json` (file names, defaults, β, district names) and `README.md` (source commit and SHA-1 of every file).

- **Source:** graph_construction `main` at commit `0e7a5a861017d1b6567dffac2fa811ec09f9141e`, the merge of `block-walk-directions` (`98f51aa`). That branch adds the per-block walk back from the stop (section 3).
- **Re-import after the merge:** the import was first made from `98f51aa` on the branch and then rerun from `main`. All 8 copied files were byte-identical, so the SHA-1s did not change, and today's network evaluates to a byte-identical `results/arequipa/evaluate.json`.
- **Rebuild check:** rebuilding graph_construction with that commit changed only `zones_coarse.json` (one new field per zone) and `fine_to_coarse.json` (two new lists). Every other output was byte-identical. The one exception was `stops.html`, where folium draws new random map ids on every run; it was not committed.
- `.gitattributes` marks `data/arequipa/**` as `-text`, so git never changes line endings and the recorded hashes stay valid on any checkout.

| File | Content | Used for |
|---|---|---|
| `zones_coarse.json` | 125 zones: district (INEI code), census 2017 population (1,022,292 in total), population-weighted walks between the zone's blocks and its stops: flat at 5 km/h (`mean_walk_min`), Tobler to the stop (`mean_walk_tobler_min`) and back (`mean_walk_tobler_from_stop_min`) | nodes, p_z, zone walks |
| `fine_to_coarse.json` | 21,931 census blocks: zone, district, population (`block_population`), flat walk, Tobler walk to the stop (`blocks`) and back (`block_tobler_from_stop_min`) | block units of the equity measures |
| `graph_coarse.json` | 293 undirected links, bus in-vehicle minutes (PMUS speed 7.3 km/h) | street graph |
| `routes_existing_coarse_final.json` | today's network: 153 simple routes from 126 lines, 3–23 zones | today's network (137 without duplicates) |
| `od_v1_central.json`, `od_v1_central_demand.txt` | O-D matrix v1 (2017 base), 125 × 125, 98,010 public-transport trips/h, AM peak; `settings.beta` = 0.059429 | demand, β |
| `od_v1_ensemble.json` | manifest of the 44 ensemble members and the sensitivity variant | names and SHA-1 checks |
| `walk_links_coarse.json` | walking between neighbouring zones | not used yet |

The loader checks the data:
- zone ids are 0–124 in order;
- the demand matrix matches the zone count;
- every pair of consecutive zones on an existing route is a link of the graph;
- the O-D file matches the manifest's SHA-1;
- block zones are in range, block walks are finite and ≥ 0, and **block populations add up exactly to every zone's population**. A test also checks that each zone's walks equal the population-weighted means of its blocks' walks, within the 0.01-min rounding of the files.

**Intrazonal trips.** 10,000.6 trips/h (10.2%) are on the diagonal of the O-D matrix. `TransitNetwork` drops them, as it does for every instance, so the optimizer sees 88,009.3 trips/h.

## 2. Usage

```
python main.py --city arequipa [--od v1_central] [--access none|flat|tobler] [--objectives att,trt,equity] \
    [--equity-level block|zone] [--beta median|NUMBER] [--cache-limit N] ...
python tools/convergence.py --city arequipa --access tobler --gens 4000 --seed 1 --workers 0 \
    --hv-ref ATT,TRT --out DIR                    # cache limit 100,000 by default
python tools/arequipa_report.py evaluate          # today's network, sections 4-5
python tools/arequipa_report.py timing            # section 6 (pop 100, 20 generations, seed 1, 12-worker pool)
python tools/arequipa_report.py memory            # section 6 (pop 100, 30 generations, seed 1)
```

- **`--city NAME`** reads `data/NAME/city.json`; a folder path also works.
  - `--routes`, `--min-len` and `--max-len` default to the city's values: **137 routes, 3–23 zones**. That is today's route count without its duplicates, and today's range of zones per route. All three can be overridden.
  - Every zone must be served, because coverage is a constraint of the evaluation.
- **`--od NAME`** selects an O-D matrix by name (default `v1_central`). An ensemble member such as `v1_beta1.35_draw03` is read from `od_v1_beta1.35_draw03_demand.txt` in the city folder, and must match the manifest's SHA-1.
- **`--access`** (default `none`) applies only with `--city`.
- **`--equity-level`** sets the units of the equity measures. The default with a city is `block`; `zone` is the comparison version. Benchmarks only have zones.
- **`--beta`** is the accessibility decay. The default with a city is the O-D model's value (`city.json` `beta`); `median` gives ln 2 / median street time, which stays the default on the benchmarks. The run prints the value used and its source.
- **`--cache-limit N`** bounds the evaluation cache (0 = unbounded, the default in `main.py`; 100,000 in `convergence.py`). Results do not change (section 6).
- `tools/convergence.py` logs 2 objectives (ATT, TRT) only and needs a fixed `--hv-ref`. Arequipa has no agreed reference point yet.

## 3. Model choices

**Walking in ATT.** With `--access flat|tobler`, the trip time from o to d is

  a_out(o) + in-vehicle time + 5 min × transfers + a_in(d),

where a_out is the zone's walk from home to the stop and a_in the walk from the stop to home (`TransitNetwork.access` / `.egress`, `tndp/evaluation.py: add_walks`).
- **Flat walks** are the same both ways (`mean_walk_min`).
- **Tobler walks:** a_out = `mean_walk_tobler_min` and a_in = `mean_walk_tobler_from_stop_min`. A trip to a hillside zone now ends with the uphill walk home, not the downhill one.
- **Walks do not change routing.** They are the same whatever itinerary is chosen, so they do not change route choice, transfers or d0/d1/d2/d_un.
- **How the walk back is computed** (graph_construction, `streets.tobler_to_nearest(..., from_sources=True)`): for each block, the fastest walk from any stop of its zone to the block, on the directed Tobler pedestrian graph. It is the same search as the walk to the stop, run on the graph instead of its reverse. Both are per block, population-weighted per zone.
- **Size of the fix:**
  - Per block, back minus to has median 0.0 min, 10th–90th percentile −0.5 to +0.58 min, and 1st–99th percentile −1.44 to +1.89 min.
  - Per zone it ranges from −1.93 min (zone 111, which walks uphill to its stop) to +1.27 min (zone 110).
  - Population-weighted, the walk to the stop averages 2.80 min and the walk back 2.83 min.
- **What it still leaves out:** the destination walk is weighted by where people live, not by where trips end. graph_construction has no attraction weighting below the zone.

**Walking in the accessibility.** A_z must not depend on which end of a trip is walked downhill, so each walk of a round trip counts half. A round trip from z to k walks z → stop (a_out,z), stop → k (a_in,k), k → stop (a_out,k) and stop → z (a_in,z). With the walk term w = (a_out + a_in) / 2 of each end:

  A_z = Σ_{k≠z} O_k exp(−β (w_z + τ_zk + w_k)) = exp(−β w_z) · A''_z,  A''_z = Σ_{k≠z} O_k exp(−β (τ_zk + w_k)),

where τ is the assignment's time without walking (in-vehicle + transfer penalty).
- With flat walks this is exactly the first version's τ + a_z + a_k.
- With no walking it is exactly the benchmark formula (the code path is unchanged there).

**Census blocks.** Block b of zone z has A_b = exp(−β w_b) · A''_z, with its own walks w_b = (a_out,b + a_in,b) / 2, and the worst-served 20% of the population is chosen among blocks.
- **This is the consistent form of the requested formula.** At zone level, A_z is exactly the block formula with every block at its zone's mean walk (zone means are population-weighted means of the blocks).
- **Speed.** The transit part A''_z is one 125 × 125 product per evaluation, as before. The block factors exp(−β w_b) are computed once per instance. Blocks with the same zone and walk term are merged, which changes no measure: 21,931 blocks become 17,952 units with flat walks and 20,156 with Tobler walks. One evaluation of today's network takes 33 ms with block-level equity against 31–32 ms without equity (section 6).
- **Contributions** (`zone_contributions.csv`) are summed per zone, so a row still sums to the measure.
- **The literal formula differs.** The requested A_b = A'_z exp(−β (a_out,b + a_in,b)), with A'_z the accessibility without walks, counts both home-end walks in full and the destination-end walks not at all.
  - So it doubles the effect of walk differences between blocks, and it does not reduce to the zone-level measure.
  - On today's network (β = 0.0594) it gives worst20 436.8 flat and 420.9 Tobler (against 444.4 and 434.2), and **5,736 slope-only people in 226 blocks** (against 2,329 in 136). At the median β: 2,351 people in 160 blocks (against 835).
  - It is not implemented as an option. It would be one line in `make_spec`, if you prefer it.

**Population and opportunities** (unchanged).
- p is census population (per zone, or per block at block level).
- O_k = trips attracted to zone k, the column sums of the O-D matrix after the diagonal is dropped.

**β.**
- **Default: 0.059429 per min**, the O-D model's `settings.beta`, calibrated so that the gravity model reproduces the PMUS mean trip time of 34 min. An opportunity 31 min away counts 0.16, and one extra minute of walking at one end lowers A by 5.8%.
- **`--beta median`:** ln 2 / the demand-weighted median street shortest-path time = ln 2 / 31.411 min = 0.02207 per min. An opportunity at 31 min counts 0.50, and one extra minute lowers A by 2.2%.
- **The same for every access mode and level**, so their accessibilities can be compared directly. The value is read from `od_v1_central.json` and does not follow `--od`: an ensemble member built with a β multiplier still uses the central value (pass `--beta` to change it).
- **Caveat:** the O-D model's β applies to its own zone-to-zone time (no access time, `settings.access_time = none`), while τ here includes the transfer penalty and the walks. The scale of A, and so the level of worst20, depends on this choice. Comparisons between route sets use the same β and are not affected in sign.

## 4. Today's network

`routes_existing_coarse_final.json` without its 16 duplicate routes (137 routes, 3–23 zones), evaluated with the optimizer's code: transfer penalty 5 min, O-D `v1_central`, census population.

**Duplicates dropped** (`City.duplicate_routes`; route id dropped → the earlier route with the same zones it repeats): 17653560 → 17620010, 17664646 → 17518939, 17664775 → 17518939, 17664826 → 17664787, 17687934 → 17664824, 17687970 → 17678105, 17688018 → 17664824, 17688024 → 17634339, 17688038 → 17688031, 17688062 → 17658213, 21240657 → 17688017, 21261724 → 17664974, 21272960 → 17688015, 21416272 → 21416182, 21417182 → 21290922, 21424267 → 21424266. The first route in file order is kept. Dropping duplicates changes no passenger time and lowers TRT from 21,016.48 to 19,226.45 min.

**Passenger and operator cost** (the same at both levels and both β):

| Walking | ATT (min) | TRT (min) | d0 % | d1 % | d2 % | d_un % |
|---|---|---|---|---|---|---|
| none | 43.195 | 19,226.45 | 59.01 | 31.33 | 5.62 | 4.05 |
| flat | 48.205 | 19,226.45 | 59.01 | 31.33 | 5.62 | 4.05 |
| Tobler | 48.459 | 19,226.45 | 59.01 | 31.33 | 5.62 | 4.05 |

- **ATT** is the mean over served trips.
  - Flat walks add 5.01 min. Over all trips, the demand-weighted walk is 5.10 min (both ends).
  - Tobler walks add another 0.25 min (5.36 min over all trips). Of this, 0.035 min comes from using the walk back at the destination.
- **d_un 4.05%** is the 3.18% of trips to or from the 4 unserved zones, plus 0.87% that need 3 or more transfers.

**Equity** (worst20 = mean A of the worst-served 20% of the population, 204,458 people; Ā = population-weighted mean):

| β | Walking | worst20 zone | worst20 block | Ā zone | Ā block | Theil zone | Theil block |
|---|---|---|---|---|---|---|---|
| 0.0594 (default) | none | 635.42 | 635.42 | 4,803.4 | 4,803.4 | 0.3511 | 0.3511 |
| 0.0594 | flat | 441.15 | 444.41 | 3,644.2 | 3,657.3 | 0.3608 | 0.3623 |
| 0.0594 | Tobler | 432.19 | 434.21 | 3,614.9 | 3,629.5 | 0.3656 | 0.3671 |
| 0.0221 (median) | none | 6,649.31 | 6,649.31 | 19,893.9 | 19,893.9 | 0.1303 | 0.1303 |
| 0.0221 | flat | 5,839.59 | 5,832.56 | 17,908.5 | 17,922.1 | 0.1333 | 0.1336 |
| 0.0221 | Tobler | 5,802.95 | 5,791.64 | 17,833.7 | 17,849.4 | 0.1342 | 0.1347 |

- **Without walking, blocks and zones give the same values:** every block of a zone has the same A.
- **With the O-D β, walking costs much more equity.** worst20 falls by 30% with flat walks, against 12% at the median β, because a minute of walking costs 5.8% of A instead of 2.2%. Slope then lowers worst20 by another 2.0% (zones) or 2.3% (blocks); at the median β, by 0.6–0.7%.
- **Block and zone values differ by less than 1%.** Ā is slightly higher with blocks, because exp(−βw) is convex: the mean over a zone's blocks exceeds the value at the mean walk. worst20 can move either way, because the worst 20% is chosen among blocks.
- **Inequality is higher at the O-D β.** Theil is 0.35–0.37 against 0.13. The steeper decay makes A more local, so central zones gain relative to the periphery.
- **f3_log and atk2 are −∞ and ∞** for today's network, because 4 populated zones have A = 0. Feasible route sets serve every zone and have finite values. Both are in `results/arequipa/evaluate.json`.

**Today's network still breaks one constraint** (violation 0.0638 = 4/125 uncovered zones + 3.18% unserved trips):

| Zone | District | Population | Trips out / in per h | Links | Walk flat / Tobler to / back (min) |
|---|---|---|---|---|---|
| 47 | Cerro Colorado | 6,046 | 545.8 / 115.8 | 5 | 3.16 / 3.24 / 3.31 |
| 95 | Socabaya | 9,326 | 809.1 / 566.8 | 4 | 2.31 / 2.52 / 2.58 |
| 111 | Yura | 6,682 | 514.0 / 59.9 | 1 | 12.08 / 13.92 / 11.99 |
| 112 | Yura | 1,914 | 180.8 / 22.8 | 2 | 3.39 / 3.40 / 3.69 |

Together they hold 23,968 people. They are always in the worst 20% (A = 0).

**Observation, not a result.** A 20-generation run (2 objectives, seed 1, no walking) reaches best ATT 39.90 and best TRT 8,200 (section 6). Today's network has 43.20 at TRT 19,226. This is one seed, today's network is infeasible, and the optimizer's routes are free paths on the coarse graph while today's keep the geometry of real lines, so it is not a comparison. Comparisons need 10 seeds at an equal budget.

## 5. Who is worst-served, and slope

All figures are for today's network. "In the worst 20%" counts the population taken from the bottom up by A until 20% of the total (204,458.4 people) is reached; the boundary unit is partly inside. A person is **in the worst 20% only because of slope** if they are inside with Tobler walks but not with flat walks. The group has a fixed size, so the same number of people leave it.

| Units | β | Slope-only people | Slope-only units | Units in the group (flat / Tobler) | Changed by walking at all (none → flat) |
|---|---|---|---|---|---|
| zones | 0.0594 | 0 | 0 | 36 / 36 zones | 7,423 people |
| blocks | 0.0594 | **2,329** | 136 blocks | 9,158 / 9,234 blocks | 7,868 people |
| zones | 0.0221 | 0 | 0 | 34 / 34 zones | 0 |
| blocks | 0.0221 | **835** | 76 blocks | 8,632 / 8,687 blocks | 6,913 people |

- **At zone level slope never changes the group.** Zone-mean Tobler walks differ from flat ones by 0.2 min on average, and the 20% boundary falls between zones with A gaps larger than that.
- **At block level it moves 1.1% of the group** (0.4% at the median β). That is about a third of what walking itself moves (7,868 people between no walk and flat walks).
- **The slope-only blocks are hillside blocks with long walks.** They average 4.71 min flat, but **7.28 min uphill to the stop and 7.88 min back** with Tobler, so their walk term grows by 2.9 min. At β = 0.0594 that lowers A_b by 16%, enough to cross the boundary.
- **Where the slope-only people live** (β = 0.0594):
  - zone 100, Tiabaya: 1,055 (zone walk 2.72 flat, 3.29 / 3.70 Tobler);
  - zone 81, Paucarpata: 467 (2.77; 3.82 / 3.65);
  - zone 92, Socabaya: 325;
  - zone 53, Jacobo Hunter: 121;
  - zone 78, Paucarpata: 118;
  - zone 88, Sachaca: 106;
  - fewer than 100 each in zones 10, 82, 26 and 17.
- **Whom they displace** (in the group with flat walks but not Tobler): mostly Cerro Colorado zones 32 (812), 36 (667), 27 (405) and 25 (105), and Chiguata zone 50 (241). These are blocks near the boundary whose walks slope lengthens less.

**Districts of the worst-20% blocks** (people in the group, β = 0.0594; the table for β = 0.0221 is in `evaluate.json`):

| District | Population | Flat | Tobler | Change |
|---|---|---|---|---|
| Cerro Colorado | 196,909 | 62,968 | 60,990 | −1,978 |
| Socabaya | 75,145 | 33,072 | 33,332 | +260 |
| Yura | 31,794 | 31,794 | 31,794 | 0 |
| Uchumayo | 13,773 | 13,773 | 13,773 | 0 |
| Characato | 12,905 | 12,905 | 12,905 | 0 |
| Mariano Melgar | 62,051 | 11,860 | 11,860 | 0 |
| Cayma | 91,187 | 9,659 | 9,669 | +10 |
| Alto Selva Alegre | 85,757 | 9,455 | 9,493 | +38 |
| Tiabaya | 16,065 | 6,102 | 7,150 | +1,048 |
| Sabandía | 4,368 | 4,368 | 4,368 | 0 |
| Mollebaya | 4,253 | 4,253 | 4,253 | 0 |
| Jacobo Hunter | 49,454 | 3,067 | 3,187 | +120 |
| Paucarpata | 131,073 | 363 | 1,000 | +637 |
| Chiguata | 1,394 | 797 | 556 | −241 |
| Sachaca | 23,913 | 22 | 128 | +106 |

- **The worst-served 20% is mostly the periphery:** about 30% of Cerro Colorado, 44% of Socabaya, and all of Yura, Uchumayo, Characato, Sabandía and Mollebaya.
- **Slope moves about 2,300 people** from the flat northwest (Cerro Colorado) towards the hillsides of Tiabaya, Paucarpata, Socabaya, Jacobo Hunter and Sachaca.
- **At the median β** the group leans further into Cerro Colorado (88,600–89,400 people) and less into Socabaya (25,400). Slope moves 835 people, mostly into Mariano Melgar (+458) and Alto Selva Alegre (+129).

**The 25 worst-served zones with Tobler walks** (zone level, β = 0.0594; `*` = not served). The last two columns give the share of the zone's population in the block-level worst 20%.

| Rank | Zone | District | Population | Walk flat | Tobler to | Tobler back | A Tobler | A flat | Rank flat | Blocks in group, flat | Tobler |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 47 * | Cerro Colorado | 6,046 | 3.16 | 3.24 | 3.31 | 0 | 0 | 1 | 100% | 100% |
| 2 | 95 * | Socabaya | 9,326 | 2.31 | 2.52 | 2.58 | 0 | 0 | 2 | 100% | 100% |
| 3 | 111 * | Yura | 6,682 | 12.08 | 13.92 | 11.99 | 0 | 0 | 3 | 100% | 100% |
| 4 | 112 * | Yura | 1,914 | 3.39 | 3.40 | 3.69 | 0 | 0 | 4 | 100% | 100% |
| 5 | 44 | Cerro Colorado | 2,306 | 9.43 | 9.75 | 10.52 | 4.0 | 4.3 | 5 | 100% | 100% |
| 6 | 110 | Yura | 1,607 | 11.63 | 11.48 | 12.75 | 26.7 | 27.9 | 6 | 100% | 100% |
| 7 | 104 | Uchumayo | 1,874 | 3.69 | 4.10 | 4.50 | 34.2 | 35.7 | 7 | 100% | 100% |
| 8 | 46 | Cerro Colorado | 2,503 | 4.09 | 4.48 | 4.44 | 145.4 | 150.8 | 8 | 100% | 100% |
| 9 | 45 | Cerro Colorado | 4,443 | 5.60 | 6.06 | 5.85 | 151.2 | 155.3 | 9 | 100% | 100% |
| 10 | 99 | Socabaya | 6,237 | 2.74 | 2.74 | 2.78 | 170.3 | 171.4 | 10 | 100% | 100% |
| 11 | 102 | Uchumayo | 6,744 | 2.48 | 2.51 | 2.66 | 218.0 | 223.5 | 11 | 100% | 100% |
| 12 | 54 | Jacobo Hunter | 3,043 | 8.91 | 9.67 | 9.33 | 231.7 | 241.6 | 12 | 100% | 100% |
| 13 | 61 | Mariano Melgar | 5,927 | 2.55 | 3.20 | 3.33 | 249.6 | 262.6 | 14 | 100% | 100% |
| 14 | 29 | Cerro Colorado | 8,225 | 2.66 | 2.74 | 2.77 | 251.7 | 254.7 | 13 | 100% | 100% |
| 15 | 72 | Mollebaya | 4,253 | 5.56 | 5.89 | 5.73 | 312.1 | 318.3 | 15 | 100% | 100% |
| 16 | 108 | Yura | 9,102 | 8.72 | 9.00 | 8.80 | 362.0 | 369.1 | 16 | 100% | 100% |
| 17 | 30 | Cerro Colorado | 9,743 | 2.62 | 2.72 | 2.74 | 374.0 | 378.8 | 17 | 100% | 100% |
| 18 | 98 | Socabaya | 5,153 | 2.24 | 2.23 | 2.23 | 385.7 | 388.2 | 18 | 100% | 100% |
| 19 | 103 | Uchumayo | 5,095 | 3.51 | 4.23 | 4.26 | 396.5 | 416.7 | 20 | 100% | 100% |
| 20 | 14 | Cayma | 9,646 | 3.18 | 3.45 | 3.43 | 397.6 | 406.1 | 19 | 100% | 100% |
| 21 | 90 | Socabaya | 4,281 | 3.75 | 4.09 | 4.42 | 536.4 | 556.4 | 22 | 100% | 100% |
| 22 | 49 | Characato | 7,694 | 2.45 | 2.50 | 2.40 | 540.8 | 544.3 | 21 | 100% | 100% |
| 23 | 33 | Cerro Colorado | 9,221 | 3.52 | 3.57 | 3.90 | 547.1 | 556.5 | 23 | 100% | 100% |
| 24 | 48 | Characato | 5,794 | 3.18 | 3.19 | 3.29 | 575.3 | 583.5 | 24 | 100% | 100% |
| 25 | 9 | Alto Selva Alegre | 8,746 | 4.30 | 4.78 | 5.21 | 575.5 | 602.1 | 25 | 100% | 100% |

- **The bottom of the ranking is set by transit**, not by walking. Since the first version, β and the duplicates have changed (A values are lower at the O-D β), but the worst 25 are still mostly Cerro Colorado (7) and Yura (4), with Uchumayo, Socabaya and Characato.
- **Flat and Tobler differ only by swaps of neighbouring ranks:** 13/14, 19/20 and 21/22.
- **Every one of the 25 is wholly in the block-level group** under both walking modes. Slope acts at the edge of the group, in larger and better-served zones whose hillside blocks sit near the boundary.

## 6. Run time and memory

**Run time** (`tools/arequipa_report.py timing`): one NSGA-II run with 2 objectives, pop 100, 20 generations, seed 1, no walking, 1 worker, with the evaluation timed separately. A batch of evaluations then runs in a 12-process pool on the final population's route sets. Machine: 12 logical cores, scipy assignment.

| Quantity | Value |
|---|---|
| One evaluation of today's network (137 routes) | 30.4 ms none, 30.3 flat, 31.6 Tobler; with block-level worst20: 31.5 / 33.3 / 32.9 ms |
| One evaluation during the run (mean of 2,077) | 19.8 ms |
| One generation, 1 worker | 2.58 s: about 1.98 s evaluation + 0.63 s operators (selection, crossover, mutation, repair, sorting) |
| Evaluation in a 12-process pool | 2.81 ms per route set (7.0× speed-up) |
| Smoke run | 54.6 s; all 100 initial route sets feasible; front of 25; best ATT 39.90, best TRT 8,200 after 20 generations (front still moving fast) |

**Estimate for 400k offspring** (4,000 generations at pop 100):
- 1 worker: 4,000 × (0.63 + 100 × 0.0198) s ≈ **2.9 h**.
- 12 workers: 4,000 × (0.63 + 100 × 0.0028) s ≈ **1.0 h**.
- Block-level equity adds about 1–2 ms per evaluation, or 5–10%. With 12 workers the serial operators take about 70% of the time, so speeding up `repair` and the operators is where time would be gained.

**Memory** (`tools/arequipa_report.py memory`: pop 100, 30 generations, seed 1, Tobler walks, 1 worker, with the cache unbounded; memory is the process working set).

| Quantity | 2 objectives | 3 objectives (worst20 over blocks) |
|---|---|---|
| Cache entries after 30 generations (3,100 offspring) | 3,068 | 3,062 |
| Working-set growth per cached evaluation | 15.2 KB | 17.7 KB |
| Deep size of an entry (key + `Evaluation`; counts the shared small ints of the key, so an upper bound) | 19.5 KB | 21.1 KB |
| Main process after loading the city | 68 MB | 68 MB |

Other sizes:
- **One pool worker:** peak working set 67 MB (network, numpy, scipy, spec), so 12 workers take about 0.8 GB in all.
- **`convergence.py`'s unique-evaluation counter** (a set of 400k key hashes) takes 29 MB.

**Almost every offspring is a new route set:** 99% are unique (3,068 of 3,100), so the cache saves little time on Arequipa. Dropping old entries costs almost nothing either.

**Peak memory of the main process for 400k offspring.** The range is working-set growth to deep size, and the cache peaks at limit + one generation:

| Cache limit | 2 objectives | 3 objectives |
|---|---|---|
| none (`main.py` default) | 5.9–7.5 GB | 6.8–8.1 GB |
| 100,000 (`convergence.py` default) | 1.5–1.9 GB | 1.8–2.1 GB |
| 50,000 | 0.8–1.0 GB | 0.9–1.1 GB |
| 20,000 | 0.36–0.44 GB | 0.41–0.47 GB |

- Add about 0.8 GB for 12 workers, and in `convergence.py` about 30 MB for the counter plus the saved fronts.
- **Recommendation: `--cache-limit 20000` for Arequipa runs.** The peak stays near 1.3 GB in all with 12 workers, and run time is unchanged, since nearly every offspring is new anyway.
- **Without a limit** a 400k run through `main.py` needs 6–8 GB in the main process alone.

**Cache limit.** `NSGA2Config.cache_limit` (`--cache-limit` in `main.py`, default 0 = unbounded; `tools/convergence.py`, default 100,000) works like this:
- Once the cache exceeds the limit, the oldest half is dropped.
- A dropped route set that comes back is evaluated again, deterministically, so **results do not change**; only time is spent.
- history.csv's `evaluations` now counts evaluations run, which equals the cache size when there is no limit (benchmark files unchanged).

Checks:
- A unit test runs Mandl with and without a limit and gets identical fronts and histories.
- On Arequipa, three `convergence.py --city arequipa --access tobler` runs (15 generations, seed 1) were compared: unbounded, `--cache-limit 300`, and `--cache-limit 300 --workers 4`. They gave identical `convergence.csv` (apart from the wall-clock column), `fronts.json` and final fronts, with 1,582 unique evaluations each. The main process peaked at 97 MB unbounded, against 80 MB with the limit (73 MB with 4 workers).

## 7. Problems found

1. **The manifest's SHA-1 values hash the text with LF endings, but the files on disk have CRLF** (Windows). `tndp.city` normalises before comparing. (Unchanged from the first version.)
2. **`od_v1_central` is identical to the ensemble member `v1_beta1_draw00`** (same SHA-1), so the ensemble has 43 matrices that differ from the central one, not 44.
3. **The ensemble members are not in git.** Rebuilding them needs the ESCALE `Padron.dbf`. The manifest hashes make a rebuild verifiable.
4. **Today's network is still infeasible:** 4 unserved zones (section 4). Without the duplicates, that is its only violation. It can be evaluated, but not used as-is as a reference route set (`--equity-ref`) or seeded into a population without repair.
5. **Fixed: Tobler direction.** The destination end now uses the walk from the stop to the blocks. It is still weighted by population, not by where trips end.
6. **The O-D β is calibrated on a different time.** The gravity model's time has no transfer penalty and no walking (section 3). Using its β for accessibility over passenger times is a modelling choice, which should be stated in the thesis.
7. **β does not follow `--od`.** An ensemble member's own β multiplier is not applied to accessibility. This is deliberate (β is behavioural, not a property of the matrix), but sensitivity runs might want to vary it with `--beta`.
8. **Resolved: graph_construction's walk-back commit was on a branch.** It is now merged into `main` (`0e7a5a8`), and `data/arequipa` was re-imported from there: same files, same hashes, same results.
9. **10.2% of the trips are intrazonal** and are dropped, as on every instance. Report 88,009 trips/h as the modelled total.
10. **f3_log and atk2 are infinite for any route set that leaves a populated zone unserved.** This affects only today's network.

## 8. Code

- **graph_construction** (`block-walk-directions`, merged into `main` as `0e7a5a8`):
  - `streets.StreetGraph.tobler_to_nearest(..., from_sources=True)` searches on the graph itself, giving the walk from the nearest source.
  - `coarse.tobler_access` stores both directions per block and per zone.
  - `coarse.save` writes `mean_walk_tobler_from_stop_min` per zone, and `block_population` and `block_tobler_from_stop_min` beside `blocks`. The 7 `blocks` columns that `od/build_od.py` unpacks are unchanged.
  - `docs/coarse_zoning.md` and `CLAUDE.md` are updated.
- `tndp/network.py`: `TransitNetwork(..., access=None, egress=None)`; egress defaults to access.
- `tndp/evaluation.py`: `add_walks` (access at the origin, egress at the destination) and `passenger_times`. `evaluate` computes the assignment once, adds the walks for ATT, and passes the times without walks to the equity measures.
- `tndp/equity.py`:
  - `Blocks`, `LEVELS`, `zone_walk` and `unit_accessibility`.
  - `EquitySpec` gains `level`, `unit_zone`, `unit_factor`, `dest_opportunities` and `zone_sums`.
  - `make_spec(..., blocks=None)` derives the zones' walk terms from the network and merges identical blocks.
  - `mean_accessibility(routes, net, spec, penalty)` gives the guard's Ā_ref under the same spec.
- `tndp/city.py`:
  - Walks to and from the stop per zone; `CityBlocks` with `walk_term(access)` and `equity_blocks`.
  - `City.beta`; duplicate routes dropped (`duplicate_routes`).
  - Block populations are checked against the zones'.
- `tndp/nsga2.py`: `NSGA2Config.cache_limit`; history `evaluations` = evaluations run.
- `main.py`: `--beta median|NUMBER` (city default: the O-D β), `--equity-level zone|block` (city default: block) and `--cache-limit`. It prints the walk means in both directions, the dropped duplicates, β and its source, and the number of block units.
- `tools/convergence.py`: `--city/--od/--access`, the cache limit through `NSGA2Config`, `process_memory_mb`, and `peak_memory_mb` and `unique_evaluations` in `run.json`.
- `tools/import_arequipa.py`: also copies `fine_to_coarse.json`; writes `beta`, `blocks`, and the route count without duplicates (137) to `city.json`.
- `tools/arequipa_report.py`: `evaluate` (sections 4–5: both levels, both β, slope-only people, districts), `timing` and `memory` (section 6).
- `tests/test_city.py` (now 18 tests):
  - egress at the destination and its exact effect on ATT;
  - round-trip walks in A;
  - block accessibility, per-zone contributions, one block per zone = zone level, split and empty blocks change nothing, the worst share chosen among blocks, invalid blocks rejected;
  - the cache limit leaves results unchanged;
  - the Arequipa loader (137 routes, 16 duplicates, β, both walk directions, block means vs zone walks, only the 4-zone coverage violation).
