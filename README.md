# NSGA-II for the Transit Network Design Problem

Python + `numpy`. Optional: `scipy` (passenger assignment ~5x faster, same
results) and `matplotlib` (plots).

```
python main.py --synthetic 6x6 --routes 8 --min-len 3 --max-len 10 --gens 100 --seed 1
python main.py --network data/example_network.csv --demand data/example_demand.txt \
    --routes 6 --min-len 3 --max-len 8 --pop 100 --gens 200 --seed 1
```

Outputs (in `--out`, default `results/`): `pareto_front.csv`, `pareto_front.json`
(route sets), `history.csv` (per-generation convergence, incl. hypervolume) and
three plots (if matplotlib is installed):

- `pareto_front.png` - the trade-off curve, with both extremes labelled
- `convergence.png` - hypervolume, best ATT and best TRT per generation
- `route_maps.png` - the best-for-passengers and best-for-operator networks on the
  street map. Uses `--coords` (n x 2 file, see `data/example_coords.txt`) if
  given; otherwise the layout is computed from the travel times.

## Inputs

Benchmark instances (Mandl, Mumford0-3) are ready to use in `data/`; see
`data/README.md` for their sizes and the route parameters used in the literature.
The real-city instance Arequipa (125 zones, today's 137 routes, census population per
zone and per census block, walking times in both directions) is in `data/arequipa/`: `--city arequipa`, see
`docs/arequipa_evaluator.md`.

| Input | Format |
|---|---|
| Street network | travel-time matrix (`Inf` = no link, Mumford/Mandl style) **or** edge list CSV `from,to,time` (0-based ids). Treated as undirected. |
| OD demand | n x n matrix, `D[i][j]` = trips from i to j |
| NSGA-II | `--pop`, `--gens`, `--pc`, `--pm`, `--seed` |
| Speed | `--workers N` evaluates offspring in N processes (`0` = all cores); same results as `1`. Worth it from ~100 nodes up. |
| TNDP | `--routes` (number of routes), `--min-len`/`--max-len` (stops per route), `--transfer-penalty` (minutes) |
| Equity objective | `--objectives att,trt,equity` adds f3, an equity measure of zone accessibility (default `att,trt`, unchanged); `--equity worst20` (default: mean accessibility of the worst-served 20% of the population, maximised; `--worst-q` sets the share, default 0.2), `theil` (Theil index, minimised), `log` (f3_log = mean log accessibility, maximised) or `atk2` (Σ p_z/A_z, Atkinson ε = 2, minimised); `--beta` (default ln 2 / demand-weighted median street time), `--guard` (mean accessibility must stay ≥ guard × that of the reference route set in `data/<name>_equity_ref.json`; default 0.9 with theil, off otherwise; 0 = off), `--equity-ref`. Extra outputs: f3_theil/f3_log/f3_atk2/Abar/worst20 columns for every solution (plus `worst_q<q>` when `--worst-q` ≠ 0.2), per-zone f3 contributions (`zone_contributions.csv`, `pareto_front.json`) and `equity_tradeoff.png`. See `docs/equity_objective.md`. |
| City | `--city NAME` (a folder under `data/` with `city.json`, or a path) instead of `--network`/`--demand`; `--routes`/`--min-len`/`--max-len` default to the city's (Arequipa: 137, 3-23). `--od NAME` picks the O-D matrix (default `v1_central`; ensemble members by name, checked against the manifest's SHA-1). `--access none` (default), `flat` or `tobler` adds the walk home -> stop at a trip's origin and stop -> home at its destination, in ATT and in the equity objective's accessibility. With a city the equity objective uses census population, is computed over census blocks (`--equity-level block`, default; `zone` for comparison) and uses the O-D model's beta (`--beta median` for ln 2 / median street time). `--cache-limit N` bounds the evaluation cache for long runs (results unchanged). `tools/arequipa_report.py` evaluates today's network, times the optimizer and sizes its memory. |
| Operators | `--operators random` (default) adds stops to routes uniformly at random (the original operators); `--operators demand` by demand gain (an option; no measurable gain on Mandl or Mumford3, see `docs/demand_guided_operators.md`); `--p-random` (default 0.2) = share of uniform picks in demand mode; `--restrict-init` = demand-mode initialisation only from OD pairs whose shortest path already has a valid number of stops (off by default) |

## Model

**Chromosome**: a list of `n_routes` routes; each route is a simple path in the
street graph (list of node ids), operated in both directions.

**Objectives** (minimised):
1. *ATT* (passenger cost): demand-weighted average travel time, in-vehicle time +
   `transfer_penalty` per transfer. Passengers take their fastest itinerary,
   computed with Dijkstra on a route-expanded graph (`tndp/evaluation.py`).
2. *TRT* (operator cost): sum of the one-way travel times of all routes.
3. *f3* (equity, optional): how well the worst-served are reached, from each
   zone's accessibility A_z = Σ_k O_k exp(-β τ_zk), with τ the passenger travel
   times. Default: the mean accessibility of the worst-served 20% of the
   population (maximised). Options: the population-weighted Theil index
   (minimised), the mean log accessibility f3_log = (1/P) Σ p_z ln A_z
   (maximised) or Σ p_z / A_z (minimised) (`tndp/equity.py`, `docs/equity_objective.md`).

**Constraints**: route length within bounds, every node covered, all demand
reachable (route set connected), no duplicate routes. Aggregated into one
violation value and handled with Deb's constrained domination. With f3, also
mean accessibility ≥ `--guard` × that of a reference route set (no levelling down).

Reported per solution: d0/d1/d2/d_un = % of demand with 0/1/2/more-or-unserved transfers.

## Operators (`tndp/operators.py`)

| Step | What it does |
|---|---|
| Initialisation | 50% demand-guided routes (shortest path of an OD pair sampled ∝ demand; with `--restrict-init` in demand mode, only pairs whose path already has `min_len`–`max_len` stops; off by default because it hurts Mumford3), 50% random walks started from already-covered nodes on the frontier → connected sets with spread coverage. |
| Stop selection | Wherever a route is lengthened at a terminal (padding short routes at init and in replace route, grow mutation, repair): `demand` mode samples the new stop ∝ its *demand gain* (+ ε), the demand between it and the route's stops that no other route serves directly; with probability `p_random` it picks uniformly. `random` mode always picks uniformly. See `docs/demand_guided_operators.md`. |
| Selection | Binary tournament on (rank, crowding distance). |
| Crossover | Mumford (2013): child alternately takes a route from each parent, choosing the one that shares a stop with the child and adds the largest proportion of uncovered stops. Two children (A-first, B-first). |
| Mutation (one, at random) | **grow/shrink** terminal stops · **reroute** a segment via a shortcut or random detour · **replace route**: drop the route with least direct demand per minute and add the shortest path of a high-demand OD pair that currently needs a transfer · **exchange tails** of two routes crossing at a stop. Weights configurable via `NSGA2Config.mutation_weights`. |
| Repair | Remove loops, enforce length bounds, remove duplicates, refill to `n_routes`, insert/extend to cover missing nodes, extend routes to join disconnected components. |
| Survival | Elitist (μ+λ) with non-dominated sorting + crowding; duplicate route sets only survive if there aren't enough distinct ones. |

## Layout

```
tndp/network.py     graph + demand, loaders, shortest paths, synthetic grid city
tndp/evaluation.py  passenger assignment, objectives, constraints
tndp/equity.py      equity objective f3 (accessibility, worst-served share, Theil/log/atk2, guard)
tndp/city.py        real-city instances (data/<name>/city.json): O-D by name, walks, census blocks, today's routes
tndp/operators.py   init, crossover, mutations, repair
tndp/nsga2.py       NSGA-II core
tndp/plots.py       matplotlib figures
main.py             CLI
tools/              data conversion, Mandl verification, operator / convergence / equity experiments
tests/              unit tests: python -m unittest discover tests
```
