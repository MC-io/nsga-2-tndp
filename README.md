# NSGA-II for the Transit Network Design Problem

Pure Python (only `numpy`; `matplotlib` optional for the Pareto plot).

```
python main.py --synthetic 6x6 --routes 8 --min-len 3 --max-len 10 --gens 100 --seed 1
python main.py --network data/example_network.csv --demand data/example_demand.txt \
    --routes 6 --min-len 3 --max-len 8 --pop 100 --gens 200 --seed 1
```

Outputs (in `--out`, default `results/`): `pareto_front.csv`, `pareto_front.json`
(route sets), `history.csv` (per-generation convergence, incl. hypervolume) and
`pareto_front.png` if matplotlib is installed.

## Inputs

| Input | Format |
|---|---|
| Street network | travel-time matrix (`Inf` = no link, Mumford/Mandl style) **or** edge list CSV `from,to,time` (0-based ids). Treated as undirected. |
| OD demand | n x n matrix, `D[i][j]` = trips from i to j |
| NSGA-II | `--pop`, `--gens`, `--pc`, `--pm`, `--seed` |
| TNDP | `--routes` (number of routes), `--min-len`/`--max-len` (stops per route), `--transfer-penalty` (minutes) |

## Model

**Chromosome**: a list of `n_routes` routes; each route is a simple path in the
street graph (list of node ids), operated in both directions.

**Objectives** (minimised):
1. *ATT* (passenger cost): demand-weighted average travel time, in-vehicle time +
   `transfer_penalty` per transfer. Passengers take their fastest itinerary,
   computed with Dijkstra on a route-expanded graph (`tndp/evaluation.py`).
2. *TRT* (operator cost): sum of the one-way travel times of all routes.

**Constraints**: route length within bounds, every node covered, all demand
reachable (route set connected), no duplicate routes. Aggregated into one
violation value and handled with Deb's constrained domination.

Reported per solution: d0/d1/d2/d_un = % of demand with 0/1/2/more-or-unserved transfers.

## Operators (`tndp/operators.py`)

| Step | What it does |
|---|---|
| Initialisation | 50% demand-guided routes (shortest path of an OD pair sampled ∝ demand), 50% random walks started from already-covered nodes on the frontier → connected sets with spread coverage. |
| Selection | Binary tournament on (rank, crowding distance). |
| Crossover | Mumford (2013): child alternately takes a route from each parent, choosing the one that shares a stop with the child and adds the largest proportion of uncovered stops. Two children (A-first, B-first). |
| Mutation (one, at random) | **grow/shrink** terminal stops · **reroute** a segment via a shortcut or random detour · **replace route**: drop the route with least direct demand per minute and add the shortest path of a high-demand OD pair that currently needs a transfer · **exchange tails** of two routes crossing at a stop. Weights configurable via `NSGA2Config.mutation_weights`. |
| Repair | Remove loops, enforce length bounds, remove duplicates, refill to `n_routes`, insert/extend to cover missing nodes, extend routes to join disconnected components. |
| Survival | Elitist (μ+λ) with non-dominated sorting + crowding; duplicate route sets only survive if there aren't enough distinct ones. |

## Layout

```
tndp/network.py     graph + demand, loaders, shortest paths, synthetic grid city
tndp/evaluation.py  passenger assignment, objectives, constraints
tndp/operators.py   init, crossover, mutations, repair
tndp/nsga2.py       NSGA-II core
main.py             CLI
```
