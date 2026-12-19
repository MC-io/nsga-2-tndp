# Instances

| Files | Nodes | Links | Total demand | Source |
|---|---|---|---|---|
| `mandl_*` | 15 | 21 | 15,570 | Mandl (1979) |
| `mumford0_*` | 30 | 90 | 342,160 | Mumford (2013) |
| `mumford1_*` | 70 | 210 | 1,926,170 | Mumford (2013) |
| `mumford2_*` | 110 | 385 | 4,847,900 | Mumford (2013) |
| `mumford3_*` | 127 | 425 | 6,394,950 | Mumford (2013) |
| `example_*` | 25 | 35 | 29,792 | synthetic grid made by `tndp.network.grid_instance` (not a benchmark) |
| `arequipa/` | 125 | 293 | 88,009 (98,010 incl. intrazonal) | real city, from graph_construction; see `arequipa/README.md` and `docs/arequipa_evaluator.md` |

Each instance has three files: `<name>_network.csv` (`from,to,time`, one row per
undirected link, 0-based node ids), `<name>_demand.txt` (n x n OD matrix) and
`<name>_coords.txt` (n x 2, x y; for the route map only).

**Node ids are 0-based here.** Papers number nodes from 1, so node `k` in a paper is
node `k-1` in this project.

## Parameters used in the literature (Mumford, 2013)

| Instance | Routes | Stops per route | Run |
|---|---|---|---|
| Mandl | 4, 6, 7 or 8 | 2-8 | `--routes 6 --min-len 2 --max-len 8` |
| Mumford0 | 12 | 2-15 | `--routes 12 --min-len 2 --max-len 15` |
| Mumford1 | 15 | 10-30 | `--routes 15 --min-len 10 --max-len 30` |
| Mumford2 | 56 | 10-22 | `--routes 56 --min-len 10 --max-len 22` |
| Mumford3 | 60 | 12-25 | `--routes 60 --min-len 12 --max-len 25` |

Transfer penalty 5 minutes (the default).

`mandl_equity_ref.json` and `mumford0_equity_ref.json` hold the reference route set R_ref of the
equity objective's accessibility guard (best-ATT solution of a 2-objective seed-1 run), β and the
covering 3-D hypervolume references (`hv3` for Theil, `hv3_log` for f3_log); made by
`tools/equity_experiment.py` (`docs/equity_objective.md`).

`mandl_literature_solutions.txt` holds published Mandl route sets from many papers
(1-based node ids, as in the papers).

Mumford (2013, Table II) lists Mandl with 20 links, while this file has 21. All
published Mandl metrics and lower bounds still reproduce exactly (see
`docs/mandl_verification.md`), so the difference does not affect results.

## Source

Downloaded from <https://github.com/RenatoArbex/TransitNetworkDesign> (MIT License,
Copyright (c) 2018 Renato Arbex) and converted with `tools/convert_arbex.py`:

```
python tools/convert_arbex.py <folder with the downloaded repo files> data
```

Mandl2 from that repository is not included: it uses the same network and demand as
Mandl but restricts which nodes may be route terminals, which this implementation
does not model.
