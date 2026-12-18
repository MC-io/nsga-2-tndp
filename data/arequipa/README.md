# Arequipa instance

Copied byte for byte from the graph_construction repository by `tools/import_arequipa.py`
(rerun it after that repository changes; it rewrites this file and `city.json`).

- Repository: https://github.com/MC-io/network-visualization.git
- Branch: `block-walk-directions`
- Commit: `98f51aa13f3012fd4d86979a873871b7bd153021`

| File | Bytes | SHA-1 |
|---|---|---|
| `zones_coarse.json` | 191,901 | `8a14acc1e8755916ba4c6cdab45acc3d458b843c` |
| `graph_coarse.json` | 44,612 | `8dcea1675d174b9ed4967ff2c4d28c6cf459316f` |
| `routes_existing_coarse_final.json` | 80,601 | `446767357cd46761fcfa399d1e69e92b2d946229` |
| `od_v1_central.json` | 153,787 | `8542aeb3ec2494171854e2e6091423107abddfb2` |
| `od_v1_central_demand.txt` | 111,777 | `66fc0496758e7fca72c37f46d3c19ca65e3e7a4f` |
| `od_v1_ensemble.json` | 20,499 | `1d8cad470b7d7016fe18a639197753f8b5994ff2` |
| `walk_links_coarse.json` | 135,390 | `6392c8553ebd4554d0ecffc2e386692c85efc4bf` |
| `fine_to_coarse.json` | 1,209,127 | `cf12ae75d115f7770f592c4a233095500fb3420c` |

`city.json` holds the file names, the default O-D matrix, the accessibility beta
(0.059429, from `od_v1_central.json`), the route constraints (137 routes, 3-23
zones each: today's network without its 16 duplicate routes) and the
district names (INEI codes). Load it with `python main.py --city arequipa`; see
`docs/arequipa_evaluator.md`.

- `zones_coarse.json`: 125 zones (ids 0-124 = optimizer node ids) with district, census 2017
  population, and the population-weighted walk between the zone's blocks and its stops: flat at
  5 km/h (`mean_walk_min`), and with slope (Tobler, Copernicus GLO-30) from home to the stop
  (`mean_walk_tobler_min`) and back from the stop (`mean_walk_tobler_from_stop_min`).
- `graph_coarse.json`: 293 undirected links, `time_min` = bus in-vehicle minutes.
- `routes_existing_coarse_final.json`: today's network, 153 simple routes (from 126
  lines); `tndp.city` drops the duplicates.
- `od_v1_central.json` / `od_v1_central_demand.txt`: the central O-D matrix, 125 x 125,
  98,010 trips/h including 10.2% intrazonal trips (the diagonal, which the optimizer drops).
- `od_v1_ensemble.json`: manifest of the 44 ensemble members and the sensitivity variant. The
  members are not copied: build them with `python od/build_od.py` in graph_construction and put
  `od_<name>_demand.txt` here (or pass the file to `--od`). Its `demand_txt_sha1` values hash the
  text with LF line endings; the files on disk have CRLF on Windows, so `tndp.city` normalises
  line endings before comparing.
- `walk_links_coarse.json`: walking between neighbouring zones; not used yet.
- `fine_to_coarse.json`: every census block with its zone, district, population
  (`block_population`) and walks (flat; Tobler to the stop in `blocks`, back from the stop in
  `block_tobler_from_stop_min`), for the block-level equity units.
