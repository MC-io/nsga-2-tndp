"""Copy the Arequipa instance from the graph_construction repository into data/arequipa/.

    python tools/import_arequipa.py ../../SCRIPTS/graph_construction [data/arequipa]

The files are copied byte for byte. city.json (read by tndp.city) and README.md
record the source commit and the SHA-1 of every copied file; rerun this script after
graph_construction changes. The number of routes is that of today's network without its
duplicate routes (the same zone sequence either way), and the accessibility beta is the
O-D model's (od_v1_central.json settings.beta). The O-D ensemble members are not copied (they are
rebuilt there with od/build_od.py, not committed); tndp.city loads any member placed
in the city folder by name and checks it against the copied manifest.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path

FILES = {
    "zones": "zones_coarse.json",
    "graph": "graph_coarse.json",
    "routes_existing": "routes_existing_coarse_final.json",
    "od_central": "od_v1_central.json",
    "od_central_demand": "od_v1_central_demand.txt",
    "od_manifest": "od_v1_ensemble.json",
    "walk_links": "walk_links_coarse.json",
    "blocks": "fine_to_coarse.json",
}
DISTRICT_TABLE = "od/targets/inei_2017_commuting_district.csv"   # ubigeo -> district name

# Route constraints for Arequipa: today's range of zones per route (the number of routes is
# today's without duplicates, counted below).
MIN_LEN, MAX_LEN = 3, 23


def sha1(path: Path) -> str:
    return hashlib.sha1(path.read_bytes()).hexdigest()


def unique_routes(routes: list[dict]) -> int:
    """Routes left once those repeating an earlier one (same zones, either way) are dropped."""
    return len({min(tuple(r["path"]), tuple(reversed(r["path"]))) for r in routes})


def git(src: Path, *args: str) -> str:
    return subprocess.run(["git", "-C", str(src), *args], capture_output=True, text=True,
                          check=True).stdout.strip()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("source", help="graph_construction checkout")
    ap.add_argument("dest", nargs="?", default="data/arequipa")
    a = ap.parse_args()
    src, dest = Path(a.source), Path(a.dest)

    commit = git(src, "rev-parse", "HEAD")
    branch = git(src, "rev-parse", "--abbrev-ref", "HEAD")
    remote = git(src, "remote", "get-url", "origin")
    dirty = git(src, "status", "--porcelain", "--", *FILES.values(), DISTRICT_TABLE)
    if dirty:
        sys.exit(f"error: uncommitted changes in the source files:\n{dirty}")

    dest.mkdir(parents=True, exist_ok=True)
    hashes = {}
    for name in FILES.values():
        shutil.copyfile(src / name, dest / name)
        hashes[name] = sha1(dest / name)

    zones = json.loads((dest / FILES["zones"]).read_text(encoding="utf-8"))["zones"]
    used = {z["district"] for z in zones} | {d for z in zones for d in z["districts"]}
    with open(src / DISTRICT_TABLE, encoding="utf-8") as f:
        names = {row["ubigeo"]: row["district"] for row in csv.DictReader(f) if row["ubigeo"] in used}
    missing = used - set(names)
    if missing:
        sys.exit(f"error: no district name for {sorted(missing)} in {DISTRICT_TABLE}")
    existing = json.loads((dest / FILES["routes_existing"]).read_text(encoding="utf-8"))["routes"]
    routes = unique_routes(existing)
    od = json.loads((dest / FILES["od_central"]).read_text(encoding="utf-8"))["settings"]
    beta = od["beta"]
    ftc = json.loads((dest / FILES["blocks"]).read_text(encoding="utf-8"))
    for key in ("block_population", "block_tobler_from_stop_min"):
        if key not in ftc:
            sys.exit(f"error: {FILES['blocks']} has no {key} (graph_construction too old)")

    city = {
        "name": "arequipa",
        "description": "Arequipa (Peru), 125 coarse zones; bus in-vehicle minutes calibrated to the PMUS "
                       "speed (7.3 km/h); O-D v1 (2017 base), public-transport trips/h, AM peak",
        "zones": FILES["zones"],
        "graph": FILES["graph"],
        "routes_existing": FILES["routes_existing"],
        "od_default": "v1_central",
        "od_manifest": FILES["od_manifest"],
        "blocks": FILES["blocks"],
        "beta": beta,
        "beta_source": f"{FILES['od_central']} settings.beta ({od.get('beta_description', od.get('beta_rule'))}), "
                       "the O-D model's exp(-beta x time) deterrence",
        "routes": routes, "routes_existing_with_duplicates": len(existing), "min_len": MIN_LEN, "max_len": MAX_LEN,
        "district_names": dict(sorted(names.items())),
        "source": {"repository": remote, "branch": branch, "commit": commit, "sha1": hashes},
    }
    (dest / "city.json").write_text(json.dumps(city, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")

    rows = "\n".join(f"| `{n}` | {(dest / n).stat().st_size:,} | `{h}` |" for n, h in hashes.items())
    readme = f"""# Arequipa instance

Copied byte for byte from the graph_construction repository by `tools/import_arequipa.py`
(rerun it after that repository changes; it rewrites this file and `city.json`).

- Repository: {remote}
- Branch: `{branch}`
- Commit: `{commit}`

| File | Bytes | SHA-1 |
|---|---|---|
{rows}

`city.json` holds the file names, the default O-D matrix, the accessibility beta
({beta}, from `od_v1_central.json`), the route constraints ({routes} routes, {MIN_LEN}-{MAX_LEN}
zones each: today's network without its {len(existing) - routes} duplicate routes) and the
district names (INEI codes). Load it with `python main.py --city arequipa`; see
`docs/arequipa_evaluator.md`.

- `zones_coarse.json`: 125 zones (ids 0-124 = optimizer node ids) with district, census 2017
  population, and the population-weighted walk between the zone's blocks and its stops: flat at
  5 km/h (`mean_walk_min`), and with slope (Tobler, Copernicus GLO-30) from home to the stop
  (`mean_walk_tobler_min`) and back from the stop (`mean_walk_tobler_from_stop_min`).
- `graph_coarse.json`: 293 undirected links, `time_min` = bus in-vehicle minutes.
- `routes_existing_coarse_final.json`: today's network, {len(existing)} simple routes (from 126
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
"""
    (dest / "README.md").write_text(readme, encoding="utf-8", newline="\n")
    print(f"copied {len(hashes)} files from {src} @ {commit[:7]} to {dest}")


if __name__ == "__main__":
    main()
