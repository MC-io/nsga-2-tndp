"""Real-city instances: a folder with ``city.json`` (see data/arequipa/README.md).

``city.json`` names the zone, graph, existing-routes and O-D manifest files and gives
the default O-D matrix, the route constraints and the district names.  Compared with a
benchmark instance a city adds:

* census population per zone (the equity objective's p_z instead of the
  outgoing-demand proxy),
* the walking access time between each zone and its stop, flat (5 km/h) or with
  slope (Tobler); ``access="flat"|"tobler"`` adds it at both ends of every trip
  (:func:`tndp.evaluation.passenger_times`), ``"none"`` leaves the evaluation as on
  the benchmarks,
* today's route network, to evaluate it with the same code.

O-D matrices are selected by name: ``od="v1_central"`` reads ``od_v1_central_demand.txt``
from the city folder, ``od="v1_beta1.35_draw03"`` an ensemble member placed there; a
path to a ``*_demand.txt`` file also works.  A file listed in the manifest must match
its SHA-1 (computed on the text with LF line endings, as the manifest does).
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .network import TransitNetwork, read_matrix

ACCESS_MODES = ("none", "flat", "tobler")
ACCESS_FIELDS = {"flat": "mean_walk_min", "tobler": "mean_walk_tobler_min"}
DATA_DIR = Path(__file__).resolve().parents[1] / "data"


@dataclass
class City:
    name: str
    folder: Path
    net: TransitNetwork
    od: str                         # O-D matrix name
    od_file: Path
    od_check: str                   # how the O-D file was verified
    access_mode: str                # none, flat or tobler
    population: np.ndarray          # census population per zone
    walk: dict[str, np.ndarray]     # "flat"/"tobler" -> access minutes per zone
    district: list[str]             # main INEI district code per zone
    district_names: dict[str, str]
    existing_routes: list[list[int]]
    existing_route_ids: list[str]
    n_routes: int
    min_len: int
    max_len: int
    config: dict

    def district_name(self, zone: int) -> str:
        code = self.district[zone]
        return self.district_names.get(code, code)


def city_folder(city: str | Path) -> Path:
    """A folder with city.json, or the name of one under data/."""
    p = Path(city)
    folder = p if (p / "city.json").exists() else DATA_DIR / str(city)
    if not (folder / "city.json").exists():
        raise ValueError(f"no city.json in {p} or {DATA_DIR / str(city)}")
    return folder


def text_sha1(path: Path) -> str:
    """SHA-1 of a text file with CRLF normalised to LF (the O-D manifest's convention)."""
    return hashlib.sha1(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def manifest_hashes(manifest: dict) -> dict[str, str]:
    """O-D name -> SHA-1 of its demand text, for every matrix in the manifest."""
    out = {}
    entries = [manifest.get("central", {}), manifest.get("sensitivity_nhb_centre", {})]
    entries += manifest.get("ensemble", {}).get("members", [])
    for e in entries:
        if "file" in e and "demand_txt_sha1" in e:
            out[Path(e["file"]).stem.removeprefix("od_")] = e["demand_txt_sha1"]
    return out


def resolve_od(folder: Path, cfg: dict, od: str | None) -> tuple[str, Path, str]:
    """(name, demand file, verification note) for an O-D name or file path."""
    od = od or cfg["od_default"]
    path = Path(od)
    if od.endswith(".txt") and path.exists():
        name = path.name.removesuffix("_demand.txt").removeprefix("od_")
    else:
        name, path = od, folder / f"od_{od}_demand.txt"
    hashes = {}
    manifest = folder / cfg["od_manifest"]
    if manifest.exists():
        hashes = manifest_hashes(json.loads(manifest.read_text(encoding="utf-8")))
    if not path.exists():
        hint = (" (an ensemble member: build it with od/build_od.py in graph_construction and copy "
                f"od_{name}_demand.txt into {folder})" if name in hashes else
                f"; known O-D names: {', '.join(sorted(hashes)) or 'none'}")
        raise ValueError(f"O-D matrix {od!r} not found: no {path}{hint}")
    if name not in hashes:
        return name, path, f"not in {cfg['od_manifest']}, unchecked"
    if text_sha1(path) != hashes[name]:
        raise ValueError(f"{path} does not match the SHA-1 in {manifest.name} "
                         f"({text_sha1(path)} != {hashes[name]}); rebuild or re-copy it")
    return name, path, f"SHA-1 matches {cfg['od_manifest']}"


def load_city(city: str | Path, od: str | None = None, access: str = "none") -> City:
    if access not in ACCESS_MODES:
        raise ValueError(f"access must be one of {', '.join(ACCESS_MODES)}, not {access!r}")
    folder = city_folder(city)
    cfg = json.loads((folder / "city.json").read_text(encoding="utf-8"))

    zones = json.loads((folder / cfg["zones"]).read_text(encoding="utf-8"))["zones"]
    n = len(zones)
    if [z["id"] for z in zones] != list(range(n)):
        raise ValueError(f"{cfg['zones']}: zone ids must be 0..{n - 1} in order")
    graph = json.loads((folder / cfg["graph"]).read_text(encoding="utf-8"))
    edges = {}
    for e in graph["edges"]:
        a, b = min(e["a"], e["b"]), max(e["a"], e["b"])
        edges[(a, b)] = min(float(e["time_min"]), edges.get((a, b), float("inf")))

    od_name, od_path, od_check = resolve_od(folder, cfg, od)
    demand = read_matrix(od_path)
    if demand.shape != (n, n):
        raise ValueError(f"{od_path} is {demand.shape[0]}x{demand.shape[1]}, but {cfg['zones']} has {n} zones")

    walk = {mode: np.array([float(z[field]) for z in zones]) for mode, field in ACCESS_FIELDS.items()}
    coords = np.array([(z["lng"], z["lat"]) for z in zones], dtype=float)
    net = TransitNetwork(n, edges, demand, coords, walk.get(access))

    existing = json.loads((folder / cfg["routes_existing"]).read_text(encoding="utf-8"))["routes"]
    routes = [list(map(int, r["path"])) for r in existing]
    for r, rid in zip(routes, (r["id"] for r in existing)):
        for a, b in zip(r, r[1:]):
            if b not in net.adj[a]:
                raise ValueError(f"existing route {rid}: zones {a} and {b} are not linked in {cfg['graph']}")

    return City(name=cfg["name"], folder=folder, net=net, od=od_name, od_file=od_path, od_check=od_check, access_mode=access,
                population=np.array([float(z["population"]) for z in zones]), walk=walk,
                district=[z["district"] for z in zones], district_names=cfg.get("district_names", {}),
                existing_routes=routes, existing_route_ids=[str(r["id"]) for r in existing],
                n_routes=int(cfg["routes"]), min_len=int(cfg["min_len"]), max_len=int(cfg["max_len"]),
                config=cfg)
