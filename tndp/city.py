"""Real-city instances: a folder with ``city.json`` (see data/arequipa/README.md).

``city.json`` names the zone, graph, existing-routes and O-D manifest files and gives
the default O-D matrix, the route constraints and the district names.  Compared with a
benchmark instance a city adds:

* census population per zone and per census block (the equity objective's p_z
  instead of the outgoing-demand proxy, and block-level equity units),
* the walking time between each zone and its stop, flat (5 km/h, the same both ways)
  or with slope (Tobler: home -> stop at a trip's origin, stop -> home at its
  destination); ``access="flat"|"tobler"`` adds them to every trip
  (:func:`tndp.evaluation.passenger_times`), ``"none"`` leaves the evaluation as on
  the benchmarks.  Zone values are the population-weighted means of the blocks',
* today's route network, to evaluate it with the same code (duplicate routes, the
  same zone sequence either way, are dropped; ``City.duplicate_routes`` lists them),
* the accessibility beta calibrated with the O-D model (``city.json`` "beta").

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

from .equity import Blocks
from .evaluation import canonical_route
from .network import TransitNetwork, read_matrix

ACCESS_MODES = ("none", "flat", "tobler")
# zone fields: (walk to the stop, walk back from the stop)
ACCESS_FIELDS = {"flat": ("mean_walk_min", "mean_walk_min"),
                 "tobler": ("mean_walk_tobler_min", "mean_walk_tobler_from_stop_min")}
DATA_DIR = Path(__file__).resolve().parents[1] / "data"


@dataclass
class CityBlocks:
    """Census blocks (fine_to_coarse.json): zone, district, population and walks in minutes."""
    zone: np.ndarray
    district: list[str]
    population: np.ndarray
    walk_to_stop: dict[str, np.ndarray]      # "flat"/"tobler"
    walk_from_stop: dict[str, np.ndarray]

    def walk_term(self, access: str) -> np.ndarray:
        """(to + from) / 2 per block; zeros for access "none"."""
        if access == "none":
            return np.zeros(len(self.zone))
        return (self.walk_to_stop[access] + self.walk_from_stop[access]) / 2.0

    def equity_blocks(self, access: str) -> Blocks:
        return Blocks(zone=self.zone, population=self.population, walk=self.walk_term(access))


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
    walk_to_stop: dict[str, np.ndarray]     # "flat"/"tobler" -> minutes per zone (trip origin)
    walk_from_stop: dict[str, np.ndarray]   # "flat"/"tobler" -> minutes per zone (trip destination)
    district: list[str]             # main INEI district code per zone
    district_names: dict[str, str]
    blocks: CityBlocks | None
    beta: float | None              # accessibility beta calibrated with the O-D model
    existing_routes: list[list[int]]        # today's network without duplicates
    existing_route_ids: list[str]
    duplicate_routes: list[tuple[str, str]]     # (dropped route id, the kept route it repeats)
    n_routes: int
    min_len: int
    max_len: int
    config: dict

    def district_name(self, zone: int) -> str:
        return self.district_names.get(self.district[zone], self.district[zone])

    def equity_blocks(self) -> Blocks | None:
        """Block units for make_spec with this city's access mode (None without blocks)."""
        return None if self.blocks is None else self.blocks.equity_blocks(self.access_mode)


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

    to_stop = {m: np.array([float(z[f]) for z in zones]) for m, (f, _) in ACCESS_FIELDS.items()}
    from_stop = {m: np.array([float(z[f]) for z in zones]) for m, (_, f) in ACCESS_FIELDS.items()}
    coords = np.array([(z["lng"], z["lat"]) for z in zones], dtype=float)
    net = TransitNetwork(n, edges, demand, coords, to_stop.get(access), from_stop.get(access))
    population = np.array([float(z["population"]) for z in zones])
    blocks = load_blocks(folder / cfg["blocks"], population) if "blocks" in cfg else None

    existing = json.loads((folder / cfg["routes_existing"]).read_text(encoding="utf-8"))["routes"]
    routes, ids, duplicates, kept = [], [], [], {}
    for r in existing:
        path = list(map(int, r["path"]))
        for a, b in zip(path, path[1:]):
            if b not in net.adj[a]:
                raise ValueError(f"existing route {r['id']}: zones {a} and {b} are not linked in {cfg['graph']}")
        key = canonical_route(path)
        if key in kept:
            duplicates.append((str(r["id"]), kept[key]))
            continue
        kept[key] = str(r["id"])
        routes.append(path)
        ids.append(str(r["id"]))

    return City(name=cfg["name"], folder=folder, net=net, od=od_name, od_file=od_path, od_check=od_check,
                access_mode=access, population=population, walk_to_stop=to_stop, walk_from_stop=from_stop,
                district=[z["district"] for z in zones], district_names=cfg.get("district_names", {}),
                blocks=blocks, beta=cfg.get("beta"), existing_routes=routes, existing_route_ids=ids,
                duplicate_routes=duplicates, n_routes=int(cfg["routes"]), min_len=int(cfg["min_len"]),
                max_len=int(cfg["max_len"]), config=cfg)


def load_blocks(path: Path, zone_population: np.ndarray) -> CityBlocks:
    """Blocks of fine_to_coarse.json; their populations must add up to the zones'."""
    ftc = json.loads(path.read_text(encoding="utf-8"))
    rows = ftc["blocks"]       # [row, district, TNDP fine zone, fine zone, coarse zone, flat, Tobler to stop]
    zone = np.array([r[4] for r in rows], dtype=np.intp)
    population = np.array(ftc["block_population"], dtype=float)
    flat = np.array([r[5] for r in rows], dtype=float)
    blocks = CityBlocks(zone=zone, district=[r[1] for r in rows], population=population,
                        walk_to_stop={"flat": flat, "tobler": np.array([r[6] for r in rows], dtype=float)},
                        walk_from_stop={"flat": flat, "tobler": np.array(ftc["block_tobler_from_stop_min"], dtype=float)})
    n = len(zone_population)
    if len(population) != len(zone) or (zone < 0).any() or (zone >= n).any():
        raise ValueError(f"{path.name}: block zones must be in 0..{n - 1}, one population per block")
    for m in ("flat", "tobler"):
        for w in (blocks.walk_to_stop[m], blocks.walk_from_stop[m]):
            if len(w) != len(zone) or not np.isfinite(w).all() or (w < 0).any():
                raise ValueError(f"{path.name}: every block needs finite {m} walks >= 0")
    if not np.array_equal(np.bincount(zone, population, minlength=n), zone_population):
        raise ValueError(f"{path.name}: block populations do not add up to the zone populations")
    return blocks
