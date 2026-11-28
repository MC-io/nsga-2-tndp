"""Convert RenatoArbex/TransitNetworkDesign instances to this project's format.

Source (1-based ids):  *_links.txt  from,to,travel_time   (both directions listed)
                       *_demand.txt from,to,demand        (sparse)
                       *_nodes.txt  id,lat,lon,terminal
Target (0-based ids):  <name>_network.csv  from,to,time   (one row per undirected link)
                       <name>_demand.txt   n x n matrix
                       <name>_coords.txt   n x 2 (x y)
"""
import csv
import sys
from pathlib import Path

import numpy as np

src_root, dst = Path(sys.argv[1]), Path(sys.argv[2])
INSTANCES = {
    "mandl": "Mandl/Mandl1/mandl1",
    "mumford0": "Mumford/Mumford0/mumford0",
    "mumford1": "Mumford/Mumford1/mumford1",
    "mumford2": "Mumford/Mumford2/mumford2",
    "mumford3": "Mumford/Mumford3/mumford3",
}


def rows(path):
    with open(path, newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


for name, stem in INSTANCES.items():
    nodes = rows(src_root / f"{stem}_nodes.txt")
    ids = [int(r["id"]) for r in nodes]
    n = len(ids)
    assert ids == list(range(1, n + 1)), f"{name}: node ids not 1..n"

    links = {}
    for r in rows(src_root / f"{stem}_links.txt"):
        u, v, t = int(r["from"]) - 1, int(r["to"]) - 1, float(r["travel_time"])
        assert 0 <= u < n and 0 <= v < n and u != v and t > 0, (name, r)
        key = (min(u, v), max(u, v))
        if key in links:
            assert links[key] == t, f"{name}: link {key} has asymmetric times {links[key]} / {t}"
        links[key] = t
    directed = len(rows(src_root / f"{stem}_links.txt"))

    D = np.zeros((n, n))
    for r in rows(src_root / f"{stem}_demand.txt"):
        u, v, d = int(r["from"]) - 1, int(r["to"]) - 1, float(r["demand"])
        assert 0 <= u < n and 0 <= v < n and d >= 0, (name, r)
        assert D[u, v] == 0, f"{name}: duplicate demand entry {r}"
        D[u, v] = d

    xy = np.array([[float(r["lon"]), float(r["lat"])] for r in nodes])

    with open(dst / f"{name}_network.csv", "w", newline="") as f:
        f.write("from,to,time\n")
        for (u, v), t in sorted(links.items()):
            f.write(f"{u},{v},{t:g}\n")
    np.savetxt(dst / f"{name}_demand.txt", D, fmt="%g")
    np.savetxt(dst / f"{name}_coords.txt", xy, fmt="%.6f")

    print(f"{name:9s} nodes={n:4d} links={len(links):4d} (directed rows {directed}) "
          f"demand total={D.sum():9.0f} symmetric={np.allclose(D, D.T)} diag_zero={not np.diag(D).any()}")
