"""Re-evaluate the Mandl route sets published in Mumford (2013), IEEE CEC, Table III,
with this project's evaluator and compare against the published values.

Also checks that data/mandl_literature_solutions.txt holds the same route sets and
recomputes the passenger lower bound (Mumford 2013, Table II: 10.0058).
See docs/mandl_verification.md.  Run from the repo root: python tools/verify_mandl.py
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from tndp.network import load_network
from tndp.evaluation import evaluate

net = load_network("data/mandl_network.csv", "data/mandl_demand.txt")

# Mumford (2013), IEEE CEC, Table III (p. 8): routes (1-based) and published
# Cp, Co, d0, d1, d2, dun (SEAMO2 values, not the bracketed Fan et al. 2009 ones).
T3 = {
 (4, "passenger"): (["1-2-3-6-8-10-11-13", "9-15-6-4-12-11-13-14", "14-10-7-15-6-4-2-1", "12-11-10-8-6-4-5-2"],
                    (10.57, 149, 90.43, 9.57, 0.00, 0.00)),
 (4, "operator"):  (["9-15", "1-2-4-5", "11-10-7-15-8-6-3-2", "14-13-11-12"],
                    (13.88, 63, 61.08, 36.61, 2.31, 0.00)),
 (6, "passenger"): (["1-2-3-6-15-7-10-11", "12-11-13-14-10-7-15-9", "1-2-5-4-6-8-10-11", "1-2-3-6-8-10-13-11",
                     "1-2-4-12-11-10-14-13", "1-2-5-4-6-8-15-7"],
                    (10.27, 221, 95.38, 4.56, 0.06, 0.00)),
 (6, "operator"):  (["10-11-13", "1-2-3-6-8-15-7-10", "5-4-2", "14-13", "12-11", "9-15"],
                    (13.48, 63, 70.91, 25.50, 2.95, 0.64)),
 (7, "passenger"): (["1-2-5-4-12-11-10-13", "9-15-7-10-14-13-11-12", "3-2-5-4-6-8-10-14", "8-10-11-12-4-2-3-6",
                     "1-2-3-6-8-10-11-13", "14-10-7-15-6-3-2-1", "10-7-15-8-6-4-2-1"],
                    (10.22, 264, 96.47, 3.34, 0.19, 0.00)),
 (7, "operator"):  (["12-11-13", "14-13", "5-4", "11-10", "10-7-15-8-6-3-2-1", "4-2", "9-15"],
                    (14.25, 63, 65.13, 22.93, 10.34, 1.61)),
 (8, "passenger"): (["1-2-3-6-15-7-10-13", "9-15-8-6-3-2-5-4", "15-7-10-14-13-11-12-4", "1-2-4-6-8-15-7-10",
                     "13-11-10-8-6-3-2-1", "1-2-5-4-12-11-13-14", "11-13-14-10-8-6-4-5", "9-15-7-10-11-12-4-5"],
                    (10.17, 291, 97.56, 2.31, 0.13, 0.00)),
 (8, "operator"):  (["12-11", "5-4", "13-14", "9-15", "1-2", "11-13", "2-4", "11-10-7-15-8-6-3-2"],
                    (14.45, 63, 57.93, 31.92, 9.70, 0.45)),
}

# Route sets as stored in data/mandl_literature_solutions.txt
blocks, cur = {}, None
for line in open("data/mandl_literature_solutions.txt", encoding="utf-8"):
    line = line.strip()
    if not line: continue
    if line.startswith("Mumford (2013)"):
        cur = line; blocks[cur] = []
    elif cur and "-" in line and line[0].isdigit():
        blocks[cur].append(line)
    elif not line.isdigit():
        cur = None
canon = lambda rs: sorted(min(tuple(map(int, r.split("-"))), tuple(map(int, r.split("-")))[::-1]) for r in rs)

rows = []
for (k, who), (routes, pub) in T3.items():
    fkey = f"Mumford (2013) {k} best {who}"
    same = canon(blocks.get(fkey, [])) == canon(routes)
    ev = evaluate([[int(x) - 1 for x in r.split("-")] for r in routes], net, 2, 8, 5.0)
    ours = (ev.att, ev.trt, ev.d0, ev.d1, ev.d2, ev.d_un)
    rows.append((k, who, same, ev.violation, ours, pub))
    print(f"{k} {who:9s} file-matches-paper={same} feasible={ev.violation==0}")
    for name, o, p in zip(["ATT", "TRT", "d0", "d1", "d2", "d_un"], ours, pub):
        print(f"    {name:4s} ours {o:9.4f}  paper {p:8.2f}  diff {o-p:+.4f}")

# Lower bounds (Mumford 2013 Table II: LBpass 10.0058, LBop 63)
D = net.demand
print("LB_pass (demand-weighted street shortest path):", round(float((D * net.dist).sum() / D.sum()), 4))
# MST weight (part of Mumford's LB_op definition)
import heapq
seen, tot, h = {0}, 0.0, [(t, v) for v, t in net.adj[0].items()]
heapq.heapify(h)
while h:
    t, v = heapq.heappop(h)
    if v in seen: continue
    seen.add(v); tot += t
    for w, tw in net.adj[v].items():
        if w not in seen: heapq.heappush(h, (tw, w))
print("MST weight:", tot, " links:", sum(len(a) for a in net.adj) // 2)
