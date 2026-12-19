"""Unit tests for walking times (TransitNetwork.access/egress, passenger_times), block-level
equity units (tndp.equity.Blocks), the evaluation cache limit and the city loader
(tndp.city, data/arequipa).

Run from the repository root:  python -m unittest discover tests
"""

import json
import math
import shutil
import tempfile
import unittest
from pathlib import Path

import numpy as np

from tndp import NSGA2, NSGA2Config, load_network
from tndp.city import load_city, text_sha1
from tndp.equity import Blocks, make_spec
from tndp.evaluation import evaluate, passenger_times
from tndp.network import TransitNetwork

LN2 = math.log(2.0)

#   0 --1-- 1 --1-- 2         (link times 1 minute), as in test_equity
EDGES3 = {(0, 1): 1.0, (1, 2): 1.0}
D3 = np.array([[0, 2, 2],
               [0, 0, 4],
               [4, 0, 0]], dtype=float)
TWO_ROUTES = [[0, 1], [1, 2]]       # 0 -> 2 needs a transfer: 2 + 5 = 7 minutes
ACCESS3 = np.array([1.0, 0.5, 3.0])
EGRESS3 = np.array([2.0, 0.5, 1.0])
TAU3 = np.array([[0, 1, 7], [1, 0, 1], [7, 1, 0]], dtype=float)     # TWO_ROUTES, no walking
ROOT = Path(__file__).resolve().parents[1]
AREQUIPA = ROOT / "data" / "arequipa"


def path3(access=None, egress=None) -> TransitNetwork:
    return TransitNetwork(3, EDGES3, D3, access=access, egress=egress)


def gravity(tau: np.ndarray, beta: float) -> np.ndarray:
    w = np.exp(-beta * tau)
    np.fill_diagonal(w, 0.0)
    return w @ D3.sum(axis=0)


class AccessTest(unittest.TestCase):
    def test_no_access_is_the_assignment(self):
        base = evaluate(TWO_ROUTES, path3(), 2, 8, 5.0, make_spec(path3(), beta=LN2, guard=0))
        zero = evaluate(TWO_ROUTES, path3(np.zeros(3)), 2, 8, 5.0, make_spec(path3(), beta=LN2, guard=0))
        self.assertEqual((base.att, base.trt, base.worst20, base.theil), (zero.att, zero.trt, zero.worst20, zero.theil))

    def test_access_added_at_both_ends(self):
        time, transfers = passenger_times(TWO_ROUTES, path3(ACCESS3), 5.0)
        tau = np.array([[0, 1, 7], [1, 0, 1], [7, 1, 0]], dtype=float)
        expected = tau + ACCESS3[:, None] + ACCESS3[None, :]
        np.fill_diagonal(expected, 0.0)
        self.assertTrue(np.allclose(time, expected))
        self.assertEqual(transfers[0, 2], 1)        # access does not change the itinerary

    def test_att_and_transfer_shares(self):
        base = evaluate(TWO_ROUTES, path3(), 2, 8, 5.0)
        ev = evaluate(TWO_ROUTES, path3(ACCESS3), 2, 8, 5.0)
        a = ACCESS3
        extra = (D3 * (a[:, None] + a[None, :])).sum() / D3.sum()
        self.assertAlmostEqual(ev.att, base.att + extra)
        self.assertEqual((ev.trt, ev.d0, ev.d1, ev.d2, ev.d_un), (base.trt, base.d0, base.d1, base.d2, base.d_un))

    def test_accessibility_includes_access(self):
        net = path3(ACCESS3)
        ev = evaluate(TWO_ROUTES, net, 2, 8, 5.0, make_spec(net, beta=LN2, guard=0, measure="theil"))
        tau = np.array([[0, 1, 7], [1, 0, 1], [7, 1, 0]], dtype=float) + ACCESS3[:, None] + ACCESS3[None, :]
        w = np.exp(-LN2 * tau)
        np.fill_diagonal(w, 0.0)
        acc = w @ D3.sum(axis=0)
        self.assertAlmostEqual(ev.abar, float(D3.sum(axis=1) @ acc / D3.sum()))

    def test_bad_access_rejected(self):
        for bad in (np.ones(2), np.array([1.0, -1.0, 0.0]), np.array([1.0, math.inf, 0.0])):
            with self.assertRaises(ValueError):
                path3(bad)
            with self.assertRaises(ValueError):
                path3(ACCESS3, bad)
        with self.assertRaises(ValueError):
            path3(None, EGRESS3)

    def test_egress_at_the_destination(self):
        time, _ = passenger_times(TWO_ROUTES, path3(ACCESS3, EGRESS3), 5.0)
        expected = TAU3 + ACCESS3[:, None] + EGRESS3[None, :]
        np.fill_diagonal(expected, 0.0)
        self.assertTrue(np.allclose(time, expected))
        ev = evaluate(TWO_ROUTES, path3(ACCESS3, EGRESS3), 2, 8, 5.0)
        extra = (D3.sum(axis=1) @ ACCESS3 + D3.sum(axis=0) @ EGRESS3) / D3.sum()
        self.assertAlmostEqual(ev.att, evaluate(TWO_ROUTES, path3(), 2, 8, 5.0).att + extra)

    def test_accessibility_round_trip_walks(self):
        # each walk of a round trip counts half: w = (access + egress) / 2 at both ends
        net = path3(ACCESS3, EGRESS3)
        spec = make_spec(net, beta=LN2, guard=0, measure="theil")
        ev = evaluate(TWO_ROUTES, net, 2, 8, 5.0, spec)
        w = (ACCESS3 + EGRESS3) / 2
        acc = gravity(TAU3 + w[:, None] + w[None, :], LN2)
        self.assertAlmostEqual(ev.abar, float(D3.sum(axis=1) @ acc / D3.sum()))


class BlockTest(unittest.TestCase):
    POP = np.array([4.0, 3.0, 1.0, 2.0])
    ZONE = np.array([0, 0, 1, 2])
    WALK = np.array([0.5, 2.0, 0.5, 2.0])

    def spec(self, net, blocks, measure="worst20"):
        return make_spec(net, beta=LN2, guard=0, measure=measure, blocks=blocks)

    def test_block_accessibility(self):
        net = path3(ACCESS3, EGRESS3)
        spec = self.spec(net, Blocks(self.ZONE, self.POP, self.WALK), "atk2")
        ev = evaluate(TWO_ROUTES, net, 2, 8, 5.0, spec)
        w = (ACCESS3 + EGRESS3) / 2
        a2 = gravity(TAU3 + w[None, :], LN2)                    # A''_z
        acc = np.exp(-LN2 * self.WALK) * a2[self.ZONE]          # A_b
        self.assertAlmostEqual(ev.atk2, float((self.POP / acc).sum()))
        self.assertAlmostEqual(ev.abar, float(self.POP @ acc / self.POP.sum()))
        contrib = np.bincount(self.ZONE, self.POP / acc, minlength=3)
        self.assertTrue(np.allclose(ev.equity_contrib, contrib))       # per zone, sums to f3
        self.assertEqual(spec.level, "block")

    def test_one_block_per_zone_is_the_zone_level(self):
        net = path3(ACCESS3, EGRESS3)
        blocks = Blocks(np.arange(3), D3.sum(axis=1), (ACCESS3 + EGRESS3) / 2)
        for measure in ("worst20", "theil", "atk2", "log"):
            zone = evaluate(TWO_ROUTES, net, 2, 8, 5.0, self.spec(net, None, measure))
            block = evaluate(TWO_ROUTES, net, 2, 8, 5.0, self.spec(net, blocks, measure))
            for f in ("worst20", "theil", "atk2", "f3_log", "abar"):
                self.assertAlmostEqual(getattr(zone, f), getattr(block, f), msg=(measure, f))

    def test_split_blocks_change_nothing(self):
        # a block split in two with the same zone and walk, and an empty block, change no measure
        net = path3(ACCESS3)
        split = Blocks(np.array([0, 0, 0, 1, 2, 2]), np.array([4.0, 1.0, 2.0, 1.0, 2.0, 0.0]),
                       np.array([0.5, 2.0, 2.0, 0.5, 2.0, 9.0]))
        a = evaluate(TWO_ROUTES, net, 2, 8, 5.0, self.spec(net, Blocks(self.ZONE, self.POP, self.WALK)))
        b = evaluate(TWO_ROUTES, net, 2, 8, 5.0, self.spec(net, split))
        for f in ("worst20", "theil", "atk2", "f3_log", "abar"):
            self.assertAlmostEqual(getattr(a, f), getattr(b, f), msg=f)
        self.assertEqual(len(self.spec(net, split).population), 4)

    def test_worst_share_over_blocks(self):
        # 20% of 10 people = 2: the worst-served blocks are chosen among blocks, not zones
        net = path3()
        spec = self.spec(net, Blocks(self.ZONE, self.POP, self.WALK))
        ev = evaluate(TWO_ROUTES, net, 2, 8, 5.0, spec)
        acc = np.exp(-LN2 * self.WALK) * gravity(TAU3, LN2)[self.ZONE]
        order = np.argsort(acc)
        take = np.clip(2.0 - (np.cumsum(self.POP[order]) - self.POP[order]), 0, self.POP[order])
        self.assertAlmostEqual(ev.worst20, float(take @ acc[order] / 2.0))

    def test_bad_blocks_rejected(self):
        for bad in (Blocks(np.array([0, 3]), np.ones(2), np.zeros(2)),
                    Blocks(np.array([0, 1]), np.ones(3), np.zeros(2)),
                    Blocks(np.array([0, 1]), np.zeros(2), np.zeros(2)),
                    Blocks(np.array([0, 1]), np.ones(2), np.array([0.0, -1.0]))):
            with self.assertRaises(ValueError):
                self.spec(path3(), bad)


class CacheLimitTest(unittest.TestCase):
    def test_results_do_not_change(self):
        net = load_network(ROOT / "data" / "mandl_network.csv", ROOT / "data" / "mandl_demand.txt")
        runs = []
        for limit in (0, 150):
            cfg = NSGA2Config(pop_size=40, generations=8, seed=3, n_routes=6, min_route_len=2, max_route_len=8,
                              verbose=False, cache_limit=limit)
            algo = NSGA2(net, cfg)
            _, front = algo.run()
            runs.append(([i.objectives for i in front], [{k: v for k, v in h.items() if k != "seconds"}
                                                         for h in algo.history], len(algo._cache)))
        self.assertEqual(runs[0][0], runs[1][0])
        self.assertEqual([{k: v for k, v in h.items() if k != "evaluations"} for h in runs[0][1]],
                         [{k: v for k, v in h.items() if k != "evaluations"} for h in runs[1][1]])
        self.assertLessEqual(runs[1][2], 150)
        self.assertEqual(runs[0][1][-1]["evaluations"], runs[0][2])     # unbounded: evaluations = cache size


class PopulationTest(unittest.TestCase):
    def test_population_replaces_the_proxy(self):
        net = path3()
        pop = np.array([1.0, 0.0, 9.0])
        spec = make_spec(net, beta=LN2, guard=0, population=pop)
        self.assertTrue(np.array_equal(spec.population, pop))
        self.assertTrue(np.array_equal(spec.opportunities, D3.sum(axis=0)))
        ev = evaluate(TWO_ROUTES, net, 2, 8, 5.0, spec)
        ev_proxy = evaluate(TWO_ROUTES, net, 2, 8, 5.0, make_spec(net, beta=LN2, guard=0))
        self.assertNotAlmostEqual(ev.abar, ev_proxy.abar)

    def test_bad_population_rejected(self):
        for bad in (np.ones(2), np.array([1.0, -1.0, 0.0]), np.zeros(3)):
            with self.assertRaises(ValueError):
                make_spec(path3(), beta=LN2, guard=0, population=bad)


@unittest.skipUnless((AREQUIPA / "city.json").exists(), "data/arequipa not imported")
class ArequipaTest(unittest.TestCase):
    def test_load(self):
        city = load_city("arequipa", access="tobler")
        self.assertEqual(city.net.n, 125)
        self.assertEqual((len(city.existing_routes), len(city.duplicate_routes)), (137, 16))
        self.assertEqual((city.n_routes, city.min_len, city.max_len), (137, 3, 23))
        self.assertEqual(city.beta, 0.059429)
        self.assertTrue(np.array_equal(city.net.access, city.walk_to_stop["tobler"]))
        self.assertTrue(np.array_equal(city.net.egress, city.walk_from_stop["tobler"]))
        self.assertFalse(np.array_equal(city.net.access, city.net.egress))
        self.assertIn("matches", city.od_check)
        self.assertAlmostEqual(np.trace(city.net.demand), 0.0)
        self.assertIsNone(load_city("arequipa").net.access)
        flat = load_city("arequipa", access="flat").net
        self.assertTrue(np.array_equal(flat.egress, flat.access))
        # every zone's walks are the population-weighted means of its blocks' (rounded to 0.01)
        b = city.blocks
        self.assertEqual(b.population.sum(), city.population.sum())
        for walks, zone_walks in ((b.walk_to_stop, city.walk_to_stop), (b.walk_from_stop, city.walk_from_stop)):
            mean = np.bincount(b.zone, b.population * walks["tobler"], minlength=125) / city.population
            self.assertLess(np.abs(mean - zone_walks["tobler"]).max(), 0.01)
        # the kept routes have no duplicates; each dropped one repeats a kept one
        ev = evaluate(city.existing_routes, city.net, 3, 23, 5.0)
        self.assertAlmostEqual(ev.violation, 4 / 125 + ev.unserved / 100)

    def test_od_checks(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp) / "arequipa"
            shutil.copytree(AREQUIPA, folder)
            with self.assertRaisesRegex(ValueError, "ensemble member"):
                load_city(folder, od="v1_beta1.35_draw03")
            with self.assertRaisesRegex(ValueError, "known O-D names"):
                load_city(folder, od="nonexistent")
            # an ensemble member is found by name and checked against the manifest
            central = (folder / "od_v1_central_demand.txt").read_bytes()
            (folder / "od_v1_beta1_draw00_demand.txt").write_bytes(central)     # same SHA-1 in the manifest
            self.assertIn("matches", load_city(folder, od="v1_beta1_draw00").od_check)
            (folder / "od_v1_beta0.85_draw00_demand.txt").write_bytes(central)
            with self.assertRaisesRegex(ValueError, "SHA-1"):
                load_city(folder, od="v1_beta0.85_draw00")

    def test_manifest_hash_ignores_line_endings(self):
        manifest = json.loads((AREQUIPA / "od_v1_ensemble.json").read_text(encoding="utf-8"))
        self.assertEqual(text_sha1(AREQUIPA / "od_v1_central_demand.txt"), manifest["central"]["demand_txt_sha1"])


if __name__ == "__main__":
    unittest.main()
