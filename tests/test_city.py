"""Unit tests for walking access times (TransitNetwork.access, passenger_times) and the
city loader (tndp.city, data/arequipa).

Run from the repository root:  python -m unittest discover tests
"""

import json
import math
import shutil
import tempfile
import unittest
from pathlib import Path

import numpy as np

from tndp.city import load_city, text_sha1
from tndp.equity import make_spec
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
AREQUIPA = Path(__file__).resolve().parents[1] / "data" / "arequipa"


def path3(access=None) -> TransitNetwork:
    return TransitNetwork(3, EDGES3, D3, access=access)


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
        self.assertEqual(len(city.existing_routes), 153)
        self.assertEqual((city.n_routes, city.min_len, city.max_len), (153, 3, 23))
        self.assertTrue(np.array_equal(city.net.access, city.walk["tobler"]))
        self.assertIn("matches", city.od_check)
        self.assertAlmostEqual(np.trace(city.net.demand), 0.0)
        self.assertIsNone(load_city("arequipa").net.access)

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
