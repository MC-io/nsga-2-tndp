"""Unit tests for the equity objective (tndp.equity) and the 3-D hypervolume.

Run from the repository root:  python -m unittest discover tests
"""

import itertools
import math
import random
import unittest

import numpy as np

from tndp.equity import (accessibility, accessibility_upper_bound, atkinson2, default_beta, log_mean,
                         make_spec, median_street_time, theil, worst_served, worst_served_contrib,
                         zone_weights)
from tndp.evaluation import evaluate
from tndp.network import TransitNetwork, grid_instance
from tndp.nsga2 import NSGA2, NSGA2Config, hypervolume_2d, hypervolume_3d, normalise

LN2 = math.log(2.0)

#   0 --1-- 1 --1-- 2         (link times 1 minute)
#
# Demand chosen so that every zone has population 4:
#   p = row sums    = (4, 4, 4)
#   O = column sums = (4, 2, 6)
EDGES3 = {(0, 1): 1.0, (1, 2): 1.0}
D3 = np.array([[0, 2, 2],
               [0, 0, 4],
               [4, 0, 0]], dtype=float)
ONE_ROUTE = [[0, 1, 2]]
TWO_ROUTES = [[0, 1], [1, 2]]       # 0 -> 2 needs a transfer: 2 + 5 = 7 minutes


def path3() -> TransitNetwork:
    return TransitNetwork(3, EDGES3, D3)


class TheilTest(unittest.TestCase):
    def test_equal_accessibility_gives_zero(self):
        for p in (np.array([1.0, 1.0, 1.0]), np.array([5.0, 0.5, 2.0, 7.0])):
            f3, c, abar = theil(np.full(len(p), 3.7), p)
            self.assertAlmostEqual(f3, 0.0, places=15)
            self.assertTrue(np.allclose(c, 0.0))
            self.assertAlmostEqual(abar, 3.7)

    def test_equal_accessibility_through_evaluate(self):
        # Two zones, symmetric demand: A_0 = A_1 by symmetry.
        net = TransitNetwork(2, {(0, 1): 3.0}, np.array([[0, 5.0], [5.0, 0]]))
        ev = evaluate([[0, 1]], net, 2, 8, 5.0, make_spec(net, guard=0, measure="theil"))
        self.assertAlmostEqual(ev.equity, 0.0, places=15)
        self.assertEqual(ev.violation, 0.0)

    def test_hand_checked_example(self):
        # beta = ln 2, so exp(-beta t) = 2^-t.  One route 0-1-2: tau = |i - j|.
        #   A_0 = O_1/2 + O_2/4 = 1 + 1.5 = 2.5
        #   A_1 = O_0/2 + O_2/2 = 2 + 3   = 5
        #   A_2 = O_0/4 + O_1/2 = 1 + 1   = 2
        #   Abar = 9.5 / 3;  f3 = (1/3) sum x ln x, x = A / Abar
        net = path3()
        ev = evaluate(ONE_ROUTE, net, 2, 8, 5.0, make_spec(net, beta=LN2, guard=0, measure="theil"))
        x = np.array([2.5, 5.0, 2.0]) / (9.5 / 3)
        self.assertAlmostEqual(ev.abar, 9.5 / 3, places=12)
        self.assertAlmostEqual(ev.equity, float((x * np.log(x)).sum() / 3), places=12)
        self.assertAlmostEqual(ev.equity, 0.0814479377, places=9)
        # worst-served 20% of 12 people = 2.4 people, all in zone 2 (A = 2)
        self.assertAlmostEqual(ev.worst20, 2.0, places=12)

    def test_transfer_penalty_enters_travel_time(self):
        # Routes 0-1 and 1-2: 0 <-> 2 is 1 + 1 + 5 = 7 minutes.
        net = path3()
        ev = evaluate(TWO_ROUTES, net, 2, 8, 5.0, make_spec(net, beta=LN2, guard=0, measure="theil"))
        A = np.array([2 / 2 + 6 / 2 ** 7, 4 / 2 + 6 / 2, 4 / 2 ** 7 + 2 / 2])
        self.assertAlmostEqual(ev.abar, A.mean(), places=12)
        self.assertAlmostEqual(ev.equity, 0.289771680021601, places=12)

    def test_unreachable_pairs_contribute_zero(self):
        # Route 0-1 only: node 2 is not served (infeasible), so A_0 = O_1/2 and
        # A_2 = 0 (no transit connection at all).
        net = path3()
        ev = evaluate([[0, 1]], net, 2, 8, 5.0, make_spec(net, beta=LN2, guard=0, measure="theil"))
        self.assertGreater(ev.violation, 0.0)
        p, opp = zone_weights(net)
        time = np.array([[0, 1, np.inf], [1, 0, np.inf], [np.inf, np.inf, 0]])
        acc = accessibility(time, opp, LN2)
        self.assertTrue(np.allclose(acc, [1.0, 2.0, 0.0]))
        self.assertAlmostEqual(ev.equity, theil(acc, p)[0], places=12)
        self.assertTrue(math.isfinite(ev.equity))

    def test_contributions_sum_to_f3(self):
        rng = np.random.default_rng(3)
        for _ in range(20):
            n = int(rng.integers(2, 12))
            acc, p = rng.uniform(0.1, 50, n), rng.uniform(0, 10, n)
            f3, c, _ = theil(acc, p)
            self.assertAlmostEqual(float(c.sum()), f3, places=12)
            self.assertGreaterEqual(f3, -1e-15)      # Theil index is non-negative
        net = grid_instance(4, 4, seed=2)
        spec = make_spec(net, guard=0, measure="theil")
        routes = [net.shortest_path(s, t) for s, t in ((0, 15), (3, 12), (1, 13), (4, 7), (2, 14), (8, 11))]
        ev = evaluate(routes, net, 2, 8, 5.0, spec)
        self.assertEqual(len(ev.equity_contrib), net.n)
        self.assertAlmostEqual(float(ev.equity_contrib.sum()), ev.equity, places=12)

    def test_worst_served_splits_the_boundary_zone(self):
        acc, p = np.array([3.0, 1.0, 2.0]), np.array([3.0, 1.0, 1.0])   # P = 5
        self.assertAlmostEqual(worst_served(acc, p, 0.2), 1.0)          # 1 person, zone A=1
        self.assertAlmostEqual(worst_served(acc, p, 0.3), (1 * 1 + 0.5 * 2) / 1.5)
        self.assertAlmostEqual(worst_served(acc, p, 1.0), float(p @ acc / p.sum()))


class BetaTest(unittest.TestCase):
    def test_median_and_beta(self):
        # Pairs with demand: (0,1) t=1 w=2, (1,2) t=1 w=4, (0,2) t=2 w=2, (2,0) t=2 w=4.
        # Pairs with t <= 1 carry 6 of 12 -> median 1.
        net = path3()
        self.assertEqual(median_street_time(net), 1.0)
        self.assertAlmostEqual(default_beta(net), LN2)
        self.assertAlmostEqual(make_spec(net, guard=0).beta, LN2)
        self.assertEqual(make_spec(net, beta=0.3, guard=0).beta, 0.3)

    def test_median_weighting(self):
        # Heavier demand on the long pair moves the median to 2.
        D = D3.copy()
        D[2, 0] = 20
        self.assertEqual(median_street_time(TransitNetwork(3, EDGES3, D)), 2.0)


class GuardTest(unittest.TestCase):
    def setUp(self):
        self.net = path3()
        self.abar_one = 9.5 / 3                                   # ONE_ROUTE, beta = ln 2
        self.abar_two = (2 / 2 + 6 / 2 ** 7 + 5 + 4 / 2 ** 7 + 2 / 2) / 3   # TWO_ROUTES

    def ev(self, routes, guard, ref=ONE_ROUTE):
        return evaluate(routes, self.net, 2, 8, 5.0, make_spec(self.net, LN2, guard, ref, measure="theil"))

    def test_reference_itself_is_feasible(self):
        for guard in (0.8, 0.9, 1.0):
            e = self.ev(ONE_ROUTE, guard)
            self.assertEqual(e.guard_shortfall, 0.0)
            self.assertEqual(e.violation, 0.0)

    def test_guard_triggers(self):
        self.assertLess(self.abar_two, 0.9 * self.abar_one)       # 2.359 < 2.85
        base = evaluate(TWO_ROUTES, self.net, 2, 8, 5.0)
        self.assertEqual(base.violation, 0.0)                      # feasible without f3
        e = self.ev(TWO_ROUTES, 0.9)
        floor = 0.9 * self.abar_one
        self.assertAlmostEqual(e.guard_shortfall, (floor - self.abar_two) / floor, places=12)
        self.assertAlmostEqual(e.violation, base.violation + e.guard_shortfall, places=15)
        self.assertGreater(e.violation, 0.0)

    def test_guard_threshold(self):
        ratio = self.abar_two / self.abar_one                      # about 0.745
        self.assertEqual(self.ev(TWO_ROUTES, ratio - 1e-9).guard_shortfall, 0.0)
        self.assertGreater(self.ev(TWO_ROUTES, ratio + 1e-6).guard_shortfall, 0.0)

    def test_guard_off(self):
        e = self.ev(TWO_ROUTES, 0.0, ref=None)
        self.assertEqual(e.guard_shortfall, 0.0)
        self.assertEqual(e.violation, 0.0)
        with self.assertRaises(ValueError):
            make_spec(self.net, LN2, 0.9, None)                  # guard on but no reference

    def test_two_objective_mode_unchanged(self):
        e2 = evaluate(TWO_ROUTES, self.net, 2, 8, 5.0)
        e3 = self.ev(TWO_ROUTES, 0.9)
        self.assertIsNone(e2.equity)
        self.assertEqual(e2.objectives, (e2.att, e2.trt))
        self.assertEqual(e3.objectives, (e2.att, e2.trt, e3.equity))
        self.assertEqual((e3.att, e3.trt, e3.d0, e3.d1), (e2.att, e2.trt, e2.d0, e2.d1))


class LogMeasureTest(unittest.TestCase):
    """f3_log = (1/P) sum_z p_z ln A_z, maximised (Atkinson EDE with aversion 1)."""

    def test_hand_checked_example(self):
        # Same 3-zone example as TheilTest: A = (2.5, 5, 2), p = (4, 4, 4).
        net = path3()
        ev = evaluate(ONE_ROUTE, net, 2, 8, 5.0, make_spec(net, beta=LN2, guard=0, measure="log"))
        expected = (math.log(2.5) + math.log(5.0) + math.log(2.0)) / 3
        self.assertAlmostEqual(ev.f3_log, expected, places=12)
        self.assertAlmostEqual(ev.equity, expected, places=12)
        # EDE = population-weighted geometric mean = (2.5 * 5 * 2)^(1/3)
        self.assertAlmostEqual(math.exp(ev.f3_log), 25.0 ** (1 / 3), places=12)
        self.assertTrue(ev.equity_max)
        self.assertEqual(ev.objectives, (ev.att, ev.trt, -ev.f3_log))   # minimised internally

    def test_both_measures_reported(self):
        net = path3()
        e_t = evaluate(TWO_ROUTES, net, 2, 8, 5.0, make_spec(net, beta=LN2, guard=0, measure="theil"))
        e_l = evaluate(TWO_ROUTES, net, 2, 8, 5.0, make_spec(net, beta=LN2, guard=0, measure="log"))
        for e in (e_t, e_l):
            self.assertAlmostEqual(e.theil, 0.289771680021601, places=12)
        self.assertEqual(e_t.equity, e_t.theil)
        self.assertEqual(e_l.equity, e_l.f3_log)
        self.assertEqual((e_t.f3_log, e_t.abar, e_t.worst20), (e_l.f3_log, e_l.abar, e_l.worst20))
        self.assertEqual(e_t.objectives[2], e_t.theil)
        self.assertEqual(e_l.objectives[2], -e_l.f3_log)

    def test_contributions_sum_to_f3_log(self):
        rng = np.random.default_rng(5)
        for _ in range(20):
            n = int(rng.integers(2, 12))
            acc, p = rng.uniform(0.1, 50, n), rng.uniform(0, 10, n)
            p[rng.integers(n)] = 0.0                                  # a zone without population
            f, c = log_mean(acc, p)
            self.assertAlmostEqual(float(c.sum()), f, places=12)
            self.assertTrue(np.isfinite(c).all())
        net = grid_instance(4, 4, seed=2)
        routes = [net.shortest_path(s, t) for s, t in ((0, 15), (3, 12), (1, 13), (4, 7), (2, 14), (8, 11))]
        ev = evaluate(routes, net, 2, 8, 5.0, make_spec(net, guard=0, measure="log"))
        self.assertAlmostEqual(float(ev.equity_contrib.sum()), ev.f3_log, places=12)

    def test_monotone_in_every_zone(self):
        # Raising any populated zone's accessibility raises f3_log (strictly).
        rng = np.random.default_rng(11)
        for _ in range(200):
            n = int(rng.integers(2, 10))
            acc, p = rng.uniform(0.5, 100, n), rng.uniform(0.1, 10, n)
            base = log_mean(acc, p)[0]
            for z in range(n):
                up = acc.copy()
                up[z] *= 1.0 + rng.uniform(1e-3, 2.0)
                self.assertGreater(log_mean(up, p)[0], base)

    def test_theil_is_not_monotone(self):
        # Contrast: raising the best-served zone raises Theil (worse), but raises f3_log (better).
        acc, p = np.array([2.0, 3.0, 5.0]), np.ones(3)
        up = acc.copy()
        up[2] += 1.0
        self.assertGreater(theil(up, p)[0], theil(acc, p)[0])
        self.assertGreater(log_mean(up, p)[0], log_mean(acc, p)[0])

    def test_equal_split_beats_unequal_at_same_mean(self):
        p = np.ones(4)
        self.assertGreater(log_mean(np.full(4, 3.0), p)[0], log_mean(np.array([1.0, 2.0, 4.0, 5.0]), p)[0])

    def test_unpopulated_and_unreachable_zones(self):
        p = np.array([1.0, 0.0, 2.0])
        f, c = log_mean(np.array([2.0, 0.0, 4.0]), p)       # zone 1 has A = 0 but no population
        self.assertEqual(c[1], 0.0)
        self.assertAlmostEqual(f, (math.log(2.0) + 2 * math.log(4.0)) / 3)
        f, c = log_mean(np.array([0.0, 1.0, 4.0]), p)       # populated zone without access
        self.assertEqual(f, -math.inf)
        # Through evaluate: route 0-1 only leaves zone 2 unreachable (an infeasible set).
        net = path3()
        ev = evaluate([[0, 1]], net, 2, 8, 5.0, make_spec(net, beta=LN2, guard=0, measure="log"))
        self.assertGreater(ev.violation, 0.0)
        self.assertEqual(ev.f3_log, -math.inf)
        self.assertEqual(ev.objectives[2], math.inf)
        self.assertFalse(math.isnan(ev.objectives[2]))

    def test_upper_bound(self):
        net = grid_instance(4, 4, seed=2)
        spec = make_spec(net, guard=0, measure="log")
        bound = log_mean(accessibility_upper_bound(net, spec.opportunities, spec.beta), spec.population)[0]
        routes = [net.shortest_path(s, t) for s, t in ((0, 15), (3, 12), (1, 13), (4, 7), (2, 14), (8, 11))]
        self.assertLess(evaluate(routes, net, 2, 8, 5.0, spec).f3_log, bound)

    def test_invalid_measure(self):
        with self.assertRaises(ValueError):
            make_spec(path3(), guard=0, measure="atkinson")

    def test_nsga2_log_mode(self):
        net = grid_instance(4, 4, seed=3)
        cfg = NSGA2Config(pop_size=20, generations=4, seed=1, n_routes=5, min_route_len=2, max_route_len=6,
                          equity=make_spec(net, guard=0, measure="log"), verbose=False)
        algo = NSGA2(net, cfg)
        _, front = algo.run()
        self.assertTrue(front)
        self.assertAlmostEqual(algo.history[-1]["best_equity"], max(i.ev.f3_log for i in front), places=12)
        self.assertTrue(all(math.isfinite(h["hypervolume"]) and h["hypervolume"] > 0
                            for h in algo.history if h["front_size"]))


class Atkinson2Test(unittest.TestCase):
    """f3_atk2 = sum_z p_z / A_z, minimised (Atkinson with inequality aversion 2)."""

    def test_hand_checked_example(self):
        # 3-zone example: A = (2.5, 5, 2), p = (4, 4, 4) -> 4/2.5 + 4/5 + 4/2 = 4.4
        net = path3()
        ev = evaluate(ONE_ROUTE, net, 2, 8, 5.0, make_spec(net, beta=LN2, guard=0, measure="atk2"))
        self.assertAlmostEqual(ev.atk2, 4.4, places=12)
        self.assertEqual(ev.equity, ev.atk2)
        self.assertFalse(ev.equity_max)
        self.assertEqual(ev.equity_measure, "atk2")
        self.assertEqual(ev.objectives, (ev.att, ev.trt, ev.atk2))
        # EDE_2 = P / f3_atk2 = harmonic mean of A: 3 / (1/2.5 + 1/5 + 1/2)
        self.assertAlmostEqual(12 / ev.atk2, 3 / (1 / 2.5 + 1 / 5 + 1 / 2), places=12)
        self.assertAlmostEqual(float(ev.equity_contrib.sum()), ev.atk2, places=12)

    def test_contributions_sum(self):
        rng = np.random.default_rng(6)
        for _ in range(20):
            n = int(rng.integers(2, 12))
            acc, p = rng.uniform(0.1, 50, n), rng.uniform(0, 10, n)
            p[rng.integers(n)] = 0.0
            f, c = atkinson2(acc, p)
            self.assertAlmostEqual(float(c.sum()), f, places=10)
            self.assertTrue(np.allclose(c, p / acc))

    def test_monotone_in_every_zone(self):
        # Raising any populated zone's accessibility lowers (improves) f3_atk2, strictly.
        rng = np.random.default_rng(12)
        for _ in range(200):
            n = int(rng.integers(2, 10))
            acc, p = rng.uniform(0.5, 100, n), rng.uniform(0.1, 10, n)
            base = atkinson2(acc, p)[0]
            for z in range(n):
                up = acc.copy()
                up[z] *= 1.0 + rng.uniform(1e-3, 2.0)
                self.assertLess(atkinson2(up, p)[0], base)

    def test_weighs_low_access_zones_more_than_log(self):
        # The same absolute gain is worth more at a poor zone than at a rich one.
        acc, p = np.array([1.0, 10.0]), np.ones(2)
        poor, rich = acc + [1.0, 0.0], acc + [0.0, 1.0]
        self.assertLess(atkinson2(poor, p)[0], atkinson2(rich, p)[0])
        gain_atk2 = (atkinson2(acc, p)[0] - atkinson2(poor, p)[0]) / (atkinson2(acc, p)[0] - atkinson2(rich, p)[0])
        gain_log = (log_mean(poor, p)[0] - log_mean(acc, p)[0]) / (log_mean(rich, p)[0] - log_mean(acc, p)[0])
        self.assertGreater(gain_atk2, gain_log)      # aversion 2 favours the poor zone more than aversion 1

    def test_unpopulated_and_unreachable(self):
        f, c = atkinson2(np.array([2.0, 0.0, 4.0]), np.array([1.0, 0.0, 2.0]))
        self.assertEqual(c[1], 0.0)
        self.assertAlmostEqual(f, 1 / 2 + 2 / 4)
        net = path3()
        ev = evaluate([[0, 1]], net, 2, 8, 5.0, make_spec(net, beta=LN2, guard=0, measure="atk2"))
        self.assertEqual(ev.atk2, math.inf)
        self.assertGreater(ev.violation, 0.0)


class Worst20MeasureTest(unittest.TestCase):
    """worst20 as the objective: mean accessibility of the worst-served 20%, maximised."""

    def test_through_evaluate(self):
        net = path3()
        ev = evaluate(ONE_ROUTE, net, 2, 8, 5.0, make_spec(net, beta=LN2, guard=0, measure="worst20"))
        self.assertAlmostEqual(ev.worst20, 2.0, places=12)
        self.assertEqual(ev.equity, ev.worst20)
        self.assertTrue(ev.equity_max)
        self.assertEqual(ev.objectives, (ev.att, ev.trt, -ev.worst20))
        self.assertAlmostEqual(float(ev.equity_contrib.sum()), ev.worst20, places=12)

    def test_contributions_sum_and_match(self):
        rng = np.random.default_rng(8)
        for _ in range(50):
            n = int(rng.integers(2, 12))
            acc, p = rng.uniform(0.1, 50, n), rng.uniform(0, 10, n)
            p[0] = max(p[0], 0.5)
            w, c = worst_served_contrib(acc, p)
            self.assertAlmostEqual(w, worst_served(acc, p), places=12)
            self.assertAlmostEqual(float(c.sum()), w, places=10)
            self.assertTrue((c >= 0).all())

    def test_weakly_monotone(self):
        # Raising any A_z never lowers worst20; raising a zone inside the worst group raises it.
        rng = np.random.default_rng(9)
        for _ in range(200):
            n = int(rng.integers(2, 10))
            acc, p = rng.uniform(0.5, 100, n), rng.uniform(0.1, 10, n)
            base, c = worst_served_contrib(acc, p)
            for z in range(n):
                up = acc.copy()
                up[z] *= 1.0 + rng.uniform(1e-3, 2.0)
                self.assertGreaterEqual(worst_served(up, p), base - 1e-12)
                if c[z] > 0:
                    self.assertGreater(worst_served(up, p), base)

    def test_only_the_worst_group_matters(self):
        acc, p = np.array([1.0, 2.0, 50.0, 60.0, 70.0]), np.ones(5)       # worst 20% = zone 0
        up = acc.copy()
        up[4] = 1000.0
        self.assertEqual(worst_served(up, p), worst_served(acc, p))


class WorstQTest(unittest.TestCase):
    """worst20 is the default measure; --worst-q changes its population share."""

    def test_worst20_is_the_default(self):
        spec = make_spec(path3(), guard=0)
        self.assertEqual((spec.measure, spec.worst_q), ("worst20", 0.2))
        self.assertTrue(spec.maximise)

    def test_explicit_q_0_2_is_identical(self):
        net = path3()
        e0 = evaluate(TWO_ROUTES, net, 2, 8, 5.0, make_spec(net, beta=LN2, guard=0))
        e1 = evaluate(TWO_ROUTES, net, 2, 8, 5.0, make_spec(net, beta=LN2, guard=0, worst_q=0.2))
        self.assertEqual(e0.objectives, e1.objectives)
        self.assertEqual(e0.equity, e0.worst20)
        self.assertTrue(np.array_equal(e0.equity_contrib, e1.equity_contrib))

    def test_other_share_through_evaluate(self):
        # ONE_ROUTE: A = (2.5, 5, 2), p = (4, 4, 4).  Worst 50% = 6 people: zone 2 (4 people,
        # A = 2) and 2 people of zone 0 (A = 2.5): (8 + 5) / 6.
        net = path3()
        ev = evaluate(ONE_ROUTE, net, 2, 8, 5.0, make_spec(net, beta=LN2, guard=0, worst_q=0.5))
        self.assertAlmostEqual(ev.equity, 13 / 6, places=12)
        self.assertEqual(ev.worst_q, 0.5)
        self.assertAlmostEqual(ev.worst20, 2.0, places=12)            # reported worst20 stays at q = 0.2
        self.assertTrue(np.allclose(ev.equity_contrib, [5 / 6, 0.0, 8 / 6]))
        self.assertEqual(ev.objectives, (ev.att, ev.trt, -ev.equity))

    def test_q_only_affects_worst20(self):
        net = path3()
        e = evaluate(ONE_ROUTE, net, 2, 8, 5.0, make_spec(net, beta=LN2, guard=0, measure="atk2", worst_q=0.5))
        self.assertEqual(e.equity, e.atk2)
        self.assertTrue(math.isnan(e.worst_q))

    def test_invalid_q(self):
        for q in (0.0, -0.1, 1.5):
            with self.assertRaises(ValueError):
                make_spec(path3(), guard=0, worst_q=q)


class MeasureModesTest(unittest.TestCase):
    def test_all_measures_reported_in_every_mode(self):
        net = path3()
        evs = {m: evaluate(TWO_ROUTES, net, 2, 8, 5.0, make_spec(net, beta=LN2, guard=0, measure=m))
               for m in ("theil", "log", "atk2", "worst20")}
        for m, e in evs.items():
            for other in evs.values():
                self.assertEqual((e.theil, e.f3_log, e.atk2, e.worst20, e.abar),
                                 (other.theil, other.f3_log, other.atk2, other.worst20, other.abar))
        self.assertEqual(evs["atk2"].objectives[2], evs["atk2"].atk2)
        self.assertEqual(evs["worst20"].objectives[2], -evs["worst20"].worst20)

    def test_nsga2_runs_for_new_measures(self):
        net = grid_instance(4, 4, seed=3)
        for m, pick in (("atk2", min), ("worst20", max)):
            cfg = NSGA2Config(pop_size=20, generations=4, seed=1, n_routes=5, min_route_len=2, max_route_len=6,
                              equity=make_spec(net, guard=0, measure=m), verbose=False)
            algo = NSGA2(net, cfg)
            _, front = algo.run()
            self.assertTrue(front)
            self.assertAlmostEqual(algo.history[-1]["best_equity"], pick(i.ev.equity for i in front), places=9)
            self.assertTrue(all(math.isfinite(h["hypervolume"]) for h in algo.history if h["front_size"]))


def brute_force_hv(points, ref):
    """Exact HV on the grid of all distinct coordinates: a grid cell is dominated
    iff some point is <= its lower corner in every objective."""
    axes = [sorted({p[m] for p in points if all(x < r for x, r in zip(p, ref))} | {ref[m]})
            for m in range(len(ref))]
    hv = 0.0
    for cell in itertools.product(*[range(len(a) - 1) for a in axes]):
        lo = [axes[m][i] for m, i in enumerate(cell)]
        if any(all(p[m] <= lo[m] for m in range(len(ref))) for p in points):
            hv += math.prod(axes[m][i + 1] - axes[m][i] for m, i in enumerate(cell))
    return hv


class Hypervolume3DTest(unittest.TestCase):
    def test_against_brute_force(self):
        rng = random.Random(7)
        ref = (1.0, 1.0, 1.0)
        for trial in range(300):
            n = rng.randint(1, 9)
            if trial % 3 == 0:      # coarse grid: many ties
                pts = [tuple(rng.randint(0, 4) / 4 for _ in range(3)) for _ in range(n)]
            else:
                pts = [tuple(rng.uniform(-0.2, 1.1) for _ in range(3)) for _ in range(n)]
            self.assertAlmostEqual(hypervolume_3d(pts, ref), brute_force_hv(pts, ref), places=12,
                                   msg=str(pts))

    def test_simple_cases(self):
        self.assertEqual(hypervolume_3d([], (1, 1, 1)), 0.0)
        self.assertAlmostEqual(hypervolume_3d([(0.5, 0.5, 0.5)], (1, 1, 1)), 0.125)
        self.assertEqual(hypervolume_3d([(1.0, 0.0, 0.0)], (1, 1, 1)), 0.0)   # on the boundary
        # All at the same third objective: 2-D HV times the remaining depth.
        pts = [(0.1, 0.6, 0.3), (0.4, 0.2, 0.3), (0.7, 0.1, 0.3)]
        self.assertAlmostEqual(hypervolume_3d(pts, (1, 1, 1)),
                               hypervolume_2d([p[:2] for p in pts], (1, 1)) * 0.7)
        # A dominated point adds nothing.
        self.assertAlmostEqual(hypervolume_3d(pts + [(0.5, 0.7, 0.9)], (1, 1, 1)),
                               hypervolume_3d(pts, (1, 1, 1)))

    def test_normalise(self):
        pts = normalise([(10.0, 63.0, 0.0), (12.0, 100.0, 0.05)], (10.0, 63.0, 0.0), (14.0, 263.0, 0.1))
        self.assertEqual(pts, [(0.0, 0.0, 0.0), (0.5, 37 / 200, 0.5)])


if __name__ == "__main__":
    unittest.main()
