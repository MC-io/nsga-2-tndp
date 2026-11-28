"""Unit tests for the demand-guided stop selection in tndp.operators.

Run from the repository root:  python -m unittest discover tests
"""

import random
import unittest

import numpy as np

from tndp.network import TransitNetwork, grid_instance
from tndp.operators import (RouteConstraints, demand_gain, direct_pairs, extend_guided,
                            initial_route_set, pick_extension)

#   5 --- 0 --- 1 --- 2 --- 3 --- 4        (all links 1 minute)
#   |_________________|                     (5-2 is a link too)
#
# Route under test: 1-2-3, terminals 1 and 3, so the candidates are 0 and 4
# (5 touches the route only at its middle stop 2).
EDGES = {(0, 1): 1.0, (1, 2): 1.0, (2, 3): 1.0, (3, 4): 1.0, (0, 5): 1.0, (2, 5): 1.0}

# Asymmetric demand, so that both directions must be counted.
D = np.zeros((6, 6))
D[4, 1], D[1, 4] = 10, 5     # 4 <-> 1: 15, not served directly        -> counts for 4
D[4, 2] = 3                  # 4 <-> 2:  3, not served directly        -> counts for 4
D[4, 3], D[3, 4] = 7, 2      # 4 <-> 3:  9, served by route [3, 4]     -> excluded
D[0, 2] = 6                  # 0 <-> 2:  6, not served directly        -> counts for 0
D[3, 0] = 1                  # 0 <-> 3:  1, not served directly        -> counts for 0
D[1, 0] = 9                  # 0 <-> 1:  9, served by route [0, 1]     -> excluded
D[5, 1] = 8                  # 5 is adjacent to 2 only (not a terminal of the route)

ROUTE = [1, 2, 3]
OTHERS = [[3, 4], [0, 1], [0, 5]]


def network() -> TransitNetwork:
    return TransitNetwork(6, EDGES, D)


class DemandGainTest(unittest.TestCase):
    def setUp(self):
        self.net = network()
        self.direct = direct_pairs([ROUTE] + OTHERS, self.net.n)

    def test_gain_hand_checked(self):
        # 4: (4,1) 10+5 + (4,2) 3+0; (4,3) is served directly by [3, 4].
        self.assertEqual(demand_gain(ROUTE, 4, self.net, self.direct), 18.0)
        # 0: (0,2) 6+0 + (0,3) 0+1; (0,1) is served directly by [0, 1].
        self.assertEqual(demand_gain(ROUTE, 0, self.net, self.direct), 7.0)

    def test_gain_without_other_routes_counts_all_demand(self):
        empty = direct_pairs([], self.net.n)
        self.assertEqual(demand_gain(ROUTE, 4, self.net, empty), 27.0)   # 15 + 3 + 9
        self.assertEqual(demand_gain(ROUTE, 0, self.net, empty), 16.0)   # 9 + 6 + 1

    def test_gain_does_not_depend_on_route_itself_being_in_direct(self):
        only_others = direct_pairs(OTHERS, self.net.n)
        for v in (0, 4, 5):
            self.assertEqual(demand_gain(ROUTE, v, self.net, only_others),
                             demand_gain(ROUTE, v, self.net, self.direct))

    def test_direct_pairs(self):
        d = self.direct
        self.assertTrue((d == d.T).all())
        self.assertTrue(d[1, 3] and d[3, 4] and d[0, 5])
        self.assertFalse(d[1, 4] or d[2, 5] or d[4, 0])

    def test_pick_is_proportional_to_gain(self):
        c = RouteConstraints(4, 2, 5, "demand", p_random=0.0)
        rng = random.Random(0)
        cands = [(0, 0), (-1, 4)]
        n = 20000
        share_4 = sum(pick_extension(ROUTE, cands, self.net, self.direct, c, rng)[1] == 4
                      for _ in range(n)) / n
        self.assertAlmostEqual(share_4, 18 / 25, delta=0.02)

    def test_pick_uniform_with_p_random_1(self):
        c = RouteConstraints(4, 2, 5, "demand", p_random=1.0)
        rng = random.Random(0)
        cands = [(0, 0), (-1, 4)]
        n = 20000
        share_4 = sum(pick_extension(ROUTE, cands, self.net, self.direct, c, rng)[1] == 4
                      for _ in range(n)) / n
        self.assertAlmostEqual(share_4, 0.5, delta=0.02)

    def test_zero_gain_candidates_keep_a_chance(self):
        c = RouteConstraints(4, 2, 5, "demand", p_random=0.0)
        rng = random.Random(1)
        cands = [(0, 0), (-1, 4)]
        nothing = np.zeros((6, 6))
        net = TransitNetwork(6, EDGES, nothing)
        picks = {pick_extension(ROUTE, cands, net, self.direct, c, rng)[1] for _ in range(200)}
        self.assertEqual(picks, {0, 4})

    def test_extend_guided_builds_a_simple_path(self):
        c = RouteConstraints(4, 2, 6, "demand", p_random=0.2)
        for seed in range(20):
            r = extend_guided(ROUTE, self.net, 6, random.Random(seed), c, self.direct)
            self.assertEqual(len(r), 6)
            self.assertEqual(len(set(r)), 6)
            self.assertTrue(all(b in self.net.adj[a] for a, b in zip(r, r[1:])))
            self.assertEqual(r[r.index(1):r.index(1) + 3], ROUTE)  # original stops kept in order

    def test_extend_guided_is_reproducible(self):
        c = RouteConstraints(4, 2, 6, "demand")
        a = extend_guided(ROUTE, self.net, 6, random.Random(7), c, self.direct)
        b = extend_guided(ROUTE, self.net, 6, random.Random(7), c, self.direct)
        self.assertEqual(a, b)


class RestrictInitTest(unittest.TestCase):
    """restrict_init only matters for demand-mode initialisation."""

    def setUp(self):
        self.net = grid_instance(4, 4, seed=0)

    def init(self, operators, restrict, seed):
        c = RouteConstraints(4, 4, 6, operators, restrict_init=restrict)
        return initial_route_set(self.net, c, random.Random(seed))

    def test_no_effect_in_random_mode(self):
        for seed in range(5):
            self.assertEqual(self.init("random", True, seed), self.init("random", False, seed))

    def test_changes_demand_mode_initialisation(self):
        self.assertTrue(any(self.init("demand", True, s) != self.init("demand", False, s) for s in range(10)))


class NetworkHelpersTest(unittest.TestCase):
    def setUp(self):
        self.net = network()

    def test_path_stops_matches_shortest_path(self):
        for s in range(self.net.n):
            for t in range(self.net.n):
                self.assertEqual(self.net.path_stops[s, t], len(self.net.shortest_path(s, t)))

    def test_od_sampling_restricted_to_valid_lengths(self):
        cum = self.net.od_cum_by_length(4, 6)
        rng = random.Random(0)
        for _ in range(500):
            o, d = self.net.sample_od_pair(rng, cum=cum)
            self.assertGreaterEqual(self.net.path_stops[o, d], 4)
        self.assertIsNone(self.net.od_cum_by_length(7, 9))  # no path that long


if __name__ == "__main__":
    unittest.main()
