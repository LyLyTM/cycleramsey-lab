import os
import random
import sys
import unittest
from collections import Counter
from fractions import Fraction as F

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from cycleramsey_lab import core as g


class TestFormulaExtremal(unittest.TestCase):
    def test_formula(self):
        self.assertEqual(g.ramsey_formula(3, 3), 6)   # sole exception
        self.assertEqual(g.ramsey_formula(4, 3), 7)
        self.assertEqual(g.ramsey_formula(5, 3), 9)
        self.assertEqual(g.ramsey_formula(6, 3), 11)
        self.assertEqual(g.ramsey_formula(4, 4), 10)
        self.assertEqual(g.ramsey_formula(8, 8), 50)  # Lemma 2.1 value
        self.assertEqual(g.ramsey_formula(7, 7), 37)

    def test_extremal_properties(self):
        for m in range(3, 9):
            for n in range(3, m + 1):
                adj = g.extremal_graph(m, n)
                self.assertEqual(len(adj), (m - 1) * (n - 1))
                self.assertFalse(g.has_cycle(adj, m))
                self.assertEqual(g.alpha(adj), n - 1)
                self.assertEqual(g.omega(adj), m - 1)
                self.assertTrue(all(d == m - 2 for d in g.degrees(adj)))

    def test_extremal_cycle_lengths(self):
        self.assertEqual(g.cycle_lengths(g.extremal_graph(6, 3)), (3, 4, 5))
        self.assertEqual(g.cycle_lengths(g.extremal_graph(4, 4)), (3,))

    def test_diagonal_reduction_arithmetic(self):
        # Lemma 2.1 usage: adding m-n copies of K_{m-1} to a graph on
        # (m-1)(n-1)+1 vertices gives (m-1)^2+1 vertices; alpha adds.
        for m in range(4, 9):
            for n in range(3, m + 1):
                self.assertEqual((m - 1) * (n - 1) + 1 + (m - n) * (m - 1),
                                 (m - 1) ** 2 + 1)


class TestExactCounts(unittest.TestCase):
    def test_exception_33(self):
        self.assertEqual(g.count_avoiding(5, 3, 3)[0], 12)
        self.assertEqual(g.count_avoiding(6, 3, 3)[0], 0)

    def test_43(self):
        self.assertEqual(g.count_avoiding(6, 4, 3)[0], 100)
        self.assertEqual(g.count_avoiding(7, 4, 3)[0], 0)

    def test_53(self):
        self.assertEqual(g.count_avoiding(8, 5, 3)[0], 595)
        self.assertEqual(g.count_avoiding(9, 5, 3)[0], 0)

    def test_symmetry_breaking_matches_plain(self):
        for N, m, n in [(5, 3, 3), (6, 4, 3), (8, 5, 3), (9, 5, 3)]:
            total, _, per_deg = g.count_avoiding_by_degree(N, m, n)
            self.assertEqual(total, g.count_avoiding(N, m, n)[0])
            self.assertEqual(sum(per_deg.values()), total)

    def test_44_count_and_degree_distribution(self):
        total, _, per_deg = g.count_avoiding_by_degree(9, 4, 4)
        self.assertEqual(total, 325360)
        self.assertEqual(per_deg[2], 122080)
        self.assertEqual(per_deg[3], 188160)
        self.assertEqual(per_deg[4], 15120)
        self.assertTrue(all(per_deg[d] == 0 for d in (0, 1, 5, 6, 7, 8)))

    def test_63_count(self):
        total, _, per_deg = g.count_avoiding_by_degree(10, 6, 3)
        self.assertEqual(total, 3276)
        self.assertEqual(per_deg[4], 2646)
        self.assertEqual(per_deg[5], 630)

    def test_avoiding_graphs_really_avoid(self):
        for adj in g.avoiding_graphs(8, 5, 3):
            self.assertFalse(g.has_cycle(adj, 5))
            self.assertLessEqual(g.alpha(adj), 2)

    def test_representatives_weighted_total(self):
        reps = g.avoiding_representatives(8, 5, 3)
        self.assertEqual(sum(w for _, w in reps), 595)


class TestStructureAtRMinus1(unittest.TestCase):
    def test_33_only_c5(self):
        graphs = g.avoiding_graphs(5, 3, 3)
        self.assertEqual(len(g.isomorphism_types(graphs)), 1)
        self.assertTrue(all(g.degree_sequence(a) == (2, 2, 2, 2, 2)
                            for a in graphs))

    def test_43_extremal_plus_one_cross_edge(self):
        graphs = g.avoiding_graphs(6, 4, 3)
        self.assertEqual(Counter(g.edit_distance_to_extremal(a, 4, 3)
                                 for a in graphs), Counter({0: 10, 1: 90}))
        self.assertEqual(len(g.isomorphism_types(graphs)), 2)

    def test_53_extremal_plus_one_cross_edge(self):
        graphs = g.avoiding_graphs(8, 5, 3)
        self.assertEqual(Counter(g.edit_distance_to_extremal(a, 5, 3)
                                 for a in graphs), Counter({0: 35, 1: 560}))
        self.assertTrue(all(g.omega(a) == 4 and g.alpha(a) == 2
                            for a in graphs))

    def test_63_extremal_plus_one_cross_edge(self):
        reps = g.avoiding_representatives(10, 6, 3)
        dist = Counter()
        for adj, w in reps:
            dist[g.edit_distance_to_extremal(adj, 6, 3)] += w
        self.assertEqual(dist, Counter({0: 126, 1: 3150}))

    def test_44_rich_structure(self):
        reps = g.avoiding_representatives(9, 4, 4)
        dist = Counter()
        for adj, w in reps:
            dist[g.edit_distance_to_extremal(adj, 4, 4)] += w
        self.assertEqual(dist[0], 280)          # extremal labelings
        self.assertEqual(max(dist), 6)          # far from extremal
        self.assertEqual(sum(dist.values()), 325360)
        self.assertTrue(all(g.alpha(a) == 3 and g.omega(a) == 3
                            for a, _ in reps))

    def test_perturbation_asymmetry(self):
        for m, n in [(4, 3), (5, 3), (6, 3), (4, 4), (5, 4)]:
            p = g.perturbations(m, n)
            # adding one cross edge still avoids; deleting one
            # in-block edge creates an independent set of size n
            self.assertTrue(p["add_cross"]["avoids"])
            self.assertFalse(p["delete_in"]["avoids"])
            self.assertEqual(p["delete_in"]["alpha"], n)
            self.assertFalse(p["delete_in"]["has_Cm"])


class TestIncrementalChecks(unittest.TestCase):
    def test_creates_cycle_vs_brute_random(self):
        rng = random.Random(1)
        bad = 0
        for _ in range(400):
            N = 8
            p = rng.choice([0.2, 0.35, 0.5, 0.65])
            adj = [0] * N
            for u in range(N):
                for v in range(u + 1, N):
                    if rng.random() < p:
                        adj[u] |= 1 << v
                        adj[v] |= 1 << u
            adj = tuple(adj)
            for u in range(N):
                for v in range(u + 1, N):
                    if (adj[u] >> v) & 1:
                        continue
                    gg = list(adj)
                    gg[u] |= 1 << v
                    gg[v] |= 1 << u
                    gg = tuple(gg)
                    for m in range(3, 8):
                        if not g.has_cycle(adj, m):
                            if g.creates_cycle(adj, u, v, m) != \
                                    g.has_cycle(gg, m):
                                bad += 1
        self.assertEqual(bad, 0)

    def test_creates_clique_vs_brute_random(self):
        rng = random.Random(2)
        bad = 0
        for _ in range(400):
            N = 8
            adj = [0] * N
            for u in range(N):
                for v in range(u + 1, N):
                    if rng.random() < 0.4:
                        adj[u] |= 1 << v
                        adj[v] |= 1 << u
            adj = tuple(adj)
            for u in range(N):
                for v in range(u + 1, N):
                    if (adj[u] >> v) & 1:
                        continue
                    gg = list(adj)
                    gg[u] |= 1 << v
                    gg[v] |= 1 << u
                    gg = tuple(gg)
                    for n in range(3, 6):
                        if g.omega(adj) < n:
                            if g.creates_clique(adj, u, v, n) != \
                                    (g.omega(gg) >= n):
                                bad += 1
        self.assertEqual(bad, 0)

    def test_alpha_omega_vs_subsets(self):
        rng = random.Random(3)
        for _ in range(200):
            N = 9
            adj = [0] * N
            for u in range(N):
                for v in range(u + 1, N):
                    if rng.random() < 0.45:
                        adj[u] |= 1 << v
                        adj[v] |= 1 << u
            adj = tuple(adj)
            self.assertEqual(g.alpha(adj), g.omega(g.complement(adj)))
            self.assertEqual(g.omega(adj), g.alpha(g.complement(adj)))


class TestLemmas(unittest.TestCase):
    def test_lemma22_all_graphs_n5(self):
        for c in [F(3, 2), F(2), F(5, 2)]:
            tested = 0
            for adj in g.all_graphs(5):
                r = g.lemma22_check(adj, c)
                if r is None:
                    continue
                tested += 1
                self.assertTrue(r[1])
                self.assertGreater(r[2], 0)
            self.assertGreater(tested, 0)

    def test_lemma22_minimal_counterexample_shape(self):
        # extremal (5,3): |F| = 8, alpha = 2, so |F| > c*alpha for c<4
        adj = g.extremal_graph(5, 3)
        r = g.lemma22_check(adj, F(3))
        self.assertIsNotNone(r)
        self.assertTrue(r[1])

    def test_lemma31_dichotomy_and_shortening(self):
        # For every abstract component composition: either the
        # smallest component is <= sigma (bypass works), or omitting
        # sigma-1 clique vertices would close a C_{k+1} (forbidden in
        # the proof) -- the dichotomy behind Lemma 3.1.  And whenever
        # the stage condition smallest <= sigma holds throughout,
        # bypassing reaches length exactly k.
        def comps(s, b):
            if b == 1:
                yield (s,)
                return
            for first in range(1, s - b + 2):
                for rest in comps(s - first, b - 1):
                    yield (first,) + rest

        for k in range(8, 14):
            for t in range(5, k + 1):
                if k > 2 * t - 1:
                    continue
                for sigma in range(1, t):
                    S = k + sigma - t
                    for b in range(1, min(t, S) + 1):
                        for comp in comps(S, b):
                            self.assertTrue(
                                min(comp) <= sigma
                                or t - 2 * b >= sigma - 1)
                            c2 = list(comp)
                            length = t + S
                            ok = True
                            while length > k:
                                if not c2 or min(c2) > length - k:
                                    ok = False
                                    break
                                s = min(c2)
                                c2.remove(s)
                                length -= s
                            if ok:
                                self.assertEqual(length, k)

    def test_layer_recurrence_needs_k_ge_8(self):
        # p_i >= p_{i-1} + 3 - 6/k; integrality forces +3 iff k > 6,
        # the proof uses k >= 8 (m >= 9) with slack 1/4 at k = 8.
        self.assertEqual(g.layer_recurrence_slack(8, 3), F(1, 4))
        self.assertEqual(g.layer_recurrence_slack(7, 3), F(1, 7))
        self.assertEqual(g.layer_recurrence_slack(6, 3), F(0))

    def test_pair_counting(self):
        for k in range(8, 21):
            for t in range(5, k + 1):
                if k > 2 * t - 1:
                    continue
                pc = g.pair_counting(k, t)
                self.assertTrue(pc["two_t_ge_k_plus_1"])
                self.assertEqual(pc["singleton_total"], k + 1)
                self.assertTrue(pc["feasible_31"])

    def test_lemma33_arithmetic(self):
        # d=2 path forces t-2 <= 2e; d=3 path forces 3e <= t-1;
        # together 3(t-2) <= 2(t-1), impossible for t >= 5.
        for t in range(5, 30):
            self.assertGreater(3 * (t - 2), 2 * (t - 1))


class TestMonteCarlo(unittest.TestCase):
    def test_mc_avoidance_rare(self):
        r = g.random_avoidance_mc(8, 5, 3, 0.5, 2000, seed=7)
        self.assertEqual(r["avoid"], 0.0)
        self.assertGreater(r["has_Cm"], 0.9)


if __name__ == "__main__":
    unittest.main()
