import unittest
import warnings
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from gritic import route_inference as ri


def cloud(logz, gain_values, n, tag=0.):
    gains = np.tile(gain_values, (n, 1))
    return logz, gains, np.full(n, tag), np.tile([1-tag, tag], (n, 1))


def make_pool(populations, seed=21, count=137):
    pool = ri.RoutePool(None, np.random.default_rng(seed), count)
    with patch.object(ri, "sample_population", side_effect=populations):
        for _ in populations:
            pool.add_population(256)
    return pool


class RoutePrecisionTest(unittest.TestCase):
    def test_linear_evidence_and_joint_cdf_weighting_ignore_realized_population_lengths(self):
        # Each fit contributes one evidence estimate. Its states carry posterior
        # mass proportional to that evidence, even with unequal trajectory lengths.
        low = cloud(-10000., [.125, .375], 900, .25)
        high = cloud(-10000. + np.log(4), [.875, .625], 120, .75)
        pool = make_pool([low, high, low, high], count=900)
        mask = np.ones((3, 4), dtype=bool)
        mask[1, 1::2] = False
        mask[2, ::2] = False
        z, frac = pool.evidence(mask)
        np.testing.assert_allclose(z + 10000, [np.log(2.5), 0, np.log(4)], atol=1e-10)
        ends, earliest = pool.timing_summaries(frac)
        np.testing.assert_allclose(earliest[:, int(.125*ri.GRID)], [.2, 1., 0.])
        np.testing.assert_allclose(earliest[:, int(.625*ri.GRID)], [.8, 0., 1.])
        np.testing.assert_array_equal(ends[0], [[.125, .875], [.375, .625]])
        gains, wgd, shares = pool.archive()
        np.testing.assert_equal(len(gains), 900)
        self.assertLessEqual(abs(np.sum(wgd == .25) - 180), 4)
        np.testing.assert_equal(shares[:, 1], wgd)
        np.testing.assert_equal(gains[:, 0] == .125, wgd == .25)
        self.assertLessEqual(sum(len(parts[0]) for parts in pool.candidates),
                             pool.candidate_size + len(pool.logz))

    def test_odds_jackknife_deletes_one_population_and_preserves_mirrors(self):
        weights = np.array([1., 2., 4., 8.])
        pool = make_pool([cloud(np.log(x), [.25, .75], 16) for x in weights])
        fixed = {"f": (np.log(2.), None)}
        result = ri._precision({"a": pool}, fixed, [("a", 1.), ("a", .1), ("f", 1.)])
        # The top two are a and f. A mirror shares every perturbation with a.
        deleted = np.log((weights.sum() - weights) / 3) - np.log(2.)
        expected = np.sqrt(3/4 * np.sum((deleted - deleted.mean())**2))
        self.assertAlmostEqual(result["odds_se"], expected)
        self.assertAlmostEqual(result["timing_se"], 0.)
        self.assertFalse(result["met"])
        mirror_only = ri._precision({"a": pool}, {}, [("a", 1.), ("a", 1.)])
        self.assertEqual(mirror_only["odds_se"], 0.)
        # When a is third, its variation enters two of the three route pairs.
        all_pairs = ri._precision({"a": pool}, {"f": (8., None), "g": (9., None)},
                                  [("a", 1.), ("f", 1.), ("g", 1.)])
        self.assertAlmostEqual(all_pairs["odds_se"], np.sqrt(2 / 3) * expected)

    def test_labeled_and_earliest_gain_endpoints_detect_different_failures(self):
        # Earliest gains coincide. Dropping the fourth population moves
        # one of each labeled gain's two endpoints by .75.
        common = cloud(0., [.125, .875], 21)
        switched = make_pool([common, common, common, cloud(0., [.875, .125], 23)])
        diag = ri._precision({"s": switched}, {}, [("s", 1.)])
        expected = np.sqrt(3 * np.var([0., 0., 0., .75]) / 2)
        self.assertAlmostEqual(diag["timing_se"], expected)
        self.assertEqual(diag["odds_se"], 0.)
        # Here conditional timings are constant. Dropping the last evidence
        # estimate moves only the lower endpoint of the earliest-gain mixture.
        rare = make_pool([cloud(np.log(x), [.125, .375], 16) for x in [.01, .01, .01, .08]])
        fixed_hist = np.zeros(ri.GRID + 1)
        fixed_hist[int(.875 * ri.GRID)] = 1.
        diag = ri._precision({"rare": rare}, {"fixed": (0., fixed_hist)},
                             [("rare", 1.), ("fixed", 1.)])
        self.assertAlmostEqual(diag["timing_se"], expected)
        self.assertFalse(diag["met"])

    def test_dominant_population_deletion_renormalizes_on_its_own_scale(self):
        strong = cloud(0., [.875, .75], 15)
        weak = cloud(-1000., [.125, .25], 31)
        pool = make_pool([strong, weak, weak, weak])
        z, frac = pool.evidence(np.array([[True]*4, [False, True, True, True]]))
        self.assertAlmostEqual(z[1], -1000.)
        ends, _ = pool.timing_summaries(frac)
        np.testing.assert_equal(ends[1, 0], [.125, .125])
        gains, _, _ = pool.archive()
        np.testing.assert_equal(gains[:, 0], .875)

    def test_joint_archive_approximates_pooled_labeled_and_earliest_endpoints(self):
        pool = ri.RoutePool(None, np.random.default_rng(4767), 1000)

        def independent_cloud(problem, m, rng):
            gains = rng.random((4096, 3))
            return 0., gains, gains[:, 0], np.column_stack((1-gains[:, 2], gains[:, 2]))

        with patch.object(ri, "sample_population", side_effect=independent_cloud):
            for _ in range(4):
                pool.add_population(256)
        ri._precision({"r": pool}, {}, [("r", 1.)])
        gains, wgd, shares = pool.archive()
        coordinates = np.column_stack((gains, gains.min(axis=1)))
        error = np.quantile(coordinates, ri.PROBS, axis=0).T - pool.endpoint_targets
        self.assertLess(np.sqrt(np.mean(error[:-1]**2)), .004)
        self.assertLess(np.sqrt(np.mean(error[-1]**2)), .004)
        np.testing.assert_array_equal(wgd, gains[:, 0])
        np.testing.assert_array_equal(shares[:, 1], gains[:, 2])

    def test_fixed_work_on_every_route_and_pooled_results_when_precision_is_met(self):
        problems = {key: SimpleNamespace(route=SimpleNamespace(rng=np.random.default_rng(seed)))
                    for seed, key in enumerate(("a", "b"))}
        with warnings.catch_warnings(), patch.object(ri, "sample_population",
                return_value=cloud(-1500., [.25, .5], 20)) as run:
            warnings.simplefilter("error", RuntimeWarning)
            result, diagnostics = ri.solve_routes(problems, {}, [("a", 1.), ("b", 1.)], 30)
        self.assertTrue(diagnostics["met"])
        self.assertEqual((diagnostics["ancestors"], diagnostics["populations"]), (256, 4))
        for key, problem in problems.items():
            sizes = [c.args[1] for c in run.call_args_list if c.args[0] is problem]
            self.assertEqual(sizes, [256] * 4)
            self.assertAlmostEqual(result[key][0], -1500.)
            self.assertEqual(result[key][1].shape, (30, 2))

    def test_fixed_work_and_pooled_results_when_precision_is_unmet(self):
        problem = SimpleNamespace(route=SimpleNamespace(rng=np.random.default_rng(867)))
        evidence = [1., 2., 4., 8.]
        populations = [cloud(np.log(x), [.25, .5], 31) for x in evidence]
        with patch.object(ri, "sample_population", side_effect=populations) as run:
            with self.assertWarnsRegex(RuntimeWarning, "4 independent populations"):
                result, diagnostics = ri.solve_routes({"r": problem}, {}, [("r", 1.)], 30)
        self.assertFalse(diagnostics["met"])
        self.assertEqual((diagnostics["ancestors"], diagnostics["populations"]), (256, 4))
        self.assertEqual([c.args[1] for c in run.call_args_list], [256] * 4)
        self.assertAlmostEqual(result["r"][0], np.log(np.mean(evidence)))
        self.assertEqual(result["r"][1].shape, (30, 2))
