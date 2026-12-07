import unittest
import warnings
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from gritic import route_inference as ri


def cloud(logz, gain_values, n, tag=0.):
    gains = np.tile(gain_values, (n, 1))
    return logz, gains, np.full(n, tag), np.tile([1-tag, tag], (n, 1))


def make_pool(populations, seed=21, count=137, problem=None):
    pool = ri.RoutePool(problem, np.random.default_rng(seed), count)
    with patch.object(ri, "sample_population", side_effect=populations):
        for _ in populations:
            pool.add_population(256)
    return pool


class RoutePrecisionTest(unittest.TestCase):
    def test_wgd_tail_probability_se_cutoff(self):
        problem = SimpleNamespace(variable_wgd=True, independent_wgd=False)
        for last_tail_count, expected_se, passes in [(58, .0045, True), (62, .0055, False)]:
            with self.subTest(last_tail_count=last_tail_count):
                populations = []
                for k in (40, 40, 40, last_tail_count):
                    # Both tail probabilities vary by the same amount across populations.
                    dates = np.repeat([.25, .5, .75], [k, 1000 - 2*k, k])
                    populations.append((0., np.empty((1000, 0)), dates, np.ones((1000, 1))))
                pool = make_pool(populations, problem=problem)
                diagnostics = ri._precision({'r': pool}, {}, [('r', 1.)])
                self.assertAlmostEqual(diagnostics['timing_se'], expected_se)
                self.assertEqual(diagnostics['met'], passes)

    def test_zero_gain_marked_wgd_endpoints_contribute_to_precision(self):
        problem = SimpleNamespace(variable_wgd=True, independent_wgd=False)
        pool = ri.RoutePool(problem, np.random.default_rng(3019), 137)
        populations = [cloud(0., [], 40, tag) for tag in (.25, .25, .25, .75)]
        with patch.object(ri, 'sample_population', side_effect=populations):
            for _ in populations:
                pool.add_population(256)
        diag = ri._precision({'a': pool}, {}, [('a', 1.)])
        self.assertFalse(diag['met'])
        self.assertEqual(diag['odds_se'], 0.)
        self.assertGreater(diag['timing_se'], .1)
        gains, wgd, shares = pool.archive()
        self.assertEqual(gains.shape, (137, 0))
        np.testing.assert_array_equal(wgd, shares[:, 1])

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
        masses = pool.timing_summaries(frac)
        ends, earliest = ri._endpoints(masses[:, :-1]), masses[:, -1]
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
        fixed = {"f": np.log(2.)}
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
        all_pairs = ri._precision({"a": pool}, {"f": 8., "g": 9.},
                                  [("a", 1.), ("f", 1.), ("g", 1.)])
        self.assertAlmostEqual(all_pairs["odds_se"], np.sqrt(2 / 3) * expected)

    def test_labeled_and_earliest_gain_endpoints_detect_different_failures(self):
        # Earliest gains coincide. Dropping the fourth population shifts both
        # pooled endpoint tail probabilities for each labeled gain by 1/3.
        common = cloud(0., [.125, .875], 21)
        switched = make_pool([common, common, common, cloud(0., [.875, .125], 23)])
        diag = ri._precision({"s": switched}, {}, [("s", 1.)])
        expected = np.sqrt(3 * np.var([2 / 3, 2 / 3, 2 / 3, 1.]))
        self.assertAlmostEqual(diag["timing_se"], expected)
        self.assertEqual(diag["odds_se"], 0.)
        # Here conditional timings are constant. Dropping the last evidence
        # estimate shifts the rare route's tail mass in the earliest-gain mixture.
        rare = make_pool([cloud(np.log(x), [.125, .375], 16) for x in [.01, .01, .01, .08]])
        comparison = make_pool([cloud(0., [.875], 16)] * 4)
        diag = ri._precision({"rare": rare, "comparison": comparison}, {},
                             [("rare", 1.), ("comparison", 1.)])
        expected_mix = np.sqrt(3 * np.var([1 / 31, 1 / 31, 1 / 31, 1 / 101]))
        self.assertAlmostEqual(diag["timing_se"], expected_mix)
        self.assertFalse(diag["met"])

    def test_endpoint_coverage_se_is_symmetric_and_scale_invariant(self):
        rng = np.random.default_rng(2026)
        raw = [rng.beta(1., 2., size=(4096, 1)) for _ in range(4)]
        broad = make_pool([(0., g, np.full(len(g), np.nan), np.ones((len(g), 1))) for g in raw])
        narrow = make_pool([(0., .4 + .1 * g, np.full(len(g), np.nan), np.ones((len(g), 1))) for g in raw])
        mirrored = make_pool([(0., 1. - g, np.full(len(g), np.nan), np.ones((len(g), 1))) for g in raw])
        diag_broad = ri._precision({"r": broad}, {}, [("r", 1.)])
        diag_narrow = ri._precision({"r": narrow}, {}, [("r", 1.)])
        diag_mirrored = ri._precision({"r": mirrored}, {}, [("r", 1.)])
        # Endpoint coverage SE depends on Monte Carlo tail mass, not posterior width.
        self.assertLess(diag_broad["timing_se"], ri.TIMING_TARGET)
        self.assertAlmostEqual(diag_broad["timing_se"], diag_mirrored["timing_se"], places=12)
        self.assertAlmostEqual(diag_broad["timing_se"], diag_narrow["timing_se"], delta=3e-4)

    def test_dominant_population_deletion_renormalizes_on_its_own_scale(self):
        strong = cloud(0., [.875, .75], 15)
        weak = cloud(-1000., [.125, .25], 31)
        pool = make_pool([strong, weak, weak, weak])
        z, frac = pool.evidence(np.array([[True]*4, [False, True, True, True]]))
        self.assertAlmostEqual(z[1], -1000.)
        ends = ri._endpoints(pool.timing_summaries(frac)[:, :-1])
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
        populations = [cloud(np.log(x), [gain, .5], 31)
                       for x, gain in zip(evidence, [.25, .25, .25, .75])]
        with patch.object(ri, "sample_population", side_effect=populations) as run:
            with self.assertWarnsRegex(RuntimeWarning, "4 independent populations"):
                result, diagnostics = ri.solve_routes({"r": problem}, {}, [("r", 1.)], 30)
        self.assertFalse(diagnostics["met"])
        self.assertEqual(diagnostics["odds_se"], 0.)
        self.assertGreater(diagnostics["timing_se"], ri.TIMING_TARGET)
        self.assertEqual((diagnostics["ancestors"], diagnostics["populations"]), (256, 4))
        self.assertEqual([c.args[1] for c in run.call_args_list], [256] * 4)
        self.assertAlmostEqual(result["r"][0], np.log(np.mean(evidence)))
        self.assertEqual(result["r"][1].shape, (30, 2))

    def test_single_supported_route_ignores_evidence_variation_for_odds(self):
        populations = [cloud(logz, [.25, .5], 32) for logz in (-10., -10., -10., -8.)]
        for fixed in ({}, {"impossible": -np.inf}):
            with self.subTest(fixed=fixed):
                problem = SimpleNamespace(route=SimpleNamespace(rng=np.random.default_rng(42)))
                priors = [("r", 1.)] + [(key, 1.) for key in fixed]
                with warnings.catch_warnings(), patch.object(ri, "sample_population", side_effect=populations):
                    warnings.simplefilter("error", RuntimeWarning)
                    _, diagnostics = ri.solve_routes({"r": problem}, fixed, priors, 30)
                self.assertEqual(diagnostics["odds_se"], 0.)
                self.assertEqual(diagnostics["timing_se"], 0.)
                self.assertTrue(diagnostics["met"])
