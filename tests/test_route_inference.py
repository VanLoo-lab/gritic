import unittest
import warnings
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from gritic import route_inference as ri


# These tests script each population in order, so keep them on the serial path.
_SERIAL = patch.object(ri, "_can_parallelize", return_value=False)


def setUpModule():
    _SERIAL.start()


def tearDownModule():
    _SERIAL.stop()


def cloud(logz, gain_values, n, tag=0.):
    gains = np.tile(gain_values, (n, 1))
    return logz, gains, np.full(n, tag), np.tile([1-tag, tag], (n, 1))


def make_pool(populations, seed=21, count=4096, problem=None):
    pool = ri.RoutePool(problem, np.random.default_rng(seed), count)
    with patch.object(ri, "sample_population", side_effect=populations):
        for _ in populations:
            pool.add_population(ri.ANCESTORS)
    return pool


class RoutePrecisionTest(unittest.TestCase):
    def test_output_is_a_uniform_subset_of_all_rows_across_population_boundaries(self):
        sizes = [0, 5, 2, 0, 20, 0]
        expected = np.random.default_rng(87).choice(sum(sizes), size=9, replace=False)
        rows = ri.select_population_rows(sizes, 9, np.random.default_rng(87))
        selected = np.concatenate([start + local for start, local
                                   in zip(np.cumsum(sizes) - sizes, rows, strict=True)])
        np.testing.assert_array_equal(np.sort(selected), np.sort(expected))

    def test_wgd_tail_probability_se_cutoff(self):
        problem = SimpleNamespace(variable_wgd=True, independent_wgd=False)
        for last_tail_count, expected_se, passes in [(70, .0075, True), (74, .0085, False)]:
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
                pool.add_population(ri.ANCESTORS)
        diag = ri._precision({'a': pool}, {}, [('a', 1.)])
        self.assertFalse(diag['met'])
        self.assertEqual(diag['timing_quantities'], ['wgd_time'])
        self.assertEqual(diag['odds_se'], 0.)
        self.assertGreater(diag['timing_se'], .1)
        gains, wgd, shares = pool.archive()
        self.assertEqual(gains.shape, (137, 0))
        np.testing.assert_array_equal(wgd, shares[:, 1])

    def test_clone_shares_only_have_no_timing_precision_estimate(self):
        problem = SimpleNamespace(variable_wgd=True, independent_wgd=True)
        populations = [cloud(0., [], 32, tag) for tag in (.1, .3, .7, .9)]
        pool = make_pool(populations, problem=problem)
        diag = ri._precision({'r': pool}, {}, [('r', 1.)])
        self.assertEqual(diag['timing_quantities'], [])
        self.assertIsNone(diag['timing_se'])
        self.assertFalse(diag['clone_share_precision_assessed'])
        self.assertTrue(diag['met'])

    def test_route_evidence_uses_linear_mean_while_archive_keeps_each_endpoint(self):
        low = cloud(-10000., [.125, .375], 512, .25)
        high = cloud(-10000. + np.log(4), [.875, .625], 512, .75)
        pool = make_pool([low, high, low, high], count=ri.POSTERIOR_DRAW_COUNT)
        mask = np.ones((3, 4), dtype=bool)
        mask[1, 1::2] = False
        mask[2, ::2] = False
        np.testing.assert_allclose(pool.evidence(mask) + 10000, [np.log(2.5), 0, np.log(4)], atol=1e-10)
        gains, wgd, shares = pool.archive()
        np.testing.assert_array_equal(gains, np.concatenate([p[1] for p in [low, high, low, high]]))
        np.testing.assert_array_equal(shares[:, 1], wgd)
        np.testing.assert_array_equal(gains[:, 0] == .125, wgd == .25)

    def test_odds_jackknife_deletes_one_population_and_preserves_mirrors(self):
        weights = np.array([1., 2., 4., 8.])
        pool = make_pool([cloud(np.log(x), [.25, .75], 16) for x in weights])
        fixed = {"f": np.log(2.)}
        result = ri._precision({"a": pool}, fixed, [("a", 1.), ("a", .1), ("f", 1.)])
        self.assertEqual(result['timing_quantities'], ['labeled_gain_times', 'earliest_gain_time'])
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
        self.assertEqual(all_pairs["odds_se"], 0.)
        self.assertAlmostEqual(all_pairs["all_pairs_odds_se"], np.sqrt(2 / 3) * expected)

    def test_precision_compares_distinct_fits_and_material_probabilities(self):
        evidence = np.array([1., 1., 1., 2.])
        deleted = (evidence.sum() - evidence) / 3
        decoys = {f'decoy{i}': -80. for i in range(48)}
        # The two orientations individually outrank the next route in the first case.
        # In the last case that route has precisely the same pooled evidence as the fit.
        for copies, competitor, decision_passes in [(2, 1., False), (1, 1e-30, True),
                                                    (1, evidence.mean(), False)]:
            fixed = {'competitor': np.log(competitor), **decoys}
            priors = [('fit', 1.)] * copies + [(key, 1.) for key in fixed]
            for varying_timing in (False, True):
                with self.subTest(copies=copies, competitor=competitor, varying_timing=varying_timing):
                    draws = [cloud(np.log(z), [.75 if varying_timing and i == 3 else .25], 32)
                             for i, z in enumerate(evidence)]
                    diag = ri._precision({'fit': make_pool(draws)}, fixed, priors)
                    self.assertEqual(set(diag['leading_fit_ids']), {'fit', 'competitor'})
                    self.assertAlmostEqual(diag['odds_se'], np.std(np.log(deleted)) * np.sqrt(3))
                    self.assertGreater(diag['odds_se'], .075)
                    self.assertLess(diag['all_pairs_odds_se'], .075)
                    conditional = competitor / (copies * deleted + competitor)
                    self.assertAlmostEqual(diag['leading_pair_probability_se'], np.std(conditional) * np.sqrt(3))
                    self.assertEqual(diag['leading_pair_probability_se'] <= ri.ROUTE_PROBABILITY_TARGET,
                                     decision_passes)
                    self.assertEqual(diag['timing_se'] > ri.TIMING_TARGET, varying_timing)
                    self.assertEqual(diag['met'], decision_passes and not varying_timing)

    def test_third_route_can_move_posterior_mass_while_leading_odds_are_exact(self):
        pool = make_pool([cloud(np.log(z), [.5], 32) for z in (.1, .1, .1, 4.5)])
        fixed = {'first': np.log(2.), 'second': np.log(1.9)}
        diag = ri._precision({'third': pool}, fixed, [(key, 1.) for key in (*fixed, 'third')])
        self.assertEqual(diag['leading_fit_ids'], ['first', 'second'])
        self.assertEqual(diag['leading_pair_probability_se'], 0.)
        self.assertGreater(diag['max_probability_se'], ri.ROUTE_PROBABILITY_TARGET)
        self.assertEqual(diag['timing_se'], 0.)
        self.assertFalse(diag['met'])

    def test_labeled_and_earliest_gain_endpoints_detect_different_failures(self):
        # Earliest gains coincide. Dropping the fourth population shifts both
        # pooled endpoint tail probabilities for each labeled gain by 1/3.
        common = cloud(0., [.125, .875], 21)
        switched = make_pool([common, common, common, cloud(0., [.875, .125], 21)])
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

    def test_per_gain_interval_se_uses_the_larger_tail_before_route_aggregation(self):
        populations = []
        for k in range(4):
            # Only the lower tail of gain 1 and the upper tail of gain 2 vary.
            low, high = (80, 62) if k == 3 else (40, 40)
            gains = np.column_stack([
                np.repeat([.1, .2, .3], [low, 960 - low, 40]),
                np.repeat([.5, .6, .7], [40, 960 - high, high]),
            ])
            populations.append((0., gains, np.full(1000, np.nan), np.ones((1000, 1))))
        pool = make_pool(populations, count=1)
        reference = make_pool([cloud(0., [.15], 1000)] * 4, count=1)
        diag = ri._precision({'rare': pool, 'common': reference}, {}, [('rare', .01), ('common', .99)])
        # With four equal populations, the SE for tail fractions [p, p, p, p+d] is d/4.
        np.testing.assert_allclose(pool.gain_interval_se, [.010, .0055])
        np.testing.assert_array_equal(reference.gain_interval_se, [0.])
        self.assertTrue(diag['met'])

    def test_endpoint_coverage_se_is_symmetric_and_scale_invariant(self):
        rng = np.random.default_rng(2026)
        raw = [rng.beta(1., 2., size=(4096, 1)) for _ in range(4)]
        broad = make_pool([(0., g, np.full(len(g), np.nan), np.ones((len(g), 1))) for g in raw])
        narrow = make_pool([(0., .5 + .00004 * g, np.full(len(g), np.nan), np.ones((len(g), 1))) for g in raw])
        mirrored = make_pool([(0., 1. - g, np.full(len(g), np.nan), np.ones((len(g), 1))) for g in raw])
        diag_broad = ri._precision({"r": broad}, {}, [("r", 1.)])
        diag_narrow = ri._precision({"r": narrow}, {}, [("r", 1.)])
        diag_mirrored = ri._precision({"r": mirrored}, {}, [("r", 1.)])
        # Endpoint coverage SE depends on Monte Carlo tail mass, not posterior width.
        self.assertLess(diag_broad["timing_se"], ri.TIMING_TARGET)
        self.assertAlmostEqual(diag_broad["timing_se"], diag_mirrored["timing_se"], places=12)
        self.assertAlmostEqual(diag_broad["timing_se"], diag_narrow["timing_se"], places=12)

    def test_dominant_population_deletion_renormalizes_on_its_own_scale(self):
        strong = cloud(0., [.875, .75], 512)
        weak = cloud(-1000., [.125, .25], 512)
        pool = make_pool([strong, weak, weak, weak], count=1)
        z = pool.evidence(np.array([[True]*4, [False, True, True, True]]))
        self.assertAlmostEqual(z[1], -1000.)
        # Timing precision uses all completed population endpoints even when the saved archive is smaller.
        empty = cloud(-1000., [.125, .25], 0)
        single_source = make_pool([strong, empty, empty, empty], count=1)
        diagnostics = ri._precision({'r': single_source}, {}, [('r', 1.)])
        self.assertTrue(np.isinf(diagnostics['timing_se']))
        np.testing.assert_array_equal(single_source.gain_interval_se, [np.nan, np.nan])
        self.assertFalse(diagnostics['met'])

    def test_precision_uses_uncapped_endpoints_while_archive_stays_fixed(self):
        rng = np.random.default_rng(77)
        pops = [(0., rng.random((512, 1)), np.full(512, np.nan), np.ones((512, 1))) for _ in range(16)]
        pool = make_pool(pops, count=ri.POSTERIOR_DRAW_COUNT)
        gains_all, sizes_all = pool.endpoints()
        self.assertEqual(len(gains_all[0]), 16 * 512)
        self.assertEqual(sizes_all.tolist(), [512] * 16)
        archived_gains, _, _ = pool.archive()
        self.assertEqual(len(archived_gains), ri.POSTERIOR_DRAW_COUNT)
        diag = ri._precision({'r': pool}, {}, [('r', 1.)])
        # With 8,192 uncapped endpoints, 2.5% tail SE is ~0.0017 (well below the N=2048 floor ~0.0035).
        self.assertLess(diag['timing_se'], 0.003)

    def test_precision_and_consumers_share_unique_joint_rows(self):
        # Keep all 2,048 source rows when possible. The grown pool must keep
        # distinct indices, even for point masses with identical timing values.
        rng = np.random.default_rng(4767)
        pool = ri.RoutePool(None, rng, ri.POSTERIOR_DRAW_COUNT)
        populations = []
        for i in range(5):
            tags = np.arange(i * 512, (i + 1) * 512)
            gains = rng.uniform(.49995, .50005, size=(512, 1))
            populations.append((-1000. * (i % 2), gains, tags, gains.copy()))
        with patch.object(ri, 'sample_population', side_effect=populations):
            for _ in range(4):
                pool.add_population(ri.ANCESTORS)
            gains, tags, shares = pool.archive()
            np.testing.assert_array_equal(tags, np.arange(2048))
            pool.add_population(ri.ANCESTORS)
        diagnostics = ri._precision({'r': pool}, {}, [('r', 1.)])
        gains, tags, shares = pool.archive()
        self.assertEqual(np.unique(tags).size, 2048)
        np.testing.assert_array_equal(shares, gains)
        np.testing.assert_array_equal(gains, np.concatenate([p[1] for p in populations])[tags])
        np.testing.assert_array_equal(pool.archive()[1], tags)
        (all_gains, all_tags, _), _ = pool.endpoints()
        lo, hi = ri._endpoints(all_gains)
        tail_mass = []
        for i in range(5):
            dates = all_gains[all_tags // 512 != i]
            tail_mass.append([np.mean(dates <= lo), np.mean(dates >= hi)])
        expected_se = np.sqrt(4 * np.var(tail_mass, axis=0).mean())
        self.assertAlmostEqual(diagnostics['timing_se'], expected_se)

    def test_initial_populations_suffice_when_precision_is_met(self):
        problems = {key: SimpleNamespace(route=SimpleNamespace(rng=np.random.default_rng(seed)))
                    for seed, key in enumerate(("a", "b"))}
        with warnings.catch_warnings(), patch.object(ri, "sample_population",
                return_value=cloud(-1500., [.25, .5], 20)) as run:
            warnings.simplefilter("error", RuntimeWarning)
            result, diagnostics = ri.solve_routes(problems, {}, [("a", 1.), ("b", 1.)], 30)
        self.assertTrue(diagnostics["met"])
        self.assertEqual((diagnostics["ancestors"], diagnostics["populations"]), (512, 4))
        for key, problem in problems.items():
            sizes = [c.args[1] for c in run.call_args_list if c.args[0] is problem]
            self.assertEqual(sizes, [512] * 4)
            self.assertAlmostEqual(result[key][0], -1500.)
            self.assertEqual(result[key][1].shape, (30, 2))

    def test_segment_growth_uses_probability_errors_and_pools_every_active_route(self):
        # All gains coincide, so timing SE is zero. The first case spreads enough
        # mass over five fixed competitors that only the leading-pair SE misses.
        # In the second, a fluctuating third route moves both leaders' probabilities
        # while their conditional pair probability is constant.
        for field, evidence, other, fixed, expected_rounds in [
            ("leading_pair_probability_se", [1., 1., 1., 1.4], 1., {f"f{i}": np.log(.8) for i in range(5)}, [4, 7]),
            ("max_probability_se", [.2, .2, .2, .48], 1., {"f": np.log(1.1)}, [4, 9]),
            ("odds_se", [1., 1., 1., 2.], 1e-30, {}, [4]),
        ]:
            with self.subTest(field=field):
                problems = {key: SimpleNamespace(key=key, route=SimpleNamespace(rng=np.random.default_rng(seed)))
                            for seed, key in enumerate(("a", "b"))}
                count = expected_rounds[-1]
                weights = {"a": evidence + [evidence[0]] * (count - 4), "b": [other] * count}
                draws = {key: iter(values) for key, values in weights.items()}
                checked = []
                precision = ri._precision

                def sample(problem, ancestors, rng, *, ess_fraction):
                    self.assertEqual(ancestors, 512)
                    self.assertEqual(ess_fraction, 0.7)
                    return cloud(np.log(next(draws[problem.key])), [.5], 31)

                def check(pools, fixed, priors):
                    self.assertEqual(len(pools["a"].logz), len(pools["b"].logz))
                    diagnostic = precision(pools, fixed, priors)
                    checked.append(diagnostic)
                    return diagnostic

                with warnings.catch_warnings(), patch.object(ri, "sample_population", side_effect=sample), \
                        patch.object(ri, "_precision", side_effect=check):
                    warnings.simplefilter("error", RuntimeWarning)
                    priors = [(key, 1.) for key in (*problems, *fixed)]
                    result, diagnostics = ri.solve_routes(problems, fixed, priors, archive_size=30, ess_fraction=0.7)
                self.assertEqual([d["populations"] for d in checked], expected_rounds)
                self.assertTrue(diagnostics["met"])
                self.assertGreater(checked[0][field], .075 if field == "odds_se" else ri.ROUTE_PROBABILITY_TARGET)
                for key, evidence_values in weights.items():
                    self.assertAlmostEqual(result[key][0], np.log(np.mean(evidence_values)))
                    self.assertEqual(result[key][1].shape, (30, 1))

    def test_single_route_timing_adds_populations_and_warns_at_cap(self):
        problem = SimpleNamespace(route=SimpleNamespace(rng=np.random.default_rng(867)))
        evidence = [1., 2., 4., 8.]
        populations = [cloud(np.log(x), [gain, .5], 31)
                       for x, gain in zip(evidence, [.25, .25, .25, .75])] * 4
        with patch.object(ri, "sample_population", side_effect=populations) as run:
            with self.assertWarnsRegex(RuntimeWarning, "16 independent populations"):
                result, diagnostics = ri.solve_routes({"r": problem}, {}, [("r", 1.)], 30)
        self.assertFalse(diagnostics["met"])
        self.assertEqual(diagnostics["odds_se"], 0.)
        self.assertGreater(diagnostics["timing_se"], ri.TIMING_TARGET)
        self.assertEqual((diagnostics["ancestors"], diagnostics["populations"]), (512, 16))
        self.assertEqual([c.args[1] for c in run.call_args_list], [512] * 16)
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

    def test_solve_routes_sizes_thread_pool_for_later_round_growth(self):
        problem = SimpleNamespace(route=SimpleNamespace(rng=np.random.default_rng(7)))
        seen_workers = []

        class _PoolContext:
            def __enter__(self):
                return None

            def __exit__(self, *args):
                return False

        def record_pool(max_workers):
            seen_workers.append(max_workers)
            return _PoolContext()

        with (
            patch.object(ri, "_can_parallelize", return_value=True),
            patch.object(ri.route_smc_numba, "ensure_route_kernel_compiled"),
            patch.object(ri.route_smc_numba, "get_num_threads", return_value=16),
            patch.object(ri.route_smc_numba, "thread_pool", side_effect=record_pool),
            patch.object(ri, "sample_population", return_value=cloud(-1., [.25], 32)),
        ):
            _, diagnostics = ri.solve_routes({"r": problem}, {}, [("r", 1.)], 30)

        self.assertTrue(diagnostics["met"])
        self.assertEqual(seen_workers, [ri.MAX_POPULATIONS - ri.INITIAL_POPULATIONS])
