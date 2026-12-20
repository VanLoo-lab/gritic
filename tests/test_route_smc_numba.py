import tempfile
import unittest
import warnings
from pathlib import Path
from unittest import mock

import numba
import numpy as np
import pandas as pd

from gritic import (
    gritictimer,
    route_inference,
    route_smc,
    route_smc_numba,
    sampletools,
    timingio,
    wgd_posterior,
)
from gritic.route_geometry import EmpiricalWGD, RouteProblem


def _make_mult_store(major_cn, minor_cn, n_subclones=0, *, phased=False, n_groups=12, seed=0):
    rng = np.random.default_rng(seed)
    n_np = major_cn + n_subclones
    np_arr = rng.dirichlet(np.ones(n_np) * 1.5, size=n_groups)
    np_corr = np.linspace(0.75, 1.0, n_np)
    np_weights = rng.integers(1, 4, size=n_groups, dtype=np.int64)

    maj_arr = maj_corr = maj_weights = None
    min_arr = min_corr = min_weights = None
    if phased and major_cn > 0:
        n_maj = major_cn + n_subclones
        maj_arr = rng.dirichlet(np.ones(n_maj) * 1.5, size=max(4, n_groups // 2))
        maj_corr = np.linspace(0.8, 1.0, n_maj)
        maj_weights = rng.integers(1, 3, size=maj_arr.shape[0], dtype=np.int64)
    if phased and minor_cn > 0:
        n_min = minor_cn + n_subclones
        min_arr = rng.dirichlet(np.ones(n_min) * 1.5, size=max(4, n_groups // 2))
        min_corr = np.linspace(0.8, 1.0, n_min)
        min_weights = rng.integers(1, 3, size=min_arr.shape[0], dtype=np.int64)

    return sampletools.MultProbabilityStore(
        {'Non_Phased': np_arr, 'Major': maj_arr, 'Minor': min_arr, 'All': np_arr},
        {'Non_Phased': np_corr, 'Major': maj_corr, 'Minor': min_corr, 'All': np_corr},
        {'Non_Phased': np_weights, 'Major': maj_weights, 'Minor': min_weights, 'All': np_weights},
        major_cn,
        minor_cn,
        n_subclones,
        segment_id=f'seg_{major_cn}_{minor_cn}_{n_subclones}_{int(phased)}',
    )


def _eval_compiled_route_ll_batch(target, gains, wgd, shares):
    n = len(gains)
    out = np.empty(n, dtype=np.float64)
    n_mult_cols = 2 * target.major_cn + target.minor_cn
    max_state_cols = max(1, target.major_cn + (target.n_clones - 1))
    times_buf = np.empty(target.n_nodes, dtype=np.float64)
    dur_buf = np.empty(target.n_nodes, dtype=np.float64)
    raw_mult_buf = np.empty(n_mult_cols, dtype=np.float64)
    state_buf = np.empty(max_state_cols, dtype=np.float64)
    for i in range(n):
        out[i] = route_smc_numba._eval_route_particle_ll(
            target,
            np.ascontiguousarray(gains[i], dtype=np.float64),
            float(wgd[i]),
            np.ascontiguousarray(shares[i], dtype=np.float64),
            times_buf,
            dur_buf,
            raw_mult_buf,
            state_buf,
        )
    return out


def _make_pooled_wgd_problems(minor_cns=(0, 1, 2), n_subclones=1, phased=False, n_groups=16, seed=10):
    alpha = np.array([1.8] + [1.2] * n_subclones) if n_subclones else np.ones(1)
    problems = []
    for idx, minor_cn in enumerate(minor_cns):
        pseudo_minor = 0 if minor_cn == 2 else minor_cn
        store = _make_mult_store(2, pseudo_minor, n_subclones, phased=phased, n_groups=n_groups, seed=seed + idx)
        clf = gritictimer.RouteClassifier(2, pseudo_minor, False, 'No_WGD', rng=np.random.default_rng(idx + 1))
        route, = clf.routes.values()
        problems.append(RouteProblem(route, store, alpha, None))
    return problems


def _make_wgd_sample_with_complex_segments(seed=7):
    """Build a compact synthetic WGD=1 sample exercising all parallel phases."""
    rng = np.random.default_rng(seed)
    copy_number_table = pd.DataFrame({
        'Chromosome': ['1', '2', '3', '4', '5', '6', '7'],
        'Segment_Start': [0] * 7,
        'Segment_End': [10_000_000] * 7,
        'Major_CN': [2, 2, 2, 2, 3, 3, 3],
        'Minor_CN': [0, 1, 2, 2, 0, 1, 1],
    })
    rows = []
    # Purity = 0.8, true WGD time ~ 0.45.
    purity = 0.8
    for seg_idx, row in copy_number_table.iterrows():
        chrom = row['Chromosome']
        major_cn, minor_cn = int(row['Major_CN']), int(row['Minor_CN'])
        total_cn = major_cn + minor_cn
        n_mut = 16 if major_cn == 2 else 12
        for m in range(n_mut):
            depth = 60
            # Mix of mult=2 (pre-WGD) and mult=1 (post-WGD) SNVs.
            mult = 2 if (m % 3 == 0) else 1
            vaf = (purity * mult) / (purity * total_cn + 2.0 * (1.0 - purity))
            alt = max(3, min(depth - 1, int(rng.binomial(depth, vaf))))
            rows.append({
                'Chromosome': chrom,
                'Position': 1_000 + m * 10_000,
                'Tumor_Ref_Count': depth - alt,
                'Tumor_Alt_Count': alt,
            })
    mutation_table = pd.DataFrame(rows)
    subclone_table = pd.DataFrame({
        'Cluster': ['subclone-1'],
        'Subclone_CCF': [0.4],
        'Subclone_Fraction': [0.15],
    })
    return sampletools.Sample(
        mutation_table,
        copy_number_table,
        subclone_table,
        sample_id='SYN_WGD',
        purity=purity,
        merge_cn=False,
    )


class RouteSMCNumbaTest(unittest.TestCase):
    def test_cut_group_volume_and_cumulative_probabilities(self):
        classifier = gritictimer.RouteClassifier(5, 5, True, 'Default')
        route = next(r for r in classifier.routes.values() if r.short_id == 'd096f8f23')
        problem = RouteProblem(route, _make_mult_store(5, 5), [1.], EmpiricalWGD([.2, .5]))
        target = route_smc_numba.build_route_target(problem)

        # The four cut volumes in this group are (1, 12, 6, 12) / 48.
        # Sequential addition moves the third sampling boundary by one ulp.
        self.assertEqual(target.group_volumes[2], 31 / 48)
        end = target.within_group_offsets[3]
        np.testing.assert_array_equal(target.within_group_cdfs[end-2:end], [19 / 31, 1.])

    def test_rounded_final_resampling_position_stays_on_positive_support(self):
        # These Philox words give the kernel the identity shuffle for two
        # parents, followed by the largest float below 1 for the grid offset.
        for last_weight in (0., 1e-30):
            with self.subTest(last_weight=last_weight):
                bitgen = np.random.Philox(0)
                state = bitgen.state
                state['buffer'][:] = np.iinfo(np.uint64).max
                state['buffer_pos'] = 1
                bitgen.state = state
                parents = route_smc_numba._systematic_parents(
                    np.array([1., last_weight]), 2, np.random.Generator(bitgen))
                np.testing.assert_array_equal(parents, [0, 0])

    def setUp(self):
        self.addCleanup(numba.set_num_threads, numba.get_num_threads())
        self.max_threads = min(4, numba.config.NUMBA_NUM_THREADS)
        self.thread_counts = (1, self.max_threads) if self.max_threads > 1 else (1,)

    def _parallel_result(self, results):
        if self.max_threads == 1:
            self.skipTest('Serial output verified. Cross-thread comparison requires two Numba threads.')
        return results[self.max_threads]

    def test_compiled_route_log_likelihood_matches_python_across_modes(self):
        wgd_dist = EmpiricalWGD(np.linspace(0.25, 0.55, 128))
        cases = [
            (1, 0, False, 0, False),
            (2, 0, False, 0, False),
            (2, 1, False, 1, True),
            (3, 0, True, 0, False),
            (3, 1, True, 1, True),
            (3, 1, True, 2, True),
            (4, 2, True, 1, True),
        ]
        for idx, (major_cn, minor_cn, wgd_flag, n_sub, phased) in enumerate(cases):
            with self.subTest(major=major_cn, minor=minor_cn, wgd=wgd_flag, sub=n_sub, phased=phased):
                store = _make_mult_store(major_cn, minor_cn, n_sub, phased=phased, n_groups=15, seed=idx + 1)
                alpha = np.array([1.8] + [1.1] * n_sub) if n_sub else np.ones(1)
                clf = gritictimer.RouteClassifier(
                    major_cn, minor_cn, wgd_flag, 'Default', rng=np.random.default_rng(idx + 1),
                )
                route = next(iter(clf.routes.values()))
                problem = RouteProblem(route, store, alpha, wgd_dist if wgd_flag else None)
                target = route_smc_numba.build_route_target(problem)
                gains, wgd, shares = problem.draw_prior(40, np.random.default_rng(idx + 100))
                ll_py = problem.log_likelihood(gains, wgd, shares)
                ll_nb = _eval_compiled_route_ll_batch(target, gains, wgd, shares)
                np.testing.assert_allclose(ll_nb, ll_py, rtol=1e-12, atol=1e-11)

    def test_compiled_route_likelihood_zero_detectable_returns_neg_inf(self):
        arr = np.array([[0.7, 0.3], [0.2, 0.8]], dtype=np.float64)
        # Detection probability is zero for multiplicity 1 and nonzero for multiplicity 2.
        corr = np.array([0.0, 1.0], dtype=np.float64)
        weights = np.array([2, 3], dtype=np.int64)
        store = sampletools.MultProbabilityStore(
            {'Non_Phased': arr, 'Major': None, 'Minor': None, 'All': arr},
            {'Non_Phased': corr, 'Major': None, 'Minor': None, 'All': corr},
            {'Non_Phased': weights, 'Major': None, 'Minor': None, 'All': weights},
            2, 0, 0,
        )
        clf = gritictimer.RouteClassifier(2, 0, False, 'No_WGD', rng=np.random.default_rng(1))
        route, = clf.routes.values()
        problem = RouteProblem(route, store, np.ones(1), None)
        target = route_smc_numba.build_route_target(problem)
        # At gain time 0.0, pre-gain duration is 0 so only multiplicity 1 has mass -> detectable == 0.
        gains = np.array([[0.0], [0.5]], dtype=np.float64)
        wgd = np.array([np.nan, np.nan], dtype=np.float64)
        shares = np.ones((2, 1), dtype=np.float64)
        ll_py = problem.log_likelihood(gains, wgd, shares)
        ll_nb = _eval_compiled_route_ll_batch(target, gains, wgd, shares)
        self.assertEqual(ll_py[0], -np.inf)
        self.assertEqual(ll_nb[0], -np.inf)
        np.testing.assert_allclose(ll_nb[1], ll_py[1], rtol=1e-12, atol=1e-11)

    def test_route_likelihood_is_invariant_to_subnormal_detection_scale(self):
        clf = gritictimer.RouteClassifier(2, 0, False, 'No_WGD', rng=np.random.default_rng(1))
        route, = clf.routes.values()
        gains = np.array([[0.0], [0.5], [1.0]])
        wgd = np.full(3, np.nan)
        shares = np.ones((3, 1))
        reads = np.array([[0.25, 0.75]])
        weights = np.ones(1, dtype=np.int64)
        # At gain time 0.5 the two multiplicities have branch lengths 1 and 0.5.
        # Their detection factors (0.5 and 1) give them equal detectable mass.
        # At either endpoint only one multiplicity has mass.
        expected = np.log([0.25, 0.5, 0.75])
        for scale in (1.0, 1e-310):
            with self.subTest(scale=scale):
                correction = scale * np.array([0.5, 1.0])
                store = sampletools.MultProbabilityStore(
                    {'Non_Phased': reads, 'Major': None, 'Minor': None, 'All': reads},
                    {'Non_Phased': correction, 'Major': None, 'Minor': None, 'All': correction},
                    {'Non_Phased': weights, 'Major': None, 'Minor': None, 'All': weights},
                    2, 0, 0,
                )
                problem = RouteProblem(route, store, np.ones(1), None)
                target = route_smc_numba.build_route_target(problem)
                np.testing.assert_allclose(problem.log_likelihood(gains, wgd, shares), expected,
                                           rtol=1e-12, atol=0.)
                np.testing.assert_allclose(_eval_compiled_route_ll_batch(target, gains, wgd, shares),
                                           expected, rtol=1e-12, atol=0.)

    def test_compiled_pooled_log_likelihood_matches_python(self):
        for minor_cns, n_sub, phased in (
            ((0,), 0, False),
            ((0, 1), 1, False),
            ((0, 1, 2), 1, True),
            ((0, 1, 2), 2, True),
        ):
            with self.subTest(minor_cns=minor_cns, n_sub=n_sub, phased=phased):
                problems = _make_pooled_wgd_problems(minor_cns, n_sub, phased=phased)
                pooled = wgd_posterior._PooledWGD(problems)
                pt = route_smc_numba.build_pooled_wgd_target(pooled)
                rng = np.random.default_rng(9)
                gains = rng.random((50, 1))
                shares = (rng.dirichlet(pooled.alpha, 50) if len(pooled.alpha) > 1 else np.ones((50, 1)))
                # The pooled likelihood is the product of the classes' own route likelihoods.
                ll_py = sum(p.log_likelihood(gains, np.full(50, np.nan), block)
                            for p, block in zip(pooled.problems, pooled.class_shares(shares), strict=True))
                ll_nb = route_smc_numba.eval_pooled_ll_compiled(pt, gains, shares)
                np.testing.assert_allclose(ll_nb, ll_py, rtol=1e-12, atol=1e-11)

    def test_single_numba_signature_across_diverse_problems(self):
        route_smc_numba.ensure_route_kernel_compiled()
        route_smc_numba.ensure_pooled_kernels_compiled()
        wgd_dist = EmpiricalWGD(np.linspace(0.2, 0.6, 64))

        # Include read-only pandas-derived arrays and writable NumPy arrays,
        # variable WGD, independent WGD, zero gains, phasing, and multiple subclones.
        for idx, (maj, min_, wgd_flag, n_sub, phased) in enumerate([
            (1, 0, False, 1, False),
            (2, 0, False, 0, False),
            (2, 1, True, 1, True),
            (3, 1, True, 2, True),
        ]):
            store = _make_mult_store(maj, min_, n_sub, phased=phased, n_groups=8, seed=idx + 20)
            # Simulate read-only pandas CoW weights array.
            ro_weights = store.non_phased_weights.view()
            ro_weights.flags.writeable = False
            store.non_phased_weights = ro_weights
            alpha = np.array([1.8] + [1.1] * n_sub) if n_sub else np.ones(1)
            clf = gritictimer.RouteClassifier(maj, min_, wgd_flag, 'Default', rng=np.random.default_rng(idx + 1))
            for route in clf.routes.values():
                problem = RouteProblem(route, store, alpha, wgd_dist if wgd_flag else None)
                route_smc.sample_population(problem, 64, np.random.default_rng(idx + 50))
                break

        for minor_cns, n_sub in (((0,), 0), ((0, 1, 2), 1)):
            pooled = wgd_posterior._PooledWGD(_make_pooled_wgd_problems(minor_cns, n_sub, n_groups=8))
            route_smc.sample_population(pooled, 64, np.random.default_rng(77))

        for name in (
            '_sample_route_population_numba',
            '_pooled_init_block_numba',
            '_pooled_prepare_stage_numba',
            '_pooled_stage_block_numba',
            '_pooled_check_decorrelated_numba',
            '_eval_pooled_ll_batch_numba',
            '_advance_pooled_chains_numba',
        ):
            fn = getattr(route_smc_numba, name)
            with self.subTest(kernel=name):
                self.assertEqual(len(fn.signatures), 1)

    def test_malformed_probability_rows_raise_value_error(self):
        store = _make_mult_store(2, 0, 0, n_groups=5, seed=3)
        store.non_phased_array[0, 0] += 0.25
        clf = gritictimer.RouteClassifier(2, 0, False, 'No_WGD', rng=np.random.default_rng(1))
        route, = clf.routes.values()
        problem = RouteProblem(route, store, np.ones(1), None)
        with self.assertRaisesRegex(ValueError, 'Every grouped read likelihood must sum to one'):
            route_smc.sample_population(problem, 64, np.random.default_rng(1))

    def test_unresolved_route_error_and_batch_marking(self):
        # Create a 2+0 route where every draw has zero detectable state (all corrections 0).
        arr = np.full((6, 2), 0.5, dtype=np.float64)
        zero_corr = np.zeros(2, dtype=np.float64)
        weights = np.ones(6, dtype=np.int64)
        bad_store = sampletools.MultProbabilityStore(
            {'Non_Phased': arr, 'Major': None, 'Minor': None, 'All': arr},
            {'Non_Phased': zero_corr, 'Major': None, 'Minor': None, 'All': zero_corr},
            {'Non_Phased': weights, 'Major': None, 'Minor': None, 'All': weights},
            2, 0, 0, segment_id='UNRES_SEG',
        )
        good_store = _make_mult_store(2, 0, 0, n_groups=6, seed=4)
        clf_bad = gritictimer.RouteClassifier(2, 0, False, 'No_WGD', rng=np.random.default_rng(1))
        bad_route, = clf_bad.routes.values()
        bad_problem = RouteProblem(bad_route, bad_store, np.ones(1), None)
        with self.assertRaises(route_smc.UnresolvedRouteFitError) as ctx:
            route_smc.sample_population(bad_problem, 64, np.random.default_rng(1))
        self.assertIn(str(9 * 8 * 64), str(ctx.exception))

        # Test multi-segment fit_route_classifiers marks Unresolved_Fit when an unresolved route fails.
        clf_good = gritictimer.RouteClassifier(2, 0, False, 'No_WGD', rng=np.random.default_rng(2))
        clf_bad2 = gritictimer.RouteClassifier(2, 0, False, 'No_WGD', rng=np.random.default_rng(3))
        numba.set_num_threads(self.max_threads)
        # Bypass has_empty_detection_support so the unresolved route reaches SMC.
        with mock.patch.object(RouteProblem, 'has_empty_detection_support', return_value=False):
            with self.assertRaises(route_smc.UnresolvedRouteFitError):
                gritictimer.fit_route_classifiers(
                    [(clf_good, good_store, None), (clf_bad2, bad_store, None)],
                    None,
                )
        bad_route2, = clf_bad2.routes.values()
        self.assertEqual(bad_route2.inference_method, 'Unresolved_Fit')

    def test_solve_routes_thread_count_bit_for_bit_determinism(self):
        wgd_dist = EmpiricalWGD(np.linspace(0.3, 0.5, 128))
        store = _make_mult_store(3, 1, 1, phased=True, n_groups=14, seed=11)
        alpha = np.array([1.8, 1.2])

        outputs = {}
        for threads in self.thread_counts:
            numba.set_num_threads(threads)
            clf = gritictimer.RouteClassifier(3, 1, True, 'Default', rng=np.random.default_rng(7))
            problems = {
                key: RouteProblem(route, store, alpha, wgd_dist)
                for key, route in sorted(clf.routes.items())
            }
            weights = [(key, clf.get_route_prior_weight(clf.routes[key])) for key in problems]
            with warnings.catch_warnings():
                warnings.simplefilter('ignore', RuntimeWarning)
                outputs[threads] = route_inference.solve_routes(problems, {}, weights, 250)

        res1, diag1 = outputs[1]
        self.assertEqual(set(res1), set(problems))
        for logz, gains, wgd, shares, gain_se, _ in res1.values():
            self.assertTrue(np.isfinite(logz))
            self.assertEqual((len(gains), len(wgd), len(shares)), (250, 250, 250))
            self.assertEqual(gain_se.shape, (gains.shape[1],))
        res_n, diag_n = self._parallel_result(outputs)
        self.assertEqual(diag1, diag_n)
        self.assertEqual(list(res1), list(res_n))
        for key in res1:
            lz1, g1, w1, s1, se1, _ = res1[key]
            lzn, gn, wn, sn, sen, _ = res_n[key]
            self.assertEqual(lz1, lzn)
            np.testing.assert_array_equal(g1, gn)
            np.testing.assert_array_equal(w1, wn)
            np.testing.assert_array_equal(s1, sn)
            np.testing.assert_array_equal(se1, sen)

    def test_fit_route_classifiers_batch_thread_determinism(self):
        wgd_dist = np.linspace(0.3, 0.5, 128)
        stores = [
            _make_mult_store(3, 1, 1, phased=False, n_groups=10, seed=30 + i)
            for i in range(3)
        ]
        subclones = pd.DataFrame({
            'Cluster': ['sub-1'],
            'Subclone_CCF': [0.4],
            'Subclone_Fraction': [0.15],
        })

        fitted = {}
        for threads in self.thread_counts:
            numba.set_num_threads(threads)
            # Intentionally share one Generator across classifiers to verify RNG isolation.
            shared_rng = np.random.default_rng(99)
            clfs = [
                gritictimer.RouteClassifier(3, 1, True, 'Default', rng=shared_rng)
                for _ in stores
            ]
            with warnings.catch_warnings():
                warnings.simplefilter('ignore', RuntimeWarning)
                gritictimer.fit_route_classifiers(
                    [(clf, store, subclones) for clf, store in zip(clfs, stores, strict=True)],
                    wgd_dist,
                )
            fitted[threads] = clfs

        clfs_1 = fitted[1]
        for clf in clfs_1:
            self.assertTrue(clf.routes)
            self.assertTrue(all(np.isfinite(route.log_evidence) for route in clf.routes.values()))
        clfs_n = self._parallel_result(fitted)
        for c1, cn in zip(clfs_1, clfs_n, strict=True):
            self.assertEqual(list(c1.routes), list(cn.routes))
            for key in c1.routes:
                r1, rn = c1.routes[key], cn.routes[key]
                self.assertEqual(r1.log_evidence, rn.log_evidence)
                np.testing.assert_array_equal(r1.node_timing, rn.node_timing)
                np.testing.assert_array_equal(r1.wgd_timing_store, rn.wgd_timing_store)
                np.testing.assert_array_equal(r1.mult_store, rn.mult_store)
                self.assertEqual(set(r1.n_events_store), set(rn.n_events_store))
                for event_key in r1.n_events_store:
                    np.testing.assert_array_equal(
                        r1.n_events_store[event_key],
                        rn.n_events_store[event_key],
                    )

    def test_zero_gain_variable_wgd_and_independent_wgd_routes(self):
        wgd_dist = EmpiricalWGD(np.linspace(0.25, 0.65, 128))
        # 2+0 with wgd_status=True has a single WGD node and 0 independent gains (variable_wgd=True).
        store_20 = _make_mult_store(2, 0, 1, phased=False, n_groups=8, seed=71)
        clf_20 = gritictimer.RouteClassifier(2, 0, True, 'Default', rng=np.random.default_rng(1))
        for route in clf_20.routes.values():
            problem = RouteProblem(route, store_20, np.array([1.8, 1.2]), wgd_dist)
            if problem.n_gains == 0:
                lz, gains, wgd, shares = route_smc.sample_population(
                    problem, 64, np.random.default_rng(5),
                )
                self.assertTrue(np.isfinite(lz))
                self.assertEqual(gains.shape, (64, 0))
                self.assertEqual(wgd.shape, (64,))
                self.assertEqual(shares.shape, (64, 2))
                self.assertTrue(np.all((wgd >= 0.25) & (wgd <= 0.65)))

        # 3+1 with wgd_status=True contains routes with independent_wgd (no WGD node in tree).
        store_31 = _make_mult_store(3, 1, 0, phased=False, n_groups=8, seed=72)
        clf_31 = gritictimer.RouteClassifier(3, 1, True, 'Default', rng=np.random.default_rng(2))
        checked_independent = False
        for route in clf_31.routes.values():
            problem = RouteProblem(route, store_31, np.ones(1), wgd_dist)
            if problem.independent_wgd:
                checked_independent = True
                lz, gains, wgd, shares = route_smc.sample_population(
                    problem, 64, np.random.default_rng(6),
                )
                self.assertTrue(np.isfinite(lz))
                self.assertEqual(gains.shape, (64, problem.n_gains))
                self.assertTrue(np.all((wgd >= 0.25) & (wgd <= 0.65)))
                self.assertEqual(shares.shape, (64, 1))
                break
        if not checked_independent:
            # 1+0 with wgd_status=True also has independent_wgd when no WGD node is marked.
            store_10 = _make_mult_store(1, 0, 1, phased=False, n_groups=8, seed=73)
            clf_10 = gritictimer.RouteClassifier(1, 0, True, 'Default', rng=np.random.default_rng(3))
            route, = clf_10.routes.values()
            problem = RouteProblem(route, store_10, np.array([1.8, 1.2]), wgd_dist)
            self.assertTrue(problem.independent_wgd)
            lz, gains, wgd, shares = route_smc.sample_population(
                problem, 64, np.random.default_rng(7),
            )
            self.assertTrue(np.isfinite(lz))
            self.assertEqual(gains.shape, (64, 0))
            self.assertTrue(np.all((wgd >= 0.25) & (wgd <= 0.65)))

    def test_fit_pooled_wgd_thread_count_bit_for_bit_determinism(self):
        problems = _make_pooled_wgd_problems((0, 1, 2), n_subclones=1, phased=True, n_groups=12, seed=60)
        outputs = {}
        for threads in self.thread_counts:
            numba.set_num_threads(threads)
            with warnings.catch_warnings():
                warnings.simplefilter('ignore', RuntimeWarning)
                outputs[threads] = wgd_posterior.fit_pooled_wgd(problems, np.random.default_rng(123))

        post1, shares1 = outputs[1]
        self.assertEqual(len(post1.draws), route_inference.POSTERIOR_DRAW_COUNT)
        self.assertTrue(np.all((0. <= post1.draws) & (post1.draws <= 1.)))
        self.assertEqual(len(shares1), len(problems))
        for shares in shares1:
            np.testing.assert_allclose(shares.sum(axis=1), 1.)
        post_n, shares_n = self._parallel_result(outputs)
        self.assertEqual(post1.diagnostics, post_n.diagnostics)
        np.testing.assert_array_equal(post1.draws, post_n.draws)
        for s1, sn in zip(shares1, shares_n, strict=True):
            np.testing.assert_array_equal(s1, sn)

    def test_process_sample_wgd_thread_count_bit_for_bit_determinism(self):
        sample = _make_wgd_sample_with_complex_segments(seed=17)
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            dirs = {}
            for threads in self.thread_counts:
                numba.set_num_threads(threads)
                out_dir = tmp_path / f'run_{threads}'
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore', RuntimeWarning)
                    gritictimer.process_sample(
                        sample,
                        out_dir,
                        wgd_count=1,
                        random_seed=12345,
                    )
                dirs[threads] = out_dir

            d1 = dirs[1]
            manifests = sorted((d1 / 'SYN_WGD_timing_dicts').glob('*.manifest.json'))
            self.assertGreater(len(manifests), 0)
            self.assertEqual(len(timingio.load_wgd_timing_draws(d1 / 'SYN_WGD_timing_dicts')),
                             route_inference.POSTERIOR_DRAW_COUNT)
            dn = self._parallel_result(dirs)
            for suffix in (
                'route_table.tsv',
                'gain_timing_table.tsv',
                'gain_timing_table_wgd_segments.tsv',
                'posterior_timing_table_summary_penalty_False.tsv',
                'posterior_timing_table_summary_penalty_True.tsv',
            ):
                with self.subTest(table=suffix):
                    df1 = pd.read_csv(d1 / f'SYN_WGD_{suffix}', sep='\t').drop(columns=['Time'], errors='ignore')
                    dfn = pd.read_csv(dn / f'SYN_WGD_{suffix}', sep='\t').drop(columns=['Time'], errors='ignore')
                    pd.testing.assert_frame_equal(df1, dfn, check_exact=True)

            self.assertEqual(
                (d1 / 'SYN_WGD_wgd_calling_info.json').read_text(),
                (dn / 'SYN_WGD_wgd_calling_info.json').read_text(),
            )
            self.assertEqual(
                (d1 / 'SYN_WGD_timing_dicts' / 'WGD_timing_draws.tsv').read_bytes(),
                (dn / 'SYN_WGD_timing_dicts' / 'WGD_timing_draws.tsv').read_bytes(),
            )
            for manifest in manifests:
                with self.subTest(archive=manifest.name):
                    arch1 = timingio.load_timing_archive(
                        manifest.with_name(manifest.name.replace('.manifest.json', '.npz')),
                        manifest,
                    )
                    m_n = dn / 'SYN_WGD_timing_dicts' / manifest.name
                    arch_n = timingio.load_timing_archive(
                        m_n.with_name(m_n.name.replace('.manifest.json', '.npz')),
                        m_n,
                    )
                    self.assertEqual(list(arch1), list(arch_n))
                    for route_key in arch1:
                        self.assertEqual(list(arch1[route_key]), list(arch_n[route_key]))
                        for field in arch1[route_key]:
                            np.testing.assert_array_equal(
                                arch1[route_key][field], arch_n[route_key][field],
                            )

    def test_nested_serial_thread_pool_does_not_reuse_outer_executor(self):
        with route_smc_numba.thread_pool(2) as outer:
            self.assertIsNotNone(outer)
            with route_smc_numba.thread_pool(2) as reused:
                self.assertIs(reused, outer)
            with route_smc_numba.thread_pool(1) as serial:
                self.assertIsNone(serial)
            with route_smc_numba.thread_pool(0) as zero:
                self.assertIsNone(zero)

    def test_negative_residual_zero_detection_returns_neg_inf_in_both_paths(self):
        raw = np.array([1.0 + 1e-16, -1e-16], dtype=np.float64)
        corr = np.array([0.0, 1.0], dtype=np.float64)
        probs = np.array([[0.3, 0.7]], dtype=np.float64)
        weights = np.array([1], dtype=np.int64)
        ll_py = sampletools.evaluate_likelihood_array_numba(raw[None, :].copy(), probs, corr, weights)
        ll_nb = route_smc_numba._phase_log_likelihood(
            raw, 0, 2, np.array([1.0]), 1, probs, corr, weights, np.empty(2, dtype=np.float64),
        )
        self.assertTrue(np.isneginf(ll_py[0]))
        self.assertTrue(np.isneginf(ll_nb))
        # NaN in corrections still propagates as NaN.
        nan_corr = np.array([0.0, np.nan], dtype=np.float64)
        ll_py_nan = sampletools.evaluate_likelihood_array_numba(raw[None, :].copy(), probs, nan_corr, weights)
        ll_nb_nan = route_smc_numba._phase_log_likelihood(
            raw, 0, 2, np.array([1.0]), 1, probs, nan_corr, weights, np.empty(2, dtype=np.float64),
        )
        self.assertTrue(np.isnan(ll_py_nan[0]))
        self.assertTrue(np.isnan(ll_nb_nan))

    def test_material_negative_mass_is_rejected_before_detection(self):
        raw = np.array([1., -2.e-12])
        probs = np.array([[.3, .7]])
        weights = np.array([1])
        # Zero detection in the invalid category must not hide its negative mass.
        correction = np.array([1., 0.])
        with self.assertRaisesRegex(ValueError, 'negative multiplicity mass'):
            sampletools.evaluate_likelihood_array_numba(raw[None, :], probs, correction, weights)
        with self.assertRaisesRegex(ValueError, 'negative multiplicity mass'):
            route_smc_numba._phase_log_likelihood(
                raw, 0, 2, np.ones(1), 1, probs, correction, weights, np.empty(2),
            )

    def test_route_durations_checked_before_normalizing_and_scaling_by_clone_share(self):
        clf = gritictimer.RouteClassifier(2, 1, False, 'No_WGD', rng=np.random.default_rng(43))
        route, = clf.routes.values()
        wgd = np.full(1, np.nan)
        shares = np.array([[1.e-8, 1. - 1.e-8]])
        for phased in (False, True):
            with self.subTest(phased=phased):
                store = _make_mult_store(2, 1, 1, phased=phased)
                problem = RouteProblem(route, store, np.ones(2), None)
                target = route_smc_numba.build_route_target(problem)
                rounded = np.array([[-1.e-16]])
                _, mass = problem.states(rounded, wgd, shares)
                self.assertTrue(np.all(mass >= 0.))
                at_boundary = problem.log_likelihood(np.zeros((1, 1)), wgd, shares)
                np.testing.assert_allclose(problem.log_likelihood(rounded, wgd, shares), at_boundary)
                np.testing.assert_allclose(_eval_compiled_route_ll_batch(target, rounded, wgd, shares), at_boundary)
                invalid = np.array([[-2.e-12]])
                with self.assertRaisesRegex(ValueError, 'negative multiplicity mass'):
                    problem.log_likelihood(invalid, wgd, shares)
                with self.assertRaisesRegex(ValueError, 'negative multiplicity mass'):
                    _eval_compiled_route_ll_batch(target, invalid, wgd, shares)

    def test_reflection_avoids_cancellation_and_stays_in_bounds(self):
        cases = [
            (1.2, -1e16, 1.1, 1.0),
            (1e-15, -1e6, 0.0, -1e-15),
            (-1e-15, 0.0, 1e6, 1e-15),
            (3.2, 0.0, 1.0, 0.8),
            (2.2, 0.0, 1.0, 0.2),
            (-1.2, 0.0, 1.0, 0.8),
            (-2.2, 0.0, 1.0, 0.2),
            (1.0, 0.0, 0.0, 0.0),
        ]
        steps = np.array([c[0] for c in cases], dtype=np.float64)
        los = np.array([c[1] for c in cases], dtype=np.float64)
        his = np.array([c[2] for c in cases], dtype=np.float64)
        expected = np.array([c[3] for c in cases], dtype=np.float64)
        nb_res = np.array([route_smc_numba._reflect_scalar(s, lo, hi) for s, lo, hi in zip(steps, los, his)])
        np.testing.assert_allclose(nb_res, expected, rtol=1e-12, atol=1e-15)
        self.assertTrue(np.all((nb_res >= los) & (nb_res <= his)))

    def test_reflected_gain_stays_after_its_wgd_or_parent(self):
        routes = gritictimer.RouteClassifier(3, 0, True, 'Default').routes.values()
        store = _make_mult_store(3, 0)
        # In both routes the last gain starts at .9 and its lower bound is .1.
        # At the chord endpoint, .9 + (-.8) rounds below .1. In the second
        # case the parent stays fixed while the child moves back to meet it.
        for route_id, initial, seed in [('a6f61a754', [.9], 0), ('e758000f2', [.1, .9], 4)]:
            with self.subTest(route_id=route_id):
                route = next(r for r in routes if r.short_id == route_id)
                problem = RouteProblem(route, store, [1.], [.1])
                target = route_smc_numba.build_route_target(problem)
                wgd = np.array([.1])
                free = problem.free_gains(wgd)
                n = len(initial)
                rng = np.random.default_rng(seed)
                normal = rng.standard_normal(n)
                step = 2.38 * rng.standard_normal()
                unit = normal[-1] / np.linalg.norm(normal)
                factor = np.zeros((n, n))
                factor[-1, -1] = -.8 / (step * unit)
                gains = np.array([initial])
                shares = np.ones((1, 1))
                ll = np.zeros(1)
                status = route_smc_numba._gaussian_move_route(
                    target, gains, wgd, shares, ll, 0., factor, free, np.random.default_rng(seed),
                    np.empty(n), np.empty(n), np.empty(n), np.empty(1), np.empty(1),
                    np.empty(target.n_nodes), np.empty(target.n_nodes), np.empty(6), np.empty(3),
                )
                self.assertEqual(status, route_smc_numba._STATUS_OK)
                self.assertGreaterEqual(gains[0, -1], .1)
                self.assertAlmostEqual(gains[0, -1], .1, places=15)
                self.assertTrue(np.all(problem._durations(problem._all_times(gains, wgd)) >= 0))

    def test_gain_boundary_roundoff_is_repaired_but_material_excursions_are_rejected(self):
        for near, invalid, bound in [(-1.4e-17, -.01, 0.), (np.nextafter(1., 2.), 1.01, 1.)]:
            with self.subTest(bound=bound):
                self.assertEqual(route_smc_numba._bounded_gain_time(near, 0., 1.), bound)
                self.assertTrue(np.isnan(route_smc_numba._bounded_gain_time(invalid, 0., 1.)))

    def test_decorrelated_fails_closed_on_nonfinite_features(self):
        rng = np.random.default_rng(12)
        origin = rng.standard_normal((64, 2))
        current = rng.standard_normal((64, 2))
        self.assertTrue(route_smc_numba._decorrelated(origin, current))
        for bad in (np.nan, np.inf, -np.inf):
            with self.subTest(bad=bad):
                broken_cur = current.copy()
                broken_cur[0, 1] = bad
                self.assertFalse(route_smc_numba._decorrelated(origin, broken_cur))
                broken_orig = origin.copy()
                broken_orig[-1, 0] = bad
                self.assertFalse(route_smc_numba._decorrelated(broken_orig, current))
        # Extreme finite values whose squared norm overflows to inf must also fail closed.
        huge = np.full((64, 1), 1e200)
        huge[0, 0] = -1e200
        self.assertFalse(route_smc_numba._decorrelated(huge, huge[::-1].copy()))

    def test_compiled_entry_points_validate_ancestors_without_index_error(self):
        route = next(iter(gritictimer.RouteClassifier(2, 0, False, 'No_WGD').routes.values()))
        problem = RouteProblem(route, _make_mult_store(2, 0), [1.], None)
        route_target = route_smc_numba.build_route_target(problem)
        pooled = wgd_posterior._PooledWGD([problem])
        pooled_target = route_smc_numba.build_pooled_wgd_target(pooled)
        for bad in (0, 32, 63, 64.0, True):
            with self.subTest(ancestors=bad):
                with self.assertRaisesRegex(ValueError, 'ancestors'):
                    route_smc_numba.sample_route_population_compiled(
                        problem, route_target, bad, np.random.default_rng(1), route_smc.UnresolvedRouteFitError,
                    )
                with self.assertRaisesRegex(ValueError, 'ancestors'):
                    route_smc_numba.sample_pooled_wgd_batch_compiled(
                        pooled, pooled_target, bad, [np.random.default_rng(1)], route_smc.UnresolvedRouteFitError,
                    )


if __name__ == '__main__':
    unittest.main()
