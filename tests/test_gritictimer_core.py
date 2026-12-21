import json
import os
import sys
import tempfile
import unittest
import warnings
from io import StringIO
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

import numpy as np
import pandas as pd

from gritic import dataloader, gritictimer
from gritic.distributiontools import IntervalSpec
from gritic.wgd_posterior import WGDPosterior


class CloneFractionAndRouteBasicsTest(unittest.TestCase):
    def test_sample_clone_fractions_include_residual_clonal_fraction(self):
        np.testing.assert_array_equal(
            gritictimer.get_sample_clone_fractions(None),
            [1.0],
        )
        table = pd.DataFrame({'Subclone_Fraction': [0.2, 0.3]})
        np.testing.assert_allclose(
            gritictimer.get_sample_clone_fractions(table),
            [0.5, 0.2, 0.3],
        )

    def test_small_subclone_shares_contribute_to_the_residual(self):
        # Each small share is half a step at 0.5. Together they change the sum.
        shares = [0.5, 2**-54, 2**-54]
        table = pd.DataFrame({'Subclone_Fraction': shares})
        self.assertEqual(gritictimer.get_sample_clone_fractions(table)[0], 0.5 - 2**-53)

    def test_small_positive_clonal_residual_is_preserved(self):
        # pandas 2.3 can round the float just below one to one when reading a TSV.
        table = pd.DataFrame({'Subclone_Fraction': [1 - 2**-53]})
        self.assertEqual(gritictimer.get_sample_clone_fractions(table)[0], 2**-53)

    def test_clonal_residual_after_selection_merging_and_rescaling(self):
        for shares, expected in (
            ([.11, .19, .56, .14], 0.0),
            ([.17, .83000000000002], 0.0),
            ([1 - 2**-12], 2**-12),  # Short, exact decimal representation in the TSV.
            ([.75, .0625], .25),  # The second cluster falls below the selection threshold.
        ):
            with self.subTest(shares=shares):
                rows = ''.join(f'{i}\t{ccf}\t{share}\n' for i, (ccf, share) in
                               enumerate(zip((.8, .6, .4, .2), shares), 1))
                table = dataloader.load_subclone_table(StringIO(
                    'Cluster\tSubclone_CCF\tSubclone_Fraction\n' + rows
                ))
                selected = dataloader.get_valid_subclones(dataloader.validate_subclone_values(table))
                fractions = gritictimer.get_sample_clone_fractions(dataloader.filter_excess_subclones(selected))
                self.assertEqual(fractions[0], expected)
                for mode in ('supplied', 'adjusted'):
                    alpha = gritictimer.get_clone_share_prior_alpha(fractions, np.ones_like(fractions), mode)
                    self.assertTrue(np.isfinite(alpha).all())

    def test_material_excess_still_fails_prior_validation(self):
        table = pd.DataFrame({'Subclone_Fraction': [.5, .5000000000001]})
        fractions = gritictimer.get_sample_clone_fractions(table)
        with self.assertRaisesRegex(ValueError, 'non-negative'):
            gritictimer.get_clone_share_prior_alpha(fractions, subclone_fraction_prior='supplied')

    def test_route_initialization_and_reset_clear_all_fit_state(self):
        classifier = gritictimer.RouteClassifier(2, 1, False, 'No_WGD')
        route = next(iter(classifier.routes.values()))
        self.assertEqual(route.short_id, route.route_id[:9])
        self.assertEqual(route.total_cn, 3)
        self.assertIsNone(route.mirror_route_id)
        for attribute in (
            'log_evidence',
            'node_timing',
            'wgd_timing_store',
            'n_events_store',
            'mult_store',
            'unphased_mirror_source',
            'density',
            'inference_method',
            'smc_precision',
            'population_log_evidence',
            'archive_population_sizes',
        ):
            self.assertIsNone(getattr(route, attribute), attribute)
        self.assertTrue(np.isnan(route.run_time))
        self.assertTrue(np.isnan(route.probability_se))
        self.assertTrue(np.isnan(route.penalized_probability_se))

        route.log_evidence = 5
        route.node_timing = np.ones((1, 1))
        route.run_time = 1
        route.inference_method = 'Waste_Free_SMC'
        route.smc_precision = {'met': True}
        route.population_log_evidence = np.zeros(4)
        route.archive_population_sizes = np.array([1, 1, 1, 1])
        route.probability_se = 0.01
        route.penalized_probability_se = 0.02
        route.reset_fit()
        self.assertIsNone(route.log_evidence)
        self.assertIsNone(route.node_timing)
        self.assertIsNone(route.inference_method)
        self.assertIsNone(route.smc_precision)
        self.assertIsNone(route.population_log_evidence)
        self.assertIsNone(route.archive_population_sizes)
        self.assertTrue(np.isnan(route.run_time))
        self.assertTrue(np.isnan(route.probability_se))
        self.assertTrue(np.isnan(route.penalized_probability_se))

    def test_average_events_and_node_timing_before_and_after_fit(self):
        route = next(iter(
            gritictimer.RouteClassifier(2, 1, False, 'No_WGD').routes.values()
        ))
        self.assertTrue(np.isnan(route.get_average_events('N_Events')))
        self.assertTrue(np.isnan(route.get_node_timing(0)))
        route.n_events_store = {'N_Events': [1, 2, 3]}
        route.node_timing = np.array([
            [0.1, 0.2],
            [0.3, 0.4],
            [0.5, 0.6],
            [0.7, 0.8],
        ])
        self.assertEqual(route.get_average_events('N_Events'), 2)
        np.testing.assert_array_equal(route.get_node_timing(2), [0.5, 0.6])

    def test_event_estimate_uses_every_aligned_posterior_row(self):
        route = gritictimer.Route.__new__(gritictimer.Route)
        expected = (np.array([2, 3, 1, 3]), np.array([0, 1, 0, 0]), np.array([1, 0, 0, 1]))
        route.route_tree = SimpleNamespace(get_n_events_batch=mock.Mock(return_value=expected))
        node_timing = np.arange(12).reshape(3, 4)
        wgd_timing = np.array([.1, .2, .3, .4])
        counts = route.get_n_events_estimate(node_timing, wgd_timing)
        route.route_tree.get_n_events_batch.assert_called_once_with(
            node_timing, wgd_timing, gain_ranks=None, wgd_ranks=None)
        for key, values in zip(('N_Events', 'Pre_WGD_Losses', 'Post_WGD_Losses'), expected):
            np.testing.assert_array_equal(counts[key], values)


class RouteClassifierOutputTest(unittest.TestCase):
    def fitted_classifier(self):
        classifier = gritictimer.RouteClassifier(2, 1, False, 'No_WGD')
        route = next(iter(classifier.routes.values()))
        route.log_evidence = 0.0
        route.gain_interval_se = {0: 0.0080123456789}
        route.node_timing = np.array([
            [0.1, 0.4, 0.9],
            [1.0, 1.0, 1.0],
            [1.0, 1.0, 1.0],
            [1.0, 1.0, 1.0],
        ])
        route.wgd_timing_store = np.full(3, np.nan)
        route.mult_store = np.ones((3, 5))
        route.n_events_store = {
            'N_Events': [1, 2],
            'Pre_WGD_Losses': [np.nan, np.nan],
            'Post_WGD_Losses': [np.nan, np.nan],
        }
        route.run_time = 1.23456
        route.density = 0.8
        classifier._finalize_fit()
        return classifier, route

    def test_output_routes_require_fit(self):
        classifier = gritictimer.RouteClassifier(2, 1, False, 'No_WGD')
        with self.assertRaisesRegex(ValueError, "hasn't been fit"):
            classifier._get_output_routes()

    def test_output_routes_reject_short_identifier_collision(self):
        classifier = gritictimer.RouteClassifier.__new__(
            gritictimer.RouteClassifier
        )
        first = SimpleNamespace(short_id='same')
        second = SimpleNamespace(short_id='same')
        classifier.routes = {'full-a': first, 'full-b': second}
        classifier.route_probabilities = {'full-a': 0.5, 'full-b': 0.5}
        with self.assertRaisesRegex(ValueError, 'collisions: same'):
            classifier._get_output_routes()

    def test_route_table_reports_probability_events_runtime_and_density(self):
        classifier, route = self.fitted_classifier()
        table = classifier.get_route_table()
        self.assertEqual(table['Route'].tolist(), [route.short_id])
        self.assertEqual(table['Probability'].tolist(), [1.0])
        self.assertEqual(table['Probability_SE'].tolist(), [0.0])
        self.assertEqual(table['Penalized_Probability_SE'].tolist(), [0.0])
        self.assertEqual(table['Average_N_Events'].tolist(), [1.5])
        self.assertTrue(np.isnan(table.loc[0, 'Average_Pre_WGD_Losses']))
        self.assertTrue(np.isnan(table.loc[0, 'Average_Post_WGD_Losses']))
        self.assertEqual(table['Time'].tolist(), [route.run_time])
        self.assertEqual(table['Density'].tolist(), [0.8])

    def test_timing_table_reports_phasing_moments_median_and_interval(self):
        classifier, route = self.fitted_classifier()
        table = classifier.get_timing_table(interval=IntervalSpec(1))
        self.assertEqual(len(table), 1)
        self.assertEqual(table.loc[0, 'Route'], route.short_id)
        self.assertEqual(table.loc[0, 'Inference_Route'], route.short_id)
        self.assertEqual(table.loc[0, 'Node'], 0)
        self.assertEqual(table.loc[0, 'Node_Phasing'], 'Major')
        self.assertEqual(table.loc[0, 'Timing'], 0.4)
        self.assertEqual(table.loc[0, 'Timing_Mean'], np.mean([0.1, 0.4, 0.9]))
        self.assertEqual(table.loc[0, 'Timing_Std'], np.std([0.1, 0.4, 0.9]))
        self.assertEqual(table.loc[0, 'Timing_CI_Low'], 0.1)
        self.assertEqual(table.loc[0, 'Timing_CI_High'], 0.9)
        self.assertEqual(table.loc[0, 'Interval_SE'], 0.0080123456789)
        np.testing.assert_array_equal(
            classifier.get_best_timing(),
            np.array([[0.1, 0.4, 0.9]]),
        )

    def test_single_particle_timing_has_zero_standard_deviation(self):
        classifier, route = self.fitted_classifier()
        route.node_timing = route.node_timing[:, :1]

        table = classifier.get_timing_table(interval=IntervalSpec(1))

        self.assertEqual(table.loc[0, 'Timing_Mean'], 0.1)
        self.assertEqual(table.loc[0, 'Timing_Std'], 0.0)

    def test_timing_table_rejects_duplicate_route_node_pairs(self):
        classifier, route = self.fitted_classifier()
        route.route_tree.timeable_nodes = [0, 0]
        with self.assertRaisesRegex(ValueError, 'unique Route and Node'):
            classifier.get_timing_table(interval=IntervalSpec(1))

    def test_shared_route_trees_must_match_classifier_state(self):
        source = gritictimer.RouteClassifier(2, 1, False, 'No_WGD')
        route_trees = {
            route_id: route.route_tree
            for route_id, route in source.routes.items()
        }
        with self.assertRaisesRegex(ValueError, 'must match'):
            gritictimer.RouteClassifier(
                3,
                1,
                False,
                'No_WGD',
                route_trees=route_trees,
            )

    def test_fit_route_classifiers_rejects_mismatched_states_before_sampling(self):
        first = gritictimer.RouteClassifier(2, 1, False, 'No_WGD')
        second = gritictimer.RouteClassifier(3, 1, False, 'No_WGD')
        with self.assertRaisesRegex(ValueError, 'matching copy-number state'):
            gritictimer.fit_route_classifiers(
                [(first, None, None), (second, None, None)],
                None,
            )
        gritictimer.fit_route_classifiers([], None)


class TimerHelperTest(unittest.TestCase):
    def test_aggregate_writers_send_one_header_on_stdout_or_an_open_pipe(self):
        for writer, columns in (
            (gritictimer.write_route_table, gritictimer.ROUTE_TABLE_COLUMNS),
            (gritictimer.write_gain_timing_table, gritictimer.GAIN_TIMING_TABLE_COLUMNS),
        ):
            with self.subTest(writer=writer.__name__), tempfile.TemporaryDirectory() as directory:
                rows = pd.DataFrame([{'Route': 'NA'}, {'Route': 'NULL'}], columns=columns)
                path = Path(directory) / 'output.tsv'
                writer(rows, path)
                for chunks in (False, True):
                    reader, writer_fd = os.pipe()
                    with os.fdopen(reader, 'rb') as source:
                        with os.fdopen(writer_fd, 'wb') as sink:
                            if chunks:
                                writer(rows.iloc[:1], sink)
                                writer(rows.iloc[1:], sink, header=False)
                            else:
                                with mock.patch.object(sys, 'stdout', sink):
                                    writer(rows, '-')
                        self.assertEqual(source.read(), path.read_bytes())

    def test_aggregate_writers_append_one_segment_without_rewriting_rows(self):
        writers = [
            (gritictimer.write_route_table, gritictimer.ROUTE_TABLE_COLUMNS,
             'Sample_ID', 'Segment_ID', 'Probability'),
            (gritictimer.write_gain_timing_table,
             gritictimer.GAIN_TIMING_TABLE_COLUMNS, 'Sample', 'Segment', 'Timing'),
        ]
        with tempfile.TemporaryDirectory() as directory:
            for writer, columns, sample, segment, value in writers:
                path = Path(directory) / f'{writer.__name__}.tsv'
                first = {
                    sample: '001', segment: '0002', 'Route': 'NA',
                    value: 0.12345678901234568,
                }
                second = {
                    sample: '001', segment: '0003', 'Route': 'NULL', value: 0.5,
                }
                if 'Node' in columns:
                    first['Node'] = 0
                    second['Node'] = 2
                writer(pd.DataFrame([first], columns=columns), path)
                header, first_row = path.read_bytes().splitlines()
                self.assertEqual(header, '\t'.join(columns).encode())
                self.assertIn(b'0.12345678901234568', first_row)

                # Preserve existing quoting even if the file lacks a final newline.
                prefix = header + b'\n' + first_row.replace(b'\tNA\t', b'\t"NA"\t')
                path.write_bytes(prefix)
                writer(pd.DataFrame([second], columns=columns), path)
                expected_row = '\t'.join(
                    str(second.get(column, '')) for column in columns
                ).encode()
                self.assertEqual(
                    path.read_bytes(), prefix + b'\n' + expected_row + b'\n'
                )

    def test_classifier_output_byte_estimate_uses_all_retained_arrays(self):
        tree = SimpleNamespace(
            major_cn=3,
            minor_cn=1,
            timeable_nodes=[0, 1],
            non_phased_node_order=[0, 1, 2, 3, 4],
        )
        result = gritictimer.estimate_classifier_output_bytes(
            {'route': tree},
            n_subclones=2,
        )
        expected_conditional_values = (
            gritictimer.ROUTE_CONDITIONAL_SAMPLE_COUNT * (5 + 9 + 1 + 2 + 1)
        )
        self.assertEqual(
            result,
            8 * (expected_conditional_values + 3 * gritictimer.ROUTE_CONDITIONAL_SAMPLE_COUNT),
        )
        self.assertEqual(gritictimer.estimate_classifier_output_bytes({}, 5), 0)

    def test_add_wgd_info_returns_copy_with_all_fields(self):
        source = pd.DataFrame({'Route': ['r']})
        result = gritictimer.add_wgd_info_to_route_table(
            source,
            {
                'WGD_Timing': 0.5,
                'WGD_Timing_CI_Low': 0.2,
                'WGD_Timing_CI_High': 0.8,
            },
            True,
        )
        self.assertEqual(list(source.columns), ['Route'])
        self.assertEqual(result.loc[0, 'WGD_Timing'], 0.5)
        self.assertEqual(result.loc[0, 'WGD_Timing_CI_Low'], 0.2)
        self.assertEqual(result.loc[0, 'WGD_Timing_CI_High'], 0.8)
        self.assertTrue(result.loc[0, 'WGD_Status'])

    def test_wgd_info_uses_posterior_draws_and_configured_interval(self):
        missing = gritictimer.get_wgd_info(None)
        self.assertTrue(all(np.isnan(value) for value in missing.values()))
        draws = np.sqrt(np.linspace(0., 1., 1001))
        posterior = WGDPosterior(draws)
        for spec in (IntervalSpec(1), IntervalSpec(.8), IntervalSpec(.8, 'hpd')):
            low, high = gritictimer.get_interval_bounds(draws, spec)
            observed = gritictimer.get_wgd_info(posterior, interval=spec)
            np.testing.assert_array_equal(list(observed.values()), [np.quantile(draws, .5), low, high])

    def test_potential_wgd_segments_filter_cn_mutations_and_autosomes(self):
        segments = [
            SimpleNamespace(major_cn=2, n_mutations=10, chromosome='1'),
            SimpleNamespace(major_cn=2, n_mutations=9, chromosome='1'),
            SimpleNamespace(major_cn=3, n_mutations=20, chromosome='1'),
            SimpleNamespace(major_cn=2, n_mutations=20, chromosome='X'),
        ]
        sample = SimpleNamespace(autosomes=['1', '2'], segments=segments)
        self.assertEqual(
            gritictimer.get_potential_wgd_segments(sample),
            [segments[0]],
        )

    def test_permitted_copy_number_state_boundaries(self):
        cases = (
            ((1, 0, False), True),
            ((1, 1, True), True),
            ((2, 0, False), True),
            ((2, 2, True), False),
            ((3, 3, True), True),
            ((5, 5, True), True),
            ((6, 4, True), True),
            ((6, 5, True), False),
            ((7, 3, False), True),
            ((7, 4, False), False),
            ((8, 1, True), True),
            ((8, 2, True), False),
            ((9, 0, False), False),
            ((2, 3, False), False),
            ((2, -1, False), False),
            ((0, 0, False), False),
        )
        for arguments, expected in cases:
            with self.subTest(arguments=arguments):
                self.assertIs(
                    gritictimer.check_permitted_cn_state(*arguments),
                    expected,
                )

    def test_timeable_segments_groups_and_filters_in_input_order(self):
        segments = [
            SimpleNamespace(
                segment_id='keep-a', major_cn=3, minor_cn=1, n_mutations=5
            ),
            SimpleNamespace(
                segment_id='exclude', major_cn=3, minor_cn=1, n_mutations=9
            ),
            SimpleNamespace(
                segment_id='few', major_cn=4, minor_cn=2, n_mutations=1
            ),
            SimpleNamespace(
                segment_id='keep-b', major_cn=3, minor_cn=1, n_mutations=6
            ),
            SimpleNamespace(
                segment_id='invalid', major_cn=8, minor_cn=2, n_mutations=20
            ),
        ]
        result = gritictimer.get_timeable_segments(
            SimpleNamespace(segments=segments),
            wgd_status=False,
            excluded_segment_ids=['exclude'],
            min_mutations=5,
        )
        self.assertEqual(list(result), [(3, 1)])
        self.assertEqual(result[(3, 1)], [segments[0], segments[3]])

    def test_json_scalar_normalizes_numpy_and_nonfinite_values(self):
        cases = (
            (np.int64(3), 3),
            (np.float64(0.5), 0.5),
            (np.nan, None),
            (np.inf, None),
            (pd.NA, None),
            (None, None),
            ('value', 'value'),
        )
        for value, expected in cases:
            with self.subTest(value=value):
                self.assertEqual(gritictimer._json_scalar(value), expected)

    def test_write_wgd_calling_info_emits_strict_json(self):
        with tempfile.TemporaryDirectory() as directory:
            gritictimer.write_wgd_calling_info(
                {
                    'WGD_Timing': np.float64(0.5),
                    'WGD_Timing_CI_Low': np.float64(.2),
                    'WGD_Timing_CI_High': np.float64(.8),
                },
                overlap_proportion=np.float64(0.7),
                best_overlap_timing=np.nan,
                major_cn_mode=np.int64(2),
                wgd_status=True,
                output_dir=Path(directory),
                sample_id='sample',
            )
            path = Path(directory) / 'sample_wgd_calling_info.json'
            text = path.read_text(encoding='utf-8')
        self.assertTrue(text.endswith('\n'))
        self.assertNotIn('NaN', text)
        self.assertNotIn('Infinity', text)
        self.assertEqual(json.loads(text), {
            'WGD_Timing': 0.5,
            'WGD_Timing_CI_Low': .2,
            'WGD_Timing_CI_High': .8,
            'WGD_Timing_CI_Width': .9,
            'WGD_Timing_CI_Method': 'equal-tailed',
            'Major_CN_Mode': 2,
            'Overlap_Proportion': 0.7,
            'WGD_Status': True,
            'Best_Overlap_Timing': None,
        })


class RouteProbabilityJackknifeSETest(unittest.TestCase):
    @staticmethod
    def _manual_jackknife_se(loo_matrix):
        pops = loo_matrix.shape[0]
        centered = loo_matrix - loo_matrix.mean(axis=0, keepdims=True)
        return np.sqrt(((pops - 1) / pops) * np.sum(centered * centered, axis=0))

    def test_joint_jackknife_propagates_evidence_and_uneven_population_events(self):
        classifier = gritictimer.RouteClassifier(3, 1, True, 'Default')
        route_ids = sorted(classifier.routes)
        self.assertEqual(len(route_ids), 3)

        # Simulate P=5 populations with uneven hypergeometric archive block sizes summing to 10.
        sizes = np.array([3, 1, 2, 2, 2], dtype=np.intp)
        pop_logz = [
            np.log([1.0, 1.4, 0.9, 1.1, 1.2]),
            np.log([0.6, 0.5, 0.8, 0.7, 0.6]),
            np.log([0.2, 0.3, 0.2, 0.1, 0.2]),
        ]
        event_draws = [
            np.array([2, 2, 3, 2, 3, 3, 2, 2, 3, 2], dtype=float),
            np.array([3, 3, 3, 4, 3, 4, 3, 3, 4, 3], dtype=float),
            np.array([2, 2, 2, 2, 2, 2, 2, 2, 2, 2], dtype=float),
        ]
        for rid, lz, ev in zip(route_ids, pop_logz, event_draws, strict=True):
            route = classifier.routes[rid]
            route.population_log_evidence = lz
            route.log_evidence = float(gritictimer.logsumexp(lz) - np.log(len(lz)))
            route.archive_population_sizes = sizes
            route.n_events_store = {'N_Events': ev, 'Pre_WGD_Losses': ev * 0, 'Post_WGD_Losses': ev * 0}
            route.inference_method = 'Waste_Free_SMC'
            route.run_time = 0.1
            route.density = 1.0

        classifier._finalize_fit()
        table = gritictimer.posteriortablegen.add_penalized_probability(
            classifier.get_route_table().assign(Sample_ID='S', Segment_ID='seg1')
        ).set_index('Route')

        # Manual LOO verification across all 5 population deletions.
        pops = 5
        deletions = ~np.eye(pops, dtype=bool)
        loo_logz = np.column_stack([
            gritictimer.logsumexp(np.where(deletions, lz, -np.inf), axis=1) - np.log(pops - 1)
            for lz in pop_logz
        ])
        loo_probs = gritictimer.softmax(loo_logz, axis=1)
        expected_prob_se = self._manual_jackknife_se(loo_probs)

        starts = np.cumsum(sizes) - sizes
        ends = np.cumsum(sizes)
        loo_events = np.column_stack([
            np.array([(ev.sum() - ev[s:e].sum()) / (len(ev) - (e - s)) for s, e in zip(starts, ends)])
            for ev in event_draws
        ])
        coeff = gritictimer.posteriortablegen.NON_PARSIMONY_PENALTY_COEFFICIENT
        loo_pen_probs = gritictimer.softmax(loo_logz - coeff * loo_events, axis=1)
        expected_pen_se = self._manual_jackknife_se(loo_pen_probs)

        for idx, rid in enumerate(route_ids):
            short_id = classifier.routes[rid].short_id
            self.assertAlmostEqual(table.loc[short_id, 'Probability_SE'], expected_prob_se[idx], places=14)
            self.assertAlmostEqual(
                table.loc[short_id, 'Penalized_Probability_SE'], expected_pen_se[idx], places=14
            )

    def test_unphased_mirror_halves_combined_fit_se_and_fixed_no_gain_tracks_competitor_se(self):
        classifier = gritictimer.RouteClassifier(4, 4, False, 'No_WGD')
        asym_source = next(
            r for r in classifier.routes.values()
            if r.mirror_route_id != r.route_id and r.route_id < r.mirror_route_id
        )
        asym_mirror = classifier.routes[asym_source.mirror_route_id]
        sym_route = next(r for r in classifier.routes.values() if r.mirror_route_id == r.route_id)

        # Restrict to one asymmetric mirror pair (SMC) plus one symmetric fixed route (Fixed_No_Gain)
        # plus one Zero_Support route to exercise all regimes simultaneously.
        zero_route = next(
            r for r in classifier.routes.values()
            if r.route_id not in {asym_source.route_id, asym_mirror.route_id, sym_route.route_id}
        )
        classifier.routes = {
            r.route_id: r for r in (asym_source, asym_mirror, sym_route, zero_route)
        }

        pop_lz = np.log([1.0, 1.5, 0.8, 1.2])
        asym_source.population_log_evidence = pop_lz
        asym_source.log_evidence = float(gritictimer.logsumexp(pop_lz) - np.log(4))
        asym_source.archive_population_sizes = np.array([2, 2, 2, 2], dtype=np.intp)
        asym_source.n_events_store = {
            'N_Events': np.full(8, 4.0),
            'Pre_WGD_Losses': np.full(8, np.nan),
            'Post_WGD_Losses': np.full(8, np.nan),
        }
        asym_source.gain_interval_se = {n: 0.004 for n in asym_source.route_tree.timeable_nodes}
        asym_source.node_timing = np.full((len(asym_source.route_tree.non_phased_node_order), 8), 0.5)
        asym_source.wgd_timing_store = np.full(8, np.nan)
        asym_source.mult_store = np.ones((8, 12))
        asym_source.density = 1.0
        asym_source.inference_method = 'Waste_Free_SMC'
        asym_mirror._reuse_fitted_unphased_mirror(asym_source, 0)

        # Fixed_No_Gain competitor: deterministic log_evidence (population_log_evidence is None),
        # yet its normalized posterior probability fluctuates as asym_source's evidence varies!
        sym_route.log_evidence = 0.0
        sym_route.n_events_store = {
            'N_Events': np.full(8, 4.0),
            'Pre_WGD_Losses': np.full(8, np.nan),
            'Post_WGD_Losses': np.full(8, np.nan),
        }
        sym_route.inference_method = 'Fixed_No_Gain'

        zero_route.log_evidence = -np.inf
        zero_route.inference_method = 'Zero_Support'

        classifier._finalize_fit()

        self.assertEqual(zero_route.probability_se, 0.0)
        self.assertEqual(zero_route.penalized_probability_se, 0.0)
        self.assertGreater(sym_route.probability_se, 0.0)
        # Since P_source + P_mirror + P_sym == 1 and P_source == P_mirror in every deletion,
        # SE(P_source) == SE(P_mirror) == 0.5 * SE(P_sym)!
        self.assertAlmostEqual(asym_source.probability_se, asym_mirror.probability_se, places=15)
        self.assertAlmostEqual(asym_source.probability_se, 0.5 * sym_route.probability_se, places=15)
        self.assertAlmostEqual(
            asym_source.penalized_probability_se, 0.5 * sym_route.penalized_probability_se, places=15
        )


if __name__ == '__main__':
    unittest.main()
