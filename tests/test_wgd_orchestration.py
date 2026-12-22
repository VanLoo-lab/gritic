import json
import tempfile
import unittest
import warnings
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

import numpy as np
import pandas as pd

from gritic import gritictimer, sampletools, timingio
from gritic.priors import Priors
from gritic.wgd_posterior import WGDPosterior


def _candidate_timing_table(segment):
    """Return the minimum realistic table consumed by WGD orchestration."""
    return pd.DataFrame({
        'Route': [f'route-{segment.segment_id}'],
        'Node': [0],
        'Node_Phasing': ['Major'],
        'Timing': [0.5],
        'Timing_Mean': [0.5],
        'Timing_Std': [0.05],
        'Timing_CI_Low': [0.4],
        'Timing_CI_High': [0.6],
        'Probability': [1.0],
        'Average_Pre_WGD_Losses': [0.0],
        'Average_Post_WGD_Losses': [0.0],
        'Segment_ID': [segment.segment_id],
        'Minor_CN': [segment.minor_cn],
    })


def _fake_candidate(segment_id, minor_cn, width):
    return SimpleNamespace(
        segment_id=segment_id,
        major_cn=2,
        minor_cn=minor_cn,
        width=width,
        subclone_table=None,
    )


def _uniform_posterior(low, high):
    return WGDPosterior(np.linspace(low, high, 1001))


class AutomaticWGDIntegrationTest(unittest.TestCase):
    @staticmethod
    def make_sample():
        copy_number_table = pd.DataFrame({
            'Chromosome': ['1', '1', '2'],
            'Segment_Start': [0, 1_000, 0],
            'Segment_End': [1_000, 1_200, 1_000],
            'Major_CN': [2, 3, 2],
            'Minor_CN': [1, 1, 2],
        })
        mutation_table = pd.DataFrame({
            'Chromosome': ['1'] * 24 + ['2'] * 12,
            'Position': (
                list(range(10, 22)) + list(range(1_010, 1_022)) + list(range(10, 22))
            ),
            'Tumor_Ref_Count': [20] * 36,
            'Tumor_Alt_Count': [5] * 36,
        })
        return sampletools.Sample(
            mutation_table,
            copy_number_table,
            None,
            sample_id='AUTO_WGD_COMPLEX',
            purity=0.8,
            merge_cn=False,
        )

    def test_rejected_overlap_skips_pooling_and_removes_old_wgd_outputs_on_overwrite(self):
        sample = self.make_sample()
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / sample.sample_id
            timing = output / f'{sample.sample_id}_timing_dicts'
            timing.mkdir(parents=True)
            stale = [timing / timingio.WGD_TIMING_DRAWS_FILE]
            for minor_cn in (0, 1, 2):
                stale.extend(timingio.get_timing_archive_paths(timing, f'WGD_minor_cn_{minor_cn}'))
            for path in stale:
                path.touch()
            unrelated = timing / 'unrelated.npz'
            unrelated.touch()
            with (
                mock.patch.object(gritictimer.distributiontools, 'get_ids_with_maximum_overlap',
                                  return_value=(['1-0-1000'], 1000, .4)),
                mock.patch.object(gritictimer, 'get_combined_segment_timing_cn_2') as pool,
                mock.patch.object(gritictimer, 'get_timeable_segments', return_value={}),
                self.assertWarnsRegex(UserWarning, 'overlap proportion is less than'),
            ):
                gritictimer.process_sample(sample, output, overwrite=True, random_seed=2026)
            pool.assert_not_called()
            self.assertTrue(unrelated.exists())
            self.assertFalse(any(path.exists() for path in stale))
            call = json.loads((output / f'{sample.sample_id}_wgd_calling_info.json').read_text())
            self.assertFalse(call['WGD_Status'])
            self.assertEqual(call['Overlap_Proportion'], .5)
            self.assertTrue((output / f'{sample.sample_id}_gain_timing_table_wgd_segments.tsv').exists())

    def test_non_wgd_overwrite_removes_stale_wgd_segment_table_and_segment_archives(self):
        sample = self.make_sample()
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / sample.sample_id
            timing = output / f'{sample.sample_id}_timing_dicts'
            timing.mkdir(parents=True)
            stale_wgd_table = output / f'{sample.sample_id}_gain_timing_table_wgd_segments.tsv'
            stale_wgd_table.write_text('stale\n')
            stale_segment_paths = timingio.get_timing_archive_paths(timing, '9-0-500')
            stale_wgd_paths = [
                timing / timingio.WGD_TIMING_DRAWS_FILE,
                *timingio.get_timing_archive_paths(timing, 'WGD_minor_cn_1'),
            ]
            for path in (*stale_segment_paths, *stale_wgd_paths):
                path.touch()
            unrelated = timing / 'unrelated.npz'
            unrelated.touch()

            with self.assertWarnsRegex(UserWarning, 'WGD count 0'):
                gritictimer.process_sample(sample, output, wgd_count=0, overwrite=True, random_seed=2026)

            self.assertFalse(stale_wgd_table.exists())
            self.assertFalse(any(path.exists() for path in stale_segment_paths))
            self.assertFalse(any(path.exists() for path in stale_wgd_paths))
            self.assertTrue(unrelated.exists())
            retained_paths = timingio.get_timing_archive_paths(timing, '1-1000-1200')
            self.assertTrue(all(path.exists() for path in retained_paths))

    def test_missing_timing_archive_fails_with_or_without_diagnostics(self):
        sample = self.make_sample()
        original_write = gritictimer.write_timing_archive
        for diagnostics in (True, False):
            with self.subTest(diagnostics=diagnostics), tempfile.TemporaryDirectory() as directory:
                output = Path(directory) / sample.sample_id
                skipped = []

                def skip_segment(timing_dict, output_dir, segment_id):
                    if segment_id == '1-1000-1200':
                        skipped.append(segment_id)
                        return None
                    return original_write(timing_dict, output_dir, segment_id)

                with (
                    mock.patch.object(gritictimer, 'write_timing_archive', side_effect=skip_segment),
                    self.assertRaises(OSError) as error,
                ):
                    gritictimer.process_sample(sample, output, wgd_count=1, random_seed=2026,
                                               write_diagnostics=diagnostics)
                self.assertEqual(skipped, ['1-1000-1200'])
                self.assertIn('1-1000-1200_timing_dict.npz', str(error.exception))
                self.assertFalse((output / f'{sample.sample_id}_gritic_diagnostics.json').exists())

    def test_automatic_call_times_a_real_wgd_constrained_3_plus_1_gain(self):
        sample = self.make_sample()
        priors = Priors(wgd_timing_prior='jeffreys', subclonal_mass_prior='jeffreys')
        classifier = gritictimer.RouteClassifier(3, 1, True, 'Default')
        route_trees = {r.short_id:r.route_tree for r in classifier.routes.values()}
        constrained = 0
        with tempfile.TemporaryDirectory() as temporary_directory:
            output_directory = Path(temporary_directory) / sample.sample_id
            with mock.patch.object(gritictimer, 'RouteProblem', wraps=gritictimer.RouteProblem) as problem:
                gritictimer.process_sample(
                    sample, output_directory, priors=priors, wgd_count=None, random_seed=8128,
                )
            # Two candidate clocks and two pooled classes precede the ordinary segment.
            self.assertEqual(sum(call.args[0].wgd_clock for call in problem.call_args_list), 4)
            for call in problem.call_args_list:
                route, _, empirical = call.args
                self.assertEqual(route.priors, priors)
                self.assertEqual(route.wgd_clock, empirical is None)

            with (
                output_directory
                / 'AUTO_WGD_COMPLEX_wgd_calling_info.json'
            ).open(encoding='utf-8') as input_file:
                calling_info = json.load(input_file)

            self.assertEqual(calling_info['Major_CN_Mode'], 2)
            self.assertIs(calling_info['WGD_Status'], True)
            self.assertEqual(calling_info['WGD_Timing_Prior'], 'jeffreys')
            self.assertEqual(calling_info['Gain_Timing_Prior'], 'uniform')
            self.assertEqual(calling_info['Subclonal_Mass_Prior'], 'jeffreys')
            self.assertEqual(calling_info['Subclone_Split_Prior'], 'uniform')
            self.assertEqual(calling_info['Overlap_Proportion'], 1.0)
            self.assertTrue(
                all(
                    0 <= calling_info[key] <= 1
                    for key in (
                        'WGD_Timing',
                        'WGD_Timing_CI_Low',
                        'WGD_Timing_CI_High',
                        'Best_Overlap_Timing',
                    )
                )
            )

            candidate_table = pd.read_csv(
                output_directory
                / 'AUTO_WGD_COMPLEX_gain_timing_table_wgd_segments.tsv',
                sep='\t',
            )
            self.assertEqual(set(candidate_table['Segment_ID']), {'1-0-1000', '2-0-1000'})
            self.assertTrue(candidate_table['Intersecting'].all())

            timing_directory = output_directory / 'AUTO_WGD_COMPLEX_timing_dicts'
            wgd_grid, median = timingio.load_wgd_draws_and_median(timing_directory, calling_info['WGD_Timing'])
            self.assertEqual(len(wgd_grid), 2048)
            self.assertEqual(np.quantile(wgd_grid, 0.5), median)
            self.assertEqual(calling_info['WGD_Timing_CI_Method'], 'equal-tailed')
            self.assertTrue(np.all((0 <= wgd_grid) & (wgd_grid <= 1)))
            for minor_cn in (1, 2):
                paths = timingio.get_timing_archive_paths(timing_directory, f'WGD_minor_cn_{minor_cn}')
                pooled, = timingio.load_timing_archive(*paths).values()
                self.assertEqual(pooled['Timing'].shape, (len(wgd_grid), 1))
                np.testing.assert_array_equal(pooled['Timing'][:, 0], wgd_grid)
                self.assertEqual(pooled['Target_Minor_CN'].item(), minor_cn)
                self.assertEqual(pooled['Model_Minor_CN'].item(), 0 if minor_cn == 2 else minor_cn)

            wgd_fields = ('WGD_Timing', 'WGD_Timing_CI_Low', 'WGD_Timing_CI_High')
            route_table = pd.read_csv(
                output_directory / 'AUTO_WGD_COMPLEX_route_table.tsv',
                sep='\t',
                converters=dict.fromkeys(wgd_fields, float),
            )
            self.assertFalse(route_table.empty)
            self.assertEqual(
                set(route_table['Segment_ID']),
                {'1-1000-1200'},
            )
            self.assertTrue(route_table['WGD_Status'].all())
            diagnostics_path = output_directory / 'AUTO_WGD_COMPLEX_gritic_diagnostics.json'
            diagnostics = json.loads(diagnostics_path.read_text())
            for key in ('WGD_Timing_Prior', 'Gain_Timing_Prior', 'Subclonal_Mass_Prior', 'Subclone_Split_Prior'):
                self.assertEqual(diagnostics['settings'][key.lower()], calling_info[key])
            info = diagnostics['analysis']['route_inference']['1-1000-1200']
            self.assertEqual(set(info['methods']), {'Waste_Free_SMC'})
            self.assertEqual(set(info['methods']['Waste_Free_SMC']), set(route_trees))
            clock_precision = diagnostics['analysis']['wgd_inference']
            self.assertEqual(clock_precision['draws'], len(wgd_grid))
            self.assertEqual(clock_precision['timing_quantities'], ['wgd_time'])
            self.assertFalse(clock_precision['clone_share_precision_assessed'])
            precision = info['precision']
            self.assertEqual(precision['ancestors'], 512)
            self.assertLessEqual(4, precision['populations'])
            self.assertLessEqual(precision['populations'], 16)
            if not precision['met']:
                self.assertEqual(precision['populations'], 16)
            self.assertEqual(set(precision), {'ancestors', 'populations', 'leading_fit_ids', 'odds_se',
                                              'all_pairs_odds_se', 'leading_pair_probability_se',
                                              'max_probability_se', 'timing_se', 'timing_quantities',
                                              'clone_share_precision_assessed', 'met'})
            self.assertFalse(precision['clone_share_precision_assessed'])
            self.assertIsInstance(precision['met'], bool)
            self.assertTrue(set(precision['leading_fit_ids']) <= set(route_trees))
            for field in ('odds_se', 'all_pairs_odds_se', 'leading_pair_probability_se',
                          'max_probability_se', 'timing_se'):
                self.assertTrue(np.isfinite(precision[field]))
            for field in wgd_fields:
                self.assertTrue(route_table[field].eq(calling_info[field]).all())

            gain_table = pd.read_csv(
                output_directory / 'AUTO_WGD_COMPLEX_gain_timing_table.tsv',
                sep='\t',
            )
            self.assertFalse(gain_table.empty)
            self.assertEqual(set(gain_table['Segment']), {'1-1000-1200'})

            archive_path, manifest_path = timingio.get_timing_archive_paths(
                output_directory / 'AUTO_WGD_COMPLEX_timing_dicts',
                '1-1000-1200',
            )
            timing_hierarchy = timingio.load_timing_archive(
                archive_path,
                manifest_path,
            )
            self.assertEqual(set(timing_hierarchy), set(route_table['Route']))
            for route_id, route_timing in timing_hierarchy.items():
                wgd_timing = route_timing['WGD_Timing']
                self.assertEqual(
                    wgd_timing.shape,
                    (gritictimer.ROUTE_CONDITIONAL_SAMPLE_COUNT,),
                )
                self.assertTrue(np.isfinite(wgd_timing).all())
                self.assertTrue(np.isin(wgd_timing, wgd_grid).all())

                # Reconstruct the archived joint draw and verify every edge
                # against the WGD time of that same particle.
                tree = route_trees[route_id]
                self.assertGreater(np.unique(wgd_timing).size, 1)
                if tree.wgd_nodes:
                    constrained += 1
                    gains = dict(zip(route_timing['Timing_Node_ID'].tolist(), route_timing['Timing'].T))
                    self.assertEqual(set(gains), set(tree.timeable_nodes))
                    ends = {node:np.ones_like(wgd_timing) for node in tree.non_phased_node_order}
                    ends.update(gains)
                    ends.update({node:wgd_timing for node in tree.wgd_nodes})
                    for parent, child in tree.main_tree.edges:
                        self.assertTrue(np.all(ends[parent] <= ends[child] + 1e-8))
        self.assertGreater(constrained, 0)


class WGDRunDecisionTest(unittest.TestCase):
    @staticmethod
    def run_sample_with_patches(*, major_cn_mode, wgd_count, wgd_result):
        sample = SimpleNamespace(sample_id='decision-sample', purity=.8, min_mutation_alt_count=3,
                                 min_mutation_coverage=10, min_mutation_count=4)
        patchers = (
            mock.patch.object(
                gritictimer,
                'time_wgd_major_cn_2',
                return_value=wgd_result,
            ),
            mock.patch.object(gritictimer, 'write_wgd_calling_info'),
            mock.patch.object(
                gritictimer,
                'get_timeable_segments',
                return_value={},
            ),
            mock.patch.object(gritictimer, 'process_segments'),
            mock.patch.object(gritictimer.os.path, 'exists', return_value=False),
        )
        active = [patcher.start() for patcher in patchers]
        try:
            with tempfile.TemporaryDirectory() as directory:
                timing_dir = Path(directory) / 'timing'
                timing_dir.mkdir()
                gritictimer._run_sample(
                    sample,
                    Path(directory),
                    timing_dir,
                    0.6,
                    wgd_count,
                    gritictimer.DEFAULT_TIMING_INTERVALS,
                    gritictimer.DEFAULT_UNORDERED_BALANCED_ROUTE_PRIOR,
                    major_cn_mode,
                    priors=Priors(),
                    ess_fraction=0.65,
                    rng=np.random.default_rng(8128),
                )
        finally:
            for patcher in reversed(patchers):
                patcher.stop()
        return active

    def test_automatic_low_overlap_call_falls_back_to_non_wgd(self):
        wgd_distribution = _uniform_posterior(0.2, 0.6)
        with self.assertWarnsRegex(
            UserWarning,
            'overlap proportion is less than 0.6',
        ):
            (
                time_wgd,
                write_call,
                get_segments,
                process_segments,
                _,
            ) = self.run_sample_with_patches(
                major_cn_mode=2,
                wgd_count=None,
                wgd_result=(wgd_distribution, ['excluded'], 0.4, 0.35),
            )

        time_wgd.assert_called_once()
        self.assertEqual(time_wgd.call_args.kwargs['ess_fraction'], 0.65)
        self.assertEqual(process_segments.call_args.kwargs['ess_fraction'], 0.65)
        get_segments.assert_called_once_with(
            mock.ANY,
            wgd_status=False,
            excluded_segment_ids=[],
        )
        process_args = process_segments.call_args.args
        self.assertIsNone(process_args[1])
        self.assertIs(process_args[5], False)
        write_args = write_call.call_args.args
        self.assertEqual(write_args[1:4], (0.4, 0.35, 2))
        self.assertIs(write_args[4], False)

    def test_automatic_mode_one_skips_wgd_timing_and_uses_non_wgd_model(self):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            (
                time_wgd,
                write_call,
                get_segments,
                process_segments,
                _,
            ) = self.run_sample_with_patches(
                major_cn_mode=1,
                wgd_count=None,
                wgd_result=None,
            )

        self.assertEqual(caught, [])
        time_wgd.assert_not_called()
        get_segments.assert_called_once_with(
            mock.ANY,
            wgd_status=False,
            excluded_segment_ids=[],
        )
        process_args = process_segments.call_args.args
        self.assertIsNone(process_args[1])
        self.assertIs(process_args[5], False)
        write_args = write_call.call_args.args
        self.assertTrue(np.isnan(write_args[1]))
        self.assertTrue(np.isnan(write_args[2]))
        self.assertEqual(write_args[3], 1)
        self.assertIs(write_args[4], False)

    def test_accepted_automatic_call_forwards_distribution_and_exclusions(self):
        wgd_distribution = _uniform_posterior(0.2, 0.6)
        with warnings.catch_warnings(record=True) as caught_warnings:
            warnings.simplefilter('always')
            (
                time_wgd,
                write_call,
                get_segments,
                process_segments,
                _,
            ) = self.run_sample_with_patches(
                major_cn_mode=2,
                wgd_count=None,
                wgd_result=(
                    wgd_distribution,
                    ['non-overlapping-segment'],
                    0.8,
                    0.35,
                ),
            )

        self.assertEqual(caught_warnings, [])
        time_wgd.assert_called_once()
        get_segments.assert_called_once_with(
            mock.ANY,
            wgd_status=True,
            excluded_segment_ids=['non-overlapping-segment'],
        )
        process_args = process_segments.call_args.args
        np.testing.assert_allclose(process_args[1], wgd_distribution.draws)
        self.assertIs(process_args[5], True)
        write_args = write_call.call_args.args
        self.assertEqual(write_args[1:4], (0.8, 0.35, 2))
        self.assertIs(write_args[4], True)

    def test_forced_wgd_warns_when_major_copy_number_mode_is_one(self):
        with self.assertWarnsRegex(
            UserWarning,
            'WGD count 1 but major CN mode is 1',
        ):
            (
                time_wgd,
                _,
                _,
                process_segments,
                _,
            ) = self.run_sample_with_patches(
                major_cn_mode=1,
                wgd_count=1,
                wgd_result=(_uniform_posterior(0.2, 0.6), [], 1.0, 0.5),
            )

        time_wgd.assert_called_once()
        self.assertIs(process_segments.call_args.args[5], True)

    def test_forced_non_wgd_warns_when_major_copy_number_mode_is_two(self):
        with self.assertWarnsRegex(
            UserWarning,
            'WGD count 0 but major CN mode is 2',
        ):
            (
                time_wgd,
                _,
                _,
                process_segments,
                _,
            ) = self.run_sample_with_patches(
                major_cn_mode=2,
                wgd_count=0,
                wgd_result=None,
            )

        time_wgd.assert_not_called()
        self.assertIs(process_segments.call_args.args[5], False)


class WGDCandidateOrchestrationTest(unittest.TestCase):
    def test_multi_candidate_pooling_reuses_geometry_and_skips_nonfinite_fit(self):
        segments = [
            _fake_candidate('minor-1-a', minor_cn=1, width=100),
            _fake_candidate('minor-1-nonfinite', minor_cn=1, width=200),
            _fake_candidate('minor-2', minor_cn=2, width=30),
            _fake_candidate('minor-0', minor_cn=0, width=40),
        ]
        sample = SimpleNamespace(
            sample_id='multi',
            subclone_table=None,
            purity=0.75,
        )
        classifiers = []
        constructor_route_trees = []

        def classifier_factory(
            major_cn,
            minor_cn,
            wgd_status,
            wgd_trees_status,
            **kwargs,
        ):
            route_trees = kwargs['route_trees']
            constructor_route_trees.append(route_trees)
            if route_trees is None:
                route_trees = {f'pseudo-{minor_cn}': object()}
            classifier = SimpleNamespace(
                major_cn=major_cn,
                minor_cn=minor_cn,
                routes={
                    route_id: SimpleNamespace(route_tree=route_tree)
                    for route_id, route_tree in route_trees.items()
                },
            )
            classifiers.append(classifier)
            return classifier

        timing_by_id = {
            'minor-1-a': np.full(8, 0.3),
            'minor-1-nonfinite': np.full(8, np.nan),
            'minor-2': np.full(8, 0.3),
            'minor-0': np.full(8, 0.8),
        }

        def candidate_result(segment, classifier, interval_config):
            return (
                _candidate_timing_table(segment),
                timing_by_id[segment.segment_id],
            )

        observed_overlap_inputs = {}

        def maximum_overlap(segment_ci_store, segment_width_store):
            observed_overlap_inputs['ci'] = dict(segment_ci_store)
            observed_overlap_inputs['width'] = dict(segment_width_store)
            return ['minor-1-a', 'minor-2'], 130, 0.3

        combined_distribution = mock.sentinel.pooled_posterior

        with tempfile.TemporaryDirectory() as directory, mock.patch.object(
            gritictimer,
            'get_potential_wgd_segments',
            return_value=segments,
        ), mock.patch.object(
            gritictimer,
            '_get_wgd_timing_model',
            side_effect=lambda segment: (
                0 if segment.minor_cn == 2 else segment.minor_cn,
                f'multiplicity-{segment.segment_id}',
            ),
        ), mock.patch.object(
            gritictimer,
            'RouteClassifier',
            side_effect=classifier_factory,
        ) as route_classifier, mock.patch.object(
            gritictimer,
            'fit_route_classifiers',
        ) as fit_classifiers, mock.patch.object(
            gritictimer,
            '_get_wgd_segment_result',
            side_effect=candidate_result,
        ), mock.patch.object(
            gritictimer.distributiontools,
            'get_ids_with_maximum_overlap',
            side_effect=maximum_overlap,
        ), mock.patch.object(
            gritictimer,
            'get_combined_segment_timing_cn_2',
            return_value=combined_distribution,
        ) as pool_segments:
            result = gritictimer.time_wgd_major_cn_2(
                sample,
                Path(directory),
                Path(directory) / 'timing',
            )
            candidate_output = pd.read_csv(
                Path(directory) / 'multi_gain_timing_table_wgd_segments.tsv',
                sep='\t',
            )

        self.assertIs(result[0], combined_distribution)
        self.assertEqual(result[1], [
            'minor-1-nonfinite',
            'minor-0',
        ])
        self.assertAlmostEqual(result[2], 130 / 170)
        self.assertEqual(result[3], 0.3)

        self.assertEqual(route_classifier.call_count, 4)
        self.assertIsNone(constructor_route_trees[0])
        self.assertIsNone(constructor_route_trees[2])
        self.assertEqual(
            constructor_route_trees[1],
            {
                route_id: route.route_tree
                for route_id, route in classifiers[0].routes.items()
            },
        )
        self.assertEqual(
            constructor_route_trees[3],
            {
                route_id: route.route_tree
                for route_id, route in classifiers[2].routes.items()
            },
        )
        self.assertEqual(fit_classifiers.call_count, 2)
        self.assertEqual(
            [len(call.args[0]) for call in fit_classifiers.call_args_list],
            [2, 2],
        )
        for call in fit_classifiers.call_args_list:
            self.assertIsNone(call.args[1])

        self.assertEqual(
            set(observed_overlap_inputs['ci']),
            {'minor-1-a', 'minor-2', 'minor-0'},
        )
        self.assertEqual(observed_overlap_inputs['width'], {
            'minor-1-a': 100,
            'minor-2': 30,
            'minor-0': 40,
        })
        self.assertEqual(
            pool_segments.call_args.args[0],
            [segments[0], segments[2]],
        )
        self.assertIs(pool_segments.call_args.args[1], sample.subclone_table)
        self.assertEqual(pool_segments.call_args.args[2], sample.purity)

        self.assertEqual(len(candidate_output), 4)
        self.assertEqual(
            candidate_output['Intersecting'].tolist(),
            [True, False, True, False],
        )
        np.testing.assert_allclose(
            candidate_output['Overlap_Proportion'],
            130 / 170,
        )
        np.testing.assert_allclose(candidate_output['Best_Overlap_Timing'], 0.3)

    def test_no_eligible_candidate_has_sample_specific_error(self):
        sample = SimpleNamespace(
            sample_id='no-candidate',
            autosomes=['1'],
            segments=[SimpleNamespace(
                major_cn=2,
                n_mutations=9,
                chromosome='1',
            )],
        )
        with self.assertRaisesRegex(
            ValueError,
            'No eligible segments.*sample no-candidate',
        ):
            gritictimer.time_wgd_major_cn_2(
                sample,
                Path('output'),
                Path('timing'),
            )

    def test_all_nonfinite_candidate_timings_have_explicit_error(self):
        segment = _fake_candidate('nonfinite', minor_cn=1, width=100)
        sample = SimpleNamespace(sample_id='no-finite')
        classifier = SimpleNamespace(
            routes={'route': SimpleNamespace(route_tree=object())},
        )
        with mock.patch.object(
            gritictimer,
            'get_potential_wgd_segments',
            return_value=[segment],
        ), mock.patch.object(
            gritictimer,
            '_get_wgd_timing_model',
            return_value=(1, object()),
        ), mock.patch.object(
            gritictimer,
            'RouteClassifier',
            return_value=classifier,
        ), mock.patch.object(
            gritictimer,
            'fit_route_classifiers',
        ) as fit_classifiers, mock.patch.object(
            gritictimer,
            '_get_wgd_segment_result',
            return_value=(pd.DataFrame(), np.array([np.nan, np.inf])),
        ):
            with self.assertRaisesRegex(
                ValueError,
                'No eligible.*finite WGD timing interval.*sample no-finite',
            ):
                gritictimer.time_wgd_major_cn_2(
                    sample,
                    Path('output'),
                    Path('timing'),
                )
        fit_classifiers.assert_called_once()


class CombinedWGDSegmentTest(unittest.TestCase):
    @staticmethod
    def segment(
        segment_id,
        minor_cn,
        width,
        *,
        min_mutation_alt_count=3,
        min_mutation_coverage=10,
    ):
        return SimpleNamespace(
            segment_id=segment_id,
            major_cn=2,
            minor_cn=minor_cn,
            width=width,
            min_mutation_alt_count=min_mutation_alt_count,
            min_mutation_coverage=min_mutation_coverage,
            mutation_table=pd.DataFrame({
                'Mutation_ID': [f'{segment_id}-mutation'],
                'Major_CN': [2],
                'Minor_CN': [minor_cn],
            }),
        )

    def test_pooling_groups_real_minor_cn_and_sums_segment_widths(self):
        segments = [
            self.segment('minor-1-a', 1, 100),
            self.segment('minor-0', 0, 30),
            self.segment('minor-1-b', 1, 40),
        ]
        first, second = mock.sentinel.minor_zero_problem, mock.sentinel.minor_one_problem
        with (
            mock.patch.object(gritictimer, '_build_pooled_wgd_class',
                              side_effect=[(mock.Mock(), first), (mock.Mock(), second)]) as time_combined,
            mock.patch.object(gritictimer, 'fit_pooled_wgd', side_effect=RuntimeError('reached joint fit')) as fit,
            self.assertRaisesRegex(RuntimeError, 'reached joint fit'),
        ):
            gritictimer.get_combined_segment_timing_cn_2(segments, None, 0.8, Path('timing'))
        self.assertEqual(fit.call_args.args[0], [first, second])
        self.assertEqual(time_combined.call_count, 2)
        minor_zero_call, minor_one_call = time_combined.call_args_list
        self.assertEqual(minor_zero_call.args[0], 0)
        self.assertEqual(minor_zero_call.args[2], 30)
        self.assertEqual(
            minor_zero_call.args[1]['Mutation_ID'].tolist(),
            ['minor-0-mutation'],
        )
        self.assertEqual(minor_one_call.args[0], 1)
        self.assertEqual(minor_one_call.args[2], 140)
        self.assertEqual(
            minor_one_call.args[1]['Mutation_ID'].tolist(),
            ['minor-1-a-mutation', 'minor-1-b-mutation'],
        )
        for call in time_combined.call_args_list:
            self.assertEqual(call.args[5:7], (3, 10))

    def test_pooling_rejects_inconsistent_segment_preprocessing_metadata(self):
        cases = (
            (
                {'min_mutation_alt_count': 4},
                'one minimum mutation alternate-read count',
            ),
            (
                {'min_mutation_coverage': 11},
                'one minimum depth',
            ),
        )
        for changed_metadata, message in cases:
            with self.subTest(changed_metadata=changed_metadata):
                segments = [
                    self.segment('first', 1, 100),
                    self.segment('second', 1, 100, **changed_metadata),
                ]
                with self.assertRaisesRegex(ValueError, message):
                    gritictimer.get_combined_segment_timing_cn_2(
                        segments,
                        subclone_table=None,
                        sample_purity=0.8,
                        timing_dict_dir=Path('timing'),
                    )


class ProcessSegmentsBatchingTest(unittest.TestCase):
    def test_empty_copy_number_state_only_initializes_output_tables(self):
        with tempfile.TemporaryDirectory() as directory, mock.patch.object(
            gritictimer, 'RouteClassifier',
        ) as route_classifier, mock.patch.object(
            gritictimer, 'fit_route_classifiers',
        ) as fit_classifiers, mock.patch.object(
            gritictimer, '_write_segment_results',
        ) as write_results:
            output = Path(directory)
            paths = {
                output / 'sample_route_table.tsv': gritictimer.ROUTE_TABLE_COLUMNS,
                output / 'sample_gain_timing_table.tsv': gritictimer.GAIN_TIMING_TABLE_COLUMNS,
                output / 'sample_gritic_precision.tsv': gritictimer.precisionio.GRITIC_PRECISION_COLUMNS,
            }
            for path in paths:
                path.write_text('stale rows\n')
            gritictimer.process_segments(
                {(3, 1): []}, np.array([0.4, 0.6]), output, Path('timing'),
                'sample', True, {'WGD_Timing': 0.5},
            )
            for path, columns in paths.items():
                self.assertEqual(path.read_text(), '\t'.join(columns) + '\n')
        route_classifier.assert_not_called()
        fit_classifiers.assert_not_called()
        write_results.assert_not_called()

    def test_second_same_cn_classifier_reuses_routes_across_real_batches(self):
        segments = [
            SimpleNamespace(
                segment_id=f'segment-{index}',
                multiplicity_probabilities=f'multiplicity-{index}',
                subclone_table=None,
            )
            for index in range(3)
        ]
        classifiers = []

        def classifier_factory(
            major_cn,
            minor_cn,
            wgd_status,
            wgd_trees_status,
            **kwargs,
        ):
            route_trees = kwargs.get('route_trees')
            if route_trees is None:
                route_trees = {'route': object()}
            classifier = SimpleNamespace(
                routes={
                    route_id: SimpleNamespace(route_tree=route_tree)
                    for route_id, route_tree in route_trees.items()
                },
            )
            classifiers.append(classifier)
            return classifier

        with tempfile.TemporaryDirectory() as directory, mock.patch.object(
            gritictimer,
            'RouteClassifier',
            side_effect=classifier_factory,
        ) as route_classifier, mock.patch.object(
            gritictimer,
            'estimate_classifier_output_bytes',
            return_value=100,
        ), mock.patch.object(
            gritictimer,
            'SHARED_FIT_OUTPUT_MEMORY_BUDGET',
            100,
        ), mock.patch.object(
            gritictimer,
            'fit_route_classifiers',
        ) as fit_classifiers, mock.patch.object(
            gritictimer,
            '_write_segment_results',
        ) as write_results, mock.patch.object(gritictimer, 'progress') as progress:
            priors = Priors(gain_timing_prior='jeffreys', subclone_split_prior='jeffreys')
            gritictimer.process_segments(
                {(np.int64(5), np.int64(4)): segments},
                np.array([0.4, 0.6]),
                Path(directory),
                Path('timing'),
                'sample',
                True,
                {'WGD_Timing': 0.5},
                priors=priors,
            )

        self.assertIn('Copy-number state (5, 4), up to 1', progress.detail.call_args_list[0].args[0])
        phase_detail = progress.phase.return_value.detail
        phase_detail.assert_any_call('Copy-number state (5, 4)')
        phase_detail.assert_any_call('Fitting copy-number state (5, 4), segments 1–1 of 3')

        # Each batch uses the same three open handles. All close at the end of the run.
        route_output, timing_output, precision_output = write_results.call_args.args[-3:]
        for call in write_results.call_args_list:
            self.assertIs(call.args[-3], route_output)
            self.assertIs(call.args[-2], timing_output)
            self.assertIs(call.args[-1], precision_output)
        self.assertTrue(route_output.closed)
        self.assertTrue(timing_output.closed)
        self.assertTrue(precision_output.closed)
        self.assertEqual(route_classifier.call_count, 3)
        for call in route_classifier.call_args_list:
            self.assertEqual(call.kwargs['priors'], priors)
        shared_route_trees = {
            route_id: route.route_tree
            for route_id, route in classifiers[0].routes.items()
        }
        self.assertNotIn('route_trees', route_classifier.call_args_list[0].kwargs)
        for call in route_classifier.call_args_list[1:]:
            self.assertEqual(call.kwargs['route_trees'], shared_route_trees)
        self.assertEqual(fit_classifiers.call_count, 3)
        for index, call in enumerate(fit_classifiers.call_args_list):
            jobs, wgd_distribution = call.args
            self.assertEqual(len(jobs), 1)
            self.assertIs(jobs[0][0], classifiers[index])
            self.assertEqual(jobs[0][1], f'multiplicity-{index}')
            np.testing.assert_array_equal(wgd_distribution, [0.4, 0.6])
        self.assertEqual(
            [call.args[0].segment_id for call in write_results.call_args_list],
            ['segment-0', 'segment-1', 'segment-2'],
        )


if __name__ == '__main__':
    unittest.main()
