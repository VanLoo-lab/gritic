import types
import unittest
import warnings
from unittest import mock

import numpy as np
import pandas as pd
from scipy.special import logsumexp
from scipy.stats import binom

from gritic import dataloader, sampletools


def make_segment_mutation_table(
    *,
    segment_id='segment-a',
    chromosome='1',
    phasing=(np.nan, 'major', 'minor'),
):
    row_count = len(phasing)
    return pd.DataFrame({
        'Segment_ID': [segment_id] * row_count,
        'Chromosome': [chromosome] * row_count,
        'Segment_Start': [10] * row_count,
        'Segment_End': [110] * row_count,
        'Major_CN': [2] * row_count,
        'Minor_CN': [1] * row_count,
        'Tumor_Ref_Count': [15, 10, 5][:row_count],
        'Tumor_Alt_Count': [5, 10, 15][:row_count],
        'Phasing': list(phasing),
    })


class PurityValidationTest(unittest.TestCase):
    def test_sample_and_segment_reject_numeric_strings(self):
        with self.assertRaisesRegex(ValueError, 'purity must be a finite number'):
            sampletools.Sample(
                None, None, None, sample_id='TEST', purity='0.8',
            )
        with self.assertRaisesRegex(ValueError, 'purity must be a finite number'):
            sampletools.Segment(
                make_segment_mutation_table(), None, purity='0.8', sex=None,
            )


class NormalCopyNumberTest(unittest.TestCase):
    def test_normal_copy_number_delegates_to_dataloader(self):
        with mock.patch.object(
            sampletools.dataloader,
            'get_normal_total_copy_number',
            return_value=1,
        ) as copy_number_mock:
            self.assertEqual(
                sampletools.get_normal_total_copy_number('X', 'XY'),
                1,
            )
        copy_number_mock.assert_called_once_with('X', 'XY')


class MajorCopyNumberModeTest(unittest.TestCase):
    def test_mode_is_weighted_by_genomic_width_and_input_is_not_mutated(self):
        copy_number_table = pd.DataFrame({
            'Chromosome': ['1', '2', '2'],
            'Segment_Start': [0, 0, 40],
            'Segment_End': [60, 40, 75],
            'Major_CN': [2, 3, 3],
            'Minor_CN': [1, 1, 1],
        })
        original = copy_number_table.copy(deep=True)

        mode = sampletools.get_major_cn_mode_from_cn_table(copy_number_table)

        self.assertEqual(mode, 3)
        pd.testing.assert_frame_equal(copy_number_table, original)
        self.assertNotIn('Segment_Width', copy_number_table.columns)

    def test_sample_mode_ignores_sex_chromosomes_and_chr_prefix(self):
        sample = types.SimpleNamespace(
            cn_table=pd.DataFrame({
                'Chromosome': ['chr1', 'X'],
                'Segment_Start': [0, 0],
                'Segment_End': [10, 10_000],
                'Major_CN': [2, 8],
                'Minor_CN': [1, 1],
            }),
            autosomes=['1', '2'],
        )

        self.assertEqual(sampletools.get_major_cn_mode(sample), 2)

    def test_sample_mode_requires_at_least_one_configured_autosome(self):
        sample = types.SimpleNamespace(
            cn_table=pd.DataFrame({
                'Chromosome': ['X'],
                'Segment_Start': [0],
                'Segment_End': [100],
                'Major_CN': [2],
                'Minor_CN': [1],
            }),
            autosomes=['1', '2'],
        )

        with self.assertRaisesRegex(ValueError, 'no segments.*autosomes'):
            sampletools.get_major_cn_mode(sample)


class PhaseDataTest(unittest.TestCase):
    def test_phase_frequency_and_width_must_agree(self):
        for tails, counts in [([[0.]], [2]), ([[0., 0.]], [1]), ([[0., 0.]], [-1])]:
            with self.subTest(tails=tails, counts=counts), self.assertRaises(ValueError):
                sampletools.PhaseData(np.log([[.8, .2]]), [2], tails, counts)

    def test_standalone_segment_enforces_read_filters(self):
        rows = make_segment_mutation_table()
        for ref, alt in [(17, 2), (6, 3)]:
            rows.loc[0, ['Tumor_Ref_Count', 'Tumor_Alt_Count']] = [ref, alt]
            with self.assertRaisesRegex(ValueError, 'threshold'):
                sampletools.Segment(rows, None, purity=.8, sex=None)


class SegmentDeterministicBehaviorTest(unittest.TestCase):
    def test_direct_segment_canonicalizes_phase_before_fitting(self):
        rows = make_segment_mutation_table().iloc[[0, 1, 2, 1]].reset_index(drop=True)

        def store(phasing, minor=1):
            segment = sampletools.Segment(
                rows.assign(Phasing=phasing, Minor_CN=minor), None, purity=.8, sex=None,
            )
            return segment.multiplicity_probabilities

        observed = store([None, 'Major', 'minor ', 'Major'], minor='1')
        canonical = store([None, 'major', 'minor', 'major'])
        self.assertEqual([phase.weights.sum() for phase, _ in observed.blocks], [1, 2, 1])
        states = np.array([[.4, .6, .3, .7, 1.]])
        np.testing.assert_array_equal(
            observed.evaluate_likelihood_array(states),
            canonical.evaluate_likelihood_array(states),
        )
        unphased = store(None)
        self.assertIs(unphased.non_phased, unphased.combined)
        self.assertEqual(unphased.n_mutations, 4)
        for minor in (0, '0'):
            with self.assertRaisesRegex(ValueError, 'Minor_CN > 0'):
                store('MINOR', minor=minor)
        with self.assertRaisesRegex(ValueError, 'unrecognized'):
            store('unknown')

    def test_minor_phased_likelihood_matches_direct_binomial_reference(self):
        mixtures = np.array([[0.9, 0.1], [0.1, 0.9]])
        states = np.zeros((2, 8))  # 3 unphased, 3 major, 2 minor states
        states[:, -2:] = mixtures
        for depth, alts in (
            (250, [40, 40, 40, 150]),
            (250, [150] * 4),
            (25_000, [15_000] * 4),
        ):
            with self.subTest(depth=depth, alts=alts):
                rows = make_segment_mutation_table().iloc[
                    [0] * len(alts)
                ].reset_index(drop=True)
                rows['Major_CN'], rows['Minor_CN'] = 3, 2
                rows['Tumor_Alt_Count'] = alts
                rows['Tumor_Ref_Count'] = depth - np.array(alts)
                rows['Phasing'] = 'minor'
                segment = sampletools.Segment(
                    rows, None, purity=1., sex=None, min_mutation_alt_count=0,
                )
                observed = segment.multiplicity_probabilities.evaluate_likelihood_array(states)
                log_pmf = binom.logpmf(np.array(alts)[:, None], depth, [0.2, 0.4])
                row_normalizers = logsumexp(log_pmf, axis=1)
                expected = [
                    np.sum(logsumexp(log_pmf + np.log(mixture), axis=1) - row_normalizers)
                    for mixture in mixtures
                ]
                np.testing.assert_allclose(observed, expected, atol=1e-10)

    def test_observation_with_zero_support_reports_phase_counts_and_segment(self):
        rows = make_segment_mutation_table(phasing=('major',))
        rows['Major_CN'], rows['Minor_CN'] = 1, 0
        with self.assertRaisesRegex(
            ValueError,
            'segment-a, phase major, Tumor_Ref_Count=15, Tumor_Alt_Count=5: .*zero likelihood',
        ):
            sampletools.Segment(rows, None, purity=1., sex=None)

    def test_segment_metadata_clone_state_and_phase_arrays(self):
        segment = sampletools.Segment(
            make_segment_mutation_table(),
            None,
            purity=0.8,
            sex=None,
            min_mutation_alt_count=0,
            _validated=True,
        )

        self.assertEqual(str(segment), 'segment-a- 2+1 - 3 Mutations')
        self.assertEqual(segment.n_mutations, 3)
        self.assertEqual(segment.width, 100)
        self.assertEqual(segment.get_n_subclones(), 0)

        probability_columns = ['Log_Prob_Mult_1', 'Log_Prob_Mult_2']
        np.testing.assert_allclose(
            np.exp(segment.count_group_table[probability_columns]).sum(axis=1),
            1.0,
        )
        store = segment.multiplicity_probabilities
        self.assertEqual(store.non_phased.probabilities.shape, (1, 2))
        self.assertEqual(store.major.probabilities.shape, (1, 2))
        self.assertEqual(store.minor.probabilities.shape, (1, 1))
        self.assertEqual(store.combined.probabilities.shape, (3, 2))
        np.testing.assert_array_equal(
            store.combined.tails,
            [[1.0, 1.0]],
        )
        np.testing.assert_array_equal(store.combined.weights, [1, 1, 1])

    def test_subclones_extend_names_multiplicities_and_vafs(self):
        subclones = pd.DataFrame({
            'Cluster': ['c1', 'c2'],
            'Subclone_CCF': [0.6, 0.25],
        })
        segment = sampletools.Segment(
            make_segment_mutation_table(),
            subclones,
            purity=0.8,
            sex=None,
            min_mutation_alt_count=0,
            _validated=True,
        )

        self.assertEqual(segment.n_subclones, 2)
        probability_columns = [
            'Log_Prob_Mult_1',
            'Log_Prob_Mult_2',
            'Log_Prob_Subclone_0',
            'Log_Prob_Subclone_1',
        ]
        vafs = np.array([1., 2., .6, .25]) * 2 / 7
        alt = segment.count_group_table['Tumor_Alt_Count'].to_numpy()
        expected = binom.pmf(alt[:, None], 20, vafs)
        np.testing.assert_allclose(
            np.exp(segment.count_group_table[probability_columns]),
            expected / expected.sum(axis=1, keepdims=True),
        )

    def test_probability_and_detection_tail_match_closed_form_values(self):
        segment = sampletools.Segment(
            make_segment_mutation_table(),
            None,
            purity=0.8,
            sex=None,
            min_mutation_alt_count=3,
            _validated=True,
        )
        # total CN=3, normal CN=2, purity=.8 gives one-copy VAF 2/7.
        multiplicity_vafs = np.array([2.0 / 7.0, 4.0 / 7.0])
        expected_corrections = binom.sf(2, 20, multiplicity_vafs)
        np.testing.assert_allclose(
            segment.multiplicity_probabilities.combined.tails[0],
            expected_corrections,
        )

        first_log_probabilities = binom.logpmf(5, 20, multiplicity_vafs)
        expected_first_probabilities = np.exp(
            first_log_probabilities - first_log_probabilities.max()
        )
        expected_first_probabilities /= expected_first_probabilities.sum()
        first_group = segment.count_group_table.loc[
            segment.count_group_table['Tumor_Alt_Count'].eq(5)
            & segment.count_group_table['Tumor_Ref_Count'].eq(15)
        ].iloc[0]
        np.testing.assert_allclose(
            first_group[['Log_Prob_Mult_1', 'Log_Prob_Mult_2']].to_numpy(
                dtype=float
            ),
            np.log(expected_first_probabilities),
        )

    def test_unique_segment_attribute_rejects_mixed_values(self):
        segment = sampletools.Segment.__new__(sampletools.Segment)
        segment.mutation_table = pd.DataFrame({'Major_CN': [2, 3]})

        with self.assertRaisesRegex(ValueError, 'Major_CN is not unique'):
            segment.get_unique_attribute_from_table('Major_CN')

    def test_sex_is_required_for_sex_chromosome_segment(self):
        with self.assertRaisesRegex(ValueError, 'sex must be specified'):
            sampletools.Segment(
                make_segment_mutation_table(chromosome='X'),
                None,
                purity=0.8,
                sex=None,
                _validated=True,
            )


class SampleTableHelperTest(unittest.TestCase):
    def test_filter_mutation_table_applies_both_read_thresholds(self):
        mutations = pd.DataFrame({
            'Tumor_Alt_Count': [2, 3, 3, 8],
            'Tumor_Ref_Count': [20, 6, 7, 12],
            'Mutation_ID': ['low-alt', 'low-depth', 'keep-a', 'keep-b'],
        })

        filtered = dataloader.filter_mutation_table(mutations)

        self.assertEqual(filtered['Mutation_ID'].tolist(), ['keep-a', 'keep-b'])
        self.assertEqual(filtered['Total_Count'].tolist(), [10, 20])

    def test_filter_mutation_table_reports_when_no_rows_remain(self):
        mutations = pd.DataFrame({
            'Tumor_Alt_Count': [1, 2],
            'Tumor_Ref_Count': [20, 20],
        })

        with self.assertRaisesRegex(ValueError, 'No mutations remain'):
            dataloader.filter_mutation_table(mutations)

    def test_high_alt_count_input_emits_diagnostic_warning(self):
        mutations = pd.DataFrame({
            'Tumor_Alt_Count': [11, 12],
            'Tumor_Ref_Count': [9, 8],
        })

        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            dataloader.filter_mutation_table(mutations)

        self.assertEqual(len(caught), 1)
        self.assertIn('no mutations with less than 10 alt reads', str(caught[0].message))

    def test_chromosome_sort_uses_configured_biological_order(self):
        sample = sampletools.Sample.__new__(sampletools.Sample)
        sample.chromosome_order = ['1', '2', 'X', 'Y']
        table = pd.DataFrame({
            'Chromosome': ['X', '2', '1', '1'],
            'Segment_Start': [5, 20, 30, 10],
            'value': ['x', 'two', 'one-late', 'one-early'],
        })

        sorted_table = sample.sort_table_by_chromosome(table)

        self.assertEqual(
            sorted_table['value'].tolist(),
            ['one-early', 'one-late', 'two', 'x'],
        )
