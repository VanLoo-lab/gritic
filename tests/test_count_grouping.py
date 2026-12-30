import unittest

import numpy as np
import pandas as pd
from scipy.stats import binom

from gritic import sampletools


def make_repeated_segment_table():
    count_phase_rows = [
        (16, 4, np.nan),
        (16, 4, np.nan),
        (16, 4, 'major'),
        (10, 10, 'major'),
        (10, 10, 'minor'),
        (10, 10, 'minor'),
        (8, 12, np.nan),
        (8, 12, np.nan),
        (8, 12, np.nan),
    ]
    return pd.DataFrame({
        'Mutation_ID': [f'mutation-{index}' for index in range(9)],
        'Segment_ID': ['segment-a'] * 9,
        'Chromosome': ['1'] * 9,
        'Segment_Start': [100] * 9,
        'Segment_End': [300] * 9,
        'Major_CN': [2] * 9,
        'Minor_CN': [1] * 9,
        'Tumor_Ref_Count': [row[0] for row in count_phase_rows],
        'Tumor_Alt_Count': [row[1] for row in count_phase_rows],
        'Phasing': [row[2] for row in count_phase_rows],
    })


def make_two_segment_frequency_table():
    rows = []
    mutation_index = 0
    segment_specs = (
        ('segment-a', 99, 1),
        ('segment-b', 1, 99),
    )
    for segment_id, low_vaf_count, high_vaf_count in segment_specs:
        for ref_count, alt_count, n_mutations in (
            (90, 10, low_vaf_count),
            (5, 15, high_vaf_count),
        ):
            for _ in range(n_mutations):
                rows.append({
                    'Mutation_ID': f'mutation-{mutation_index}',
                    'Segment_ID': segment_id,
                    'Chromosome': '1',
                    'Segment_Start': 100 if segment_id == 'segment-a' else 300,
                    'Segment_End': 300 if segment_id == 'segment-a' else 500,
                    'Major_CN': 2,
                    'Minor_CN': 1,
                    'Tumor_Ref_Count': ref_count,
                    'Tumor_Alt_Count': alt_count,
                    'Phasing': np.nan,
                })
                mutation_index += 1
    return pd.DataFrame(rows)


def build_group_bundle(mutation_table, sex=None):
    (
        grouped_mutations,
        count_groups,
        phase_groups,
        segment_groups,
    ) = sampletools.build_sample_group_tables(mutation_table)
    likelihood_contexts, segment_contexts = (
        sampletools.build_likelihood_context_tables(
            grouped_mutations,
            sex,
        )
    )
    count_likelihoods, detection = sampletools.build_count_group_likelihood_table(
        count_groups,
        phase_groups,
        segment_groups,
        likelihood_contexts,
        segment_contexts,
        purity=0.8,
        subclone_table=None,
        min_alt=sampletools.DEFAULT_MIN_MUTATION_ALT_COUNT,
    )
    return grouped_mutations, {
        'detection': detection,
        'count_group_table': count_groups,
        'phase_group_table': phase_groups,
        'segment_group_table': segment_groups,
        'likelihood_context_table': likelihood_contexts,
        'segment_context_table': segment_contexts,
        'count_group_likelihood_table': count_likelihoods,
    }


class SegmentCountGroupingTest(unittest.TestCase):
    def make_segment(self, mutation_table):
        return sampletools.Segment(
            mutation_table,
            None,
            purity=0.8,
            sex=None,
            _validated=True,
        )

    def test_group_tables_and_mutation_map_are_exact_and_dense(self):
        segment = self.make_segment(make_repeated_segment_table())

        self.assertEqual(len(segment.count_group_table), 3)
        self.assertEqual(len(segment.phase_group_table), 5)
        np.testing.assert_array_equal(
            segment.count_group_table['Count_Group_ID'],
            np.arange(3),
        )
        np.testing.assert_array_equal(
            segment.phase_group_table['Phase_Group_ID'],
            np.arange(5),
        )
        self.assertEqual(
            int(segment.count_group_table['N_Mutations'].sum()),
            len(segment.mutation_table),
        )
        self.assertEqual(
            int(segment.phase_group_table['N_Mutations'].sum()),
            len(segment.mutation_table),
        )

        mapped = segment.mutation_table.merge(
            segment.phase_group_table,
            on=['Segment_ID', 'Phase_Group_ID'],
            how='left',
            validate='many_to_one',
            suffixes=('_Mutation', '_Group'),
        ).merge(
            segment.count_group_table,
            on=['Segment_ID', 'Count_Group_ID'],
            how='left',
            validate='many_to_one',
            suffixes=('_Mutation', '_Group'),
        )
        mapped_phasing = mapped['Phasing_Mutation'].astype(
            'string'
        ).fillna('non_phased')
        np.testing.assert_array_equal(mapped_phasing, mapped['Phasing_Group'])
        np.testing.assert_array_equal(
            mapped['Tumor_Ref_Count_Mutation'],
            mapped['Tumor_Ref_Count_Group'],
        )
        np.testing.assert_array_equal(
            mapped['Tumor_Alt_Count_Mutation'],
            mapped['Tumor_Alt_Count_Group'],
        )

        observed_phase_counts = segment.mutation_table.groupby(
            'Phase_Group_ID'
        ).size()
        expected_phase_counts = segment.phase_group_table.set_index(
            'Phase_Group_ID'
        )['N_Mutations']
        pd.testing.assert_series_equal(
            observed_phase_counts.sort_index(),
            expected_phase_counts.sort_index(),
            check_names=False,
        )

    def test_group_ids_and_likelihoods_do_not_depend_on_input_order(self):
        mutation_table = make_repeated_segment_table()
        first = self.make_segment(mutation_table)
        second = self.make_segment(
            mutation_table.sample(frac=1.0, random_state=932).reset_index(
                drop=True
            )
        )

        pd.testing.assert_frame_equal(
            first.count_group_table,
            second.count_group_table,
        )
        pd.testing.assert_frame_equal(
            first.phase_group_table,
            second.phase_group_table,
        )
        first_map = first.mutation_table.set_index('Mutation_ID')[
            'Phase_Group_ID'
        ].sort_index()
        second_map = second.mutation_table.set_index('Mutation_ID')[
            'Phase_Group_ID'
        ].sort_index()
        pd.testing.assert_series_equal(first_map, second_map)

    def test_grouped_likelihood_matches_expanded_reads(self):
        table = make_repeated_segment_table()
        segment = self.make_segment(table)
        combined = segment.multiplicity_probabilities.combined
        mix = np.array([[.2, .8], [.7, .3]])
        raw = binom.pmf(table.Tumor_Alt_Count.to_numpy()[:, None], 20, [2/7, 4/7])
        normalized = raw / raw.sum(axis=1, keepdims=True)
        expected = np.log(normalized @ mix.T).sum(axis=0)
        expected -= len(table) * np.log(mix @ binom.sf(3, 20, [2/7, 4/7]))
        np.testing.assert_allclose(combined.log_likelihood(mix), expected)


class SampleWideCountGroupingTest(unittest.TestCase):
    def test_shared_context_and_count_has_one_likelihood_row(self):
        mutation_table = make_two_segment_frequency_table()
        grouped_mutations, tables = build_group_bundle(mutation_table)

        self.assertEqual(len(tables['count_group_table']), 2)
        self.assertEqual(len(tables['likelihood_context_table']), 1)
        self.assertEqual(len(tables['count_group_likelihood_table']), 2)
        self.assertEqual(len(tables['segment_group_table']), 4)

        segments = []
        for _, segment_rows in grouped_mutations.groupby('Segment_ID'):
            segments.append(sampletools.Segment(
                segment_rows,
                None,
                purity=0.8,
                sex=None,
                _validated=True,
                _sample_group_tables=tables,
            ))

        first, second = segments
        a = first.multiplicity_probabilities.combined
        b = second.multiplicity_probabilities.combined
        np.testing.assert_array_equal(a.tails, b.tails)
        np.testing.assert_array_equal(a.depth_weights, [1, 99])
        np.testing.assert_array_equal(b.depth_weights, [99, 1])
        probability_columns = ['Log_Prob_Mult_1', 'Log_Prob_Mult_2']
        pd.testing.assert_frame_equal(
            first.count_group_table[
                ['Count_Group_ID'] + probability_columns
            ].reset_index(drop=True),
            second.count_group_table[
                ['Count_Group_ID'] + probability_columns
            ].reset_index(drop=True),
        )

    def test_sex_chromosome_normal_copy_number_controls_context_reuse(self):
        mutation_table = pd.DataFrame({
            'Segment_ID': ['autosome', 'x-segment'],
            'Chromosome': ['1', 'X'],
            'Major_CN': [2, 2],
            'Minor_CN': [1, 1],
        })

        female_contexts, female_segments = (
            sampletools.build_likelihood_context_tables(
                mutation_table,
                sex='XX',
            )
        )
        self.assertEqual(len(female_contexts), 1)
        self.assertEqual(
            female_segments['Likelihood_Context_ID'].nunique(),
            1,
        )
        self.assertEqual(female_contexts.loc[0, 'Normal_Total_CN'], 2)

        male_contexts, male_segments = (
            sampletools.build_likelihood_context_tables(
                mutation_table,
                sex='XY',
            )
        )
        self.assertEqual(len(male_contexts), 2)
        self.assertEqual(
            male_segments['Likelihood_Context_ID'].nunique(),
            2,
        )
        self.assertEqual(
            set(male_contexts['Normal_Total_CN']),
            {1, 2},
        )

    def test_global_ids_and_context_ids_are_input_order_invariant(self):
        mutation_table = make_two_segment_frequency_table()
        first_mutations, first = build_group_bundle(mutation_table)
        second_mutations, second = build_group_bundle(
            mutation_table.sample(frac=1.0, random_state=175).reset_index(
                drop=True
            )
        )

        for table_name in (
            'count_group_table',
            'phase_group_table',
            'segment_group_table',
            'likelihood_context_table',
            'segment_context_table',
            'count_group_likelihood_table',
        ):
            with self.subTest(table=table_name):
                pd.testing.assert_frame_equal(
                    first[table_name],
                    second[table_name],
                )

        first_map = first_mutations.set_index('Mutation_ID')[
            'Phase_Group_ID'
        ].sort_index()
        second_map = second_mutations.set_index('Mutation_ID')[
            'Phase_Group_ID'
        ].sort_index()
        pd.testing.assert_series_equal(first_map, second_map)

    def test_regrouping_ignores_stale_group_id_columns_and_defines_tolerance_in_kernel_module(self):
        import subprocess
        import sys
        from gritic import route_smc_numba

        mutation_table = make_two_segment_frequency_table()
        first_mutations, first = build_group_bundle(mutation_table)
        stale = mutation_table.copy()
        stale['Count_Group_ID'] = 999
        stale['Phase_Group_ID'] = 888
        re_mutations, rebuilt = build_group_bundle(stale)
        pd.testing.assert_frame_equal(re_mutations, first_mutations)
        pd.testing.assert_frame_equal(rebuilt['count_group_table'], first['count_group_table'])
        pd.testing.assert_frame_equal(rebuilt['phase_group_table'], first['phase_group_table'])

        self.assertEqual(
            route_smc_numba.MULT_NEGATIVE_TOLERANCE,
            sampletools.MULT_NEGATIVE_TOLERANCE,
        )
        for first_mod, second_mod in (
            ('gritic.route_smc_numba', 'gritic.sampletools'),
            ('gritic.sampletools', 'gritic.route_smc_numba'),
        ):
            out = subprocess.check_output(
                [
                    sys.executable,
                    '-c',
                    f'import {first_mod} as a, {second_mod} as b; print(a.MULT_NEGATIVE_TOLERANCE, b.MULT_NEGATIVE_TOLERANCE)',
                ],
                text=True,
            ).strip()
            self.assertEqual(out, '1e-12 1e-12')


if __name__ == '__main__':
    unittest.main()
