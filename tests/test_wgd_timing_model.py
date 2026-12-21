import unittest

import numpy as np
import pandas as pd

from gritic import gritictimer, sampletools


class WgdTimingModelTest(unittest.TestCase):
    @staticmethod
    def make_segment(minor_cn, phasing):
        row_count = len(phasing)
        mutation_table = pd.DataFrame({
            'Segment_ID': ['segment'] * row_count,
            'Chromosome': ['1'] * row_count,
            'Segment_Start': [0] * row_count,
            'Segment_End': [100] * row_count,
            'Major_CN': [2] * row_count,
            'Minor_CN': [minor_cn] * row_count,
            'Tumor_Ref_Count': np.arange(20, 20 + row_count),
            'Tumor_Alt_Count': np.arange(4, 4 + row_count),
            'Phasing': phasing,
        })
        return sampletools.Segment(
            mutation_table,
            None,
            purity=0.8,
            sex='XX',
        )

    def test_balanced_segment_uses_every_phase_group_once(self):
        segment = self.make_segment(2, [np.nan, 'major', 'minor'])
        source_store = segment.multiplicity_probabilities
        source_phasing = segment.mutation_table['Phasing'].copy()

        pseudo_minor_cn, wgd_store = gritictimer._get_wgd_timing_model(
            segment
        )

        self.assertEqual(pseudo_minor_cn, 0)
        self.assertIsNot(wgd_store, source_store)
        self.assertEqual(wgd_store.major_cn, 2)
        self.assertEqual(wgd_store.minor_cn, 0)
        self.assertEqual(wgd_store.n_mutations, 3)
        self.assertTrue(wgd_store.use_non_phased)
        self.assertFalse(wgd_store.use_major)
        self.assertFalse(wgd_store.use_minor)
        np.testing.assert_allclose(
            wgd_store.non_phased.probabilities,
            source_store.combined.probabilities,
        )
        np.testing.assert_allclose(
            wgd_store.combined.probabilities,
            source_store.combined.probabilities,
        )
        np.testing.assert_allclose(
            wgd_store.non_phased.tails,
            source_store.combined.tails,
        )

        self.assertEqual(source_store.major_cn, 2)
        self.assertEqual(source_store.minor_cn, 2)
        self.assertTrue(source_store.use_non_phased)
        self.assertTrue(source_store.use_major)
        self.assertTrue(source_store.use_minor)
        pd.testing.assert_series_equal(
            segment.mutation_table['Phasing'],
            source_phasing,
        )

    def test_minor_phased_row_is_evaluated_without_broadcasting(self):
        segment = self.make_segment(2, [np.nan, 'major', 'minor'])
        _, wgd_store = gritictimer._get_wgd_timing_model(segment)
        full_states = np.array([[0.6, 0.4, 0.6, 0.4]])

        likelihood = wgd_store.evaluate_likelihood_array(full_states)

        phase = wgd_store.non_phased
        w = full_states[0, :2]
        expected = (np.log(phase.probabilities @ w) @ phase.weights
                    - np.log(phase.tails @ w) @ phase.depth_weights)
        np.testing.assert_allclose(likelihood, [expected])
        self.assertTrue(np.isfinite(likelihood).all())

    def test_balanced_compiled_likelihood_uses_c_contiguous_arrays(self):
        segment = self.make_segment(
            2,
            [np.nan, 'major', 'minor'] * 4,
        )
        _, wgd_store = gritictimer._get_wgd_timing_model(segment)

        self.assertTrue(wgd_store.non_phased.probabilities.flags.c_contiguous)
        self.assertTrue(wgd_store.combined.probabilities.flags.c_contiguous)
        self.assertTrue(
            wgd_store.non_phased.tails.flags.c_contiguous
        )

        full_states = np.tile([0.6, 0.4, 0.6, 0.4], (32, 1))
        likelihood = wgd_store.evaluate_likelihood_array(full_states)

        self.assertEqual(likelihood.shape, (32,))
        self.assertTrue(np.isfinite(likelihood).all())

    def test_non_balanced_segment_reuses_original_model(self):
        segment = self.make_segment(1, [np.nan, 'major', 'minor'])
        source_store = segment.multiplicity_probabilities

        pseudo_minor_cn, wgd_store = gritictimer._get_wgd_timing_model(
            segment
        )

        self.assertEqual(pseudo_minor_cn, 1)
        self.assertIs(wgd_store, source_store)
        self.assertEqual(source_store.major_cn, 2)
        self.assertEqual(source_store.minor_cn, 1)
        self.assertTrue(source_store.use_non_phased)
        self.assertTrue(source_store.use_major)
        self.assertTrue(source_store.use_minor)
        likelihood = wgd_store.evaluate_likelihood_array(
            np.array([[0.6, 0.4, 0.6, 0.4, 1.0]])
        )
        self.assertTrue(np.isfinite(likelihood).all())


if __name__ == '__main__':
    unittest.main()
