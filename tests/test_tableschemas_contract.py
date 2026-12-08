import unittest

from gritic import tableschemas


class TableSchemaContractTest(unittest.TestCase):
    def test_key_columns_are_ordered_prefixes_of_their_tables(self):
        self.assertEqual(
            tableschemas.ROUTE_KEY_COLUMNS,
            ['Sample_ID', 'Segment_ID', 'Route'],
        )
        self.assertEqual(
            tableschemas.SEGMENT_KEY_COLUMNS,
            ['Sample_ID', 'Segment_ID'],
        )
        self.assertEqual(
            tableschemas.ROUTE_TABLE_COLUMNS[:3],
            tableschemas.ROUTE_KEY_COLUMNS,
        )
        self.assertEqual(
            tableschemas.GAIN_TIMING_KEY_COLUMNS,
            ['Sample', 'Segment', 'Route', 'Node'],
        )
        self.assertEqual(
            tableschemas.GAIN_TIMING_TABLE_COLUMNS[:4],
            tableschemas.GAIN_TIMING_KEY_COLUMNS,
        )
        self.assertEqual(
            tableschemas.SEGMENT_METADATA_COLUMNS[:2],
            tableschemas.SEGMENT_KEY_COLUMNS,
        )

    def test_segment_metadata_is_shared_verbatim_by_every_segment_level_output(self):
        metadata = tableschemas.SEGMENT_METADATA_COLUMNS
        for name in (
            'GAIN_DRAW_COLUMNS',
            'ROUTE_DRAW_COLUMNS',
            'SUMMARY_COLUMNS',
        ):
            with self.subTest(schema=name):
                schema = getattr(tableschemas, name)
                self.assertEqual(schema[:len(metadata)], metadata)

        route_table = tableschemas.ROUTE_TABLE_COLUMNS
        self.assertEqual(route_table[:3], tableschemas.ROUTE_KEY_COLUMNS)
        self.assertEqual(
            route_table[3],
            tableschemas.TIMING_REPRESENTATION_COLUMN,
        )
        self.assertEqual(route_table[4:12], metadata[2:-1])
        self.assertEqual(route_table[-4], 'WGD_Status')

    def test_specialized_schema_tails_have_stable_semantic_order(self):
        self.assertEqual(tableschemas.COUNT_GROUP_TABLE_COLUMNS, [
            'Sample_ID',
            'Count_Group_ID',
            'Tumor_Ref_Count',
            'Tumor_Alt_Count',
        ])
        self.assertEqual(tableschemas.PHASE_GROUP_TABLE_COLUMNS, [
            'Sample_ID',
            'Phase_Group_ID',
            'Count_Group_ID',
            'Phasing',
        ])
        self.assertEqual(tableschemas.LIKELIHOOD_CONTEXT_TABLE_COLUMNS, [
            'Sample_ID',
            'Likelihood_Context_ID',
            'Major_CN',
            'Minor_CN',
            'Normal_Total_CN',
        ])
        self.assertEqual(tableschemas.SEGMENT_CONTEXT_TABLE_COLUMNS, [
            'Sample_ID',
            'Segment_ID',
            'Likelihood_Context_ID',
        ])
        self.assertEqual(
            tableschemas.COUNT_GROUP_LIKELIHOOD_BASE_COLUMNS,
            [
                'Sample_ID',
                'Likelihood_Context_ID',
                'Count_Group_ID',
            ],
        )
        self.assertEqual(tableschemas.SEGMENT_GROUP_TABLE_COLUMNS, [
            'Sample_ID',
            'Segment_ID',
            'Phase_Group_ID',
            'N_Mutations',
        ])
        self.assertEqual(tableschemas.GAIN_TIMING_TABLE_COLUMNS, [
            'Sample',
            'Segment',
            'Route',
            'Node',
            'Inference_Route',
            'Node_Phasing',
            'Timing',
            'Timing_Mean',
            'Timing_Std',
            'Timing_CI_Low',
            'Timing_CI_High',
            'Interval_SE',
        ])
        self.assertEqual(
            tableschemas.NODE_PHASING_LABELS,
            ('Major', 'Minor'),
        )
        self.assertEqual(tableschemas.SUMMARY_VALUE_COLUMNS, [
            'Gain_Index',
            'Proportion',
            'Timing_Median',
            'Timing_Mean',
            'Timing_Std',
            'Timing_Low_CI',
            'Timing_High_CI',
            'Pre_WGD_Probability',
            'Post_WGD_Probability',
            'WGD_Timing_Median',
            'WGD_Timing_Mean',
            'WGD_Timing_Std',
            'WGD_Timing_Low_CI',
            'WGD_Timing_High_CI',
        ])
        self.assertEqual(
            tableschemas.SUMMARY_COLUMNS,
            tableschemas.SEGMENT_METADATA_COLUMNS
            + tableschemas.SUMMARY_VALUE_COLUMNS,
        )

    def test_draw_schemas_distinguish_route_and_gain_specific_fields(self):
        metadata_length = len(tableschemas.SEGMENT_METADATA_COLUMNS)
        self.assertEqual(tableschemas.ROUTE_DRAW_COLUMNS[metadata_length:], [
            'Posterior_Sample_Index',
            'Route',
            'WGD_Timing',
            'WGD_Rank',
        ])
        self.assertEqual(tableschemas.GAIN_DRAW_COLUMNS[metadata_length:], [
            'Posterior_Sample_Index',
            'Route',
            'Node',
            'Node_Phasing',
            'Gain_Timing',
            'Gain_Rank',
            'WGD_Timing',
            'WGD_Rank',
            'Gain_Index',
        ])

    def test_every_concrete_schema_has_unique_column_names(self):
        for name in (
            'COUNT_GROUP_TABLE_COLUMNS',
            'PHASE_GROUP_TABLE_COLUMNS',
            'LIKELIHOOD_CONTEXT_TABLE_COLUMNS',
            'SEGMENT_CONTEXT_TABLE_COLUMNS',
            'COUNT_GROUP_LIKELIHOOD_BASE_COLUMNS',
            'SEGMENT_GROUP_TABLE_COLUMNS',
            'SEGMENT_METADATA_COLUMNS',
            'ROUTE_TABLE_COLUMNS',
            'GAIN_TIMING_TABLE_COLUMNS',
            'GAIN_DRAW_COLUMNS',
            'ROUTE_DRAW_COLUMNS',
            'SUMMARY_COLUMNS',
        ):
            with self.subTest(schema=name):
                schema = getattr(tableschemas, name)
                self.assertEqual(
                    len(schema),
                    len(set(schema)),
                    f'{name} contains duplicate columns',
                )


if __name__ == '__main__':
    unittest.main()
