import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

import pandas as pd

from gritic import gritictimer
from gritic.tableschemas import GAIN_TIMING_TABLE_COLUMNS


class GainTimingNodeDtypeTest(unittest.TestCase):
    def test_empty_timing_table_does_not_promote_written_nodes_to_float(self):
        classifier = gritictimer.RouteClassifier.__new__(
            gritictimer.RouteClassifier
        )
        classifier._get_output_routes = mock.Mock(
            return_value=[
                (
                    SimpleNamespace(
                        short_id='route-without-gains',
                        route_tree=SimpleNamespace(timeable_nodes=[]),
                    ),
                    1.0,
                )
            ]
        )
        empty_timing_table = classifier.get_timing_table()
        empty_timing_table['Segment'] = 'segment-without-gains'
        empty_timing_table['Sample'] = '001'

        timing_table = pd.DataFrame(
            {
                'Sample': ['001', '001'],
                'Segment': ['0002', '0002'],
                'Route': ['NA', 'NULL'],
                'Node': [0, 2],
                'Inference_Route': ['NA', 'NULL'],
                'Node_Phasing': ['Major', 'Major'],
                'Timing': [0.1, 0.9],
                'Timing_Mean': [0.1, 0.9],
                'Timing_Std': [0.05, 0.05],
                'Timing_CI_Low': [0.0, 0.8],
                'Timing_CI_High': [0.2, 1.0],
                'Interval_SE': [0.003, 0.006],
            }
        )

        with tempfile.TemporaryDirectory() as directory:
            table_path = Path(directory) / 'gain_timing_table.tsv'
            with gritictimer._open_segment_table(table_path, GAIN_TIMING_TABLE_COLUMNS) as output:
                gritictimer.write_gain_timing_table(timing_table, output, header=False)
                gritictimer.write_gain_timing_table(empty_timing_table, output, header=False)

            written_table = pd.read_csv(
                table_path,
                sep='\t',
                dtype={'Sample': str, 'Segment': str},
                keep_default_na=False,
            )
            node_column = [
                line.split('\t')[3]
                for line in table_path.read_text().splitlines()[1:]
            ]

        self.assertEqual(node_column, ['0', '2'])
        self.assertEqual(written_table.columns.tolist(), GAIN_TIMING_TABLE_COLUMNS)
        self.assertEqual(written_table['Sample'].tolist(), ['001', '001'])
        self.assertEqual(written_table['Segment'].tolist(), ['0002', '0002'])
        self.assertEqual(written_table['Route'].tolist(), ['NA', 'NULL'])
        self.assertTrue(pd.api.types.is_integer_dtype(written_table['Node']))
        self.assertEqual(written_table['Node'].tolist(), [0, 2])


if __name__ == '__main__':
    unittest.main()
