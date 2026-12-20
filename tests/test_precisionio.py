"""Tests for GRITIC's self-describing per-gain precision table writer and reader."""

import gzip
import math
from pathlib import Path
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest

import pandas as pd

from gritic import precisionio, tableschemas


def _fake_route(short_id, nodes, phasing, gain_se, *, mirror_source=None, populations=4, ancestors=512):
    return SimpleNamespace(
        short_id=short_id,
        unphased_mirror_source=mirror_source,
        route_tree=SimpleNamespace(
            timeable_nodes=list(nodes),
            node_attributes={node: {'Phasing': phase} for node, phase in zip(nodes, phasing, strict=True)},
        ),
        gain_interval_se=dict(zip(nodes, gain_se, strict=True)),
        smc_precision={'populations': populations, 'ancestors': ancestors},
    )


class GriticPrecisionIOTest(unittest.TestCase):
    def test_precisionio_import_does_not_load_numba(self):
        output = subprocess.check_output(
            [sys.executable, '-c',
             'import sys, gritic.precisionio; '
             'print([m for m in ("numba", "gritic.route_smc_numba") if m in sys.modules])'],
            text=True,
        ).strip()
        self.assertEqual(output, '[]')

    def test_higher_probability_masses_handles_ties_and_zero_gain_routes(self):
        masses = precisionio.higher_probability_masses({
            'wgd_only': 0.96,
            'gain_a': 0.02,
            'gain_b': 0.02,
        })
        self.assertAlmostEqual(masses['wgd_only'], 0.0)
        self.assertAlmostEqual(masses['gain_a'], 0.96)
        self.assertAlmostEqual(masses['gain_b'], 0.96)

        tied = precisionio.higher_probability_masses({'a': 0.9, 'b': 0.05, 'c': 0.05})
        self.assertAlmostEqual(tied['a'], 0.0)
        self.assertAlmostEqual(tied['b'], 0.9)
        self.assertAlmostEqual(tied['c'], 0.9)

    def test_rows_skip_unphased_mirrors_and_round_trip(self):
        primary = _fake_route('fitted', [0, 3], ['Major', 'Minor'], [0.004, 0.012], populations=8)
        mirror = _fake_route('mirrored', [0, 3], ['Major', 'Minor'], [0.012, 0.004], mirror_source=primary, populations=8)
        no_gain = _fake_route('wgd_only', [], [], [])
        route_table = pd.DataFrame({
            'Route': ['wgd_only', 'fitted', 'mirrored'],
            'Probability': [0.8, 0.1, 0.1],
            'Penalized_Probability': [0.2, 0.4, 0.4],
        })
        rows = precisionio.gritic_precision_rows(
            sample_id='S1',
            segment_id='chr1-0-100',
            segment_route_table=route_table,
            output_routes=[(no_gain, 0.8), (primary, 0.1), (mirror, 0.1)],
            interval_se_target=0.008,
        )
        self.assertEqual(len(rows), 2)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / f'S1{precisionio.GRITIC_PRECISION_SUFFIX}'
            precisionio.write_gritic_precision_table(path, rows)
            loaded = precisionio.read_gritic_precision_table(path)
            self.assertEqual(len(loaded), 2)
            self.assertEqual([r.route for r in loaded], ['fitted', 'fitted'])
            self.assertEqual([r.node for r in loaded], [0, 3])
            self.assertEqual([r.status for r in loaded], ['met', 'unmet'])
            self.assertEqual([r.populations for r in loaded], [8, 8])
            self.assertEqual([r.draws for r in loaded], [4096, 4096])
            for row in loaded:
                self.assertAlmostEqual(row.route_probability, 0.1)
                self.assertAlmostEqual(row.penalized_route_probability, 0.4)
                self.assertAlmostEqual(row.route_higher_probability_mass, 0.8)
                self.assertAlmostEqual(row.penalized_route_higher_probability_mass, 0.0)
                self.assertEqual(row.interval_se_target, 0.008)

            gz_path = path.with_name(path.name + '.gz')
            gz_path.write_bytes(gzip.compress(path.read_bytes()))
            self.assertEqual(precisionio.read_gritic_precision_table(gz_path), loaded)

            empty = Path(directory) / f'EMPTY{precisionio.GRITIC_PRECISION_SUFFIX}'
            precisionio.write_gritic_precision_table(empty, ())
            self.assertEqual(precisionio.read_gritic_precision_table(empty, sample_id='EMPTY'), [])

    def test_interval_se_and_status_round_trip_at_the_precision_target(self):
        target = precisionio.TIMING_TARGET
        errors = [math.nextafter(target, 0.), target, math.nextafter(target, 1.)]
        route = _fake_route('r1', [0, 1, 2], ['Major'] * 3, errors)
        rows = precisionio.gritic_precision_rows(
            sample_id='S1',
            segment_id='seg1',
            segment_route_table=pd.DataFrame({'Route': ['r1'], 'Probability': [1.0], 'Penalized_Probability': [1.0]}),
            output_routes=[(route, 1.0)],
        )
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / f'S1{precisionio.GRITIC_PRECISION_SUFFIX}'
            precisionio.write_gritic_precision_table(path, rows)
            loaded = precisionio.read_gritic_precision_table(path)
        self.assertEqual([r.interval_se for r in loaded], errors)
        self.assertEqual([r.status for r in loaded], ['met', 'met', 'unmet'])

    def test_nonfinite_se_and_validation_errors(self):
        route = _fake_route('r1', [0, 1], ['Major', 'Minor'], [float('nan'), float('inf')])
        route_table = pd.DataFrame({'Route': ['r1'], 'Probability': [1.0], 'Penalized_Probability': [1.0]})
        rows = precisionio.gritic_precision_rows(
            sample_id='S1',
            segment_id='seg1',
            segment_route_table=route_table,
            output_routes=[(route, 1.0)],
        )
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / f'S1{precisionio.GRITIC_PRECISION_SUFFIX}'
            precisionio.write_gritic_precision_table(path, rows)
            loaded = precisionio.read_gritic_precision_table(path)
            self.assertTrue(math.isnan(loaded[0].interval_se))
            self.assertTrue(math.isinf(loaded[1].interval_se))
            self.assertEqual([r.status for r in loaded], ['undefined', 'undefined'])

            # Mismatched filename sample ID fails.
            wrong = Path(directory) / f'S2{precisionio.GRITIC_PRECISION_SUFFIX}'
            wrong.write_bytes(path.read_bytes())
            with self.assertRaisesRegex(ValueError, 'Sample_ID differs'):
                precisionio.read_gritic_precision_table(wrong)

            # Corrupt status fails.
            bad = Path(directory) / f'S1_bad{precisionio.GRITIC_PRECISION_SUFFIX}'
            bad.write_text(path.read_text().replace('\tundefined\t', '\tmet\t', 1))
            with self.assertRaisesRegex(ValueError, 'Invalid GRITIC precision status'):
                precisionio.read_gritic_precision_table(bad, sample_id='S1')

    def test_schema_constants_match_tableschemas(self):
        self.assertEqual(precisionio.GRITIC_PRECISION_COLUMNS, tableschemas.GRITIC_PRECISION_COLUMNS)
        self.assertEqual(precisionio.GRITIC_PRECISION_SUFFIX, '_gritic_precision.tsv')
        self.assertEqual(precisionio.GRITIC_PRECISION_METHOD, 'delete_one_population_jackknife')
        self.assertEqual(precisionio.GRITIC_PRECISION_STATUSES, ('met', 'unmet', 'undefined'))


if __name__ == '__main__':
    unittest.main()
