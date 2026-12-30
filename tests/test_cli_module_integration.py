import os
import gzip
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import pandas as pd



class CliModuleIntegrationTest(unittest.TestCase):
    @staticmethod
    def write_input_tables(directory):
        copy_number_path = directory / 'copy-number.tsv'
        mutation_path = directory / 'mutations.tsv'
        pd.DataFrame({
            'Chromosome': ['1', '1'],
            'Segment_Start': [0, 1_000],
            'Segment_End': [1_000, 1_200],
            'Major_CN': [1, 2],
            'Minor_CN': [1, 1],
        }).to_csv(copy_number_path, sep='\t', index=False)
        pd.DataFrame({
            'Chromosome': ['1'] * 24,
            'Position': (
                list(range(10, 22)) + list(range(1_010, 1_022))
            ),
            'Tumor_Ref_Count': [20] * 24,
            'Tumor_Alt_Count': [5] * 24,
        }).to_csv(mutation_path, sep='\t', index=False)
        return copy_number_path, mutation_path

    def test_overwrite_preserves_active_input_and_previous_report(self):
        from gritic import cli
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            cn, mutations = self.write_input_tables(root)
            raw = mutations.rename(root / 'S_mutation_table.tsv')
            original = raw.read_bytes()
            report = root / 'S_gritic_diagnostics.json'
            report.write_text('previous')
            status = cli.main(['--purity', '0.8', '--sample-id', 'S', '--sample-dir', str(root),
                               '--wgd-count', '0', '--overwrite', '--copy-number-table', str(cn),
                               '--mutation-table', str(raw)])
            self.assertEqual(status, 1)
            self.assertEqual(raw.read_bytes(), original)
            self.assertEqual(report.read_text(), 'previous')
            self.assertFalse((root / 'S_timing_dicts').exists())

    def test_each_input_table_can_arrive_on_a_pipe(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            cn, mutations = self.write_input_tables(root)
            subclones = root / 'subclones.tsv'
            subclones.write_text('Cluster\tSubclone_CCF\nNULL\t0.5\n')
            paths = {'--copy-number-table': cn, '--mutation-table': mutations, '--subclone-table': subclones}
            expected = None
            for streamed in (None, *paths):
                with self.subTest(streamed=streamed):
                    dest = root / (streamed or 'files')
                    flags = ['--purity', '0.8', '--sample-id', 'S', '--sample-dir', str(dest),
                             '--wgd-count', '0', '--random-seed', '17', '--keep-adjacent-segments']
                    if streamed == '--mutation-table':
                        flags.append('--details')
                    for flag, path in paths.items():
                        flags.extend((flag, '-' if flag == streamed else str(path)))
                    payload = paths[streamed].read_bytes() if streamed else b''
                    if streamed == '--mutation-table':
                        payload = gzip.compress(payload)
                    run = subprocess.run([sys.executable, '-m', 'gritic.cli', *flags], input=payload,
                                         capture_output=True, timeout=120)
                    self.assertEqual(run.returncode, 0, run.stderr.decode())
                    self.assertEqual(run.stdout.decode().splitlines(), [f'GRITIC wrote results for S to {dest}'])
                    progress = run.stderr.decode()
                    self.assertIn('[gritic] Timing copy-number segments for S', progress)
                    self.assertIn('[gritic] Finalizing timing outputs for S', progress)
                    self.assertEqual('[gritic] Preparing segment ' in progress, '--details' in flags)
                    products = [(dest / f'S_{name}.tsv').read_bytes() for name in
                                ('mutation_table', 'gain_timing_table', 'subclone_table')]
                    if expected is None:
                        expected = products
                    self.assertEqual(products, expected)

    def test_python_module_guard_runs_real_argv_to_data_only_outputs(self):
        project_root = Path(__file__).resolve().parents[1]
        with tempfile.TemporaryDirectory() as temporary_directory:
            temporary_path = Path(temporary_directory)
            copy_number_path, mutation_path = self.write_input_tables(
                temporary_path
            )
            sample_dir = temporary_path / 'output' / 'chosen-sample-directory'
            environment = os.environ.copy()
            environment.update({
                'PYTHONHASHSEED': '0',
            })

            result = subprocess.run(
                [
                    sys.executable,
                    '-m',
                    'gritic.cli',
                    '--mutation-table',
                    str(mutation_path),
                    '--copy-number-table',
                    str(copy_number_path),
                    '--purity',
                    '0.8',
                    '--sample-id',
                    'CLI_DATA',
                    '--sample-dir',
                    str(sample_dir),
                    '--sample-sex',
                    'XX',
                    '--wgd-count',
                    '0',
                    '--random-seed',
                    '20260828',
                    '--ess-fraction',
                    '0.625',
                    '--keep-adjacent-segments',
                ],
                cwd=project_root,
                env=environment,
                capture_output=True,
                text=True,
                check=False,
                timeout=180,
            )

            self.assertEqual(
                result.returncode,
                0,
                f'stdout:\n{result.stdout}\nstderr:\n{result.stderr}',
            )
            sample_output = sample_dir
            self.assertFalse((sample_dir / 'CLI_DATA').exists())
            route_path = sample_output / 'CLI_DATA_route_table.tsv'
            gain_path = sample_output / 'CLI_DATA_gain_timing_table.tsv'
            self.assertTrue(route_path.is_file())
            self.assertTrue(gain_path.is_file())
            diagnostics = json.loads(
                (sample_output / 'CLI_DATA_gritic_diagnostics.json').read_text()
            )
            self.assertEqual(diagnostics['inputs']['paths'], {
                'mutation_table': str(mutation_path.resolve()),
                'copy_number_table': str(copy_number_path.resolve()),
            })
            self.assertFalse(
                diagnostics['settings']['sample_preprocessing']['merge_cn']
            )
            self.assertEqual(diagnostics['settings']['ess_fraction'], 0.625)

            route_table = pd.read_csv(route_path, sep='\t')
            gain_table = pd.read_csv(gain_path, sep='\t')
            self.assertEqual(
                set(route_table['Segment_ID']),
                {'1-0-1000', '1-1000-1200'},
            )
            self.assertEqual(set(gain_table['Segment']), {'1-1000-1200'})

            topology_path = sample_output / 'CLI_DATA_route_tree_table.tsv'
            self.assertFalse(topology_path.exists())
            self.assertFalse(any(
                path.suffix.lower() in {'.png', '.pdf', '.svg', '.gif'}
                for path in sample_output.rglob('*')
            ))


if __name__ == '__main__':
    unittest.main()
