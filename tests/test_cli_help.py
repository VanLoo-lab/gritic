import io
import unittest
from contextlib import redirect_stderr, redirect_stdout
from importlib.metadata import version

from gritic import cli


class CliHelpTest(unittest.TestCase):
    EXPECTED_GROUPS = (
        (
            'Required run arguments',
            (
                '--mutation-table',
                '--copy-number-table',
                '--purity',
                '--sample-id',
                '--sample-dir',
            ),
        ),
        (
            'Output handling',
            ('--details', '--no-diagnostics', '--overwrite'),
        ),
        (
            'Genome and input handling',
            (
                '--autosome-count',
                '--sample-sex',
                '--drop-unmatched-chromosomes',
                '--drop-unmatched-snvs',
                '--drop-unrecognized-phasing',
                '--keep-adjacent-segments',
                '--max-merge-gap',
            ),
        ),
        (
            'Mutation filtering and detection correction',
            (
                '--min-mutation-count',
                '--min-mutation-alt-count',
                '--min-mutation-coverage',
                '--min-nrpcc',
            ),
        ),
        (
            'Subclone handling',
            (
                '--subclone-table',
            ),
        ),
        (
            'Inference model and WGD calling',
            (
                '--wgd-count',
                '--random-seed',
                '--ess-fraction',
                '--wgd-overlap-interval-width',
                '--wgd-overlap-interval-method',
                '--gain-timing-prior',
                '--wgd-timing-prior',
                '--subclonal-mass-prior',
                '--subclone-split-prior',
                '--unordered-balanced-route-prior',
            ),
        ),
        (
            'Reported timing intervals',
            (
                '--route-gain-interval-width',
                '--route-gain-interval-method',
                '--wgd-timing-interval-width',
                '--wgd-timing-interval-method',
                '--posterior-summary-interval-width',
                '--posterior-summary-interval-method',
            ),
        ),
    )

    def test_custom_argument_groups_and_options_have_canonical_order(self):
        parser = cli.build_parser()
        custom_groups = parser._action_groups[2:]
        actual_groups = tuple(
            (
                group.title,
                tuple(
                    action.option_strings[0]
                    for action in group._group_actions
                ),
            )
            for group in custom_groups
        )

        self.assertEqual(actual_groups, self.EXPECTED_GROUPS)

    def test_general_options_are_help_and_version(self):
        parser = cli.build_parser()
        general_options = tuple(
            tuple(action.option_strings)
            for action in parser._optionals._group_actions
        )

        self.assertEqual(general_options, (('-h', '--help'), ('--version',)))

    def test_version_prints_installed_version_without_inputs(self):
        with (
            redirect_stdout(io.StringIO()) as stdout,
            redirect_stderr(io.StringIO()) as stderr,
            self.assertRaises(SystemExit) as result,
        ):
            cli.main(['--version'])
        self.assertEqual(result.exception.code, 0)
        self.assertEqual(stdout.getvalue(), f"gritic {version('gritic')}\n")
        self.assertEqual(stderr.getvalue(), '')

if __name__ == '__main__':
    unittest.main()
