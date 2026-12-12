import contextlib
import inspect
import io
import unittest

import numpy as np

from gritic import cli, gritictimer


class SubcloneFractionPriorTest(unittest.TestCase):
    @staticmethod
    def required_cli_arguments():
        return [
            '--mutation-table',
            'mutations.tsv',
            '--copy-number-table',
            'copy_number.tsv',
            '--purity',
            '0.8',
            '--sample-id',
            'TEST',
            '--sample-dir',
            'output',
        ]

    def test_modes_and_default_use_new_names(self):
        self.assertEqual(
            gritictimer.SUBCLONE_FRACTION_PRIOR_MODES,
            ('adjusted', 'supplied'),
        )
        self.assertEqual(
            gritictimer.DEFAULT_SUBCLONE_FRACTION_PRIOR,
            'adjusted',
        )

        args = cli.build_parser().parse_args(self.required_cli_arguments())
        self.assertEqual(args.subclone_fraction_prior, 'adjusted')

        args = cli.build_parser().parse_args([
            *self.required_cli_arguments(),
            '--subclone-fraction-prior',
            'supplied',
        ])
        self.assertEqual(args.subclone_fraction_prior, 'supplied')

    def test_old_cli_interface_is_rejected(self):
        parser = cli.build_parser()
        for arguments in (
            ['--subclone-prior', 'corrected'],
            ['--subclone-fraction-prior', 'corrected'],
            ['--subclone-fraction-prior', 'uncorrected'],
        ):
            with self.subTest(arguments=arguments):
                with contextlib.redirect_stderr(io.StringIO()):
                    with self.assertRaises(SystemExit):
                        parser.parse_args([
                            *self.required_cli_arguments(),
                            *arguments,
                        ])

    def test_validator_rejects_invalid_modes(self):
        for mode in gritictimer.SUBCLONE_FRACTION_PRIOR_MODES:
            self.assertEqual(
                gritictimer.validate_subclone_fraction_prior(mode),
                mode,
            )
        for invalid_mode in ('invalid-mode', ''):
            with self.subTest(invalid_mode=invalid_mode):
                with self.assertRaisesRegex(
                    ValueError,
                    'subclone_fraction_prior must be one of: '
                    'adjusted, supplied',
                ):
                    gritictimer.validate_subclone_fraction_prior(invalid_mode)

    def test_supplied_prior_uses_input_fractions_directly(self):
        clone_fractions = np.array([0.7, 0.2, 0.1])
        alpha = gritictimer.get_clone_share_prior_alpha(
            clone_fractions,
            subclone_fraction_prior='supplied',
        )
        np.testing.assert_allclose(alpha, 1.0 + clone_fractions)

    def test_adjusted_prior_inverse_weights_by_detection_probability(self):
        clone_fractions = np.array([0.7, 0.2, 0.1])
        detection_probabilities = np.array([1.0, 0.5, 0.25])
        expected_fractions = clone_fractions / detection_probabilities
        expected_fractions /= expected_fractions.sum()

        alpha = gritictimer.get_clone_share_prior_alpha(
            clone_fractions,
            detection_probabilities,
            subclone_fraction_prior='adjusted',
        )
        np.testing.assert_allclose(alpha, 1.0 + expected_fractions)

    def test_programmatic_interface_uses_new_keyword(self):
        parameters = inspect.signature(
            gritictimer.process_sample
        ).parameters
        self.assertIn('subclone_fraction_prior', parameters)
        self.assertNotIn('subclone_prior', parameters)
        with self.assertRaisesRegex(TypeError, 'unexpected keyword argument'):
            gritictimer.process_sample(
                None,
                'output',
                subclone_prior='corrected',
            )

if __name__ == '__main__':
    unittest.main()
