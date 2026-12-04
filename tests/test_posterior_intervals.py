import dataclasses
from fractions import Fraction
import unittest

import numpy as np

from gritic import distributiontools


class ClonalTimingQuantileTest(unittest.TestCase):
    def test_rejects_invalid_distributions_before_inverting(self):
        for edges, masses, scale in (
            ([0, .2, .6, 1], [2, 0, 2], None),
            ([0, .5, 1], [-1, 2], None), ([0, .5, 1], [np.nan, 1], None),
            ([0, 1], [np.inf], None), ([0, 1], [0], None),
            ([0, .5, 1], [1], None), ([0, 1], [[1]], 1),
            ([0, 1], [.5], 1), ([0, 1], [2], 1), ([0, 1], [-1], 1),
            ([0, 1, .5], [.5, .5], None), ([0, 0, 1], [0, 1], None),
            ([np.nan, 1], [1], None), ([0, 1.01], [1], None),
        ):
            with self.subTest(edges=edges, masses=masses, scale=scale), self.assertRaises(ValueError):
                distributiontools.clonal_timing_quantiles(edges, masses, .5, mass_scale=scale)

    def test_accepts_roundoff_without_rescaling_positive_pieces(self):
        edges = [0, .25, .75, 1 + 5e-13]
        for masses, scale in (([.5, 0., .5 + 5e-13], None), ([10**12, 0, 10**12 + 1], 2 * 10**12)):
            with self.subTest(scale=scale):
                actual = distributiontools.clonal_timing_quantiles(edges, masses, [.5, 1.], mass_scale=scale)
                np.testing.assert_array_equal(actual, [.25, 1.])

    def test_small_positive_pieces_accumulate_through_the_median(self):
        edges = np.arange(19) / 18
        masses = [.5 - 2.**-53, *([2.**-56] * 16), .5 - 2.**-53]
        self.assertEqual(distributiontools.clonal_timing_quantiles(edges, masses, .5), .5)

    def test_quantile_side_and_endpoints_use_the_positive_support(self):
        edges = [0, .125, .25, .5, .75, .875, 1.]
        masses = [0, .5, 0, .5, 2.**-100, 0]
        for side, boundary in [('left', .25), ('right', .5)]:
            with self.subTest(side=side):
                actual = distributiontools.clonal_timing_quantiles(edges, masses, [0, .5, 1], side=side)
                np.testing.assert_array_equal(actual, [.125, boundary, .875])

    def test_exact_query_either_side_of_a_gap_can_round_to_the_same_float(self):
        half = Fraction(1, 2)
        delta = Fraction(1, 2**60)
        actual = distributiontools.clonal_timing_quantiles(
            [0., .25, .75, 1.], [.5, 0., .5], [half - delta, half + delta],
        )
        np.testing.assert_array_equal(actual, [.25, .75])

    def test_integer_mass_units_preserve_underflowing_tails_and_gap_sides(self):
        scale = 1 << 1100
        edges = [0., .0625, .125, .25, .375, .5, .625, .75, .875, 1.]
        masses = [0, 1, 0, scale // 2 - 1, 0, scale // 2 - 1, 0, 1, 0]
        tail = Fraction(1, 2 * scale)
        for side, boundary in [('left', .375), ('right', .5)]:
            with self.subTest(side=side):
                actual = distributiontools.clonal_timing_quantiles(
                    edges, masses, [0, tail, .5, 1 - tail, 1],
                    side=side, mass_scale=scale,
                )
                np.testing.assert_array_equal(actual, [.0625, .09375, boundary, .8125, .875])

    def test_numpy_integer_mass_units_can_accumulate_beyond_the_dtype(self):
        actual = distributiontools.clonal_timing_quantiles(
            [0., .25, 1.], np.array([2**62, 2**62], dtype=np.int64),
            .75, mass_scale=2**63,
        )
        self.assertEqual(actual, .625)

    def test_interpolation_rounds_only_the_reported_coordinate(self):
        # The exact midpoint of these binary64 breakpoints rounds upward.
        expected = float((Fraction(.01) + Fraction(.05)) / 2)
        actual = distributiontools.clonal_timing_quantiles([.01, .05], [1.], .5)
        self.assertEqual(actual, expected)


class IntervalWidthValidationTest(unittest.TestCase):
    def test_valid_widths_are_returned_as_builtin_floats(self):
        for width in (1, 0.5, np.float64(0.125)):
            with self.subTest(width=width):
                validated = distributiontools.IntervalSpec(width).width
                self.assertIs(type(validated), float)
                self.assertEqual(validated, float(width))

    def test_invalid_widths_are_rejected(self):
        invalid_widths = (
            0,
            -0.1,
            1.00001,
            True,
            False,
            np.bool_(True),
            np.nan,
            np.inf,
            -np.inf,
            '0.9',
            None,
        )
        for width in invalid_widths:
            with self.subTest(width=width):
                with self.assertRaisesRegex(ValueError, 'interval width'):
                    distributiontools.IntervalSpec(width).width


class IntervalConfigurationTest(unittest.TestCase):
    def test_interval_spec_defaults_to_equal_tailed_and_is_frozen(self):
        spec = distributiontools.IntervalSpec(1)

        self.assertEqual(spec.width, 1.0)
        self.assertEqual(spec.method, distributiontools.EQUAL_TAILED)
        with self.assertRaises(dataclasses.FrozenInstanceError):
            spec.width = 0.5

    def test_interval_spec_rejects_unknown_method(self):
        with self.assertRaisesRegex(ValueError, 'interval method'):
            distributiontools.IntervalSpec(0.9, 'central-ish')

    def test_timing_config_has_documented_independent_defaults(self):
        config = distributiontools.TimingIntervalConfig()

        self.assertEqual(config.route_gain, distributiontools.IntervalSpec(0.95))
        self.assertEqual(config.wgd_overlap, distributiontools.IntervalSpec(0.9))
        self.assertEqual(config.sample_wgd, distributiontools.IntervalSpec(0.9))
        self.assertEqual(
            config.posterior_summary,
            distributiontools.IntervalSpec(0.95),
        )
        self.assertIsNot(config.route_gain, config.posterior_summary)

    def test_each_timing_config_field_requires_an_interval_spec(self):
        valid = distributiontools.IntervalSpec(0.8)
        field_names = (
            'route_gain',
            'wgd_overlap',
            'sample_wgd',
            'posterior_summary',
        )
        for field_name in field_names:
            values = {name: valid for name in field_names}
            values[field_name] = 0.8
            with self.subTest(field=field_name):
                with self.assertRaisesRegex(
                    TypeError,
                    f'{field_name} must be an IntervalSpec',
                ):
                    distributiontools.TimingIntervalConfig(**values)


class EmpiricalIntervalBoundsTest(unittest.TestCase):
    def test_equal_tailed_interval_uses_symmetric_empirical_quantiles(self):
        bounds = distributiontools.get_interval_bounds(
            [0.0, 10.0],
            distributiontools.IntervalSpec(0.5, distributiontools.EQUAL_TAILED),
        )

        self.assertEqual(bounds, (2.5, 7.5))

    def test_equal_tailed_full_width_spans_the_sample_range(self):
        bounds = distributiontools.get_interval_bounds(
            [4.0, -2.0, 8.0, 1.0],
            distributiontools.IntervalSpec(1.0, distributiontools.EQUAL_TAILED),
        )

        self.assertEqual(bounds, (-2.0, 8.0))

    def test_hpd_selects_the_shortest_contiguous_window(self):
        bounds = distributiontools.get_interval_bounds(
            [101.0, 1.0, 100.0, 0.0, 2.0],
            distributiontools.IntervalSpec(0.5, distributiontools.HPD),
        )

        # ArviZ's nearest HDI uses endpoints floor(n * width) indices apart.
        # Here [0, 2] is the shortest three-observation window.
        self.assertEqual(bounds, (0.0, 2.0))

    def test_hpd_tie_selects_the_lowest_sorted_window(self):
        bounds = distributiontools.get_interval_bounds(
            [3.0, 1.0, 0.0, 2.0],
            distributiontools.IntervalSpec(0.5, distributiontools.HPD),
        )

        self.assertEqual(bounds, (0.0, 2.0))

    def test_hpd_full_width_and_singleton_return_extrema(self):
        cases = (
            ([3.0, -1.0, 7.0], 1.0, (-1.0, 7.0)),
            ([9.25], 0.01, (9.25, 9.25)),
        )
        for values, width, expected in cases:
            with self.subTest(values=values, width=width):
                self.assertEqual(
                    distributiontools.get_interval_bounds(
                        values,
                        distributiontools.IntervalSpec(width, distributiontools.HPD),
                    ),
                    expected,
                )

    def test_duplicate_samples_can_form_zero_width_hpd(self):
        bounds = distributiontools.get_interval_bounds(
            [0.0, 4.0, 4.0, 4.0, 4.0, 10.0],
            distributiontools.IntervalSpec(0.5, distributiontools.HPD),
        )

        self.assertEqual(bounds, (4.0, 4.0))

    def test_nonfinite_samples_produce_nan_bounds(self):
        for nonfinite in (np.nan, np.inf, -np.inf):
            with self.subTest(nonfinite=nonfinite):
                low, high = distributiontools.get_interval_bounds(
                    [0.1, nonfinite, 0.9],
                    distributiontools.IntervalSpec(0.95),
                )
                self.assertTrue(np.isnan(low))
                self.assertTrue(np.isnan(high))

    def test_sample_shape_and_emptiness_are_validated(self):
        spec = distributiontools.IntervalSpec(0.9)
        with self.assertRaisesRegex(ValueError, 'one-dimensional'):
            distributiontools.get_interval_bounds([[0.0, 1.0]], spec)
        with self.assertRaisesRegex(ValueError, 'must not be empty'):
            distributiontools.get_interval_bounds([], spec)

    def test_interval_argument_must_be_an_interval_spec(self):
        for interval in (0.9, {'width': 0.9}, None):
            with self.subTest(interval=interval):
                with self.assertRaisesRegex(TypeError, 'IntervalSpec'):
                    distributiontools.get_interval_bounds([0.0, 1.0], interval)


if __name__ == '__main__':
    unittest.main()
