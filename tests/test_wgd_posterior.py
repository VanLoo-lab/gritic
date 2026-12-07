from types import SimpleNamespace

import numpy as np
import pytest

from gritic.distributiontools import IntervalSpec
from gritic.timingio import WGD_TIMING_QUANTILE_COUNT
from gritic.wgd_posterior import WGDPosterior


def marginal(knots, left, right):
    knots = np.asarray(knots, dtype=float)
    left, right = np.asarray(left, dtype=float), np.asarray(right, dtype=float)
    total = np.diff(knots) @ ((left + right) * .5)
    with np.errstate(divide="ignore"):
        return SimpleNamespace(knots=knots, log_left_density=np.log(left / total),
                               log_right_density=np.log(right / total), atom_mass=np.zeros_like(knots))


def test_one_class_and_product_of_three_linear_densities():
    rising = marginal([0., 1.], [0.], [2.])
    # Refine only the second class's knots, leaving its density exactly 2t.
    refined = marginal([0., .37, .6, 1.], [0., .74, 1.2], [.74, 1.2, 2.])
    for densities, power in (([refined], 2), ([rising, refined, rising], 4)):
        posterior = WGDPosterior(densities)
        points = np.linspace(0, 1, 101)
        np.testing.assert_allclose(posterior.cdf(points), points**power, atol=2e-15)
        np.testing.assert_allclose(posterior.quantile(points), points**(1/power), atol=2e-15)
        np.testing.assert_allclose(posterior.interval(IntervalSpec(.9, "hpd")),
                                   [.1**(1/power), 1.], atol=2e-13)
        times = posterior.representative_times()
        probs = (np.arange(WGD_TIMING_QUANTILE_COUNT) + .5) / WGD_TIMING_QUANTILE_COUNT
        np.testing.assert_allclose(posterior.cdf(times), probs, atol=2e-15)


def test_symmetric_product_and_shortest_interval_with_interior_endpoints():
    posterior = WGDPosterior([marginal([0, 1], [2], [0]), marginal([0, 1], [0], [2])])
    # Beta(2,2) symmetric around 0.5; its CDF is 3x² - 2x³.
    a, b = .2, .8
    p = (3*b*b-2*b**3) - (3*a*a-2*a**3)
    for method in ("hpd", "equal-tailed"):
        np.testing.assert_allclose(posterior.interval(IntervalSpec(p, method)), [a, b], atol=1e-9)


def test_two_separated_modes_and_full_support():
    # The first cluster has mass .8, the second .2. A shortest 85% interval
    # contains the first cluster and .05 probability from the second.
    posterior = WGDPosterior([marginal([.02, .12, .6, .65, .9], [8, 0, 4, 0], [8, 0, 4, 0])])
    np.testing.assert_allclose(posterior.interval(IntervalSpec(.85, "hpd")),
                               [.02, .6125], atol=1e-12)
    np.testing.assert_allclose(posterior.interval(IntervalSpec(1., "hpd")), [.02, .65])
    np.testing.assert_allclose(posterior.cdf([-.1, .12, .6, .65, 1.3]), [0, .8, .8, 1, 1])


def test_opposite_class_tails_preserve_subnormal_overlap_and_reject_disjoint_support():
    # Each class carries vanishing density in the same middle interval. Its
    # product underflows float64, but the normalized shared-time law is uniform.
    edges = [0., .3, .7, 1.]
    a = marginal(edges, [1, 1e-200, 0], [1, 1e-200, 0])
    b = marginal(edges, [0, 1e-200, 1], [0, 1e-200, 1])
    posterior = WGDPosterior([a, b])
    np.testing.assert_allclose(posterior.quantile([0, .1, .5, .9, 1]), [.3, .34, .5, .66, .7])

    a = marginal([.401, .4015], [1], [1])
    b = marginal([.402, .4025], [1], [1])
    with pytest.raises(ValueError, match="no common timing support"):
        WGDPosterior([a, b])
