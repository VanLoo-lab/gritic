"""Independent numerical checks on selected source counts and site exposure."""

import math

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.stats import binom, gamma, poisson

from gritic import rates


def test_mixed_depth_exposure_counts_mutations_once():
    # One eligible Mb split between 10x and 50x in an unphased 2+1 gain.
    vaf = (.6 / 2.6) * np.array([1., 2., .5])
    doubled = .8 * .4 / (3. - .4)
    mixture = np.array([.8 - doubled, doubled, .2])
    exposure = rates._state_exposure([{10: 500000, 50: 500000}], vaf, 10, 3)
    passing = binom.sf(2, np.array([10, 50])[:, None], vaf) @ mixture
    expected_calls = 100. * passing.mean()
    assert expected_calls == pytest.approx(70.06375, abs=1e-5)
    assert expected_calls / (exposure @ mixture).item() == pytest.approx(100.)
    assert expected_calls / np.average(passing, weights=passing) == pytest.approx(85.645, abs=.001)
    assert 100. * (1. + doubled) == pytest.approx(112.31, abs=.01)
    np.testing.assert_allclose(
        rates._state_exposure([{0: 10, 9: 5, 10: 4}], vaf, 10, 0), 4e-6,
    )


def test_zero_counts_and_untruncated_gamma_mixture():
    result = rates.density_quantiles([0], [[.021]], [1.], 0)
    np.testing.assert_allclose(result[:3], gamma.ppf([.025, .5, .975], .5, scale=1/.021))
    assert result[3] == pytest.approx(math.log(2.) / .021)
    exposure = np.array([[.05, .10], [.50, .25]])
    weights = [.9, .1]
    result = rates.density_quantiles([0, 5], exposure, weights, 0)
    cdf = gamma.cdf(result[:3, None] * exposure.sum(axis=1), 5.5) @ weights
    np.testing.assert_allclose(cdf, [.025, .5, .975], atol=1e-11)
    with pytest.raises(ValueError, match='Zero effective'):
        rates.density_quantiles([0], [[0.]], [1.], 0)
    with pytest.raises(ValueError, match='Zero effective'):
        rates.density_quantiles([0, 1], [[1., 0.]], [1.], 0)


def test_selected_poisson_normalization_and_underflow():
    n = np.arange(4, 70)
    mu = np.array([1e-120, .03, 2., 8.])
    floor = np.exp(-rates._log_tail_factor(mu, 4))
    ratio = np.cumprod(mu[:, None] / n[1:], axis=1)
    conditional = floor[:, None] * np.column_stack((np.ones(len(mu)), ratio))
    np.testing.assert_allclose(conditional.sum(axis=1), 1., atol=1e-14)
    assert conditional[0, 0] == 1.
    assert conditional[2] @ n == pytest.approx(4.526, abs=.001)
    np.testing.assert_allclose(conditional[2], poisson.pmf(n, 2) / poisson.sf(3, 2), rtol=2e-13)


def _reference_cdf(value, exposure, counts, cutoff, power):
    # Direct selected likelihood on sqrt(lambda) cancels the prior singularity.
    def integrand(t):
        mu = t*t * exposure
        prob = np.prod(poisson.pmf(counts, mu) / poisson.sf(cutoff - 1, mu))
        return prob * (1. if power == .5 else t)

    denominator = quad(integrand, 0., np.inf, epsabs=1e-11)[0]
    return quad(integrand, 0., math.sqrt(value), epsabs=1e-11)[0] / denominator


@pytest.mark.parametrize('counts,exposure', [
    ([4], [[.3], [1.2]]), ([4, 4], [[.2, .8], [.45, .2]]), ([7, 4], [[.6, .25], [.42, .18]]),
])
def test_normalize_before_mixing_selected_posteriors(counts, exposure):
    weights = [.3, .7]
    values = rates.density_quantiles(counts, exposure, weights, 4)
    for i, target in enumerate([.025, .5, .975, .5]):
        probs = [_reference_cdf(values[i], e, counts, 4, .5 if i < 3 else 1.)
                 for e in np.asarray(exposure)]
        assert np.dot(weights, probs) == pytest.approx(target, abs=2e-7)


def test_rate_scaling_and_independent_intervals():
    values = rates.density_quantiles([4, 4], [[.35, .65]], [1.], 4)
    scaled = rates.density_quantiles([4, 4], [[3.5e-12, 6.5e-12]], [1.], 4)
    np.testing.assert_allclose(scaled * 1e-11, values, rtol=2e-6)
    merged = rates.density_quantiles([8], [[1.]], [1.], 4)
    assert values[1] < merged[1] / 2
    with pytest.raises(ValueError, match='Invalid rate'):
        rates.density_quantiles([3, 5], [[.35, .65]], [1.], 4)


def test_large_count_at_selection_floor_has_finite_posterior():
    # At a large exact floor c, the conditional likelihood approaches
    # (1 - mu/c) for mu/c < 1 and zero above it. This gives Beta(a, 2).
    from scipy.stats import beta

    cutoff = 100000
    values = rates.density_quantiles([cutoff], [[1.]], [1.], cutoff) / cutoff
    np.testing.assert_allclose(values[:3], beta.ppf([.025, .5, .975], .5, 2), atol=3e-4)
    assert values[3] == pytest.approx(beta.ppf(.5, 1., 2), abs=3e-4)


def test_synthetic_overdispersed_depth_and_known_density():
    rng = np.random.default_rng(940)
    depth = rng.negative_binomial(2, 1 / 16, size=100000)
    depth[:15000] = 0
    depth_counts = dict(enumerate(np.bincount(depth)))
    vafs = np.array([.25, .07])
    weights = [.7, .3]
    mb = (rates._state_exposure([depth_counts], vafs, 10, 3) @ weights).item()
    density = 800.
    # Poisson numbers of independently placed mutations on the whole map.
    n = rng.poisson(density * len(depth) / 1e6, size=2000)
    d = rng.choice(depth, size=sum(n))
    alt = rng.binomial(d, rng.choice(vafs, size=len(d), p=weights))
    calls = np.add.reduceat(((d >= 10) & (alt >= 3)).astype(int), np.r_[0, n.cumsum()[:-1]])
    assert abs(calls.mean() / mb - density) < 4 * math.sqrt(density / (len(calls) * mb))
    lookup = {c: rates.density_quantiles([c], [[mb]], [1.], 0) for c in set(calls)}
    coverage = np.mean([lookup[c][0] <= density <= lookup[c][2] for c in calls])
    assert .925 <= coverage <= .975
