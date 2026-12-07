from contextlib import nullcontext
import warnings

import numpy as np
import pytest
from scipy.stats import beta

from gritic import wgd_posterior
from gritic.distributiontools import IntervalSpec, get_interval_bounds
from gritic.wgd_posterior import WGDPosterior, _PooledWGD, _population_timing_se, fit_pooled_wgd


class BinomialClass:
    """Independent binomial data at shared T, plus optional class-specific shares."""
    n_gains = 1

    def __init__(self, before, after, alpha=(1.,)):
        self.before = before
        self.after = after
        self.alpha = np.asarray(alpha)

    def free_gains(self, wgd):
        return np.ones((len(wgd), 1), dtype=bool)

    def chord(self, gains, wgd, directions):
        with np.errstate(divide="ignore"):
            a = -gains[:, 0] / directions[:, 0]
            b = (1 - gains[:, 0]) / directions[:, 0]
        return np.minimum(a, b), np.maximum(a, b)

    def log_likelihood(self, gains, wgd, shares):
        t = gains[:, 0]
        with np.errstate(divide="ignore", invalid="ignore"):
            score = self.before * np.log(t) + self.after * np.log1p(-t)
            if len(self.alpha) > 1:
                score += np.log(t * shares[:, 0] + (1 - t) * shares[:, -1])
            return score


def test_joint_smc_recovers_overlap_far_from_both_class_modes():
    problems = [BinomialClass(6, 194), BinomialClass(144, 56)]
    with warnings.catch_warnings(record=True) as recorded:
        warnings.simplefilter("always", RuntimeWarning)
        posterior, shares = fit_pooled_wgd(problems, np.random.default_rng(804))
    # Single uniform prior and both class likelihoods give Beta(151, 251).
    probs = [.025, .5, .975]
    np.testing.assert_allclose(posterior.quantile(probs), beta.ppf(probs, 151, 251), atol=.0035)
    assert not np.all(np.diff(posterior.draws) >= 0)
    assert len(shares) == 2
    for block in shares:
        np.testing.assert_array_equal(block, np.ones((len(posterior.draws), 1)))
    assert posterior.diagnostics["max_start_correlation"] <= .08
    meets_precision = posterior.diagnostics["timing_se"] <= .00375
    assert posterior.diagnostics["met"] == meets_precision
    assert any("Pooled WGD SMC precision target unmet" in str(w.message) for w in recorded) == (not meets_precision)
    if not meets_precision:
        assert posterior.diagnostics["populations"] == 16
    assert len(posterior.draws) == posterior.diagnostics["draws"] == 2048
    assert abs(np.corrcoef(posterior.draws[:-1], posterior.draws[1:])[0, 1]) < .08


@pytest.mark.parametrize("checks, correlation, met", [
    ([(4, 1.)], .04, True),
    ([(4, 1.2), (6, 1.01), (7, .9)], .04, True),
    ([(4, 3.), (16, 1.1)], .04, False),
    ([(4, np.nan), (16, .8)], .04, True),
    ([(4, .9)], .12, False),
], ids=["initial-target", "adaptive-increments", "cap-with-warning", "undefined-se", "correlated-endpoints"])
def test_pooled_clock_adds_only_the_populations_needed(monkeypatch, checks, correlation, met):
    # Ratios are relative to the pooled clock's existing tail-probability SE target.
    target = .00375
    samples = []
    checked_counts = []
    ratios = dict(checks)

    def sample_population(problem, ancestors, rng):
        assert ancestors == 512
        population = object()
        samples.append(population)
        return population

    def timing_se(times, origins, population_count):
        np.testing.assert_array_equal(times, [.25, .75])
        np.testing.assert_array_equal(origins, [0, population_count - 1])
        checked_counts.append(population_count)
        return ratios[population_count] * target

    def rejuvenate(problem, populations, rng):
        assert populations == samples
        return np.array([.25, .75]), np.ones((2, 1)), np.array([0, len(samples) - 1]), 8, correlation

    monkeypatch.setattr(wgd_posterior.route_smc, "sample_population", sample_population)
    monkeypatch.setattr(wgd_posterior, "_population_timing_se", timing_se)
    monkeypatch.setattr(wgd_posterior, "_rejuvenate", rejuvenate)
    warning = nullcontext() if met else pytest.warns(RuntimeWarning, match="Pooled WGD SMC precision target unmet")
    with warning:
        posterior, _ = fit_pooled_wgd([BinomialClass(2, 2)], np.random.default_rng(7))

    assert checked_counts == [count for count, _ in checks]
    assert posterior.diagnostics["ancestors"] == 512
    assert posterior.diagnostics["populations"] == len(samples) == checks[-1][0]
    assert posterior.diagnostics["timing_se"] == pytest.approx(checks[-1][1] * target)
    assert posterior.diagnostics["met"] is met


def test_independent_class_share_priors_with_different_subclone_counts():
    classes = [BinomialClass(1, 2, (2., 3., 1.)), BinomialClass(2, 3), BinomialClass(3, 5, (5., 2.))]
    pooled = _PooledWGD(classes)
    draws = pooled.draw_prior(40_000, np.random.default_rng(82))
    shares = list(pooled.class_shares(draws[2]))
    for model, block in zip(classes, shares, strict=True):
        np.testing.assert_allclose(block.sum(axis=1), 1.)
        np.testing.assert_allclose(block.mean(axis=0), model.alpha / model.alpha.sum(), atol=.005)
    assert abs(np.corrcoef(shares[0][:, 0], shares[2][:, 0])[0, 1]) < .03
    t, wgd, _ = draws
    np.testing.assert_allclose(pooled.log_likelihood(*draws),
                               sum(m.log_likelihood(t, wgd, s) for m, s in zip(classes, shares)))


def test_deleting_only_contributing_population_cannot_certify_precision():
    assert np.isinf(_population_timing_se(np.full(64, .8), np.full(64, 3), 4))


def test_wgd_population_se_is_invariant_to_monotone_rescaling():
    rng = np.random.default_rng(91)
    times = rng.beta(1., 2., size=4096)
    origins = np.repeat(np.arange(4), 1024)
    se_broad = _population_timing_se(times, origins, 4)
    assert se_broad > 0.
    assert se_broad == pytest.approx(_population_timing_se(.4 + .1 * times, origins, 4))
    assert se_broad == pytest.approx(_population_timing_se(1. - times, origins, 4))
    assert _population_timing_se(np.full(4096, .5), origins, 4) == 0.


@pytest.mark.parametrize("count", [32, 192])
def test_clock_starts_are_distinct_and_keep_their_class_shares(monkeypatch, count):
    model = _PooledWGD([BinomialClass(2, 2, (1., 1.))])
    times = (np.arange(192) + .5) / 192
    populations = [(0., t[:, None], np.full(len(t), np.nan), np.column_stack((t, 1. - t)))
                   for t in np.split(times, 3)]
    monkeypatch.setattr(wgd_posterior.route_smc, "_gaussian_move", lambda *args: None)
    draws, shares, origins, _, _ = wgd_posterior._endpoint_chains(
        model, populations, np.eye(2), count, (1,), np.random.default_rng(78),
    )
    assert len(np.unique(draws)) == count
    np.testing.assert_array_equal(shares[:, 0], draws)
    np.testing.assert_array_equal(origins, (draws * 3).astype(int))
    if count == len(times):
        np.testing.assert_array_equal(np.sort(draws), times)


def test_empirical_intervals_and_invalid_draws():
    posterior = WGDPosterior([.1, .15, .18, .2, .7, .81, .95])
    for method in ("hpd", "equal-tailed"):
        interval = IntervalSpec(.6, method)
        assert posterior.interval(interval) == get_interval_bounds(posterior.draws, interval)
    for invalid in ([], [1.1], [.5, np.nan], [[.2]]):
        with pytest.raises(ValueError, match="WGD posterior draws"):
            WGDPosterior(invalid)
