import numpy as np
import pytest
from scipy.stats import beta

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
    posterior, shares = fit_pooled_wgd(problems, np.random.default_rng(804))
    # Single uniform prior and both class likelihoods give Beta(151, 251).
    probs = [.025, .5, .975]
    np.testing.assert_allclose(posterior.quantile(probs), beta.ppf(probs, 151, 251), atol=.0035)
    assert not np.all(np.diff(posterior.draws) >= 0)
    assert len(shares) == 2
    for block in shares:
        np.testing.assert_array_equal(block, np.ones((len(posterior.draws), 1)))
    assert posterior.diagnostics["met"]
    assert posterior.diagnostics["max_start_correlation"] <= .08
    assert len(posterior.draws) == posterior.diagnostics["draws"]
    assert abs(np.corrcoef(posterior.draws[:-1], posterior.draws[1:])[0, 1]) < .08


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


def test_dominant_population_disagreement_survives_precision_check():
    populations = [(logz, np.full((64, 1), date), None, None)
                   for logz, date in ((0., .2), (0., .2), (0., .2), (2000., .8))]
    assert _population_timing_se(populations) > .2


def test_wgd_population_se_is_invariant_to_monotone_rescaling():
    rng = np.random.default_rng(91)
    draws = [rng.beta(1., 2., size=(4096, 1)) for _ in range(4)]
    broad = [(0., g, None, None) for g in draws]
    narrow = [(0., .4 + .1 * g, None, None) for g in draws]
    mirrored = [(0., 1. - g, None, None) for g in draws]
    se_broad = _population_timing_se(broad)
    assert se_broad == pytest.approx(_population_timing_se(narrow))
    assert se_broad == pytest.approx(_population_timing_se(mirrored))
    assert se_broad < .00375
    constant = [(0., np.full((64, 1), .5), None, None) for _ in range(4)]
    assert _population_timing_se(constant) == 0.


def test_empirical_intervals_and_invalid_draws():
    posterior = WGDPosterior([.1, .15, .18, .2, .7, .81, .95])
    for method in ("hpd", "equal-tailed"):
        interval = IntervalSpec(.6, method)
        assert posterior.interval(interval) == get_interval_bounds(posterior.draws, interval)
    for invalid in ([], [1.1], [.5, np.nan], [[.2]]):
        with pytest.raises(ValueError, match="WGD posterior draws"):
            WGDPosterior(invalid)
