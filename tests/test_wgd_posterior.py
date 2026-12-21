from contextlib import nullcontext
import warnings

import numpy as np
import pytest

from gritic import route_smc, route_smc_numba, wgd_posterior
from gritic.distributiontools import IntervalSpec, get_interval_bounds
from gritic.gritictimer import RouteClassifier
from gritic.priors import Priors
from gritic.route_geometry import RouteProblem
from gritic.wgd_posterior import WGDPosterior, _PooledWGD, _factor, _population_timing_se, fit_pooled_wgd
from tests.smc_stores import mult_store


def two_copy_class(counts, n_subclones=0, *, priors=Priors()):
    """A 2+0 class whose reads are certainly multiplicity one (counts[0]) or two (counts[1])."""
    route, = RouteClassifier(2, 0, False, "No_WGD", priors=priors,
                             wgd_clock=True, rng=np.random.default_rng(1)).routes.values()
    store = mult_store(np.eye(2, 2 + n_subclones), counts, 2, 0, n_subclones)
    return RouteProblem(route, store, None)


def test_pooled_classes_must_agree_on_the_clock_prior():
    with pytest.raises(ValueError, match="one timing prior"):
        _PooledWGD([two_copy_class([1, 2]),
                    two_copy_class([2, 1], priors=Priors(wgd_timing_prior="jeffreys"))])


def test_joint_smc_recovers_overlap_far_from_both_class_modes():
    problems = [two_copy_class([194, 6]), two_copy_class([56, 144])]
    with warnings.catch_warnings(record=True) as recorded:
        warnings.simplefilter("always", RuntimeWarning)
        posterior, shares = fit_pooled_wgd(problems, np.random.default_rng(804))
    # A uniform prior and both class likelihoods, integrated on a grid.
    times = (np.arange(100_000) + .5) / 100_000
    log_density = sum(p.log_likelihood(times[:, None], np.full(len(times), np.nan), np.ones((len(times), 1)))
                      for p in problems)
    density = np.exp(log_density - log_density.max())
    cdf = (np.cumsum(density) - density / 2) / density.sum()
    probs = [.025, .5, .975]
    np.testing.assert_allclose(posterior.quantile(probs), np.interp(probs, cdf, times), atol=.0035)
    assert not np.all(np.diff(posterior.draws) >= 0)
    assert len(shares) == 2
    for block in shares:
        np.testing.assert_array_equal(block, np.ones((len(posterior.draws), 1)))
    meets_precision = posterior.diagnostics["timing_se"] <= .008
    met = meets_precision and posterior.diagnostics["max_start_correlation"] <= .08
    assert posterior.diagnostics["met"] == met
    assert any("Pooled WGD SMC precision target unmet" in str(w.message) for w in recorded) == (not met)
    if not meets_precision:
        assert posterior.diagnostics["populations"] == 16
    assert len(posterior.draws) == posterior.diagnostics["draws"] == 2048
    assert posterior.diagnostics["precision_draws"] == posterior.diagnostics["populations"] * 512
    assert abs(np.corrcoef(posterior.draws[:-1], posterior.draws[1:])[0, 1]) < .08


@pytest.mark.parametrize("checks, correlation, met", [
    ([(4, 1.)], .04, True),
    ([(4, 1.2), (6, 1.01), (7, .9)], .04, True),
    ([(4, 3.), (16, 1.1)], .04, False),
    ([(4, np.nan), (16, .8)], .04, True),
    ([(4, .9)], .12, False),
], ids=["initial-target", "adaptive-increments", "cap-with-warning", "undefined-se", "correlated-endpoints"])
def test_pooled_clock_adds_only_the_populations_needed(monkeypatch, checks, correlation, met):
    # Ratios are relative to the pooled clock's tail-probability SE target.
    target = .008
    samples = []
    checked_counts = []
    ratios = dict(checks)

    def sample_population(problem, ancestors, rng):
        assert ancestors == 512
        index = len(samples)
        dates = (np.arange(index * ancestors, (index + 1) * ancestors) + .5) / (16 * ancestors)
        population = (-1000. * (index % 2), dates[:, None], None, np.column_stack((dates, 1. - dates)))
        samples.append(population)
        return population

    def timing_se(times, origins, population_count):
        np.testing.assert_array_equal(times, np.concatenate([p[1][:, 0] for p in samples]))
        np.testing.assert_array_equal(origins, np.repeat(np.arange(population_count), 512))
        checked_counts.append(population_count)
        return ratios[population_count] * target

    def rejuvenate(problem, populations, rng):
        times = np.concatenate([p[1][:, 0] for p in populations])
        shares = np.concatenate([p[3] for p in populations])
        return times, shares, np.repeat(np.arange(len(populations)), 512), 8, correlation

    def sample_batch(problem, target, ancestors, rngs, error, *, executor, ess_fraction):
        assert ess_fraction == 0.7
        return [sample_population(problem, ancestors, rng) for rng in rngs]

    monkeypatch.setattr(wgd_posterior.route_smc_numba, "sample_pooled_wgd_batch_compiled", sample_batch)
    monkeypatch.setattr(wgd_posterior, "_population_timing_se", timing_se)
    monkeypatch.setattr(wgd_posterior, "_rejuvenate", rejuvenate)
    warning = nullcontext() if met else pytest.warns(RuntimeWarning, match="Pooled WGD SMC precision target unmet")
    with warning:
        posterior, (shares,) = fit_pooled_wgd([two_copy_class([2, 2], 1)], np.random.default_rng(7), ess_fraction=0.7)

    assert posterior.diagnostics["precision_draws"] == len(samples) * 512
    assert len(posterior.draws) == len(np.unique(posterior.draws)) == 2048
    np.testing.assert_array_equal(shares[:, 0], posterior.draws)
    if len(samples) == 4:
        np.testing.assert_array_equal(np.sort(posterior.draws), np.concatenate([p[1][:, 0] for p in samples]))

    assert checked_counts == [count for count, _ in checks]
    assert posterior.diagnostics["ancestors"] == 512
    assert posterior.diagnostics["populations"] == len(samples) == checks[-1][0]
    assert posterior.diagnostics["timing_se"] == pytest.approx(checks[-1][1] * target)
    assert posterior.diagnostics["met"] is met


def test_independent_class_share_priors_with_different_subclone_counts():
    pooled = _PooledWGD([two_copy_class([2, 2], k) for k in (2, 0, 1)])
    target = route_smc.compiled_target(pooled)
    rng = np.random.default_rng(82)
    draws = np.empty((40_000, len(pooled.alpha)))
    status = route_smc_numba._pooled_init_block_numba(
        target, np.empty((len(draws), 1)), draws, np.empty(len(draws)), rng,
    )
    assert status == route_smc_numba._STATUS_OK
    shares = list(pooled.class_shares(draws))
    # The two active blocks get auxiliary mass in proportion to their sizes.
    np.testing.assert_allclose(draws.sum(axis=1), 1.)
    assert draws[:, :3].sum(axis=1).mean() == pytest.approx(.6, abs=.005)
    for block, expected in zip(shares, ([.5, .25, .25], [1.], [.5, .5]), strict=True):
        np.testing.assert_allclose(block.sum(axis=1), 1.)
        np.testing.assert_allclose(block.mean(axis=0), expected, atol=.006)
    assert abs(np.corrcoef(shares[0][:, 0], shares[2][:, 0])[0, 1]) < .03


def test_proposal_keeps_near_perfect_correlations():
    # A class's two share log-ratios can share almost all their variation. The proposal
    # must follow that ridge, and stay defined when two coordinates are exactly collinear.
    rng = np.random.default_rng(4)
    ridge = rng.normal(size=4000)
    coords = np.column_stack((rng.random(4000), ridge, ridge + .03 * rng.normal(size=4000), ridge))
    factor = _factor(coords)
    np.testing.assert_allclose(factor @ factor.T, np.cov(coords, rowvar=False, bias=True), rtol=1e-5, atol=1e-9)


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
    model = _PooledWGD([two_copy_class([2, 2], 1)])
    times = (np.arange(192) + .5) / 192
    populations = [(0., t[:, None], np.full(len(t), np.nan), np.column_stack((t, 1. - t)))
                   for t in np.split(times, 3)]
    monkeypatch.setattr(wgd_posterior.route_smc_numba, "advance_pooled_chains_compiled", lambda *args: None)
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


def test_wgd_population_se_counts_each_endpoint_equally_with_unequal_population_sizes():
    # Inclusive lower-tail coverage at .2 uses 192 of 224 endpoints, spread over three populations.
    sizes = np.array([32, 64, 64, 64])
    times = np.repeat([.8, .2, .2, .2], sizes)
    origins = np.repeat(np.arange(4), sizes)
    # After deletion the early and late coverages are complementary. The 1% and
    # 99% checks have the largest scale factor and therefore set the reported SE.
    coverages = [1., .8, .8, .8]
    scale = np.sqrt(.025 * .975 / (.01 * .99))
    expected = np.std(coverages) * np.sqrt(3) * scale
    assert _population_timing_se(times, origins, 4) == pytest.approx(expected)


def test_zero_class_mass_has_no_support():
    model = _PooledWGD([two_copy_class([2, 2], 1)])
    shares = np.zeros((1, 2))
    with pytest.raises(ValueError, match="Invalid pooled class mass"):
        list(model.class_shares(shares))
    target = route_smc.compiled_target(model)
    scores = route_smc_numba.eval_pooled_ll_compiled(target, np.array([[.4]]), shares)
    np.testing.assert_array_equal(scores, [-np.inf])
