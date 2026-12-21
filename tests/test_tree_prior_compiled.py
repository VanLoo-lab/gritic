"""Independent checks of the physical clone shares in the compiled sampler."""
import numpy as np
import pandas as pd
import pytest
from scipy.special import betaln, logsumexp
from scipy.stats import beta, binom, dirichlet

from gritic import route_smc, route_smc_numba as kernel
from gritic.gritictimer import RouteClassifier
from gritic.route_geometry import RouteProblem
from gritic.sampletools import Segment
from gritic.wgd_posterior import _PooledWGD, fit_pooled_wgd
from tests.smc_stores import mult_store


def _problem(major, store):
    route, = RouteClassifier(major, 0, False, "No_WGD", rng=np.random.default_rng(16)).routes.values()
    return RouteProblem(route, store, None)


@pytest.mark.parametrize("k", [0, 1, 2, 5, 39])
def test_constant_likelihood_preserves_prior(k):
    # Each state has the same emission, so even a gain time can convey no
    # information about the shares. The route still goes through SMC moves.
    width = 2 + k
    problem = _problem(2, mult_store(np.ones(width), [3], 2, 0, k))
    rng = np.random.default_rng(732)
    log_z, _, _, samples = route_smc.sample_population(problem, 2048, rng)
    assert log_z == pytest.approx(-3 * np.log(width), abs=1e-12)
    for draws in (samples, problem.draw_prior(2048, rng)[2]):
        assert np.all(np.isfinite(draws) & (draws > 0))
        np.testing.assert_allclose(draws.sum(axis=1), 1.)
        if k == 0:
            np.testing.assert_array_equal(draws[:, 0], 1.)
            continue
        q = draws[:, 1:].sum(axis=1)
        split = draws[:, 1:] / q[:, None]
        assert q.mean() == pytest.approx(.5, abs=.035)
        assert q.var() == pytest.approx(.125, abs=.011)
        # Marginal r_i ~ Beta(.5, (K-1)/2) for K>1.
        tolerance = 5 * np.sqrt((k - 1) / (k**2 * (.5*k + 1) * len(draws)))
        np.testing.assert_allclose(split.mean(axis=0), 1/k, atol=tolerance)
        if k > 1:
            assert abs(np.corrcoef(q, split[:, 0])[0, 1]) < .1


def _log_density_in_log_ratios(x, sizes):
    """Density in (block total, Q, r) coordinates with both Jacobians."""
    blocks = np.split(x, np.cumsum(sizes)[:-1])
    totals = [block.sum() for block in blocks]
    density = np.log(x).sum()  # from log-ratios to physical simplex
    if len(blocks) > 1:
        density += dirichlet.logpdf(totals, np.array(sizes) / 2)
    for block, total in zip(blocks, totals, strict=True):
        k = len(block) - 1
        q = block[1:].sum() / total
        density += beta.logpdf(q, .5, .5)
        if k > 1:
            density += dirichlet.logpdf(block[1:] / block[1:].sum(), np.full(k, .5))
        density -= k * np.log(total) + (k - 1) * np.log(q)
    return density


@pytest.mark.parametrize("sizes", [(2,), (3,), (6,), (40,), (6, 2, 3)])
def test_proposal_ratio_matches_tree_density(sizes):
    rng = np.random.default_rng(748)
    alpha = np.full(sum(sizes), .5)
    current = rng.dirichlet(alpha)
    candidate = np.empty_like(current)
    ratio = kernel._propose_shares(current, candidate, np.empty_like(current),
                                   rng.normal(size=len(current)-1), 0, 1.3, alpha)
    offset = 0
    for size in sizes:
        ratio += kernel._tree_log_ratio(current, candidate, offset, size)
        offset += size
    expected = _log_density_in_log_ratios(candidate, sizes) - _log_density_in_log_ratios(current, sizes)
    assert ratio == pytest.approx(expected, abs=1e-11)


def test_tiny_positive_share_and_underflowed_proposal():
    # One total rounds to one in each case. Its complement still has mass.
    old = np.array([1., 1e-250, 1e-250])
    new = np.array([1e-250, .5, .5])
    expected = .5 * np.log(2e-250)
    assert kernel._tree_log_ratio(old, new, 0, 3) == pytest.approx(expected)
    ratio = kernel._propose_shares(old, np.empty(3), np.empty(3), np.array([-900., 0.]),
                                   0, 1., np.full(3, .5))
    assert ratio == -np.inf


def _exact_problem(major, counts):
    # All clonal multiplicities have the same normalized row, so a pooled
    # class gives an extra 1/2 per clonal SNV without constraining the clock.
    rows = np.zeros((3, major + 2))
    rows[0, :major] = 1.
    rows[1:, major:] = np.eye(2)
    return _problem(major, mult_store(rows, counts, major, 0, 2))


def _exact_log_z(major, c, a, b):
    return (betaln(a + b + .5, c + .5) + betaln(a + .5, b + .5)
            - 2 * betaln(.5, .5) - c * np.log(major))


def _check_posterior(shares, c, a, b):
    q = shares[:, 1:].sum(axis=1)
    r = shares[:, 1] / q
    assert q.mean() == pytest.approx((a + b + .5)/(a + b + c + 1), abs=.015)
    assert r.mean() == pytest.approx((a + .5)/(a + b + 1), abs=.025)
    assert abs(np.corrcoef(q, r)[0, 1]) < .09


def test_no_gain_posterior_and_evidence_match_beta_integrals():
    counts = (7, 2, 1)
    problem = _exact_problem(1, counts)
    rng = np.random.default_rng(230)
    runs = [route_smc.sample_population(problem, 512, rng) for _ in range(8)]
    observed = logsumexp([r[0] for r in runs]) - np.log(len(runs))
    assert observed == pytest.approx(_exact_log_z(1, *counts), abs=.04)
    _check_posterior(np.concatenate([r[3] for r in runs]), *counts)


def test_independent_pooled_posteriors_and_evidence_after_rejuvenation():
    counts = [(7, 2, 1), (1, 2, 4)]
    problems = [_exact_problem(2, c) for c in counts]
    rng = np.random.default_rng(822)
    pooled = _PooledWGD(problems)
    runs = [route_smc.sample_population(pooled, 512, rng) for _ in range(6)]
    observed = logsumexp([r[0] for r in runs]) - np.log(len(runs))
    assert observed == pytest.approx(sum(_exact_log_z(2, *c) for c in counts), abs=.06)
    clock, blocks = fit_pooled_wgd(problems, rng)
    for block, c in zip(blocks, counts, strict=True):
        _check_posterior(block, *c)
    assert abs(np.corrcoef(blocks[0][:, 0], blocks[1][:, 0])[0, 1]) < .09
    assert clock.draws.mean() == pytest.approx(.5, abs=.025)


@pytest.mark.parametrize("peaks", [[.18], [.18, .64]])
def test_mixed_depth_gain_matches_raw_binomial_quadrature(peaks):
    """Independent integration in gain time and the Beta prior CDFs."""
    depth = np.array([14, 14, 14, 38, 38, 38, 38])
    alt = np.array([3, 4, 7, 3, 6, 11, 18])
    counts = np.array([6, 4, 2, 3, 2, 5, 3])
    mutations = pd.DataFrame({
        'Chromosome': '1', 'Segment_ID': 'sim', 'Segment_Start': 0, 'Segment_End': 10_000,
        'Position': np.arange(1, counts.sum() + 1), 'Major_CN': 2, 'Minor_CN': 1,
        'Tumor_Ref_Count': np.repeat(depth - alt, counts), 'Tumor_Alt_Count': np.repeat(alt, counts),
    })
    table = pd.DataFrame({'Cluster': [f'peak{i}' for i in range(len(peaks))], 'Subclone_CCF': peaks})
    segment = Segment(mutations, table, purity=.7, sex='XX')
    route, = RouteClassifier(2, 1, False, 'No_WGD').routes.values()
    problem = RouteProblem(route, segment.multiplicity_probabilities, None)

    size = 48
    t, wt = np.polynomial.legendre.leggauss(size)
    q = np.sin((np.arange(size) + .5) * np.pi / (2 * size))**2
    r = q if len(peaks) == 2 else [1.]
    t, q, r = [grid.ravel() for grid in np.meshgrid((1 + t)/2, q, r, indexing='ij')]
    weights = np.repeat(wt / 2, len(t) // size) * size / len(t)
    physical = np.column_stack(((1-q)*(3-2*t)/(3-t), (1-q)*t/(3-t), q*r))
    if len(peaks) == 2:
        physical = np.column_stack((physical, q*(1-r)))
    p = .7 / 2.7 * np.array([1., 2., *peaks])
    raw = binom.pmf(alt[:, None], depth[:, None], p)
    passing = binom.sf(2, depth[:, None], p)
    log_joint = np.log(weights) + np.log((physical @ raw.T) / (physical @ passing.T)) @ counts
    log_z = logsumexp(log_joint)
    expected = np.exp(log_joint - log_z) @ np.column_stack((t, q, q*r))

    rng = np.random.default_rng(523)
    runs = [route_smc.sample_population(problem, 512, rng) for _ in range(8)]
    evidence = logsumexp([run[0] for run in runs]) - np.log(len(runs))
    assert evidence + counts @ np.log(raw.sum(axis=1)) == pytest.approx(log_z, abs=.05)
    gains = np.concatenate([run[1][:, 0] for run in runs])
    shares = np.concatenate([run[3] for run in runs])
    observed = [gains.mean(), shares[:, 1:].sum(axis=1).mean(), shares[:, 1].mean()]
    np.testing.assert_allclose(observed, expected, atol=.02)
