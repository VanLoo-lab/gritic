"""Independent checks of the physical clone shares in the compiled sampler."""
from dataclasses import replace

import numpy as np
import pandas as pd
import pytest
from scipy.special import betaln, logsumexp, roots_jacobi
from scipy.stats import beta, binom, dirichlet

from gritic import route_smc, route_smc_numba as kernel
from gritic.gritictimer import RouteClassifier
from gritic.priors import Priors
from gritic.route_geometry import RouteProblem
from gritic.sampletools import Segment
from gritic.wgd_posterior import _PooledWGD, fit_pooled_wgd
from tests.smc_stores import mult_store


def _problem(major, store, priors=Priors(), *, wgd_clock=False):
    route, = RouteClassifier(major, 0, False, "No_WGD", priors=priors,
                             wgd_clock=wgd_clock, rng=np.random.default_rng(16)).routes.values()
    return RouteProblem(route, store, None)


SHARE_CASES = [
    (Priors(), 1., 1.),
    (Priors(subclonal_mass_prior="jeffreys"), .5, 1.),
    (Priors(subclone_split_prior="jeffreys"), 1., .5),
    (Priors(subclonal_mass_prior="jeffreys", subclone_split_prior="jeffreys"), .5, .5),
]


@pytest.mark.parametrize("k", [0, 1, 2, 5, 39])
@pytest.mark.parametrize("priors,a,b", SHARE_CASES)
def test_constant_likelihood_preserves_prior(k, priors, a, b):
    # Each state has the same emission, so even a gain time can convey no
    # information about the shares. The route still goes through SMC moves.
    width = 2 + k
    problem = _problem(2, mult_store(np.ones(width), [3], 2, 0, k), priors)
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
        assert q.var() == pytest.approx(1 / (4 * (2*a + 1)), abs=.011)
        # Marginal r_i ~ Beta(b, (K-1)*b) for K>1.
        variance = (k - 1) / (k**2 * (b*k + 1))
        tolerance = 5 * np.sqrt(variance / len(draws))
        np.testing.assert_allclose(split.mean(axis=0), 1/k, atol=tolerance)
        if k > 1:
            assert split.var() == pytest.approx(variance, rel=.1)
            assert abs(np.corrcoef(q, split[:, 0])[0, 1]) < .1


def _log_density_in_log_ratios(x, sizes, a, b):
    """Density in (block total, Q, r) coordinates with both Jacobians."""
    blocks = np.split(x, np.cumsum(sizes)[:-1])
    totals = [block.sum() for block in blocks]
    density = np.log(x).sum()  # from log-ratios to physical simplex
    if len(blocks) > 1:
        density += dirichlet.logpdf(totals, [a + (s-1)*b if s > 2 else 2*a for s in sizes])
    for block, total in zip(blocks, totals, strict=True):
        k = len(block) - 1
        q = block[1:].sum() / total
        density += beta.logpdf(q, a, a)
        if k > 1:
            density += dirichlet.logpdf(block[1:] / block[1:].sum(), np.full(k, b))
        density -= k * np.log(total) + (k - 1) * np.log(q)
    return density


@pytest.mark.parametrize("sizes", [(2,), (3,), (6,), (40,), (6, 2, 3)])
@pytest.mark.parametrize("priors,a,b", SHARE_CASES)
def test_proposal_ratio_matches_tree_density(sizes, priors, a, b):
    rng = np.random.default_rng(748)
    alpha = np.concatenate([_problem(1, mult_store(np.ones(s), [1], 1, 0, s-1), priors).alpha
                            for s in sizes])
    current = rng.dirichlet(alpha)
    candidate = np.empty_like(current)
    ratio = kernel._propose_shares(current, candidate, np.empty_like(current),
                                   rng.normal(size=len(current)-1), 0, 1.3, alpha)
    offset = 0
    for size in sizes:
        ratio += kernel._tree_log_ratio(current, candidate, offset, size, alpha)
        offset += size
    expected = (_log_density_in_log_ratios(candidate, sizes, a, b)
                - _log_density_in_log_ratios(current, sizes, a, b))
    assert ratio == pytest.approx(expected, abs=1e-11)


def test_tiny_positive_share_and_underflowed_proposal():
    # One total rounds to one in each case. Its complement still has mass.
    old = np.array([1., 1e-250, 1e-250])
    new = np.array([1e-250, .5, .5])
    expected = .5 * np.log(2e-250)
    assert kernel._tree_log_ratio(old, new, 0, 3, np.full(3, .5)) == pytest.approx(expected)
    ratio = kernel._propose_shares(old, np.empty(3), np.empty(3), np.array([-900., 0.]),
                                   0, 1., np.full(3, .5))
    assert ratio == -np.inf


def _exact_problem(major, counts, priors):
    # All clonal multiplicities have the same normalized row, so a pooled
    # class gives an extra 1/2 per clonal SNV without constraining the clock.
    rows = np.zeros((3, major + 2))
    rows[0, :major] = 1.
    rows[1:, major:] = np.eye(2)
    return _problem(major, mult_store(rows, counts, major, 0, 2), priors, wgd_clock=major == 2)


def _exact_log_z(major, c, n1, n2, a, b):
    return (betaln(n1 + n2 + a, c + a) + betaln(n1 + b, n2 + b)
            - betaln(a, a) - betaln(b, b) - c * np.log(major))


def _check_posterior(shares, c, n1, n2, a, b):
    q = shares[:, 1:].sum(axis=1)
    r = shares[:, 1] / q
    assert q.mean() == pytest.approx((n1 + n2 + a)/(n1 + n2 + c + 2*a), abs=.015)
    assert r.mean() == pytest.approx((n1 + b)/(n1 + n2 + 2*b), abs=.025)
    assert abs(np.corrcoef(q, r)[0, 1]) < .09


@pytest.mark.parametrize("priors,a,b", SHARE_CASES)
def test_no_gain_posterior_and_evidence_match_beta_integrals(priors, a, b):
    counts = (7, 2, 1)
    problem = _exact_problem(1, counts, priors)
    rng = np.random.default_rng(230)
    runs = [route_smc.sample_population(problem, 512, rng) for _ in range(8)]
    observed = logsumexp([r[0] for r in runs]) - np.log(len(runs))
    assert observed == pytest.approx(_exact_log_z(1, *counts, a, b), abs=.04)
    _check_posterior(np.concatenate([r[3] for r in runs]), *counts, a, b)


@pytest.mark.parametrize("priors,a,b", SHARE_CASES)
def test_independent_pooled_posteriors_and_evidence_after_rejuvenation(priors, a, b):
    counts = [(7, 2, 1), (1, 2, 4)]
    problems = [_exact_problem(2, c, priors) for c in counts]
    rng = np.random.default_rng(822)
    pooled = _PooledWGD(problems)
    runs = [route_smc.sample_population(pooled, 512, rng) for _ in range(6)]
    observed = logsumexp([r[0] for r in runs]) - np.log(len(runs))
    assert observed == pytest.approx(sum(_exact_log_z(2, *c, a, b) for c in counts), abs=.06)
    clock, blocks = fit_pooled_wgd(problems, rng)
    for block, c in zip(blocks, counts, strict=True):
        _check_posterior(block, *c, a, b)
    assert abs(np.corrcoef(blocks[0][:, 0], blocks[1][:, 0])[0, 1]) < .09
    assert clock.draws.mean() == pytest.approx(.5, abs=.025)


@pytest.mark.parametrize("peaks", [[.18], [.18, .64]])
@pytest.mark.parametrize("priors,a,b", SHARE_CASES)
def test_mixed_depth_gain_matches_raw_binomial_quadrature(peaks, priors, a, b):
    """Independent Jacobi quadrature over gain time and the two share splits."""
    depth = np.array([14, 14, 14, 38, 38, 38, 38])
    alt = np.array([3, 4, 7, 3, 6, 11, 18])
    counts = np.array([6, 4, 2, 3, 2, 5, 3])
    mutations = pd.DataFrame({
        'Chromosome': '1', 'Segment_ID': 'sim', 'Segment_Start': 0, 'Segment_End': 10_000,
        'Position': np.arange(1, counts.sum() + 1), 'Major_CN': 2, 'Minor_CN': 1,
        'Tumor_Ref_Count': np.repeat(depth - alt, counts), 'Tumor_Alt_Count': np.repeat(alt, counts),
    })
    table = pd.DataFrame({'Cluster': [f'peak{i}' for i in range(len(peaks))], 'Subclone_CCF': peaks})
    segment = Segment(mutations, table, purity=.7, sex='XX', min_mutation_alt_count=3)
    timing = 'jeffreys' if a != b else 'uniform'
    route, = RouteClassifier(2, 1, False, 'No_WGD',
                             priors=replace(priors, gain_timing_prior=timing)).routes.values()
    problem = RouteProblem(route, segment.multiplicity_probabilities, None)

    def grid(shape):
        x, w = roots_jacobi(48, shape - 1, shape - 1)
        return (1 + x)/2, w / w.sum()

    t, wt = grid(.5 if timing == 'jeffreys' else 1.)
    q, wq = grid(a)
    r, wr = grid(b) if len(peaks) == 2 else (np.ones(1), np.ones(1))
    t, q, r = [v.ravel() for v in np.meshgrid(t, q, r, indexing='ij')]
    weights = np.kron(np.kron(wt, wq), wr)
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
