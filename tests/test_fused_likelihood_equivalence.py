"""Conditional count probabilities independently checked against enumeration."""
import numpy as np
import pytest
from scipy.special import logsumexp
from scipy.stats import binom

from gritic import route_smc_numba as kernel
from gritic.sampletools import PhaseData, log_binomial_tails


def _compiled(phase, states):
    # A block with only clonal multiplicities is enough to exercise the two
    # weighted reductions for arbitrary physical mixtures.
    width = states.shape[1]
    target = kernel._pack_phase(phase, width)
    buffer = np.empty(width)
    return np.array([kernel._phase_log_likelihood(
        state, 0, width, np.ones(1), 1, target, buffer,
    ) for state in states])


@pytest.mark.parametrize("depth,k", [(7, 0), (7, 3), (7, 7)])
def test_conditional_pmf_has_unit_mass_and_matches_truncated_emissions(depth, k):
    p = np.array([0., .04, .35, 1.])
    states = np.array([[.15, .6, .2, .05], [.2, .01, .79, 0.]])
    counts = np.arange(k, depth + 1)
    emissions = binom.pmf(counts[:, None], depth, p)
    passing = emissions.sum(axis=0)
    supported = passing > 0
    detected = states[:, supported] * passing[supported]
    detected /= detected.sum(axis=1, keepdims=True)
    expected = detected @ (emissions[:, supported] / passing[supported]).T

    log_tails = log_binomial_tails([depth], p, k)
    probabilities = []
    for count in counts:
        raw = binom.logpmf(count, depth, p)
        row_constant = logsumexp(raw)
        phase = PhaseData((raw - row_constant)[None, :], [1], log_tails, [1])
        actual = _compiled(phase, states)
        np.testing.assert_allclose(actual, phase.log_likelihood(states), atol=1e-13)
        probabilities.append(np.exp(actual + row_constant))
    np.testing.assert_allclose(np.array(probabilities).T, expected, atol=1e-14)
    np.testing.assert_allclose(np.sum(probabilities, axis=0), 1., atol=1e-14)


@pytest.mark.parametrize('width', [1, 2, 3, 4, 7, 40])
def test_grouped_conditional_score_matches_per_read_evaluation(width):
    rng = np.random.default_rng(2197)
    p = np.linspace(.025, .65, width)
    weights = np.array([4, 7, 11, 3])
    depths = np.array([10, 10, 37, 37])
    alt = np.array([3, 7, 4, 15])
    rows = binom.logpmf(alt[:, None], depths[:, None], p)
    constants = logsumexp(rows, axis=1)
    phase = PhaseData(rows - constants[:, None], weights, log_binomial_tails([10, 37], p, 3), [11, 14])
    states = rng.dirichlet(np.full(width, .5), size=127)
    states[:width] = np.eye(width)

    # Reference expands repeated observations, retaining the absolute binomial
    # evidence and using each observed depth in its own denominator.
    raw = np.exp(np.repeat(rows, weights, axis=0))
    tails = binom.sf(2, np.repeat(depths, weights)[:, None], p)
    expected = np.log((states @ raw.T) / (states @ tails.T)).sum(axis=1)
    offset = constants @ weights
    for actual in (_compiled(phase, states), phase.log_likelihood(states)):
        np.testing.assert_allclose(actual + offset, expected, rtol=1e-13, atol=1e-12)


def test_underflow_does_not_create_or_destroy_support():
    # k=n leaves one observable outcome. Its conditional probability is
    # exactly 1 even for a state with survival below the float64 range.
    p = np.array([0., 1.e-120, 2.e-120, 1.])
    log_tails = log_binomial_tails([4], p, 4)
    np.testing.assert_allclose(log_tails[0, 1:3], 4 * np.log(p[1:3]))
    raw = binom.logpmf(4, 4, p)
    phase = PhaseData((raw - logsumexp(raw))[None, :], [1], log_tails, [1])
    states = np.array([[1., 0., 0., 0.], [0., .7, .3, 0.], [0., .5, .5, 0.]])
    for actual in (_compiled(phase, states), phase.log_likelihood(states)):
        np.testing.assert_allclose(actual, [-np.inf, 0., 0.], atol=1e-12)


def test_impossible_count_and_impossible_depth_each_exclude_particle():
    # At p=1 the threshold is certain, but ALT < depth is impossible.
    states = np.eye(3)
    phase = PhaseData([[-np.inf, 0., -np.inf]], [2], [[-np.inf, -.7, 0.]], [2])
    for actual in (_compiled(phase, states), phase.log_likelihood(states)):
        np.testing.assert_allclose(actual, [-np.inf, 1.4, -np.inf])


def test_malformed_inputs_are_not_silently_dropped():
    with pytest.raises(ValueError, match='grouped read likelihood must sum to one'):
        PhaseData(np.log([[.1, .2]]), [2], [[0., 0.]], [2])
    with pytest.raises(ValueError, match='same SNVs'):
        PhaseData(np.log([[.7, .3]]), [2], [[0., 0.]], [1])
