"""Sample one WGD clock from the joint read likelihood of the retained classes."""
from dataclasses import dataclass
import warnings

import numpy as np
from scipy.special import softmax

from gritic import route_smc
from gritic.distributiontools import get_interval_bounds
from gritic.route_inference import ANCESTORS, POPULATIONS, TAIL_PROB, TIMING_TARGET


WGD_DRAW_COUNT = 4096
_MAX_POPULATIONS = 16
_MAX_START_CORRELATION = .08
_PILOT_DRAW_COUNT = 1024
_REJUVENATION_CHECKS = (8, 16, 32, 64, 128, 256)
_CLOCK_PROBS = np.array([.01, .025, .05, .5, .95, .975, .99])
_CLOCK_TAILS = np.array([.01, .025, .05, .5, .05, .025, .01])
_CLOCK_TAIL_SCALE = np.sqrt((TAIL_PROB * (1. - TAIL_PROB)) / (_CLOCK_PROBS * (1. - _CLOCK_PROBS)))


@dataclass
class WGDPosterior:
    draws: np.ndarray
    diagnostics: dict | None = None

    def __post_init__(self):
        self.draws = np.asarray(self.draws, dtype=float)
        if (self.draws.ndim != 1 or not self.draws.size
                or not np.all(np.isfinite(self.draws) & (self.draws >= 0) & (self.draws <= 1))):
            raise ValueError("WGD posterior draws must be a nonempty finite vector on [0, 1]")

    def quantile(self, probability):
        return np.quantile(self.draws, probability)

    def interval(self, spec):
        return get_interval_bounds(self.draws, spec)


class _PooledWGD:
    """A single uniform gain time and independent Dirichlet shares per class.

    Normalizing disjoint blocks of a Dirichlet vector gives independent
    Dirichlet vectors. The auxiliary block totals integrate out under the prior.
    This parameterization uses the route sampler's native Dirichlet moves.
    """
    independent_wgd = False
    variable_wgd = False
    n_gains = 1

    def __init__(self, problems):
        self.problems = tuple(problems)
        if not 1 <= len(self.problems) <= 3 or any(p.n_gains != 1 for p in self.problems):
            raise ValueError("Pooled WGD requires one to three single-gain copy-number classes")
        parameters = [p.alpha for p in self.problems if len(p.alpha) > 1]
        self.alpha = np.concatenate(parameters) if parameters else np.ones(1)
        self.free_gains = self.problems[0].free_gains
        self.chord = self.problems[0].chord

    def draw_prior(self, count, rng):
        shares = (rng.dirichlet(self.alpha, count) if len(self.alpha) > 1
                  else np.ones((count, 1)))
        return rng.random((count, 1)), np.full(count, np.nan), shares

    def class_shares(self, shares):
        offset = 0
        for problem in self.problems:
            size = len(problem.alpha)
            if size == 1:
                yield np.ones((len(shares), 1))
            else:
                block = shares[:, offset:offset + size]
                total = block.sum(axis=1, keepdims=True)
                # The kernel rejects proposals that underflow to zero. Supply
                # finite likelihood inputs during their acceptance evaluation.
                yield np.divide(block, total, where=total > 0, out=np.full_like(block, 1 / size))
                offset += size

    def log_likelihood(self, gains, wgd, shares):
        result = np.zeros(len(gains))
        for problem, block in zip(self.problems, self.class_shares(shares), strict=True):
            result += problem.log_likelihood(gains, wgd, block)
        return result


def _start_correlation(initial, current, cutoffs):
    """Largest absolute start/end correlation for time and its CDF indicators."""
    before = np.column_stack((initial, initial[:, None] <= cutoffs))
    after = np.column_stack((current, current[:, None] <= cutoffs))
    before -= before.mean(axis=0)
    after -= after.mean(axis=0)
    denom = np.linalg.norm(before, axis=0) * np.linalg.norm(after, axis=0)
    if np.any(denom == 0):
        return 1.
    return float(np.max(np.abs(np.sum(before * after, axis=0)) / denom))


def _population_timing_se(populations):
    """Delete each independent SMC population and evaluate tail-equivalent CDF SE at pooled quantiles."""
    logz = np.array([pop[0] for pop in populations])
    lengths = np.array([len(pop[1]) for pop in populations])
    times = np.concatenate([pop[1][:, 0] for pop in populations])
    order = np.argsort(times)
    times = times[order]
    source = np.repeat(np.arange(len(populations)), lengths)[order]
    full_mass = (softmax(logz) / lengths)[source]
    lower_cdf = np.cumsum(full_mass)
    lower_cdf /= lower_cdf[-1]
    rev_cdf = np.cumsum(full_mass[::-1])
    rev_cdf /= rev_cdf[-1]
    last = len(times) - 1
    upper_mask = _CLOCK_PROBS > .5
    cutoffs = np.array([
        times[max(last - int(np.searchsorted(rev_cdf, tail, side="left")), 0)] if is_upper
        else times[min(int(np.searchsorted(lower_cdf, tail, side="left")), last)]
        for is_upper, tail in zip(upper_mask, _CLOCK_TAILS, strict=True)
    ])
    low_idx = np.searchsorted(times, cutoffs, side="right") - 1
    high_idx = np.searchsorted(times, cutoffs, side="left")
    coverages = []
    for i in range(len(populations)):
        leave_out = logz.copy()
        leave_out[i] = -np.inf
        w = (softmax(leave_out) / lengths)[source]
        w /= w.sum()
        cdf = np.cumsum(w)
        upper_cdf = np.cumsum(w[::-1])[::-1]
        low_cov = np.where(low_idx >= 0, cdf[np.maximum(low_idx, 0)], 0.)
        high_cov = np.where(high_idx <= last, upper_cdf[np.minimum(high_idx, last)], 0.)
        coverages.append(np.where(upper_mask, high_cov, low_cov))
    return float(np.max(np.std(coverages, axis=0) * np.sqrt(len(populations) - 1) * _CLOCK_TAIL_SCALE))


def _endpoint_chains(problem, populations, weights, factor, count, checkpoints, rng):
    """Run separately initialized posterior chains, returning one state per chain."""
    origins = rng.choice(len(populations), size=count, p=weights)
    gains = np.empty((count, 1))
    shares = np.empty((count, len(problem.alpha)))
    for i, (_, times, _, fractions) in enumerate(populations):
        chosen = origins == i
        rows = rng.integers(len(times), size=np.count_nonzero(chosen))
        gains[chosen], shares[chosen] = times[rows], fractions[rows]
    initial = gains[:, 0].copy()
    cutoffs = np.quantile(initial, _CLOCK_PROBS)
    wgd = np.full(count, np.nan)
    ll = problem.log_likelihood(gains, wgd, shares)
    free = problem.free_gains(wgd)
    for step in range(1, checkpoints[-1] + 1):
        route_smc._gaussian_move(problem, gains, wgd, shares, ll, 1., factor, free, rng)
        if step in checkpoints:
            correlation = _start_correlation(initial, gains[:, 0], cutoffs)
            if correlation <= _MAX_START_CORRELATION:
                break
    return gains[:, 0].copy(), shares, step, correlation


def _rejuvenate(problem, populations, rng):
    weights = softmax([logz for logz, _, _, _ in populations])
    # Estimate the proposal from the tempered populations and choose the chain
    # length on a separate pilot. The published chains use a fixed kernel and
    # length independent of their starting values and realized trajectories.
    coordinates = np.concatenate([
        route_smc._coordinates(gains, shares) for _, gains, _, shares in populations
    ])
    row_weights = np.concatenate([
        np.full(len(pop[1]), w / len(pop[1])) for w, pop in zip(weights, populations)
    ])
    factor = route_smc._factor(coordinates, row_weights)
    _, _, steps, _ = _endpoint_chains(problem, populations, weights, factor, _PILOT_DRAW_COUNT,
                                      _REJUVENATION_CHECKS, rng)
    return _endpoint_chains(problem, populations, weights, factor, WGD_DRAW_COUNT, (steps,), rng)


def fit_pooled_wgd(problems, rng):
    """Fit a shared clock, returning equal-weight draws and aligned class shares."""
    target = _PooledWGD(problems)
    populations = []
    while len(populations) < _MAX_POPULATIONS:
        for _ in range(POPULATIONS):
            populations.append(route_smc.sample_population(target, ANCESTORS, rng))
        timing_se = _population_timing_se(populations)
        if timing_se <= .75 * TIMING_TARGET:
            break
    times, shares, steps, correlation = _rejuvenate(target, populations, rng)
    diagnostics = dict(ancestors=ANCESTORS, populations=len(populations), draws=len(times),
                       timing_se=timing_se, quantile_probabilities=_CLOCK_PROBS.tolist(),
                       rejuvenation_steps=steps, max_start_correlation=correlation,
                       met=bool(timing_se <= .75 * TIMING_TARGET and correlation <= _MAX_START_CORRELATION))
    if not diagnostics["met"]:
        warnings.warn(f"Pooled WGD SMC precision target unmet: {diagnostics}", RuntimeWarning)
    return WGDPosterior(times, diagnostics), tuple(target.class_shares(shares))
