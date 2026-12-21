"""Sample one WGD clock from the joint read likelihood of the retained classes."""
from dataclasses import dataclass
import warnings

import numpy as np

from gritic import route_smc, route_smc_numba, validation
from gritic.distributiontools import get_interval_bounds
from gritic.precisionio import DEFAULT_ESS_FRACTION
from gritic.route_inference import (
    ANCESTORS, INITIAL_POPULATIONS, POSTERIOR_DRAW_COUNT, TAIL_PROB, TIMING_TARGET,
    populations_needed, select_population_rows,
)


_MAX_START_CORRELATION = .08
_PILOT_DRAW_COUNT = 1024
_CHAIN_BLOCK_SIZE = 64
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
    """A single clock and independent Dirichlet-tree shares per class.

    The pooled simplex uses auxiliary class totals from the base Dirichlet.
    Only the normalized shares within a class enter its read likelihood.
    Classes without subclones need no share coordinates.
    """
    def __init__(self, problems):
        self.problems = tuple(problems)
        if not 1 <= len(self.problems) <= 3 or any(p.n_gains != 1 for p in self.problems):
            raise ValueError("Pooled WGD requires one to three single-gain copy-number classes")
        self.jeffreys_timing = self.problems[0].jeffreys_timing
        if any(p.jeffreys_timing != self.jeffreys_timing for p in self.problems):
            raise ValueError("Pooled WGD classes must share one timing prior")
        parameters = [p.alpha for p in self.problems if len(p.alpha) > 1]
        self.alpha = np.concatenate(parameters) if parameters else np.ones(1)

    def class_shares(self, shares):
        offset = 0
        for problem in self.problems:
            size = len(problem.alpha)
            if size == 1:
                yield np.ones((len(shares), 1))
            else:
                block = shares[:, offset:offset + size]
                total = block.sum(axis=1, keepdims=True)
                if not np.all(np.isfinite(total) & (total > 0.0)):
                    raise ValueError('Invalid pooled class mass')
                yield block / total
                offset += size


def _coordinates(gains, shares):
    """Gain times and share log-ratios, the space the chains move in."""
    logs = np.log(shares)
    return np.column_stack((gains, logs[:, 1:] - logs[:, :1]))


def _factor(coords):
    centered = coords - coords.mean(axis=0)
    cov = (centered.T @ centered) / len(coords)
    # Keep the estimated correlations: a class's two share log-ratios can be almost
    # perfectly correlated, and damping them makes most proposals overshoot. The small
    # per-axis term only keeps the Cholesky factor defined for collinear or fixed axes.
    cov.flat[::len(cov)+1] += 1e-6 * cov.diagonal() + 1e-12
    return np.linalg.cholesky(cov)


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


def _population_timing_se(times, origins, population_count):
    """Delete each source population from the full set of equal-weight rejuvenated draws."""
    counts = np.bincount(origins, minlength=population_count)
    remaining = len(times) - counts
    if np.any(remaining == 0):
        return np.inf
    upper = _CLOCK_PROBS > .5
    ranks = np.ceil(len(times) * _CLOCK_TAILS).astype(int)
    cutoffs = np.sort(times)[np.where(upper, len(times) - ranks, ranks - 1)]
    coverages = np.empty((population_count, len(cutoffs)))
    for column, cutoff in enumerate(cutoffs):
        in_tail = times >= cutoff if upper[column] else times <= cutoff
        tail_counts = np.bincount(origins[in_tail], minlength=population_count)
        coverages[:, column] = (tail_counts.sum() - tail_counts) / remaining
    return float(np.max(np.std(coverages, axis=0) * np.sqrt(population_count - 1) * _CLOCK_TAIL_SCALE))


def _endpoint_chains(problem, populations, factor, count, checkpoints, rng):
    """Start each chain from a terminal SMC row and retain its population identity."""
    ids = select_population_rows([len(p[1]) for p in populations], count, rng)
    origins = np.repeat(np.arange(len(populations)), [len(rows) for rows in ids])
    order = rng.permutation(len(origins))
    gains = np.concatenate([p[1][rows] for p, rows in zip(populations, ids, strict=True)])[order]
    shares = np.concatenate([p[3][rows] for p, rows in zip(populations, ids, strict=True)])[order]
    initial = gains[:, 0].copy()
    cutoffs = np.quantile(initial, _CLOCK_PROBS)
    pooled_target = route_smc.compiled_target(problem)
    gains = np.ascontiguousarray(gains, dtype=np.float64)
    shares = np.ascontiguousarray(shares, dtype=np.float64)
    ll = route_smc_numba.eval_pooled_ll_compiled(pooled_target, gains, shares)
    blocks = [(start, min(start + _CHAIN_BLOCK_SIZE, len(gains)))
              for start in range(0, len(gains), _CHAIN_BLOCK_SIZE)]
    block_rngs = route_smc_numba.spawn_rngs(rng, len(blocks))
    parallel = route_smc_numba.get_num_threads() > 1 and len(blocks) > 1
    prev_step = 0
    with route_smc_numba.thread_pool(
        min(route_smc_numba.get_num_threads(), len(blocks)) if parallel else 1
    ) as executor:
        for checkpoint in checkpoints:
            delta = checkpoint - prev_step
            if executor is not None:
                futures = [
                    executor.submit(
                        route_smc_numba.advance_pooled_chains_compiled,
                        problem, pooled_target,
                        gains[lo:hi], shares[lo:hi], ll[lo:hi],
                        factor, delta, block_rng, route_smc.UnresolvedRouteFitError,
                    )
                    for (lo, hi), block_rng in zip(blocks, block_rngs, strict=True)
                ]
                for future in futures:
                    future.result()
            else:
                for (lo, hi), block_rng in zip(blocks, block_rngs, strict=True):
                    route_smc_numba.advance_pooled_chains_compiled(
                        problem, pooled_target,
                        gains[lo:hi], shares[lo:hi], ll[lo:hi],
                        factor, delta, block_rng, route_smc.UnresolvedRouteFitError,
                    )
            prev_step = checkpoint
            correlation = _start_correlation(initial, gains[:, 0], cutoffs)
            if correlation <= _MAX_START_CORRELATION:
                break
    return gains[:, 0].copy(), shares, origins[order], prev_step, correlation


def _rejuvenate(problem, populations, rng):
    # Choose the chain length on a separate pilot, then advance every endpoint for the jackknife.
    coordinates = np.concatenate([
        _coordinates(gains, shares) for _, gains, _, shares in populations
    ])
    if problem.jeffreys_timing:
        coordinates[:, 0] = route_smc_numba.jeffreys_cdf(coordinates[:, 0])
    factor = _factor(coordinates)
    _, _, _, steps, _ = _endpoint_chains(problem, populations, factor, _PILOT_DRAW_COUNT,
                                         _REJUVENATION_CHECKS, rng)
    return _endpoint_chains(problem, populations, factor, len(coordinates), (steps,), rng)


def fit_pooled_wgd(problems, rng, *, ess_fraction=DEFAULT_ESS_FRACTION):
    """Fit a shared clock, returning equal-weight draws and aligned class shares."""
    ess_fraction = validation.validate_ess_fraction(ess_fraction)
    target = _PooledWGD(problems)
    for index, problem in enumerate(target.problems):
        if problem.has_empty_detection_support():
            raise ValueError(f"Pooled WGD class {index} has zero read support")
    pooled_target = route_smc.compiled_target(target)
    route_smc_numba.ensure_pooled_kernels_compiled()
    populations = []
    timing_target = TIMING_TARGET
    wanted = INITIAL_POPULATIONS
    with route_smc_numba.thread_pool() as executor:
        while len(populations) < wanted:
            needed = wanted - len(populations)
            pop_rngs = route_smc_numba.spawn_rngs(rng, needed)
            populations.extend(route_smc_numba.sample_pooled_wgd_batch_compiled(
                target, pooled_target, ANCESTORS, pop_rngs, route_smc.UnresolvedRouteFitError,
                executor=executor, ess_fraction=ess_fraction,
            ))
            times, shares, origins, steps, correlation = _rejuvenate(target, populations, rng)
            timing_se = _population_timing_se(times, origins, len(populations))
            wanted = populations_needed(timing_se / timing_target, len(populations))
    precision_draws = len(times)
    if precision_draws > POSTERIOR_DRAW_COUNT:
        keep = rng.choice(precision_draws, size=POSTERIOR_DRAW_COUNT, replace=False)
        times, shares = times[keep], shares[keep]
    diagnostics = dict(ancestors=ANCESTORS, populations=len(populations), draws=len(times),
                       precision_draws=precision_draws,
                       timing_se=timing_se, timing_quantities=['wgd_time'], clone_share_precision_assessed=False,
                       quantile_probabilities=_CLOCK_PROBS.tolist(),
                       rejuvenation_steps=steps, max_start_correlation=correlation,
                       met=bool(timing_se <= timing_target and correlation <= _MAX_START_CORRELATION))
    if not diagnostics["met"]:
        warnings.warn(f"Pooled WGD SMC precision target unmet: {diagnostics}", RuntimeWarning)
    if np.all(np.isfinite(times) & (times >= -1e-12) & (times <= 1.0 + 1e-12)):
        times = np.clip(times, 0.0, 1.0)
    return WGDPosterior(times, diagnostics), tuple(target.class_shares(shares))
