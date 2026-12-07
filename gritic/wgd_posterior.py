"""Sample one WGD clock from the joint read likelihood of the retained classes."""
from dataclasses import dataclass
import warnings

import numpy as np

from gritic import route_smc, route_smc_numba
from gritic.distributiontools import get_interval_bounds
from gritic.route_inference import (
    ANCESTORS, INITIAL_POPULATIONS, POSTERIOR_DRAW_COUNT, TAIL_PROB, TIMING_TARGET, populations_needed,
    select_population_rows,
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


def _population_timing_se(times, origins, population_count):
    """Delete each source population from the equal-weight draws used for the published clock."""
    remaining = len(times) - np.bincount(origins, minlength=population_count)
    if np.any(remaining == 0):
        return np.inf
    ordered = np.sort(times)
    ranks = np.ceil(len(times) * _CLOCK_TAILS).astype(int)
    upper = _CLOCK_PROBS > .5
    cutoffs = ordered[np.where(upper, len(times) - ranks, ranks - 1)]
    coverages = np.empty((population_count, len(cutoffs)))
    for column, cutoff in enumerate(cutoffs):
        in_tail = times >= cutoff if upper[column] else times <= cutoff
        omitted = np.bincount(origins[in_tail], minlength=population_count)
        coverages[:, column] = (in_tail.sum() - omitted) / remaining
    return float(np.max(np.std(coverages, axis=0) * np.sqrt(population_count - 1) * _CLOCK_TAIL_SCALE))


def _endpoint_chains(problem, populations, factor, count, checkpoints, rng):
    """Start each chain from a distinct terminal SMC row and retain its population identity."""
    ids = select_population_rows([len(p[1]) for p in populations], count, rng)
    origins = np.repeat(np.arange(len(populations)), [len(rows) for rows in ids])
    order = rng.permutation(len(origins))
    gains = np.concatenate([p[1][rows] for p, rows in zip(populations, ids, strict=True)])[order]
    shares = np.concatenate([p[3][rows] for p, rows in zip(populations, ids, strict=True)])[order]
    initial = gains[:, 0].copy()
    cutoffs = np.quantile(initial, _CLOCK_PROBS)
    compiled = route_smc.get_compiled_target(problem)
    if compiled is not None and compiled[0] == 'pooled':
        pooled_target = compiled[1]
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

    wgd = np.full(len(gains), np.nan)
    ll = problem.log_likelihood(gains, wgd, shares)
    free = problem.free_gains(wgd)
    for step in range(1, checkpoints[-1] + 1):
        route_smc._gaussian_move(problem, gains, wgd, shares, ll, 1., factor, free, rng)
        if step in checkpoints:
            correlation = _start_correlation(initial, gains[:, 0], cutoffs)
            if correlation <= _MAX_START_CORRELATION:
                break
    return gains[:, 0].copy(), shares, origins[order], step, correlation


def _rejuvenate(problem, populations, rng):
    # Estimate the proposal from the tempered populations and choose the chain
    # length on a separate pilot. The published chains use a fixed kernel and
    # length independent of their starting values and realized trajectories.
    coordinates = np.concatenate([
        route_smc._coordinates(gains, shares) for _, gains, _, shares in populations
    ])
    row_weights = np.full(len(coordinates), 1. / len(coordinates))
    factor = route_smc._factor(coordinates, row_weights)
    _, _, _, steps, _ = _endpoint_chains(problem, populations, factor, _PILOT_DRAW_COUNT,
                                         _REJUVENATION_CHECKS, rng)
    return _endpoint_chains(problem, populations, factor, POSTERIOR_DRAW_COUNT, (steps,), rng)


def fit_pooled_wgd(problems, rng):
    """Fit a shared clock, returning equal-weight draws and aligned class shares."""
    target = _PooledWGD(problems)
    compiled = (
        route_smc.get_compiled_target(target)
        if route_smc.sample_population is route_smc._ORIG_SAMPLE_POPULATION
        else None
    )
    use_compiled_batch = compiled is not None and compiled[0] == 'pooled'
    if use_compiled_batch:
        route_smc_numba.ensure_pooled_kernels_compiled()
    populations = []
    timing_target = .75 * TIMING_TARGET
    wanted = INITIAL_POPULATIONS
    with route_smc_numba.thread_pool(None if use_compiled_batch else 1) as executor:
        while len(populations) < wanted:
            needed = wanted - len(populations)
            pop_rngs = route_smc_numba.spawn_rngs(rng, needed)
            if use_compiled_batch:
                populations.extend(
                    route_smc_numba.sample_pooled_wgd_batch_compiled(
                        target, compiled[1], ANCESTORS, pop_rngs,
                        route_smc.UnresolvedRouteFitError, executor=executor,
                    )
                )
            else:
                for pop_rng in pop_rngs:
                    populations.append(route_smc.sample_population(target, ANCESTORS, pop_rng))
            times, shares, origins, steps, correlation = _rejuvenate(target, populations, rng)
            timing_se = _population_timing_se(times, origins, len(populations))
            wanted = populations_needed(timing_se / timing_target, len(populations))
    diagnostics = dict(ancestors=ANCESTORS, populations=len(populations), draws=len(times),
                       timing_se=timing_se, quantile_probabilities=_CLOCK_PROBS.tolist(),
                       rejuvenation_steps=steps, max_start_correlation=correlation,
                       met=bool(timing_se <= timing_target and correlation <= _MAX_START_CORRELATION))
    if not diagnostics["met"]:
        warnings.warn(f"Pooled WGD SMC precision target unmet: {diagnostics}", RuntimeWarning)
    return WGDPosterior(times, diagnostics), tuple(target.class_shares(shares))
