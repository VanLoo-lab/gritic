"""One likelihood-tempered, waste-free SMC population for a GRITIC route."""
from numbers import Integral

import numpy as np

from gritic import route_smc_numba
from gritic.route_geometry import RouteProblem
from gritic.sampletools import MultProbabilityStore


_CHECKPOINTS = (8, 16, 32, 64)
_MIN_FINAL_CHAIN_STATES = 4096
_ESS_FRACTION = 0.8
_MAX_CORRELATION = 0.35


class UnresolvedRouteFitError(ValueError):
    """Finite work failed to locate support; the route evidence is unknown."""

    status = 'Unresolved_Fit'

    def __init__(self, problem, prior_draws):
        self.route = getattr(problem, 'route', None)
        label = f'route {self.route.short_id}' if self.route is not None else 'SMC fit'
        segment = getattr(getattr(problem, 'mult_probabilities', None), 'segment_id', None)
        if segment is not None:
            label += f' in segment {segment}'
        clocks = getattr(problem, 'wgd_values', ())
        if len(clocks) == 1 and np.isfinite(clocks[0]):
            label += f' at WGD time {clocks[0]:g}'
        super().__init__(f'{self.status} for {label}: {prior_draws} initial prior particles '
                         'including the retry had zero likelihood. Support remains unresolved.')


def _likelihood(problem, gains, wgd, shares):
    values = np.asarray(problem.log_likelihood(gains, wgd, shares), dtype=float)
    if values.shape != (len(gains),) or np.any(np.isnan(values) | np.isposinf(values)):
        raise ValueError("The route must return a finite or negative-infinite log likelihood per particle")
    return values


def _next_beta(beta, ll):
    finite = np.isfinite(ll)
    if not finite.any():
        raise ValueError("All route particles have zero likelihood")
    # Zero-likelihood prior draws have zero weight at every positive power.
    # Use the available support to choose a step, retaining the full prior
    # count in the evidence denominator.
    centered = ll[finite] - np.max(ll[finite])
    target = _ESS_FRACTION * finite.sum()

    def ess(power):
        weights = np.exp((power-beta) * centered)
        return weights.sum()**2 / (weights @ weights)

    if ess(1.0) >= target:
        return 1.0
    low, high = beta, 1.0
    for _ in range(45):
        mid = (low + high) / 2
        if ess(mid) < target:
            high = mid
        else:
            low = mid
    # Always advance by a representable amount at an exceptionally steep step.
    return max((low + high) / 2, np.nextafter(beta, 1.0))


def _parents(weights, m, rng):
    # A permutation prevents systematic resampling from lining up with the
    # time-major storage of repeated and correlated within-chain states.
    perm = rng.permutation(len(weights))
    cdf = np.cumsum(weights[perm])
    cdf /= cdf[-1]
    positions = (np.arange(m) + rng.random()) / m
    return perm[np.minimum(np.searchsorted(cdf, positions, side="right"), len(cdf) - 1)]


def _coordinates(gains, shares):
    logs = np.log(shares)
    return np.column_stack((gains, logs[:, 1:] - logs[:, :1]))


def _factor(coords, weights):
    centered = coords - weights @ coords
    cov = (centered * weights[:, None]).T @ centered
    # Preserve units in the regularization of the mixed time / log-ratio axes.
    variances = cov.diagonal().copy()
    cov *= 0.95
    cov.flat[::len(cov)+1] += 0.05 * variances + 1e-12
    return np.linalg.cholesky(cov)


def _reflect(steps, lower, upper):
    """Reflect signed displacements at one or both ends of each chord."""
    folded = steps.copy()
    outside = (steps < lower) | (steps > upper)
    both = np.flatnonzero(outside & np.isfinite(lower) & np.isfinite(upper))
    width = upper[both] - lower[both]
    folded[both] = 0.0
    moving = both[width > 0]
    width = width[width > 0]
    offset = (steps[moving] - lower[moving]) % (2*width)
    folded[moving] = lower[moving] + np.minimum(offset, 2*width - offset)
    left = (steps < lower) & np.isposinf(upper)
    right = (steps > upper) & np.isneginf(lower)
    folded[left] = 2*lower[left] - steps[left]
    folded[right] = 2*upper[right] - steps[right]
    return folded


def _gaussian_move(problem, gains, wgd, shares, ll, beta, factor, free, rng):
    """Symmetric reflected HnR on a fixed WGD slice, in gain and ALR coordinates."""
    n, dim = len(ll), len(factor)
    if dim == 0:
        return
    normals = rng.standard_normal((n, dim))
    lengths = np.linalg.norm(normals, axis=1, keepdims=True)
    unit = np.divide(normals, lengths, out=np.zeros_like(normals), where=lengths > 0)
    direction = unit @ factor.T
    gain_direction = direction[:, :problem.n_gains]
    step = 2.38 * rng.standard_normal(n)
    if problem.n_gains:
        # At WGD=0 or 1 an entire pre/post-WGD axis can be deterministic.
        # Symmetric directions in the remaining subspace still move.
        gain_direction *= free
        lower, upper = problem.chord(gains, wgd, gain_direction)
        step = _reflect(step, lower, upper)
    candidate = gains + step[:, None] * gain_direction

    if shares.shape[1] > 1:
        log_shares = np.log(shares)
        alr = log_shares[:, 1:] - log_shares[:, :1]
        proposed = alr + step[:, None] * direction[:, problem.n_gains:]
        logits = np.column_stack((np.zeros(n), proposed))
        peak = np.max(logits, axis=1, keepdims=True)
        log_new = logits - (peak + np.log(np.exp(logits - peak).sum(axis=1, keepdims=True)))
        proposed_shares = np.exp(log_new)
        # Multiplying the Dirichlet density by the ALR Jacobian increments
        # each power by one. Uniform timing density cancels on this WGD slice.
        ratio = (log_new - log_shares) @ problem.alpha
        ratio[np.any(proposed_shares == 0, axis=1)] = -np.inf
    else:
        proposed_shares = shares
        ratio = 0.0

    new_ll = _likelihood(problem, candidate, wgd, proposed_shares)
    take = np.log(rng.random(n)) < beta*(new_ll-ll) + ratio
    gains[take] = candidate[take]
    if shares.shape[1] > 1:
        shares[take] = proposed_shares[take]
    ll[take] = new_ll[take]


def _timing_refresh(problem, gains, wgd, shares, ll, beta, rng):
    """Independence MH from the joint timing and empirical WGD prior."""
    candidate, new_wgd, _ = problem.draw_prior(len(ll), rng)
    new_ll = _likelihood(problem, candidate, new_wgd, shares)
    # Both the empirical atom probabilities and each slice's volume cancel.
    # Clone shares are held fixed even when the WGD atom changes.
    take = np.log(rng.random(len(ll))) < beta * (new_ll-ll)
    gains[take], wgd[take], ll[take] = candidate[take], new_wgd[take], new_ll[take]


def _wgd_move(problem, gains, wgd, shares, ll, beta, scale, rng):
    """Move on the sorted empirical WGD atoms at fixed gain times and shares."""
    atoms = problem.wgd_values
    current = np.searchsorted(atoms, wgd)
    proposed = current + np.rint(scale * rng.standard_normal(len(wgd))).astype(int)
    # Reject out-of-range jumps to keep the proposal symmetric at the edges.
    rows = np.flatnonzero((proposed >= 0) & (proposed < len(atoms)) & (proposed != current))
    if not rows.size:
        return
    old, new = current[rows], proposed[rows]
    log_volume = problem.wgd_log_volumes
    # An endpoint that pins gains has a lower-dimensional conditional prior.
    # The joint prior refresh can enter and leave these slices.
    valid = (np.isfinite(log_volume[old]) & np.isfinite(log_volume[new])
             & problem.wgd_feasible(gains[rows], atoms[new]))
    rows, old, new = rows[valid], old[valid], new[valid]
    if not rows.size:
        return
    new_ll = _likelihood(problem, gains[rows], atoms[new], shares[rows])
    # At fixed gains the joint prior density is the atom mass divided by
    # the volume of its feasible gain region.
    mass = problem.wgd_probs
    ratio = (beta * (new_ll - ll[rows]) + np.log(mass[new] / mass[old])
             + (log_volume[old] - log_volume[new]))
    take = np.log(rng.random(len(rows))) < ratio
    wgd[rows[take]], ll[rows[take]] = atoms[new[take]], new_ll[take]


def _features(gains, wgd, shares, ll, update_wgd):
    coords = _coordinates(gains, shares)
    if update_wgd:
        return np.column_stack((coords, wgd, ll))
    return np.column_stack((coords, ll))


def _decorrelated(origin, current):
    # Ignore structurally constant axes (fixed WGD and uninformative
    # likelihoods are possible). A changing axis degenerate at only one end
    # provides no estimate of the correlation.
    flat_before = np.ptp(origin, axis=0) == 0
    flat_after = np.ptp(current, axis=0) == 0
    if np.any(flat_before != flat_after):
        return False
    active = ~flat_before
    if not np.any(active):
        return True
    before, after = origin[:, active], current[:, active]
    before = before - before.mean(axis=0)
    after = after - after.mean(axis=0)
    denominator = np.linalg.norm(before, axis=0) * np.linalg.norm(after, axis=0)
    return np.all(np.abs((before*after).sum(axis=0)) <= _MAX_CORRELATION * denominator)


def _stage(problem, population, weights, beta, ancestors, rng):
    gains, wgd, shares, ll = population
    coords = _coordinates(gains, shares)
    factor = _factor(coords, weights) if coords.shape[1] else np.empty((0, 0))
    update_wgd = problem.variable_wgd and not problem.independent_wgd
    # On a route without independent gains the timing refresh already moves WGD alone.
    move_wgd_at_fixed_gains = update_wgd and problem.n_gains > 0
    if move_wgd_at_fixed_gains:
        # Freeze the rank-space proposal width for all chains at this power.
        ranks = np.searchsorted(problem.wgd_values, wgd)
        rank_variance = weights @ (ranks - weights @ ranks)**2
        wgd_scale = max(1.0, 2.38 * np.sqrt(rank_variance))
    parents = _parents(weights, ancestors, rng)
    gains, wgd, shares, ll = [part[parents] for part in population]
    origin = _features(gains, wgd, shares, ll, update_wgd)
    free = problem.free_gains(wgd)

    # The next tempering stage uses the whole waste-free trajectory. At the
    # posterior temperature only the last position of each chain is retained.
    paths = [] if beta == 1. else [
        np.empty((_CHECKPOINTS[-1], *a.shape), dtype=a.dtype) for a in (gains, wgd, shares, ll)
    ]
    for step in range(_CHECKPOINTS[-1]):
        if step:
            if update_wgd and (not len(factor) or step % 5 == 0):
                _timing_refresh(problem, gains, wgd, shares, ll, beta, rng)
                free = problem.free_gains(wgd)
            elif move_wgd_at_fixed_gains and step % 5 == 2:
                _wgd_move(problem, gains, wgd, shares, ll, beta, wgd_scale, rng)
            else:
                _gaussian_move(problem, gains, wgd, shares, ll, beta, factor, free, rng)
        for path, value in zip(paths, (gains, wgd, shares, ll)):
            path[step] = value
        count = step + 1
        if count in _CHECKPOINTS and (beta < 1 or count*ancestors >= _MIN_FINAL_CHAIN_STATES):
            if _decorrelated(origin, _features(gains, wgd, shares, ll, update_wgd)):
                break
    if beta == 1.:
        return gains, wgd, shares, ll
    return tuple(path[:count].reshape((count*ancestors, *path.shape[2:])) for path in paths)


def _initial_particles(problem, size, rng):
    gains, wgd, shares = problem.draw_prior(size, rng)
    if np.any(shares <= 0) or not np.isfinite(shares).all():
        raise ValueError("Route prior clone shares must be positive and finite")
    return gains, wgd, shares, _likelihood(problem, gains, wgd, shares)


def _is_compilable_route(problem):
    return (
        type(problem) is RouteProblem
        and isinstance(problem.mult_probabilities, MultProbabilityStore)
        and 'log_likelihood' not in problem.__dict__
        and 'draw_prior' not in problem.__dict__
        and 'free_gains' not in problem.__dict__
        and 'chord' not in problem.__dict__
        and 'wgd_feasible' not in problem.__dict__
    )


def _is_compilable_pooled(problem):
    return (
        type(problem).__name__ == '_PooledWGD'
        and type(problem).__module__ == 'gritic.wgd_posterior'
        and 'log_likelihood' not in problem.__dict__
        and 'draw_prior' not in problem.__dict__
        and all(_is_compilable_route(child) for child in problem.problems)
    )


def _helpers_unpatched():
    return (
        _stage is _ORIG_STAGE
        and _gaussian_move is _ORIG_GAUSSIAN_MOVE
        and _wgd_move is _ORIG_WGD_MOVE
        and _timing_refresh is _ORIG_TIMING_REFRESH
    )


def get_compiled_target(problem):
    """Return a cached Numba target for a native problem, or None for custom/patched calls."""
    if not _helpers_unpatched():
        return None
    if _is_compilable_route(problem):
        target = getattr(problem, '_numba_target', None)
        if target is None:
            target = route_smc_numba.build_route_target(problem)
            problem._numba_target = target
        return ('route', target)
    if _is_compilable_pooled(problem):
        target = getattr(problem, '_numba_target', None)
        if target is None:
            target = route_smc_numba.build_pooled_wgd_target(problem)
            problem._numba_target = target
        return ('pooled', target)
    return None


def sample_population(problem, ancestors, rng):
    """Return (log evidence, gain times, WGD times, clone shares) for one run.

    Each row of the three posterior arrays is one equally weighted joint draw.
    Each of the M final chains contributes its endpoint. Intermediate temperatures
    retain parents and every accepted or rejected step for the next SMC stage.
    """
    if isinstance(ancestors, bool) or not isinstance(ancestors, Integral) or ancestors < 64:
        raise ValueError("At least 64 integer ancestors are required for the minimum final-stage chain budget")
    compiled = get_compiled_target(problem)
    if compiled is not None:
        kind, target = compiled
        if kind == 'route':
            return route_smc_numba.sample_route_population_compiled(
                problem, target, ancestors, rng, UnresolvedRouteFitError,
            )
        return route_smc_numba.sample_pooled_wgd_population_compiled(
            problem, target, ancestors, rng, UnresolvedRouteFitError,
        )
    half = 8 * ancestors
    gains, wgd, shares, ll = _initial_particles(problem, 2 * half, rng)
    beta = logz = 0.0
    if not np.isfinite(ll[:half]).any():
        # The two independent prior batches each represent half the prior
        # mass in the Monte Carlo estimate. Expand the second batch based
        # only on the first; discarding the failed batch's weight would
        # inflate evidence for routes with sparse support.
        gains, wgd, shares, ll = (
            np.concatenate((old[half:], new))
            for old, new in zip((gains, wgd, shares, ll), _initial_particles(problem, 7 * half, rng))
        )
        logz = -np.log(2.)
        if not np.isfinite(ll).any():
            raise UnresolvedRouteFitError(problem, 9 * half)
    while beta < 1.0:
        next_beta = _next_beta(beta, ll)
        increment = (next_beta-beta) * ll
        # Shift first, so normalizing very negative likelihoods retains the
        # small log-mean correction and produces weights that sum to one.
        shift = np.max(increment)
        weights = np.exp(increment-shift)
        total = weights.sum()
        logz += shift + np.log(total/len(weights))
        gains, wgd, shares, ll = _stage(
            problem, (gains, wgd, shares, ll), weights/total, next_beta, ancestors, rng,
        )
        beta = next_beta
    if problem.independent_wgd:
        # Without a marked WGD node, the likelihood and feasible gain region
        # do not depend on the WGD atom. Its posterior is exactly its empirical
        # prior, independently of each terminal gain/share row.
        wgd = rng.choice(problem.wgd_values, size=len(gains), p=problem.wgd_probs)
    return float(logz), gains, wgd, shares


_ORIG_STAGE = _stage
_ORIG_GAUSSIAN_MOVE = _gaussian_move
_ORIG_WGD_MOVE = _wgd_move
_ORIG_TIMING_REFRESH = _timing_refresh
_ORIG_SAMPLE_POPULATION = sample_population
