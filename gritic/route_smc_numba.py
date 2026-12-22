"""Compiled, GIL-free Numba kernels for GRITIC's waste-free SMC samplers."""
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from contextlib import contextmanager
from contextvars import ContextVar
import math
from numbers import Integral
import os
import threading
from typing import NamedTuple
import warnings

import numba
from numba import njit
import numpy as np

from gritic.precisionio import DEFAULT_ESS_FRACTION
from gritic.validation import validate_ess_fraction


def _resolve_disk_cache():
    """Return whether Numba disk caching can write to a cache locator."""
    if os.environ.get('GRITIC_NUMBA_CACHE') == '0':
        return False
    from numba.core.caching import FunctionCache

    def _probe():
        return None

    try:
        FunctionCache(_probe)
    except RuntimeError as exc:
        if 'no locator available' not in str(exc):
            raise
        warnings.warn(
            'Numba disk cache disabled because neither the package directory '
            "nor Numba's user cache directory is writable.",
            RuntimeWarning,
            stacklevel=2,
        )
        return False
    return True


DISK_CACHE = _resolve_disk_cache()
MULT_NEGATIVE_TOLERANCE = 1e-12

_CHECKPOINT_0 = 8
_CHECKPOINT_1 = 16
_CHECKPOINT_2 = 32
_CHECKPOINT_3 = 64
_CHECKPOINTS = (_CHECKPOINT_0, _CHECKPOINT_1, _CHECKPOINT_2, _CHECKPOINT_3)
_MIN_ANCESTORS = 64
_MAX_STAGES = 1000
_MAX_CORRELATION = 0.35
_POOLED_CHAIN_BLOCK_SIZE = 64
# Gain times are measured on the unit interval. Allow a few rounded operations
# in forming the chord endpoint and the final displacement.
GAIN_TIME_ROUNDOFF = 8 * np.finfo(np.float64).eps

_STATUS_OK = 0
_STATUS_NONFINITE_SHARES = 1
_STATUS_INVALID_LL = 2
_STATUS_UNRESOLVED = 3
_STATUS_ALL_ZERO_LL = 4
_STATUS_STAGE_LIMIT = 5

def _ro(array, dtype):
    contiguous = np.ascontiguousarray(array, dtype=dtype)
    view = contiguous.view()
    view.flags.writeable = False
    return view


_EMPTY_2D = _ro(np.empty((0, 0), dtype=np.float64), np.float64)
_EMPTY_1D_F = _ro(np.empty(0, dtype=np.float64), np.float64)
_EMPTY_1D_I = _ro(np.empty(0, dtype=np.int64), np.int64)

_COMPILE_LOCK = threading.Lock()
_ROUTE_COMPILED = False
_POOLED_COMPILED = False
_ACTIVE_EXECUTOR = ContextVar('gritic_smc_executor', default=None)


@numba.extending.register_jitable
def jeffreys_cdf(t):
    """Beta(1/2, 1/2) CDF, retaining precision near both endpoints."""
    return (2.0 / math.pi) * np.arctan2(np.sqrt(t), np.sqrt(1.0 - t))


@numba.extending.register_jitable
def jeffreys_quantile(u):
    return np.sin((math.pi / 2.0) * u) ** 2


class PhaseTarget(NamedTuple):
    """Read groups and depth groups on the same admissible states."""

    probabilities: np.ndarray
    log_probabilities: np.ndarray
    weights: np.ndarray
    tails: np.ndarray
    log_tails: np.ndarray
    depth_weights: np.ndarray


class RouteTarget(NamedTuple):
    """Contiguous numeric representation of one RouteProblem for Numba."""

    n_nodes: int
    n_gains: int
    major_cn: int
    minor_cn: int
    n_clones: int
    variable_wgd: bool
    independent_wgd: bool
    has_wgd_nodes: bool
    jeffreys_timing: bool
    gain_nodes: np.ndarray
    wgd_nodes: np.ndarray
    children: np.ndarray
    child_parents: np.ndarray
    gain_parents: np.ndarray
    before_wgd: np.ndarray
    after_wgd: np.ndarray
    timing_rows: np.ndarray
    timing_cols: np.ndarray
    timing_vals: np.ndarray
    period_slopes: np.ndarray
    cuts: np.ndarray
    subtree_sizes: np.ndarray
    cut_counts: np.ndarray
    group_volumes: np.ndarray
    within_group_offsets: np.ndarray
    within_group_cuts: np.ndarray
    within_group_cdfs: np.ndarray
    wgd_values: np.ndarray
    wgd_probs: np.ndarray
    wgd_cdf: np.ndarray
    wgd_log_volumes: np.ndarray
    alpha: np.ndarray
    non_phased: PhaseTarget
    major: PhaseTarget
    minor: PhaseTarget


class PooledWGDTarget(NamedTuple):
    """Contiguous numeric representation of one _PooledWGD problem for Numba."""

    n_classes: int
    alpha: np.ndarray
    class_share_offsets: np.ndarray
    class_share_lengths: np.ndarray
    target0: RouteTarget
    target1: RouteTarget
    target2: RouteTarget


def _pack_phase(phase, n_states):
    if phase is None:
        return PhaseTarget(_EMPTY_2D, _EMPTY_2D, _EMPTY_1D_I, _EMPTY_2D, _EMPTY_2D, _EMPTY_1D_I)
    if phase.probabilities.shape[1] != n_states or phase.tails.shape[1] != n_states:
        raise ValueError('Phase state columns do not match the route')
    if not np.allclose(phase.probabilities.sum(axis=1), 1.0, rtol=0.0, atol=1e-8):
        raise ValueError('Every grouped read likelihood must sum to one')
    return PhaseTarget(
        _ro(phase.probabilities, np.float64), _ro(phase.log_probabilities, np.float64),
        _ro(phase.weights, np.int64), _ro(phase.tails, np.float64),
        _ro(phase.log_tails, np.float64), _ro(phase.depth_weights, np.int64),
    )


def build_route_target(problem):
    """Pack a validated RouteProblem and its MultProbabilityStore for Numba."""
    store = problem.mult_probabilities
    n_sub = problem.alpha.size - 1
    timing_matrix = np.asarray(problem._timing_matrix, dtype=np.float64)
    nz_rows, nz_cols = np.nonzero(timing_matrix)
    timing_rows = _ro(nz_rows, np.int64)
    timing_cols = _ro(nz_cols, np.int64)
    timing_vals = _ro(timing_matrix[nz_rows, nz_cols], np.float64)

    cuts = _ro(problem._cuts, np.bool_)
    subtree_sizes = _ro(problem._subtree_sizes, np.int64)
    if len(cuts) > 1:
        cut_counts = _ro(problem._cut_counts, np.int64)
        group_volumes = _ro(problem._group_volumes, np.float64)
        offsets = [0]
        flat_cuts = []
        flat_cdfs = []
        for group, probs in zip(problem._groups, problem._within_group, strict=True):
            flat_cuts.append(np.asarray(group, dtype=np.int64))
            # The catalogue has at most six cuts per group. Sum each interior
            # prefix independently and pin the final sampling boundary at one.
            flat_cdfs.extend(math.fsum(probs[:end]) for end in range(1, len(probs)))
            flat_cdfs.append(1.0)
            offsets.append(offsets[-1] + len(group))
        within_group_offsets = _ro(offsets, np.int64)
        within_group_cuts = _ro(np.concatenate(flat_cuts), np.int64)
        within_group_cdfs = _ro(flat_cdfs, np.float64)
    else:
        cut_counts = _EMPTY_1D_I
        group_volumes = _EMPTY_1D_F
        within_group_offsets = _ro(np.zeros(1, dtype=np.int64), np.int64)
        within_group_cuts = _ro(np.zeros(1, dtype=np.int64), np.int64)
        within_group_cdfs = _ro(np.ones(1, dtype=np.float64), np.float64)

    wgd_values = _ro(problem.wgd_values, np.float64)
    wgd_probs = _ro(problem.wgd_probs, np.float64)
    wgd_cdf_arr = np.cumsum(wgd_probs)
    wgd_cdf_arr[-1] = 1.0
    wgd_cdf = _ro(wgd_cdf_arr, np.float64)
    wgd_log_volumes = _ro(problem.wgd_log_volumes, np.float64)

    return RouteTarget(
        n_nodes=int(len(problem._parents)),
        n_gains=int(problem.n_gains),
        major_cn=int(problem.route.major_cn),
        minor_cn=int(problem.route.minor_cn),
        n_clones=int(problem.alpha.size),
        variable_wgd=bool(problem.variable_wgd),
        independent_wgd=bool(problem.independent_wgd),
        has_wgd_nodes=bool(problem._wgd_nodes.size > 0),
        jeffreys_timing=problem.jeffreys_timing,
        gain_nodes=_ro(problem._gain_nodes, np.int64),
        wgd_nodes=_ro(problem._wgd_nodes, np.int64),
        children=_ro(problem._children, np.int64),
        child_parents=_ro(problem._child_parents, np.int64),
        gain_parents=_ro(problem._gain_parents, np.int64),
        before_wgd=_ro(problem._before_wgd, np.bool_),
        after_wgd=_ro(problem._after_wgd, np.bool_),
        timing_rows=timing_rows,
        timing_cols=timing_cols,
        timing_vals=timing_vals,
        period_slopes=_ro(problem._period_slopes, np.float64),
        cuts=cuts,
        subtree_sizes=subtree_sizes,
        cut_counts=cut_counts,
        group_volumes=group_volumes,
        within_group_offsets=within_group_offsets,
        within_group_cuts=within_group_cuts,
        within_group_cdfs=within_group_cdfs,
        wgd_values=wgd_values,
        wgd_probs=wgd_probs,
        wgd_cdf=wgd_cdf,
        wgd_log_volumes=wgd_log_volumes,
        alpha=_ro(problem.alpha, np.float64),
        non_phased=_pack_phase(store.non_phased, problem.route.major_cn + n_sub),
        major=_pack_phase(store.major, problem.route.major_cn + n_sub),
        minor=_pack_phase(store.minor, problem.route.minor_cn + n_sub),
    )


def build_pooled_wgd_target(pooled_problem):
    """Pack a _PooledWGD instance with real RouteProblem classes for Numba."""
    targets = [build_route_target(problem) for problem in pooled_problem.problems]
    n_classes = len(targets)
    offsets = np.zeros(3, dtype=np.int64)
    lengths = np.ones(3, dtype=np.int64)
    offset = 0
    for idx, problem in enumerate(pooled_problem.problems):
        size = int(len(problem.alpha))
        lengths[idx] = size
        if size > 1:
            offsets[idx] = offset
            offset += size
    while len(targets) < 3:
        targets.append(targets[0])
    return PooledWGDTarget(
        n_classes=n_classes,
        alpha=_ro(pooled_problem.alpha, np.float64),
        class_share_offsets=_ro(offsets, np.int64),
        class_share_lengths=_ro(lengths, np.int64),
        target0=targets[0],
        target1=targets[1],
        target2=targets[2],
    )


@njit(nogil=True, cache=DISK_CACHE)
def _int_pow(base, exp):
    result = 1.0
    for _ in range(exp):
        result *= base
    return result


@njit(nogil=True, cache=DISK_CACHE)
def _searchsorted_left(arr, value):
    lo = 0
    hi = arr.shape[0]
    while lo < hi:
        mid = (lo + hi) >> 1
        if arr[mid] < value:
            lo = mid + 1
        else:
            hi = mid
    return lo


@njit(nogil=True, cache=DISK_CACHE)
def _searchsorted_right(arr, value):
    lo = 0
    hi = arr.shape[0]
    while lo < hi:
        mid = (lo + hi) >> 1
        if arr[mid] <= value:
            lo = mid + 1
        else:
            hi = mid
    return lo


@njit(nogil=True, cache=DISK_CACHE, inline='always')
def _nonnegative_multiplicity_mass(value):
    if value < 0.0:
        if value < -MULT_NEGATIVE_TOLERANCE:
            raise ValueError('Material negative multiplicity mass')
        return 0.0
    return value


@njit(nogil=True, cache=DISK_CACHE)
def _log_dot_fallback(state, logs, row):
    """Distinguish a genuinely unsupported row from linear-space underflow."""
    peak = -np.inf
    for c in range(logs.shape[1]):
        if state[c] > 0.0:
            peak = max(peak, math.log(state[c]) + logs[row, c])
    if peak == -np.inf:
        return -np.inf
    scaled = 0.0
    for c in range(logs.shape[1]):
        if state[c] > 0.0:
            scaled += math.exp(math.log(state[c]) + logs[row, c] - peak)
    return peak + math.log(scaled)


@njit(nogil=True, cache=DISK_CACHE)
def _weighted_log_dots(state, values, logs, counts):
    score = 0.0
    width = values.shape[1]
    for row in range(values.shape[0]):
        # Unroll the common small copy-number states.
        if width == 2:
            mass = state[0] * values[row, 0] + state[1] * values[row, 1]
        elif width == 3:
            mass = (state[0] * values[row, 0] + state[1] * values[row, 1]
                    + state[2] * values[row, 2])
        elif width == 4:
            mass = (state[0] * values[row, 0] + state[1] * values[row, 1]
                    + state[2] * values[row, 2] + state[3] * values[row, 3])
        else:
            mass = 0.0
            for c in range(width):
                mass += state[c] * values[row, c]
        if mass < np.finfo(np.float64).tiny:
            term = _log_dot_fallback(state, logs, row)
            if term == -np.inf:
                return -np.inf
        else:
            term = math.log(mass)
        score += counts[row] * term
    return score


@njit(nogil=True, cache=DISK_CACHE)
def _phase_log_likelihood(raw_mult, block_start, block_len, shares, n_clones, phase, state_buf):
    if phase.weights.size == 0:
        return 0.0
    block_sum = 0.0
    for j in range(block_len):
        raw = _nonnegative_multiplicity_mass(raw_mult[block_start + j])
        state_buf[j] = raw
        block_sum += raw
    if not math.isfinite(block_sum) or block_sum <= 0.0:
        return np.nan
    clonal_share = _nonnegative_multiplicity_mass(shares[0])
    for j in range(block_len):
        state_buf[j] = clonal_share * (state_buf[j] / block_sum)
    for s in range(n_clones - 1):
        state_buf[block_len + s] = _nonnegative_multiplicity_mass(shares[1 + s])

    # Passing the threshold is determined by the observed read pair. Its
    # probability normalizes the whole mixture at that depth, once per SNV.
    observations = _weighted_log_dots(
        state_buf, phase.probabilities, phase.log_probabilities, phase.weights,
    )
    passing = _weighted_log_dots(state_buf, phase.tails, phase.log_tails, phase.depth_weights)
    if passing == -np.inf:
        return -np.inf
    return observations - passing


@njit(nogil=True, cache=DISK_CACHE)
def _eval_route_particle_ll(target, gains_row, wgd_val, shares_row,
                            times_buf, dur_buf, raw_mult_buf, state_buf):
    n_nodes = target.n_nodes
    for i in range(n_nodes):
        times_buf[i] = 1.0
    for k in range(target.n_gains):
        times_buf[target.gain_nodes[k]] = gains_row[k]
    for k in range(target.wgd_nodes.shape[0]):
        times_buf[target.wgd_nodes[k]] = wgd_val
    for i in range(n_nodes):
        dur_buf[i] = times_buf[i]
    for k in range(target.children.shape[0]):
        dur_buf[target.children[k]] -= times_buf[target.child_parents[k]]
    for i in range(n_nodes):
        dur_buf[i] = _nonnegative_multiplicity_mass(dur_buf[i])

    n_mult_cols = 2 * target.major_cn + target.minor_cn
    for j in range(n_mult_cols):
        raw_mult_buf[j] = 0.0
    for k in range(target.timing_rows.shape[0]):
        raw_mult_buf[target.timing_cols[k]] += dur_buf[target.timing_rows[k]] * target.timing_vals[k]

    return (
        _phase_log_likelihood(raw_mult_buf, np.int64(0), target.major_cn, shares_row,
                              target.n_clones, target.non_phased, state_buf)
        + _phase_log_likelihood(raw_mult_buf, target.major_cn, target.major_cn, shares_row,
                                target.n_clones, target.major, state_buf)
        + _phase_log_likelihood(raw_mult_buf, 2 * target.major_cn, target.minor_cn, shares_row,
                                target.n_clones, target.minor, state_buf)
    )


@njit(nogil=True, cache=DISK_CACHE)
def _eval_pooled_particle_ll(pooled, t_val, shares_row,
                             gain_buf, block_buf, times_buf, dur_buf, raw_mult_buf, state_buf):
    gain_buf[0] = t_val
    ll = 0.0
    for k in range(pooled.n_classes):
        sz = pooled.class_share_lengths[k]
        if sz == 1:
            block_buf[0] = 1.0
        else:
            off = pooled.class_share_offsets[k]
            total = 0.0
            for j in range(sz):
                total += shares_row[off + j]
            if total <= 0.0 or not math.isfinite(total):
                return -np.inf
            for j in range(sz):
                block_buf[j] = shares_row[off + j] / total
        if k == 0:
            part = _eval_route_particle_ll(
                pooled.target0, gain_buf, np.nan, block_buf,
                times_buf, dur_buf, raw_mult_buf, state_buf,
            )
        elif k == 1:
            part = _eval_route_particle_ll(
                pooled.target1, gain_buf, np.nan, block_buf,
                times_buf, dur_buf, raw_mult_buf, state_buf,
            )
        else:
            part = _eval_route_particle_ll(
                pooled.target2, gain_buf, np.nan, block_buf,
                times_buf, dur_buf, raw_mult_buf, state_buf,
            )
        if math.isnan(part):
            return np.nan
        if part == -np.inf:
            return -np.inf
        ll += part
    return ll


@njit(nogil=True, cache=DISK_CACHE)
def _draw_one_prior_timing(target, gains_row, rng, mass_buf):
    if target.variable_wgd:
        u = rng.random()
        atom_idx = _searchsorted_right(target.wgd_cdf, u)
        if atom_idx >= target.wgd_values.shape[0]:
            atom_idx = target.wgd_values.shape[0] - 1
        w = target.wgd_values[atom_idx]
    else:
        w = target.wgd_values[0]

    split = w if target.has_wgd_nodes else 0.0
    if target.jeffreys_timing:
        split = jeffreys_cdf(split)
    n_cuts = target.cuts.shape[0]
    cut_idx = 0
    if n_cuts > 1:
        n_groups = target.cut_counts.shape[0]
        k0 = target.cut_counts[0]
        k_last = target.cut_counts[n_groups - 1]
        total_mass = 0.0
        for g in range(n_groups):
            kg = target.cut_counts[g]
            m = _int_pow(split, kg - k0) * _int_pow(1.0 - split, k_last - kg) * target.group_volumes[g]
            total_mass += m
            mass_buf[g] = total_mass
        u_g = rng.random() * total_mass
        group_idx = 0
        while group_idx < n_groups - 1 and mass_buf[group_idx] <= u_g:
            group_idx += 1
        start = target.within_group_offsets[group_idx]
        end = target.within_group_offsets[group_idx + 1]
        if end - start == 1:
            cut_idx = target.within_group_cuts[start]
        else:
            u_c = rng.random()
            pos = start
            while pos < end - 1 and target.within_group_cdfs[pos] <= u_c:
                pos += 1
            cut_idx = target.within_group_cuts[pos]

    for j in range(target.n_gains):
        is_before = target.cuts[cut_idx, j]
        sz = target.subtree_sizes[cut_idx, j]
        frac = -math.expm1(-rng.standard_exponential() / sz)
        if is_before:
            low = 0.0
            high = split
        else:
            low = split
            high = 1.0
        p = target.gain_parents[j]
        if p >= 0 and target.cuts[cut_idx, p] == is_before:
            low = gains_row[p]
        gains_row[j] = low + (high - low) * frac
    if target.jeffreys_timing:
        for j in range(target.n_gains):
            gains_row[j] = jeffreys_quantile(gains_row[j])
    return w


# Pass constant offsets as np.int64 to share one specialization with variable offsets.
@njit(nogil=True, cache=DISK_CACHE)
def _draw_tree_block(shares, offset, size, total, alpha, rng):
    """Draw a clonal/subclonal split, then split the subclonal mass independently."""
    if size == 1:
        shares[offset] = total
        return True
    trunk = rng.gamma(alpha[offset])
    sub = rng.gamma(alpha[offset])
    pair = trunk + sub
    if not (trunk > 0.0 and sub > 0.0 and math.isfinite(pair)):
        return False
    shares[offset] = total * (trunk / pair)
    sub_total = total * (sub / pair)
    if not (shares[offset] > 0.0 and sub_total > 0.0 and math.isfinite(total)):
        return False
    if size == 2:
        shares[offset + 1] = sub_total
        return True
    split_sum = 0.0
    for c in range(offset + 1, offset + size):
        shares[c] = rng.gamma(alpha[c])
        split_sum += shares[c]
    if not (split_sum > 0.0 and math.isfinite(split_sum)):
        return False
    for c in range(offset + 1, offset + size):
        shares[c] = sub_total * (shares[c] / split_sum)
        if not shares[c] > 0.0:
            return False
    return True


@njit(nogil=True, cache=DISK_CACHE)
def _draw_pooled_shares(pooled, shares, rng):
    if shares.size == 1:
        shares[0] = 1.0
        return True
    # Auxiliary block totals follow the base Dirichlet used by the proposal.
    total = 0.0
    for k in range(pooled.n_classes):
        size = pooled.class_share_lengths[k]
        if size > 1:
            offset = pooled.class_share_offsets[k]
            shape = pooled.alpha[offset] + (size - 1) * pooled.alpha[offset + 1]
            shares[offset] = rng.gamma(shape)
            total += shares[offset]
    if not (total > 0.0 and math.isfinite(total)):
        return False
    for k in range(pooled.n_classes):
        size = pooled.class_share_lengths[k]
        if size > 1:
            offset = pooled.class_share_offsets[k]
            if not _draw_tree_block(shares, offset, size, shares[offset] / total, pooled.alpha, rng):
                return False
    return True


@njit(nogil=True, cache=DISK_CACHE)
def _propose_shares(current, candidate, logits, direction, start, step, alpha):
    """Move in log-ratios and return the base Dirichlet ratio with its Jacobian."""
    if current.size == 1:
        candidate[0] = 1.0
        return 0.0
    log_s0 = math.log(current[0])
    logits[0] = 0.0
    peak = 0.0
    for c in range(1, current.size):
        logits[c] = math.log(current[c]) - log_s0 + step * direction[start + c - 1]
        peak = max(peak, logits[c])
    total = 0.0
    for c in range(current.size):
        candidate[c] = math.exp(logits[c] - peak)
        total += candidate[c]
    ratio = 0.0
    for c in range(current.size):
        candidate[c] /= total
        if not (candidate[c] > 0.0 and math.isfinite(candidate[c])):
            return -np.inf
        ratio += alpha[c] * (math.log(candidate[c]) - math.log(current[c]))
    return ratio


@njit(nogil=True, cache=DISK_CACHE)
def _tree_log_ratio(current, candidate, offset, size, alpha):
    """Replace the base Beta(K*b, a) law for Q with Beta(a, a)."""
    if size <= 2:
        return 0.0
    old_sub = 0.0
    new_sub = 0.0
    for c in range(offset + 1, offset + size):
        old_sub += current[c]
        new_sub += candidate[c]
    old_log_q = math.log(old_sub) - math.log(current[offset] + old_sub)
    new_log_q = math.log(new_sub) - math.log(candidate[offset] + new_sub)
    return (alpha[offset] - (size - 1) * alpha[offset + 1]) * (new_log_q - old_log_q)


@njit(nogil=True, cache=DISK_CACHE)
def _next_beta(beta, ll, ess_fraction):
    n = ll.shape[0]
    n_finite = 0
    max_ll = -np.inf
    for i in range(n):
        v = ll[i]
        if math.isfinite(v):
            n_finite += 1
            if v > max_ll:
                max_ll = v
    if n_finite == 0:
        return -1.0
    target_ess = ess_fraction * n_finite

    # Evaluate at power = 1.0 first.
    diff = 1.0 - beta
    s1 = 0.0
    s2 = 0.0
    for i in range(n):
        v = ll[i]
        if math.isfinite(v):
            w = math.exp(diff * (v - max_ll))
            s1 += w
            s2 += w * w
    if s2 > 0.0 and (s1 * s1 / s2) >= target_ess:
        return 1.0

    low = beta
    high = 1.0
    for _ in range(45):
        mid = 0.5 * (low + high)
        diff = mid - beta
        s1 = 0.0
        s2 = 0.0
        for i in range(n):
            v = ll[i]
            if math.isfinite(v):
                w = math.exp(diff * (v - max_ll))
                s1 += w
                s2 += w * w
        ess_val = (s1 * s1 / s2) if s2 > 0.0 else 0.0
        if ess_val < target_ess:
            high = mid
        else:
            low = mid
    candidate = 0.5 * (low + high)
    stepped = np.nextafter(beta, 1.0)
    return candidate if candidate > stepped else stepped


@njit(nogil=True, cache=DISK_CACHE)
def _systematic_parents(weights, m, rng):
    n = weights.shape[0]
    perm = np.arange(n, dtype=np.int64)
    rng.shuffle(perm)
    cdf = np.empty(n, dtype=np.float64)
    total = 0.0
    active = 0
    for i in range(n):
        parent = perm[i]
        if weights[parent] > 0.0:
            total += weights[parent]
            perm[active] = parent
            cdf[active] = total
            active += 1
    if active == 0:
        raise ValueError("Resampling requires a positive particle weight")
    for i in range(active):
        cdf[i] /= total

    parents = np.empty(m, dtype=np.int64)
    u = rng.random()
    idx = 0
    upper = np.nextafter(1.0, 0.0)
    for k in range(m):
        pos = min((k + u) / m, upper)
        while idx < active - 1 and cdf[idx] <= pos:
            idx += 1
        parents[k] = perm[idx]
    return parents


@njit(nogil=True, cache=DISK_CACHE)
def _weighted_factor(gains, shares, weights, n_gains, n_clones):
    dim = n_gains + (n_clones - 1)
    factor = np.zeros((dim, dim), dtype=np.float64)
    if dim == 0:
        return factor
    n = weights.shape[0]
    mean = np.zeros(dim, dtype=np.float64)
    row = np.empty(dim, dtype=np.float64)
    for i in range(n):
        w = weights[i]
        if w == 0.0:
            continue
        for j in range(n_gains):
            mean[j] += w * gains[i, j]
        if n_clones > 1:
            log0 = math.log(shares[i, 0])
            for c in range(1, n_clones):
                mean[n_gains + c - 1] += w * (math.log(shares[i, c]) - log0)

    cov = np.zeros((dim, dim), dtype=np.float64)
    for i in range(n):
        w = weights[i]
        if w == 0.0:
            continue
        for j in range(n_gains):
            row[j] = gains[i, j] - mean[j]
        if n_clones > 1:
            log0 = math.log(shares[i, 0])
            for c in range(1, n_clones):
                row[n_gains + c - 1] = (math.log(shares[i, c]) - log0) - mean[n_gains + c - 1]
        for a in range(dim):
            wa = w * row[a]
            for b in range(a + 1):
                cov[a, b] += wa * row[b]

    for a in range(dim):
        for b in range(a):
            val = 0.95 * cov[a, b]
            cov[a, b] = val
            cov[b, a] = val
        cov[a, a] = cov[a, a] + 1e-12

    # Lower-triangular Cholesky decomposition.
    for i in range(dim):
        for j in range(i + 1):
            s = cov[i, j]
            for k in range(j):
                s -= factor[i, k] * factor[j, k]
            if i == j:
                factor[i, j] = math.sqrt(s if s > 0.0 else 1e-30)
            else:
                factor[i, j] = s / factor[j, j]
    return factor


@njit(nogil=True, cache=DISK_CACHE)
def _reflect_scalar(step, lo, hi):
    if step >= lo and step <= hi:
        return step
    if math.isfinite(lo) and math.isfinite(hi):
        width = hi - lo
        if width <= 0.0:
            return 0.0
        if step > hi:
            over = step - hi
            if over <= width:
                res = hi - over
            else:
                two_w = 2.0 * width
                if not math.isfinite(two_w):
                    res = lo
                else:
                    rem = over % two_w
                    if rem < 0.0:
                        rem += two_w
                    res = hi - rem if rem <= width else lo + (rem - width)
        else:
            over = lo - step
            if over <= width:
                res = lo + over
            else:
                two_w = 2.0 * width
                if not math.isfinite(two_w):
                    res = hi
                else:
                    rem = over % two_w
                    if rem < 0.0:
                        rem += two_w
                    res = lo + rem if rem <= width else hi - (rem - width)
        if res < lo:
            return lo
        if res > hi:
            return hi
        return res
    if step < lo and math.isinf(hi) and hi > 0.0:
        return 2.0 * lo - step
    if step > hi and math.isinf(lo) and lo < 0.0:
        return 2.0 * hi - step
    return step


@njit(nogil=True, cache=DISK_CACHE)
def _fill_features(gains, wgd, shares, ll, n_gains, n_clones, update_wgd, out):
    n = ll.shape[0]
    for i in range(n):
        col = 0
        for j in range(n_gains):
            out[i, col] = gains[i, j]
            col += 1
        if n_clones > 1:
            log0 = math.log(shares[i, 0])
            for c in range(1, n_clones):
                out[i, col] = math.log(shares[i, c]) - log0
                col += 1
        if update_wgd:
            out[i, col] = wgd[i]
            col += 1
        out[i, col] = ll[i]


@njit(nogil=True, cache=DISK_CACHE)
def _decorrelated(origin, current):
    n = origin.shape[0]
    ncols = origin.shape[1]
    for c in range(ncols):
        min_b = origin[0, c]
        max_b = min_b
        min_a = current[0, c]
        max_a = min_a
        sum_b = 0.0
        sum_a = 0.0
        for i in range(n):
            vb = origin[i, c]
            va = current[i, c]
            if not (math.isfinite(vb) and math.isfinite(va)):
                return False
            if vb < min_b:
                min_b = vb
            if vb > max_b:
                max_b = vb
            if va < min_a:
                min_a = va
            if va > max_a:
                max_a = va
            sum_b += vb
            sum_a += va
        flat_b = (max_b - min_b) == 0.0
        flat_a = (max_a - min_a) == 0.0
        if flat_b != flat_a:
            return False
        if flat_b:
            continue
        mean_b = sum_b / n
        mean_a = sum_a / n
        dot = 0.0
        nb2 = 0.0
        na2 = 0.0
        for i in range(n):
            db = origin[i, c] - mean_b
            da = current[i, c] - mean_a
            dot += db * da
            nb2 += db * db
            na2 += da * da
        denom = math.sqrt(nb2) * math.sqrt(na2)
        if not (abs(dot) <= _MAX_CORRELATION * denom):
            return False
    return True


@njit(nogil=True, cache=DISK_CACHE, inline="always")
def _bounded_gain_time(value, lower, upper):
    if value < lower:
        return lower if lower - value <= GAIN_TIME_ROUNDOFF else np.nan
    if value > upper:
        return upper if value - upper <= GAIN_TIME_ROUNDOFF else np.nan
    return value


@njit(nogil=True, cache=DISK_CACHE)
def _gaussian_move_route(target, gains, wgd, shares, ll, beta, factor, free, rng,
                         normals, direction, cand_gains, cand_shares, logits,
                         times_buf, dur_buf, raw_mult_buf, state_buf):
    dim = factor.shape[0]
    if dim == 0:
        return _STATUS_OK
    n = ll.shape[0]
    n_gains = target.n_gains
    n_clones = target.n_clones
    n_nodes = target.n_nodes

    for i in range(n):
        norm2 = 0.0
        for k in range(dim):
            z = rng.standard_normal()
            normals[k] = z
            norm2 += z * z
        if norm2 > 0.0:
            inv_len = 1.0 / math.sqrt(norm2)
            for k in range(dim):
                normals[k] *= inv_len
        else:
            for k in range(dim):
                normals[k] = 0.0
        for j in range(dim):
            s = 0.0
            for k in range(j + 1):
                s += factor[j, k] * normals[k]
            direction[j] = s
        step = 2.38 * rng.standard_normal()
        u = rng.random()

        if n_gains > 0:
            # Reflect in prior CDF coordinates. The feasible set has the
            # same linear order constraints and a constant density there.
            split = wgd[i]
            if target.jeffreys_timing and target.has_wgd_nodes:
                split = jeffreys_cdf(split)
            for j in range(n_gains):
                if not free[i, j]:
                    direction[j] = 0.0
            for node in range(n_nodes):
                times_buf[node] = 1.0
            for j in range(n_gains):
                t = gains[i, j]
                times_buf[target.gain_nodes[j]] = jeffreys_cdf(t) if target.jeffreys_timing else t
            for j in range(target.wgd_nodes.shape[0]):
                times_buf[target.wgd_nodes[j]] = split
            for node in range(n_nodes):
                dur_buf[node] = times_buf[node]
            for k in range(target.children.shape[0]):
                dur_buf[target.children[k]] -= times_buf[target.child_parents[k]]

            lo = -np.inf
            hi = np.inf
            for node in range(n_nodes):
                slope = 0.0
                for j in range(n_gains):
                    slope += direction[j] * target.period_slopes[node, j]
                if slope > 0.0:
                    cross = -dur_buf[node] / slope
                    if cross > lo:
                        lo = cross
                elif slope < 0.0:
                    cross = -dur_buf[node] / slope
                    if cross < hi:
                        hi = cross
            step = _reflect_scalar(step, lo, hi)
            feasible = True
            for j in range(n_gains):
                # Gain columns are in tree order, so the proposed parent
                # time already respects its own ancestry and WGD bounds.
                lower = split if target.after_wgd[j] else 0.0
                parent = target.gain_parents[j]
                if parent >= 0:
                    lower = max(lower, cand_gains[parent])
                upper = split if target.before_wgd[j] else 1.0
                current = times_buf[target.gain_nodes[j]]
                cand_gains[j] = _bounded_gain_time(current + step * direction[j], lower, upper)
                if math.isnan(cand_gains[j]):
                    feasible = False
                    break
            if not feasible:
                continue
            if target.jeffreys_timing:
                for j in range(n_gains):
                    cand_gains[j] = jeffreys_quantile(cand_gains[j])

        ratio = _propose_shares(shares[i], cand_shares, logits, direction, n_gains, step, target.alpha)
        if ratio == -np.inf:
            continue
        ratio += _tree_log_ratio(shares[i], cand_shares, np.int64(0), n_clones, target.alpha)
        new_ll = _eval_route_particle_ll(
            target, cand_gains, wgd[i], cand_shares,
            times_buf, dur_buf, raw_mult_buf, state_buf,
        )
        if math.isnan(new_ll) or (math.isinf(new_ll) and new_ll > 0.0):
            return _STATUS_INVALID_LL
        log_u = -np.inf if u == 0.0 else math.log(u)
        if log_u < beta * (new_ll - ll[i]) + ratio:
            for j in range(n_gains):
                gains[i, j] = cand_gains[j]
            if n_clones > 1:
                for c in range(n_clones):
                    shares[i, c] = cand_shares[c]
            ll[i] = new_ll
    return _STATUS_OK


@njit(nogil=True, cache=DISK_CACHE)
def _timing_refresh_route(target, gains, wgd, shares, ll, beta, free, rng,
                          cand_gains, mass_buf, times_buf, dur_buf, raw_mult_buf, state_buf):
    n = ll.shape[0]
    n_gains = target.n_gains
    for i in range(n):
        cand_wgd = _draw_one_prior_timing(target, cand_gains, rng, mass_buf)
        new_ll = _eval_route_particle_ll(
            target, cand_gains, cand_wgd, shares[i],
            times_buf, dur_buf, raw_mult_buf, state_buf,
        )
        if math.isnan(new_ll) or (math.isinf(new_ll) and new_ll > 0.0):
            return _STATUS_INVALID_LL
        u = rng.random()
        log_u = -np.inf if u == 0.0 else math.log(u)
        if log_u < beta * (new_ll - ll[i]):
            for j in range(n_gains):
                gains[i, j] = cand_gains[j]
                free[i, j] = not ((cand_wgd == 0.0 and target.before_wgd[j])
                                  or (cand_wgd == 1.0 and target.after_wgd[j]))
            wgd[i] = cand_wgd
            ll[i] = new_ll
    return _STATUS_OK


@njit(nogil=True, cache=DISK_CACHE)
def _wgd_move_route(target, gains, wgd, shares, ll, beta, scale, rng,
                    times_buf, dur_buf, raw_mult_buf, state_buf):
    n = ll.shape[0]
    atoms = target.wgd_values
    n_atoms = atoms.shape[0]
    log_vol = target.wgd_log_volumes
    mass = target.wgd_probs
    n_gains = target.n_gains

    for i in range(n):
        cur = _searchsorted_left(atoms, wgd[i])
        delta = int(np.rint(scale * rng.standard_normal()))
        prop = cur + delta
        if prop < 0 or prop >= n_atoms or prop == cur:
            continue
        if not (math.isfinite(log_vol[cur]) and math.isfinite(log_vol[prop])):
            continue
        new_w = atoms[prop]
        feasible = True
        for j in range(n_gains):
            if target.before_wgd[j] and gains[i, j] > new_w:
                feasible = False
                break
            if target.after_wgd[j] and gains[i, j] < new_w:
                feasible = False
                break
        if not feasible:
            continue
        new_ll = _eval_route_particle_ll(
            target, gains[i], new_w, shares[i],
            times_buf, dur_buf, raw_mult_buf, state_buf,
        )
        if math.isnan(new_ll) or (math.isinf(new_ll) and new_ll > 0.0):
            return _STATUS_INVALID_LL
        ratio = (beta * (new_ll - ll[i]) + math.log(mass[prop] / mass[cur])
                 + (log_vol[cur] - log_vol[prop]))
        u = rng.random()
        log_u = -np.inf if u == 0.0 else math.log(u)
        if log_u < ratio:
            wgd[i] = new_w
            ll[i] = new_ll
    return _STATUS_OK


@njit(nogil=True, cache=DISK_CACHE)
def _sample_route_population_numba(target, ancestors, rng, ess_fraction, max_stages):
    half = 8 * ancestors
    n_init = 2 * half
    n_gains = target.n_gains
    n_clones = target.n_clones
    n_nodes = target.n_nodes
    n_mult_cols = 2 * target.major_cn + target.minor_cn
    max_state_cols = target.major_cn + (n_clones - 1)
    n_cut_groups = target.cut_counts.shape[0]

    times_buf = np.empty(n_nodes, dtype=np.float64)
    dur_buf = np.empty(n_nodes, dtype=np.float64)
    raw_mult_buf = np.empty(n_mult_cols, dtype=np.float64)
    state_buf = np.empty(max(1, max_state_cols), dtype=np.float64)
    mass_buf = np.empty(max(1, n_cut_groups), dtype=np.float64)

    gains = np.empty((n_init, n_gains), dtype=np.float64)
    wgd = np.empty(n_init, dtype=np.float64)
    shares = np.empty((n_init, n_clones), dtype=np.float64)
    ll = np.empty(n_init, dtype=np.float64)

    for i in range(n_init):
        wgd[i] = _draw_one_prior_timing(target, gains[i], rng, mass_buf)
        if not _draw_tree_block(shares[i], np.int64(0), n_clones, 1.0, target.alpha, rng):
            return _STATUS_NONFINITE_SHARES, 0.0, gains[:0], wgd[:0], shares[:0]
        v = _eval_route_particle_ll(
            target, gains[i], wgd[i], shares[i],
            times_buf, dur_buf, raw_mult_buf, state_buf,
        )
        if math.isnan(v) or (math.isinf(v) and v > 0.0):
            return _STATUS_INVALID_LL, 0.0, gains[:0], wgd[:0], shares[:0]
        ll[i] = v

    first_half_has_support = False
    for i in range(half):
        if math.isfinite(ll[i]):
            first_half_has_support = True
            break

    beta = 0.0
    logz = 0.0
    if not first_half_has_support:
        retry_total = 8 * half
        gains2 = np.empty((retry_total, n_gains), dtype=np.float64)
        wgd2 = np.empty(retry_total, dtype=np.float64)
        shares2 = np.empty((retry_total, n_clones), dtype=np.float64)
        ll2 = np.empty(retry_total, dtype=np.float64)
        any_support = False
        for i in range(half):
            for j in range(n_gains):
                gains2[i, j] = gains[half + i, j]
            wgd2[i] = wgd[half + i]
            for c in range(n_clones):
                shares2[i, c] = shares[half + i, c]
            v = ll[half + i]
            ll2[i] = v
            if math.isfinite(v):
                any_support = True
        for i in range(half, retry_total):
            wgd2[i] = _draw_one_prior_timing(target, gains2[i], rng, mass_buf)
            if not _draw_tree_block(shares2[i], np.int64(0), n_clones, 1.0, target.alpha, rng):
                return _STATUS_NONFINITE_SHARES, 0.0, gains[:0], wgd[:0], shares[:0]
            v = _eval_route_particle_ll(
                target, gains2[i], wgd2[i], shares2[i],
                times_buf, dur_buf, raw_mult_buf, state_buf,
            )
            if math.isnan(v) or (math.isinf(v) and v > 0.0):
                return _STATUS_INVALID_LL, 0.0, gains[:0], wgd[:0], shares[:0]
            ll2[i] = v
            if math.isfinite(v):
                any_support = True
        if not any_support:
            return _STATUS_UNRESOLVED, 0.0, gains[:0], wgd[:0], shares[:0]
        gains = gains2
        wgd = wgd2
        shares = shares2
        ll = ll2
        logz = -math.log(2.0)

    dim = n_gains + (n_clones - 1)
    update_wgd = target.variable_wgd and (not target.independent_wgd)
    move_wgd_at_fixed_gains = update_wgd and (n_gains > 0)
    n_features = dim + (2 if update_wgd else 1)

    normals = np.empty(max(1, dim), dtype=np.float64)
    direction = np.empty(max(1, dim), dtype=np.float64)
    cand_gains = np.empty(max(1, n_gains), dtype=np.float64)
    cand_shares = np.empty(n_clones, dtype=np.float64)
    logits = np.empty(n_clones, dtype=np.float64)
    origin_feat = np.empty((ancestors, n_features), dtype=np.float64)
    current_feat = np.empty((ancestors, n_features), dtype=np.float64)
    free = np.empty((ancestors, n_gains), dtype=np.bool_)

    stages = 0
    while beta < 1.0:
        if stages == max_stages:
            return _STATUS_STAGE_LIMIT, 0.0, gains[:0], wgd[:0], shares[:0]
        stages += 1
        next_b = _next_beta(beta, ll, ess_fraction)
        if next_b < 0.0:
            return _STATUS_ALL_ZERO_LL, 0.0, gains[:0], wgd[:0], shares[:0]
        n_pop = ll.shape[0]
        diff = next_b - beta
        shift = -np.inf
        for i in range(n_pop):
            inc = diff * ll[i]
            if inc > shift:
                shift = inc
        weights = np.empty(n_pop, dtype=np.float64)
        total = 0.0
        for i in range(n_pop):
            w = math.exp(diff * ll[i] - shift)
            weights[i] = w
            total += w
        logz += shift + math.log(total / n_pop)
        inv_total = 1.0 / total
        for i in range(n_pop):
            weights[i] *= inv_total

        coordinates = jeffreys_cdf(gains) if target.jeffreys_timing else gains
        factor = _weighted_factor(coordinates, shares, weights, n_gains, n_clones)
        wgd_scale = 1.0
        if move_wgd_at_fixed_gains:
            mean_rank = 0.0
            ranks = np.empty(n_pop, dtype=np.int64)
            for i in range(n_pop):
                r = _searchsorted_left(target.wgd_values, wgd[i])
                ranks[i] = r
                mean_rank += weights[i] * r
            rank_var = 0.0
            for i in range(n_pop):
                dr = ranks[i] - mean_rank
                rank_var += weights[i] * dr * dr
            scaled = 2.38 * math.sqrt(rank_var)
            wgd_scale = scaled if scaled > 1.0 else 1.0

        parents = _systematic_parents(weights, ancestors, rng)
        cur_gains = np.empty((ancestors, n_gains), dtype=np.float64)
        cur_wgd = np.empty(ancestors, dtype=np.float64)
        cur_shares = np.empty((ancestors, n_clones), dtype=np.float64)
        cur_ll = np.empty(ancestors, dtype=np.float64)
        for i in range(ancestors):
            p_idx = parents[i]
            for j in range(n_gains):
                cur_gains[i, j] = gains[p_idx, j]
            wi = wgd[p_idx]
            cur_wgd[i] = wi
            for c in range(n_clones):
                cur_shares[i, c] = shares[p_idx, c]
            cur_ll[i] = ll[p_idx]
            for j in range(n_gains):
                free[i, j] = not ((wi == 0.0 and target.before_wgd[j])
                                  or (wi == 1.0 and target.after_wgd[j]))

        _fill_features(cur_gains, cur_wgd, cur_shares, cur_ll, n_gains, n_clones, update_wgd, origin_feat)

        is_final = next_b == 1.0
        if not is_final:
            path_gains = np.empty((_CHECKPOINT_3 * ancestors, n_gains), dtype=np.float64)
            path_wgd = np.empty(_CHECKPOINT_3 * ancestors, dtype=np.float64)
            path_shares = np.empty((_CHECKPOINT_3 * ancestors, n_clones), dtype=np.float64)
            path_ll = np.empty(_CHECKPOINT_3 * ancestors, dtype=np.float64)

        count = 0
        for step in range(_CHECKPOINT_3):
            if step > 0:
                if update_wgd and (dim == 0 or step % 5 == 0):
                    status = _timing_refresh_route(
                        target, cur_gains, cur_wgd, cur_shares, cur_ll, next_b, free, rng,
                        cand_gains, mass_buf, times_buf, dur_buf, raw_mult_buf, state_buf,
                    )
                elif move_wgd_at_fixed_gains and step % 5 == 2:
                    status = _wgd_move_route(
                        target, cur_gains, cur_wgd, cur_shares, cur_ll, next_b, wgd_scale, rng,
                        times_buf, dur_buf, raw_mult_buf, state_buf,
                    )
                else:
                    status = _gaussian_move_route(
                        target, cur_gains, cur_wgd, cur_shares, cur_ll, next_b, factor, free, rng,
                        normals, direction, cand_gains, cand_shares, logits,
                        times_buf, dur_buf, raw_mult_buf, state_buf,
                    )
                if status != _STATUS_OK:
                    return status, 0.0, gains[:0], wgd[:0], shares[:0]
            if not is_final:
                base = step * ancestors
                for i in range(ancestors):
                    for j in range(n_gains):
                        path_gains[base + i, j] = cur_gains[i, j]
                    path_wgd[base + i] = cur_wgd[i]
                    for c in range(n_clones):
                        path_shares[base + i, c] = cur_shares[i, c]
                    path_ll[base + i] = cur_ll[i]
            count = step + 1
            if (count == _CHECKPOINT_0 or count == _CHECKPOINT_1
                    or count == _CHECKPOINT_2 or count == _CHECKPOINT_3):
                _fill_features(
                    cur_gains, cur_wgd, cur_shares, cur_ll,
                    n_gains, n_clones, update_wgd, current_feat,
                )
                if _decorrelated(origin_feat, current_feat):
                    break

        if is_final:
            gains = cur_gains
            wgd = cur_wgd
            shares = cur_shares
            ll = cur_ll
        else:
            retained = count * ancestors
            gains = path_gains[:retained]
            wgd = path_wgd[:retained]
            shares = path_shares[:retained]
            ll = path_ll[:retained]
        beta = next_b

    if target.independent_wgd:
        for i in range(wgd.shape[0]):
            u = rng.random()
            atom_idx = _searchsorted_right(target.wgd_cdf, u)
            if atom_idx >= target.wgd_values.shape[0]:
                atom_idx = target.wgd_values.shape[0] - 1
            wgd[i] = target.wgd_values[atom_idx]
    return _STATUS_OK, logz, gains, wgd, shares


@njit(nogil=True, cache=DISK_CACHE)
def _gaussian_move_pooled(pooled, gains, shares, ll, beta, factor, rng,
                          normals, direction, cand_shares, logits,
                          gain_buf, block_buf, times_buf, dur_buf, raw_mult_buf, state_buf):
    dim = factor.shape[0]
    if dim == 0:
        return _STATUS_OK
    n = ll.shape[0]
    n_clones = pooled.alpha.shape[0]

    for i in range(n):
        norm2 = 0.0
        for k in range(dim):
            z = rng.standard_normal()
            normals[k] = z
            norm2 += z * z
        if norm2 > 0.0:
            inv_len = 1.0 / math.sqrt(norm2)
            for k in range(dim):
                normals[k] *= inv_len
        else:
            for k in range(dim):
                normals[k] = 0.0
        for j in range(dim):
            s = 0.0
            for k in range(j + 1):
                s += factor[j, k] * normals[k]
            direction[j] = s
        step = 2.38 * rng.standard_normal()

        d0 = direction[0]
        t_cur = gains[i, 0]
        if pooled.target0.jeffreys_timing:
            t_cur = jeffreys_cdf(t_cur)
        if d0 > 0.0:
            lo = -t_cur / d0
            hi = (1.0 - t_cur) / d0
        elif d0 < 0.0:
            lo = (1.0 - t_cur) / d0
            hi = -t_cur / d0
        else:
            lo = -np.inf
            hi = np.inf
        step = _reflect_scalar(step, lo, hi)
        cand_t = _bounded_gain_time(t_cur + step * d0, 0.0, 1.0)
        u = rng.random()
        if math.isnan(cand_t):
            continue
        if pooled.target0.jeffreys_timing:
            cand_t = jeffreys_quantile(cand_t)

        ratio = _propose_shares(shares[i], cand_shares, logits, direction, np.int64(1), step, pooled.alpha)
        if ratio == -np.inf:
            continue
        for k in range(pooled.n_classes):
            ratio += _tree_log_ratio(shares[i], cand_shares, pooled.class_share_offsets[k],
                                     pooled.class_share_lengths[k], pooled.alpha)
        new_ll = _eval_pooled_particle_ll(
            pooled, cand_t, cand_shares,
            gain_buf, block_buf, times_buf, dur_buf, raw_mult_buf, state_buf,
        )
        if math.isnan(new_ll) or (math.isinf(new_ll) and new_ll > 0.0):
            return _STATUS_INVALID_LL
        log_u = -np.inf if u == 0.0 else math.log(u)
        if log_u < beta * (new_ll - ll[i]) + ratio:
            gains[i, 0] = cand_t
            if n_clones > 1:
                for c in range(n_clones):
                    shares[i, c] = cand_shares[c]
            ll[i] = new_ll
    return _STATUS_OK


@njit(nogil=True, cache=DISK_CACHE)
def _pooled_init_block_numba(pooled, gains, shares, ll, rng):
    n = ll.shape[0]
    max_nodes = max(pooled.target0.n_nodes, max(pooled.target1.n_nodes, pooled.target2.n_nodes))
    max_mult = max(
        2 * pooled.target0.major_cn + pooled.target0.minor_cn,
        max(
            2 * pooled.target1.major_cn + pooled.target1.minor_cn,
            2 * pooled.target2.major_cn + pooled.target2.minor_cn,
        ),
    )
    max_class_clones = max(
        pooled.class_share_lengths[0],
        max(pooled.class_share_lengths[1], pooled.class_share_lengths[2]),
    )
    max_major = max(pooled.target0.major_cn, max(pooled.target1.major_cn, pooled.target2.major_cn))
    max_state_cols = max_major + (max_class_clones - 1)
    gain_buf = np.empty(1, dtype=np.float64)
    block_buf = np.empty(max(1, max_class_clones), dtype=np.float64)
    times_buf = np.empty(max_nodes, dtype=np.float64)
    dur_buf = np.empty(max_nodes, dtype=np.float64)
    raw_mult_buf = np.empty(max_mult, dtype=np.float64)
    state_buf = np.empty(max(1, max_state_cols), dtype=np.float64)
    for i in range(n):
        t_val = rng.random()
        if pooled.target0.jeffreys_timing:
            t_val = jeffreys_quantile(t_val)
        gains[i, 0] = t_val
        if not _draw_pooled_shares(pooled, shares[i], rng):
            return _STATUS_NONFINITE_SHARES
        v = _eval_pooled_particle_ll(
            pooled, t_val, shares[i],
            gain_buf, block_buf, times_buf, dur_buf, raw_mult_buf, state_buf,
        )
        if math.isnan(v) or (math.isinf(v) and v > 0.0):
            return _STATUS_INVALID_LL
        ll[i] = v
    return _STATUS_OK


@njit(nogil=True, cache=DISK_CACHE)
def _pooled_prepare_stage_numba(beta, gains, shares, ll, ancestors, rng, jeffreys_timing, ess_fraction):
    n_clones = shares.shape[1]
    dim = 1 + (n_clones - 1)
    next_b = _next_beta(beta, ll, ess_fraction)
    if next_b < 0.0:
        return (
            _STATUS_ALL_ZERO_LL,
            0.0,
            0.0,
            np.empty((0, 0), dtype=np.float64),
            np.empty((0, 1), dtype=np.float64),
            np.empty((0, n_clones), dtype=np.float64),
            np.empty(0, dtype=np.float64),
            np.empty((0, dim + 1), dtype=np.float64),
        )
    n_pop = ll.shape[0]
    diff = next_b - beta
    shift = -np.inf
    for i in range(n_pop):
        inc = diff * ll[i]
        if inc > shift:
            shift = inc
    weights = np.empty(n_pop, dtype=np.float64)
    total = 0.0
    for i in range(n_pop):
        w = math.exp(diff * ll[i] - shift)
        weights[i] = w
        total += w
    logz_inc = shift + math.log(total / n_pop)
    inv_total = 1.0 / total
    for i in range(n_pop):
        weights[i] *= inv_total

    coordinates = jeffreys_cdf(gains) if jeffreys_timing else gains
    factor = _weighted_factor(coordinates, shares, weights, np.int64(1), n_clones)
    parents = _systematic_parents(weights, ancestors, rng)
    cur_gains = np.empty((ancestors, 1), dtype=np.float64)
    cur_shares = np.empty((ancestors, n_clones), dtype=np.float64)
    cur_ll = np.empty(ancestors, dtype=np.float64)
    for i in range(ancestors):
        p_idx = parents[i]
        cur_gains[i, 0] = gains[p_idx, 0]
        for c in range(n_clones):
            cur_shares[i, c] = shares[p_idx, c]
        cur_ll[i] = ll[p_idx]

    origin_feat = np.empty((ancestors, dim + 1), dtype=np.float64)
    empty_wgd = np.empty(0, dtype=np.float64)
    _fill_features(cur_gains, empty_wgd, cur_shares, cur_ll, np.int64(1), n_clones, np.bool_(False), origin_feat)
    return _STATUS_OK, next_b, logz_inc, factor, cur_gains, cur_shares, cur_ll, origin_feat


@njit(nogil=True, cache=DISK_CACHE)
def _pooled_stage_block_numba(pooled, gains_slice, shares_slice, ll_slice, beta, factor,
                              lo, start_step, n_steps, record_path,
                              path_gains, path_shares, path_ll, rng):
    dim = factor.shape[0]
    n_clones = pooled.alpha.shape[0]
    n_block = ll_slice.shape[0]
    max_nodes = max(pooled.target0.n_nodes, max(pooled.target1.n_nodes, pooled.target2.n_nodes))
    max_mult = max(
        2 * pooled.target0.major_cn + pooled.target0.minor_cn,
        max(
            2 * pooled.target1.major_cn + pooled.target1.minor_cn,
            2 * pooled.target2.major_cn + pooled.target2.minor_cn,
        ),
    )
    max_class_clones = max(
        pooled.class_share_lengths[0],
        max(pooled.class_share_lengths[1], pooled.class_share_lengths[2]),
    )
    max_major = max(pooled.target0.major_cn, max(pooled.target1.major_cn, pooled.target2.major_cn))
    max_state_cols = max_major + (max_class_clones - 1)
    normals = np.empty(max(1, dim), dtype=np.float64)
    direction = np.empty(max(1, dim), dtype=np.float64)
    cand_shares = np.empty(n_clones, dtype=np.float64)
    logits = np.empty(n_clones, dtype=np.float64)
    gain_buf = np.empty(1, dtype=np.float64)
    block_buf = np.empty(max(1, max_class_clones), dtype=np.float64)
    times_buf = np.empty(max_nodes, dtype=np.float64)
    dur_buf = np.empty(max_nodes, dtype=np.float64)
    raw_mult_buf = np.empty(max_mult, dtype=np.float64)
    state_buf = np.empty(max(1, max_state_cols), dtype=np.float64)

    for s in range(n_steps):
        status = _gaussian_move_pooled(
            pooled, gains_slice, shares_slice, ll_slice, beta, factor, rng,
            normals, direction, cand_shares, logits,
            gain_buf, block_buf, times_buf, dur_buf, raw_mult_buf, state_buf,
        )
        if status != _STATUS_OK:
            return status
        if record_path:
            row_step = start_step + s
            for i in range(n_block):
                idx = lo + i
                path_gains[row_step, idx, 0] = gains_slice[i, 0]
                for c in range(n_clones):
                    path_shares[row_step, idx, c] = shares_slice[i, c]
                path_ll[row_step, idx] = ll_slice[i]
    return _STATUS_OK


@njit(nogil=True, cache=DISK_CACHE)
def _pooled_check_decorrelated_numba(origin_feat, cur_gains, cur_shares, cur_ll):
    ancestors = cur_ll.shape[0]
    n_clones = cur_shares.shape[1]
    current_feat = np.empty((ancestors, origin_feat.shape[1]), dtype=np.float64)
    empty_wgd = np.empty(0, dtype=np.float64)
    _fill_features(cur_gains, empty_wgd, cur_shares, cur_ll, np.int64(1), n_clones, np.bool_(False), current_feat)
    return _decorrelated(origin_feat, current_feat)


@njit(nogil=True, cache=DISK_CACHE)
def _eval_pooled_ll_batch_numba(pooled, gains, shares):
    n = gains.shape[0]
    ll = np.empty(n, dtype=np.float64)
    max_nodes = max(pooled.target0.n_nodes, max(pooled.target1.n_nodes, pooled.target2.n_nodes))
    max_mult = max(
        2 * pooled.target0.major_cn + pooled.target0.minor_cn,
        max(
            2 * pooled.target1.major_cn + pooled.target1.minor_cn,
            2 * pooled.target2.major_cn + pooled.target2.minor_cn,
        ),
    )
    max_class_clones = max(
        pooled.class_share_lengths[0],
        max(pooled.class_share_lengths[1], pooled.class_share_lengths[2]),
    )
    max_major = max(pooled.target0.major_cn, max(pooled.target1.major_cn, pooled.target2.major_cn))
    max_state_cols = max_major + (max_class_clones - 1)
    gain_buf = np.empty(1, dtype=np.float64)
    block_buf = np.empty(max(1, max_class_clones), dtype=np.float64)
    times_buf = np.empty(max_nodes, dtype=np.float64)
    dur_buf = np.empty(max_nodes, dtype=np.float64)
    raw_mult_buf = np.empty(max_mult, dtype=np.float64)
    state_buf = np.empty(max(1, max_state_cols), dtype=np.float64)
    for i in range(n):
        ll[i] = _eval_pooled_particle_ll(
            pooled, gains[i, 0], shares[i],
            gain_buf, block_buf, times_buf, dur_buf, raw_mult_buf, state_buf,
        )
    return ll


@njit(nogil=True, cache=DISK_CACHE)
def _advance_pooled_chains_numba(pooled, gains, shares, ll, factor, n_steps, rng):
    dim = factor.shape[0]
    n_clones = pooled.alpha.shape[0]
    max_nodes = max(pooled.target0.n_nodes, max(pooled.target1.n_nodes, pooled.target2.n_nodes))
    max_mult = max(
        2 * pooled.target0.major_cn + pooled.target0.minor_cn,
        max(
            2 * pooled.target1.major_cn + pooled.target1.minor_cn,
            2 * pooled.target2.major_cn + pooled.target2.minor_cn,
        ),
    )
    max_class_clones = max(
        pooled.class_share_lengths[0],
        max(pooled.class_share_lengths[1], pooled.class_share_lengths[2]),
    )
    max_major = max(pooled.target0.major_cn, max(pooled.target1.major_cn, pooled.target2.major_cn))
    max_state_cols = max_major + (max_class_clones - 1)
    normals = np.empty(max(1, dim), dtype=np.float64)
    direction = np.empty(max(1, dim), dtype=np.float64)
    cand_shares = np.empty(n_clones, dtype=np.float64)
    logits = np.empty(n_clones, dtype=np.float64)
    gain_buf = np.empty(1, dtype=np.float64)
    block_buf = np.empty(max(1, max_class_clones), dtype=np.float64)
    times_buf = np.empty(max_nodes, dtype=np.float64)
    dur_buf = np.empty(max_nodes, dtype=np.float64)
    raw_mult_buf = np.empty(max_mult, dtype=np.float64)
    state_buf = np.empty(max(1, max_state_cols), dtype=np.float64)
    for _ in range(n_steps):
        status = _gaussian_move_pooled(
            pooled, gains, shares, ll, 1.0, factor, rng,
            normals, direction, cand_shares, logits,
            gain_buf, block_buf, times_buf, dur_buf, raw_mult_buf, state_buf,
        )
        if status != _STATUS_OK:
            return status
    return _STATUS_OK


def _dummy_route_target():
    return RouteTarget(
        n_nodes=2,
        n_gains=1,
        major_cn=2,
        minor_cn=0,
        n_clones=1,
        variable_wgd=False,
        independent_wgd=False,
        has_wgd_nodes=False,
        jeffreys_timing=False,
        gain_nodes=_ro([0], np.int64),
        wgd_nodes=_EMPTY_1D_I,
        children=_ro([1], np.int64),
        child_parents=_ro([0], np.int64),
        gain_parents=_ro([-1], np.int64),
        before_wgd=_ro([False], np.bool_),
        after_wgd=_ro([False], np.bool_),
        timing_rows=_ro([0, 1], np.int64),
        timing_cols=_ro([1, 0], np.int64),
        timing_vals=_ro([1.0, 1.0], np.float64),
        period_slopes=_ro([[1.0], [-1.0]], np.float64),
        cuts=_ro([[False]], np.bool_),
        subtree_sizes=_ro([[1]], np.int64),
        cut_counts=_EMPTY_1D_I,
        group_volumes=_EMPTY_1D_F,
        within_group_offsets=_ro([0], np.int64),
        within_group_cuts=_ro([0], np.int64),
        within_group_cdfs=_ro([1.0], np.float64),
        wgd_values=_ro([np.nan], np.float64),
        wgd_probs=_ro([1.0], np.float64),
        wgd_cdf=_ro([1.0], np.float64),
        wgd_log_volumes=_ro([0.0], np.float64),
        alpha=_ro([0.5], np.float64),
        non_phased=PhaseTarget(
            _ro([[0.5, 0.5]], np.float64), _ro([[-math.log(2.)] * 2], np.float64),
            _ro([1], np.int64), _ro([[1.0, 1.0]], np.float64),
            _ro([[0.0, 0.0]], np.float64), _ro([1], np.int64),
        ),
        major=_pack_phase(None, 2),
        minor=_pack_phase(None, 0),
    )


def ensure_route_kernel_compiled():
    """Compile or load the cached route SMC kernel once before threaded dispatch."""
    global _ROUTE_COMPILED
    if _ROUTE_COMPILED:
        return
    with _COMPILE_LOCK:
        if _ROUTE_COMPILED:
            return
        _sample_route_population_numba(_dummy_route_target(), 1, np.random.default_rng(0),
                                       DEFAULT_ESS_FRACTION, _MAX_STAGES)
        _ROUTE_COMPILED = True


def ensure_pooled_kernels_compiled():
    """Compile or load the cached pooled-WGD SMC kernels once before threaded dispatch."""
    global _POOLED_COMPILED
    if _POOLED_COMPILED:
        return
    with _COMPILE_LOCK:
        if _POOLED_COMPILED:
            return
        dummy = _dummy_route_target()
        pooled = PooledWGDTarget(
            n_classes=1,
            alpha=_ro([0.5], np.float64),
            class_share_offsets=_ro(np.zeros(3, dtype=np.int64), np.int64),
            class_share_lengths=_ro(np.ones(3, dtype=np.int64), np.int64),
            target0=dummy,
            target1=dummy,
            target2=dummy,
        )
        rng = np.random.default_rng(0)
        gains = np.array([[0.5]], dtype=np.float64)
        shares = np.array([[1.0]], dtype=np.float64)
        ll = np.empty(1, dtype=np.float64)
        _pooled_init_block_numba(pooled, gains, shares, ll, rng)
        status, next_b, _, factor, cur_g, cur_s, cur_ll, origin_feat = (
            _pooled_prepare_stage_numba(0.0, gains, shares, ll, 1, rng, False, DEFAULT_ESS_FRACTION)
        )
        _pooled_stage_block_numba(
            pooled, cur_g, cur_s, cur_ll, next_b, factor,
            0, 0, 1, False,
            np.empty((0, 0, 0), dtype=np.float64),
            np.empty((0, 0, 0), dtype=np.float64),
            np.empty((0, 0), dtype=np.float64),
            rng,
        )
        _pooled_check_decorrelated_numba(origin_feat, cur_g, cur_s, cur_ll)
        ll = _eval_pooled_ll_batch_numba(pooled, gains, shares)
        _advance_pooled_chains_numba(pooled, gains, shares, ll, np.eye(1), 1, rng)
        _POOLED_COMPILED = True


def check_status(status, problem, ancestors, unresolved_error_cls):
    if status == _STATUS_OK:
        return
    if status == _STATUS_NONFINITE_SHARES:
        raise ValueError("Route prior clone shares must be positive and finite")
    if status == _STATUS_INVALID_LL:
        raise ValueError("The route must return a finite or negative-infinite log likelihood per particle")
    if status == _STATUS_UNRESOLVED:
        raise unresolved_error_cls(problem, 9 * 8 * ancestors)
    if status == _STATUS_ALL_ZERO_LL:
        raise ValueError("All route particles have zero likelihood")
    raise RuntimeError(f"Unknown Numba SMC status code: {status}")


def validate_ancestors(ancestors):
    """Require an integer ancestor count meeting the SMC minimum budget."""
    if isinstance(ancestors, bool) or not isinstance(ancestors, Integral) or ancestors < _MIN_ANCESTORS:
        raise ValueError(f"At least {_MIN_ANCESTORS} integer ancestors are required")
    return int(ancestors)


class TemperingLimitError(RuntimeError):
    """A population found support but failed to reach the posterior."""

    def __init__(self, label, ess_fraction):
        super().__init__(f"Tempering for {label} did not reach the posterior in {_MAX_STAGES} stages "
                         f"with ess_fraction={ess_fraction}")


def sample_route_population_compiled(problem, target, ancestors, rng, unresolved_error_cls, *,
                                     ess_fraction=DEFAULT_ESS_FRACTION):
    ancestors = validate_ancestors(ancestors)
    ess_fraction = validate_ess_fraction(ess_fraction)
    ensure_route_kernel_compiled()
    status, logz, gains, wgd, shares = _sample_route_population_numba(
        target, ancestors, rng, ess_fraction, _MAX_STAGES,
    )
    if status == _STATUS_STAGE_LIMIT:
        label = f"route {problem.route.short_id}"
        if problem.mult_probabilities.segment_id is not None:
            label += f" in segment {problem.mult_probabilities.segment_id}"
        raise TemperingLimitError(label, ess_fraction)
    check_status(status, problem, ancestors, unresolved_error_cls)
    return float(logz), gains, wgd, shares


def _block_ranges(start, stop, n_blocks):
    total = stop - start
    base, rem = divmod(total, n_blocks)
    ranges = []
    pos = start
    for idx in range(n_blocks):
        end = pos + base + (1 if idx < rem else 0)
        ranges.append((pos, end))
        pos = end
    return ranges


def sample_pooled_wgd_batch_compiled(problem, pooled_target, ancestors, pop_rngs,
                                     unresolved_error_cls, executor=None, *, ess_fraction=DEFAULT_ESS_FRACTION):
    """Run one or more pooled-WGD populations with fixed block-level parallelism.

    Every population uses the same deterministic chain-block partition and per-block
    spawned Generators regardless of thread count, so results are bit-for-bit
    identical across ``T = 1, 2, ..., N`` while saturating all worker threads even
    when fewer than ``N`` populations are requested in a round.
    """
    ancestors = validate_ancestors(ancestors)
    ess_fraction = validate_ess_fraction(ess_fraction)
    ensure_pooled_kernels_compiled()
    pop_rngs = list(pop_rngs)
    if not pop_rngs:
        return []
    n_clones = int(pooled_target.alpha.shape[0])
    half = 8 * ancestors
    n_init = 2 * half
    n_blocks = max(1, (ancestors + _POOLED_CHAIN_BLOCK_SIZE - 1) // _POOLED_CHAIN_BLOCK_SIZE)
    init_blocks = _block_ranges(0, n_init, n_blocks)
    retry_blocks = _block_ranges(half, 8 * half, n_blocks)
    chain_blocks = _block_ranges(0, ancestors, n_blocks)
    empty_path_3d = np.empty((0, 0, 0), dtype=np.float64)
    empty_path_2d = np.empty((0, 0), dtype=np.float64)

    states = []
    for pop_rng in pop_rngs:
        gains = np.empty((n_init, 1), dtype=np.float64)
        shares = np.empty((n_init, n_clones), dtype=np.float64)
        ll = np.empty(n_init, dtype=np.float64)
        states.append({
            'rng': pop_rng,
            'phase': 'init',
            'beta': 0.0,
            'stages': 0,
            'logz': 0.0,
            'gains': gains,
            'shares': shares,
            'll': ll,
            'next_b': 0.0,
            'is_final': False,
            'factor': None,
            'cur_gains': None,
            'cur_shares': None,
            'cur_ll': None,
            'origin_feat': None,
            'path_gains': empty_path_3d,
            'path_shares': empty_path_3d,
            'path_ll': empty_path_2d,
            'stage_rngs': None,
            'checkpoints': (),
            'cp_index': 0,
            'prev_count': 1,
            'futures': [],
            'pending': 0,
            'result': None,
        })

    def enqueue_init(st, blocks, pop_idx, in_flight, future_to_pop):
        block_rngs = spawn_rngs(st['rng'], n_blocks)
        if executor is not None:
            futures = []
            for (lo, hi), brng in zip(blocks, block_rngs, strict=True):
                fut = executor.submit(
                    _pooled_init_block_numba,
                    pooled_target, st['gains'][lo:hi], st['shares'][lo:hi], st['ll'][lo:hi], brng,
                )
                futures.append(fut)
                in_flight.add(fut)
                future_to_pop[fut] = pop_idx
            st['futures'] = futures
            st['pending'] = len(futures)
        else:
            for (lo, hi), brng in zip(blocks, block_rngs, strict=True):
                status = _pooled_init_block_numba(
                    pooled_target, st['gains'][lo:hi], st['shares'][lo:hi], st['ll'][lo:hi], brng,
                )
                check_status(status, problem, ancestors, unresolved_error_cls)

    def enqueue_checkpoint(st, pop_idx, in_flight, future_to_pop):
        cp = st['checkpoints'][st['cp_index']]
        start_step = st['prev_count']
        n_steps = cp - start_step
        record_path = not st['is_final']
        if executor is not None:
            futures = []
            for (lo, hi), brng in zip(chain_blocks, st['stage_rngs'], strict=True):
                fut = executor.submit(
                    _pooled_stage_block_numba,
                    pooled_target,
                    st['cur_gains'][lo:hi], st['cur_shares'][lo:hi], st['cur_ll'][lo:hi],
                    st['next_b'], st['factor'], lo, start_step, n_steps, record_path,
                    st['path_gains'], st['path_shares'], st['path_ll'], brng,
                )
                futures.append(fut)
                in_flight.add(fut)
                future_to_pop[fut] = pop_idx
            st['futures'] = futures
            st['pending'] = len(futures)
        else:
            for (lo, hi), brng in zip(chain_blocks, st['stage_rngs'], strict=True):
                status = _pooled_stage_block_numba(
                    pooled_target,
                    st['cur_gains'][lo:hi], st['cur_shares'][lo:hi], st['cur_ll'][lo:hi],
                    st['next_b'], st['factor'], lo, start_step, n_steps, record_path,
                    st['path_gains'], st['path_shares'], st['path_ll'], brng,
                )
                check_status(status, problem, ancestors, unresolved_error_cls)

    def start_next_stage(st, pop_idx, in_flight, future_to_pop):
        if st['beta'] >= 1.0:
            st['phase'] = 'done'
            st['result'] = (
                float(st['logz']),
                st['gains'],
                np.full(len(st['gains']), np.nan, dtype=np.float64),
                st['shares'],
            )
            return
        if st['stages'] == _MAX_STAGES:
            raise TemperingLimitError(f"pooled WGD population {pop_idx + 1}", ess_fraction)
        st['stages'] += 1
        status, next_b, logz_inc, factor, cur_g, cur_s, cur_ll, origin_feat = (
            _pooled_prepare_stage_numba(
                st['beta'], st['gains'], st['shares'], st['ll'], ancestors, st['rng'],
                pooled_target.target0.jeffreys_timing, ess_fraction,
            )
        )
        check_status(status, problem, ancestors, unresolved_error_cls)
        st['logz'] += float(logz_inc)
        st['next_b'] = float(next_b)
        is_final = (next_b == 1.0)
        st['is_final'] = is_final
        st['factor'] = factor
        st['cur_gains'] = cur_g
        st['cur_shares'] = cur_s
        st['cur_ll'] = cur_ll
        st['origin_feat'] = origin_feat
        if not is_final:
            pg = np.empty((_CHECKPOINT_3, ancestors, 1), dtype=np.float64)
            ps = np.empty((_CHECKPOINT_3, ancestors, n_clones), dtype=np.float64)
            pl = np.empty((_CHECKPOINT_3, ancestors), dtype=np.float64)
            pg[0] = cur_g
            ps[0] = cur_s
            pl[0] = cur_ll
            st['path_gains'] = pg
            st['path_shares'] = ps
            st['path_ll'] = pl
        else:
            st['path_gains'] = empty_path_3d
            st['path_shares'] = empty_path_3d
            st['path_ll'] = empty_path_2d
        st['stage_rngs'] = spawn_rngs(st['rng'], n_blocks)
        st['checkpoints'] = _CHECKPOINTS
        st['cp_index'] = 0
        st['prev_count'] = 1
        st['phase'] = 'stage'
        enqueue_checkpoint(st, pop_idx, in_flight, future_to_pop)

    def advance_population(st, pop_idx, in_flight, future_to_pop):
        phase = st['phase']
        if phase == 'init':
            if not np.isfinite(st['ll'][:half]).any():
                retry_total = 8 * half
                gains2 = np.empty((retry_total, 1), dtype=np.float64)
                shares2 = np.empty((retry_total, n_clones), dtype=np.float64)
                ll2 = np.empty(retry_total, dtype=np.float64)
                gains2[:half] = st['gains'][half:]
                shares2[:half] = st['shares'][half:]
                ll2[:half] = st['ll'][half:]
                st['gains'] = gains2
                st['shares'] = shares2
                st['ll'] = ll2
                st['logz'] = -math.log(2.0)
                st['phase'] = 'retry'
                enqueue_init(st, retry_blocks, pop_idx, in_flight, future_to_pop)
                return
            start_next_stage(st, pop_idx, in_flight, future_to_pop)
            return
        if phase == 'retry':
            if not np.isfinite(st['ll']).any():
                check_status(_STATUS_UNRESOLVED, problem, ancestors, unresolved_error_cls)
            start_next_stage(st, pop_idx, in_flight, future_to_pop)
            return
        if phase == 'stage':
            cp = st['checkpoints'][st['cp_index']]
            st['prev_count'] = cp
            is_last_cp = (st['cp_index'] + 1 == len(st['checkpoints']))
            if is_last_cp or _pooled_check_decorrelated_numba(
                st['origin_feat'], st['cur_gains'], st['cur_shares'], st['cur_ll'],
            ):
                if st['is_final']:
                    st['gains'] = st['cur_gains']
                    st['shares'] = st['cur_shares']
                    st['ll'] = st['cur_ll']
                else:
                    retained = cp * ancestors
                    st['gains'] = st['path_gains'][:cp].reshape(retained, 1)
                    st['shares'] = st['path_shares'][:cp].reshape(retained, n_clones)
                    st['ll'] = st['path_ll'][:cp].reshape(retained)
                st['beta'] = st['next_b']
                start_next_stage(st, pop_idx, in_flight, future_to_pop)
            else:
                st['cp_index'] += 1
                enqueue_checkpoint(st, pop_idx, in_flight, future_to_pop)

    if executor is None:
        for pop_idx, st in enumerate(states):
            enqueue_init(st, init_blocks, pop_idx, None, None)
            while st['phase'] != 'done':
                advance_population(st, pop_idx, None, None)
        return [st['result'] for st in states]

    in_flight = set()
    future_to_pop = {}
    for pop_idx, st in enumerate(states):
        enqueue_init(st, init_blocks, pop_idx, in_flight, future_to_pop)

    try:
        while in_flight:
            done, in_flight = wait(in_flight, return_when=FIRST_COMPLETED)
            failed = False
            for fut in done:
                exc = fut.exception()
                if exc is not None or fut.result() != _STATUS_OK:
                    failed = True
                    break
            if failed:
                for fut in in_flight:
                    fut.cancel()
                if in_flight:
                    wait(in_flight)
                for st in states:
                    for fut in st['futures']:
                        if fut.done() and not fut.cancelled():
                            exc = fut.exception()
                            if exc is not None:
                                raise exc
                            check_status(fut.result(), problem, ancestors, unresolved_error_cls)
            ready = []
            for fut in done:
                pop_idx = future_to_pop.pop(fut)
                states[pop_idx]['pending'] -= 1
                if states[pop_idx]['pending'] == 0:
                    ready.append(pop_idx)
            for pop_idx in sorted(ready):
                st = states[pop_idx]
                for fut in st['futures']:
                    check_status(fut.result(), problem, ancestors, unresolved_error_cls)
                st['futures'] = []
                advance_population(st, pop_idx, in_flight, future_to_pop)
    except BaseException:
        for fut in in_flight:
            fut.cancel()
        if in_flight:
            wait(in_flight)
        raise

    return [st['result'] for st in states]


def sample_pooled_wgd_population_compiled(problem, pooled_target, ancestors, rng, unresolved_error_cls, *,
                                          ess_fraction=DEFAULT_ESS_FRACTION):
    with thread_pool() as executor:
        return sample_pooled_wgd_batch_compiled(
            problem, pooled_target, ancestors, [rng], unresolved_error_cls, executor=executor,
            ess_fraction=ess_fraction,
        )[0]


def eval_pooled_ll_compiled(pooled_target, gains, shares):
    ensure_pooled_kernels_compiled()
    return _eval_pooled_ll_batch_numba(
        pooled_target,
        np.ascontiguousarray(gains, dtype=np.float64),
        np.ascontiguousarray(shares, dtype=np.float64),
    )


def advance_pooled_chains_compiled(problem, pooled_target, gains, shares, ll, factor, n_steps, rng,
                                   unresolved_error_cls):
    ensure_pooled_kernels_compiled()
    status = _advance_pooled_chains_numba(
        pooled_target, gains, shares, ll,
        np.ascontiguousarray(factor, dtype=np.float64),
        int(n_steps), rng,
    )
    check_status(status, problem, len(ll), unresolved_error_cls)


def get_num_threads():
    """Return the active Numba thread budget (honoring NUMBA_NUM_THREADS)."""
    return max(1, int(numba.get_num_threads()))


@contextmanager
def thread_pool(max_workers=None):
    """Reuse one ThreadPoolExecutor across phases without nesting pools."""
    workers = get_num_threads() if max_workers is None else int(max_workers)
    if workers <= 1:
        yield None
        return
    existing = _ACTIVE_EXECUTOR.get()
    if existing is not None:
        yield existing
        return
    with ThreadPoolExecutor(max_workers=workers) as executor:
        token = _ACTIVE_EXECUTOR.set(executor)
        try:
            yield executor
        finally:
            _ACTIVE_EXECUTOR.reset(token)


def spawn_rngs(rng, count):
    """Deterministically derive ``count`` independent Generators from ``rng``."""
    if count <= 0:
        return []
    return list(rng.spawn(count))
