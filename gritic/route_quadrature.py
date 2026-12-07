"""Adaptive positive quadrature for one labeled gain and its clone shares.

Each timing slice is parameterized by a uniform fraction of its feasible
interval. Independent beta quantiles give uniform integration coordinates for
the Dirichlet prior. Piecewise multilinear interpolation of the likelihood in
this cube gives both the evidence and a continuous joint posterior.
"""

from copy import copy
from functools import cache, cached_property
from itertools import product
from typing import NamedTuple

import numpy as np
from scipy.special import betaincinv, logsumexp

_WGD_BATCH_SIZE = 64
_CHECK_QUANTILES = np.array([0.025, 0.05, 0.5, 0.95, 0.975])


class _CellBudgetExceeded(RuntimeError):
    pass


class _ZeroMass(ValueError):
    pass


class _Cells(NamedTuple):
    lower: np.ndarray
    upper: np.ndarray
    strata: np.ndarray
    log_mass: np.ndarray
    gain_log_mass: np.ndarray
    node_prob: np.ndarray
    log_coarse: np.ndarray
    coarse_gain: np.ndarray
    relative_error: np.ndarray
    split_axis: np.ndarray


@cache
def _rule(dim):
    # Locations of the three piecewise-linear basis functions per axis.
    indices = np.array(list(product(range(3), repeat=dim)), dtype=int)
    weights = np.prod(np.where(indices == 1, 0.5, 0.25), axis=1)
    return indices, weights


def _clone_shares(unit, alpha):
    n = len(unit)
    shares = np.empty((n, len(alpha)))
    remaining = np.ones(n)
    for j in range(len(alpha) - 1):
        fraction = betaincinv(alpha[j], alpha[j + 1:].sum(), unit[:, j])
        shares[:, j] = remaining * fraction
        remaining = remaining * (1 - fraction)
    shares[:, -1] = remaining
    return shares


def _evaluate(problem, start, stop, log_prior, lower, upper, strata):
    dim = lower.shape[1]
    indices, weights = _rule(dim)
    nodes = len(indices)
    block_size = max(1, 4096 // nodes)
    blocks = []
    for sl in range(0, len(lower), block_size):
        section = slice(sl, sl + block_size)
        lo, hi, ids = lower[section], upper[section], strata[section]
        points = lo[:, None, :] + (hi-lo)[:, None, :] * (0.5 * indices)
        points = points.reshape(-1, dim)
        slices = np.repeat(ids, nodes)
        gains = start[slices] + (stop[slices] - start[slices]) * points[:, 0]
        shares = _clone_shares(points[:, 1:], problem.alpha)
        ll = np.asarray(problem.log_likelihood(
            gains[:, None], problem.wgd_values[slices], shares,
        ), dtype=float).reshape(-1, nodes)
        if np.any(np.isnan(ll) | np.isposinf(ll)):
            raise ValueError("Nonfinite likelihood in one-gain quadrature")
        peak = np.max(ll, axis=1)
        # A zero-mass cell can legitimately consist entirely of -inf.
        scaled = np.exp(ll - np.where(np.isfinite(peak), peak, 0)[:, None])
        weighted = scaled * weights
        integral = weighted.sum(axis=1)
        safe = np.where(integral > 0, integral, 1)
        log_prior_mass = np.log(hi-lo).sum(axis=1) + log_prior[ids]
        log_scale = log_prior_mass + peak
        with np.errstate(divide="ignore"):
            log_mass = log_scale + np.log(integral)
            gain_mass = weighted.reshape(len(lo), 3, -1).sum(axis=2)
            gain_log_mass = log_scale[:, None] + np.log(gain_mass)
        # Per-class tails can matter in a WGD product even when negligible in
        # an individual fit. Rescale tiny gain nodes separately from their cell.
        cell, node = np.nonzero((gain_mass < np.finfo(float).tiny) & np.isfinite(peak[:, None]))
        if len(cell):
            gain_log_mass[cell, node] = log_prior_mass[cell] + logsumexp(
                ll.reshape(len(lo), 3, -1)[cell, node], axis=1, b=weights.reshape(3, -1)[node],
            )

        error = np.zeros((len(lo), dim))
        shape = (-1,) + (3,) * dim
        grid = scaled.reshape(shape)
        for j in range(dim):
            edge0, center, edge1 = np.moveaxis(grid, j+1, 0)
            residual = np.abs(center - 0.5*(edge0+edge1)).reshape(len(lo), -1)
            # Integral of the absolute one-axis change under bisection.
            error[:, j] = residual @ weights[indices[:, j] == 1] / safe

        corners = np.all(indices != 1, axis=1)
        coarse_weights = scaled[:, corners] / (2**dim)
        coarse = coarse_weights.sum(axis=1)
        with np.errstate(divide="ignore"):
            log_coarse = log_scale + np.log(coarse)
        left = coarse_weights[:, indices[corners, 0] == 0].sum(axis=1)
        left = left / np.where(coarse > 0, coarse, 1)
        # Represent the linear coarse timing marginal on the same three hats.
        cgain = np.column_stack((left/2, np.full(len(lo), 0.5), (1-left)/2))
        blocks.append(_Cells(
            lo, hi, ids, log_mass, gain_log_mass, weighted / safe[:, None], log_coarse,
            cgain, error.sum(axis=1), error.argmax(axis=1),
        ))
    return _Cells(*(np.concatenate(field) for field in zip(*blocks)))


def _take_cells(cells, keep, extra):
    return _Cells(*(np.concatenate((field[keep], more))
                    for field, more in zip(cells, extra)))


def _gain_bounds(cells, start, stop):
    ids = cells.strata
    a, width = start[ids], stop[ids]-start[ids]
    return a+width*cells.lower[:, 0], a+width*cells.upper[:, 0]


def _gain_prob(cells):
    return cells.node_prob.reshape(len(cells.strata), 3, -1).sum(axis=2)


class TimingMarginal:
    """Positive, piecewise-linear timing density plus any point masses."""

    def __init__(self, lower, upper, weights, *, log_weights=None):
        spans, inverse = np.unique(np.stack((lower, upper), axis=1),
                                   axis=0, return_inverse=True)
        heights = np.column_stack([
            np.bincount(inverse, weights=w, minlength=len(spans))
            for w in weights.T
        ])
        self._spans = spans
        self._span_mass = heights
        self._log_span_mass = None
        if log_weights is not None:
            self._log_span_mass = np.full_like(heights, -np.inf)
            np.logaddexp.at(self._log_span_mass, inverse, log_weights)
        lo, hi = spans.T
        mid = lo + (hi-lo)/2
        self.knots = edges = np.unique(np.concatenate((lo, mid, hi)))
        left = np.zeros(len(edges)-1)
        right = np.zeros_like(left)
        atoms = np.zeros(len(edges))
        for a, m, b, mass in zip(lo, mid, hi, heights):
            if m <= a or m >= b:
                atoms[np.searchsorted(edges, a)] += mass.sum()
                continue
            # A cell's three normalized timing hats have unequal heights.
            density = mass * np.array([4, 2, 4]) / (b-a)
            for x, y, h0, h1 in zip((a, m), (m, b), density[:-1], density[1:]):
                i, j = np.searchsorted(edges, [x, y])
                fraction = (edges[i:j+1]-x)/(y-x)
                values = (1-fraction)*h0 + fraction*h1
                left[i:j] += values[:-1]
                right[i:j] += values[1:]
        mass = np.empty(2*len(edges)-1)
        mass[::2] = atoms
        mass[1::2] = (left+right)*np.diff(edges)/2
        self.mass = mass
        self.cdf = np.cumsum(mass)
        self.left_density = left / self.cdf[-1]
        self.right_density = right / self.cdf[-1]
        self.atom_mass = atoms / self.cdf[-1]
        self.left_share = np.divide(left, left+right, out=np.zeros_like(left),
                                    where=(left+right) > 0)

    @cached_property
    def _log_density(self):
        """Project the timing-node log masses onto the same linear segments."""
        with np.errstate(divide="ignore"):
            if self._log_span_mass is None:
                return np.log(self.left_density), np.log(self.right_density)
            heights = self._log_span_mass - logsumexp(self._log_span_mass)
            left = np.full(len(self.knots)-1, -np.inf)
            right = left.copy()
            log_hats = np.log([4., 2., 4.])
            for (a, b), mass in zip(self._spans, heights):
                mid = a + (b-a)/2
                if mid <= a or mid >= b:
                    continue
                density = mass + log_hats - np.log(b-a)
                for x, y, h0, h1 in zip((a, mid), (mid, b), density[:-1], density[1:]):
                    i, j = np.searchsorted(self.knots, [x, y])
                    f = (self.knots[i:j+1]-x)/(y-x)
                    values = np.logaddexp(h0+np.log1p(-f), h1+np.log(f))
                    left[i:j] = np.logaddexp(left[i:j], values[:-1])
                    right[i:j] = np.logaddexp(right[i:j], values[1:])
        return left, right

    @property
    def log_left_density(self):
        return self._log_density[0]

    @property
    def log_right_density(self):
        return self._log_density[1]

    def bin_masses(self, edges):
        """Integrate the linear density and atoms using NumPy histogram edge conventions."""
        edges = np.asarray(edges, dtype=float)
        if (edges.ndim != 1 or len(edges) < 2 or not np.isfinite(edges).all()
                or np.any(np.diff(edges) <= 0)):
            raise ValueError("Timing bin edges must be finite and strictly increasing")
        points = np.union1d(self.knots, edges)
        lower, upper = points[:-1], points[1:]
        keep = ((lower >= max(self.knots[0], edges[0]))
                & (upper <= min(self.knots[-1], edges[-1])))
        lower, upper = lower[keep], upper[keep]
        span = np.searchsorted(self.knots, lower, side="right") - 1
        fraction = ((lower-self.knots[span]) + (upper-lower)/2) / np.diff(self.knots)[span]
        density = (1-fraction)*self.left_density[span] + fraction*self.right_density[span]
        bins = np.searchsorted(edges, lower, side="right") - 1
        masses = np.bincount(bins, weights=density*(upper-lower), minlength=len(edges)-1)
        keep = (self.knots >= edges[0]) & (self.knots <= edges[-1])
        bins = np.minimum(np.searchsorted(edges, self.knots[keep], side="right")-1, len(edges)-2)
        return masses + np.bincount(bins, weights=self.atom_mass[keep], minlength=len(edges)-1)

    def inverse(self, q):
        target = np.asarray(q)*self.cdf[-1]
        event = np.minimum(np.searchsorted(self.cdf, target, side='right'),
                           len(self.cdf)-1)
        ix = event//2
        t = self.knots[ix].copy()
        continuous = (event % 2 == 1)
        e = event[continuous]
        j = ix[continuous]
        f = np.clip((target[continuous]-self.cdf[e-1])/self.mass[e], 0, 1)
        # Invert the integral of the linear density on this knot interval.
        p = self.left_share[j]
        denom = p + np.sqrt(np.maximum(0, p*p + (1-2*p)*f))
        z = np.divide(f, denom, out=np.zeros_like(f), where=denom > 0)
        t[continuous] += z*(self.knots[j+1]-self.knots[j])
        return t, ~continuous


def _slice_errors(cells, n_strata):
    """Refine a narrow conditional mode before comparing WGD atom masses."""
    peak = np.full(n_strata, -np.inf)
    np.maximum.at(peak, cells.strata, cells.log_mass)
    peak[~np.isfinite(peak)] = 0
    relative_mass = np.exp(cells.log_mass-peak[cells.strata])
    total = np.bincount(cells.strata, weights=relative_mass, minlength=n_strata)
    total[total == 0] = 1
    error = cells.relative_error*relative_mass/total[cells.strata]
    by_slice = np.bincount(cells.strata, weights=error, minlength=n_strata)
    return np.where(by_slice[cells.strata] > 0.15, error, 0)


def _refine(problem, start, stop, log_prior, *, initial_cells=2, tolerance_scale=1.):
    dim = len(problem.alpha)
    if not isinstance(initial_cells, (int, np.integer)) or initial_cells < 2:
        raise ValueError("Quadrature requires at least two initial cells per prior axis")
    axis = np.arange(initial_cells) / initial_cells
    lo = np.array(list(product(axis, repeat=dim)))
    strata = np.repeat(np.arange(len(start)), len(lo))
    lo = np.tile(lo, (len(start), 1))
    cells = _evaluate(problem, start, stop, log_prior, lo, lo+1/initial_cells, strata)
    while True:
        logz = logsumexp(cells.log_mass)
        if not np.isfinite(logz):
            raise _ZeroMass("No finite mass in the one-gain quadrature")
        prob = np.exp(cells.log_mass-logz)
        score = prob*cells.relative_error
        # The initial nodes can align with the peak of just one WGD slice.
        # Each positive slice must resolve its own mass before it can be
        # discarded on the strength of a small global posterior probability.
        pilot = _slice_errors(cells, len(start)) if len(start) > 1 else None
        # A few long cells abutting a narrow peak can have small evidence
        # error yet give posterior draws unrealistically long tails. Limit the
        # total posterior probability assigned to strongly curved cells.
        tails = np.where(cells.relative_error > 0.5, prob, 0)
        if pilot is not None and np.any(pilot):
            score = np.maximum(score, pilot)
        elif tails.sum() > 0.0002:
            score = tails
        elif score.sum() <= 0.025*tolerance_scale:
            coarse = logsumexp(cells.log_coarse)
            if abs(logz-coarse) <= 0.0125*tolerance_scale:
                a, b = _gain_bounds(cells, start, stop)
                marginal = TimingMarginal(a, b, prob[:, None]*_gain_prob(cells),
                                          log_weights=cells.gain_log_mass - logz)
                coarse_prob = np.exp(cells.log_coarse-coarse)
                previous = TimingMarginal(a, b, coarse_prob[:, None]*cells.coarse_gain)
                delta = marginal.inverse(_CHECK_QUANTILES)[0] - previous.inverse(_CHECK_QUANTILES)[0]
                if np.max(np.abs(delta)) <= 0.001*tolerance_scale:
                    return cells, marginal, logz, previous, coarse
        ordered = np.argsort(-score, kind='stable')
        if len(cells.strata) >= 250_000:
            raise _CellBudgetExceeded("One-gain quadrature did not resolve evidence and timing bounds")
        if score[ordered[0]] == 0:
            raise RuntimeError("One-gain quadrature did not resolve evidence and timing bounds")
        n = np.searchsorted(np.cumsum(score[ordered]), 0.7*score.sum()) + 1
        selected = ordered[:min(n, 4096, 250_000-len(ordered))]
        ids = np.concatenate((selected, selected))
        lower, upper = cells.lower[ids].copy(), cells.upper[ids].copy()
        axis = cells.split_axis[selected]
        row = np.arange(len(selected))
        middle = (lower[row, axis]+upper[row, axis])/2
        if np.any((middle <= lower[row, axis]) | (middle >= upper[row, axis])):
            raise RuntimeError("One-gain quadrature reached floating-point resolution")
        upper[row, axis] = middle
        lower[row+len(row), axis] = middle
        split = _evaluate(problem, start, stop, log_prior, lower, upper, cells.strata[ids])
        keep = np.ones(len(ordered), dtype=bool)
        keep[selected] = False
        cells = _take_cells(cells, keep, split)


def _draw(cells, marginal, logz, problem, start, stop, rng, n_draws):
    # Stratify the *marginal gain*. Conditional WGD and share choices below
    # then give joint particles, including discrete or zero-width WGD slices.
    q = (np.arange(n_draws)+rng.random(n_draws))/n_draws
    rng.shuffle(q)
    gains, atoms = marginal.inverse(q)
    dim = len(problem.alpha)
    if dim == 1 and len(start) == 1:
        return gains[:, None], np.zeros(n_draws, dtype=int), np.ones((n_draws, 1))
    selected = np.empty(n_draws, dtype=int)
    gain_hats = np.empty((n_draws, 3))
    weights = np.exp(cells.log_mass-logz)[:, None]*_gain_prob(cells)
    lo, hi = _gain_bounds(cells, start, stop)
    width = hi-lo
    # A unit interval at floating-point resolution is effectively an atom.
    midpoint = lo+width/2
    fixed = (midpoint <= lo) | (midpoint >= hi)
    width = np.where(fixed, 1, width)
    for i, t in enumerate(gains):
        if atoms[i]:
            candidates = np.flatnonzero(fixed & (lo == t))
            hats = np.ones((len(candidates), 3))
        else:
            candidates = np.flatnonzero((~fixed) & (lo <= t) & (hi >= t))
            z = (t-lo[candidates])/width[candidates]
            hats = np.column_stack((4*np.maximum(1-2*z, 0),
                                    2*(1-np.abs(2*z-1)),
                                    4*np.maximum(2*z-1, 0)))
            hats /= width[candidates, None]
        mass = (weights[candidates]*hats).sum(axis=1)
        pick = rng.choice(len(candidates), p=mass/mass.sum())
        selected[i] = candidates[pick]
        gain_hats[i] = hats[pick]
    ids = cells.strata[selected]
    unit = np.empty((n_draws, dim-1))
    if dim > 1:
        indices = _rule(dim)[0]
        cumulative = np.cumsum(cells.node_prob[selected]*gain_hats[:, indices[:, 0]], axis=1)
        targets = rng.random(n_draws)*cumulative[:, -1]
        nodes = np.sum(cumulative < targets[:, None], axis=1)
        mode = indices[nodes, 1:]/2
        z = rng.triangular(np.maximum(mode-0.5, 0), mode, np.minimum(mode+0.5, 1))
        unit = cells.lower[selected, 1:] + (cells.upper[selected, 1:]-cells.lower[selected, 1:])*z
    return gains[:, None], ids, _clone_shares(unit, problem.alpha)


def _integrate_atom_batches(problem, rng, n_draws, start, stop, initial_cells, tolerance_scale):
    """Return a fit when coarse and refined rules agree on the whole mixture."""
    n_atoms = len(start)
    # Interleaving neighboring atoms gives each batch a spread across the WGD
    # posterior. The original atom probabilities are used in the integral.
    count = max(2, (n_atoms + _WGD_BATCH_SIZE - 1) // _WGD_BATCH_SIZE)
    batches = [np.arange(i, n_atoms, count) for i in range(count)]
    log_evidences, spans, log_hats = [], [], []
    coarse_evidences, coarse_hats = [], []
    candidates = []
    while batches:
        indices = batches.pop()
        local = copy(problem)
        local.wgd_values = problem.wgd_values[indices]
        a, b = start[indices], stop[indices]
        try:
            cells, marginal, logz, previous, coarse = _refine(
                local, a, b, np.log(problem.wgd_probs[indices]), initial_cells=initial_cells,
                tolerance_scale=tolerance_scale,
            )
        except _ZeroMass:
            continue
        except _CellBudgetExceeded:
            if len(indices) == 1:
                raise
            batches.extend((indices[::2], indices[1::2]))
            continue
        gains, ids, shares = _draw(cells, marginal, logz, local, a, b, rng, n_draws)
        candidates.append((gains, local.wgd_values[ids], shares))
        log_evidences.append(logz)
        spans.append(marginal._spans)
        log_hats.append(marginal._log_span_mass + logz)
        coarse_evidences.append(coarse)
        coarse_hats.append(previous._span_mass)
        del cells, marginal, previous
    if not log_evidences:
        raise _ZeroMass("No finite mass in the one-gain quadrature")
    logz = logsumexp(log_evidences)
    lo, hi = np.concatenate(spans).T
    log_weights = np.concatenate(log_hats) - logz
    marginal = TimingMarginal(lo, hi, np.exp(log_weights), log_weights=log_weights)
    coarse = logsumexp(coarse_evidences)
    coarse_weights = np.concatenate([h*np.exp(z-coarse) for h, z in zip(coarse_hats, coarse_evidences)])
    previous = TimingMarginal(lo, hi, coarse_weights)
    delta = marginal.inverse(_CHECK_QUANTILES)[0] - previous.inverse(_CHECK_QUANTILES)[0]
    if abs(logz-coarse) > 0.0125 or np.max(np.abs(delta)) > 0.001:
        return None
    # Each batch supplied one joint draw in each equal-probability gain stratum.
    # Evidence-weighted pooling preserves these joint states, and one final
    # stratification limits the gain-CDF archive error to 2/n_draws.
    gains, wgd, shares = (np.concatenate(parts) for parts in zip(*candidates))
    weights = np.repeat(np.exp(np.asarray(log_evidences)-logz), n_draws)
    order = np.argsort(gains[:, 0], kind="stable")
    cdf = np.cumsum(weights[order])
    targets = (np.arange(n_draws)+rng.random(n_draws)) * (cdf[-1]/n_draws)
    rng.shuffle(targets)
    selected = order[np.searchsorted(cdf, targets, side="right").clip(max=len(order)-1)]
    return logz, gains[selected], wgd[selected], shares[selected], marginal


def _solve_atom_batches(problem, rng, n_draws, start, stop, initial_cells):
    """Integrate every WGD atom with bounded cell storage and check the combined fit."""
    # Agreement at a batch's own quantiles does not imply agreement at the
    # mixture's quantiles. Tighten every batch's local tolerances if needed.
    for scale in (1., .25, .0625, .015625):
        result = _integrate_atom_batches(problem, rng, n_draws, start, stop, initial_cells, scale)
        if result is not None:
            return result
    raise RuntimeError("Combined WGD quadrature did not resolve evidence and timing bounds")


def solve_quadrature(problem, rng, n_draws, *, initial_cells=2):
    """Return the one-gain log evidence, joint draws, and fitted timing marginal."""
    if problem.n_gains != 1:
        raise ValueError("One-gain quadrature requires exactly one labeled gain")
    values, probs = problem.wgd_values, problem.wgd_probs
    if problem.independent_wgd:
        # All WGD atoms have identical integrals on routes without a marker.
        values, probs = values[:1], np.ones(1)
    start, stop = problem.bounds(values)
    start = np.asarray(start).reshape(-1)
    stop = np.asarray(stop).reshape(-1)
    if len(problem.alpha) > 2 and len(values) > _WGD_BATCH_SIZE:
        return _solve_atom_batches(problem, rng, n_draws, start, stop, initial_cells)
    try:
        cells, marginal, logz, _, _ = _refine(problem, start, stop, np.log(probs), initial_cells=initial_cells)
    except _CellBudgetExceeded:
        if len(values) == 1:
            raise
    else:
        gains, ids, shares = _draw(cells, marginal, logz, problem, start, stop, rng, n_draws)
        if problem.independent_wgd:
            wgd = rng.choice(problem.wgd_values, n_draws, p=problem.wgd_probs)
        else:
            wgd = values[ids]
        return logz, gains, wgd, shares, marginal
    # Release the exhausted refinement's cell arrays before retrying in batches.
    return _solve_atom_batches(problem, rng, n_draws, start, stop, initial_cells)
