"""Continuous sample WGD timing from the product of one-gain class densities."""

import numpy as np
from scipy.interpolate import PPoly
from scipy.special import logsumexp

from gritic.distributiontools import EQUAL_TAILED, IntervalSpec
from gritic.timingio import WGD_TIMING_QUANTILE_COUNT


# Two-point Gauss–Legendre on [0, 1] integrates any cubic exactly.
_GAUSS = (1 + np.array([-1, 1]) / np.sqrt(3)) / 2


def _log_endpoints(marginal, knots):
    """One-sided log densities on a refinement of a class's original intervals."""
    indices = np.searchsorted(marginal.knots, knots[:-1], side="right") - 1
    inside = (indices >= 0) & (indices < len(marginal.knots) - 1)
    result = np.full((len(indices), 2), -np.inf)
    source = indices[inside]
    starts = marginal.knots[source]
    width = marginal.knots[source + 1] - starts
    points = np.stack((knots[:-1][inside], knots[1:][inside]), axis=1)
    # Calculate both interpolation weights directly, including near either end.
    with np.errstate(divide="ignore"):
        log_left = np.log((marginal.knots[source + 1, None] - points) / width[:, None])
        log_right = np.log((points - starts[:, None]) / width[:, None])
    result[inside] = np.logaddexp(log_left + marginal.log_left_density[source, None],
                                  log_right + marginal.log_right_density[source, None])
    return result


class WGDPosterior:
    """Normalized product of up to three piecewise-linear timing densities.

    The class fits use a uniform timing prior and separate nuisance clone shares.
    The stored factors have unit maximum on each span. Their removed scales enter
    the log mass, preserving overlap even when the fitted modes are far apart.
    """

    def __init__(self, marginals):
        marginals = tuple(marginals)
        if not 1 <= len(marginals) <= 3:
            raise ValueError("WGD timing requires one to three pooled copy-number classes")
        if any(np.any(m.atom_mass > 0) for m in marginals):
            raise ValueError("Pooled WGD classes require continuous timing densities")
        self.knots = np.unique(np.concatenate([m.knots for m in marginals]))
        self._width = np.diff(self.knots)
        logs = np.stack([_log_endpoints(m, self.knots) for m in marginals], axis=1)
        scales = logs.max(axis=2)
        log_scale = scales.sum(axis=1)
        supported = np.flatnonzero(np.isfinite(log_scale))
        if not supported.size:
            raise ValueError("Pooled WGD classes have no common timing support")
        self._support = (self.knots[supported[0]], self.knots[supported[-1] + 1])
        # Outside support at least one factor is identically zero.
        factors = np.exp(logs - np.where(np.isfinite(scales), scales, 0.)[:, :, None])
        self._left = factors[:, :, 0]
        self._right = factors[:, :, 1]
        self._unit_mass = self._primitive(np.arange(len(self._width)), np.ones_like(self._width))
        with np.errstate(divide="ignore"):
            log_mass = log_scale + np.log(self._width) + np.log(self._unit_mass)
        mass = np.exp(log_mass - logsumexp(log_mass))
        self._cumulative = np.r_[0., np.cumsum(mass)]
        self._cumulative /= self._cumulative[-1]
        self._height = np.exp(log_scale - log_scale.max())

    def _density(self, index, fraction):
        """Density of the rescaled product in local [0,1] coordinates."""
        u = np.clip(np.asarray(fraction), 0., 1.)[..., None]
        return np.prod((1 - u) * self._left[index] + u * self._right[index], axis=-1)

    def _primitive(self, index, fraction):
        u = np.asarray(fraction)[..., None] * _GAUSS
        return fraction * self._density(index[..., None], u).mean(axis=-1)

    def cdf(self, time):
        t = np.asarray(time, dtype=float)
        index = np.clip(np.searchsorted(self.knots, t, side="right") - 1, 0, len(self._width) - 1)
        u = np.clip((t - self.knots[index]) / self._width[index], 0., 1.)
        partial = self._primitive(index, u)
        fraction = np.divide(partial, self._unit_mass[index], out=np.zeros_like(u),
                             where=self._unit_mass[index] > 0)
        return self._cumulative[index] + fraction * (self._cumulative[index+1] - self._cumulative[index])

    def quantile(self, probability):
        p = np.asarray(probability, dtype=float)
        if not np.all(np.isfinite(p) & (p >= 0) & (p <= 1)):
            raise ValueError("WGD quantile probabilities must be finite and in [0, 1]")
        index = np.minimum(np.searchsorted(self._cumulative[1:], p), len(self._width) - 1)
        mass = self._cumulative[index+1] - self._cumulative[index]
        target = np.divide(p - self._cumulative[index], mass, out=np.zeros_like(p), where=mass > 0)
        target *= self._unit_mass[index]
        lo, hi = np.zeros_like(p), np.ones_like(p)
        for _ in range(54):
            mid = (lo + hi) * .5
            advance = self._primitive(index, mid) < target
            lo, hi = np.where(advance, mid, lo), np.where(advance, hi, mid)
        answer = self.knots[index] + self._width[index] * hi
        return np.where(p == 0, self._support[0], np.where(p == 1, self._support[1], answer))[()]

    def representative_times(self):
        """Equal-mass midpoint quantiles for downstream gain fits."""
        count = WGD_TIMING_QUANTILE_COUNT
        return self.quantile((np.arange(count) + .5) / count)

    def _most_mass(self, width):
        """Globally maximize F(t+width)-F(t) using its piecewise-cubic derivative."""
        first, last = self._support
        ends = np.unique(np.clip(np.r_[self.knots, self.knots - width], first, last - width))
        if len(ends) == 1:
            return first, self.cdf(first + width) - self.cdf(first)
        spans = np.diff(ends)
        # Split wherever either end of the sliding window crosses a spline knot.
        # Interpolate the cubic derivative on each normalized span to avoid high
        # polynomial coefficients on very narrow pieces of the time axis.
        points = ends[:-1, None] + spans[:, None] * np.array([0., 1/3, 2/3, 1.])
        midpoint = ends[:-1] + .5 * spans
        def heights(offset):
            indices = np.searchsorted(self.knots, midpoint + offset, side="right") - 1
            indices = np.clip(indices, 0, len(self._width) - 1)
            u = (points + offset - self.knots[indices, None]) / self._width[indices, None]
            return self._height[indices, None] * self._density(indices[:, None], u)

        values = heights(width) - heights(0.)
        # Newton's forward differences at 0, 1/3, 2/3, 1 in the power basis.
        differences = np.diff(values, axis=1)
        first_diff = differences[:, 0]
        differences = np.diff(differences, axis=1)
        second_diff = differences[:, 0]
        third_diff = differences[:, 1] - second_diff
        coef = np.stack((4.5 * third_diff, 4.5 * (second_diff - third_diff),
                         3 * first_diff - 1.5 * second_diff + third_diff, values[:, 0]))
        roots = PPoly(coef, np.arange(len(ends))).roots(discontinuity=False, extrapolate=False)
        roots = roots[np.isfinite(roots)]
        index = np.clip(roots.astype(int), 0, len(spans)-1)
        candidates = np.r_[ends, ends[index] + (roots - index) * spans[index]]
        mass = self.cdf(candidates + width) - self.cdf(candidates)
        best = np.argmax(mass)
        return candidates[best], mass[best]

    def interval(self, spec):
        if not isinstance(spec, IntervalSpec):
            raise TypeError("interval must be an IntervalSpec")
        if spec.width == 1:
            return self._support
        tail = (1 - spec.width) * .5
        a, b = self.quantile([tail, 1 - tail])
        if spec.method == EQUAL_TAILED:
            return a, b
        # The largest attainable mass is monotone in window width, even for a
        # multimodal density with gaps. Bisect to obtain the shortest interval.
        lo, hi = 0., b - a
        for _ in range(52):
            width = (lo + hi) * .5
            start, mass = self._most_mass(width)
            if mass >= spec.width - 4 * np.finfo(float).eps * spec.width:
                hi, a = width, start
            else:
                lo = width
        return a, a + hi
