from bisect import bisect_left, bisect_right
from dataclasses import dataclass, field
from fractions import Fraction
from itertools import accumulate
from operator import index as integer_index

import numpy as np

from gritic import validation
from gritic.timingio import ROUTE_PARTICLE_TIMING_TOLERANCE


HPD = 'hpd'
EQUAL_TAILED = 'equal-tailed'
INTERVAL_METHODS = (EQUAL_TAILED, HPD)


@dataclass(frozen=True)
class IntervalSpec:
    width: float
    method: str = EQUAL_TAILED

    def __post_init__(self):
        object.__setattr__(
            self, 'width',
            validation.validate_proportion(
                self.width, 'interval width', allow_zero=False,
            ),
        )
        if self.method not in INTERVAL_METHODS:
            raise ValueError(
                'interval method must be one of: '
                + ', '.join(INTERVAL_METHODS)
            )


DEFAULT_POSTERIOR_SUMMARY_INTERVAL = IntervalSpec(0.95)


@dataclass(frozen=True)
class TimingIntervalConfig:
    """All user-configurable intervals emitted or used by GRITIC."""

    route_gain: IntervalSpec = field(
        default_factory=lambda: IntervalSpec(0.95)
    )
    wgd_overlap: IntervalSpec = field(
        default_factory=lambda: IntervalSpec(0.9)
    )
    sample_wgd: IntervalSpec = field(
        default_factory=lambda: IntervalSpec(0.9)
    )
    posterior_summary: IntervalSpec = field(
        default_factory=lambda: DEFAULT_POSTERIOR_SUMMARY_INTERVAL
    )

    def __post_init__(self):
        for name in (
            'route_gain',
            'wgd_overlap',
            'sample_wgd',
            'posterior_summary',
        ):
            if not isinstance(getattr(self, name), IntervalSpec):
                raise TypeError(f'{name} must be an IntervalSpec')


DEFAULT_TIMING_INTERVALS = TimingIntervalConfig()


def get_interval_bounds(samples, interval):
    """Compute sample bounds with ArviZ, preserving missing and full-range results."""
    if not isinstance(interval, IntervalSpec):
        raise TypeError('interval must be an IntervalSpec')

    values = np.asarray(samples, dtype=float)
    if values.ndim != 1:
        raise ValueError('interval samples must be one-dimensional')
    if values.size == 0:
        raise ValueError('interval samples must not be empty')
    if not np.isfinite(values).all():
        return np.nan, np.nan

    # Load ArviZ only when intervals on posterior draws are requested.
    from arviz_stats.base import array_stats

    # ArviZ's nearest HDI requires prob < 1. At full probability both
    # interval methods span the observed range, which ETI handles directly.
    if interval.method == EQUAL_TAILED or interval.width == 1.0:
        bounds = array_stats.eti(values, prob=interval.width, axis=0)
    else:
        bounds = array_stats.hdi(
            values, prob=interval.width, axis=0, method='nearest',
        )
    return float(bounds[0]), float(bounds[1])


def binary64_units(values):
    """Express dyadic values as integers on a common power-of-two scale."""
    ratios = [value.as_integer_ratio() for value in values]
    bits = max(denominator.bit_length() for _, denominator in ratios)
    units = [numerator << (bits - denominator.bit_length()) for numerator, denominator in ratios]
    return units, 1 << (bits - 1)


def clonal_timing_quantiles(
    breakpoints, piece_masses, probabilities, *, side='left', mass_scale=None,
):
    """Invert a normalized piecewise-uniform clonal timing CDF on [0, 1].

    The side chooses the end of a zero-density gap at a quantile boundary.
    Fractional probabilities can identify a tail between adjacent floats.
    With a positive integer mass_scale, piece_masses are nonnegative integer
    numerators over that common denominator and are inverted exactly.
    Total mass must be within 1e-12 of one. The supplied masses are used
    directly so that representable boundaries on either side of a gap survive.
    """
    breakpoints = np.asarray(breakpoints, dtype=np.float64)
    if side not in ('left', 'right'):
        raise ValueError("side must be 'left' or 'right'")
    if (breakpoints.ndim != 1 or breakpoints.size < 2 or not np.isfinite(breakpoints).all()
            or not np.all(breakpoints[1:] > breakpoints[:-1])):
        raise ValueError('breakpoints must be a finite, strictly increasing vector')
    if breakpoints[0] < -ROUTE_PARTICLE_TIMING_TOLERANCE or breakpoints[-1] > 1 + ROUTE_PARTICLE_TIMING_TOLERANCE:
        raise ValueError('clonal breakpoints must lie in [0, 1] within timing tolerance')
    piece_masses = np.asarray(piece_masses, dtype=np.float64 if mass_scale is None else object)
    if piece_masses.shape != (breakpoints.size - 1,):
        raise ValueError('expected one mass per piece between consecutive breakpoints')
    if mass_scale is None:
        if not np.isfinite(piece_masses).all():
            raise ValueError('piece masses must be finite')
    else:
        mass_scale = validation.validate_integer(mass_scale, 'mass_scale', minimum=1)
        # Convert fixed-width NumPy integers to Python integers before adding.
        try:
            piece_masses = np.fromiter(map(integer_index, piece_masses), dtype=object)
        except TypeError as error:
            raise ValueError('scaled piece masses must be integer numerators') from error
    if (piece_masses < 0).any():
        raise ValueError('piece masses must be nonnegative')
    positive = piece_masses > 0
    if not positive.any():
        raise ValueError('at least one piece must have positive mass')
    starts = breakpoints[:-1][positive]
    ends = breakpoints[1:][positive]
    units = piece_masses[positive]
    if mass_scale is None:
        units, mass_scale = binary64_units(units)
    cumulative_units = list(accumulate(units))
    if abs(cumulative_units[-1] - mass_scale) * 10**12 > mass_scale:
        raise ValueError('piece masses must be normalized to one within 1e-12')
    targets = np.asarray(probabilities)
    quantiles = np.empty(targets.shape)
    for i, target in enumerate(targets.flat):
        if target <= 0:
            quantiles.flat[i] = starts[0]
            continue
        if target >= 1:
            quantiles.flat[i] = ends[-1]
            continue
        if np.isnan(float(target)):
            quantiles.flat[i] = np.nan
            continue
        numerator, denominator = target.as_integer_ratio()
        target_units, remainder = divmod(numerator * mass_scale, denominator)
        search = bisect_right if remainder or side == 'right' else bisect_left
        index = search(cumulative_units, target_units)
        if index == len(units):
            quantiles.flat[i] = ends[-1]
        elif remainder == 0 and target_units == cumulative_units[index]:
            quantiles.flat[i] = ends[index]
        else:
            previous = cumulative_units[index] - units[index]
            fraction = Fraction(
                numerator * mass_scale - previous * denominator,
                units[index] * denominator,
            )
            # Interpolate only the two selected breakpoints and round once.
            start, end = Fraction(starts[index]), Fraction(ends[index])
            quantiles.flat[i] = start + fraction * (end - start)
    return np.clip(quantiles, 0.0, 1.0)[()]


#thanks to 
#https://www.geeksforgeeks.org/find-the-point-where-maximum-intervals-overlap/
#for the basic idea
def get_ids_with_maximum_overlap(segment_ci_store,segment_width_store):

    if not segment_ci_store:
        raise ValueError('At least one timing interval is required')

    segment_ids_sorted_by_ci_low = sorted(segment_ci_store.keys(),key=lambda segment_id:segment_ci_store[segment_id][0])
    segment_ids_sorted_by_ci_high= sorted(segment_ci_store.keys(),key=lambda segment_id:segment_ci_store[segment_id][1])
    
    current_segments_in = [segment_ids_sorted_by_ci_low[0]]
    segments_with_max_overlap = list(current_segments_in)
    max_segment_overlap_width = sum([segment_width_store[segment_id] for segment_id in current_segments_in])

    n_segments = len(segment_ci_store.keys())
    i = 1
    j = 0
    best_overlap_timing = segment_ci_store[segment_ids_sorted_by_ci_low[0]][0]
    while i<n_segments and j <n_segments:
        next_arrival_time = segment_ci_store[segment_ids_sorted_by_ci_low[i]][0]
        next_leaving_time = segment_ci_store[segment_ids_sorted_by_ci_high[j]][1]


        if next_arrival_time <= next_leaving_time:
            joining_segment_id = segment_ids_sorted_by_ci_low[i]

            current_segments_in.append(joining_segment_id)
            
            current_segment_overlap_width = sum([segment_width_store[segment_id] for segment_id in current_segments_in])
            if current_segment_overlap_width > max_segment_overlap_width:
                segments_with_max_overlap = list(current_segments_in)
                max_segment_overlap_width = current_segment_overlap_width
                best_overlap_timing = next_arrival_time
            i += 1
        else:
            leaving_segment_id = segment_ids_sorted_by_ci_high[j]
            current_segments_in.remove(leaving_segment_id)
            j+=1
    return segments_with_max_overlap,max_segment_overlap_width,best_overlap_timing
