from dataclasses import dataclass, field

import numpy as np

from gritic import validation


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


def clonal_timing_quantiles(breakpoints, piece_masses, probabilities, *, side='left'):
    """Invert a normalized piecewise-uniform clonal timing CDF on [0, 1].

    The side chooses the end of a zero-density gap at a quantile boundary.
    """
    positive = piece_masses > 0.0
    starts = breakpoints[:-1][positive]
    ends = breakpoints[1:][positive]
    masses = piece_masses[positive]
    cumulative = np.cumsum(masses)
    cumulative[-1] = 1.0
    previous = np.concatenate(([0.0], cumulative[:-1]))
    probabilities = np.asarray(probabilities, dtype=np.float64)
    indices = np.searchsorted(cumulative, probabilities, side=side)
    indices = np.minimum(indices, cumulative.size - 1)
    mass_in_bin = np.clip(probabilities - previous[indices], 0.0, masses[indices])
    quantiles = starts[indices] + (mass_in_bin / masses[indices]) * (ends[indices] - starts[indices])
    return np.clip(quantiles, 0.0, 1.0)


def clonal_timing_interval(breakpoints, piece_masses, interval):
    """Find exact equal-tailed or shortest contiguous credible bounds.

    Within each pair of breakpoints timing is uniform, with its normalized
    probability given by piece_masses. No sampling is needed.
    """
    positive = piece_masses > 0.0
    starts = breakpoints[:-1][positive]
    ends = breakpoints[1:][positive]
    if interval.width == 1.0:
        return float(starts[0]), float(min(ends[-1], 1.0))
    if interval.method == EQUAL_TAILED:
        tail = (1.0 - interval.width) / 2.0
        return clonal_timing_quantiles(
            breakpoints, piece_masses, [tail, 1.0 - tail],
        )

    cumulative = np.cumsum(piece_masses[positive])
    cumulative[-1] = 1.0
    previous = np.concatenate(([0.0], cumulative[:-1]))

    # Between density breakpoints, Q(p + width) - Q(p) is linear.
    # Its minimum therefore has at least one endpoint at a breakpoint.
    # Check both endpoint families; skip zero-density gaps at either end.
    left_candidates = previous <= 1.0 - interval.width
    right_candidates = cumulative >= interval.width
    lows = np.concatenate((
        starts[left_candidates],
        clonal_timing_quantiles(
            breakpoints, piece_masses,
            cumulative[right_candidates] - interval.width, side='right',
        ),
    ))
    highs = np.concatenate((
        clonal_timing_quantiles(
            breakpoints, piece_masses,
            previous[left_candidates] + interval.width,
        ),
        ends[right_candidates],
    ))
    lengths = highs - lows
    # Break numerical ties toward the earliest interval, as in GRITIC.
    tied = np.flatnonzero(
        lengths <= lengths.min() + 8 * np.finfo(np.float64).eps
    )
    best = tied[np.argmin(lows[tied])]
    return float(lows[best]), float(min(highs[best], 1.0))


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
