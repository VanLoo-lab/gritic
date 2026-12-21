"""Pool independent waste-free SMC fits per route until segment precision is met."""
from concurrent.futures import FIRST_COMPLETED, wait
import math
import time
import warnings

import numpy as np
from scipy.special import expit, logsumexp, softmax

from gritic import route_smc_numba, validation
from gritic.precisionio import (
    ANCESTORS,
    DEFAULT_ESS_FRACTION,
    INITIAL_POPULATIONS,
    MAX_POPULATIONS,
    POSTERIOR_DRAW_COUNT,
    ROUTE_PROBABILITY_TARGET,
    TAIL_PROB,
    TIMING_TARGET,
)
from gritic.route_smc import sample_population


def populations_needed(ratio, current):
    """Project the next total assuming independent-population SE scales as 1/sqrt(n)."""
    if not math.isfinite(ratio):
        return MAX_POPULATIONS
    if ratio <= 1. or current == MAX_POPULATIONS:
        return current
    projected = min(MAX_POPULATIONS, current * ratio * ratio)
    return max(current + 1, math.ceil(projected))


def _segment_precision_ratio(diagnostics):
    timing_se = diagnostics['timing_se']
    return np.max((
        diagnostics['leading_pair_probability_se'] / ROUTE_PROBABILITY_TARGET,
        diagnostics['max_probability_se'] / ROUTE_PROBABILITY_TARGET,
        0. if timing_se is None else timing_se / TIMING_TARGET,
    ))


def select_population_rows(sizes, count, rng):
    """Draw a uniform subset of joint endpoints and return local indices by population."""
    sizes = np.asarray(sizes, dtype=np.intp)
    total = int(sizes.sum())
    if count <= 0:
        return [np.empty(0, dtype=np.intp) for _ in sizes]
    if total <= count:
        return [np.arange(size, dtype=np.intp) for size in sizes]
    selected = np.sort(rng.choice(total, size=count, replace=False))
    boundaries = np.cumsum(sizes)
    blocks = np.split(selected, np.searchsorted(selected, boundaries[:-1]))
    return [rows - start for rows, start in zip(blocks, boundaries - sizes, strict=True)]


def _endpoints(values):
    """Inclusive 2.5% endpoints of an equal-weight empirical distribution."""
    last = len(values) - 1
    rank = math.ceil(TAIL_PROB * len(values)) - 1
    ordered = np.partition(values, (rank, last - rank), axis=0)
    return ordered[rank], ordered[last - rank]


def _mixture_endpoints(earliest, route_weights):
    """Combine equal-weight rows within each route using the route posterior probabilities."""
    if len(earliest) == 1:
        return _endpoints(earliest[0])
    values = np.concatenate(earliest)
    weights = np.concatenate([np.full(len(times), weight / len(times))
                              for times, weight in zip(earliest, route_weights, strict=True)])
    if weights.min() == weights.max():
        return _endpoints(values)
    order = np.argsort(values, kind='mergesort')
    w = weights[order]
    total = w.sum()
    tail = TAIL_PROB * total
    lower = min(int(np.searchsorted(np.cumsum(w), tail)), len(order) - 1)
    upper = min(int(np.searchsorted(np.cumsum(w[::-1]), tail)), len(order) - 1)
    return values[order[lower]], values[order[-1 - upper]]


def _tail_coverages(values, sizes, endpoints):
    """Inclusive tail probabilities in the pool and after dropping each source population."""
    low, high = endpoints
    hits = np.stack((values <= low, values >= high), axis=-1)
    # Rows are contiguous by source population, including any empty blocks.
    boundaries = np.cumsum(sizes)
    cumulative = np.cumsum(hits, axis=0)[np.maximum(boundaries - 1, 0)]
    cumulative[boundaries == 0] = 0
    counts = np.diff(cumulative, axis=0, prepend=np.zeros_like(cumulative[:1]))
    sums = counts.sum(axis=0)
    remaining = (len(values) - sizes).reshape((-1,) + (1,) * (hits.ndim - 1))
    return np.concatenate(((sums / len(values))[None], (sums - counts) / remaining))


class RoutePool:
    def __init__(self, problem, rng, archive_size):
        self.problem = problem
        self.rng = rng
        self.archive_size = archive_size
        self.gain_count = None
        self.gain_interval_se = np.empty(0)
        self.track_wgd = bool(getattr(problem, "variable_wgd", False)
                              and not problem.independent_wgd)
        self.logz = []
        self.populations = []
        self._archive = None
        self._archive_sizes = None
        self.seconds = 0.

    def record_population(self, logz, gains, wgd, shares, seconds):
        self.logz.append(logz)
        self.populations.append((gains, wgd, shares))
        self.gain_count = gains.shape[1]
        self._archive = None
        self._archive_sizes = None
        self.seconds += seconds

    def add_population(self, ancestors, *, rng=None, ess_fraction=DEFAULT_ESS_FRACTION):
        self.record_population(*_run_timed_population(
            self.problem, ancestors, self.rng if rng is None else rng, ess_fraction,
        ))

    def endpoints(self):
        """All terminal chain endpoints across completed populations, with counts per population."""
        sizes = np.array([len(draws[0]) for draws in self.populations], dtype=np.intp)
        draws = tuple(np.concatenate(arrays) for arrays in zip(*self.populations, strict=True))
        return draws, sizes

    def archive(self):
        if self._archive is None:
            sizes = [len(draws[0]) for draws in self.populations]
            rows = select_population_rows(sizes, self.archive_size, self.rng)
            self._archive_sizes = np.array([len(idx) for idx in rows], dtype=np.intp)
            self._archive = tuple(np.concatenate([array[idx] for array, idx in zip(arrays, rows, strict=True)])
                                  for arrays in zip(*self.populations, strict=True))
        return self._archive

    def evidence(self, selections):
        """Mean evidence on the linear scale for each subset of populations."""
        # Normalize each deletion on its own scale, including when the largest
        # evidence population is the one omitted.
        scaled = np.where(selections, self.logz, -np.inf)
        return logsumexp(scaled, axis=1) - np.log(selections.sum(axis=1))


def _precision(pools, fixed, prior_weights, *, ancestors=ANCESTORS):
    """Estimate numerical error by deleting one population index across all routes."""
    count = len(next(iter(pools.values())).logz)
    selections = np.vstack((np.ones(count, dtype=bool), ~np.eye(count, dtype=bool)))
    estimates = {key: pool.evidence(selections) for key, pool in pools.items()}
    for key, logz in fixed.items():
        estimates[key] = np.full(len(selections), logz)

    # Reciprocal unphased orientations contribute both priors to a single fit.
    # A proven zero-evidence route has no posterior mass in any deletion.
    priors = {}
    for key, weight in prior_weights:
        if fixed.get(key) != -np.inf:
            priors[key] = priors.get(key, 0.) + weight
    keys = list(priors)
    logz = np.column_stack([estimates[key] for key in keys])
    scores = logz + np.log(list(priors.values()))
    posterior_weights = softmax(scores, axis=1)

    def jackknife_changes(values):
        deleted = values[1:]
        return np.sqrt(count - 1) * (deleted - deleted.mean(axis=0))

    # Hold the full-fit leaders fixed across deletions. The conditional
    # probability keeps their comparison informative even in a many-way tie.
    leading = np.argsort(-scores[0], kind='stable')[:2]
    odds_variance = all_pairs_variance = pair_probability_variance = 0.
    if len(keys) > 1:
        first, second = leading
        pair_odds = scores[:, second] - scores[:, first]
        odds_variance = np.mean(jackknife_changes(pair_odds) ** 2)
        pair_probability_variance = np.mean(jackknife_changes(expit(pair_odds)) ** 2)
        changes = jackknife_changes(logz)
        # Use the variance across routes to avoid enumerating all pairs.
        all_pairs_variance = 2 * len(keys) / (len(keys) - 1) * np.var(changes, axis=1).mean()
    probability_se = float(np.sqrt(np.mean(jackknife_changes(posterior_weights) ** 2, axis=0).max()))
    pair_probability_se = float(np.sqrt(pair_probability_variance))

    gain_indices = [i for i, key in enumerate(keys) if key in pools and pools[key].gain_count]
    timing_quantities = ['labeled_gain_times', 'earliest_gain_time'] if gain_indices else []
    if any(key in pools and pools[key].track_wgd for key in keys):
        timing_quantities.append('wgd_time')
    gain_weights = np.zeros_like(logz)
    if gain_indices:
        gain_weights[:, gain_indices] = softmax(scores[:, gain_indices], axis=1)
    earliest = []
    earliest_sizes = []
    labeled_variance = wgd_variance = mixture_variance = 0.
    undefined_timing = False
    for i, key in enumerate(keys):
        pool = pools.get(key)
        if pool is None or not (pool.gain_count or pool.track_wgd):
            continue
        (gains, wgd, _), sizes = pool.endpoints()
        # A deletion that removes every available date cannot estimate timing precision.
        if np.count_nonzero(sizes) <= 1:
            undefined_timing = True
            pool.gain_interval_se = np.full(pool.gain_count, np.nan)
            continue
        if pool.gain_count:
            coverage = _tail_coverages(gains, sizes, _endpoints(gains))
            squared_changes = jackknife_changes(coverage) ** 2
            # Keep the larger endpoint SE for each labeled gain before combining
            # gains, tails and routes for the segment stopping decision.
            pool.gain_interval_se = np.sqrt(squared_changes.mean(axis=0).max(axis=-1))
            labeled_variance += gain_weights[0, i] * squared_changes.mean()
            earliest.append(gains.min(axis=1))
            earliest_sizes.append(sizes)
        if pool.track_wgd:
            coverage = _tail_coverages(wgd, sizes, _endpoints(wgd))
            wgd_variance += posterior_weights[0, i] * np.mean(jackknife_changes(coverage) ** 2)
    if gain_indices and not undefined_timing:
        cutoffs = _mixture_endpoints(earliest, gain_weights[0, gain_indices])
        mixture = np.zeros((len(selections), 2))
        for i, dates, sizes in zip(gain_indices, earliest, earliest_sizes, strict=True):
            mixture += gain_weights[:, i, None] * _tail_coverages(dates, sizes, cutoffs)
        mixture_variance = np.mean(jackknife_changes(mixture) ** 2)
    timing_se = None
    if timing_quantities:
        timing_se = np.inf if undefined_timing else float(np.sqrt(max(labeled_variance, mixture_variance, wgd_variance)))
    diagnostics = dict(ancestors=int(ancestors), populations=count, leading_fit_ids=[keys[i] for i in leading],
                       odds_se=float(np.sqrt(odds_variance)), all_pairs_odds_se=float(np.sqrt(all_pairs_variance)),
                       leading_pair_probability_se=pair_probability_se, max_probability_se=probability_se,
                       timing_se=timing_se, timing_quantities=timing_quantities,
                       clone_share_precision_assessed=False)
    diagnostics['met'] = bool(_segment_precision_ratio(diagnostics) <= 1.)
    return diagnostics


def _run_timed_population(problem, ancestors, rng, ess_fraction):
    start = time.perf_counter()
    logz, gains, wgd, shares = sample_population(problem, ancestors, rng, ess_fraction=ess_fraction)
    return logz, gains, wgd, shares, time.perf_counter() - start


def _problem_work_hint(problem):
    store = getattr(problem, 'mult_probabilities', None)
    groups = 0
    if store is not None:
        for attr in ('non_phased', 'major', 'minor'):
            arr = getattr(store, attr, None)
            if arr is not None:
                groups += arr.weights.size + arr.depth_weights.size
    return max(1, groups) * max(1, getattr(problem, 'n_gains', 1))


def _make_pools(problems, archive_size):
    return {
        key: RoutePool(problem, route_smc_numba.spawn_rngs(problem.route.rng, 1)[0], archive_size)
        for key, problem in problems.items()
    }


def _finalize_pools(pools, diagnostics, diagnostic_seconds):
    results = {}
    for key, pool in pools.items():
        start = time.perf_counter()
        # Each independent run estimates the same evidence irrespective of its chain lengths.
        logz = logsumexp(pool.logz) - np.log(len(pool.logz))
        draws = pool.archive()
        route = getattr(pool.problem, 'route', None)
        if route is not None:
            route.population_log_evidence = np.array(pool.logz, dtype=float)
            route.archive_population_sizes = pool._archive_sizes.copy()
        seconds = pool.seconds + diagnostic_seconds / len(pools) + (time.perf_counter() - start)
        results[key] = (logz, *draws, pool.gain_interval_se, seconds)
    return results, diagnostics


def _can_parallelize():
    return route_smc_numba.get_num_threads() > 1


def _drain_and_raise_first(ordered_futures, in_flight):
    for future in in_flight:
        future.cancel()
    if in_flight:
        wait(in_flight)
    for future in ordered_futures:
        if future.done() and not future.cancelled():
            exc = future.exception()
            if exc is not None:
                raise exc


def solve_routes(problems, fixed, prior_weights, archive_size, *, ess_fraction=DEFAULT_ESS_FRACTION):
    """Grow each sampled route by the same number of independent populations.

    fixed maps parameter-free routes to their exact log evidence. Mirror routes
    can share a fitted key and retain their individual prior weights.
    """
    ess_fraction = validation.validate_ess_fraction(ess_fraction)
    pools = _make_pools(problems, archive_size)
    parallel = _can_parallelize()
    if parallel:
        route_smc_numba.ensure_route_kernel_compiled()
    current, wanted = 0, INITIAL_POPULATIONS
    diagnostic_seconds = 0.
    max_round_tasks = max(INITIAL_POPULATIONS, MAX_POPULATIONS - INITIAL_POPULATIONS) * len(pools)
    with route_smc_numba.thread_pool(
        min(route_smc_numba.get_num_threads(), max(1, max_round_tasks)) if parallel else 1
    ) as executor:
        while current < wanted:
            tasks = [
                (pool, route_smc_numba.spawn_rngs(pool.rng, 1)[0])
                for _ in range(current, wanted)
                for pool in pools.values()
            ]
            if executor is not None and len(tasks) > 1:
                order = sorted(
                    range(len(tasks)),
                    key=lambda idx: -_problem_work_hint(tasks[idx][0].problem),
                )
                futures = [None] * len(tasks)
                for idx in order:
                    pool, pop_rng = tasks[idx]
                    futures[idx] = executor.submit(
                        _run_timed_population, pool.problem, ANCESTORS, pop_rng, ess_fraction,
                    )
                in_flight = set(futures)
                try:
                    while in_flight:
                        done, in_flight = wait(in_flight, return_when=FIRST_COMPLETED)
                        for future in done:
                            if future.exception() is not None:
                                _drain_and_raise_first(futures, in_flight)
                except BaseException:
                    for future in in_flight:
                        future.cancel()
                    if in_flight:
                        wait(in_flight)
                    raise
                for (pool, _), future in zip(tasks, futures, strict=True):
                    logz, gains, wgd, shares, seconds = future.result()
                    pool.record_population(logz, gains, wgd, shares, seconds)
            else:
                for pool, pop_rng in tasks:
                    pool.add_population(ANCESTORS, rng=pop_rng, ess_fraction=ess_fraction)
            current = wanted
            start = time.perf_counter()
            diagnostics = _precision(pools, fixed, prior_weights)
            diagnostic_seconds += time.perf_counter() - start
            wanted = populations_needed(_segment_precision_ratio(diagnostics), current)
    if not diagnostics['met']:
        warnings.warn(f"SMC precision target unmet after {current} independent populations: "
                      f"{diagnostics}", RuntimeWarning, stacklevel=2)
    return _finalize_pools(pools, diagnostics, diagnostic_seconds)


def solve_segment_batch(segment_specs, archive_size, *, ess_fraction=DEFAULT_ESS_FRACTION):
    """Solve multiple independent segments concurrently while matching single-segment results.

    Each entry in ``segment_specs`` is ``(problems, fixed, prior_weights)``.
    """
    ess_fraction = validation.validate_ess_fraction(ess_fraction)
    segment_specs = list(segment_specs)
    if not segment_specs:
        return []
    if len(segment_specs) == 1 or not _can_parallelize():
        return [
            solve_routes(problems, fixed, prior_weights, archive_size, ess_fraction=ess_fraction)
            for problems, fixed, prior_weights in segment_specs
        ]

    route_smc_numba.ensure_route_kernel_compiled()
    states = []
    for problems, fixed, prior_weights in segment_specs:
        states.append({
            'pools': _make_pools(problems, archive_size),
            'fixed': fixed,
            'prior_weights': prior_weights,
            'current': 0,
            'wanted': INITIAL_POPULATIONS,
            'diagnostic_seconds': 0.0,
            'tasks': [],
            'futures': [],
            'pending': 0,
            'diagnostics': None,
            'result': None,
            'unmet_warning': None,
        })

    def enqueue_round(executor, seg_index, in_flight, future_to_seg):
        state = states[seg_index]
        tasks = [
            (pool, route_smc_numba.spawn_rngs(pool.rng, 1)[0])
            for _ in range(state['current'], state['wanted'])
            for pool in state['pools'].values()
        ]
        order = sorted(
            range(len(tasks)),
            key=lambda idx: -_problem_work_hint(tasks[idx][0].problem),
        )
        futures = [None] * len(tasks)
        for idx in order:
            pool, pop_rng = tasks[idx]
            fut = executor.submit(_run_timed_population, pool.problem, ANCESTORS, pop_rng, ess_fraction)
            futures[idx] = fut
            in_flight.add(fut)
            future_to_seg[fut] = seg_index
        state['tasks'] = tasks
        state['futures'] = futures
        state['pending'] = len(tasks)

    total_initial_tasks = sum(INITIAL_POPULATIONS * len(st['pools']) for st in states)
    with route_smc_numba.thread_pool(
        min(route_smc_numba.get_num_threads(), max(1, total_initial_tasks))
    ) as executor:
        in_flight = set()
        future_to_seg = {}
        # Submit heaviest segments first so long segments start immediately.
        seg_order = sorted(
            range(len(states)),
            key=lambda idx: -sum(_problem_work_hint(p.problem) for p in states[idx]['pools'].values()),
        )
        for seg_index in seg_order:
            enqueue_round(executor, seg_index, in_flight, future_to_seg)

        try:
            while in_flight:
                done, in_flight = wait(in_flight, return_when=FIRST_COMPLETED)
                failed = any(fut.exception() is not None for fut in done)
                if failed:
                    for fut in in_flight:
                        fut.cancel()
                    if in_flight:
                        wait(in_flight)
                    for state in states:
                        for fut in state['futures']:
                            if fut.done() and not fut.cancelled():
                                exc = fut.exception()
                                if exc is not None:
                                    raise exc
                ready_segments = []
                for fut in done:
                    seg_index = future_to_seg.pop(fut)
                    states[seg_index]['pending'] -= 1
                    if states[seg_index]['pending'] == 0:
                        ready_segments.append(seg_index)
                for seg_index in ready_segments:
                    state = states[seg_index]
                    for (pool, _), fut in zip(state['tasks'], state['futures'], strict=True):
                        logz, gains, wgd, shares, seconds = fut.result()
                        pool.record_population(logz, gains, wgd, shares, seconds)
                    state['tasks'] = []
                    state['futures'] = []
                    state['current'] = state['wanted']
                    start = time.perf_counter()
                    diagnostics = _precision(state['pools'], state['fixed'], state['prior_weights'])
                    state['diagnostic_seconds'] += time.perf_counter() - start
                    state['diagnostics'] = diagnostics
                    state['wanted'] = populations_needed(_segment_precision_ratio(diagnostics), state['current'])
                    if state['current'] < state['wanted']:
                        enqueue_round(executor, seg_index, in_flight, future_to_seg)
                    else:
                        if not diagnostics['met']:
                            state['unmet_warning'] = (
                                f"SMC precision target unmet after {state['current']} "
                                f"independent populations: {diagnostics}"
                            )
                        state['result'] = _finalize_pools(
                            state['pools'], diagnostics, state['diagnostic_seconds'],
                        )
        except BaseException:
            for fut in in_flight:
                fut.cancel()
            if in_flight:
                wait(in_flight)
            raise

    for state in states:
        if state['unmet_warning'] is not None:
            warnings.warn(state['unmet_warning'], RuntimeWarning, stacklevel=2)
    return [state['result'] for state in states]
