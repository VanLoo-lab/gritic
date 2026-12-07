"""Pool four independent waste-free SMC fits per route and estimate segment precision."""
import time
import warnings
import zlib

import numpy as np
from scipy.special import logsumexp, softmax

from gritic.route_smc import sample_population


LOG_ODDS_TARGET = .10
TIMING_TARGET = .005
ANCESTORS = 256
POPULATIONS = 4
# Bin the full population on a timing grid much finer than the endpoint target.
GRID = 4096
PROBS = (.025, .975)


def _histograms(gains):
    columns = np.column_stack((gains, gains.min(axis=1)))
    bins = np.clip(np.rint(columns * GRID).astype(int), 0, GRID)
    return np.stack([np.bincount(x, minlength=GRID + 1) for x in bins.T]).astype(np.uint32)


def _endpoints(masses):
    cdf = np.cumsum(masses, axis=-1)
    return np.stack([(cdf < q * cdf[..., -1:]).sum(axis=-1) / GRID for q in PROBS], axis=-1)


def _tail_order(gains):
    cuts = np.quantile(gains, PROBS, axis=0)
    strata = (gains > cuts[0]).astype(np.uint8) + (gains > cuts[1])
    return np.lexsort((gains.min(axis=1), *strata.T))


def _pick_strata(order, count, rng):
    positions = (np.arange(count) + rng.random(count)) * (len(order) / count)
    return order[np.minimum(positions.astype(int), len(order) - 1)]


def stratified_indices(gains, count, rng):
    """Keep aligned joint states, stratifying first by labeled 95% tails, then earliest gain."""
    return _pick_strata(_tail_order(gains), count, rng)


class RoutePool:
    def __init__(self, problem, rng, archive_size):
        self.problem = problem
        self.rng = rng
        self.archive_size = archive_size
        self.candidate_size = 4 * archive_size
        self.endpoint_targets = None
        self.histograms = []
        self.logz = []
        self.candidates = []
        self.seconds = 0.

    def _thin(self, draws, count):
        # Source rows remain in tail-stratified order. One common offset gives
        # a systematic subset without replacement, including for count == 1.
        idx = ((np.arange(count) + self.rng.random()) * (len(draws[0]) / count)).astype(int)
        return tuple(values[idx] for values in draws)

    def add_population(self, ancestors):
        start = time.perf_counter()
        logz, gains, wgd, shares = sample_population(self.problem, ancestors, self.rng)
        self.logz.append(logz)
        # Keep exact bin counts for every population while hundreds of routes may be live.
        self.histograms.append(zlib.compress(_histograms(gains).tobytes(), level=1))
        # As populations arrive each earlier fraction can only decrease. Its
        # rounded-up quota bounds how many joint draws the final archive needs.
        quotas = np.ceil(self.candidate_size * softmax(self.logz)).astype(int)
        for i, old in enumerate(self.candidates):
            if len(old[0]) > quotas[i]:
                self.candidates[i] = (self._thin(old, quotas[i]) if quotas[i]
                                      else tuple(values[:0].copy() for values in old))
        ids = stratified_indices(gains, quotas[-1], self.rng) if quotas[-1] else []
        self.candidates.append(tuple(v[ids] for v in (gains, wgd, shares)))
        self.seconds += time.perf_counter()-start

    def archive(self):
        # Allocate candidates by pooled evidence mass. Each population gets
        # within one candidate of its exact quota before final stratification.
        cdf = np.cumsum(softmax(self.logz))
        cdf[-1] = 1.
        positions = (np.arange(self.candidate_size) + self.rng.random()) / self.candidate_size
        counts = np.bincount(np.searchsorted(cdf, positions, side='right'), minlength=len(cdf))
        selected = [self._thin(draws, count) for draws, count in zip(self.candidates, counts) if count]
        gains, wgd, shares = (np.concatenate(parts, axis=0) for parts in zip(*selected))
        order = _tail_order(gains)
        best = _pick_strata(order, self.archive_size, self.rng)
        if self.endpoint_targets is not None:
            # Compare alternative compressions of the same posterior to the
            # uncompressed weighted CDF. This selection only affects the
            # published joint archive. The precision check uses all states.
            coords = np.column_stack((gains, gains.min(axis=1)))
            def loss(ids):
                error = np.quantile(coords[ids], PROBS, axis=0).T - self.endpoint_targets
                return max(np.mean(error[:-1]**2), np.mean(error[-1]**2))
            best_loss = loss(best)
            for _ in range(7):
                ids = _pick_strata(order, self.archive_size, self.rng)
                candidate_loss = loss(ids)
                if candidate_loss < best_loss:
                    best, best_loss = ids, candidate_loss
        return gains[best], wgd[best], shares[best]

    def evidence(self, selections):
        """Mean evidence and normalized posterior weights for each subset of populations."""
        # Normalize each deletion on its own scale, including when the largest
        # evidence population is the one omitted.
        scaled = np.where(selections, self.logz, -np.inf)
        logz = logsumexp(scaled, axis=1) - np.log(selections.sum(axis=1))
        return logz, softmax(scaled, axis=1)

    def timing_summaries(self, fractions):
        # Reconstruct one route at a time; every population has unit CDF
        # mass before weighting, even when the final trajectory lengths differ.
        hist = np.stack([np.frombuffer(zlib.decompress(data), dtype=np.uint32)
                         for data in self.histograms])
        hist = hist.reshape(len(hist), -1, GRID + 1)
        fractions = fractions / hist[:, -1, :].sum(axis=1)
        masses = (fractions @ hist.reshape(len(hist), -1)).reshape((-1, *hist.shape[1:]))
        return _endpoints(masses[:, :-1]), masses[:, -1]


def _precision(pools, fixed, prior_weights, *, ancestors=ANCESTORS):
    """Estimate numerical error by deleting one population index across all routes."""
    count = len(next(iter(pools.values())).logz)
    selections = np.vstack((np.ones(count, dtype=bool), ~np.eye(count, dtype=bool)))
    estimates = {key: pool.evidence(selections) for key, pool in pools.items()}
    for key, (logz, _) in fixed.items():
        estimates[key] = (np.full(len(selections), logz), None)

    # Mirror routes retain their individual model priors and share every perturbation.
    keys = [key for key, _ in prior_weights]
    logz = np.column_stack([estimates[key][0] for key in keys])
    log_prior = np.log([weight for _, weight in prior_weights])

    def jackknife_changes(values):
        deleted = values[1:]
        return np.sqrt(count - 1) * (deleted - deleted.mean(axis=0))

    changes = jackknife_changes(logz)
    if len(keys) == 1:
        odds_variance = np.mean(changes ** 2)
    else:
        # Use the variance across routes to avoid enumerating all pairs.
        all_pairs = 2 * len(keys) / (len(keys) - 1) * np.var(changes, axis=1).mean()
        first, second = np.argsort(logz[0] + log_prior)[-2:]
        leading = np.mean((changes[:, first] - changes[:, second]) ** 2)
        odds_variance = max(all_pairs, leading)

    gain_routes = [i for i, key in enumerate(keys) if key in pools or fixed[key][1] is not None]
    mixture_weights = softmax((logz + log_prior)[:, gain_routes], axis=1)
    columns = {}
    for column, i in enumerate(gain_routes):
        columns.setdefault(keys[i], []).append(column)
    mixture = np.zeros((len(selections), GRID + 1))
    labeled_variance = 0.
    for key, indices in columns.items():
        weight = mixture_weights[:, indices].sum(axis=1)
        if key in pools:
            endpoints, earliest = pools[key].timing_summaries(estimates[key][1])
            pools[key].endpoint_targets = np.vstack((endpoints[0], _endpoints(earliest[0])))
            labeled_variance += weight[0] * np.mean(jackknife_changes(endpoints) ** 2)
        else:
            earliest = fixed[key][1]
        mixture += weight[:, None] * earliest
    mixture_variance = np.mean(jackknife_changes(_endpoints(mixture)) ** 2)
    odds_se = float(np.sqrt(odds_variance))
    timing_se = float(np.sqrt(max(labeled_variance, mixture_variance)))
    return dict(ancestors=int(ancestors), populations=count, odds_se=odds_se, timing_se=timing_se,
                met=odds_se <= .75 * LOG_ODDS_TARGET and timing_se <= .75 * TIMING_TARGET)


def solve_routes(problems, fixed, prior_weights, archive_size):
    """Fit four equal-sized populations per SMC route and report segment-wide precision.

    fixed maps a route key to (log evidence, normalized earliest-time histogram
    or None for a route without gains). prior_weights can repeat fitted keys.
    """
    pools = {key: RoutePool(problem, problem.route.rng, archive_size)
             for key, problem in problems.items()}
    for _ in range(POPULATIONS):
        for pool in pools.values():
            pool.add_population(ANCESTORS)

    start = time.perf_counter()
    diagnostics = _precision(pools, fixed, prior_weights)
    diagnostic_seconds = time.perf_counter() - start
    if not diagnostics['met']:
        warnings.warn(f"SMC precision target unmet after {POPULATIONS} independent populations: "
                      f"{diagnostics}", RuntimeWarning, stacklevel=2)
    results = {}
    for key, pool in pools.items():
        start = time.perf_counter()
        # Each independent run estimates the same evidence irrespective of its chain lengths.
        logz = logsumexp(pool.logz) - np.log(len(pool.logz))
        draws = pool.archive()
        seconds = pool.seconds + diagnostic_seconds / len(pools) + (time.perf_counter() - start)
        results[key] = (logz, *draws, seconds)
    return results, diagnostics
