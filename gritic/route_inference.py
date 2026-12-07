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
# Bin the full population finely enough to locate pooled 95% interval endpoints cleanly.
GRID = 4096
TAIL_PROB = .025
PROBS = (TAIL_PROB, 1. - TAIL_PROB)


def _histograms(columns):
    bins = np.clip(np.rint(columns * GRID).astype(int), 0, GRID)
    return np.stack([np.bincount(x, minlength=GRID + 1) for x in bins.T]).astype(np.uint32)


def _endpoints(masses):
    cdf = np.cumsum(masses, axis=-1)
    return np.stack([(cdf < q * cdf[..., -1:]).sum(axis=-1) / GRID for q in PROBS], axis=-1)


def _endpoint_coverage(masses):
    """Evaluate tail probabilities at the pooled 2.5% and 97.5% endpoint bins across folds."""
    total = masses.sum(axis=-1, keepdims=True)
    pmf = np.divide(masses, total, out=np.zeros_like(masses, dtype=float), where=total > 0)
    lower_cdf = np.cumsum(pmf, axis=-1)
    upper_cdf = np.cumsum(pmf[..., ::-1], axis=-1)[..., ::-1]
    last = masses.shape[-1] - 1
    lower_bin = np.minimum((lower_cdf[0] < TAIL_PROB).sum(axis=-1), last)
    upper_bin = np.maximum(last - (upper_cdf[0] < TAIL_PROB).sum(axis=-1), 0)
    lower_idx = np.broadcast_to(np.expand_dims(lower_bin, -1), (*lower_cdf.shape[:-1], 1))
    upper_idx = np.broadcast_to(np.expand_dims(upper_bin, -1), (*upper_cdf.shape[:-1], 1))
    lower = np.take_along_axis(lower_cdf, lower_idx, axis=-1)[..., 0]
    upper = np.take_along_axis(upper_cdf, upper_idx, axis=-1)[..., 0]
    return np.stack((lower, upper), axis=-1)


def _tail_order(gains, wgd, shares):
    if not gains.shape[1]:
        # With no gains, stratify the conditional WGD or the remaining clone shares.
        return np.argsort(wgd if np.isfinite(wgd).all() and np.ptp(wgd) else shares[:, -1])
    cuts = np.quantile(gains, PROBS, axis=0)
    strata = (gains > cuts[0]).astype(np.uint8) + (gains > cuts[1])
    return np.lexsort((gains.min(axis=1), *strata.T))


def _pick_strata(order, count, rng):
    positions = (np.arange(count) + rng.random(count)) * (len(order) / count)
    return order[np.minimum(positions.astype(int), len(order) - 1)]


class RoutePool:
    def __init__(self, problem, rng, archive_size):
        self.problem = problem
        self.rng = rng
        self.archive_size = archive_size
        self.candidate_size = 4 * archive_size
        self.endpoint_targets = None
        self.histograms = []
        self.gain_count = None
        self.track_wgd = bool(getattr(problem, "variable_wgd", False)
                              and not problem.independent_wgd)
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
        self.gain_count = gains.shape[1]
        columns = [gains, gains.min(axis=1)] if self.gain_count else []
        if self.track_wgd:
            columns.append(wgd)
        if columns:
            hist = _histograms(np.column_stack(columns))
            self.histograms.append(zlib.compress(hist.tobytes(), level=1))
        # As populations arrive each earlier fraction can only decrease. Its
        # rounded-up quota bounds how many joint draws the final archive needs.
        quotas = np.ceil(self.candidate_size * softmax(self.logz)).astype(int)
        for i, old in enumerate(self.candidates):
            if len(old[0]) > quotas[i]:
                self.candidates[i] = (self._thin(old, quotas[i]) if quotas[i]
                                      else tuple(values[:0].copy() for values in old))
        ids = _pick_strata(_tail_order(gains, wgd, shares), quotas[-1], self.rng) if quotas[-1] else []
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
        order = _tail_order(gains, wgd, shares)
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
        return masses


def _precision(pools, fixed, prior_weights, *, ancestors=ANCESTORS):
    """Estimate numerical error by deleting one population index across all routes."""
    count = len(next(iter(pools.values())).logz)
    selections = np.vstack((np.ones(count, dtype=bool), ~np.eye(count, dtype=bool)))
    estimates = {key: pool.evidence(selections) for key, pool in pools.items()}
    for key, logz in fixed.items():
        estimates[key] = (np.full(len(selections), logz), None)

    # Mirror routes retain their individual model priors and share every perturbation.
    # A fixed route with exactly zero likelihood cannot contribute to odds
    # or timing summaries. Subtracting its infinite log odds is undefined.
    prior_weights = [(key, weight) for key, weight in prior_weights if fixed.get(key) != -np.inf]
    keys = [key for key, _ in prior_weights]
    logz = np.column_stack([estimates[key][0] for key in keys])
    log_prior = np.log([weight for _, weight in prior_weights])

    def jackknife_changes(values):
        deleted = values[1:]
        return np.sqrt(count - 1) * (deleted - deleted.mean(axis=0))

    # A sole supported route has posterior probability one in every deletion.
    odds_variance = 0.
    if len(keys) > 1:
        changes = jackknife_changes(logz)
        # Use the variance across routes to avoid enumerating all pairs.
        all_pairs = 2 * len(keys) / (len(keys) - 1) * np.var(changes, axis=1).mean()
        first, second = np.argsort(logz[0] + log_prior)[-2:]
        leading = np.mean((changes[:, first] - changes[:, second]) ** 2)
        odds_variance = max(all_pairs, leading)

    posterior_weights = softmax(logz + log_prior, axis=1)
    columns = {}
    for i, key in enumerate(keys):
        columns.setdefault(key, []).append(i)
    gain_indices = [i for i, key in enumerate(keys) if key in pools and pools[key].gain_count]
    gain_weights = np.zeros_like(logz)
    if gain_indices:
        gain_weights[:, gain_indices] = softmax((logz + log_prior)[:, gain_indices], axis=1)
    mixture = np.zeros((len(selections), GRID + 1))
    labeled_variance = wgd_variance = mixture_variance = 0.
    for key, pool in pools.items():
        if not pool.histograms:
            continue
        indices = columns[key]
        masses = pool.timing_summaries(estimates[key][1])
        if pool.gain_count:
            g = pool.gain_count
            coverage = _endpoint_coverage(masses[:, :g])
            earliest = masses[:, g]
            pool.endpoint_targets = np.vstack((_endpoints(masses[0, :g]), _endpoints(earliest[0])))
            weight = gain_weights[:, indices].sum(axis=1)
            labeled_variance += weight[0] * np.mean(jackknife_changes(coverage) ** 2)
            mixture += weight[:, None] * earliest
        if pool.track_wgd:
            changes = jackknife_changes(_endpoint_coverage(masses[:, -1]))
            wgd_variance += posterior_weights[0, indices].sum() * np.mean(changes**2)
    if gain_indices:
        mixture_variance = np.mean(jackknife_changes(_endpoint_coverage(mixture)) ** 2)
    odds_se = float(np.sqrt(odds_variance))
    timing_se = float(np.sqrt(max(labeled_variance, mixture_variance, wgd_variance)))
    return dict(ancestors=int(ancestors), populations=count, odds_se=odds_se, timing_se=timing_se,
                met=odds_se <= .75 * LOG_ODDS_TARGET and timing_se <= TIMING_TARGET)


def solve_routes(problems, fixed, prior_weights, archive_size):
    """Fit four equal-sized populations per SMC route and report segment-wide precision.

    fixed maps parameter-free routes to their exact log evidence. Mirror routes
    can share a fitted key and retain their individual prior weights.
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
