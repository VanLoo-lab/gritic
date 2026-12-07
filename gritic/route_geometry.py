"""Conditional uniform gain timings and multiplicity likelihoods for one route."""

from functools import lru_cache

import numpy as np


@lru_cache(maxsize=512)
def _forest_partitions(parents, before_wgd, after_wgd, has_marker):
    """Precompute the possible sets of gains preceding the fixed WGD time.

    Within either side of a cut the gains form a forest. Its ordered region
    on a unit time interval has volume 1 / product(subtree sizes). This sums
    over every ordering within a side without enumerating those orderings.
    """
    d = len(parents)
    optional = [i for i in range(d) if not before_wgd[i] and not after_wgd[i]]
    cuts = []
    sizes = []
    for mask in range(1 << len(optional) if has_marker else 1):
        before = list(before_wgd)
        for bit, i in enumerate(optional):
            before[i] = bool(mask & (1 << bit))
        # Every free parent of a pre-WGD gain must also precede WGD.
        if any(before[i] and p >= 0 and not before[p] for i, p in enumerate(parents)):
            continue
        subtree = np.ones(d, dtype=int)
        for i in reversed(range(d)):
            p = parents[i]
            if p >= 0 and before[i] == before[p]:
                subtree[p] += subtree[i]
        cuts.append(before)
        sizes.append(subtree)
    return np.asarray(cuts, dtype=bool), np.asarray(sizes, dtype=int)


class RouteProblem:
    """Labeled cumulative gain times, empirical WGD time, and clone shares.

    Gain columns follow RouteTree.timeable_nodes. Rows are joint particles.
    Non-WGD samples carry NaN WGD times. WGD-positive samples retain their
    empirical times even when the particular route has no marked WGD nodes.
    """

    def __init__(self, route, mult_probabilities, alpha, wgd_timing_distribution):
        self.route = route
        self.mult_probabilities = mult_probabilities
        self.alpha = np.asarray(alpha, dtype=float)
        if (self.alpha.ndim != 1 or self.alpha.size == 0
                or not np.all(np.isfinite(self.alpha) & (self.alpha > 0))):
            raise ValueError("Clone-share Dirichlet parameters must be finite and positive")
        if route.wgd_status:
            empirical = np.asarray(wgd_timing_distribution, dtype=float)
            if (empirical.ndim != 1 or empirical.size == 0
                    or not np.all(np.isfinite(empirical) & (empirical >= 0) & (empirical <= 1))):
                raise ValueError("WGD timing requires an empirical distribution on [0, 1]")
            self.wgd_values, counts = np.unique(empirical, return_counts=True)
            self.wgd_probs = counts / empirical.size
        else:
            self.wgd_values = np.array([np.nan])
            self.wgd_probs = np.array([1.0])
        self.variable_wgd = len(self.wgd_values) > 1

        tree = route.route_tree
        nodes = tree.non_phased_node_order
        index = {node: i for i, node in enumerate(nodes)}
        gains = tree.timeable_nodes
        self.n_gains = len(gains)
        gain_index = {node: i for i, node in enumerate(gains)}
        self._gain_nodes = np.asarray([index[node] for node in gains], dtype=int)
        self._wgd_nodes = np.asarray([index[node] for node in tree.wgd_nodes], dtype=int)
        self.independent_wgd = self.variable_wgd and self._wgd_nodes.size == 0
        self._parents = np.array([
            index.get(tree.node_attributes[node]['Predecessor'], -1) for node in nodes
        ], dtype=int)
        self._children = np.flatnonzero(self._parents >= 0)
        self._child_parents = self._parents[self._children]
        self._gain_parents = tuple(
            gain_index.get(tree.node_attributes[node]['Predecessor'], -1) for node in gains
        )

        # Propagate marker ancestry and descendancy once in topological order.
        before = np.zeros(len(nodes), dtype=bool)
        after = np.zeros(len(nodes), dtype=bool)
        before[self._wgd_nodes] = True
        after[self._wgd_nodes] = True
        for i in self._children[::-1]:
            before[self._parents[i]] |= before[i]
        for i in self._children:
            after[i] |= after[self._parents[i]]
        self._before_wgd = before[self._gain_nodes]
        self._after_wgd = after[self._gain_nodes]
        self._cuts, self._subtree_sizes = _forest_partitions(
            self._gain_parents, tuple(self._before_wgd), tuple(self._after_wgd),
            bool(self._wgd_nodes.size),
        )
        if len(self._cuts) > 1:
            # Remove common powers of w and 1-w so endpoint atoms give the
            # uniform law on their reduced-dimensional slice as well.
            k = np.sum(self._cuts, axis=1)
            w = self.wgd_values[:, None]
            weights = (w ** (k - k.min()) * (1 - w) ** (k.max() - k)
                       / np.prod(self._subtree_sizes, axis=1))
            self._cut_cdf = np.cumsum(weights / weights.sum(axis=1, keepdims=True), axis=1)
            self._cut_cdf[:, -1] = 1.0

        self._timing_matrix = tree.timing_matrix
        gain_slopes = np.zeros((len(nodes), len(gains)))
        gain_slopes[self._gain_nodes, np.arange(len(gains))] = 1.0
        self._period_slopes = self._durations(gain_slopes.T).T

    def draw_prior(self, n, rng):
        """Independently draw gains conditional on each sampled WGD atom."""
        if self.variable_wgd:
            atoms = rng.choice(len(self.wgd_values), size=n, p=self.wgd_probs)
        else:
            atoms = np.zeros(n, dtype=int)
        wgd = self.wgd_values[atoms]
        cut_indices = np.zeros(n, dtype=int)
        if len(self._cuts) > 1:
            # Process by atom to avoid an n_particles x n_partitions allocation.
            for i in np.unique(atoms):
                rows = np.flatnonzero(atoms == i)
                cut_indices[rows] = np.searchsorted(self._cut_cdf[i], rng.random(rows.size), side='right')
        before = self._cuts[cut_indices]
        sizes = self._subtree_sizes[cut_indices]
        # For a subtree of s gains, its first time has a Beta(1,s) law
        # relative to its interval. Conditional on it the child subtrees
        # are independent uniform forests on the remainder of the interval.
        fractions = -np.expm1(-rng.exponential(size=(n, self.n_gains)) / sizes)
        gains = np.empty_like(fractions)
        split = wgd if self._wgd_nodes.size else np.zeros(n)
        for i, p in enumerate(self._gain_parents):
            low = np.where(before[:, i], 0.0, split)
            high = np.where(before[:, i], split, 1.0)
            if p >= 0:
                low = np.where(before[:, p] == before[:, i], gains[:, p], low)
            gains[:, i] = low + (high - low) * fractions[:, i]
        shares = (rng.dirichlet(self.alpha, size=n) if self.alpha.size > 1
                  else np.ones((n, 1)))
        return gains, wgd, shares

    def free_gains(self, wgd):
        """Mask out gains pinned by an endpoint WGD atom."""
        w = np.atleast_1d(wgd)[:, None]
        return ~(((w == 0) & self._before_wgd) | ((w == 1) & self._after_wgd))

    def bounds(self, wgd):
        """Return lower and upper limits of a single gain at each WGD time."""
        if self.n_gains != 1:
            raise ValueError("Single-gain bounds require exactly one gain")
        w = np.asarray(wgd, dtype=float)
        return (w if self._after_wgd[0] else np.zeros_like(w),
                w if self._before_wgd[0] else np.ones_like(w))

    def _all_times(self, gains, wgd):
        times = np.ones((len(gains), len(self._parents)))
        times[:, self._gain_nodes] = gains
        if self._wgd_nodes.size:
            times[:, self._wgd_nodes] = np.asarray(wgd).reshape(-1, 1)
        return times

    def _durations(self, times):
        durations = times.copy()
        durations[:, self._children] -= times[:, self._child_parents]
        return durations

    def chord(self, gains, wgd, directions):
        """Signed distances to the two ends of each feasible timing chord."""
        times = self._all_times(gains, wgd)
        durations = self._durations(times)
        slopes = np.asarray(directions) @ self._period_slopes.T
        crosses = np.divide(-durations, slopes, where=slopes != 0, out=np.zeros_like(slopes))
        lo = np.max(crosses, axis=1, where=slopes > 0, initial=-np.inf)
        hi = np.min(crosses, axis=1, where=slopes < 0, initial=np.inf)
        # Stationary gains impose no bound on the line parameter, which may
        # still move clone shares in the joint sampler.
        return lo, hi

    def states(self, gains, wgd, shares):
        """Return cumulative node times and the full GRITIC multiplicity states."""
        times = self._all_times(gains, wgd)
        mults = self._durations(times) @ self._timing_matrix
        m = self.route.major_cn
        for block in (mults[:, :m], mults[:, m:2*m], mults[:, 2*m:]):
            if block.shape[1]:
                block /= block.sum(axis=1, keepdims=True)
        if self.alpha.size > 1:
            mults *= shares[:, :1]
            mults = np.concatenate((mults, shares[:, 1:]), axis=1)
        return times, mults

    def log_likelihood(self, gains, wgd, shares):
        """Score each joint particle with the segment's grouped read likelihood."""
        _, mults = self.states(gains, wgd, shares)
        return self.mult_probabilities.evaluate_likelihood_array(mults)
