"""Ordered gain times and multiplicity likelihoods for one route."""

import math
from functools import cached_property, lru_cache

import numpy as np
from scipy.special import xlog1py, xlogy

from gritic.route_smc_numba import jeffreys_cdf, jeffreys_quantile
from gritic.sampletools import nonnegative_multiplicity_mass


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


class EmpiricalWGD:
    """Distinct saved WGD times and their masses, shared by the route catalogue."""

    def __init__(self, draws):
        draws = np.asarray(draws, dtype=float)
        if (draws.ndim != 1 or not draws.size
                or not np.all(np.isfinite(draws) & (draws >= 0) & (draws <= 1))):
            raise ValueError("WGD timing requires an empirical distribution on [0, 1]")
        self.values, counts = np.unique(draws, return_counts=True)
        self.probabilities = counts / draws.size


class RouteProblem:
    """Labeled cumulative gain times, empirical WGD time, and clone shares.

    Gain columns follow RouteTree.timeable_nodes. Rows are joint particles.
    Non-WGD samples carry NaN WGD times. WGD-positive samples retain their
    empirical times even when the particular route has no marked WGD nodes.
    """

    def __init__(self, route, mult_probabilities, wgd_timing_distribution):
        self.route = route
        self.mult_probabilities = mult_probabilities
        # The candidate and pooled WGD fits use a single free gain as the
        # clock. In a segment fit the WGD atoms below always remain empirical.
        priors = route.priors
        timing = priors.wgd_timing_prior if route.wgd_clock else priors.gain_timing_prior
        self.jeffreys_timing = timing == 'jeffreys'
        # Base Dirichlet for log-ratio proposals. The first split has two
        # equal shapes even when the conditional peak split uses another law.
        k = mult_probabilities.n_subclones
        mass = 0.5 if priors.subclonal_mass_prior == 'jeffreys' else 1.0
        split = 0.5 if priors.subclone_split_prior == 'jeffreys' else 1.0
        self.alpha = np.full(k + 1, split if k > 1 else mass)
        self.alpha[0] = mass
        if route.wgd_status:
            empirical = (wgd_timing_distribution if isinstance(wgd_timing_distribution, EmpiricalWGD)
                         else EmpiricalWGD(wgd_timing_distribution))
            self.wgd_values, self.wgd_probs = empirical.values, empirical.probabilities
        else:
            self.wgd_values = np.array([np.nan])
            self.wgd_probs = np.array([1.0])
        self.variable_wgd = len(self.wgd_values) > 1

        tree = route.route_tree
        nodes = tree.non_phased_node_order
        index = {node: i for i, node in enumerate(nodes)}
        gains = tree.timeable_nodes
        self.n_gains = len(gains)
        self._gain_nodes = tree.event_order.gain_indices
        self._wgd_nodes = np.asarray([index[node] for node in tree.wgd_nodes], dtype=int)
        self.independent_wgd = self.variable_wgd and self._wgd_nodes.size == 0
        self._parents = np.array([
            index.get(tree.node_attributes[node]['Predecessor'], -1) for node in nodes
        ], dtype=int)
        self._children = np.flatnonzero(self._parents >= 0)
        self._child_parents = self._parents[self._children]
        self._gain_parents = tuple(tree.event_order.gain_parents)
        self._before_wgd = tree.event_order.before_wgd
        self._after_wgd = tree.event_order.after_wgd
        self._cuts, self._subtree_sizes = _forest_partitions(
            self._gain_parents, tuple(self._before_wgd), tuple(self._after_wgd),
            bool(self._wgd_nodes.size),
        )
        if len(self._cuts) > 1:
            # Remove common powers of w and 1-w so endpoint atoms give the
            # uniform law on their reduced-dimensional slice as well.
            k = np.sum(self._cuts, axis=1)
            self._cut_counts = np.unique(k)
            self._groups = [np.flatnonzero(k == count) for count in self._cut_counts]
            volumes = 1. / np.prod(self._subtree_sizes, axis=1, dtype=float)
            self._group_volumes = np.array([math.fsum(volumes[group]) for group in self._groups])
            self._within_group = [volumes[group] / total for group, total
                                  in zip(self._groups, self._group_volumes)]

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
        # In prior CDF coordinates the ordered forest is uniform. Transform
        # its WGD boundary, never the law used to select the WGD atom.
        split = wgd if self._wgd_nodes.size else np.zeros(n)
        if self.jeffreys_timing:
            split = jeffreys_cdf(split)
        cut_indices = np.zeros(n, dtype=int)
        if len(self._cuts) > 1:
            # All cuts with the same number of pre-WGD gains share the same
            # WGD factor. The workspace scales with the number of particles
            # and gains, independently of the size of the shared WGD pool.
            k = self._cut_counts
            w = split[:, None]
            masses = (w ** (k - k[0]) * (1-w) ** (k[-1]-k)) * self._group_volumes
            cum = np.cumsum(masses, axis=1)
            cum /= cum[:, -1:]
            groups = np.sum(cum <= rng.random(n)[:, None], axis=1)
            for i, (cuts, prob) in enumerate(zip(self._groups, self._within_group)):
                mask = groups == i
                cut_indices[mask] = rng.choice(cuts, size=mask.sum(), p=prob)
        before = self._cuts[cut_indices]
        sizes = self._subtree_sizes[cut_indices]
        # For a subtree of s gains, its first time has a Beta(1,s) law
        # relative to its interval. Conditional on it the child subtrees
        # are independent uniform forests on the remainder of the interval.
        fractions = -np.expm1(-rng.exponential(size=(n, self.n_gains)) / sizes)
        gains = np.empty_like(fractions)
        for i, p in enumerate(self._gain_parents):
            low = np.where(before[:, i], 0.0, split)
            high = np.where(before[:, i], split, 1.0)
            if p >= 0:
                low = np.where(before[:, p] == before[:, i], gains[:, p], low)
            gains[:, i] = low + (high - low) * fractions[:, i]
        if self.jeffreys_timing:
            gains = jeffreys_quantile(gains)
        shares = np.ones((n, self.alpha.size))
        if self.alpha.size > 1:
            masses = rng.dirichlet([self.alpha[0], self.alpha[0]], size=n)
            shares[:, 0] = masses[:, 0]
            shares[:, 1:] = masses[:, 1:]
            if self.alpha.size > 2:
                shares[:, 1:] *= rng.dirichlet(self.alpha[1:], size=n)
            if not np.all(np.isfinite(shares) & (shares > 0)):
                raise FloatingPointError('Invalid Dirichlet-tree prior draw')
        return gains, wgd, shares

    def free_gains(self, wgd):
        """Mask out gains pinned by an endpoint WGD atom."""
        w = np.atleast_1d(wgd)[:, None]
        return ~(((w == 0) & self._before_wgd) | ((w == 1) & self._after_wgd))

    def has_empty_detection_support(self):
        """Prove zero evidence only if no prior slice can produce all observed phases."""
        # Each open-interval clock has the same forced equalities. At either
        # endpoint the clock also pins every gain constrained beyond that end.
        for clock in (0., .5, 1.):
            if self.route.wgd_status:
                represented = ((self.wgd_values > 0) & (self.wgd_values < 1)
                               if clock == .5 else self.wgd_values == clock)
                if not represented.any():
                    continue
            elif clock != .5:
                continue
            gains = np.where(self.free_gains([clock]), np.nan, clock)
            fixed_times = self._all_times(gains, [clock])[0]
            parent_times = np.zeros_like(fixed_times)
            parent_times[self._children] = fixed_times[self._child_parents]
            # Only edges with equal *fixed* endpoint times are necessarily
            # zero. NaN denotes a free coordinate and retains that edge.
            possible = self._timing_matrix[fixed_times != parent_times].any(axis=0)
            if self.mult_probabilities.has_detectable_states(possible):
                return False
        return True

    @cached_property
    def wgd_log_volumes(self):
        """Log volume of the full-dimensional gain region at each WGD atom.

        A cut with k preceding gains scales as w**k * (1-w)**(n_gains-k)
        where w is the gain prior CDF at the empirical WGD date.
        At an endpoint that pins gains this volume is zero. Its prior lives
        on a lower-dimensional slice sampled by the joint timing refresh.
        """
        if len(self._cuts) == 1:
            log_volume = -math.fsum(np.log(self._subtree_sizes[0]))
            if not self._wgd_nodes.size:
                return np.full(self.wgd_values.shape, log_volume)
            counts, log_volumes = [self._cuts[0].sum()], [log_volume]
        else:
            counts, log_volumes = self._cut_counts, np.log(self._group_volumes)
        w = jeffreys_cdf(self.wgd_values) if self.jeffreys_timing else self.wgd_values
        total = np.full_like(w, -np.inf)
        for k, log_volume in zip(counts, log_volumes):
            term = log_volume + xlogy(k, w) + xlog1py(self.n_gains - k, -w)
            total = np.logaddexp(total, term)
        return total

    def wgd_feasible(self, gains, wgd):
        """Whether each proposed WGD time preserves the order of fixed gains."""
        w = np.asarray(wgd).reshape(-1, 1)
        return ((gains[:, self._before_wgd] <= w).all(axis=1)
                & (gains[:, self._after_wgd] >= w).all(axis=1))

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
        durations = self._durations(times)
        nonnegative_multiplicity_mass(durations, out=durations)
        mults = durations @ self._timing_matrix
        m = self.route.major_cn
        for block in (mults[:, :m], mults[:, m:2*m], mults[:, 2*m:]):
            if block.shape[1]:
                block /= block.sum(axis=1, keepdims=True)
        if self.alpha.size > 1:
            shares = nonnegative_multiplicity_mass(shares)
            mults *= shares[:, :1]
            mults = np.concatenate((mults, shares[:, 1:]), axis=1)
        return times, mults

    def log_likelihood(self, gains, wgd, shares):
        """Score each joint particle with the segment's grouped read likelihood."""
        _, mults = self.states(gains, wgd, shares)
        return self.mult_probabilities.evaluate_likelihood_array(mults)
