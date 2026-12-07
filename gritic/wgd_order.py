"""Order gains and WGD within a joint copy-number history."""

import networkx as nx
import numpy as np


def _forest_order(nodes, parents, rng):
    """Order each parent before its tied descendants, shuffling unrelated sibling subtrees."""
    children = {node: [] for node in nodes}
    roots = []
    for node in nodes:
        siblings = children.get(parents[node], roots)
        siblings.append(node)
    order = []

    def visit(siblings):
        if rng is not None and len(siblings) > 1:
            rng.shuffle(siblings)
        for node in siblings:
            order.append(node)
            visit(children[node])

    visit(roots)
    if len(order) != len(nodes):
        raise ValueError('Tied gains contain a parent cycle')
    return order


def _order_tie(events, parents, before_wgd, after_wgd, rng):
    clock = len(parents)
    if clock not in events:
        return _forest_order(events, parents, rng)

    gains = [node for node in events if node != clock]
    before = {node for node in gains if before_wgd[node]}
    free = {node for node in gains if not before_wgd[node] and not after_wgd[node]}
    # Each connected family of tied, unconstrained gains shares its side coin.
    # A shared coin preserves both fair marginals and parent–child order.
    for node in _forest_order([n for n in gains if n in free], parents, None):
        parent = parents[node]
        is_before = (parent in before) if parent in free else rng.integers(2)
        if is_before:
            before.add(node)
    early = _forest_order([n for n in gains if n in before], parents, rng)
    late = _forest_order([n for n in gains if n not in before], parents, rng)
    return [*early, clock, *late]


def timing_ranks(times, wgd_times, before_wgd, after_wgd, rng, *, gain_parents=None):
    """Rank a joint history from one. The WGD rank is zero when its date is absent.

    Each unconstrained gain tied with WGD has a fair chance of preceding it.
    Tied related gains preserve ancestry, and tied sibling subtrees are shuffled
    on each side of WGD. Return gain ranks in column order and one WGD rank per row.
    """
    times = np.asarray(times)
    dates = np.atleast_2d(times)
    clocks = np.broadcast_to(np.asarray(wgd_times), (len(dates),))
    has_wgd = np.isfinite(clocks)
    all_dates = np.column_stack((dates, np.where(has_wgd, clocks, np.inf)))
    order = np.argsort(all_dates, axis=1, kind='stable')
    ordered_dates = np.take_along_axis(all_dates, order, axis=1)
    ties = ordered_dates[:, 1:] == ordered_dates[:, :-1]
    if ties.any():
        wgd = dates.shape[1]
        parents = [-1] * wgd if gain_parents is None else gain_parents
        if rng is None:
            rng = np.random.default_rng()
        for row in np.flatnonzero(ties.any(axis=1)):
            # Consecutive true edges identify a block of equal-date events.
            adjacent = np.flatnonzero(ties[row])
            for edges in np.split(adjacent, np.flatnonzero(np.diff(adjacent) != 1) + 1):
                first, stop = edges[0], edges[-1] + 2
                events = order[row, first:stop].tolist()
                order[row, first:stop] = _order_tie(events, parents, before_wgd, after_wgd, rng)
    ranks = np.empty(order.shape, dtype=np.int64)
    np.put_along_axis(ranks, order, np.arange(1, order.shape[1] + 1)[None, :], axis=1)
    ranks[~has_wgd, -1] = 0
    gain_ranks = ranks[:, :-1].reshape(times.shape)
    clock_ranks = ranks[:, -1]
    return gain_ranks, clock_ranks[0] if times.ndim == 1 else clock_ranks


class RouteEventOrder:
    """Topology used to classify gains and identify lineages that cross WGD."""

    def __init__(self, tree, node_order):
        index = {node: i for i, node in enumerate(node_order)}
        markers = {node for node in node_order if tree.nodes[node]['WGD_Symbol']}
        before = set().union(*(nx.ancestors(tree, node) for node in markers))
        after = set().union(*(nx.descendants(tree, node) for node in markers))
        gains = [node for node in node_order if tree.out_degree(node) == 2 and node not in markers]
        gain_index = {node: i for i, node in enumerate(gains)}
        self.gain_indices = np.asarray([index[node] for node in gains], dtype=int)
        self.before_wgd = np.asarray([node in before for node in gains], dtype=bool)
        self.after_wgd = np.asarray([node in after for node in gains], dtype=bool)
        self.gain_parents = [gain_index.get(next(tree.predecessors(n), None), -1) for n in gains]
        marked_path = before | after | markers
        implicit = [n for n in node_order if n not in marked_path]
        self.loss_nodes = np.asarray([index[n] for n in implicit], dtype=int)
        self.loss_parents = np.asarray([index.get(next(tree.predecessors(n), None), -1)
                                        for n in implicit], dtype=int)

    def ranks(self, node_timing, wgd_timing, rng):
        return timing_ranks(node_timing[self.gain_indices].T, wgd_timing,
                            self.before_wgd, self.after_wgd, rng, gain_parents=self.gain_parents)

    def loss_crossings(self, node_timing, wgd_timing, gain_before):
        """One implicit post-WGD loss for each unmarked lineage spanning doubling."""
        before = node_timing < wgd_timing
        before[self.gain_indices] = gain_before.T
        # Terminal endpoints tied at the sampling date follow WGD. A root branch
        # starts before WGD even when its time is zero.
        end_after = ~before[self.loss_nodes] & np.isfinite(node_timing[self.loss_nodes])
        parent_before = np.broadcast_to(wgd_timing >= 0, end_after.shape).copy()
        has_parent = self.loss_parents >= 0
        parent_before[has_parent] = before[self.loss_parents[has_parent]]
        return parent_before & end_after
