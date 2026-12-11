import os
import json
import secrets
import stat
from collections.abc import Sized
from contextlib import contextmanager, nullcontext
from numbers import Integral, Real

import warnings

import pandas as pd
import numpy as np
import networkx as nx
from gritic.route_catalogue import get_routes

from scipy.special import logsumexp, softmax

from gritic.sampletools import (
    MULT_NEGATIVE_TOLERANCE,
    MultProbabilityStore,
    Segment,
    get_major_cn_mode,
)
from gritic import dataloader, outputtools, precisionio, progress, route_inference, route_smc_numba, tableio, timingio, validation
from gritic.route_geometry import EmpiricalWGD, RouteProblem
from gritic.route_smc import UnresolvedRouteFitError
from gritic.wgd_posterior import fit_pooled_wgd
from gritic.diagnostics import RunDiagnostics, write_diagnostics as publish_diagnostics
from gritic.outcomes import IneligibleSampleError
from gritic.distributiontools import (
    DEFAULT_TIMING_INTERVALS,
    TimingIntervalConfig,
    get_interval_bounds,
)
from gritic.tableschemas import (
    COUNT_GROUP_LIKELIHOOD_BASE_COLUMNS,
    COUNT_GROUP_TABLE_COLUMNS,
    GAIN_TIMING_TABLE_COLUMNS,
    LIKELIHOOD_CONTEXT_TABLE_COLUMNS,
    PHASE_GROUP_TABLE_COLUMNS,
    ROUTE_PARTICLES_REPRESENTATION,
    ROUTE_TABLE_COLUMNS,
    SEGMENT_CONTEXT_TABLE_COLUMNS,
    SEGMENT_GROUP_TABLE_COLUMNS,
    TIMING_REPRESENTATION_COLUMN,
    UNIFORM_NO_GAIN_REPRESENTATION,
)
from gritic.timingio import write_timing_archive


import time

import gritic.distributiontools as distributiontools
import gritic.treetools as treetools
from gritic.route_tree import RouteTree

import gritic.posteriortablegen as posteriortablegen

import pathlib


MIN_WGD_MUTATIONS = 10
ROUTE_CONDITIONAL_SAMPLE_COUNT = route_inference.POSTERIOR_DRAW_COUNT
# Bound simultaneous per-segment posterior output while still sharing costly
# route geometry across high-copy-number segment pairs.
SHARED_FIT_OUTPUT_MEMORY_BUDGET = 1_900_000_000
SUBCLONE_FRACTION_PRIOR_MODES = ('adjusted', 'supplied')
DEFAULT_SUBCLONE_FRACTION_PRIOR = 'adjusted'
DEFAULT_UNORDERED_BALANCED_ROUTE_PRIOR = False


_MIRROR_ALLELE = {
    'Major': 'Minor',
    'Minor': 'Major',
}


def is_uniform_no_gain_route_tree(route_tree):
    """Return whether every mutation-bearing copy spans the full [0, 1]."""
    if route_tree.major_cn != 1 or route_tree.minor_cn not in (0, 1):
        return False

    nodes = list(route_tree.non_phased_node_order)
    if not nodes or route_tree.timeable_nodes or route_tree.wgd_nodes:
        return False

    for node in nodes:
        attributes = route_tree.node_attributes[node]
        if (
            attributes['Predecessor'] is not None
            or attributes['Successors']
            or attributes['Multiplicity'] != 1
        ):
            return False
    return True


def validate_subclone_fraction_prior(subclone_fraction_prior):
    if subclone_fraction_prior not in SUBCLONE_FRACTION_PRIOR_MODES:
        permitted = ', '.join(SUBCLONE_FRACTION_PRIOR_MODES)
        raise ValueError(
            f'subclone_fraction_prior must be one of: {permitted}'
        )
    return subclone_fraction_prior


def get_sample_clone_fractions(subclone_table):
    if subclone_table is None:
        return np.array([1.0])

    subclone_fractions = np.asarray(
        subclone_table['Subclone_Fraction'],
        dtype=float,
    )
    return np.concatenate((
        [1.0 - np.sum(subclone_fractions)],
        subclone_fractions,
    ))


def get_clone_share_prior_alpha(
    sample_clone_fractions,
    subclonal_correction_array=None,
    subclone_fraction_prior=DEFAULT_SUBCLONE_FRACTION_PRIOR,
):
    subclone_fraction_prior = validate_subclone_fraction_prior(
        subclone_fraction_prior
    )
    clone_fractions = np.asarray(sample_clone_fractions, dtype=float)
    if clone_fractions.ndim != 1 or clone_fractions.size == 0:
        raise ValueError(
            'sample_clone_fractions must be a non-empty one-dimensional array'
        )
    if (
        not np.isfinite(clone_fractions).all()
        or (clone_fractions < 0).any()
        or not np.isclose(np.sum(clone_fractions), 1.0)
    ):
        raise ValueError(
            'sample_clone_fractions must contain finite non-negative values '
            'that sum to 1'
        )

    if subclone_fraction_prior == 'supplied':
        prior_fractions = clone_fractions
    else:
        correction = np.asarray(subclonal_correction_array, dtype=float)
        if correction.shape != clone_fractions.shape:
            raise ValueError(
                'subclonal_correction_array must have the same shape as '
                'sample_clone_fractions'
            )
        if not np.isfinite(correction).all() or (correction <= 0).any():
            raise ValueError(
                'subclonal_correction_array must contain finite positive '
                'values'
            )
        # Normalize in log space so a very small but positive detection
        # probability does not overflow the inverse correction.
        log_prior_weights = np.full(clone_fractions.shape, -np.inf)
        positive_fraction = clone_fractions > 0
        log_prior_weights[positive_fraction] = (
            np.log(clone_fractions[positive_fraction])
            - np.log(correction[positive_fraction])
        )
        prior_fractions = np.exp(
            log_prior_weights - logsumexp(log_prior_weights)
        )

    return 1.0 + prior_fractions


def _get_mirror_node_map(source_tree, target_tree):
    """Map source nodes onto the target after exchanging allele identities."""
    allele_attribute = treetools.ALLELE_ATTRIBUTE

    def node_match(source_attributes, target_attributes):
        source_allele = source_attributes.get(allele_attribute)
        return (
            _MIRROR_ALLELE.get(source_allele)
            == target_attributes.get(allele_attribute)
            and source_attributes.get('WGD_Symbol')
            == target_attributes.get('WGD_Symbol')
            and source_attributes.get('Terminal_Node')
            == target_attributes.get('Terminal_Node')
        )

    matcher = nx.algorithms.isomorphism.DiGraphMatcher(
        source_tree,
        target_tree,
        node_match=node_match,
    )
    try:
        node_map = next(matcher.isomorphisms_iter())
    except StopIteration as error:
        raise ValueError(
            'Balanced mirror routes must be structurally isomorphic after '
            'exchanging Major and Minor alleles'
        ) from error

    if set(node_map) != set(source_tree) or set(node_map.values()) != set(
        target_tree
    ):
        raise ValueError('Balanced mirror route node mapping must be bijective')
    return node_map


def _unphased_mirror_aliases(routes, mult_probabilities):
    """Map a redundant orientation to the ordered route that supplies its fit."""
    if mult_probabilities.use_major or mult_probabilities.use_minor:
        return {}
    return {
        key: route.mirror_route_id
        for key, route in routes.items()
        if route.mirror_route_id in routes and route.mirror_route_id < key
    }


class Route:
    def __init__(self, route_id, route_tree, *, rng=None):
        self.rng = np.random.default_rng() if rng is None else rng
        self.route_id = route_id
        self.short_id = route_id[:9]
        self.route_tree = route_tree

        self.major_cn = route_tree.major_cn
        self.minor_cn = route_tree.minor_cn
        self.total_cn = self.major_cn + self.minor_cn
        self.wgd_status = route_tree.wgd_status

        self.mirror_route_id = route_tree.mirror_route_id
        self.reset_fit()

    def reset_fit(self):
        """Clear likelihood-dependent state before fitting mutation data."""
        self.log_evidence = None
        self._node_timing = None
        self.wgd_timing_store = None
        self._event_ranks = None
        self.n_events_store = None
        self._mult_store = None
        self.clone_share_store = None
        self.n_subclones = None
        self.unphased_mirror_source = None
        self.mirror_source_nodes = None
        self.density = None
        self.run_time = np.nan
        self.inference_method = None
        self.smc_precision = None
        self.gain_interval_se = {}
        self.population_log_evidence = None
        self.archive_population_sizes = None
        self.probability_se = np.nan
        self.penalized_probability_se = np.nan

    def get_average_events(self, event_type):
        if self.n_events_store is None:
            return np.nan
        return np.mean(self.n_events_store[event_type])

    @property
    def is_uniform_no_gain(self):
        return is_uniform_no_gain_route_tree(self.route_tree)

    def get_node_timing(self, node):
        if self._node_timing is None:
            return np.nan
        tree = self.route_tree
        if self.unphased_mirror_source is not None:
            tree = self.unphased_mirror_source.route_tree
            node = self.mirror_source_nodes[node]
        return self._node_timing[tree.non_phased_node_order.index(node)]

    @property
    def node_timing(self):
        if self.unphased_mirror_source is None or self._node_timing is None:
            return self._node_timing
        return np.stack([self.get_node_timing(node) for node in self.route_tree.non_phased_node_order])

    @node_timing.setter
    def node_timing(self, value):
        self._node_timing = value
        self._event_ranks = None

    def event_ranks(self):
        """Rank all modeled events once per fitted row for counts, summaries and replay."""
        if self._event_ranks is None:
            source = self.unphased_mirror_source
            if source is not None:
                ranks, wgd_ranks = source.event_ranks()
                source_columns = {node: i for i, node in enumerate(source.route_tree.timeable_nodes)}
                columns = [source_columns[self.mirror_source_nodes[node]] for node in self.route_tree.timeable_nodes]
                self._event_ranks = ranks[:, columns], wgd_ranks
            else:
                self._event_ranks = self.route_tree.event_order.ranks(
                    np.clip(self.node_timing, 0., 1.), np.clip(self.wgd_timing_store, 0., 1.), self.rng)
        return self._event_ranks

    @property
    def mult_store(self):
        if self.unphased_mirror_source is None or self._mult_store is None:
            return self._mult_store
        return self._transform_mirror_mult_store(self._mult_store, self.n_subclones)

    @mult_store.setter
    def mult_store(self, value):
        self._mult_store = value

    def get_n_events_estimate(self, node_timing, wgd_timing, *, gain_ranks=None, wgd_ranks=None):
        """Count the events in each aligned posterior history."""
        counts = self.route_tree.get_n_events_batch(
            node_timing, wgd_timing, gain_ranks=gain_ranks, wgd_ranks=wgd_ranks)
        return dict(zip(('N_Events', 'Pre_WGD_Losses', 'Post_WGD_Losses'), counts, strict=True))

    def _set_uniform_no_gain_event_store(self):
        node_timing = np.ones(
            (len(self.route_tree.non_phased_node_order), 1),
            dtype=float,
        )
        wgd_timing = np.array(
            [0.5 if self.wgd_status else np.nan],
            dtype=float,
        )
        self.n_events_store = self.get_n_events_estimate(node_timing, wgd_timing)

    def _validate_mirror_route(self, mirror_route):
        if mirror_route is None:
            return False
        if self.mirror_route_id is None:
            raise ValueError('Only balanced two-component routes have mirrors')
        if mirror_route.route_id != self.mirror_route_id:
            raise ValueError(
                'The supplied mirror route does not match the expected ordered '
                'mirror route ID'
            )
        if mirror_route.mirror_route_id != self.route_id:
            raise ValueError(
                'Balanced route mirror relationships must be reciprocal'
            )
        return mirror_route is not self

    def _transform_mirror_mult_store(self, source_store, n_subclones):
        source_store = np.asarray(source_store)
        if self.major_cn != self.minor_cn or self.minor_cn <= 0:
            raise ValueError(
                'Mirror multiplicity transformation requires balanced positive '
                'copy number'
            )
        expected_columns = 3 * self.major_cn + n_subclones
        if source_store.ndim != 2 or source_store.shape[1] != expected_columns:
            raise ValueError(
                'Mirror multiplicity store has an unexpected number of columns'
            )

        return source_store[:, timingio.mirror_multiplicity_columns(self.major_cn, n_subclones)]

    def _reuse_fitted_unphased_mirror(self, mirror_route, n_subclones):
        """Share the fitted posterior and map its nodes into this orientation."""
        if not self._validate_mirror_route(mirror_route):
            raise ValueError('A distinct fitted mirror route is required')
        source_timing = mirror_route.node_timing
        if source_timing is not None and (
            source_timing.ndim != 2 or source_timing.shape[0] != len(mirror_route.route_tree.non_phased_node_order)
        ):
            raise ValueError('Mirror timing store rows must match the source route node order')
        required_attributes = (
            'log_evidence',
            'node_timing',
            'wgd_timing_store',
            'mult_store',
            'n_events_store',
            'density',
        )
        if mirror_route.inference_method == 'Zero_Support':
            required_attributes = ('log_evidence',)
        missing_attributes = [name for name in required_attributes if getattr(mirror_route, name) is None]
        if missing_attributes:
            raise ValueError(
                'The mirror route must be fully fitted before reuse; missing: '
                + ', '.join(missing_attributes)
            )

        node_map = _get_mirror_node_map(mirror_route.route_tree.main_tree, self.route_tree.main_tree)
        self.mirror_source_nodes = {target: source for source, target in node_map.items()}
        self.gain_interval_se = {node_map[node]: se for node, se in mirror_route.gain_interval_se.items()}
        self._node_timing = source_timing
        self._mult_store = mirror_route.mult_store
        self.n_subclones = n_subclones
        self.log_evidence = mirror_route.log_evidence
        self.wgd_timing_store = mirror_route.wgd_timing_store
        self.n_events_store = mirror_route.n_events_store
        self.clone_share_store = mirror_route.clone_share_store
        self.density = mirror_route.density
        self.unphased_mirror_source = mirror_route
        self.inference_method = ('Zero_Support' if mirror_route.inference_method == 'Zero_Support'
                                 else 'Unphased_Mirror')
        self.smc_precision = mirror_route.smc_precision
        self.population_log_evidence = mirror_route.population_log_evidence
        self.archive_population_sizes = mirror_route.archive_population_sizes

    def run_sampling(
        self,
        mult_probabilities,
        subclone_table,
        wgd_timing_distribution,
        subclone_fraction_prior=DEFAULT_SUBCLONE_FRACTION_PRIOR,
        mirror_route=None,
    ):
        """Fit this route in isolation, optionally reusing its fitted unphased mirror."""
        if (mirror_route is not None and mirror_route is not self
                and mirror_route.log_evidence is not None
                and not (mult_probabilities.use_major or mult_probabilities.use_minor)):
            # The supplied orientation may already refer to this fitted route.
            if mirror_route.unphased_mirror_source is self and self.log_evidence is not None:
                return
            if mirror_route.unphased_mirror_source is None:
                self.reset_fit()
                start = time.perf_counter()
                self.n_subclones = 0 if subclone_table is None else len(subclone_table.index)
                self._reuse_fitted_unphased_mirror(mirror_route, self.n_subclones)
                self.run_time = time.perf_counter() - start
                return
        self.reset_fit()
        _fit_routes(
            {self.route_id: self}, mult_probabilities, subclone_table,
            wgd_timing_distribution, validate_subclone_fraction_prior(subclone_fraction_prior),
            {self.route_id: 1.0},
        )


class RouteClassifier:
    def __init__(
        self,
        major_cn,
        minor_cn,
        wgd_status,
        wgd_trees_status,
        *,
        subclone_fraction_prior=DEFAULT_SUBCLONE_FRACTION_PRIOR,
        unordered_balanced_route_prior=DEFAULT_UNORDERED_BALANCED_ROUTE_PRIOR,
        route_trees=None,
        rng=None,
    ):
        self.rng = np.random.default_rng() if rng is None else rng
        self.major_cn = major_cn
        self.minor_cn = minor_cn
        self.wgd_status = wgd_status
        self.subclone_fraction_prior = validate_subclone_fraction_prior(
            subclone_fraction_prior
        )
        self.unordered_balanced_route_prior = (
            validation.validate_boolean(
                unordered_balanced_route_prior, 'unordered_balanced_route_prior',
            )
        )
        if route_trees is None:
            route_trees = self.generate_route_trees(wgd_trees_status)
        for route_tree in route_trees.values():
            if (
                route_tree.major_cn != self.major_cn
                or route_tree.minor_cn != self.minor_cn
                or route_tree.wgd_status != self.wgd_status
            ):
                raise ValueError(
                    'Shared route trees must match the classifier copy-number '
                    'state and WGD status'
                )
        self.routes = {
            route_id: Route(route_id, route_tree, rng=self.rng)
            for route_id, route_tree in route_trees.items()
        }
        route_representations = {
            (
                UNIFORM_NO_GAIN_REPRESENTATION
                if route.is_uniform_no_gain
                else ROUTE_PARTICLES_REPRESENTATION
            )
            for route in self.routes.values()
        }
        if len(route_representations) != 1:
            raise ValueError(
                'Every route in a classifier must use the same timing '
                'representation'
            )
        self.timing_representation = route_representations.pop()

        self.route_probabilities = {}

    def get_best_timing(self):
        best_route_id = max(self.route_probabilities, key=self.route_probabilities.get)
        best_route = self.routes[best_route_id]
        best_timing = []
        for node in best_route.route_tree.timeable_nodes:
            best_timing.append(best_route.get_node_timing(node))
        return np.array(best_timing)
    
    def generate_route_trees(self, wgd_trees_status):
        catalogue_routes = get_routes(
            self.major_cn,
            self.minor_cn,
            self.wgd_status,
            wgd_trees_status,
        )
        route_trees = {}
        for catalogue_route in catalogue_routes:
            tree = nx.DiGraph()
            for node in catalogue_route.nodes:
                tree.add_node(
                    node.node_id,
                    Allele=node.allele,
                    WGD_Symbol=node.wgd,
                    Terminal_Node=node.terminal,
                )
            for node in catalogue_route.nodes:
                if node.parent_id is not None:
                    tree.add_edge(node.parent_id, node.node_id)
            route_tree = RouteTree(
                tree,
                self.major_cn,
                self.minor_cn,
                self.wgd_status,
            )
            route_tree.mirror_route_id = catalogue_route.mirror_route_id
            route_trees[catalogue_route.route_id] = route_tree
        return route_trees

    def get_route_prior_weight(self, route):
        """Return the optional unordered-model prior weight for a route."""
        if not self.unordered_balanced_route_prior:
            return 1.0
        if self.major_cn != self.minor_cn or self.minor_cn <= 0:
            return 1.0
        if route.mirror_route_id == route.route_id:
            return 1.0
        return 0.5
 
    def _prepare_fit(self):
        self.route_probabilities = {}
        for route in self.routes.values():
            route.reset_fit()

    @staticmethod
    def _jackknife_se(loo_values):
        count = loo_values.shape[0]
        centered = loo_values - loo_values.mean(axis=0, keepdims=True)
        variance = ((count - 1) / count) * np.sum(centered * centered, axis=0)
        return np.sqrt(np.maximum(0.0, variance))

    @staticmethod
    def _loo_route_mean_events(route, populations):
        if route.n_events_store is None or 'N_Events' not in route.n_events_store:
            return None
        events = np.asarray(route.n_events_store['N_Events'], dtype=float)
        if events.ndim != 1 or events.size == 0 or not np.isfinite(events).all() or np.any(events < 0):
            return None
        if route.archive_population_sizes is not None:
            sizes = np.asarray(route.archive_population_sizes, dtype=np.intp)
            if sizes.ndim != 1 or len(sizes) != populations or int(sizes.sum()) != events.size:
                raise ValueError(
                    'Archived population sizes must match the population count '
                    'and route N_Events draw count'
                )
            boundaries = np.cumsum(sizes)
            starts = boundaries - sizes
            pop_sums = np.array([events[s:e].sum() for s, e in zip(starts, boundaries)], dtype=float)
            remaining = events.size - sizes
            if np.any(remaining <= 0):
                return None
            return ( float(pop_sums.sum()) - pop_sums ) / remaining
        if events.size == 1 or np.all(events == events[0]):
            return np.full(populations, float(events[0]), dtype=float)
        raise ValueError('Non-constant route N_Events requires archive_population_sizes')

    def _finalize_fit(self):
        route_ids = sorted(self.routes)
        prior_log_weights = np.asarray([
            np.log(self.get_route_prior_weight(self.routes[route_id]))
            for route_id in route_ids
        ], dtype=float)
        log_evidences = np.asarray([
            self.routes[route_id].log_evidence
            for route_id in route_ids
        ], dtype=float)
        log_scores = log_evidences + prior_log_weights
        if not np.isfinite(log_scores).any():
            raise ValueError('All routes have zero or undefined likelihood for this segment')
        probabilities = np.exp(log_scores - logsumexp(log_scores))
        self.route_probabilities = dict(zip(route_ids, probabilities))

        supported = [idx for idx, score in enumerate(log_scores) if np.isfinite(score)]
        supported_set = set(supported)
        for idx, route_id in enumerate(route_ids):
            if idx not in supported_set:
                route = self.routes[route_id]
                route.probability_se = 0.0
                route.penalized_probability_se = 0.0

        supported_routes = [self.routes[route_ids[idx]] for idx in supported]
        events_finite = all(
            route.n_events_store is not None
            and 'N_Events' in route.n_events_store
            and len(route.n_events_store['N_Events']) > 0
            and np.all(np.isfinite(route.n_events_store['N_Events']))
            and np.all(np.asarray(route.n_events_store['N_Events'], dtype=float) >= 0)
            for route in supported_routes
        )

        if len(supported) <= 1:
            for route in supported_routes:
                route.probability_se = 0.0
                route.penalized_probability_se = 0.0 if events_finite else np.nan
            return

        pop_counts = {
            len(route.population_log_evidence)
            for route in supported_routes
            if route.population_log_evidence is not None
        }
        if not pop_counts:
            if events_finite:
                avg_events = np.array([
                    float(route.get_average_events('N_Events'))
                    for route in supported_routes
                ], dtype=float)
                with np.errstate(over='ignore'):
                    pen_scores = log_scores[supported] - posteriortablegen.NON_PARSIMONY_PENALTY_COEFFICIENT * avg_events
                pen_valid = bool(np.isfinite(pen_scores).any())
            else:
                pen_valid = False
            for route in supported_routes:
                route.probability_se = 0.0
                route.penalized_probability_se = 0.0 if pen_valid else np.nan
            return

        if len(pop_counts) != 1:
            raise ValueError('Supported SMC routes in a segment must share one population count')
        populations = pop_counts.pop()
        if populations < 2:
            raise ValueError('Delete-one-population jackknife requires at least two populations')

        deletions = ~np.eye(populations, dtype=bool)
        loo_logz_columns = []
        for route in supported_routes:
            if route.population_log_evidence is not None:
                pop_logz = np.asarray(route.population_log_evidence, dtype=float)
                scaled = np.where(deletions, pop_logz, -np.inf)
                loo_logz_columns.append(logsumexp(scaled, axis=1) - np.log(populations - 1))
            else:
                loo_logz_columns.append(np.full(populations, float(route.log_evidence), dtype=float))

        loo_scores = np.column_stack(loo_logz_columns) + prior_log_weights[supported][None, :]
        loo_probs = softmax(loo_scores, axis=1)
        prob_ses = self._jackknife_se(loo_probs)

        loo_event_cols = (
            [self._loo_route_mean_events(route, populations) for route in supported_routes]
            if events_finite
            else [None]
        )
        if all(col is not None for col in loo_event_cols):
            loo_mean_events = np.column_stack(loo_event_cols)
            with np.errstate(over='ignore'):
                loo_pen_scores = (
                    loo_scores
                    - posteriortablegen.NON_PARSIMONY_PENALTY_COEFFICIENT * loo_mean_events
                )
            finite_mask = np.isfinite(loo_pen_scores)
            if finite_mask.any(axis=1).all():
                row_max = np.max(
                    np.where(finite_mask, loo_pen_scores, -np.inf),
                    axis=1,
                    keepdims=True,
                )
                weights = np.exp(loo_pen_scores - row_max)
                normalizers = weights.sum(axis=1, keepdims=True)
                if np.all(np.isfinite(normalizers) & (normalizers > 0)):
                    pen_ses = self._jackknife_se(weights / normalizers)
                else:
                    pen_ses = np.full(len(supported_routes), np.nan)
            else:
                pen_ses = np.full(len(supported_routes), np.nan)
        else:
            pen_ses = np.full(len(supported_routes), np.nan)

        for route, prob_se, pen_se in zip(supported_routes, prob_ses, pen_ses, strict=True):
            route.probability_se = float(prob_se)
            route.penalized_probability_se = float(pen_se)

    def fit_routes(
        self,
        mult_probabilities,
        subclone_table,
        wgd_timing_distribution,
    ):
        fit_route_classifiers(
            [(self, mult_probabilities, subclone_table)],
            wgd_timing_distribution,
        )

    def _get_output_routes(self):
        if len(self.route_probabilities) == 0:
            raise ValueError("routes hasn't been fit yet")

        output_routes = []
        full_ids_by_short_id = {}
        for route_id, probability in self.route_probabilities.items():
            route = self.routes[route_id]
            output_routes.append((route, probability))
            full_ids_by_short_id.setdefault(route.short_id, []).append(route_id)

        collisions = {
            short_id: full_ids
            for short_id, full_ids in full_ids_by_short_id.items()
            if len(full_ids) > 1
        }
        if collisions:
            collision_text = '; '.join(
                f"{short_id}: {', '.join(map(str, full_ids))}"
                for short_id, full_ids in collisions.items()
            )
            raise ValueError(
                'Route identifiers must be unique after shortening to the '
                f'output Route value; collisions: {collision_text}'
            )
        # Zero-support routes still need unique IDs in diagnostics.
        return [(route, probability) for route, probability in output_routes
                if route.inference_method != 'Zero_Support']

    def get_route_table(self):
        route_table_data = {
            'Route': [],
            'Inference_Route': [],
            TIMING_REPRESENTATION_COLUMN: [],
            'Probability': [],
            'Probability_SE': [],
            'Penalized_Probability_SE': [],
            'Average_N_Events': [],
            'Average_Pre_WGD_Losses': [],
            'Average_Post_WGD_Losses': [],
            'Time': [],
            'Density': [],
        }
        for route, probability in self._get_output_routes():
            route_table_data['Route'].append(route.short_id)
            source = route.unphased_mirror_source
            route_table_data['Inference_Route'].append(source.short_id if source is not None else route.short_id)
            route_table_data[TIMING_REPRESENTATION_COLUMN].append(
                self.timing_representation
            )
            route_table_data['Probability'].append(probability)
            route_table_data['Probability_SE'].append(route.probability_se)
            route_table_data['Penalized_Probability_SE'].append(route.penalized_probability_se)
            route_table_data['Average_N_Events'].append(
                route.get_average_events('N_Events')
            )
            route_table_data['Average_Pre_WGD_Losses'].append(
                route.get_average_events('Pre_WGD_Losses')
            )
            route_table_data['Average_Post_WGD_Losses'].append(
                route.get_average_events('Post_WGD_Losses')
            )
            route_table_data['Time'].append(np.round(route.run_time, 3))
            route_table_data['Density'].append(route.density)

        return pd.DataFrame(route_table_data)

    def get_timing_table(
        self,
        interval=DEFAULT_TIMING_INTERVALS.route_gain,
        rounding_digits=3,
    ):
        timing_table_data = {
            'Route': [],
            'Inference_Route': [],
            'Node': [],
            'Node_Phasing': [],
            'Timing': [],
            'Timing_Mean': [],
            'Timing_Std': [],
            'Timing_CI_Low': [],
            'Timing_CI_High': [],
            'Interval_SE': [],
        }
        output_routes = self._get_output_routes()
        for route, _ in output_routes:
            source = getattr(route, 'unphased_mirror_source', None)
            inference_route = source.short_id if source is not None else route.short_id
            for node in route.route_tree.timeable_nodes:
                node_timing = np.asarray(route.get_node_timing(node))
                timing_ci_low, timing_ci_high = get_interval_bounds(
                    node_timing,
                    interval,
                )
                timing_table_data['Route'].append(route.short_id)
                timing_table_data['Inference_Route'].append(inference_route)
                timing_table_data['Node'].append(node)
                timing_table_data['Node_Phasing'].append(
                    route.route_tree.node_attributes[node]['Phasing']
                )
                timing_table_data['Timing'].append(
                    np.round(np.median(node_timing), rounding_digits)
                )
                timing_table_data['Timing_Mean'].append(
                    np.round(np.mean(node_timing), rounding_digits)
                )
                timing_table_data['Timing_Std'].append(
                    np.round(np.std(node_timing, ddof=0), rounding_digits)
                )
                timing_table_data['Timing_CI_Low'].append(
                    np.round(timing_ci_low, rounding_digits)
                )
                timing_table_data['Timing_CI_High'].append(
                    np.round(timing_ci_high, rounding_digits)
                )
                timing_table_data['Interval_SE'].append(route.gain_interval_se[node])

        timing_table = pd.DataFrame(timing_table_data)
        duplicate_gains = timing_table.duplicated(
            subset=['Route', 'Node'],
            keep=False,
        )
        if duplicate_gains.any():
            duplicate_keys = (
                timing_table.loc[duplicate_gains, ['Route', 'Node']]
                .drop_duplicates()
                .astype(str)
                .agg(':'.join, axis=1)
                .tolist()
            )
            raise ValueError(
                'Each timeable gain must have a unique Route and Node; '
                f"duplicates: {', '.join(duplicate_keys)}"
            )

        route_ids = {route.short_id for route, _ in output_routes}
        unexpected_routes = set(timing_table['Route']) - route_ids
        if unexpected_routes:
            raise ValueError(
                'Every timing-table Route must occur in the route table; '
                f"unexpected routes: {', '.join(map(str, unexpected_routes))}"
            )
        return timing_table
    
    @staticmethod
    def _route_probability_mapping(values, routes, label):
        if not isinstance(values, dict):
            raise TypeError(f'{label} must be a dictionary keyed by Route')
        expected_routes = {route.short_id for route in routes}
        observed_routes = set(values)
        if observed_routes != expected_routes:
            missing_routes = sorted(expected_routes - observed_routes)
            unexpected_routes = sorted(observed_routes - expected_routes)
            details = []
            if missing_routes:
                details.append('missing: ' + ', '.join(missing_routes))
            if unexpected_routes:
                details.append('unexpected: ' + ', '.join(unexpected_routes))
            raise ValueError(
                f'{label} route coverage does not match fitted routes ('
                + '; '.join(details)
                + ')'
            )

        probabilities = {}
        for route_id, probability in values.items():
            if (
                not isinstance(probability, Real)
                or isinstance(probability, (bool, np.bool_))
                or not np.isfinite(probability)
                or probability < 0
            ):
                raise ValueError(
                    f'{label} values must be finite and nonnegative'
                )
            probabilities[route_id] = float(probability)
        total_probability = sum(probabilities.values())
        if not np.isclose(total_probability, 1.0):
            raise ValueError(f'{label} values must sum to one')
        return probabilities

    @staticmethod
    def _get_route_interval_topology(route, representative_all_phasings):
        route_tree = route.route_tree
        node_attributes = route_tree.node_attributes
        timing_nodes = list(route_tree.timeable_nodes)
        if any(
            isinstance(node, (bool, np.bool_)) or not isinstance(node, Integral)
            for node in timing_nodes
        ):
            raise ValueError(
                'Self-describing timing archives require integer timing-node '
                'identifiers'
            )
        timing_column_by_node = {
            node: timing_column
            for timing_column, node in enumerate(timing_nodes)
        }

        def endpoint_source(node):
            attributes = node_attributes[node]
            if len(attributes['Successors']) == 0:
                return timingio.TIMING_SOURCE_ONE
            if attributes['WGD']:
                return timingio.TIMING_SOURCE_WGD
            if node not in timing_column_by_node:
                raise ValueError(
                    f'Nonterminal non-WGD route node {node!r} has no stored '
                    'timing column'
                )
            return (
                timingio.TIMING_SOURCE_COLUMN_OFFSET
                + timing_column_by_node[node]
            )

        eligible_nodes = list(node_attributes)
        if representative_all_phasings:
            eligible_nodes = [
                node for node in eligible_nodes
                if node_attributes[node]['Phasing'] == 'Major'
            ]
        multiplicity_order = list(dict.fromkeys(
            node_attributes[node]['Multiplicity']
            for node in eligible_nodes
        ))
        ordered_nodes = [
            node
            for multiplicity in multiplicity_order
            for node in eligible_nodes
            if node_attributes[node]['Multiplicity'] == multiplicity
        ]

        start_sources = []
        end_sources = []
        multiplicities = []
        phasing_masks = []
        all_phasing_bits = np.uint8(
            timingio.PHASING_BIT_NON_PHASED
            | timingio.PHASING_BIT_MAJOR
            | timingio.PHASING_BIT_MINOR
        )
        for node in ordered_nodes:
            attributes = node_attributes[node]
            predecessor = attributes['Predecessor']
            start_sources.append(
                timingio.TIMING_SOURCE_ZERO
                if predecessor is None
                else endpoint_source(predecessor)
            )
            end_sources.append(endpoint_source(node))
            multiplicities.append(attributes['Multiplicity'])
            if representative_all_phasings:
                phasing_masks.append(all_phasing_bits)
            else:
                allele_bit = {
                    'Major': timingio.PHASING_BIT_MAJOR,
                    'Minor': timingio.PHASING_BIT_MINOR,
                }.get(attributes['Phasing'])
                if allele_bit is None:
                    raise ValueError(
                        'Every route node must have Major or Minor phasing'
                    )
                phasing_masks.append(np.uint8(
                    timingio.PHASING_BIT_NON_PHASED | allele_bit
                ))

        return {
            timingio.ROUTE_PARTICLE_TIMING_NODE_ID_KEY: np.asarray(
                timing_nodes,
                dtype=np.int64,
            ),
            timingio.ROUTE_PARTICLE_INTERVAL_START_SOURCE_KEY: np.asarray(
                start_sources,
                dtype=np.int64,
            ),
            timingio.ROUTE_PARTICLE_INTERVAL_END_SOURCE_KEY: np.asarray(
                end_sources,
                dtype=np.int64,
            ),
            timingio.ROUTE_PARTICLE_INTERVAL_MULTIPLICITY_KEY: np.asarray(
                multiplicities,
                dtype=np.int64,
            ),
            timingio.ROUTE_PARTICLE_INTERVAL_PHASING_KEY: np.asarray(
                phasing_masks,
                dtype=np.uint8,
            ),
        }

    @staticmethod
    def _get_route_state_columns(route, representative_all_phasings):
        major_cn = route.major_cn
        minor_cn = route.minor_cn
        n_subclones = route.n_subclones
        n_columns = 2 * major_cn + minor_cn + n_subclones
        subclone_columns = np.arange(
            n_columns - n_subclones,
            n_columns,
            dtype=np.int64,
        )
        state_columns = (
            np.concatenate([
                np.arange(major_cn, dtype=np.int64),
                subclone_columns,
            ]),
            np.concatenate([
                np.arange(major_cn, 2 * major_cn, dtype=np.int64),
                subclone_columns,
            ]),
            np.concatenate([
                np.arange(
                    2 * major_cn,
                    2 * major_cn + minor_cn,
                    dtype=np.int64,
                ),
                subclone_columns,
            ]),
        )
        if representative_all_phasings:
            representative_columns = state_columns[1]
            state_columns = (
                representative_columns,
                representative_columns,
                representative_columns,
            )

        offsets = np.zeros(
            len(timingio.ROUTE_PARTICLE_PHASING_ORDER) + 1,
            dtype=np.int64,
        )
        offsets[1:] = np.cumsum([columns.size for columns in state_columns])
        return {
            timingio.ROUTE_PARTICLE_STATE_COLUMN_OFFSETS_KEY: offsets,
            timingio.ROUTE_PARTICLE_STATE_COLUMNS_KEY: np.concatenate(
                state_columns
            ),
        }

    def get_timing_dict(
        self,
        penalized_probabilities=None,
        *,
        target_major_cn=None,
        target_minor_cn=None,
        target_wgd_status=None,
        archive_kind=timingio.ROUTE_PARTICLE_ARCHIVE_KIND_SEGMENT,
    ):
        """Build the archive payload, linking unphased mirrors to their fitted route."""
        if self.timing_representation == UNIFORM_NO_GAIN_REPRESENTATION:
            n_subclones = {
                route.n_subclones for route, _ in self._get_output_routes()
            }
            if len(n_subclones) != 1 or None in n_subclones:
                raise ValueError(
                    'Uniform no-gain routes must have one fitted subclone '
                    'count'
                )
            if n_subclones.pop() == 0:
                return None

            timing_dict = {}
            for route, _ in self._get_output_routes():
                clone_share_store = np.asarray(route.clone_share_store)
                expected_shape = (
                    ROUTE_CONDITIONAL_SAMPLE_COUNT,
                    route.n_subclones + 1,
                )
                if clone_share_store.shape != expected_shape:
                    raise ValueError(
                        'Uniform no-gain Clone_Share must have shape '
                        f'{expected_shape}'
                    )
                timing_dict[route.short_id] = {
                    'Clone_Share': clone_share_store.copy(),
                }
            return timing_dict

        output_routes = [route for route, _ in self._get_output_routes()]
        ordinary_probabilities = self._route_probability_mapping(
            {
                route.short_id: self.route_probabilities[route.route_id]
                for route in output_routes
            },
            output_routes,
            'Probability',
        )
        penalized_probabilities = self._route_probability_mapping(
            penalized_probabilities,
            output_routes,
            'Penalized_Probability',
        )

        model_major_cn = self.major_cn
        model_minor_cn = self.minor_cn
        model_wgd_status = bool(self.wgd_status)
        if target_major_cn is None:
            target_major_cn = model_major_cn
        if target_minor_cn is None:
            target_minor_cn = model_minor_cn
        if target_wgd_status is None:
            target_wgd_status = model_wgd_status
        if (
            isinstance(target_major_cn, (bool, np.bool_))
            or not isinstance(target_major_cn, Integral)
            or target_major_cn < 1
            or isinstance(target_minor_cn, (bool, np.bool_))
            or not isinstance(target_minor_cn, Integral)
            or target_minor_cn < 0
            or not isinstance(target_wgd_status, (bool, np.bool_))
        ):
            raise ValueError('Target copy-number/WGD metadata is invalid')
        representative_all_phasings = bool(
            target_wgd_status
            and target_major_cn == 2
            and target_minor_cn == 2
            and model_major_cn == 2
            and model_minor_cn == 0
            and not model_wgd_status
        )
        if archive_kind not in (
            timingio.ROUTE_PARTICLE_ARCHIVE_KIND_SEGMENT,
            timingio.ROUTE_PARTICLE_ARCHIVE_KIND_POOLED_WGD,
        ):
            raise ValueError('archive_kind must identify a segment or pooled WGD')
        target_model = (
            int(target_major_cn),
            int(target_minor_cn),
            bool(target_wgd_status),
        )
        fitted_model = (
            int(model_major_cn),
            int(model_minor_cn),
            bool(model_wgd_status),
        )
        if (
            archive_kind == timingio.ROUTE_PARTICLE_ARCHIVE_KIND_SEGMENT
            and target_model != fitted_model
        ):
            raise ValueError(
                'Segment archive target metadata must match its fitted model'
            )
        if archive_kind == timingio.ROUTE_PARTICLE_ARCHIVE_KIND_POOLED_WGD:
            expected_fitted_model = (
                2,
                0 if target_minor_cn == 2 else int(target_minor_cn),
                False,
            )
            if (
                target_major_cn != 2
                or target_minor_cn not in (0, 1, 2)
                or not target_wgd_status
                or fitted_model != expected_fitted_model
                or len(output_routes) != 1
                or ordinary_probabilities[output_routes[0].short_id] != 1.0
                or penalized_probabilities[output_routes[0].short_id] != 1.0
            ):
                raise ValueError(
                    'Pooled WGD archives require one unit-probability 2+m '
                    'target with the corresponding non-WGD fitted model'
                )

        timing_dict = {}
        for route in output_routes:
            orientation = self._get_route_interval_topology(route, representative_all_phasings)
            orientation[timingio.ROUTE_PARTICLE_PROBABILITY_KEY] = np.array([ordinary_probabilities[route.short_id]])
            orientation[timingio.ROUTE_PARTICLE_PENALIZED_PROBABILITY_KEY] = np.array([penalized_probabilities[route.short_id]])
            if route.unphased_mirror_source is not None:
                source_nodes = [int(route.mirror_source_nodes[n]) for n in route.route_tree.timeable_nodes]
                timing_dict[route.short_id] = timingio.UnphasedMirror(
                    route.unphased_mirror_source.short_id, source_nodes, orientation)
                continue
            mult_store = np.array(
                route.mult_store,
                dtype=np.float64,
                order='C',
                copy=True,
            )
            if (
                not np.all(np.isfinite(mult_store))
                or np.any(mult_store < -MULT_NEGATIVE_TOLERANCE)
            ):
                raise ValueError(
                    'Self-describing route particles require finite Mult '
                    'values without material negative mass'
                )
            np.maximum(mult_store, 0.0, out=mult_store)
            wgd_timing = np.ascontiguousarray(
                route.wgd_timing_store,
                dtype=np.float64,
            )
            n_particles = mult_store.shape[0]
            timing_nodes = list(route.route_tree.timeable_nodes)
            if timing_nodes:
                timing = np.ascontiguousarray(np.column_stack([
                    route.get_node_timing(node) for node in timing_nodes
                ]), dtype=np.float64)
            else:
                timing = np.empty((n_particles, 0), dtype=np.float64)
            if (
                mult_store.ndim != 2
                or n_particles == 0
                or wgd_timing.shape != (n_particles,)
                or timing.shape != (n_particles, len(timing_nodes))
            ):
                raise ValueError(
                    'Aligned Timing, WGD_Timing, and Mult particles must '
                    'contain the same nonzero number of rows'
                )
            expected_mult_columns = (
                2 * model_major_cn
                + model_minor_cn
                + route.n_subclones
            )
            if mult_store.shape[1] != expected_mult_columns:
                raise ValueError(
                    'Self-describing route particles require Mult values '
                    'with the modelled state-column count'
                )
            timing_tolerance = timingio.ROUTE_PARTICLE_TIMING_TOLERANCE
            if (
                not np.all(np.isfinite(timing))
                or np.any(timing < -timing_tolerance)
                or np.any(timing > 1.0 + timing_tolerance)
            ):
                raise ValueError(
                    'Self-describing route particles require finite Timing '
                    'values within numerical tolerance of zero and one'
                )
            timing = np.clip(timing, 0.0, 1.0)
            subclone_start = 2 * model_major_cn + model_minor_cn
            subclone_share = np.sum(
                mult_store[:, subclone_start:],
                axis=1,
            )
            clonal_blocks = (
                mult_store[:, :model_major_cn],
                mult_store[:, model_major_cn:2 * model_major_cn],
            )
            if model_minor_cn:
                clonal_blocks += (
                    mult_store[
                        :,
                        2 * model_major_cn:subclone_start,
                    ],
                )
            if any(
                not np.allclose(
                    np.sum(clonal_block, axis=1) + subclone_share,
                    1.0,
                    rtol=1e-7,
                    atol=1e-8,
                )
                for clonal_block in clonal_blocks
            ):
                raise ValueError(
                    'Every Mult phasing block plus the shared subclone '
                    'columns must sum to one'
                )
            if model_wgd_status:
                if (
                    not np.all(np.isfinite(wgd_timing))
                    or np.any(wgd_timing < -timing_tolerance)
                    or np.any(wgd_timing > 1.0 + timing_tolerance)
                ):
                    raise ValueError(
                        'WGD route particles require finite WGD_Timing '
                        'values within numerical tolerance of zero and one'
                    )
                wgd_timing = np.clip(wgd_timing, 0.0, 1.0)
            elif not np.all(np.isnan(wgd_timing)):
                raise ValueError(
                    'Non-WGD route particles require NaN WGD_Timing values'
                )

            gain_ranks, wgd_ranks = route.event_ranks()
            route_samples = {
                **orientation,
                timingio.ROUTE_PARTICLE_TIMING_KEY: timing,
                timingio.ROUTE_PARTICLE_TIMING_RANK_KEY: gain_ranks,
                timingio.ROUTE_PARTICLE_WGD_RANK_KEY: wgd_ranks,
                timingio.ROUTE_PARTICLE_WGD_TIMING_KEY: wgd_timing.copy(),
                timingio.ROUTE_PARTICLE_MULT_KEY: mult_store,
                timingio.ROUTE_PARTICLE_TARGET_MAJOR_CN_KEY: np.asarray(
                    [target_major_cn], dtype=np.int64
                ),
                timingio.ROUTE_PARTICLE_TARGET_MINOR_CN_KEY: np.asarray(
                    [target_minor_cn], dtype=np.int64
                ),
                timingio.ROUTE_PARTICLE_N_SUBCLONES_KEY: np.asarray(
                    [route.n_subclones], dtype=np.int64
                ),
                timingio.ROUTE_PARTICLE_TARGET_WGD_STATUS_KEY: np.asarray(
                    [target_wgd_status], dtype=np.uint8
                ),
                timingio.ROUTE_PARTICLE_MODEL_MAJOR_CN_KEY: np.asarray(
                    [model_major_cn], dtype=np.int64
                ),
                timingio.ROUTE_PARTICLE_MODEL_MINOR_CN_KEY: np.asarray(
                    [model_minor_cn], dtype=np.int64
                ),
                timingio.ROUTE_PARTICLE_MODEL_WGD_STATUS_KEY: np.asarray(
                    [model_wgd_status], dtype=np.uint8
                ),
                timingio.ROUTE_PARTICLE_ARCHIVE_KIND_KEY: np.asarray(
                    [archive_kind], dtype=np.uint8
                ),
            }
            route_samples.update(self._get_route_state_columns(
                route,
                representative_all_phasings,
            ))
            if set(route_samples) != timingio.ROUTE_PARTICLE_ARCHIVE_FIELDS:
                raise AssertionError(
                    'Self-describing route-particle fields are incomplete'
                )
            timing_dict[route.short_id] = route_samples
        return timing_dict


def _route_share_alpha(mult_probabilities, subclone_table, mode):
    if subclone_table is None or len(subclone_table.index) == 0:
        return np.ones(1)
    correction = None
    if mode == 'adjusted':
        correction = mult_probabilities.get_subclonal_correction_array(subclone_table)
    fractions = get_sample_clone_fractions(subclone_table)
    return get_clone_share_prior_alpha(fractions, correction, mode)


def _store_route_fit(problem, result, method, precision=None):
    log_evidence, gains, wgd, shares, gain_interval_se, seconds = result
    start = time.perf_counter()
    route = problem.route
    route.log_evidence = float(log_evidence)
    route.n_subclones = len(problem.alpha) - 1
    route.inference_method = method
    route.smc_precision = precision
    route.gain_interval_se = dict(zip(route.route_tree.timeable_nodes, gain_interval_se, strict=True))
    route.density = np.nan
    if route.is_uniform_no_gain:
        if route.n_subclones:
            route.clone_share_store = shares
        route._set_uniform_no_gain_event_store()
        if method == 'Uniform_No_Gain':
            route.density = 1.0
    else:
        times, route.mult_store = problem.states(gains, wgd, shares)
        route.node_timing = times.T
        route.wgd_timing_store = wgd
        gain_ranks, wgd_ranks = route.event_ranks()
        route.n_events_store = route.get_n_events_estimate(
            route.node_timing, wgd, gain_ranks=gain_ranks, wgd_ranks=wgd_ranks)
    route.run_time = seconds + (time.perf_counter() - start)


def _prepare_route_fit(routes, mult_probabilities, subclone_table, wgd, prior_mode, prior_weights):
    """Build sampled problems and evaluate fixed or zero-support routes for one segment."""
    alpha = _route_share_alpha(mult_probabilities, subclone_table, prior_mode)
    aliases = _unphased_mirror_aliases(routes, mult_probabilities)
    fixed, problems = {}, {}
    for key in sorted(routes):
        route = routes[key]
        if key in aliases:
            continue
        problem = RouteProblem(route, mult_probabilities, alpha, wgd)
        start = time.perf_counter()
        if problem.n_gains or len(alpha) > 1 or (problem.variable_wgd and not problem.independent_wgd):
            if not (isinstance(mult_probabilities, MultProbabilityStore)
                    and problem.has_empty_detection_support()):
                problems[key] = problem
                continue
        else:
            # The only possible unknown is an unmarked, likelihood-independent WGD time.
            count = 1 if route.is_uniform_no_gain else ROUTE_CONDITIONAL_SAMPLE_COUNT
            gains, wgds, shares = problem.draw_prior(count, route.rng)
            logz, = problem.log_likelihood(gains[:1], wgds[:1], shares[:1])
            if np.isnan(logz) or np.isposinf(logz):
                raise ValueError('The fixed route must return a finite or negative-infinite log likelihood')
            if np.isfinite(logz):
                method = 'Uniform_No_Gain' if route.is_uniform_no_gain else 'Fixed_No_Gain'
                _store_route_fit(problem, (logz, gains, wgds, shares, (), time.perf_counter() - start), method)
                fixed[key] = logz
                continue

        fixed[key] = route.log_evidence = -np.inf
        route.n_subclones = len(alpha) - 1
        route.inference_method = 'Zero_Support'
        route.run_time = time.perf_counter() - start

    weights = [(aliases.get(key, key), weight) for key, weight in prior_weights.items()]
    return alpha, aliases, fixed, problems, weights


def _finish_route_fit(routes, aliases, problems, alpha, results=None, diagnostics=None):
    """Store fitted SMC posteriors and link unphased mirrors for one segment."""
    if results is not None:
        diagnostics['leading_fit_ids'] = [routes[key].short_id for key in diagnostics['leading_fit_ids']]
        for key, result in results.items():
            _store_route_fit(problems[key], result, 'Waste_Free_SMC', diagnostics)
    for key, source in aliases.items():
        route = routes[key]
        start = time.perf_counter()
        route.n_subclones = len(alpha) - 1
        route._reuse_fitted_unphased_mirror(routes[source], route.n_subclones)
        route.run_time = time.perf_counter() - start


def _mark_unresolved_route(routes, aliases, error):
    failed_key = error.route.route_id
    if routes.get(failed_key) is not error.route:
        return
    for key, route in routes.items():
        if aliases.get(key, key) == failed_key:
            route.inference_method = error.status


def _fit_routes(routes, mult_probabilities, subclone_table, wgd, prior_mode, prior_weights):
    """Fit every uncertain route and calculate posterior odds within this segment."""
    alpha, aliases, fixed, problems, weights = _prepare_route_fit(
        routes, mult_probabilities, subclone_table, wgd, prior_mode, prior_weights,
    )
    results = diagnostics = None
    if problems:
        try:
            results, diagnostics = route_inference.solve_routes(
                problems, fixed, weights, ROUTE_CONDITIONAL_SAMPLE_COUNT,
            )
        except UnresolvedRouteFitError as error:
            _mark_unresolved_route(routes, aliases, error)
            raise
    _finish_route_fit(routes, aliases, problems, alpha, results, diagnostics)


def fit_route_classifiers(classifier_jobs, wgd_timing_distribution):
    """Fit each segment's routes using a shared route catalogue."""
    classifier_jobs = list(classifier_jobs)
    if not classifier_jobs:
        return

    reference = classifier_jobs[0][0]
    for classifier, _, _ in classifier_jobs:
        if ((classifier.major_cn, classifier.minor_cn, classifier.wgd_status)
                != (reference.major_cn, reference.minor_cn, reference.wgd_status)
                or classifier.routes.keys() != reference.routes.keys()):
            raise ValueError(
                'Shared route catalogues require matching copy-number state, WGD status, and route IDs'
            )
    for route in reference.routes.values():
        mirror = route.mirror_route_id
        if mirror is not None:
            if mirror not in reference.routes:
                raise ValueError('Every balanced ordered route must have its mirror in the route classifier')
            route._validate_mirror_route(reference.routes[mirror])

    if reference.wgd_status:
        wgd_timing_distribution = EmpiricalWGD(wgd_timing_distribution)
    if len(classifier_jobs) == 1:
        classifier, probabilities, subclones = classifier_jobs[0]
        classifier._prepare_fit()
        weights = {key: classifier.get_route_prior_weight(route)
                   for key, route in classifier.routes.items()}
        _fit_routes(classifier.routes, probabilities, subclones, wgd_timing_distribution,
                    classifier.subclone_fraction_prior, weights)
        classifier._finalize_fit()
        return

    # Give classifiers sharing one Generator isolated child streams before concurrent fitting.
    seen_rngs = set()
    for classifier, _, _ in classifier_jobs:
        rng_id = id(classifier.rng)
        if rng_id in seen_rngs:
            child_rng = route_smc_numba.spawn_rngs(classifier.rng, 1)[0]
            classifier.rng = child_rng
            for route in classifier.routes.values():
                route.rng = child_rng
        else:
            seen_rngs.add(rng_id)

    prepared = []
    sampled_indices = []
    sampled_specs = []
    for index, (classifier, probabilities, subclones) in enumerate(classifier_jobs):
        classifier._prepare_fit()
        prior_weights = {key: classifier.get_route_prior_weight(route)
                         for key, route in classifier.routes.items()}
        alpha, aliases, fixed, problems, weights = _prepare_route_fit(
            classifier.routes, probabilities, subclones, wgd_timing_distribution,
            classifier.subclone_fraction_prior, prior_weights,
        )
        prepared.append((classifier, alpha, aliases, problems))
        if problems:
            sampled_indices.append(index)
            sampled_specs.append((problems, fixed, weights))

    solved_by_index = {}
    if sampled_specs:
        try:
            solved = route_inference.solve_segment_batch(
                sampled_specs, ROUTE_CONDITIONAL_SAMPLE_COUNT,
            )
        except UnresolvedRouteFitError as error:
            for index in sampled_indices:
                classifier, _, aliases, _ = prepared[index]
                _mark_unresolved_route(classifier.routes, aliases, error)
            raise
        for index, pair in zip(sampled_indices, solved, strict=True):
            solved_by_index[index] = pair

    for index, (classifier, alpha, aliases, problems) in enumerate(prepared):
        results, diagnostics = solved_by_index.get(index, (None, None))
        _finish_route_fit(classifier.routes, aliases, problems, alpha, results, diagnostics)
        classifier._finalize_fit()


def estimate_classifier_output_bytes(route_trees, n_subclones):
    """Estimate retained numeric posterior bytes for one fitted classifier."""
    total_bytes = 0
    for route_tree in route_trees.values():
        if is_uniform_no_gain_route_tree(route_tree):
            if n_subclones > 0:
                total_bytes += 8 * ROUTE_CONDITIONAL_SAMPLE_COUNT * (
                    n_subclones + 1
                )
            total_bytes += 8 * 3
            continue

        mult_columns = (
            2 * route_tree.major_cn
            + route_tree.minor_cn
            + n_subclones
        )
        conditional_values = ROUTE_CONDITIONAL_SAMPLE_COUNT * (
            len(route_tree.non_phased_node_order)
            + mult_columns
            + 1  # WGD timing
            + len(route_tree.timeable_nodes) + 1  # gain ranks and WGD rank
        )
        event_values = 3 * ROUTE_CONDITIONAL_SAMPLE_COUNT
        total_bytes += 8 * (
            conditional_values + event_values
        )
    return total_bytes


def add_wgd_info_to_route_table(route_table,wgd_info,wgd_status:bool):
    route_table = route_table.copy()
    route_table['WGD_Timing'] = wgd_info['WGD_Timing']
    route_table['WGD_Timing_CI_Low'] = wgd_info['WGD_Timing_CI_Low']
    route_table['WGD_Timing_CI_High'] = wgd_info['WGD_Timing_CI_High']
    route_table['WGD_Status'] = wgd_status
    return route_table


def _append_table(table, table_path, columns, column_dtypes=None, *, header=None):
    table = table[columns]
    if column_dtypes is not None:
        table = table.astype(column_dtypes)
    if tableio.is_output_stream(table_path):
        stream = nullcontext(table_path) if hasattr(table_path, 'write') else tableio.open_table_output(table_path)
        with stream as output:
            table.to_csv(output, sep='\t', index=False, header=True if header is None else header)
        return
    with open(table_path, 'a+b') as output:
        empty = output.tell() == 0
        if not empty and not table.empty:
            output.seek(-1, os.SEEK_END)
            if output.read(1) not in (b'\n', b'\r'):
                output.write(b'\n')
        table.to_csv(output, sep='\t', index=False, header=empty if header is None else header)


def _write_tsv(table, table_path):
    """Write a public TSV."""
    table.to_csv(table_path, sep='\t', index=False)


def _numbered_probability_columns(likelihood_table):
    """Return canonical dynamic likelihood columns or reject the schema."""
    base_columns = set(COUNT_GROUP_LIKELIHOOD_BASE_COLUMNS)
    probability_columns = []
    unexpected_columns = []
    for column in likelihood_table.columns:
        if column in base_columns:
            continue
        if column.startswith('Log_Prob_Mult_'):
            prefix = 'Log_Prob_Mult_'
            first_index = 1
        elif column.startswith('Log_Prob_Subclone_'):
            prefix = 'Log_Prob_Subclone_'
            first_index = 0
        else:
            unexpected_columns.append(column)
            continue
        suffix = column.removeprefix(prefix)
        if not suffix.isdigit() or int(suffix) < first_index:
            raise ValueError(
                'Count-group-likelihood columns must use numbered '
                'Log_Prob_Mult_1... or Log_Prob_Subclone_0... names; observed '
                f'{column!r}'
            )
        probability_columns.append((prefix, int(suffix), column))

    if unexpected_columns:
        raise ValueError(
            'Unexpected count-group-likelihood table column(s): '
            + ', '.join(map(str, unexpected_columns))
        )

    ordered_columns = []
    for prefix, first_index in (
        ('Log_Prob_Mult_', 1),
        ('Log_Prob_Subclone_', 0),
    ):
        indexed_columns = sorted(
            (index, column)
            for observed_prefix, index, column in probability_columns
            if observed_prefix == prefix
        )
        if indexed_columns:
            observed_indices = [index for index, _ in indexed_columns]
            expected_indices = list(
                range(first_index, max(observed_indices) + 1)
            )
            if observed_indices != expected_indices:
                raise ValueError(
                    f'{prefix} columns must be consecutively numbered from '
                    f'{first_index}'
                )
            ordered_columns.extend(column for _, column in indexed_columns)

    if not any(column.startswith('Log_Prob_Mult_') for column in ordered_columns):
        raise ValueError(
            'Count-group-likelihood table must contain at least Log_Prob_Mult_1'
        )
    return ordered_columns


def _validate_dense_ids(table, id_column, table_name):
    numeric_ids = pd.to_numeric(table[id_column], errors='coerce')
    valid_ids = (
        numeric_ids.notna()
        & np.isfinite(numeric_ids)
        & numeric_ids.mod(1).eq(0)
        & numeric_ids.ge(0)
    )
    if not valid_ids.all():
        raise ValueError(
            f'{table_name} {id_column} must contain nonnegative integers'
        )
    table[id_column] = numeric_ids.astype(np.int64)
    observed_ids = np.sort(table[id_column].to_numpy())
    expected_ids = np.arange(len(table), dtype=np.int64)
    if not np.array_equal(observed_ids, expected_ids):
        raise ValueError(
            f'{table_name} {id_column} must be sample-wide, zero-based, '
            'unique, and dense'
        )


def _validate_positive_integer_column(table, column, table_name):
    numeric_values = pd.to_numeric(table[column], errors='coerce')
    valid_values = (
        numeric_values.notna()
        & np.isfinite(numeric_values)
        & numeric_values.mod(1).eq(0)
        & numeric_values.gt(0)
    )
    if not valid_values.all():
        raise ValueError(
            f'{table_name} {column} must contain positive integers'
        )
    table[column] = numeric_values.astype(np.int64)


def _validate_nonnegative_integer_column(table, column, table_name):
    numeric_values = pd.to_numeric(table[column], errors='coerce')
    valid_values = (
        numeric_values.notna()
        & np.isfinite(numeric_values)
        & numeric_values.mod(1).eq(0)
        & numeric_values.ge(0)
    )
    if not valid_values.all():
        raise ValueError(
            f'{table_name} {column} must contain nonnegative integers'
        )
    table[column] = numeric_values.astype(np.int64)


def _select_exact_columns(table, columns, table_name):
    missing_columns = [
        column for column in columns if column not in table.columns
    ]
    unexpected_columns = [
        column for column in table.columns if column not in columns
    ]
    if missing_columns or unexpected_columns:
        details = []
        if missing_columns:
            details.append('missing: ' + ', '.join(missing_columns))
        if unexpected_columns:
            details.append('unexpected: ' + ', '.join(unexpected_columns))
        raise ValueError(
            f'Invalid {table_name} columns; ' + '; '.join(details)
        )
    return table.loc[:, columns]


def _attach_sample_id(table, sample_id, table_name):
    table = table.copy()
    if 'Sample_ID' in table.columns:
        observed_sample_ids = set(table['Sample_ID'])
        if observed_sample_ids != {sample_id}:
            raise ValueError(
                f'{table_name} Sample_ID must equal {sample_id!r}'
            )
        table['Sample_ID'] = sample_id
    else:
        table.insert(0, 'Sample_ID', sample_id)
    return table


def _canonical_phasing(table, column='Phasing'):
    return table[column].astype('string').fillna('non_phased').astype(str)


def _prepare_group_output_tables(sample, mutation_table):
    """Build and validate the normalized sample-wide mutation data contract."""
    mutation_table = mutation_table.copy()
    if mutation_table.empty:
        raise ValueError('Mutation table must not be empty')
    if 'Phase_Group_ID' not in mutation_table.columns:
        raise ValueError('Mutation table is missing Phase_Group_ID')

    sample_id = validation.validate_sample_id(sample.sample_id)
    table_specs = (
        (
            sample.get_count_group_table(),
            COUNT_GROUP_TABLE_COLUMNS,
            'Count-group table',
        ),
        (
            sample.get_phase_group_table(),
            PHASE_GROUP_TABLE_COLUMNS,
            'Phase-group table',
        ),
        (
            sample.get_likelihood_context_table(),
            LIKELIHOOD_CONTEXT_TABLE_COLUMNS,
            'Likelihood-context table',
        ),
        (
            sample.get_segment_context_table(),
            SEGMENT_CONTEXT_TABLE_COLUMNS,
            'Segment-context table',
        ),
        (
            sample.get_count_group_likelihood_table(),
            None,
            'Count-group-likelihood table',
        ),
        (
            sample.get_segment_group_table(),
            SEGMENT_GROUP_TABLE_COLUMNS,
            'Segment-group table',
        ),
    )
    prepared_tables = []
    for source_table, columns, table_name in table_specs:
        table = _attach_sample_id(source_table, sample_id, table_name)
        if table.empty:
            raise ValueError(f'{table_name} must not be empty')
        if columns is not None:
            table = _select_exact_columns(table, columns, table_name)
        prepared_tables.append(table)
    (
        count_group_table,
        phase_group_table,
        likelihood_context_table,
        segment_context_table,
        count_group_likelihood_table,
        segment_group_table,
    ) = prepared_tables

    probability_columns = _numbered_probability_columns(
        count_group_likelihood_table
    )
    count_group_likelihood_table = count_group_likelihood_table.loc[
        :,
        COUNT_GROUP_LIKELIHOOD_BASE_COLUMNS + probability_columns,
    ]

    for table, id_column, table_name in (
        (count_group_table, 'Count_Group_ID', 'Count-group table'),
        (phase_group_table, 'Phase_Group_ID', 'Phase-group table'),
        (
            likelihood_context_table,
            'Likelihood_Context_ID',
            'Likelihood-context table',
        ),
    ):
        _validate_dense_ids(table, id_column, table_name)

    for table, column, table_name in (
        (phase_group_table, 'Count_Group_ID', 'Phase-group table'),
        (
            segment_context_table,
            'Likelihood_Context_ID',
            'Segment-context table',
        ),
        (
            count_group_likelihood_table,
            'Likelihood_Context_ID',
            'Count-group-likelihood table',
        ),
        (
            count_group_likelihood_table,
            'Count_Group_ID',
            'Count-group-likelihood table',
        ),
        (segment_group_table, 'Phase_Group_ID', 'Segment-group table'),
    ):
        _validate_nonnegative_integer_column(table, column, table_name)
    _validate_positive_integer_column(
        segment_group_table,
        'N_Mutations',
        'Segment-group table',
    )

    for column in ('Tumor_Ref_Count', 'Tumor_Alt_Count'):
        numeric_counts = pd.to_numeric(
            count_group_table[column], errors='coerce'
        )
        valid_counts = (
            numeric_counts.notna()
            & np.isfinite(numeric_counts)
            & numeric_counts.mod(1).eq(0)
            & numeric_counts.ge(0)
        )
        if not valid_counts.all():
            raise ValueError(
                f'Count-group table {column} must contain nonnegative integers'
            )
        count_group_table[column] = numeric_counts.astype(np.int64)
    if (
        count_group_table['Tumor_Ref_Count']
        + count_group_table['Tumor_Alt_Count']
    ).le(0).any():
        raise ValueError('Every count group must have positive total coverage')

    for column in ('Major_CN', 'Minor_CN', 'Normal_Total_CN'):
        _validate_nonnegative_integer_column(
            likelihood_context_table,
            column,
            'Likelihood-context table',
        )
    if likelihood_context_table['Major_CN'].le(0).any():
        raise ValueError('Likelihood-context Major_CN must be positive')
    if (
        likelihood_context_table['Minor_CN']
        > likelihood_context_table['Major_CN']
    ).any():
        raise ValueError(
            'Likelihood-context Minor_CN must not exceed Major_CN'
        )

    valid_phasings = {'non_phased', 'major', 'minor'}
    if not phase_group_table['Phasing'].isin(valid_phasings).all():
        raise ValueError(
            'Phase-group table Phasing must be non_phased, major, or minor'
        )

    if count_group_table.duplicated([
        'Tumor_Ref_Count',
        'Tumor_Alt_Count',
    ]).any():
        raise ValueError(
            'Every sample-wide read-count pair must define one count group'
        )
    if phase_group_table.duplicated([
        'Count_Group_ID',
        'Phasing',
    ]).any():
        raise ValueError(
            'Every sample-wide count-group/phasing tuple must define one '
            'phase group'
        )
    if likelihood_context_table.duplicated([
        'Major_CN',
        'Minor_CN',
        'Normal_Total_CN',
    ]).any():
        raise ValueError(
            'Every copy-number observation context must define one '
            'likelihood context'
        )
    if segment_context_table['Segment_ID'].duplicated().any():
        raise ValueError(
            'Every Segment_ID must define exactly one likelihood context'
        )
    if count_group_likelihood_table.duplicated([
        'Likelihood_Context_ID',
        'Count_Group_ID',
    ]).any():
        raise ValueError(
            'Count-group-likelihood compound keys must be unique'
        )
    if segment_group_table.duplicated([
        'Segment_ID',
        'Phase_Group_ID',
    ]).any():
        raise ValueError('Segment-group compound keys must be unique')

    phase_order = {'non_phased': 0, 'major': 1, 'minor': 2}
    observed_count_tuples = list(
        count_group_table.sort_values('Count_Group_ID', kind='stable')[
            ['Tumor_Ref_Count', 'Tumor_Alt_Count']
        ].itertuples(index=False, name=None)
    )
    if observed_count_tuples != sorted(observed_count_tuples):
        raise ValueError(
            'Count_Group_ID must follow sample-wide ascending ref/alt order'
        )
    observed_phase_tuples = list(
        phase_group_table.sort_values('Phase_Group_ID', kind='stable')[
            ['Count_Group_ID', 'Phasing']
        ].itertuples(index=False, name=None)
    )
    expected_phase_tuples = sorted(
        observed_phase_tuples,
        key=lambda value: (value[0], phase_order[value[1]]),
    )
    if observed_phase_tuples != expected_phase_tuples:
        raise ValueError(
            'Phase_Group_ID must follow sample-wide count-group and canonical '
            'phasing order'
        )
    observed_context_tuples = list(
        likelihood_context_table.sort_values(
            'Likelihood_Context_ID', kind='stable'
        )[['Major_CN', 'Minor_CN', 'Normal_Total_CN']].itertuples(
            index=False,
            name=None,
        )
    )
    if observed_context_tuples != sorted(observed_context_tuples):
        raise ValueError(
            'Likelihood_Context_ID must follow ascending Major_CN, Minor_CN, '
            'and Normal_Total_CN order'
        )

    count_ids = set(count_group_table['Count_Group_ID'])
    phase_ids = set(phase_group_table['Phase_Group_ID'])
    context_ids = set(likelihood_context_table['Likelihood_Context_ID'])
    if not set(phase_group_table['Count_Group_ID']).issubset(count_ids):
        raise ValueError('Every phase group must reference a count group')
    if not set(segment_context_table['Likelihood_Context_ID']).issubset(
        context_ids
    ):
        raise ValueError(
            'Every segment context must reference a likelihood context'
        )
    if not set(count_group_likelihood_table['Count_Group_ID']).issubset(
        count_ids
    ):
        raise ValueError(
            'Every count-group likelihood must reference a count group'
        )
    if not set(
        count_group_likelihood_table['Likelihood_Context_ID']
    ).issubset(context_ids):
        raise ValueError(
            'Every count-group likelihood must reference a likelihood context'
        )
    if not set(segment_group_table['Phase_Group_ID']).issubset(phase_ids):
        raise ValueError('Every segment group must reference a phase group')

    phase_with_counts = phase_group_table.merge(
        count_group_table,
        on=['Sample_ID', 'Count_Group_ID'],
        how='left',
        validate='many_to_one',
    )

    for table in (mutation_table, segment_context_table, segment_group_table):
        for segment_id in table['Segment_ID'].unique():
            validation.validate_segment_id(segment_id)
    mutation_phase_ids = pd.to_numeric(
        mutation_table['Phase_Group_ID'], errors='coerce'
    )
    valid_mutation_phase_ids = (
        mutation_phase_ids.notna()
        & np.isfinite(mutation_phase_ids)
        & mutation_phase_ids.mod(1).eq(0)
        & mutation_phase_ids.ge(0)
    )
    if not valid_mutation_phase_ids.all():
        raise ValueError('Mutation Phase_Group_ID must contain nonnegative integers')
    mutation_table['Phase_Group_ID'] = mutation_phase_ids.astype(np.int64)

    mutation_groups = mutation_table.loc[
        :,
        [
            'Segment_ID',
            'Phase_Group_ID',
            'Tumor_Ref_Count',
            'Tumor_Alt_Count',
            'Phasing',
        ],
    ].copy()
    mutation_groups['Phasing'] = _canonical_phasing(mutation_groups)
    mapped_mutations = mutation_groups.merge(
        phase_with_counts.loc[
            :,
            [
                'Phase_Group_ID',
                'Phasing',
                'Tumor_Ref_Count',
                'Tumor_Alt_Count',
            ],
        ],
        on=['Phase_Group_ID'],
        how='left',
        validate='many_to_one',
        suffixes=('_Mutation', '_Group'),
        indicator=True,
    )
    if not mapped_mutations['_merge'].eq('both').all():
        raise ValueError('Every mutation must reference a phase group')
    phasing_matches = (
        mapped_mutations['Phasing_Mutation'].astype(str).to_numpy()
        == mapped_mutations['Phasing_Group'].astype(str).to_numpy()
    )
    if not np.all(phasing_matches):
        raise ValueError(
            'Mutation Phasing must match its referenced phase group'
        )
    for column in ('Tumor_Ref_Count', 'Tumor_Alt_Count'):
        mutation_values = pd.to_numeric(
            mapped_mutations[f'{column}_Mutation'], errors='coerce'
        ).to_numpy()
        group_values = pd.to_numeric(
            mapped_mutations[f'{column}_Group'], errors='coerce'
        ).to_numpy()
        if not np.array_equal(mutation_values, group_values):
            raise ValueError(
                f'Mutation {column} must match its referenced count group'
            )

    observed_phase_sizes = mutation_table.groupby(
        ['Segment_ID', 'Phase_Group_ID'], sort=False
    ).size()
    expected_phase_sizes = segment_group_table.set_index(
        ['Segment_ID', 'Phase_Group_ID']
    )['N_Mutations']
    if not observed_phase_sizes.sort_index().equals(
        expected_phase_sizes.sort_index()
    ):
        raise ValueError(
            'Mutation membership must match phase-group N_Mutations'
        )

    mutation_segments = set(mutation_table['Segment_ID'])
    if set(segment_context_table['Segment_ID']) != mutation_segments:
        raise ValueError(
            'Segment-context rows must exactly cover mutation segments'
        )
    if set(segment_group_table['Segment_ID']) != mutation_segments:
        raise ValueError(
            'Segment-group rows must exactly cover mutation segments'
        )

    used_phase_ids = set(segment_group_table['Phase_Group_ID'])
    if used_phase_ids != phase_ids:
        raise ValueError(
            'Phase-group rows must exactly cover sample-used phase groups'
        )
    if set(phase_group_table['Count_Group_ID']) != count_ids:
        raise ValueError(
            'Count-group rows must exactly cover sample-used count groups'
        )
    if set(segment_context_table['Likelihood_Context_ID']) != context_ids:
        raise ValueError(
            'Likelihood-context rows must exactly cover segment contexts'
        )

    context_usage = (
        segment_group_table
        .merge(
            phase_group_table.loc[:, ['Phase_Group_ID', 'Count_Group_ID']],
            on='Phase_Group_ID',
            how='left',
            validate='many_to_one',
        )
        .merge(
            segment_context_table.loc[
                :, ['Segment_ID', 'Likelihood_Context_ID']
            ],
            on='Segment_ID',
            how='left',
            validate='many_to_one',
        )
    )
    required_likelihood_keys = set(context_usage.loc[
        :, ['Likelihood_Context_ID', 'Count_Group_ID']
    ].itertuples(index=False, name=None))
    observed_likelihood_keys = set(count_group_likelihood_table.loc[
        :, ['Likelihood_Context_ID', 'Count_Group_ID']
    ].itertuples(index=False, name=None))
    if observed_likelihood_keys != required_likelihood_keys:
        raise ValueError(
            'Count-group-likelihood rows must exactly cover observed '
            'context/count-group pairs'
        )

    segment_metadata_columns = [
        'Segment_ID',
        'Chromosome',
        'Major_CN',
        'Minor_CN',
    ]
    missing_metadata = [
        column
        for column in segment_metadata_columns
        if column not in mutation_table.columns
    ]
    if missing_metadata:
        raise ValueError(
            'Mutation table is missing context-validation column(s): '
            + ', '.join(missing_metadata)
        )
    for column in ('Chromosome', 'Major_CN', 'Minor_CN'):
        if mutation_table.groupby('Segment_ID', sort=False)[column].nunique(
            dropna=False
        ).gt(1).any():
            raise ValueError(
                f'Mutation {column} must be unique within every Segment_ID'
            )
    segment_metadata = mutation_table.loc[
        :, segment_metadata_columns
    ].drop_duplicates('Segment_ID')
    segment_metadata['Major_CN'] = pd.to_numeric(
        segment_metadata['Major_CN'], errors='coerce'
    )
    segment_metadata['Minor_CN'] = pd.to_numeric(
        segment_metadata['Minor_CN'], errors='coerce'
    )
    expected_normal_cn = np.array([
        dataloader.get_normal_total_copy_number(
            str(chromosome),
            getattr(sample, 'sex', None),
        )
        for chromosome in segment_metadata['Chromosome']
    ], dtype=np.int64)
    segment_metadata['Expected_Normal_Total_CN'] = expected_normal_cn
    mapped_segment_contexts = (
        segment_context_table
        .merge(
            likelihood_context_table,
            on=['Sample_ID', 'Likelihood_Context_ID'],
            how='left',
            validate='many_to_one',
        )
        .merge(
            segment_metadata,
            on='Segment_ID',
            how='left',
            validate='one_to_one',
            suffixes=('_Context', '_Mutation'),
        )
    )
    if not np.array_equal(
        mapped_segment_contexts['Major_CN_Context'].to_numpy(),
        mapped_segment_contexts['Major_CN_Mutation'].to_numpy(),
    ) or not np.array_equal(
        mapped_segment_contexts['Minor_CN_Context'].to_numpy(),
        mapped_segment_contexts['Minor_CN_Mutation'].to_numpy(),
    ):
        raise ValueError(
            'Segment likelihood-context copy number must match mutation '
            'segment copy number'
        )
    if not np.array_equal(
        mapped_segment_contexts['Normal_Total_CN'].to_numpy(),
        mapped_segment_contexts['Expected_Normal_Total_CN'].to_numpy(),
    ):
        raise ValueError(
            'Likelihood-context Normal_Total_CN must match chromosome and sex'
        )
    segment_phase_context = context_usage.merge(
        phase_group_table.loc[:, ['Phase_Group_ID', 'Phasing']],
        on='Phase_Group_ID',
        how='left',
        validate='many_to_one',
    ).merge(
        likelihood_context_table.loc[
            :, ['Likelihood_Context_ID', 'Major_CN', 'Minor_CN']
        ],
        on='Likelihood_Context_ID',
        how='left',
        validate='many_to_one',
    )
    invalid_minor_phase = (
        segment_phase_context['Phasing'].eq('minor')
        & segment_phase_context['Minor_CN'].eq(0)
    )
    if invalid_minor_phase.any():
        raise ValueError(
            'Minor-phased segment groups require positive Minor_CN'
        )

    max_major_cn = int(likelihood_context_table['Major_CN'].max())
    subclone_table = sample.get_subclone_table()
    n_subclones = 0 if subclone_table is None else len(subclone_table.index)
    expected_probability_columns = [
        f'Log_Prob_Mult_{multiplicity}'
        for multiplicity in range(1, max_major_cn + 1)
    ] + [
        f'Log_Prob_Subclone_{subclone}'
        for subclone in range(n_subclones)
    ]
    if probability_columns != expected_probability_columns:
        raise ValueError(
            'Count-group-likelihood probability columns must span every '
            'sample multiplicity and subclone in canonical order'
        )
    source_probability_table = count_group_likelihood_table[
        probability_columns
    ]
    probability_table = source_probability_table.apply(
        pd.to_numeric,
        errors='coerce',
    )
    invalid_numeric_values = (
        source_probability_table.notna() & probability_table.isna()
    )
    if invalid_numeric_values.any().any():
        raise ValueError(
            'Count-group likelihoods must be numeric or blank'
        )
    count_group_likelihood_table.loc[
        :, probability_columns
    ] = probability_table
    context_major_cn = likelihood_context_table.set_index(
        'Likelihood_Context_ID'
    )['Major_CN']
    for row_index, likelihood_row in count_group_likelihood_table.iterrows():
        row_major_cn = int(
            context_major_cn.loc[likelihood_row['Likelihood_Context_ID']]
        )
        active_mult_columns = [
            f'Log_Prob_Mult_{multiplicity}'
            for multiplicity in range(1, row_major_cn + 1)
        ]
        inactive_mult_columns = [
            f'Log_Prob_Mult_{multiplicity}'
            for multiplicity in range(row_major_cn + 1, max_major_cn + 1)
        ]
        required_columns = active_mult_columns + expected_probability_columns[
            max_major_cn:
        ]
        required_values = probability_table.loc[
            row_index, required_columns
        ].to_numpy(dtype=float)
        if np.isnan(required_values).any() or np.any(required_values > 0):
            raise ValueError(
                'Applicable count-group log likelihoods must be nonpositive '
                'numbers (negative infinity denotes zero likelihood)'
            )
        if inactive_mult_columns and probability_table.loc[
            row_index, inactive_mult_columns
        ].notna().any():
            raise ValueError(
                'Log_Prob_Mult_* values above a context Major_CN must be blank'
            )
        if not np.isclose(np.exp(required_values).sum(), 1.0):
            raise ValueError(
                'Every count-group likelihood row must sum to one after exponentiation'
            )

    count_group_table = count_group_table.sort_values(
        'Count_Group_ID', kind='stable', ignore_index=True
    )
    phase_group_table = phase_group_table.sort_values(
        'Phase_Group_ID', kind='stable', ignore_index=True
    )
    likelihood_context_table = likelihood_context_table.sort_values(
        'Likelihood_Context_ID', kind='stable', ignore_index=True
    )
    count_group_likelihood_table = count_group_likelihood_table.sort_values(
        ['Likelihood_Context_ID', 'Count_Group_ID'],
        kind='stable',
        ignore_index=True,
    )
    segment_order = {
        segment_id: index
        for index, segment_id in enumerate(
            dict.fromkeys(mutation_table['Segment_ID'].tolist())
        )
    }

    def sort_segment_table(table, id_column):
        return (
            table.assign(_Segment_Order=table['Segment_ID'].map(segment_order))
            .sort_values(
                ['_Segment_Order', id_column], kind='stable', ignore_index=True
            )
            .drop(columns='_Segment_Order')
        )

    segment_context_table = sort_segment_table(
        segment_context_table, 'Likelihood_Context_ID'
    )
    segment_group_table = sort_segment_table(
        segment_group_table, 'Phase_Group_ID'
    )

    repeated_columns = [
        column
        for column in mutation_table.columns
        if column in {
            'Count_Group_ID',
            'Likelihood_Context_ID',
            'Tumor_Ref_Count',
            'Tumor_Alt_Count',
            'Phasing',
            'Major_CN',
            'Minor_CN',
            'Total_CN',
            'Gain_Type',
        } or (isinstance(column, str) and column.startswith(('Log_Prob_', 'Alt_Count_Correction_')))
    ]
    mutation_table = mutation_table.drop(columns=repeated_columns)
    mutation_columns = mutation_table.columns.tolist()
    mutation_columns.remove('Phase_Group_ID')
    phase_group_position = mutation_columns.index(
        'Segment_Mutation_Index'
    ) + 1
    mutation_columns.insert(phase_group_position, 'Phase_Group_ID')
    mutation_table = mutation_table.loc[:, mutation_columns]

    return (
        mutation_table,
        count_group_table,
        phase_group_table,
        likelihood_context_table,
        segment_context_table,
        count_group_likelihood_table,
        segment_group_table,
    )


def write_route_table(route_table, route_table_path, *, header=None):
    _append_table(route_table, route_table_path, ROUTE_TABLE_COLUMNS, header=header)


def write_gain_timing_table(timing_table, timing_table_path, *, header=None):
    _append_table(
        timing_table,
        timing_table_path,
        GAIN_TIMING_TABLE_COLUMNS,
        column_dtypes={'Node': 'Int64'},
        header=header,
    )


@contextmanager
def _open_segment_table(path, columns):
    """Start the sample-wide TSV with its header, including for an empty sample."""
    with path.open('w', encoding='utf-8', newline='') as output:
        _write_tsv(pd.DataFrame(columns=columns), output)
        yield output


def get_wgd_info(
    wgd_posterior,
    interval=DEFAULT_TIMING_INTERVALS.sample_wgd,
    rounding_digits=timingio.WGD_REPORT_DECIMALS,
):
    if wgd_posterior is None:
        wgd_timing = np.nan
        wgd_timing_ci_high = np.nan
        wgd_timing_ci_low = np.nan
    else:
        wgd_timing = np.round(wgd_posterior.quantile(0.5), rounding_digits)
        wgd_timing_ci_low, wgd_timing_ci_high = wgd_posterior.interval(interval)
        wgd_timing_ci_low = np.round(
            wgd_timing_ci_low,
            rounding_digits,
        )
        wgd_timing_ci_high = np.round(
            wgd_timing_ci_high,
            rounding_digits,
        )
    return {
        'WGD_Timing': wgd_timing,
        'WGD_Timing_CI_Low': wgd_timing_ci_low,
        'WGD_Timing_CI_High': wgd_timing_ci_high,
    }


def get_potential_wgd_segments(
    sample,
    min_wgd_mutations: int = MIN_WGD_MUTATIONS,
):
    valid_autosomes = set(sample.autosomes)
    potential_wgd_segments = []
    for segment in sample.segments:
        if segment.major_cn ==2 and segment.n_mutations >= min_wgd_mutations and segment.chromosome in valid_autosomes:
            potential_wgd_segments.append(segment)
    return potential_wgd_segments

def _get_wgd_timing_model(segment):
    """Return the copy-number geometry and likelihood store for WGD timing.

    Balanced 2+2 segments represent two copies of each parental allele created
    by the same WGD.  Their WGD timing is therefore fit with one representative
    duplicated allele (2+0 geometry).  All mutations, including phased rows,
    contribute once through the original segment's combined likelihood arrays.
    The original segment and its multiplicity store are left unchanged.
    """
    mult_probabilities = segment.multiplicity_probabilities
    if segment.major_cn != 2 or segment.minor_cn != 2:
        return segment.minor_cn, mult_probabilities

    pseudo_minor_cn = 0

    # The balanced likelihood matrix is assembled column-wise and can be
    # Fortran-contiguous.  The cached Numba likelihood kernel requires the
    # mutation-by-state input to be C-contiguous; passing the transposed layout
    # can crash inside compiled code rather than raising a Python exception.
    combined_array = np.ascontiguousarray(
        mult_probabilities.combined_array,
        dtype=np.float64,
    )
    combined_correction = np.ascontiguousarray(
        mult_probabilities.reads_correction_combined_array,
        dtype=np.float64,
    )
    combined_array_store = {
        'Non_Phased': combined_array,
        'Major': None,
        'Minor': None,
        'All': combined_array,
    }
    combined_correction_store = {
        'Non_Phased': combined_correction,
        'Major': None,
        'Minor': None,
        'All': combined_correction,
    }
    combined_weight_store = {
        'Non_Phased': mult_probabilities.combined_weights,
        'Major': None,
        'Minor': None,
        'All': mult_probabilities.combined_weights,
    }
    wgd_mult_probabilities = MultProbabilityStore(
        combined_array_store,
        combined_correction_store,
        combined_weight_store,
        major_cn=segment.major_cn,
        minor_cn=pseudo_minor_cn,
        n_subclones=mult_probabilities.n_subclones,
    )
    return pseudo_minor_cn, wgd_mult_probabilities


def _get_wgd_segment_result(segment, classifier, interval_config):
    wgd_route_table = classifier.get_route_table()
    wgd_timing_table = classifier.get_timing_table(
        interval=interval_config.route_gain,
    )
    wgd_timing_table = pd.merge(
        wgd_route_table,
        wgd_timing_table,
        on=['Route', 'Inference_Route'],
        how='inner',
        validate='one_to_many',
    )
    for key, val in segment.get_info_dict(rng=classifier.rng).items():
        wgd_timing_table[key] = val

    classifier_route = list(classifier.routes.values())[0]
    segment_timing = classifier_route.get_node_timing(0)
    return wgd_timing_table, segment_timing


def time_wgd_major_cn_2(
    sample,
    output_dir,
    timing_dict_dir,
    interval_config=DEFAULT_TIMING_INTERVALS,
    subclone_fraction_prior=DEFAULT_SUBCLONE_FRACTION_PRIOR,
    unordered_balanced_route_prior=DEFAULT_UNORDERED_BALANCED_ROUTE_PRIOR,
    *,
    min_wgd_overlap=0.,
    rng=None,
):
    min_wgd_overlap = validation.validate_proportion(min_wgd_overlap, 'min_wgd_overlap')
    if rng is None:
        rng = np.random.default_rng()
    subclone_fraction_prior = validate_subclone_fraction_prior(
        subclone_fraction_prior
    )
    unordered_balanced_route_prior = validation.validate_boolean(
        unordered_balanced_route_prior, 'unordered_balanced_route_prior',
    )

    validation.validate_sample_id(sample.sample_id)
    wgd_timing_table_path = output_dir/f"{sample.sample_id}_gain_timing_table_wgd_segments.tsv"
    potential_wgd_segments = get_potential_wgd_segments(sample)
    if not potential_wgd_segments:
        raise IneligibleSampleError(
            'no_eligible_wgd_segments',
            "No eligible segments with enough mutations for WGD timing in "
            f"sample {sample.sample_id}: at least one autosomal major-copy-"
            f"number-2 segment with {MIN_WGD_MUTATIONS} or more retained "
            "mutations is required."
        )
 
    segment_ci_store = {}
    segment_width_store = {}

    work = progress.phase(f'Timing WGD candidate segments for {sample.sample_id}', total=len(potential_wgd_segments),
                          unit='segments', command='gritic')
    jobs_by_pseudo_minor_cn = {}
    segment_rngs = route_smc_numba.spawn_rngs(rng, len(potential_wgd_segments))
    for segment, segment_rng in zip(potential_wgd_segments, segment_rngs, strict=True):
        pseudo_minor_cn, mult_probabilities = _get_wgd_timing_model(segment)
        state_jobs = jobs_by_pseudo_minor_cn.setdefault(
            pseudo_minor_cn,
            {'route_trees': None, 'records': []},
        )
        classifier = RouteClassifier(
            segment.major_cn,
            pseudo_minor_cn,
            False,
            'No_WGD',
            subclone_fraction_prior=subclone_fraction_prior,
            unordered_balanced_route_prior=unordered_balanced_route_prior,
            route_trees=state_jobs['route_trees'],
            rng=segment_rng,
        )
        if state_jobs['route_trees'] is None:
            state_jobs['route_trees'] = {
                route_id: route.route_tree
                for route_id, route in classifier.routes.items()
            }
        state_jobs['records'].append((
            segment,
            classifier,
            mult_probabilities,
            getattr(segment, 'subclone_table', None),
        ))

    results_by_segment_id = {}
    for pseudo_minor_cn, state_jobs in jobs_by_pseudo_minor_cn.items():
        work.detail(f'Model minor copy number {pseudo_minor_cn}')
        fit_route_classifiers(
            [
                (classifier, mult_probabilities, subclone_table)
                for (
                    _,
                    classifier,
                    mult_probabilities,
                    subclone_table,
                ) in state_jobs['records']
            ],
            None,
        )
        for segment, classifier, _, _ in state_jobs['records']:
            progress.detail(f'Timing WGD segment {segment}', command='gritic')
            results_by_segment_id[id(segment)] = _get_wgd_segment_result(
                segment,
                classifier,
                interval_config,
            )
            work.advance()

    wgd_timing_tables = []
    for segment in potential_wgd_segments:
        wgd_timing_table, segment_timing = results_by_segment_id[id(segment)]
        wgd_timing_tables.append(wgd_timing_table)

        if not np.isfinite(segment_timing).all():
            continue
        segment_timing_ci_low, segment_timing_ci_high = (
            get_interval_bounds(
                segment_timing,
                interval_config.wgd_overlap,
            )
        )
        segment_ci_store[segment.segment_id] = (
            segment_timing_ci_low,
            segment_timing_ci_high,
        )
        segment_width_store[segment.segment_id] = segment.width

    if not segment_ci_store:
        raise ValueError(
            "No eligible major-copy-number-2 segment produced a finite WGD "
            f"timing interval for sample {sample.sample_id}."
        )
    
    wgd_timing_table = pd.concat(wgd_timing_tables)
    wgd_timing_table = wgd_timing_table.drop(
        columns=[
            'Node',
            'Average_Pre_WGD_Losses',
            'Average_Post_WGD_Losses',
            'Probability',
            'Probability_SE',
            'Penalized_Probability_SE',
        ],
        errors='ignore',
    )
 
    max_segment_width = sum(segment_width_store.values())
    segments_with_max_overlap,overlap_width,best_overlap_timing = distributiontools.get_ids_with_maximum_overlap(segment_ci_store,segment_width_store)
    
    overlap_proportion = overlap_width/max_segment_width
    
    wgd_timing_table['Best_Overlap_Timing'] = best_overlap_timing
    wgd_timing_table['Overlap_Proportion'] = overlap_proportion
    wgd_timing_table['Intersecting'] = wgd_timing_table['Segment_ID'].isin(segments_with_max_overlap)
    
    _write_tsv(wgd_timing_table, wgd_timing_table_path)
    if overlap_proportion < min_wgd_overlap:
        return None, [], overlap_proportion, best_overlap_timing
    
   
    overlapping_segments = [segment for segment in potential_wgd_segments if segment.segment_id in segments_with_max_overlap]
    non_overlapping_segment_ids = [segment.segment_id for segment in potential_wgd_segments if segment.segment_id not in segments_with_max_overlap]
    
    progress.phase(f'Fitting pooled WGD timing for {sample.sample_id}', command='gritic')
    posterior = get_combined_segment_timing_cn_2(
        overlapping_segments,
        sample.subclone_table,
        sample.purity,
        timing_dict_dir,
        subclone_fraction_prior=subclone_fraction_prior,
        unordered_balanced_route_prior=unordered_balanced_route_prior,
        rng=rng,
    )
    return posterior, non_overlapping_segment_ids, overlap_proportion, best_overlap_timing


def _build_pooled_wgd_class(
    minor_cn,
    mutation_table,
    combined_width,
    subclone_table,
    sample_purity,
    apply_reads_correction,
    min_mutation_alt_count,
    coverage_vaf_quantile,
    subclone_fraction_prior,
    unordered_balanced_route_prior,
    rng,
):
    mutation_table = mutation_table.copy()
    mutation_table['Segment_ID'] = f'Minor_CN_{minor_cn}'
    mutation_table['Chromosome'] = np.nan
    mutation_table['Segment_Start'] = 0
    mutation_table['Segment_End'] = combined_width

    new_seg = Segment(
        mutation_table,
        subclone_table,
        sample_purity,
        sex=None,
        apply_reads_correction=apply_reads_correction,
        min_mutation_alt_count=min_mutation_alt_count,
        coverage_vaf_quantile=coverage_vaf_quantile,
    )
    pseudo_minor_cn, mult_probabilities = _get_wgd_timing_model(new_seg)
    classifier = RouteClassifier(
        new_seg.major_cn,
        pseudo_minor_cn,
        False,
        'No_WGD',
        subclone_fraction_prior=subclone_fraction_prior,
        unordered_balanced_route_prior=unordered_balanced_route_prior,
        rng=rng,
    )
    route, = classifier.routes.values()
    alpha = _route_share_alpha(mult_probabilities, new_seg.subclone_table, subclone_fraction_prior)
    return classifier, RouteProblem(route, mult_probabilities, alpha, None)


_WGD_CLASS_ARCHIVE_NAMES = frozenset(
    f'WGD_minor_cn_{minor_cn}{suffix}'
    for minor_cn in (0, 1, 2)
    for suffix in (timingio.TIMING_ARCHIVE_SUFFIX, timingio.TIMING_MANIFEST_SUFFIX)
)


def _remove_unused_wgd_classes(timing_dict_dir, retained):
    for minor_cn in {0, 1, 2}.difference(retained):
        for path in timingio.get_timing_archive_paths(timing_dict_dir, f'WGD_minor_cn_{minor_cn}'):
            path.unlink(missing_ok=True)


def _remove_unused_segment_archives(timing_dict_dir, retained_segment_ids):
    directory = pathlib.Path(timing_dict_dir)
    if not directory.is_dir():
        return
    retained_names = set(_WGD_CLASS_ARCHIVE_NAMES)
    for segment_id in retained_segment_ids:
        for path in timingio.get_timing_archive_paths(directory, segment_id):
            retained_names.add(path.name)
    suffixes = (timingio.TIMING_ARCHIVE_SUFFIX, timingio.TIMING_MANIFEST_SUFFIX)
    for entry in directory.iterdir():
        if (
            entry.name.endswith(suffixes)
            and entry.name not in retained_names
            and (entry.is_file() or entry.is_symlink())
        ):
            entry.unlink(missing_ok=True)


def get_combined_segment_timing_cn_2(
    overlapping_segments,
    subclone_table,
    sample_purity,
    timing_dict_dir,
    subclone_fraction_prior=DEFAULT_SUBCLONE_FRACTION_PRIOR,
    unordered_balanced_route_prior=DEFAULT_UNORDERED_BALANCED_ROUTE_PRIOR,
    *,
    rng=None,
):
    if rng is None:
        rng = np.random.default_rng()
    subclone_fraction_prior = validate_subclone_fraction_prior(
        subclone_fraction_prior
    )
    unordered_balanced_route_prior = validation.validate_boolean(
        unordered_balanced_route_prior, 'unordered_balanced_route_prior',
    )

    mutation_tables = []
    combined_width_by_minor_cn = {}
    min_mutation_alt_counts = {
        segment.min_mutation_alt_count
        for segment in overlapping_segments
    }
    if len(min_mutation_alt_counts) != 1:
        raise ValueError(
            'Combined WGD segments must use one minimum mutation '
            'alternate-read count'
        )
    min_mutation_alt_count = min_mutation_alt_counts.pop()
    coverage_vaf_quantiles = {
        segment.coverage_vaf_quantile
        for segment in overlapping_segments
    }
    if len(coverage_vaf_quantiles) != 1:
        raise ValueError(
            'Combined WGD segments must use one coverage VAF quantile'
        )
    coverage_vaf_quantile = coverage_vaf_quantiles.pop()
    apply_reads_correction_values = {
        segment.apply_reads_correction
        for segment in overlapping_segments
    }
    if len(apply_reads_correction_values) != 1:
        raise ValueError(
            'Combined WGD segments must use one reads-correction setting'
        )
    apply_reads_correction = apply_reads_correction_values.pop()
    for segment in overlapping_segments:
        mutation_tables.append(segment.mutation_table)
        combined_width_by_minor_cn[segment.minor_cn] = (
            combined_width_by_minor_cn.get(segment.minor_cn, 0)
            + int(segment.width)
        )
    combined_mutation_table = pd.concat(mutation_tables)
    assert len(combined_mutation_table['Major_CN'].unique()) ==1
    classifiers = []
    problems = []
    for minor_cn, class_mutations in combined_mutation_table.groupby('Minor_CN'):
        classifier, problem = _build_pooled_wgd_class(
            minor_cn, class_mutations, combined_width_by_minor_cn[minor_cn],
            subclone_table, sample_purity, apply_reads_correction, min_mutation_alt_count,
            coverage_vaf_quantile, subclone_fraction_prior, unordered_balanced_route_prior, rng=rng,
        )
        classifiers.append((minor_cn, classifier))
        problems.append(problem)

    posterior, class_shares = fit_pooled_wgd(problems, rng)
    # All MUTIC class archives use the same joint posterior rows. The sole gain
    # of each pseudo-non-WGD model represents the common duplication time.
    times = posterior.draws[:, None]
    no_marker = np.full(len(times), np.nan)
    for (minor_cn, classifier), problem, shares in zip(classifiers, problems, class_shares, strict=True):
        route = problem.route
        route.n_subclones = len(problem.alpha) - 1
        node_times, route.mult_store = problem.states(times, no_marker, shares)
        route.node_timing = node_times.T
        route.wgd_timing_store = no_marker
        classifier.route_probabilities = {route.route_id: 1.}
        timing_dict = classifier.get_timing_dict(
            {route.short_id: 1.}, target_major_cn=2, target_minor_cn=minor_cn, target_wgd_status=True,
            archive_kind=timingio.ROUTE_PARTICLE_ARCHIVE_KIND_POOLED_WGD,
        )
        write_timing_archive(timing_dict, timing_dict_dir, f'WGD_minor_cn_{minor_cn}')
    _remove_unused_wgd_classes(timing_dict_dir, combined_width_by_minor_cn)
    return posterior


def check_permitted_cn_state(major_cn,minor_cn,wgd_status):
    #enforcing no more than 500 routes per cn state
    if minor_cn> major_cn:
        return False
    if minor_cn <0:
        return False
    if major_cn <=0:
        return False
    if major_cn ==1:
        return True
    if major_cn ==2:
        #we don't produce timing distributions for WGD segments
        if wgd_status:
            return False
        return True
    if major_cn >=3 and major_cn <=5:
        return True
    if major_cn==6 and minor_cn<=4:
        return True
    if  major_cn ==7 and minor_cn<=3:
        return True
    if major_cn ==8 and minor_cn<=1:
        return True
    return False

def get_timeable_segments(
    sample,
    *,
    wgd_status,
    excluded_segment_ids=None,
    min_mutations=0,
):

    complex_segments = {}
    excluded_segment_ids = (
        set()
        if excluded_segment_ids is None
        else set(excluded_segment_ids)
    )
    for segment in sample.segments:
        if segment.segment_id in excluded_segment_ids:
            continue
        if check_permitted_cn_state(segment.major_cn,segment.minor_cn,wgd_status) and segment.n_mutations >= min_mutations:
            segment_cn_state = (segment.major_cn,segment.minor_cn)
            if segment_cn_state not in complex_segments:
                complex_segments[segment_cn_state] = []
            complex_segments[segment_cn_state].append(segment)

    return complex_segments


def _json_scalar(value):
    if isinstance(value, np.generic):
        value = value.item()
    if (
        value is None
        or pd.isna(value)
        or (isinstance(value, float) and not np.isfinite(value))
    ):
        return None
    return value


def write_wgd_calling_info(
    wgd_info,
    overlap_proportion,
    best_overlap_timing,
    major_cn_mode,
    wgd_status,
    output_dir,
    sample_id,
    *,
    interval=DEFAULT_TIMING_INTERVALS.sample_wgd,
):
    calling_info = {
        **wgd_info,
        'Major_CN_Mode': major_cn_mode,
        'Overlap_Proportion': overlap_proportion,
        'WGD_Status': wgd_status,
        'Best_Overlap_Timing': best_overlap_timing,
    }
    if wgd_status:
        calling_info['WGD_Timing_CI_Width'] = interval.width
        calling_info['WGD_Timing_CI_Method'] = interval.method
    calling_info = {
        key: _json_scalar(value)
        for key, value in calling_info.items()
    }
    validation.validate_sample_id(sample_id)
    output_path = output_dir / f'{sample_id}_wgd_calling_info.json'
    timingio.validate_wgd_calling_info(calling_info)
    with output_path.open('w', encoding='utf-8') as output_file:
        json.dump(calling_info, output_file, indent=2, allow_nan=False)
        output_file.write('\n')


def _write_segment_results(
    segment,
    classifier,
    output_dir,
    timing_dict_dir,
    sample_id,
    wgd_status,
    wgd_info,
    interval_config,
    route_output,
    timing_output,
    precision_output,
):
    segment_route_table = classifier.get_route_table()
    segment_timing_table = classifier.get_timing_table(
        interval=interval_config.route_gain,
    )
    for key, val in segment.get_info_dict(rng=classifier.rng).items():
        segment_route_table[key] = val
    segment_route_table = add_wgd_info_to_route_table(
        segment_route_table,
        wgd_info,
        wgd_status,
    )
    segment_route_table['Sample_ID'] = sample_id
    segment_route_table = posteriortablegen.add_penalized_probability(
        segment_route_table
    )

    penalized_probabilities = dict(zip(
        segment_route_table['Route'],
        segment_route_table['Penalized_Probability'],
    ))
    timing_dict = classifier.get_timing_dict(
        penalized_probabilities,
        target_major_cn=segment.major_cn,
        target_minor_cn=segment.minor_cn,
        target_wgd_status=wgd_status,
    )
    if timing_dict is not None:
        write_timing_archive(
            timing_dict,
            timing_dict_dir,
            segment.segment_id,
        )

    segment_timing_table['Segment'] = segment.segment_id
    segment_timing_table['Sample'] = sample_id

    write_route_table(segment_route_table, route_output, header=False)
    write_gain_timing_table(segment_timing_table, timing_output, header=False)
    precisionio.write_gritic_precision_rows(
        precision_output,
        precisionio.gritic_precision_rows(
            sample_id=sample_id,
            segment_id=segment.segment_id,
            segment_route_table=segment_route_table,
            output_routes=classifier._get_output_routes(),
            interval_se_target=route_inference.TIMING_TARGET,
        ),
    )
    methods = {}
    precision = None
    for route in classifier.routes.values():
        methods.setdefault(route.inference_method, []).append(route.short_id)
        if route.smc_precision is not None:
            precision = route.smc_precision
    return {'methods': methods, 'precision': precision}


def process_segments(
    segments,
    wgd_timing_distribution,
    output_dir,
    timing_dict_dir,
    sample_id,
    wgd_status,
    wgd_info,
    interval_config=DEFAULT_TIMING_INTERVALS,
    subclone_fraction_prior=DEFAULT_SUBCLONE_FRACTION_PRIOR,
    unordered_balanced_route_prior=DEFAULT_UNORDERED_BALANCED_ROUTE_PRIOR,
    *,
    rng=None,
):
    if rng is None:
        rng = np.random.default_rng()
    subclone_fraction_prior = validate_subclone_fraction_prior(
        subclone_fraction_prior
    )
    unordered_balanced_route_prior = validation.validate_boolean(
        unordered_balanced_route_prior, 'unordered_balanced_route_prior',
    )

    validation.validate_sample_id(sample_id)
    route_table_path = output_dir/f"{sample_id}_route_table.tsv"
    timing_table_path = output_dir/f"{sample_id}_gain_timing_table.tsv"
    precision_table_path = output_dir/f"{sample_id}{precisionio.GRITIC_PRECISION_SUFFIX}"
    inference_summary = {}
    retained_archive_segments = set()
    total = (sum(len(group) for group in segments.values())
             if all(isinstance(group, Sized) for group in segments.values()) else None)
    work = progress.phase(f'Timing copy-number segments for {sample_id}', total=total, unit='segments', command='gritic')

    with (
        _open_segment_table(route_table_path, ROUTE_TABLE_COLUMNS) as route_output,
        _open_segment_table(timing_table_path, GAIN_TIMING_TABLE_COLUMNS) as timing_output,
        _open_segment_table(precision_table_path, precisionio.GRITIC_PRECISION_COLUMNS) as precision_output,
    ):
        for (major_cn, minor_cn), state_segments in segments.items():
            state_segments = list(state_segments)
            if not state_segments:
                continue

            cn_state_label = f'({major_cn}, {minor_cn})'
            work.detail(f'Copy-number state {cn_state_label}')
            segment_rngs = route_smc_numba.spawn_rngs(rng, len(state_segments))
            prototype_classifier = RouteClassifier(
                major_cn,
                minor_cn,
                wgd_status,
                'Default',
                subclone_fraction_prior=subclone_fraction_prior,
                unordered_balanced_route_prior=unordered_balanced_route_prior,
                rng=segment_rngs[0],
            )
            route_trees = {
                route_id: route.route_tree
                for route_id, route in prototype_classifier.routes.items()
            }
            max_subclones = max(
                0
                if getattr(segment, 'subclone_table', None) is None
                else len(segment.subclone_table.index)
                for segment in state_segments
            )
            estimated_output_bytes = estimate_classifier_output_bytes(
                route_trees,
                max_subclones,
            )
            batch_size = max(
                1,
                SHARED_FIT_OUTPUT_MEMORY_BUDGET
                // max(estimated_output_bytes, 1),
            )
            batch_size = min(len(state_segments), batch_size)
            progress.detail(f'Copy-number state {cn_state_label}, up to {batch_size} segments per batch',
                            command='gritic')

            prototype_available = True
            for batch_start in range(0, len(state_segments), batch_size):
                segment_batch = state_segments[
                    batch_start:batch_start + batch_size
                ]
                batch_rngs = segment_rngs[batch_start:batch_start + batch_size]
                classifier_jobs = []
                for segment, segment_rng in zip(segment_batch, batch_rngs, strict=True):
                    progress.detail(f'Preparing segment {segment}', command='gritic')
                    if prototype_available:
                        classifier = prototype_classifier
                        prototype_classifier = None
                        prototype_available = False
                    else:
                        classifier = RouteClassifier(
                            major_cn,
                            minor_cn,
                            wgd_status,
                            'Default',
                            subclone_fraction_prior=subclone_fraction_prior,
                            unordered_balanced_route_prior=(
                                unordered_balanced_route_prior
                            ),
                            route_trees=route_trees,
                            rng=segment_rng,
                        )
                    classifier_jobs.append((
                        classifier,
                        segment.multiplicity_probabilities,
                        getattr(segment, 'subclone_table', None),
                    ))

                work.detail(f'Fitting copy-number state {cn_state_label}, segments {batch_start + 1}'
                            f'–{batch_start + len(segment_batch)} of {len(state_segments)}')
                fit_route_classifiers(
                    classifier_jobs,
                    wgd_timing_distribution,
                )

                for segment, (classifier, _, segment_subclone_table) in zip(
                    segment_batch,
                    classifier_jobs,
                ):
                    work.detail(f'Writing segment {segment.segment_id}')
                    progress.detail(f'Writing segment {segment.segment_id}', command='gritic')
                    has_subclones = (
                        segment_subclone_table is not None
                        and len(segment_subclone_table.index) > 0
                    )
                    if (
                        getattr(classifier, 'timing_representation', None)
                        != UNIFORM_NO_GAIN_REPRESENTATION
                        or has_subclones
                    ):
                        retained_archive_segments.add(segment.segment_id)
                    inference_summary[segment.segment_id] = _write_segment_results(
                        segment,
                        classifier,
                        output_dir,
                        timing_dict_dir,
                        sample_id,
                        wgd_status,
                        wgd_info,
                        interval_config,
                        route_output,
                        timing_output,
                        precision_output,
                    )
                    work.advance()
                del classifier_jobs
                del classifier
    _remove_unused_segment_archives(timing_dict_dir, retained_archive_segments)
    return inference_summary


def _run_sample(
    sample,
    output_dir,
    timing_dict_dir,
    min_wgd_overlap,
    wgd_count,
    interval_config,
    subclone_fraction_prior,
    unordered_balanced_route_prior,
    major_cn_mode,
    rng,
):
    wgd_candidates_evaluated = False
    if wgd_count is not None:
        if major_cn_mode == 1 and wgd_count == 1:
            warnings.warn(
                'Sample was specified with WGD count 1 but major CN mode is '
                '1. Please check the WGD count of the sample'
            )
        if major_cn_mode == 2 and wgd_count == 0:
            warnings.warn(
                'Sample was specified with WGD count 0 but major CN mode is '
                '2. Please check the WGD count of the sample'
            )

        if wgd_count == 1:
            (
                wgd_posterior,
                non_overlapping_segment_ids,
                overlap_proportion,
                best_overlap_timing,
            ) = time_wgd_major_cn_2(
                sample,
                output_dir,
                timing_dict_dir,
                interval_config=interval_config,
                subclone_fraction_prior=subclone_fraction_prior,
                unordered_balanced_route_prior=unordered_balanced_route_prior,
                rng=rng,
            )
            wgd_candidates_evaluated = True
            wgd_status = True
        else:
            wgd_status = False
            wgd_posterior = None
            non_overlapping_segment_ids = []
            best_overlap_timing = np.nan
            overlap_proportion = np.nan
    elif major_cn_mode == 1:
        wgd_status = False
        wgd_posterior = None
        non_overlapping_segment_ids = []
        best_overlap_timing = np.nan
        overlap_proportion = np.nan
    else:
        (
            wgd_posterior,
            non_overlapping_segment_ids,
            overlap_proportion,
            best_overlap_timing,
        ) = time_wgd_major_cn_2(
            sample,
            output_dir,
            timing_dict_dir,
            min_wgd_overlap=min_wgd_overlap,
            interval_config=interval_config,
            subclone_fraction_prior=subclone_fraction_prior,
            unordered_balanced_route_prior=unordered_balanced_route_prior,
            rng=rng,
        )
        wgd_candidates_evaluated = True
        if overlap_proportion < min_wgd_overlap:
            warnings.warn(
                'The major CN mode is 2, but the overlap proportion is '
                f'less than {min_wgd_overlap}. There are a lot of copy '
                'number 2 segments, but they are not overlapping enough '
                'to be confident in a WGD call. The sample will be '
                'treated as a non-WGD sample. Proceed with caution in '
                'downstream analysis for this sample'
            )
            wgd_posterior = None
            non_overlapping_segment_ids = []
            wgd_status = False
        else:
            wgd_status = True

    if not wgd_candidates_evaluated:
        (output_dir / f'{sample.sample_id}_gain_timing_table_wgd_segments.tsv').unlink(
            missing_ok=True
        )

    wgd_info = get_wgd_info(
        wgd_posterior,
        interval=interval_config.sample_wgd,
    )
    wgd_timing_distribution = None
    if wgd_posterior is not None:
        wgd_timing_distribution = wgd_posterior.draws
        timingio.write_wgd_timing_draws(timing_dict_dir, wgd_timing_distribution)
    else:
        (timing_dict_dir / timingio.WGD_TIMING_DRAWS_FILE).unlink(missing_ok=True)
        _remove_unused_wgd_classes(timing_dict_dir, ())
    write_wgd_calling_info(
        wgd_info,
        overlap_proportion,
        best_overlap_timing,
        major_cn_mode,
        wgd_status,
        output_dir,
        sample.sample_id,
        interval=interval_config.sample_wgd,
    )
    timeable_complex_segments = get_timeable_segments(
        sample,
        wgd_status=wgd_status,
        excluded_segment_ids=non_overlapping_segment_ids,
    )

    route_table_path = output_dir/f'{sample.sample_id}_route_table.tsv'
    timing_table_path = output_dir/f'{sample.sample_id}_gain_timing_table.tsv'
    inference_summary = process_segments(
        timeable_complex_segments,
        wgd_timing_distribution,
        output_dir,
        timing_dict_dir,
        sample.sample_id,
        wgd_status,
        wgd_info=wgd_info,
        interval_config=interval_config,
        subclone_fraction_prior=subclone_fraction_prior,
        unordered_balanced_route_prior=unordered_balanced_route_prior,
        rng=rng,
    )

    if os.path.exists(route_table_path):
        work = progress.phase(f'Summarizing posterior timing for {sample.sample_id}', total=2, unit='tables', command='gritic')
        for apply_penalty in (False, True):
            sample_posterior_table_summary = posteriortablegen.summarize_posterior_archives(
                route_table_path,
                timing_table_path,
                output_dir,
                sample.sample_id,
                apply_penalty=apply_penalty,
                rng=rng,
                interval=interval_config.posterior_summary,
            )
            posterior_table_summary_path = (
                output_dir
                / f'{sample.sample_id}_posterior_timing_table_summary_'
                f'penalty_{apply_penalty}.tsv'
            )
            _write_tsv(
                sample_posterior_table_summary,
                posterior_table_summary_path,
            )
            work.advance()
    return inference_summary, (wgd_posterior.diagnostics if wgd_posterior is not None else None)


def _require_output_file(path):
    info = path.stat()
    if not stat.S_ISREG(info.st_mode) or info.st_size == 0:
        raise OSError(f'Expected a nonempty GRITIC output file: {path}')


def _check_timing_products(directory, route_table, has_subclones, wgd_status, wgd_candidate_table):
    """Check the files promised by the fitted segments and the WGD call."""
    if not directory.is_dir():
        raise NotADirectoryError(f'Missing GRITIC timing archive directory: {directory}')

    segments = route_table[['Segment_ID', TIMING_REPRESENTATION_COLUMN]].drop_duplicates()
    for segment, representation in segments.itertuples(index=False, name=None):
        if representation == UNIFORM_NO_GAIN_REPRESENTATION and not has_subclones:
            continue
        for path in timingio.get_timing_archive_paths(directory, segment):
            _require_output_file(path)

    if wgd_status:
        _require_output_file(directory / timingio.WGD_TIMING_DRAWS_FILE)
        columns = ['Minor_CN', 'Intersecting']
        candidates = dataloader.read_tsv(wgd_candidate_table, text_columns=(), columns=columns, usecols=columns)
        minor_classes = candidates.loc[candidates['Intersecting'].eq(True), 'Minor_CN'].unique()
        if not len(minor_classes):
            raise ValueError(f'{wgd_candidate_table}: positive WGD call has no intersecting segments')
        for minor in minor_classes:
            for path in timingio.get_timing_archive_paths(directory, f'WGD_minor_cn_{minor}'):
                _require_output_file(path)


def process_sample(
    sample,
    sample_dir,
    min_wgd_overlap=0.6,
    wgd_count=None,
    interval_config=DEFAULT_TIMING_INTERVALS,
    subclone_fraction_prior=DEFAULT_SUBCLONE_FRACTION_PRIOR,
    unordered_balanced_route_prior=DEFAULT_UNORDERED_BALANCED_ROUTE_PRIOR,
    random_seed=None,
    overwrite=False,
    *,
    input_paths=None,
    write_diagnostics=True,
):
    """Time one sample; the optional run report is written by default."""
    write_diagnostics = validation.validate_boolean(write_diagnostics, 'write_diagnostics')
    diagnostics = RunDiagnostics(scope='gritic.process_sample') if write_diagnostics else None
    if not isinstance(interval_config, TimingIntervalConfig):
        raise TypeError('interval_config must be a TimingIntervalConfig')
    subclone_fraction_prior = validate_subclone_fraction_prior(
        subclone_fraction_prior
    )
    unordered_balanced_route_prior = validation.validate_boolean(
        unordered_balanced_route_prior, 'unordered_balanced_route_prior',
    )
    wgd_count = validation.validate_integer(
        wgd_count, 'wgd_count', maximum=1, allow_none=True,
    )
    min_wgd_overlap = validation.validate_proportion(
        min_wgd_overlap, 'min_wgd_overlap',
    )
    random_seed = validation.validate_integer(
        random_seed, 'random_seed', maximum=2**64 - 1, allow_none=True,
    )
    input_paths = {
        name: tableio.input_path_label(path)
        for name, path in (input_paths or {}).items()
        if path is not None
    }
    validation.validate_sample_id(sample.sample_id)
    major_cn_mode = get_major_cn_mode(sample)
    if major_cn_mode not in (1, 2):
        raise IneligibleSampleError(
            'unsupported_major_copy_number_mode',
            f"Major CN mode is {major_cn_mode} for sample {sample.sample_id}; "
            "GRITIC currently supports only modal major copy numbers 1 and 2"
        )

    output_dir = pathlib.Path(sample_dir)
    timing_dict_dir = output_dir / f'{sample.sample_id}_timing_dicts'
    diagnostics_path = output_dir / f'{sample.sample_id}_gritic_diagnostics.json'
    outputtools.check_output_paths(
        directories=(output_dir, timing_dict_dir),
        files=(diagnostics_path,),
        overwrite=overwrite,
    )
    output_dir.mkdir(parents=True, exist_ok=overwrite)

    if random_seed is None:
        random_seed = secrets.randbits(64)
    rng = np.random.default_rng(random_seed)


    timing_dict_dir.mkdir(exist_ok=overwrite)
    # This entry point replaces scientific files incrementally. Invalidate an
    # earlier completion report before any of those files can be replaced.
    diagnostics_path.unlink(missing_ok=True)

    progress.phase(f'Writing grouped input tables for {sample.sample_id}', command='gritic')
    (
        sample_mutation_table,
        sample_count_group_table,
        sample_phase_group_table,
        sample_likelihood_context_table,
        sample_segment_context_table,
        sample_count_group_likelihood_table,
        sample_segment_group_table,
    ) = _prepare_group_output_tables(
        sample,
        sample.get_mutation_table(),
    )
    sample_mutation_table_path = (
        output_dir / f'{sample.sample_id}_mutation_table.tsv'
    )
    _write_tsv(sample_mutation_table, sample_mutation_table_path)

    sample_count_group_table_path = (
        output_dir / f'{sample.sample_id}_count_group_table.tsv'
    )
    _write_tsv(sample_count_group_table, sample_count_group_table_path)

    sample_phase_group_table_path = (
        output_dir / f'{sample.sample_id}_phase_group_table.tsv'
    )
    _write_tsv(sample_phase_group_table, sample_phase_group_table_path)

    sample_likelihood_context_table_path = (
        output_dir / f'{sample.sample_id}_likelihood_context_table.tsv'
    )
    _write_tsv(
        sample_likelihood_context_table,
        sample_likelihood_context_table_path,
    )

    sample_segment_context_table_path = (
        output_dir / f'{sample.sample_id}_segment_context_table.tsv'
    )
    _write_tsv(
        sample_segment_context_table,
        sample_segment_context_table_path,
    )

    sample_count_group_likelihood_table_path = (
        output_dir / f'{sample.sample_id}_count_group_likelihood_table.tsv'
    )
    _write_tsv(
        sample_count_group_likelihood_table,
        sample_count_group_likelihood_table_path,
    )

    sample_segment_group_table_path = (
        output_dir / f'{sample.sample_id}_segment_group_table.tsv'
    )
    _write_tsv(
        sample_segment_group_table,
        sample_segment_group_table_path,
    )

    sample_subclone_table = sample.get_subclone_table()
    sample_subclone_table_path = output_dir/f"{sample.sample_id}_subclone_table.tsv"
    if sample_subclone_table is None:
        sample_subclone_table = pd.DataFrame(
            columns=dataloader.SUBCLONE_OUTPUT_COLUMNS,
        )
    _write_tsv(sample_subclone_table, sample_subclone_table_path)

    with route_smc_numba.thread_pool():
        inference_summary, wgd_diagnostics = _run_sample(
            sample,
            output_dir,
            timing_dict_dir,
            min_wgd_overlap,
            wgd_count,
            interval_config,
            subclone_fraction_prior,
            unordered_balanced_route_prior,
            major_cn_mode,
            rng=rng,
        )
    progress.phase(f'Finalizing timing outputs for {sample.sample_id}', command='gritic')
    route_table_path = output_dir / f'{sample.sample_id}_route_table.tsv'
    calling_info_path = output_dir / f'{sample.sample_id}_wgd_calling_info.json'
    wgd_candidate_table = output_dir / f'{sample.sample_id}_gain_timing_table_wgd_segments.tsv'
    outputs = [
        sample_mutation_table_path,
        sample_count_group_table_path,
        sample_phase_group_table_path,
        sample_likelihood_context_table_path,
        sample_segment_context_table_path,
        sample_count_group_likelihood_table_path,
        sample_segment_group_table_path,
        sample_subclone_table_path,
        route_table_path,
        output_dir / f'{sample.sample_id}_gain_timing_table.tsv',
        output_dir / f'{sample.sample_id}{precisionio.GRITIC_PRECISION_SUFFIX}',
        calling_info_path,
        *(output_dir / f'{sample.sample_id}_posterior_timing_table_summary_'
          f'penalty_{penalty}.tsv' for penalty in (False, True)),
    ]
    if wgd_count == 1 or (wgd_count is None and major_cn_mode == 2):
        outputs.append(wgd_candidate_table)
    for path in outputs:
        _require_output_file(path)
    route_table = dataloader.read_tsv(
        route_table_path, text_columns=('Segment_ID',), columns=ROUTE_TABLE_COLUMNS,
        usecols=['Segment_ID', TIMING_REPRESENTATION_COLUMN, 'Density'],
    )
    calling_info = timingio.load_wgd_calling_info(calling_info_path)
    _check_timing_products(timing_dict_dir, route_table, not sample_subclone_table.empty,
                           calling_info['WGD_Status'], wgd_candidate_table)
    if not write_diagnostics:
        return

    density = pd.to_numeric(route_table['Density'], errors='coerce')
    defined_density = density.dropna()
    preprocessing_names = (
        'purity', 'sex', 'autosome_count', 'merge_cn', 'max_merge_gap',
        'apply_reads_correction', 'drop_unmatched_snvs',
        'drop_unmatched_chromosomes', 'drop_unrecognized_phasing',
        'min_mutation_count', 'min_mutation_alt_count',
        'min_mutation_coverage', 'min_nrpcc', 'coverage_vaf_quantile',
        'min_subclone_ccf', 'max_subclone_ccf', 'min_subclone_fraction',
        'clip_subclone_ccf',
    )
    report = diagnostics.report(
        'gritic',
        sample_id=sample.sample_id,
        inputs={
            'representation': 'prepared_sample',
            'paths': input_paths,
        },
        settings={
            'random_seed': random_seed,
            'wgd_count': wgd_count,
            'min_wgd_overlap': min_wgd_overlap,
            'intervals': interval_config,
            'subclone_fraction_prior': subclone_fraction_prior,
            'unordered_balanced_route_prior': unordered_balanced_route_prior,
            'sample_preprocessing': {
                name: getattr(sample, name)
                for name in preprocessing_names if hasattr(sample, name)
            },
            'overwrite': overwrite,
        },
        outputs=[str(path.resolve()) for path in outputs]
        + [str(timing_dict_dir.resolve()), str(diagnostics_path.resolve())],
        analysis={
            'nrpcc': getattr(sample, 'nrpcc', None),
            'processed_mutations': len(sample_mutation_table),
            'processed_segments': sample_mutation_table['Segment_ID'].nunique(),
            'count_groups': len(sample_count_group_table),
            'phase_groups': len(sample_phase_group_table),
            'likelihood_contexts': len(sample_likelihood_context_table),
            'subclones': len(sample_subclone_table),
            'major_cn_mode': major_cn_mode,
            'timed_segments': route_table['Segment_ID'].nunique(),
            'routes': len(route_table),
            'route_inference': inference_summary,
            'wgd_inference': wgd_diagnostics,
            'route_sampling_density': {
                'minimum': None if defined_density.empty else defined_density.min(),
                'median': None if defined_density.empty else defined_density.median(),
                'undefined': int(density.isna().sum()),
            },
            'wgd': calling_info,
        },
    )
    publish_diagnostics(diagnostics_path, report)
