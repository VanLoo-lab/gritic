import tempfile
import unittest
from types import SimpleNamespace
from unittest import mock

import numpy as np
import pandas as pd

from gritic import gritictimer, timingio


class TimingLikelihood:
    """One likelihood per candidate; optional data distinguish the major allele."""

    def __init__(self, offset, phased=False):
        self.offset = offset
        self.use_major = phased
        self.use_minor = False

    def evaluate_likelihood_array(self, states):
        if self.use_major:
            # A balanced 4-copy tree has no multiplicity-3 branch; a comb does.
            return self.offset + np.log1p(4 * states[:, 4 + 2])
        return np.full(len(states), self.offset)


class BalancedMirrorReuseTest(unittest.TestCase):
    def get_classifier_and_mirror_pair(self):
        classifier = gritictimer.RouteClassifier(
            4,
            4,
            False,
            'No_WGD',
            rng=np.random.default_rng(5831),
        )
        source = next(
            route
            for route in classifier.routes.values()
            if route.mirror_route_id != route.route_id
        )
        target = classifier.routes[source.mirror_route_id]
        self.assertEqual(target.mirror_route_id, source.route_id)
        return classifier, source, target

    def get_mirror_pair(self):
        _, source, target = self.get_classifier_and_mirror_pair()
        return source, target

    @staticmethod
    def proposal_geometry(route, offset=0.0):
        n_proposals = 3
        n_nodes = len(route.route_tree.non_phased_node_order)
        mult_blocks = []
        column_offset = 0
        for block_size in (
            route.major_cn,
            route.major_cn,
            route.minor_cn,
        ):
            block = (
                np.arange(
                    n_proposals * block_size,
                    dtype=float,
                ).reshape(n_proposals, block_size)
                + 1.0
                + offset
                + column_offset
            )
            block /= np.sum(block, axis=1, keepdims=True)
            mult_blocks.append(block)
            column_offset += block_size
        mult_store = np.concatenate(mult_blocks, axis=1)
        timing_store = (
            np.arange(n_nodes * n_proposals, dtype=float).reshape(
                n_nodes,
                n_proposals,
            )
            + 1000.0
            + offset
        )
        return gritictimer.ProposalGeometry(
            mult_store=mult_store,
            timing_store=timing_store,
            wgd_timing_store=np.full(n_proposals, np.nan),
            density=np.array([0.91, 0.82]) + offset,
        )

    @staticmethod
    def expected_mirror_mult(source_mult, copy_number):
        expected = source_mult.copy()
        expected[:, copy_number:2 * copy_number] = source_mult[
            :, 2 * copy_number:3 * copy_number
        ]
        expected[:, 2 * copy_number:3 * copy_number] = source_mult[
            :, copy_number:2 * copy_number
        ]
        return expected

    def populate_fitted_route(self, route, n_subclones=1):
        n_weighted = 4
        n_nodes = len(route.route_tree.non_phased_node_order)
        n_mult_columns = 3 * route.major_cn + n_subclones
        route.log_evidence = -3.5
        route.node_timing = np.arange(
            n_nodes * n_weighted,
            dtype=float,
        ).reshape(n_nodes, n_weighted)
        route.wgd_timing_store = np.full(n_weighted, np.nan)
        route.mult_store = np.arange(
            n_weighted * n_mult_columns,
            dtype=float,
        ).reshape(n_weighted, n_mult_columns)
        route.n_events_store = {
            'N_Events': np.array([2, 2, 2]),
            'Pre_WGD_Losses': np.array([np.nan, np.nan, np.nan]),
            'Post_WGD_Losses': np.array([np.nan, np.nan, np.nan]),
        }
        route.density = 0.93
        route.density_high = 0.81

    def test_mirror_geometry_is_transformed_in_memory(self):
        source, target = self.get_mirror_pair()
        source_geometry = self.proposal_geometry(source)

        observed = target.transform_mirror_geometry(
            source,
            source_geometry,
        )

        np.testing.assert_array_equal(
            observed.mult_store,
            self.expected_mirror_mult(
                source_geometry.mult_store,
                source.major_cn,
            ),
        )
        node_map = gritictimer._get_mirror_node_map(
            source.route_tree.main_tree,
            target.route_tree.main_tree,
        )
        source_positions = {
            node: position
            for position, node in enumerate(
                source.route_tree.non_phased_node_order
            )
        }
        target_positions = {
            node: position
            for position, node in enumerate(
                target.route_tree.non_phased_node_order
            )
        }
        for source_node, target_node in node_map.items():
            np.testing.assert_array_equal(
                observed.timing_store[target_positions[target_node]],
                source_geometry.timing_store[
                    source_positions[source_node]
                ],
            )
        np.testing.assert_array_equal(
            observed.wgd_timing_store,
            source_geometry.wgd_timing_store,
        )
        np.testing.assert_array_equal(
            observed.density,
            source_geometry.density,
        )
        self.assertFalse(
            np.shares_memory(
                observed.mult_store,
                source_geometry.mult_store,
            )
        )

    def test_grouped_gained_routes_use_each_segments_likelihood(self):
        # The same one-gain geometry supports two independently normalized
        # segment fits. A constant log likelihood gives its exact evidence.
        first = gritictimer.RouteClassifier(2, 1, False, 'No_WGD', rng=np.random.default_rng(70))
        second = gritictimer.RouteClassifier(2, 1, False, 'No_WGD', rng=np.random.default_rng(71))
        gritictimer.fit_route_classifiers([
            (first, TimingLikelihood(-2.), None),
            (second, TimingLikelihood(-8.), None),
        ], None)

        for clf, expected in ((first, -2.), (second, -8.)):
            self.assertAlmostEqual(sum(clf.route_probabilities.values()), 1.)
            for route in clf.routes.values():
                self.assertAlmostEqual(route.log_evidence, expected, places=10)
                self.assertEqual(route.inference_method, 'Quadrature')
                self.assertEqual(route.node_timing.shape[1], gritictimer.ROUTE_CONDITIONAL_SAMPLE_COUNT)

    def test_zero_gain_wgd_segments_share_geometry_but_score_separately(self):
        classifiers = [gritictimer.RouteClassifier(2, 1, True, 'Only_WGD',
                       rng=np.random.default_rng(seed)) for seed in (80, 81)]
        route, = classifiers[0].routes.values()
        self.assertFalse(route.route_tree.timeable_nodes)
        with mock.patch.object(route, 'run_geometry_sampling',
                               wraps=route.run_geometry_sampling) as sample:
            gritictimer.fit_route_classifiers([
                (classifiers[0], TimingLikelihood(-3.), None),
                (classifiers[1], TimingLikelihood(-9.), None),
            ], np.array([.4]))
        sample.assert_called_once()
        for clf, offset in zip(classifiers, (-3., -9.)):
            fitted, = clf.routes.values()
            self.assertEqual(fitted.inference_method, 'Importance_Sampling')
            self.assertAlmostEqual(fitted.log_evidence, offset)
            np.testing.assert_array_equal(fitted.wgd_timing_store, .4)

    def test_run_sampling_keeps_scalar_evidence_and_joint_archive(self):
        classifier = gritictimer.RouteClassifier(2, 1, False, 'No_WGD', rng=np.random.default_rng(481))
        route, = classifier.routes.values()
        route.run_sampling(TimingLikelihood(-4.), None, None)
        self.assertAlmostEqual(route.log_evidence, -4., places=10)
        self.assertFalse(hasattr(route, 'll_store'))
        self.assertEqual(len(route.wgd_timing_store), gritictimer.ROUTE_CONDITIONAL_SAMPLE_COUNT)
        self.assertTrue(np.isnan(route.wgd_timing_store).all())
        times = route.get_node_timing(route.route_tree.timeable_nodes[0])
        # Under a constant likelihood this gain has a U(0,1) posterior.
        np.testing.assert_allclose(np.quantile(times, [.025, .5, .975]), [.025, .5, .975], atol=.02)
        mult_two = route.mult_store[:, 1]
        # Exposure at multiplicity 2 is t, total unphased exposure is 3-t.
        np.testing.assert_allclose(mult_two, times / (3. - times), atol=1e-12)

    def test_unphased_fitted_mirror_reuses_scalar_and_swaps_outputs(self):
        source, target = self.get_mirror_pair()
        n_subclones = 1
        self.populate_fitted_route(source, n_subclones=n_subclones)
        mult_probabilities = SimpleNamespace(
            use_major=False,
            use_minor=False,
        )
        subclone_table = SimpleNamespace(index=range(n_subclones))

        with mock.patch.object(
            target,
            'run_geometry_sampling',
            side_effect=AssertionError(
                'fitted unphased mirror should not sample geometry'
            ),
        ):
            target.run_sampling(
                mult_probabilities,
                subclone_table,
                None,
                mirror_route=source,
            )

        self.assertEqual(target.log_evidence, source.log_evidence)
        self.assertFalse(hasattr(target, 'll_store'))
        np.testing.assert_array_equal(
            target.mult_store,
            self.expected_mirror_mult(source.mult_store, source.major_cn),
        )
        np.testing.assert_array_equal(
            target.wgd_timing_store,
            source.wgd_timing_store,
        )

        node_map = gritictimer._get_mirror_node_map(
            source.route_tree.main_tree,
            target.route_tree.main_tree,
        )
        source_positions = {
            node: position
            for position, node in enumerate(
                source.route_tree.non_phased_node_order
            )
        }
        target_positions = {
            node: position
            for position, node in enumerate(
                target.route_tree.non_phased_node_order
            )
        }
        for source_node, target_node in node_map.items():
            np.testing.assert_array_equal(
                target.node_timing[target_positions[target_node]],
                source.node_timing[source_positions[source_node]],
            )

    def test_unphased_mirrors_have_equal_posteriors_and_archived_samples(self):
        classifier, source, target = self.get_classifier_and_mirror_pair()

        classifier.routes = {r.route_id:r for r in (source, target)}
        classifier.fit_routes(TimingLikelihood(-2.), None, None)

        self.assertEqual(
            classifier.route_probabilities[source.route_id],
            classifier.route_probabilities[target.route_id],
        )
        self.assertEqual(target.log_evidence, source.log_evidence)
        self.assertFalse(hasattr(source, 'll_store'))

        timing_dict = classifier.get_timing_dict({
            route.short_id: classifier.route_probabilities[route.route_id]
            for route in classifier.routes.values()
        })
        with tempfile.TemporaryDirectory() as directory:
            archive_path, manifest_path = timingio.write_timing_archive(
                timing_dict,
                directory,
                'balanced-segment',
            )
            archived = timingio.load_timing_archive(
                archive_path,
                manifest_path,
            )

        source_archive = archived[source.short_id]
        target_archive = archived[target.short_id]
        self.assertEqual(
            set(source_archive),
            timingio.ROUTE_PARTICLE_ARCHIVE_FIELDS,
        )
        self.assertEqual(
            set(target_archive),
            timingio.ROUTE_PARTICLE_ARCHIVE_FIELDS,
        )
        np.testing.assert_array_equal(
            target_archive['Mult'],
            self.expected_mirror_mult(
                source_archive['Mult'],
                source.major_cn,
            ),
        )
        np.testing.assert_array_equal(
            target_archive['WGD_Timing'],
            source_archive['WGD_Timing'],
        )
        node_map = gritictimer._get_mirror_node_map(
            source.route_tree.main_tree,
            target.route_tree.main_tree,
        )
        source_columns = dict(zip(
            source_archive['Timing_Node_ID'].tolist(),
            source_archive['Timing'].T,
        ))
        target_columns = dict(zip(
            target_archive['Timing_Node_ID'].tolist(),
            target_archive['Timing'].T,
        ))
        for source_node in source.route_tree.timeable_nodes:
            np.testing.assert_array_equal(
                target_columns[node_map[source_node]],
                source_columns[source_node],
            )

    def test_repeated_fit_replaces_scalar_evidence_and_stale_probabilities(self):
        classifier, source, target = self.get_classifier_and_mirror_pair()
        classifier.routes = {r.route_id:r for r in (source, target)}
        classifier.fit_routes(TimingLikelihood(-2.), None, None)
        self.assertAlmostEqual(source.log_evidence, -2.)
        classifier.route_probabilities['stale-route'] = 1.0

        classifier.fit_routes(TimingLikelihood(-8.), None, None)
        self.assertNotIn('stale-route', classifier.route_probabilities)
        self.assertAlmostEqual(source.log_evidence, -8.)
        self.assertEqual(target.log_evidence, source.log_evidence)

    def test_phased_mirrors_use_oriented_multiplicities_and_aligned_clone_shares(self):
        classifier, first, second = self.get_classifier_and_mirror_pair()
        classifier.routes = {r.route_id:r for r in (first, second)}
        classifier.subclone_fraction_prior = 'supplied'
        table = pd.DataFrame({'Subclone_Fraction': [0.2]})

        classifier.fit_routes(TimingLikelihood(-2., phased=True), table, None)
        evidences = []
        for route in (first, second):
            self.assertIsNone(route.unphased_mirror_source)
            self.assertEqual(route.inference_method, 'Waste_Free_SMC')
            states = route.mult_store
            clone_share = states[:, -1]
            self.assertTrue(np.all((clone_share > 0) & (clone_share < 1)))
            for start in (0, 4, 8):
                np.testing.assert_allclose(states[:, start:start+4].sum(axis=1), 1-clone_share)
            major_three = states[:, 4+2]
            evidences.append((major_three.max(), route.log_evidence))
        (absent, uninformative), (present, informative) = sorted(evidences)
        self.assertAlmostEqual(absent, 0.)
        self.assertGreater(present, .05)
        self.assertAlmostEqual(uninformative, -2., places=9)
        self.assertGreater(informative, uninformative + .01)

    def test_wgd_decorated_mirror_node_map_preserves_wgd_structure(self):
        classifier = gritictimer.RouteClassifier(
            3,
            3,
            True,
            'Default',
        )
        source = next(
            route
            for route in classifier.routes.values()
            if (
                route.mirror_route_id != route.route_id
                and route.route_tree.wgd_nodes
            )
        )
        target = classifier.routes[source.mirror_route_id]
        node_map = gritictimer._get_mirror_node_map(
            source.route_tree.main_tree,
            target.route_tree.main_tree,
        )

        source_tree = source.route_tree.main_tree
        target_tree = target.route_tree.main_tree
        for source_node, target_node in node_map.items():
            self.assertEqual(
                source_tree.nodes[source_node]['WGD_Symbol'],
                target_tree.nodes[target_node]['WGD_Symbol'],
            )
            self.assertEqual(
                gritictimer._MIRROR_ALLELE[
                    source_tree.nodes[source_node][
                        gritictimer.treetools.ALLELE_ATTRIBUTE
                    ]
                ],
                target_tree.nodes[target_node][
                    gritictimer.treetools.ALLELE_ATTRIBUTE
                ],
            )


if __name__ == '__main__':
    unittest.main()
