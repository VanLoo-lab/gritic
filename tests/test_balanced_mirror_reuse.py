import json
import tempfile
import unittest
from types import SimpleNamespace
from unittest import mock

import numpy as np
import pandas as pd

from gritic import gritictimer, timingio
from tests.smc_stores import favouring


def constant_likelihood(major_cn, minor_cn, count):
    """A real grouped-read likelihood that is constant at ``-count * log(major_cn)``."""
    return favouring(0, 0., major_cn, minor_cn, count=count)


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

    def test_grouped_gained_routes_use_each_segments_likelihood(self):
        # The same one-gain geometry supports two independently normalized
        # segment fits. A constant log likelihood gives its exact evidence.
        first = gritictimer.RouteClassifier(2, 1, False, 'No_WGD', rng=np.random.default_rng(70))
        second = gritictimer.RouteClassifier(2, 1, False, 'No_WGD', rng=np.random.default_rng(71))
        gritictimer.fit_route_classifiers([
            (first, constant_likelihood(2, 1, 2), None),
            (second, constant_likelihood(2, 1, 8), None),
        ], None)

        for clf, expected in ((first, -2 * np.log(2)), (second, -8 * np.log(2))):
            self.assertAlmostEqual(sum(clf.route_probabilities.values()), 1.)
            for route in clf.routes.values():
                self.assertAlmostEqual(route.log_evidence, expected, places=10)
                self.assertEqual(route.inference_method, 'Waste_Free_SMC')
                self.assertEqual(route.node_timing.shape[1], gritictimer.ROUTE_CONDITIONAL_SAMPLE_COUNT)

    def test_fixed_wgd_segments_use_exact_individual_evidence(self):
        classifiers = [gritictimer.RouteClassifier(2, 1, True, 'Only_WGD',
                       rng=np.random.default_rng(seed)) for seed in (80, 81)]
        route, = classifiers[0].routes.values()
        self.assertFalse(route.route_tree.timeable_nodes)
        gritictimer.fit_route_classifiers([
            (classifiers[0], constant_likelihood(2, 1, 3), None),
            (classifiers[1], constant_likelihood(2, 1, 9), None),
        ], np.array([.4]))
        for clf, offset in zip(classifiers, (-3 * np.log(2), -9 * np.log(2))):
            fitted, = clf.routes.values()
            self.assertEqual(fitted.inference_method, 'Fixed_No_Gain')
            self.assertAlmostEqual(fitted.log_evidence, offset)
            np.testing.assert_array_equal(fitted.wgd_timing_store, .4)

    def test_run_sampling_keeps_scalar_evidence_and_joint_archive(self):
        classifier = gritictimer.RouteClassifier(2, 1, False, 'No_WGD', rng=np.random.default_rng(481))
        route, = classifier.routes.values()
        route.run_sampling(constant_likelihood(2, 1, 4), None, None)
        self.assertAlmostEqual(route.log_evidence, -4 * np.log(2), places=10)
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

        with mock.patch.object(gritictimer.route_inference, 'solve_routes',
                               side_effect=AssertionError('fitted mirror was sampled again')):
            target.run_sampling(mult_probabilities, subclone_table, None, mirror_route=source)
            source.run_sampling(mult_probabilities, subclone_table, None, mirror_route=target)

        self.assertIsNone(source.unphased_mirror_source)
        self.assertIs(target.unphased_mirror_source, source)
        self.assertEqual(target.log_evidence, source.log_evidence)
        self.assertFalse(hasattr(target, 'll_store'))
        self.assertIs(target.n_events_store, source.n_events_store)
        self.assertIs(target.wgd_timing_store, source.wgd_timing_store)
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
            self.assertTrue(np.shares_memory(target.get_node_timing(target_node), source.get_node_timing(source_node)))
            np.testing.assert_array_equal(
                target.node_timing[target_positions[target_node]],
                source.node_timing[source_positions[source_node]],
            )

    def test_unphased_mirrors_have_equal_posteriors_and_archived_samples(self):
        classifier, source, target = self.get_classifier_and_mirror_pair()

        classifier.routes = {r.route_id:r for r in (source, target)}
        with mock.patch.object(gritictimer.route_inference, 'solve_routes',
                               wraps=gritictimer.route_inference.solve_routes) as solve:
            classifier.fit_routes(constant_likelihood(4, 4, 2), None, None)
        solve.assert_called_once()
        self.assertEqual(set(solve.call_args.args[0]), {min(source.route_id, target.route_id)})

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
        fitted, mirrored = sorted((source, target), key=lambda route: route.route_id)
        self.assertEqual(fitted.inference_method, 'Waste_Free_SMC')
        self.assertEqual(mirrored.inference_method, 'Unphased_Mirror')
        timing_table = classifier.get_timing_table()
        gain_se = timing_table.set_index(['Route', 'Node']).Interval_SE
        self.assertEqual(set(timing_table.Inference_Route), {fitted.short_id})
        self.assertEqual(set(fitted.gain_interval_se), set(fitted.route_tree.timeable_nodes))
        self.assertTrue(np.isfinite(gain_se).all())
        for node in mirrored.route_tree.timeable_nodes:
            source_node = mirrored.mirror_source_nodes[node]
            self.assertEqual(gain_se[mirrored.short_id, node], gain_se[fitted.short_id, source_node])
            self.assertEqual(gain_se[fitted.short_id, source_node], fitted.gain_interval_se[source_node])
        table = classifier.get_route_table().set_index('Route')
        self.assertEqual(table.Inference_Route.to_dict(), {
            fitted.short_id: fitted.short_id, mirrored.short_id: fitted.short_id})
        with tempfile.TemporaryDirectory() as directory:
            archive_path, manifest_path = timingio.write_timing_archive(
                timing_dict,
                directory,
                'balanced-segment',
            )
            archived = timingio.load_timing_archive(
                archive_path,
                manifest_path,
                expected_inference_routes=table.Inference_Route.to_dict(),
            )
            with self.assertRaisesRegex(ValueError, 'Inference_Route'):
                timingio.load_timing_archive(archive_path, expected_inference_routes={
                    fitted.short_id: fitted.short_id, mirrored.short_id: mirrored.short_id})
            manifest = json.loads(manifest_path.read_text())
            entries = {entry['key']['value']: entry['value']
                       for entry in manifest['hierarchy']['entries']}
            mirror_entry = entries[mirrored.short_id]
            self.assertEqual(mirror_entry['type'], 'unphased_mirror')
            self.assertEqual(mirror_entry['source_route'], fitted.short_id)
            fields = {entry['key']['value'] for entry in mirror_entry['fields']['entries']}
            self.assertTrue({'Timing', 'Timing_Rank', 'WGD_Timing', 'WGD_Rank', 'Mult'}.isdisjoint(fields))
            self.assertEqual(manifest['table_count'], len(timingio.ROUTE_PARTICLE_ARCHIVE_FIELDS) + len(fields))
            mirror_entry['source_route'] = mirrored.short_id
            manifest_path.write_text(json.dumps(manifest))
            with self.assertRaisesRegex(ValueError, 'fitted source route'):
                timingio.load_timing_archive(archive_path)
            mirror_entry['source_route'] = fitted.short_id
            mirror_entry['source_timing_nodes'][0] = -999
            manifest_path.write_text(json.dumps(manifest))
            with self.assertRaisesRegex(ValueError, 'node mapping'):
                timingio.load_timing_archive(archive_path)
            timing_dict[mirrored.short_id].fields['Interval_Multiplicity'][0] += 1
            timingio.write_timing_archive(timing_dict, directory, 'balanced-segment')
            with self.assertRaisesRegex(ValueError, 'interval topology'):
                timingio.load_timing_archive(archive_path)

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
        np.testing.assert_array_equal(target_archive['WGD_Rank'], source_archive['WGD_Rank'])
        node_map = gritictimer._get_mirror_node_map(
            source.route_tree.main_tree,
            target.route_tree.main_tree,
        )
        for field in ('Timing', 'Timing_Rank'):
            source_columns = dict(zip(source_archive['Timing_Node_ID'], source_archive[field].T, strict=True))
            target_columns = dict(zip(target_archive['Timing_Node_ID'], target_archive[field].T, strict=True))
            for source_node in source.route_tree.timeable_nodes:
                np.testing.assert_array_equal(target_columns[node_map[source_node]], source_columns[source_node])

    def test_repeated_fit_replaces_scalar_evidence_and_stale_probabilities(self):
        classifier, source, target = self.get_classifier_and_mirror_pair()
        classifier.routes = {r.route_id:r for r in (source, target)}
        classifier.fit_routes(constant_likelihood(4, 4, 2), None, None)
        self.assertAlmostEqual(source.log_evidence, -2 * np.log(4))
        classifier.route_probabilities['stale-route'] = 1.0

        classifier.fit_routes(constant_likelihood(4, 4, 8), None, None)
        self.assertNotIn('stale-route', classifier.route_probabilities)
        self.assertAlmostEqual(source.log_evidence, -8 * np.log(4))
        self.assertEqual(target.log_evidence, source.log_evidence)

    def test_phased_mirrors_use_oriented_multiplicities_and_aligned_clone_shares(self):
        classifier, first, second = self.get_classifier_and_mirror_pair()
        classifier.routes = {r.route_id:r for r in (first, second)}
        classifier.subclone_fraction_prior = 'supplied'
        table = pd.DataFrame({'Subclone_Fraction': [0.2]})

        # A balanced 4-copy tree has no multiplicity-3 branch on the major allele;
        # a comb does.
        classifier.fit_routes(favouring(2, 4., 4, 4, 1, major_allele=True), table, None)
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
        self.assertAlmostEqual(uninformative, -np.log(9), places=9)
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
