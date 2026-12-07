import unittest
from unittest import mock

import numpy as np
import pandas as pd

from gritic import gritictimer
from gritic.sampletools import MultProbabilityStore
from gritic.tableschemas import (
    TIMING_REPRESENTATION_COLUMN,
    UNIFORM_NO_GAIN_REPRESENTATION,
)


def make_multiplicity_probabilities(*, minor_cn, n_subclones):
    """Return a small valid state-likelihood store for a 1+N segment."""
    probabilities = np.array([[0.25, 0.75]])
    if n_subclones == 0:
        probabilities = np.ones((1, 1))

    arrays = {
        'Non_Phased': probabilities,
        'Major': None,
        'Minor': None,
        'All': probabilities,
    }
    corrections = {
        'Non_Phased': np.ones(probabilities.shape[1]),
        'Major': None,
        'Minor': None,
        'All': np.ones(probabilities.shape[1]),
    }
    weights = {
        'Non_Phased': np.ones(probabilities.shape[0], dtype=np.int64),
        'Major': None,
        'Minor': None,
        'All': np.ones(probabilities.shape[0], dtype=np.int64),
    }
    return MultProbabilityStore(
        arrays,
        corrections,
        weights,
        major_cn=1,
        minor_cn=minor_cn,
        n_subclones=n_subclones,
    )


class UniformNoGainPredicateTest(unittest.TestCase):
    def test_one_copy_states_are_eligible_with_or_without_a_wgd_call(self):
        for wgd_status in (False, True):
            for minor_cn in (0, 1):
                with self.subTest(
                    wgd_status=wgd_status,
                    minor_cn=minor_cn,
                ):
                    classifier = gritictimer.RouteClassifier(
                        1,
                        minor_cn,
                        wgd_status,
                        'Default',
                    )
                    self.assertTrue(classifier.routes)
                    self.assertTrue(all(
                        gritictimer.is_uniform_no_gain_route_tree(
                            route.route_tree
                        )
                        for route in classifier.routes.values()
                    ))

    def test_wgd_node_is_not_mistaken_for_uniform_no_gain_geometry(self):
        classifier = gritictimer.RouteClassifier(
            2,
            0,
            True,
            'Default',
        )
        wgd_routes = [
            route
            for route in classifier.routes.values()
            if route.route_tree.wgd_nodes
        ]
        self.assertTrue(wgd_routes)
        self.assertTrue(all(
            not route.route_tree.timeable_nodes
            for route in wgd_routes
        ))
        self.assertTrue(all(
            not gritictimer.is_uniform_no_gain_route_tree(route.route_tree)
            for route in wgd_routes
        ))


class UniformNoGainFitTest(unittest.TestCase):
    def test_wgd_atom_without_detectable_mutations_has_zero_posterior_mass(self):
        probabilities = np.array([[.5, .5]])
        corrections = np.array([1., 0.])
        counts = np.ones(1, dtype=np.int64)
        def unphased(value):
            return dict(Non_Phased=value, Major=None, Minor=None, All=value)
        store = MultProbabilityStore(unphased(probabilities), unphased(corrections),
                                     unphased(counts), major_cn=2, minor_cn=0, n_subclones=0)
        classifier = gritictimer.RouteClassifier(2, 0, True, 'Only_WGD',
                                                 rng=np.random.default_rng(58081))
        # At t=1 every mutation has multiplicity two and cannot be detected.
        with np.errstate(invalid='raise', divide='raise'):
            classifier.fit_routes(store, None, [.4, 1.])
        route, = classifier.routes.values()
        np.testing.assert_array_equal(route.wgd_timing_store, .4)
        self.assertAlmostEqual(np.exp(route.log_evidence), .25, delta=.01)
        with self.assertRaisesRegex(ValueError, 'All routes have zero'):
            classifier.fit_routes(store, None, [1.])

    def test_marked_zero_gain_route_samples_empirical_wgd_posterior(self):
        class Likelihood:
            use_major = use_minor = False

            def evaluate_likelihood_array(self, states):
                return np.log1p(6 * states[:, 1])

        dates = np.array([.2, .2, .8])
        classifier = gritictimer.RouteClassifier(
            2, 0, True, 'Only_WGD', rng=np.random.default_rng(58031),
        )
        classifier.fit_routes(Likelihood(), None, dates)
        route, = classifier.routes.values()
        self.assertEqual(route.inference_method, 'Waste_Free_SMC')
        # Before this duplication a mutation has multiplicity two. After it,
        # two copies accumulate multiplicity-one mutations.
        likelihood = 1 + 6 * dates / (2 - dates)
        self.assertAlmostEqual(np.exp(route.log_evidence), likelihood.mean(), delta=.07)
        self.assertAlmostEqual(np.mean(route.wgd_timing_store == .8),
                               likelihood[-1] / likelihood.sum(), delta=.035)
        np.testing.assert_array_equal(route.get_node_timing(route.route_tree.wgd_nodes[0]),
                                      route.wgd_timing_store)

    def test_clonal_fit_skips_geometry_and_has_no_particle_payload(self):
        classifier = gritictimer.RouteClassifier(
            1,
            1,
            False,
            'Default',
        )
        probabilities = make_multiplicity_probabilities(
            minor_cn=1,
            n_subclones=0,
        )

        with mock.patch.object(
            gritictimer.route_inference, 'solve_routes',
            side_effect=AssertionError('fully specified clonal state should be evaluated exactly'),
        ) as geometry_sampling:
            classifier.fit_routes(probabilities, None, None)

        geometry_sampling.assert_not_called()
        self.assertEqual(
            classifier.timing_representation,
            UNIFORM_NO_GAIN_REPRESENTATION,
        )
        route = next(iter(classifier.routes.values()))
        self.assertIsNone(route.clone_share_store)
        self.assertEqual(route.density, 1.0)
        self.assertEqual(route.density_high, 1.0)
        self.assertIsNone(classifier.get_timing_dict())
        route_table = classifier.get_route_table()
        self.assertEqual(
            route_table[TIMING_REPRESENTATION_COLUMN].tolist(),
            [UNIFORM_NO_GAIN_REPRESENTATION],
        )

    def test_subclonal_fit_stores_only_likelihood_resampled_clone_shares(self):
        classifier = gritictimer.RouteClassifier(
            1,
            0,
            False,
            'Default',
            subclone_fraction_prior='supplied',
            rng=np.random.default_rng(12588),
        )
        probabilities = make_multiplicity_probabilities(
            minor_cn=0,
            n_subclones=1,
        )
        subclone_table = pd.DataFrame({
            'Subclone_Fraction': [0.2],
        })
        route = next(iter(classifier.routes.values()))

        classifier.fit_routes(probabilities, subclone_table, None)
        self.assertEqual(route.inference_method, 'Waste_Free_SMC')
        # With one mutation the evidence is the prior mean of its state mixture.
        expected = (.25 * 1.8 + .75 * 1.2) / 3.
        self.assertAlmostEqual(np.exp(route.log_evidence), expected, delta=.015)
        clone_shares = route.clone_share_store
        self.assertEqual(
            clone_shares.shape,
            (gritictimer.ROUTE_CONDITIONAL_SAMPLE_COUNT, 2),
        )
        self.assertTrue(np.isfinite(clone_shares).all())
        self.assertTrue((clone_shares >= 0).all())
        np.testing.assert_allclose(clone_shares.sum(axis=1), 1.0)

        timing_dict = classifier.get_timing_dict()
        self.assertEqual(set(timing_dict), {route.short_id})
        self.assertEqual(
            set(timing_dict[route.short_id]),
            {'Clone_Share'},
        )
        np.testing.assert_array_equal(
            timing_dict[route.short_id]['Clone_Share'],
            clone_shares,
        )
        self.assertFalse(np.shares_memory(
            timing_dict[route.short_id]['Clone_Share'],
            clone_shares,
        ))


if __name__ == '__main__':
    unittest.main()
