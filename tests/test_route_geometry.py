from types import SimpleNamespace
import unittest

import numpy as np

from gritic.gritictimer import RouteClassifier
from gritic.priors import Priors
from gritic.route_geometry import RouteProblem
from gritic.sampletools import MultProbabilityStore, PhaseData


def get_route(major, minor, wgd=False, route_id=None, *, priors=Priors()):
    routes = RouteClassifier(major, minor, wgd, 'Default', priors=priors).routes.values()
    return next(r for r in routes if route_id is None or r.short_id == route_id)


class RouteGeometryTest(unittest.TestCase):
    def test_jeffreys_gain_order_uses_cdf_but_preserves_empirical_wgd(self):
        route = get_route(4, 0, True, 'cf2a9404f', priors=Priors(gain_timing_prior='jeffreys'))
        dates = [0., .16, .16, .8, 1.]
        store = SimpleNamespace(n_subclones=0)
        problem = RouteProblem(route, store, dates)
        w = (2 / np.pi) * np.arcsin(np.sqrt(problem.wgd_values))
        np.testing.assert_allclose(np.exp(problem.wgd_log_volumes), w - w**2 / 2)
        gains, wgd, _ = problem.draw_prior(90_000, np.random.default_rng(417))
        self.assertTrue(problem.wgd_feasible(gains, wgd).all())
        np.testing.assert_array_equal(gains[wgd == 0, 0], 0.)
        for date, bound in zip(problem.wgd_values, w, strict=True):
            x, y = gains[wgd == date].T
            self.assertTrue((x <= y).all())
            self.assertAlmostEqual(np.mean(y < date), bound / (2 - bound), delta=.015)
        # Changing the WGD clock prior cannot reweight the supplied atoms.
        priors = Priors(gain_timing_prior='jeffreys', wgd_timing_prior='jeffreys')
        other = RouteProblem(get_route(4, 0, True, 'cf2a9404f', priors=priors), store, dates)
        other_gains, other_wgd, _ = other.draw_prior(len(wgd), np.random.default_rng(417))
        np.testing.assert_array_equal(other_wgd, wgd)
        np.testing.assert_array_equal(other_gains, gains)

    def test_conditional_wgd_volume_and_endpoint_slices(self):
        # Root gain x precedes WGD at w. Its other child y need only exceed x:
        # 0 <= x <= w, x <= y <= 1. Uniform area gives P(y < w) = w/(2-w).
        route = get_route(4, 0, True, 'cf2a9404f')
        problem = RouteProblem(route, SimpleNamespace(n_subclones=2), [0., .2, .2, .8, 1.])
        gains, wgd, shares = problem.draw_prior(90_000, np.random.default_rng(82))
        self.assertTrue(problem.variable_wgd)
        np.testing.assert_allclose(problem.wgd_probs, [.2, .4, .2, .2])
        w = problem.wgd_values
        np.testing.assert_allclose(np.exp(problem.wgd_log_volumes), w - w**2 / 2)
        # The second gain may cross WGD as long as its parent precedes it.
        np.testing.assert_array_equal(problem.wgd_feasible(np.tile([.2, .6], (4, 1)), w),
                                      [False, True, True, True])
        for w, prior_mass in zip(problem.wgd_values, problem.wgd_probs):
            rows = wgd == w
            x, y = gains[rows].T
            self.assertAlmostEqual(rows.mean(), prior_mass, delta=.008)
            self.assertTrue(np.all((0 <= x) & (x <= w) & (x <= y) & (y <= 1)))
            self.assertAlmostEqual(np.mean(y < w), w / (2 - w), delta=.015)
            expected_mean = w * (.5 - w / 3) / (1 - w / 2)
            self.assertAlmostEqual(x.mean(), expected_mean, delta=.006)
        self.assertAlmostEqual(gains[wgd == 0, 1].mean(), .5, delta=.01)
        np.testing.assert_array_equal(problem.free_gains([0., .5, 1.]),
                                      [[False, True], [True, True], [True, True]])
        np.testing.assert_allclose(shares.mean(axis=0), [.5, .25, .25], atol=.004)

    def test_tree_prior_recovers_analytic_high_copy_comparison(self):
        # Three ordered minor gains, independent of the marked major root.
        route = get_route(6, 4, True, '27aada1d5')
        problem = RouteProblem(route, SimpleNamespace(n_subclones=0), [.3525])
        gains, wgd, _ = problem.draw_prior(30_000, np.random.default_rng(337))
        first_minor = route.route_tree.timeable_nodes.index(11)
        self.assertAlmostEqual(gains[:, first_minor].mean(), .25, delta=.005)
        self.assertAlmostEqual(np.quantile(gains[:, first_minor], .95),
                               1 - .05**(1/3), delta=.012)
        np.testing.assert_array_equal(wgd, .3525)

    def test_chords_enforce_gain_order_and_fixed_wgd(self):
        route = get_route(4, 0, True, 'cf2a9404f')
        problem = RouteProblem(route, SimpleNamespace(n_subclones=0), [.2, .8])
        gains = np.tile([.10, .45], (3, 1))
        directions = np.array([[1., -1.], [1., -1.], [0., 0.]])
        low, high = problem.chord(gains, [.2, .8, .8], directions)
        np.testing.assert_allclose(low, [-.1, -.1, -np.inf])
        np.testing.assert_allclose(high, [.1, .175, np.inf])

    def test_wgd_move_bounds_and_single_cut_volumes(self):
        # With one gain strictly on each side the permitted rectangle has
        # area w * (1-w). Both endpoints pin a gain.
        route = get_route(4, 0, True, '6e3f333cb')
        problem = RouteProblem(route, SimpleNamespace(n_subclones=0), [0., .2, .6, 1.])
        w = problem.wgd_values
        np.testing.assert_allclose(np.exp(problem.wgd_log_volumes), w * (1 - w))
        np.testing.assert_array_equal(problem.wgd_feasible(np.tile([.2, .6], (4, 1)), w),
                                      [False, True, True, False])
        # Two ordered gains before WGD form a triangle of area w**2 / 2.
        # Its log volume remains finite even where the area would underflow.
        route = get_route(4, 0, True, 'ea1eb3040')
        problem = RouteProblem(route, SimpleNamespace(n_subclones=0), [0., 1e-250, 1.])
        np.testing.assert_allclose(problem.wgd_log_volumes,
                                   [-np.inf, 2*np.log(1e-250)-np.log(2), -np.log(2)])

    def test_zero_dimensions_and_unmarked_routes_in_wgd_samples(self):
        route = get_route(2, 2, True, '126357471')
        problem = RouteProblem(route, SimpleNamespace(n_subclones=0), [.17, .41])
        gains, wgd, shares = problem.draw_prior(50, np.random.default_rng(70))
        self.assertEqual(gains.shape, (50, 0))
        np.testing.assert_array_equal(problem.wgd_log_volumes, [0., 0.])
        self.assertTrue(problem.wgd_feasible(gains, wgd).all())
        times, _ = problem.states(gains, wgd, shares)
        timing_index = route.route_tree.non_phased_node_order.index(route.route_tree.wgd_nodes[0])
        np.testing.assert_array_equal(times[:, timing_index], wgd)
        route = get_route(1, 1, True)
        problem = RouteProblem(route, SimpleNamespace(n_subclones=0), [.3, .7])
        gains, wgd, shares = problem.draw_prior(30, np.random.default_rng(82))
        self.assertEqual(set(wgd), {.3, .7})
        np.testing.assert_equal(problem.states(gains, wgd, shares)[0], np.ones((30, 2)))

    def test_phased_multiplicity_likelihood_and_non_wgd(self):
        route = get_route(2, 1)
        arrays = dict(Non_Phased=np.array([[.8, .1, .1]]),
                      Major=np.array([[.1, .2, .7]]), Minor=np.array([[.7, .3]]))
        arrays['All'] = arrays['Non_Phased']
        phases = []
        for name, rows in arrays.items():
            tails = np.linspace(.4, 1., rows.shape[1])[None, :]
            count = [6 if name == 'All' else 2]
            phases.append(PhaseData(np.log(rows), count, np.log(tails), count))
        store = MultProbabilityStore(*phases, 2, 1, 1)
        problem = RouteProblem(route, store, None)
        gains, wgd, shares = problem.draw_prior(50, np.random.default_rng(222))
        self.assertTrue(np.isnan(wgd).all())
        t = gains[:, 0]
        c = shares[:, 0]
        expected = np.column_stack([
            c * (3 - 2*t) / (3 - t), c * t / (3 - t),
            c * (2 - 2*t) / (2 - t), c * t / (2 - t),
            c, shares[:, 1],
        ])
        times, states = problem.states(gains, wgd, shares)
        np.testing.assert_allclose(times[:, 0], t)
        np.testing.assert_allclose(times[:, 1:], 1.)
        np.testing.assert_allclose(states, expected)
        np.testing.assert_allclose(problem.log_likelihood(gains, wgd, shares),
                                   store.evaluate_likelihood_array(expected))
