import unittest
from unittest.mock import patch

import numpy as np
from scipy.special import logsumexp

from gritic import route_smc
from gritic.gritictimer import RouteClassifier
from gritic.route_geometry import RouteProblem


def marked_route_problem(route_id, atoms):
    routes = RouteClassifier(4, 0, True, "Default", rng=np.random.default_rng(93)).routes
    route, = [r for r in routes.values() if r.short_id == route_id]
    return RouteProblem(route, None, [2., 3.], atoms)


def pre_wgd_gain_problem():
    """One pre-WGD gain and two clone shares with analytic posterior moments."""
    problem = marked_route_problem("63a90ee3a", [0., .25, .25, .6, 1.])

    def log_likelihood(gains, wgd, shares):
        return np.log(.2 + gains[:, 0]) + 2*np.log(shares[:, 1])

    problem.log_likelihood = log_likelihood
    return problem


class EmptyProblem:
    n_gains = 0
    alpha = np.ones(1)
    variable_wgd = False
    independent_wgd = False

    def draw_prior(self, n, rng):
        return np.empty((n, 0)), np.full(n, np.nan), np.ones((n, 1))

    def free_gains(self, wgd):
        return np.empty((len(wgd), 0), dtype=bool)

    def log_likelihood(self, gains, wgd, shares):
        return np.full(len(wgd), -1e7)


class RouteSMCTest(unittest.TestCase):
    def test_reflection_repeated_half_line_and_fixed_chords(self):
        steps = np.array([-3.5, 5.5, 4., -4., 12., -100., .25])
        low = np.array([-1., -1., -np.inf, -1., -np.inf, 0., -1.])
        high = np.array([1., 1., 1., np.inf, np.inf, 0., 1.])
        np.testing.assert_allclose(route_smc._reflect(steps, low, high),
                                   [.5, .5, -2., 2., 12., 0., .25])

    def test_tempered_evidence_and_joint_posterior_on_wgd_atoms(self):
        problem = pre_wgd_gain_problem()
        fits = []
        for seed in (263, 819, 280, 614):
            with (patch.object(route_smc, "_stage", wraps=route_smc._stage) as stages,
                  patch.object(route_smc, "_wgd_move", wraps=route_smc._wgd_move) as wgd_moves):
                z, gains, wgd, shares = route_smc.sample_population(
                    problem, 512, np.random.default_rng(seed),
                )
            self.assertTrue(wgd_moves.called)
            # Check every factor against the actual preceding population. This
            # also covers the variable denominator after changing chain length.
            last_beta, evidence = 0., 0.
            self.assertGreater(len(stages.call_args_list), 1)
            for call in stages.call_args_list:
                _, (_, _, _, ll), weights, beta, _, _ = call.args
                inc = (beta-last_beta)*ll
                logsum = logsumexp(inc)
                np.testing.assert_allclose(weights, np.exp(inc-logsum), rtol=1e-12)
                evidence += logsum - np.log(len(ll))
                last_beta = beta
            self.assertEqual(last_beta, 1.)
            self.assertAlmostEqual(z, evidence)
            self.assertEqual(len(gains), 512)
            np.testing.assert_array_equal(gains[wgd == 0], 0.)
            self.assertTrue(np.all((gains[:, 0] >= -1e-12) & (gains[:, 0] <= wgd+1e-12)))
            np.testing.assert_allclose(shares.sum(axis=1), 1.)
            fits.append([np.exp(z), np.mean(wgd==0), wgd.mean(), gains.mean(), shares[:, 1].mean()])
        # Joint prior W~empirical atoms, X|W~Unif(0,W), C~Beta(3,2);
        # L=(.2+X)*C**2. The endpoint atom W=0 has a deterministic gain.
        w, mass = problem.wgd_values, problem.wgd_probs
        norm = mass @ (.2+w/2)
        truth = [norm*.4, mass[0]*.2/norm, mass @ (w*(.2+w/2))/norm,
                 mass @ (.2*w/2+w**2/3)/norm, 5/7]
        np.testing.assert_allclose(np.mean(fits, axis=0), truth, rtol=0, atol=.02)

    def test_fixed_gain_wgd_move_obeys_conditional_detailed_balance(self):
        # One independent gain on each side gives a conditional prior density
        # 1/[w(1-w)] for every feasible pair of labeled gain times.
        atoms = [0., .005, .02, .35, .55, .55, .88, .99, 1.]
        problem = marked_route_problem("6e3f333cb", atoms)
        feasible = np.array([.02, .35, .55, .88])
        draws = 24000
        wgd = np.repeat(feasible, draws)
        gains = np.tile([.01, .94], (len(wgd), 1))
        rng = np.random.default_rng(1138)
        shares = rng.dirichlet(problem.alpha, len(wgd))
        original_gains, original_shares = gains.copy(), shares.copy()

        def log_likelihood(gains, wgd, shares):
            # Infeasible proposals must be rejected before scoring.
            self.assertTrue(np.all((gains[:, 0] <= wgd) & (wgd <= gains[:, 1])))
            return 5*wgd + np.log(shares[:, 1])

        problem.log_likelihood = log_likelihood
        ll = log_likelihood(gains, wgd, shares)
        beta = .4
        route_smc._wgd_move(problem, gains, wgd, shares, ll, beta, 1.3, rng)
        np.testing.assert_array_equal(gains, original_gains)
        np.testing.assert_array_equal(shares, original_shares)
        np.testing.assert_array_equal(ll, log_likelihood(gains, wgd, shares))

        # Count transitions separately for each starting atom. The fixed
        # shares' likelihood term cancels between atoms for every particle.
        transition = np.stack([(wgd.reshape(-1, draws) == w).mean(axis=1)
                               for w in feasible], axis=1)
        self.assertTrue(np.all(transition.diagonal(offset=1) > .01))
        np.testing.assert_allclose(transition.sum(axis=1), 1.)
        atom_counts = np.array([1., 1., 2., 1.])
        mass = atom_counts * np.exp(beta * 5 * feasible) / (feasible * (1-feasible))
        flux = (mass/mass.sum())[:, None] * transition
        np.testing.assert_allclose(flux, flux.T, rtol=0, atol=.0025)

    def test_fixed_gain_wgd_move_keeps_pinned_endpoint_strata(self):
        problem = marked_route_problem("6e3f333cb", [0., .25, .5, .75, 1.])
        rng = np.random.default_rng(3259)
        wgd = np.repeat([0., 1.], 512)
        gains = np.repeat([[0., .9], [.1, 1.]], 512, axis=0)
        shares = rng.dirichlet(problem.alpha, len(wgd))
        ll = np.zeros(len(wgd))
        expected = [a.copy() for a in (gains, wgd, shares, ll)]
        problem.log_likelihood = lambda gains, wgd, shares: np.zeros(len(wgd))
        route_smc._wgd_move(problem, gains, wgd, shares, ll, 1., 1.3, rng)
        for original, actual in zip(expected, (gains, wgd, shares, ll)):
            np.testing.assert_array_equal(actual, original)

    def test_last_chain_position_only_at_the_posterior_temperature(self):
        m = 512
        problem = EmptyProblem()
        # Tag each chain state by its step so the final row can be identified
        # independently of the particle count or the selected parent.
        problem.variable_wgd = False
        problem.n_gains = 1
        problem.free_gains = lambda wgd: np.ones((len(wgd), 1), dtype=bool)
        population = np.zeros((m, 1)), np.full(m, np.nan), np.ones((m, 1)), np.zeros(m)

        def tag_step(problem, gains, *args):
            gains[:, 0] += 1

        with patch.object(route_smc, '_gaussian_move', side_effect=tag_step):
            intermediate = route_smc._stage(problem, population, np.full(m, 1/m), .5, m,
                                             np.random.default_rng(189))
            final = route_smc._stage(problem, population, np.full(m, 1/m), 1., m,
                                     np.random.default_rng(189))
        np.testing.assert_array_equal(intermediate[0][:, 0], np.repeat(np.arange(8), m))
        np.testing.assert_array_equal(final[0][:, 0], np.full(m, 7))

    def test_zero_dimensional_population_and_bad_budget(self):
        p = EmptyProblem()
        z, gains, wgd, shares = route_smc.sample_population(p, 64, np.random.default_rng(213))
        self.assertEqual(z, -1e7)
        self.assertEqual(gains.shape, (64, 0))
        self.assertTrue(np.isnan(wgd).all())
        np.testing.assert_array_equal(shares, np.ones((64, 1)))
        for n in (32, 64., True):
            with self.subTest(ancestors=n), self.assertRaisesRegex(ValueError, "ancestors"):
                route_smc.sample_population(p, n, np.random.default_rng(23))

    def test_pinned_real_gain_still_allows_clone_share_moves(self):
        class CloneOnlyLikelihood:
            def evaluate_likelihood_array(self, full_states):
                return 3*np.log(full_states[:, -1])

        classifier = RouteClassifier(3, 1, True, "Default", rng=np.random.default_rng(125))
        candidates = [RouteProblem(r, CloneOnlyLikelihood(), [2., 3.], [0.])
                      for r in classifier.routes.values()]
        problem, = [p for p in candidates if p.n_gains == 1 and not p.free_gains([0.]).any()]
        z, gains, wgd, shares = route_smc.sample_population(problem, 128, np.random.default_rng(251400))
        self.assertEqual(len(shares), 128)
        self.assertGreater(np.unique(shares[:, 1]).size, 100)
        np.testing.assert_array_equal(gains, 0.)
        np.testing.assert_array_equal(wgd, 0.)
        self.assertAlmostEqual(np.exp(z), 2/7, delta=.035)
        self.assertAlmostEqual(shares[:, 1].mean(), .75, delta=.02)

    def test_unmarked_wgd_draws_are_independent_of_informative_gains(self):
        class MultiplicityLikelihood:
            def evaluate_likelihood_array(self, states):
                return 10*np.log(.1 + states[:, 1])

        clf = RouteClassifier(3, 1, True, 'Default', rng=np.random.default_rng(29))
        route, = [r for r in clf.routes.values() if not r.route_tree.wgd_nodes]
        prior = np.array([0., .25, .25, 1.])
        problem = RouteProblem(route, MultiplicityLikelihood(), [1.], prior)
        self.assertTrue(problem.independent_wgd)
        rng = np.random.default_rng(4348)
        with patch.object(problem, 'draw_prior', wraps=problem.draw_prior) as prior_draws:
            _, gains, wgd, _ = route_smc.sample_population(problem, 4096, rng)
        prior_draws.assert_called_once_with(16*4096, rng)
        # In each quartile of the returned gains, WGD has the source atom
        # frequencies, including the repeated atom, irrespective of selection.
        for rows in np.array_split(np.argsort(gains[:, 0]), 4):
            values, counts = np.unique(wgd[rows], return_counts=True)
            np.testing.assert_array_equal(values, [0., .25, 1.])
            np.testing.assert_allclose(counts/len(rows), [.25, .5, .25], atol=.06)

    def test_hard_support_contributes_prior_mass_at_first_power(self):
        p = pre_wgd_gain_problem()
        p.log_likelihood = lambda gains,wgd,shares: np.where(wgd==0, -5., -np.inf)
        seed = 12041
        _, prior_wgd, _ = p.draw_prior(16*64, np.random.default_rng(seed))
        z, gains, wgd, _ = route_smc.sample_population(p, 64, np.random.default_rng(seed))
        self.assertAlmostEqual(z, -5. + np.log(np.mean(prior_wgd==0)))
        np.testing.assert_array_equal(wgd, 0.)
        np.testing.assert_array_equal(gains, 0.)
        p.log_likelihood = lambda gains,wgd,shares: np.full(len(wgd), -np.inf)
        with self.assertRaisesRegex(ValueError, "zero likelihood"):
            route_smc.sample_population(p, 64, np.random.default_rng(seed))


if __name__ == "__main__":
    unittest.main()
