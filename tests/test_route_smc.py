import unittest
from unittest.mock import patch

import numpy as np
from scipy.special import logsumexp

from gritic import route_smc


class EmpiricalWGDProblem:
    """One pre-WGD gain and two clone shares with analytic posterior moments."""
    n_gains = 1
    alpha = np.array([2., 3.])
    atoms = np.array([0., .25, .25, 1.])
    variable_wgd = True
    independent_wgd = False

    def draw_prior(self, n, rng):
        wgd = rng.choice(self.atoms, n)
        return (rng.random(n) * wgd)[:, None], wgd, rng.dirichlet(self.alpha, n)

    def free_gains(self, wgd):
        return (wgd > 0)[:, None]

    def chord(self, gains, wgd, directions):
        x, d = gains[:, 0], directions[:, 0]
        with np.errstate(divide="ignore", invalid="ignore"):
            start, end = -x/d, (wgd-x)/d
        return (np.where(d == 0, -np.inf, np.minimum(start, end)),
                np.where(d == 0, np.inf, np.maximum(start, end)))

    def log_likelihood(self, gains, wgd, shares):
        return np.log(.2 + gains[:, 0]) + 2*np.log(shares[:, 1])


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
        problem = EmpiricalWGDProblem()
        fits = []
        for seed in (263, 819, 280, 614):
            with patch.object(route_smc, "_stage", wraps=route_smc._stage) as stages:
                z, gains, wgd, shares = route_smc.sample_population(
                    problem, 256, np.random.default_rng(seed),
                )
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
            self.assertGreaterEqual(len(gains), 4096)
            np.testing.assert_array_equal(gains[wgd == 0], 0.)
            self.assertTrue(np.all((gains[:, 0] >= -1e-12) & (gains[:, 0] <= wgd+1e-12)))
            np.testing.assert_allclose(shares.sum(axis=1), 1.)
            fits.append([np.exp(z), np.mean(wgd==0), wgd.mean(), gains.mean(), shares[:, 1].mean()])
        # Joint prior W~empirical atoms, X|W~Unif(0,W), C~Beta(3,2);
        # L=(.2+X)*C**2. The endpoint atom W=0 has a deterministic gain.
        w = problem.atoms
        norm = np.mean(.2+w/2)
        truth = [norm*.4, .25*.2/norm, np.mean(w*(.2+w/2))/norm,
                 np.mean(.2*w/2+w**2/3)/norm, 5/7]
        np.testing.assert_allclose(np.mean(fits, axis=0), truth, rtol=0, atol=.02)

    def test_zero_dimensional_population_and_bad_budget(self):
        p = EmptyProblem()
        z, gains, wgd, shares = route_smc.sample_population(p, 64, np.random.default_rng(213))
        self.assertEqual(z, -1e7)
        self.assertEqual(gains.shape, (4096, 0))
        self.assertTrue(np.isnan(wgd).all())
        np.testing.assert_array_equal(shares, np.ones((4096, 1)))
        for n in (32, 64., True):
            with self.subTest(ancestors=n), self.assertRaisesRegex(ValueError, "ancestors"):
                route_smc.sample_population(p, n, np.random.default_rng(23))

    def test_pinned_real_gain_still_allows_clone_share_moves(self):
        from gritic.gritictimer import RouteClassifier
        from gritic.route_geometry import RouteProblem

        class CloneOnlyLikelihood:
            def evaluate_likelihood_array(self, full_states):
                return 3*np.log(full_states[:, -1])

        classifier = RouteClassifier(3, 1, True, "Default", rng=np.random.default_rng(125))
        candidates = [RouteProblem(r, CloneOnlyLikelihood(), [2., 3.], [0.])
                      for r in classifier.routes.values()]
        problem, = [p for p in candidates if p.n_gains == 1 and not p.free_gains([0.]).any()]
        z, gains, wgd, shares = route_smc.sample_population(problem, 128, np.random.default_rng(251400))
        self.assertGreater(np.unique(shares[:, 1]).size, 128)
        np.testing.assert_array_equal(gains, 0.)
        np.testing.assert_array_equal(wgd, 0.)
        self.assertAlmostEqual(np.exp(z), 2/7, delta=.035)
        self.assertAlmostEqual(shares[:, 1].mean(), .75, delta=.02)

    def test_unmarked_wgd_draws_are_independent_of_informative_gains(self):
        from gritic.gritictimer import RouteClassifier
        from gritic.route_geometry import RouteProblem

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
            _, gains, wgd, _ = route_smc.sample_population(problem, 128, rng)
        prior_draws.assert_called_once_with(16*128, rng)
        # In each quartile of the returned gains, WGD has the source atom
        # frequencies, including the repeated atom, irrespective of selection.
        for rows in np.array_split(np.argsort(gains[:, 0]), 4):
            values, counts = np.unique(wgd[rows], return_counts=True)
            np.testing.assert_array_equal(values, [0., .25, 1.])
            np.testing.assert_allclose(counts/len(rows), [.25, .5, .25], atol=.06)

    def test_hard_support_contributes_prior_mass_at_first_power(self):
        p = EmpiricalWGDProblem()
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
