import unittest
from unittest.mock import patch

import numpy as np
from scipy.special import betaln, ndtri

from gritic import route_quadrature
from gritic.route_quadrature import TimingMarginal, solve_quadrature


class Problem:
    n_gains = 1
    independent_wgd = False

    def __init__(self, alpha, log_likelihood, wgd=(np.nan,), probs=(1.,)):
        self.alpha = np.array(alpha)
        self.log_likelihood = log_likelihood
        self.wgd_values = np.array(wgd)
        self.wgd_probs = np.array(probs)

    def bounds(self, wgd):
        return np.zeros(len(wgd)), np.where(np.isnan(wgd), 1., wgd)


def solve(problem, n=1000):
    return solve_quadrature(problem, np.random.default_rng(5782), n)


class OneGainQuadratureTest(unittest.TestCase):
    def test_deterministic_bin_masses_recover_a_linear_density_between_archive_draws(self):
        # Under a uniform timing prior, L(t) = 1+t gives F(t) = (t+t²/2)/1.5.
        p = Problem([1.], lambda g, w, s: np.log1p(g[:, 0]))
        _, gains, _, _, marginal = solve(p, 37)
        edges = np.linspace(0, 1, 201)
        expected = np.diff((edges + edges**2/2)/1.5)
        masses = marginal.bin_masses(edges)
        np.testing.assert_allclose(masses, expected, rtol=1e-12)
        histogram = np.histogram(gains, bins=edges)[0] / len(gains)
        self.assertGreater(np.abs(histogram-masses).sum(), 1.)
        np.testing.assert_allclose(marginal.log_left_density,
                                   np.log1p(marginal.knots[:-1])-np.log(1.5), atol=1e-14)
        np.testing.assert_allclose(marginal.log_right_density,
                                   np.log1p(marginal.knots[1:])-np.log(1.5), atol=1e-14)

    def test_atoms_on_internal_rightmost_and_external_edges(self):
        timing = np.array([0., .5, 1.])
        masses = np.array([.2, .3, .5])
        marginal = TimingMarginal(timing, timing, np.column_stack((masses, masses*0, masses*0)))
        np.testing.assert_allclose(marginal.bin_masses([0, .5, 1]), [.2, .8])
        np.testing.assert_allclose(marginal.bin_masses([.25, .5, .75]), [0, .3])
        np.testing.assert_allclose(marginal.bin_masses([-.25, 0, .5, 1, 1.25]), [0, .2, .3, .5])

    def test_class_log_density_preserves_underflowed_tails_on_refined_grid(self):
        p = Problem([1.], lambda g, w, s: -2000*g[:, 0])
        for initial_cells in (2, 4):
            logz, _, _, _, marginal = solve_quadrature(
                p, np.random.default_rng(219), 35, initial_cells=initial_cells,
            )
            self.assertEqual(marginal.knots[-1], 1.)
            self.assertEqual(marginal.right_density[-1], 0.)
            self.assertAlmostEqual(marginal.log_right_density[-1], -2000.-logz, places=10)
            self.assertAlmostEqual(marginal.log_left_density[0], -logz, places=10)
            self.assertAlmostEqual(marginal.bin_masses([0, .001, 1])[0], 1.-np.exp(-2), delta=.005)

    def test_500_atom_batches_pool_evidences_marginals_and_aligned_draws(self):
        atoms = np.arange(500)/499
        prior = 1+atoms
        prior[0] = 75.
        prior /= prior.sum()
        # One entire interleaved batch has no likelihood support. Every other
        # atom has a different conditional evidence, including the atom at t=0.
        def ll(g, w, s):
            with np.errstate(divide="ignore"):
                return np.where(np.rint(499*w).astype(int)%8 == 3, -np.inf, np.log1p(2*w))
        p = Problem([1., 1., 1.], ll, atoms, prior)
        n = 2000
        z, gains, w, shares, marginal = solve(p, n)
        with patch("gritic.route_quadrature._WGD_BATCH_SIZE", 501):
            direct_z, _, _, _, direct = solve(p, n)
        masses = prior*(1+2*atoms)
        masses[3::8] = 0
        self.assertAlmostEqual(z, np.log(masses.sum()), places=12)
        self.assertAlmostEqual(z, direct_z, places=12)
        masses /= masses.sum()
        edges = np.linspace(0, 1, 201)
        cdf = masses[0]+np.minimum(edges[:, None]/atoms[1:], 1.) @ masses[1:]
        bin_mass = np.diff(cdf)
        bin_mass[0] += masses[0]
        np.testing.assert_allclose(marginal.bin_masses(edges), bin_mass, atol=2e-15)
        np.testing.assert_allclose(marginal.bin_masses(edges), direct.bin_masses(edges), atol=2e-15)
        archive_cdf = np.searchsorted(np.sort(gains[:, 0]), edges, side="right") / n
        self.assertLess(np.max(np.abs(archive_cdf-cdf)), 2/n)
        self.assertTrue(np.all(gains[:, 0] <= w))
        self.assertTrue(np.all(w[gains[:, 0] == 0] == 0))
        self.assertFalse(np.any(np.rint(499*w).astype(int)%8 == 3))
        np.testing.assert_allclose(shares.sum(axis=1), 1.)

    def test_combined_median_can_require_tighter_batch_tolerances(self):
        # Each batch has a fixed gain and thus zero local quantile error.
        # A 0.005 change to one batch's log evidence can move the mixture
        # median across a wide gap despite passing the local 0.0125 bound.
        p = Problem([1., 1., 1.], lambda g, w, s: np.zeros(len(w)),
                    [.2, .8], [.4995, .5005])
        p.bounds = lambda w: (w, w)
        refine = route_quadrature._refine
        scales = []

        def perturb_coarse(problem, *args, **kwargs):
            scale = kwargs["tolerance_scale"]
            scales.append(scale)
            cells, marginal, logz, previous, coarse = refine(problem, *args, **kwargs)
            if scale == 1 and problem.wgd_values[0] == .2:
                coarse += .005
            return cells, marginal, logz, previous, coarse

        with patch.object(route_quadrature, "_WGD_BATCH_SIZE", 1), \
             patch.object(route_quadrature, "_refine", perturb_coarse):
            logz, _, _, _, marginal = solve(p, 50)
        self.assertEqual(scales, [1., 1., .25, .25])
        self.assertAlmostEqual(logz, 0.)
        np.testing.assert_allclose(marginal.inverse([.5])[0], [.8])

    def test_unmarked_route_integrates_once_and_returns_empirical_wgd(self):
        def ll(g, w, s):
            # Every likelihood calculation should be on the first atom only.
            np.testing.assert_array_equal(w, .1)
            return np.log1p(g[:, 0])

        p = Problem([1.], ll, [.1, .8], [.3, .7])
        p.independent_wgd = True
        p.bounds = lambda w: (np.zeros(len(w)), np.ones(len(w)))
        logz, gains, w, _, _ = solve(p)
        self.assertAlmostEqual(logz, np.log(1.5), places=12)
        self.assertAlmostEqual(np.mean(w == .1), .3, delta=.04)
        self.assertAlmostEqual(np.mean(w[gains[:, 0] > .5] == .1), .3, delta=.05)

    def test_empirical_wgd_and_pinned_slice_keep_normalized_prior_mass(self):
        p = Problem([1.], lambda t, w, s: np.log1p(4*w),
                    [0., .25, 1.], [.25, .5, .25])
        logz, gains, wgd, shares, marginal = solve(p, 4000)
        t = gains[:, 0]
        # Slice evidences are one, two and five, even for the atom W=0.
        self.assertAlmostEqual(logz, np.log(2.5), places=12)
        self.assertEqual(np.sum(t == 0), 400)
        self.assertTrue(np.all(t <= wgd))
        self.assertTrue(np.all(wgd[t == 0] == 0))
        self.assertAlmostEqual(np.mean(wgd == .25), .4, delta=.02)
        # CDF for 0<t<.25 is .1+2.1*t, above .25 it is .5+.5*t.
        np.testing.assert_allclose(np.quantile(t, [.25, .95]), [.15/2.1, .9], atol=.001)
        np.testing.assert_allclose(marginal.bin_masses([0., .25, 1.]), [.625, .375])
        np.testing.assert_array_equal(shares, np.ones((len(t), 1)))
        self.assertEqual(len(np.unique(t[t > 0])), 3600)

    def test_stratification_preserves_joint_gain_and_clone_share_law(self):
        def ll(t, w, s):
            g, c = t[:, 0], s[:, 0]
            with np.errstate(divide='ignore'):
                return np.log((1-g)*(1-c) + g*c)

        p = Problem([1., 1.], ll)
        logz, gains, wgd, shares, _ = solve(p, 8000)
        g, c = gains[:, 0], shares[:, 0]
        self.assertTrue(np.isnan(wgd).all())
        self.assertAlmostEqual(logz, -np.log(2), places=12)
        # Marginal G is uniform. C | G has mean (1+G)/3.
        np.testing.assert_array_equal(np.sort((g*len(g)).astype(int)), np.arange(len(g)))
        self.assertAlmostEqual(c[g > .9].mean(), .65, delta=.025)
        self.assertAlmostEqual(c[g < .1].mean(), .35, delta=.025)
        np.testing.assert_allclose(shares.sum(axis=1), 1)

    def test_narrow_interior_and_endpoint_modes(self):
        qs = np.array([.025, .5, .975])
        for center in (.713, .15):
            sigma = .0019
            p = Problem([1.], lambda t, w, s: -0.5*((t[:, 0]-center)/sigma)**2)
            logz, gains, _, _, _ = solve(p)
            self.assertAlmostEqual(logz, np.log(sigma*np.sqrt(2*np.pi)), delta=.009)
            np.testing.assert_allclose(np.quantile(gains, qs), center + sigma*ndtri(qs), atol=.00008)
        for edge in (0, 1):
            rate = 26000.
            p = Problem([1.], lambda t, w, s: -rate*np.abs(t[:, 0]-edge))
            logz, gains, _, _, _ = solve(p)
            self.assertAlmostEqual(logz, -np.log(rate), delta=.009)
            np.testing.assert_allclose(np.quantile(np.abs(gains-edge), qs),
                                       -np.log1p(-qs)/rate, atol=.000003)

    def test_off_grid_mode_in_initially_negligible_wgd_slice(self):
        sigma = .0008
        centers = np.array([.125, .841])
        wgd = np.array([.5, 1.])

        def ll(g, w, s):
            return -.5*((g[:, 0]-np.where(w == .5, centers[0], centers[1]))/sigma)**2

        p = Problem([1.], ll, wgd, [.5, .5])
        logz, gains, w, _, _ = solve(p, 1000)
        # First slice's mode falls on an initial node. The other slice's
        # best initial likelihood underflows relative to that mode.
        self.assertAlmostEqual(logz, np.log(1.5*sigma*np.sqrt(2*np.pi)), delta=.01)
        self.assertAlmostEqual(np.mean(w == .5), 2/3, delta=.006)
        self.assertTrue(np.all(np.abs(gains[:, 0]-np.where(w == .5, *centers)) < .004))

    def test_dirichlet_sticks_and_high_information_clone_tail(self):
        alpha = [1.5, 1.3, 1.2]
        exponent = 180

        def ll(g, w, s):
            with np.errstate(divide='ignore'):
                return exponent*np.log(s[:, 0])

        p = Problem(alpha, ll)
        logz, gains, _, shares, _ = solve(p, 1600)
        truth = betaln(alpha[0]+exponent, sum(alpha[1:])) - betaln(alpha[0], sum(alpha[1:]))
        self.assertAlmostEqual(logz, truth, delta=.01)
        posterior = np.array([alpha[0]+exponent, *alpha[1:]])
        np.testing.assert_allclose(shares.mean(axis=0), posterior/posterior.sum(), atol=.0012)
        np.testing.assert_allclose(np.quantile(gains, [.025, .975]), [.025, .975], atol=.001)
        self.assertTrue((shares > 0).all())


if __name__ == '__main__':
    unittest.main()
