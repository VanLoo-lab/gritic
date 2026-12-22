"""The compiled SMC sampler against answers computed another way."""
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import pytest
from scipy.special import logsumexp

from gritic import route_smc, route_smc_numba
from gritic.gritictimer import RouteClassifier
from gritic.priors import Priors
from gritic.route_geometry import EmpiricalWGD, RouteProblem
from gritic.sampletools import Segment
from gritic.wgd_posterior import _PooledWGD, fit_pooled_wgd
from tests.smc_stores import favouring, mult_store


def route_problem(copy_number, route_id, store, wgd, priors=Priors()):
    routes = RouteClassifier(*copy_number, True, "Default", priors=priors, rng=np.random.default_rng(93)).routes
    route, = [r for r in routes.values() if route_id is None or r.short_id == route_id]
    return RouteProblem(route, store, wgd)


def brute_force(problem, rng, draws=400_000):
    """Evidence and posterior means by weighting prior draws at each WGD time."""
    log_z, gains, shares = [], [], []
    for time in problem.wgd_values:
        single = RouteProblem(problem.route, problem.mult_probabilities, np.array([time]))
        particle_gains, wgd, particle_shares = single.draw_prior(draws, rng)
        ll = single.log_likelihood(particle_gains, wgd, particle_shares)
        weights = np.exp(ll - logsumexp(ll))
        log_z.append(logsumexp(ll) - np.log(draws))
        gains.append(weights @ particle_gains)
        shares.append(weights @ particle_shares)
    joint = np.log(problem.wgd_probs) + log_z
    atoms = np.exp(joint - logsumexp(joint))
    return logsumexp(joint), atoms, atoms @ gains, atoms @ shares


@pytest.mark.parametrize("priors", [Priors(), Priors(gain_timing_prior="jeffreys")])
def test_route_posterior_matches_brute_force(priors):
    # One gain is tied to each side of WGD, a third can fall on either side, the
    # three WGD times have unequal masses and a subclone share is unknown.
    rows = np.ones((5, 5)) + 7 * np.eye(5)
    store = mult_store(rows, [6, 3, 2, 2, 2], 4, 2, 1)
    atoms = EmpiricalWGD(np.repeat([.05, .4, .95], [2, 1, 7]))
    problem = route_problem((4, 2), "d0cb357ea", store, atoms, priors)
    log_z, wgd_probs, gains, shares = brute_force(problem, np.random.default_rng(7))

    rng = np.random.default_rng(1)
    runs = [route_smc.sample_population(problem, 512, rng) for _ in range(16)]
    evidence = np.array([run[0] for run in runs])
    assert logsumexp(evidence) - np.log(len(runs)) == pytest.approx(log_z, abs=.06)
    gain_draws = np.concatenate([run[1] for run in runs])
    wgd_draws = np.concatenate([run[2] for run in runs])
    share_draws = np.concatenate([run[3] for run in runs])
    np.testing.assert_allclose([np.mean(wgd_draws == t) for t in problem.wgd_values], wgd_probs, atol=.02)
    np.testing.assert_allclose(gain_draws.mean(axis=0), gains, atol=.015)
    np.testing.assert_allclose(share_draws.mean(axis=0), shares, atol=.008)


def move_wgd(problem, gains, wgd, shares, ll, beta, scale, rng):
    target = route_smc.compiled_target(problem)
    buffers = (np.empty(target.n_nodes), np.empty(target.n_nodes),
               np.empty(2 * target.major_cn + target.minor_cn),
               np.empty(target.major_cn + target.n_clones - 1))
    status = route_smc_numba._wgd_move_route(target, gains, wgd, shares, ll, beta, scale, rng, *buffers)
    assert status == route_smc_numba._STATUS_OK


@pytest.mark.parametrize("timing", ["uniform", "jeffreys"])
def test_wgd_move_obeys_detailed_balance(timing):
    # With one gain on each side, the feasible gain region at WGD time w has area
    # w * (1 - w). The move must weigh each atom's mass against that area.
    atoms = np.array([0., .005, .02, .35, .55, .55, .88, .99, 1.])
    problem = route_problem((4, 0), "6e3f333cb", favouring(1, 3, 4, 0, 1, count=3), atoms,
                            Priors(gain_timing_prior=timing))
    feasible = np.array([.02, .35, .55, .88])
    draws = 24000
    wgd = np.repeat(feasible, draws)
    gains = np.tile([.01, .94], (len(wgd), 1))
    shares = np.tile([.7, .3], (len(wgd), 1))
    ll = problem.log_likelihood(gains, wgd, shares)
    start_gains = gains.copy()
    start_ll = ll[::draws].copy()
    beta = .4
    move_wgd(problem, gains, wgd, shares, ll, beta, 1.3, np.random.default_rng(1138))
    np.testing.assert_array_equal(gains, start_gains)
    np.testing.assert_allclose(ll, problem.log_likelihood(gains, wgd, shares))

    transition = np.stack([(wgd.reshape(-1, draws) == t).mean(axis=1) for t in feasible], axis=1)
    assert np.all(transition.diagonal(offset=1) > .01)
    np.testing.assert_allclose(transition.sum(axis=1), 1.)
    atom_counts = np.array([1., 1., 2., 1.])
    u = feasible if timing == "uniform" else 2 / np.pi * np.arcsin(np.sqrt(feasible))
    density = atom_counts * np.exp(beta * start_ll) / (u * (1 - u))
    flux = (density / density.sum())[:, None] * transition
    np.testing.assert_allclose(flux, flux.T, rtol=0, atol=.0025)


def test_wgd_move_stays_off_endpoint_times_that_pin_gains():
    problem = route_problem((4, 0), "6e3f333cb", favouring(1, 3, 4, 0, 1),
                            [0., .25, .5, .75, 1.])
    wgd = np.repeat([0., 1.], 512)
    gains = np.repeat([[0., .9], [.1, 1.]], 512, axis=0)
    shares = np.tile([.6, .4], (len(wgd), 1))
    ll = problem.log_likelihood(gains, wgd, shares)
    start = [value.copy() for value in (gains, wgd, shares, ll)]
    move_wgd(problem, gains, wgd, shares, ll, 1., 1.3, np.random.default_rng(3259))
    for before, after in zip(start, (gains, wgd, shares, ll)):
        np.testing.assert_array_equal(after, before)


def test_prior_retry_keeps_the_evidence_unbiased():
    # Only a rare WGD time of .5 can produce the reads (multiplicity 2 is the only
    # detectable state), so most runs miss it in their first half and retry.
    store = mult_store([0., 1.], [1], 2, 0, tails=[0., 1.])
    routes = RouteClassifier(2, 0, True, "Only_WGD", rng=np.random.default_rng(1)).routes
    route, = routes.values()
    problem = RouteProblem(route, store, np.repeat([0., .5], [2999, 1]))
    estimates = []
    for seed in range(1000):
        try:
            log_z, _, wgd, _ = route_smc.sample_population(problem, 64, np.random.default_rng(seed))
        except route_smc.UnresolvedRouteFitError:
            estimates.append(0.)
            continue
        np.testing.assert_array_equal(wgd, .5)
        estimates.append(np.exp(log_z))
    assert np.mean(estimates) == pytest.approx(1. / 3000, rel=.2)


def test_unmarked_route_draws_wgd_afresh_from_the_prior():
    # Without a WGD node the reads say nothing about the WGD time, so each draw
    # must come from the empirical distribution rather than a surviving ancestor.
    routes = RouteClassifier(3, 1, True, "Default", rng=np.random.default_rng(29)).routes
    route, = [r for r in routes.values() if not r.route_tree.wgd_nodes]
    problem = RouteProblem(route, favouring(1, 20, 3, 1, count=10), np.linspace(0., 1., 5000))
    assert problem.independent_wgd
    _, gains, wgd, _ = route_smc.sample_population(problem, 4096, np.random.default_rng(4348))
    # 4,096 independent draws from 5,000 times hit about 2,800 distinct ones.
    assert len(np.unique(wgd)) > 2600
    for rows in np.array_split(np.argsort(gains[:, 0]), 4):
        assert wgd[rows].mean() == pytest.approx(.5, abs=.03)


def test_gain_pinned_by_wgd_still_lets_the_clone_share_move():
    priors = Priors(gain_timing_prior="jeffreys", subclonal_mass_prior="jeffreys")
    routes = RouteClassifier(3, 1, True, "Default", priors=priors, rng=np.random.default_rng(125)).routes
    candidates = [RouteProblem(r, favouring(-1, 9, 3, 1, 1, count=3), [0.]) for r in routes.values()]
    problem, = [p for p in candidates if p.n_gains == 1 and not p.free_gains([0.]).any()]
    log_z, gains, wgd, shares = route_smc.sample_population(problem, 512, np.random.default_rng(251400))
    # Equal-weight midpoint quadrature in the Beta(1/2, 1/2) prior CDF.
    s = np.sin(np.pi / 2 * (np.arange(20000) + .5) / 20000)**2
    density = ((1 + 9 * s) / 13)**3
    assert np.exp(log_z) == pytest.approx(density.mean(), rel=.1)
    assert shares[:, 1].mean() == pytest.approx(s @ density / density.sum(), abs=.025)
    assert np.unique(shares[:, 1]).size > 300
    np.testing.assert_array_equal(gains, 0.)
    np.testing.assert_array_equal(wgd, 0.)


def pooled_classes(priors=Priors()):
    problems = []
    for minor_cn, rows, counts in ((0, [[6, 1, 1], [1, 6, 1], [1, 1, 6]], [9, 6, 3]),
                                   (1, [[6, 1, 1], [1, 6, 1], [1, 1, 6]], [7, 4, 4])):
        routes = RouteClassifier(2, minor_cn, False, "No_WGD", priors=priors,
                                 wgd_clock=True, rng=np.random.default_rng(1)).routes
        route, = routes.values()
        problems.append(RouteProblem(route, mult_store(rows, counts, 2, minor_cn, 1), None))
    return problems


def test_incremental_ess_fraction_uses_only_finite_particles():
    ll = np.array([-np.inf, -12., -7., -5., -1., 0.])
    beta = 0.2
    for fraction in (0.55, 0.8, 0.9):
        power = route_smc_numba._next_beta(beta, ll, fraction)
        weights = np.exp((power - beta) * ll[np.isfinite(ll)])
        ess = weights.sum() ** 2 / (weights @ weights)
        assert ess / len(weights) == pytest.approx(fraction, rel=0., abs=1e-12)
    assert route_smc_numba._next_beta(beta, ll, 0.25) == 1.0


def test_one_step_can_leave_only_one_effective_particle():
    ll = np.zeros(1024)
    for expected in (1024, 1):
        assert route_smc_numba._next_beta(0., ll, .0005) == 1.
        weights = np.exp(ll)
        assert weights.sum() ** 2 / (weights @ weights) == expected
        ll[1:] = -1000.


def test_tempering_limit_allows_the_last_stage_and_stops_each_population(monkeypatch):
    alt = np.array([10] * 6 + [20] * 4)
    segment = Segment(pd.DataFrame(dict(
        Segment_ID='s', Chromosome='1', Segment_Start=0, Segment_End=100, Major_CN=2, Minor_CN=0,
        Tumor_Alt_Count=alt, Tumor_Ref_Count=30 - alt,
    )), None, 2/3, 'XX')
    route, = RouteClassifier(2, 0, False, 'No_WGD', rng=np.random.default_rng(123)).routes.values()
    ordinary = RouteProblem(route, segment.multiplicity_probabilities, None)
    pool = _PooledWGD([ordinary])

    def run(problem):
        return route_smc.sample_population(problem, 64, np.random.default_rng(123))

    limit = route_smc_numba._MAX_STAGES
    for problem, label in ((ordinary, 'route .* in segment s'), (pool, 'pooled WGD population 1')):
        monkeypatch.setattr(route_smc_numba, '_MAX_STAGES', limit)
        expected = run(problem)
        monkeypatch.setattr(route_smc_numba, '_MAX_STAGES', 3)
        for original, capped in zip(expected, run(problem), strict=True):
            np.testing.assert_array_equal(original, capped)
        monkeypatch.setattr(route_smc_numba, '_MAX_STAGES', 2)
        with pytest.raises(route_smc_numba.TemperingLimitError, match=rf'{label} .*2 stages.*ess_fraction=0.8'):
            run(problem)

    futures = []

    class RecordingPool(ThreadPoolExecutor):
        def submit(self, *args, **kwargs):
            future = super().submit(*args, **kwargs)
            futures.append(future)
            return future

    with RecordingPool(2) as executor:
        with pytest.raises(route_smc_numba.TemperingLimitError, match='pooled WGD population .*2 stages'):
            route_smc_numba.sample_pooled_wgd_batch_compiled(
                pool, route_smc.compiled_target(pool), 64,
                [np.random.default_rng(123), np.random.default_rng(124)],
                route_smc.UnresolvedRouteFitError, executor=executor,
            )
        assert futures and all(future.done() for future in futures)


def test_ess_fraction_is_per_fit_for_routes_and_pooled_wgd():
    classes = pooled_classes()
    for problem in (classes[0], _PooledWGD(classes)):
        def run(**settings):
            return route_smc.sample_population(problem, 64, np.random.default_rng(137), **settings)

        default = run()
        changed = run(ess_fraction=0.6)
        assert changed[0] != default[0]
        for original, explicit in zip(default, run(ess_fraction=0.8), strict=True):
            np.testing.assert_array_equal(original, explicit)


def pooled_reference(priors, nodes):
    """Integrate each class separately and apply the common clock prior once."""
    from scipy.optimize import brentq
    from scipy.special import roots_legendre

    x, weights = roots_legendre(nodes)
    weights *= .5

    def transform(u, prior):
        return np.sin(np.pi / 2 * u)**2 if prior == "jeffreys" else u

    q = transform((x + 1) / 2, priors.subclonal_mass_prior)

    def integral(upper, moment=None):
        limit = (2 / np.pi * np.arcsin(np.sqrt(upper))
                 if priors.wgd_timing_prior == "jeffreys" else upper)
        t = transform(limit * (x[:, None] + 1) / 2, priors.wgd_timing_prior)
        product = np.ones(nodes)
        for minor, (a, b, c) in enumerate(((9, 6, 3), (7, 4, 4))):
            double = (1 - q) * t / (2 + minor - t)
            single = 1 - q - double
            # The three fixture rows have 6 on the diagonal and 1 elsewhere.
            joint = ((1 + 5 * single) / 8)**a * ((1 + 5 * double) / 8)**b * ((1 + 5 * q) / 8)**c
            product *= joint @ (weights * q if moment == minor else weights)
        return limit * (weights @ product)

    z = integral(1.)
    dates = [brentq(lambda t: integral(t) / z - p, 0., 1., xtol=1e-14) for p in (.05, .5, .95)]
    means = [integral(1., minor) / z for minor in (0, 1)]
    return np.array([*dates, *means, np.log(z)])


@pytest.mark.parametrize("priors", [
    Priors(), Priors(gain_timing_prior="jeffreys", subclonal_mass_prior="jeffreys"),
    Priors(wgd_timing_prior="jeffreys"),
    Priors(wgd_timing_prior="jeffreys", subclonal_mass_prior="jeffreys", subclone_split_prior="jeffreys"),
])
def test_pooled_wgd_matches_quadrature(priors):
    reference = pooled_reference(priors, 48)
    np.testing.assert_allclose(reference, pooled_reference(priors, 96), atol=1e-12, rtol=0.)
    if priors.wgd_timing_prior == priors.subclonal_mass_prior == "jeffreys":
        assert reference[0] == pytest.approx(.1527415854, abs=1e-10)
    posterior, class_shares = fit_pooled_wgd(pooled_classes(priors), np.random.default_rng(804))
    # Timing density varies across the posterior. Compare empirical probabilities
    # at fixed reference dates using four Monte Carlo standard errors. Across
    # 256 joint-Jeffreys fits the observed SDs were .00504, .01138 and .00464.
    probs = np.array([.05, .5, .95])
    observed = (posterior.draws[:, None] <= reference[:3]).mean(axis=0)
    scale = np.maximum(np.sqrt(probs * (1 - probs) / len(posterior.draws)), [.0051, .0114, .0047])
    assert np.all(np.abs(observed - probs) <= 4 * scale), observed
    for block, mean in zip(class_shares, reference[3:5], strict=True):
        assert block[:, 1].mean() == pytest.approx(mean, abs=.015)


@pytest.mark.parametrize("ancestors", [32, 64., True])
def test_ancestor_budget(ancestors):
    problem = pooled_classes()[0]
    with pytest.raises(ValueError, match="ancestors"):
        route_smc.sample_population(problem, ancestors, np.random.default_rng(23))
