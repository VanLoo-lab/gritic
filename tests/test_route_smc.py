"""The compiled SMC sampler against answers computed another way."""
import numpy as np
import pytest
from scipy.special import logsumexp

from gritic import route_smc, route_smc_numba
from gritic.gritictimer import RouteClassifier
from gritic.route_geometry import EmpiricalWGD, RouteProblem
from gritic.wgd_posterior import fit_pooled_wgd
from tests.smc_stores import favouring, mult_store


def route_problem(copy_number, route_id, store, alpha, wgd):
    routes = RouteClassifier(*copy_number, True, "Default", rng=np.random.default_rng(93)).routes
    route, = [r for r in routes.values() if route_id is None or r.short_id == route_id]
    return RouteProblem(route, store, alpha, wgd)


def brute_force(problem, rng, draws=400_000):
    """Evidence and posterior means by weighting prior draws at each WGD time."""
    log_z, gains, shares = [], [], []
    for time in problem.wgd_values:
        single = RouteProblem(problem.route, problem.mult_probabilities, problem.alpha, np.array([time]))
        particle_gains, wgd, particle_shares = single.draw_prior(draws, rng)
        ll = single.log_likelihood(particle_gains, wgd, particle_shares)
        weights = np.exp(ll - logsumexp(ll))
        log_z.append(logsumexp(ll) - np.log(draws))
        gains.append(weights @ particle_gains)
        shares.append(weights @ particle_shares)
    joint = np.log(problem.wgd_probs) + log_z
    atoms = np.exp(joint - logsumexp(joint))
    return logsumexp(joint), atoms, atoms @ gains, atoms @ shares


def test_route_posterior_matches_brute_force():
    # One gain is tied to each side of WGD, a third can fall on either side, the
    # three WGD times have unequal masses and a subclone share is unknown.
    rows = np.ones((5, 5)) + 7 * np.eye(5)
    store = mult_store(rows, [6, 3, 2, 2, 2], 4, 2, 1)
    atoms = EmpiricalWGD(np.repeat([.05, .4, .95], [2, 1, 7]))
    problem = route_problem((4, 2), "d0cb357ea", store, [1.8, 1.2], atoms)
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


def test_wgd_move_obeys_detailed_balance():
    # With one gain on each side, the feasible gain region at WGD time w has area
    # w * (1 - w). The move must weigh each atom's mass against that area.
    atoms = np.array([0., .005, .02, .35, .55, .55, .88, .99, 1.])
    problem = route_problem((4, 0), "6e3f333cb", favouring(1, 3, 4, 0, 1, count=3), [2., 3.], atoms)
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
    density = atom_counts * np.exp(beta * start_ll) / (feasible * (1 - feasible))
    flux = (density / density.sum())[:, None] * transition
    np.testing.assert_allclose(flux, flux.T, rtol=0, atol=.0025)


def test_wgd_move_stays_off_endpoint_times_that_pin_gains():
    problem = route_problem((4, 0), "6e3f333cb", favouring(1, 3, 4, 0, 1), [2., 3.],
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
    store = mult_store([.3, .7], [1], 2, 0, correction=[0., 1.])
    routes = RouteClassifier(2, 0, True, "Only_WGD", rng=np.random.default_rng(1)).routes
    route, = routes.values()
    problem = RouteProblem(route, store, [1.], np.repeat([0., .5], [2999, 1]))
    estimates = []
    for seed in range(1000):
        try:
            log_z, _, wgd, _ = route_smc.sample_population(problem, 64, np.random.default_rng(seed))
        except route_smc.UnresolvedRouteFitError:
            estimates.append(0.)
            continue
        np.testing.assert_array_equal(wgd, .5)
        estimates.append(np.exp(log_z))
    assert np.mean(estimates) == pytest.approx(.7 / 3000, rel=.2)


def test_unmarked_route_draws_wgd_afresh_from_the_prior():
    # Without a WGD node the reads say nothing about the WGD time, so each draw
    # must come from the empirical distribution rather than a surviving ancestor.
    routes = RouteClassifier(3, 1, True, "Default", rng=np.random.default_rng(29)).routes
    route, = [r for r in routes.values() if not r.route_tree.wgd_nodes]
    problem = RouteProblem(route, favouring(1, 20, 3, 1, count=10), [1.], np.linspace(0., 1., 5000))
    assert problem.independent_wgd
    _, gains, wgd, _ = route_smc.sample_population(problem, 4096, np.random.default_rng(4348))
    # 4,096 independent draws from 5,000 times hit about 2,800 distinct ones.
    assert len(np.unique(wgd)) > 2600
    for rows in np.array_split(np.argsort(gains[:, 0]), 4):
        assert wgd[rows].mean() == pytest.approx(.5, abs=.03)


def test_gain_pinned_by_wgd_still_lets_the_clone_share_move():
    routes = RouteClassifier(3, 1, True, "Default", rng=np.random.default_rng(125)).routes
    candidates = [RouteProblem(r, favouring(-1, 9, 3, 1, 1, count=3), [2., 3.], [0.]) for r in routes.values()]
    problem, = [p for p in candidates if p.n_gains == 1 and not p.free_gains([0.]).any()]
    log_z, gains, wgd, shares = route_smc.sample_population(problem, 512, np.random.default_rng(251400))
    # The subclone share s has prior Beta(3, 2) and likelihood ((1 + 9s) / 13) ** 3.
    s = (np.arange(20000) + .5) / 20000
    density = s**2 * (1 - s) * ((1 + 9 * s) / 13)**3 * 12
    assert np.exp(log_z) == pytest.approx(density.mean(), rel=.1)
    assert shares[:, 1].mean() == pytest.approx(s @ density / density.sum(), abs=.025)
    assert np.unique(shares[:, 1]).size > 300
    np.testing.assert_array_equal(gains, 0.)
    np.testing.assert_array_equal(wgd, 0.)


def pooled_classes():
    problems = []
    for minor_cn, rows, counts in ((0, [[6, 1, 1], [1, 6, 1], [1, 1, 6]], [9, 6, 3]),
                                   (1, [[6, 1, 1], [1, 6, 1], [1, 1, 6]], [7, 4, 4])):
        routes = RouteClassifier(2, minor_cn, False, "No_WGD", rng=np.random.default_rng(1)).routes
        route, = routes.values()
        problems.append(RouteProblem(route, mult_store(rows, counts, 2, minor_cn, 1), [1.8, 1.2], None))
    return problems


def test_pooled_wgd_matches_quadrature():
    # Two classes share one duplication time and each has its own subclone share.
    problems = pooled_classes()
    times = (np.arange(1000) + .5) / 1000
    s = (np.arange(300) + .5) / 300
    shares = np.column_stack((1 - s, s))
    log_prior = np.log(s) * .2 + np.log1p(-s) * .8  # Beta(1.2, 1.8)
    log_time, share_means = 0., []
    for problem in problems:
        grid_times = np.repeat(times, len(s))[:, None]
        ll = problem.log_likelihood(grid_times, np.full(len(grid_times), np.nan), np.tile(shares, (len(times), 1)))
        joint = ll.reshape(len(times), len(s)) + log_prior
        log_time = log_time + logsumexp(joint, axis=1)
        share_means.append(np.exp(joint - logsumexp(joint, axis=1, keepdims=True)) @ s)
    density = np.exp(log_time - logsumexp(log_time))
    cdf = np.cumsum(density) - density / 2

    posterior, class_shares = fit_pooled_wgd(problems, np.random.default_rng(804))
    probs = [.05, .5, .95]
    np.testing.assert_allclose(posterior.quantile(probs), np.interp(probs, cdf, times), atol=.015)
    for block, conditional_mean in zip(class_shares, share_means, strict=True):
        assert block[:, 1].mean() == pytest.approx(density @ conditional_mean, abs=.015)


@pytest.mark.parametrize("ancestors", [32, 64., True])
def test_ancestor_budget(ancestors):
    problem = pooled_classes()[0]
    with pytest.raises(ValueError, match="ancestors"):
        route_smc.sample_population(problem, ancestors, np.random.default_rng(23))
