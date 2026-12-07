"""Detection support, independent prior retries and endpoint route fits."""
from types import SimpleNamespace

import numpy as np
import pytest

from gritic import route_smc
from gritic.gritictimer import RouteClassifier
from gritic.route_geometry import RouteProblem
from gritic.sampletools import MultProbabilityStore


def store_with_detection(corrections):
    def unphased(value):
        return dict(All=value, Non_Phased=value, Major=None, Minor=None)

    return MultProbabilityStore(unphased([[.2, .6, .2]]), unphased(corrections),
                               unphased([1]), major_cn=3, minor_cn=0, n_subclones=0)


def classifier():
    return RouteClassifier(3, 0, True, 'Default', rng=np.random.default_rng(785))


@pytest.mark.parametrize(('clock', 'impossible'), [(0., 'f0c23f76e'), (1., 'a6f61a754')])
def test_impossible_route_preserves_viable_siblings_and_archive(clock, impossible):
    store = store_with_detection([0., 1., 0.])
    fitted = classifier()
    fitted.fit_routes(store, None, [clock])
    route = next(r for r in fitted.routes.values() if r.short_id == impossible)
    assert route.inference_method == 'Zero_Support'
    assert route.log_evidence == -np.inf and fitted.route_probabilities[route.route_id] == 0
    assert route.node_timing is None
    table = fitted.get_route_table()
    assert impossible not in set(table.Route)
    np.testing.assert_allclose(table.Probability, [.5, .5])
    assert set(fitted.get_timing_table().Route) == set(table.Route)
    assert fitted.get_timing_dict(dict(zip(table.Route, table.Probability))).keys() == set(table.Route)


@pytest.mark.parametrize('clock', [0., 1.])
def test_all_routes_provably_impossible(clock):
    fitted = classifier()
    with pytest.raises(ValueError, match='All routes have zero'):
        fitted.fit_routes(store_with_detection([0., 0., 0.]), None, [clock])
    assert all(route.inference_method == 'Zero_Support' for route in fitted.routes.values())


def test_detectable_subclones_and_interior_clock_retain_support():
    route = next(r for r in classifier().routes.values() if r.short_id == 'f0c23f76e')
    store = store_with_detection([0., 1., 0.])
    assert not RouteProblem(route, store, [1.], [0., .35]).has_empty_detection_support()
    def unphased(value):
        return dict(All=value, Non_Phased=value, Major=None, Minor=None)

    store = MultProbabilityStore(unphased([[.1, .5, .2, .2]]), unphased([0., 1., 0., .1]),
                                 unphased([1]), major_cn=3, minor_cn=0, n_subclones=1)
    assert not RouteProblem(route, store, [1., 1.], [0.]).has_empty_detection_support()


@pytest.mark.parametrize('clock', [0., 1.])
def test_unresolved_sampled_route_stops_segment_without_normalizing(clock):
    opaque = SimpleNamespace(use_major=False, use_minor=False, segment_id='unknown-support',
                             evaluate_likelihood_array=lambda states: np.full(len(states), -np.inf))
    fitted = classifier()
    with pytest.raises(route_smc.UnresolvedRouteFitError, match='in segment unknown-support') as exc:
        fitted.fit_routes(opaque, None, [clock])
    assert exc.value.route.inference_method == 'Unresolved_Fit'
    assert exc.value.route.log_evidence is None
    assert fitted.route_probabilities == {}


@pytest.mark.parametrize('clock', [0., 1.])
@pytest.mark.parametrize('retry_hits', [0, 10])
def test_prior_support_retry_accounts_for_empty_batch(monkeypatch, clock, retry_hits):
    # Script a narrow-support likelihood missed by the regular initialization.
    # Only the independent expansion of its second half can find support.
    sizes = []
    def draw_prior(n, rng):
        successes = retry_hits if sizes else 0
        sizes.append(n)
        gains = np.zeros((n, 1))
        gains[:successes] = 1.
        return gains, np.full(n, np.nan), np.ones((n, 1))

    problem = SimpleNamespace(draw_prior=draw_prior, route=SimpleNamespace(short_id='test-route'),
                              independent_wgd=False, wgd_values=[clock],
                              log_likelihood=lambda g, w, s: np.where(g[:, 0] > 0., -3., -np.inf))
    def stage(problem, population, weights, beta, ancestors, rng):
        return tuple(array[weights > 0] for array in population)

    monkeypatch.setattr(route_smc, '_stage', stage)
    if retry_hits:
        logz, gains, _, _ = route_smc.sample_population(problem, 64, np.random.default_rng(793))
        np.testing.assert_allclose(logz, -3. + np.log(.5 * retry_hits / 4096))
        np.testing.assert_equal(gains, np.ones((retry_hits, 1)))
    else:
        with pytest.raises(route_smc.UnresolvedRouteFitError, match=f'test-route at WGD time {clock:g}') as exc:
            route_smc.sample_population(problem, 64, np.random.default_rng(793))
        assert exc.value.status == 'Unresolved_Fit'
    assert sizes == [1024, 3584]
