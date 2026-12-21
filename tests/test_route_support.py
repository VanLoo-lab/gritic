"""Detection support and endpoint route fits."""
import numpy as np
import pytest

from gritic import route_smc
from gritic.gritictimer import RouteClassifier
from gritic.route_geometry import RouteProblem
from gritic.wgd_posterior import fit_pooled_wgd
from tests.smc_stores import mult_store


def store_with_detection(tails):
    return mult_store([0., 1., 0.], [1], 3, 0, tails=tails)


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
    assert not RouteProblem(route, store, [0., .35]).has_empty_detection_support()
    store = mult_store([0., .5, 0., .5], [1], 3, 0, 1, tails=[0., 1., 0., .1])
    assert not RouteProblem(route, store, [0.]).has_empty_detection_support()


@pytest.mark.parametrize('only_denominator', [True, False])
def test_every_row_needs_support_on_one_clock_slice(only_denominator):
    # The endpoints of this WGD route put all mass on multiplicities one
    # and two respectively. Neither endpoint supports both rows.
    route, = RouteClassifier(2, 0, True, "Only_WGD").routes.values()
    reads = np.full((2, 2), .5) if only_denominator else np.eye(2)
    tails = np.eye(2) if only_denominator else np.ones((2, 2))
    store = mult_store(reads, [1, 2], 2, 0, tails=tails, depth_weights=[1, 2])
    assert RouteProblem(route, store, [0., 1.]).has_empty_detection_support()
    assert not RouteProblem(route, store, [0., .5, 1.]).has_empty_detection_support()


def test_pooled_wgd_rejects_an_unsupported_class():
    route, = RouteClassifier(2, 0, False, 'No_WGD').routes.values()
    valid = RouteProblem(route, mult_store([.3, .7], [1], 2, 0), None)
    bad = RouteProblem(route, mult_store([.3, .7], [1], 2, 0, tails=[0., 0.]), None)
    with pytest.raises(ValueError, match="Pooled WGD.*zero"):
        fit_pooled_wgd([valid, bad], np.random.default_rng(23))


def test_unresolved_sampled_route_stops_segment_without_normalizing():
    # Only multiplicity two is detectable, and only at a WGD time so rare that no
    # prior draw reaches it.
    store = mult_store([.3, .7], [1], 2, 0, tails=[0., 1.], segment_id='unknown-support')
    fitted = RouteClassifier(2, 0, True, 'Only_WGD', rng=np.random.default_rng(785))
    with pytest.raises(route_smc.UnresolvedRouteFitError, match='in segment unknown-support') as exc:
        fitted.fit_routes(store, None, np.repeat([0., .5], [10**6, 1]))
    assert exc.value.route.inference_method == 'Unresolved_Fit'
    assert exc.value.route.log_evidence is None
    assert fitted.route_probabilities == {}
