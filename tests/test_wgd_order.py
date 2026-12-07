import numpy as np
import pytest

from gritic.timingio import validate_timing_ranks
from gritic.wgd_order import timing_ranks


def test_equal_dates_respect_gain_and_wgd_ancestry_in_any_column_order():
    dates = np.full((512, 4), .5)
    clocks = np.full(len(dates), .5)
    # Gain 2 precedes gain 0, gain 0 precedes WGD, and WGD precedes gain 3.
    # Gain 1 can occur on either side of WGD.
    def draw(seed):
        return timing_ranks(dates, clocks, [True, False, True, False], [False, False, False, True],
                            np.random.default_rng(seed), gain_parents=[2, -1, -1, -1])

    ranks, wgd = draw(323)
    validate_timing_ranks(ranks, wgd, dates, clocks)
    assert np.all((ranks[:, 2] < ranks[:, 0]) & (ranks[:, 0] < wgd) & (wgd < ranks[:, 3]))
    assert set(ranks[:, 1] < wgd) == {False, True}
    np.testing.assert_array_equal(draw(323)[0], ranks)
    assert not np.array_equal(draw(324)[0], ranks)


def test_distinct_times_and_forced_ties_use_no_random_draws():
    dates = np.array([np.nextafter(.5, 1.), .5, np.nextafter(.5, 0.)])
    ranks, wgd = timing_ranks(dates, .5, [False, True, False], [False] * 3, object())
    np.testing.assert_equal(ranks, [4, 2, 1])
    assert wgd == 3


def test_non_wgd_gain_tie_is_a_fair_coin():
    dates, clocks = np.ones((4000, 2)), np.full(4000, np.nan)
    ranks, wgd = timing_ranks(dates, clocks, [False]*2, [False]*2, np.random.default_rng(4))
    validate_timing_ranks(ranks, wgd, dates, clocks)
    assert abs(np.mean(ranks[:, 0] < ranks[:, 1]) - .5) < .03
    assert not np.any(wgd)


@pytest.mark.parametrize('fixed_pre', [True, False])
def test_free_tied_gain_has_fair_wgd_coin_beside_a_forced_route_event(fixed_pre):
    dates = np.full((4000, 3), .5)
    clocks = np.full(len(dates), .5)
    # Gain 0 is fixed by a marker, whereas gains 1 and 2 are an unrelated
    # parent and child. Counting all currently eligible events would bias
    # their side of WGD when gain 0 has to happen before or after it.
    ranks, wgd = timing_ranks(dates, clocks, [fixed_pre, False, False], [not fixed_pre, False, False],
                              np.random.default_rng(45), gain_parents=[-1, -1, 1])
    assert np.all((ranks[:, 0] < wgd) == fixed_pre)
    assert np.all(ranks[:, 1] < ranks[:, 2])
    for gain in (1, 2):
        assert abs(np.mean(ranks[:, gain] < wgd) - .5) < .03


def test_tied_gain_only_subtrees_are_ordered_fairly_regardless_of_size():
    dates = np.full((4000, 3), .25)
    ranks, _ = timing_ranks(dates, np.nan, [False]*3, [False]*3,
                            np.random.default_rng(321), gain_parents=[-1, 0, -1])
    assert np.all(ranks[:, 0] < ranks[:, 1])
    for relative in (0, 1):
        assert abs(np.mean(ranks[:, relative] < ranks[:, 2]) - .5) < .03


@pytest.mark.parametrize(('gain', 'wgd'), [(np.nan, .5), (np.inf, np.nan), (.2, np.inf), (.2, -np.inf)])
def test_nonfinite_dates_cannot_supply_a_valid_rank(gain, wgd):
    with pytest.raises(ValueError, match='finite'):
        validate_timing_ranks(np.array([[1]]), np.array([2 if np.isfinite(wgd) else 0]),
                              np.array([[gain]]), np.array([wgd]))


@pytest.mark.parametrize(('ranks', 'clock_rank'), [([[1, 1]], [2]), ([[2, 1]], [3]), ([[1, 3]], [0])])
def test_rejects_duplicate_out_of_order_and_missing_ranks(ranks, clock_rank):
    with pytest.raises(ValueError, match='WGD_Rank'):
        validate_timing_ranks(np.array(ranks), np.array(clock_rank), np.array([[.2, .8]]), np.array([.5]))
