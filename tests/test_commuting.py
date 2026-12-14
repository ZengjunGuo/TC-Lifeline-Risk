import numpy as np
import pytest

from tclifeline.impact import commuting as c


def network():
    edges = [("a", "b", 1, 50), ("b", "c", 1, 50), ("a", "c", 5, 25),
             ("a", "b", 1, 50), ("c", "d", 1, 25)]
    demand = [("a", "c", 5), ("a", "b", 3), ("c", "d", 2), ("a", "b", 0)]
    return c.dry_routes(edges, demand)


def test_fastest_routes_and_shares():
    """The routes, weights and blocked paths come from the production program."""
    paths, shares = network()
    assert paths == [(0, 1), (0,), (4,)]
    np.testing.assert_equal(shares, [0.5, 0.3, 0.2])
    np.testing.assert_equal(c.path_hits(paths, [1, 1, 0, 0, 0]), [True, True, False])
    with pytest.raises(ValueError):
        c.dry_routes([], [("a", "b", 1)])


def test_canopy_contact():
    gust = 151 / 3.6
    hit, unknown = c.wind_edges([0, 0, 1, 2, 3, 4, 5, 6], [3, 9, 2.9, 7, 4, 3, np.nan, 5],
                                [3, 4, 1, 7.1, 2, 1, 1, 1],
                                [gust, 50, 53, 60, gust - 0.01, 60, 60, np.nan],
                                [1, 1, 1, 1, 0, 1, 1])
    np.testing.assert_equal(np.flatnonzero(hit), [0])
    np.testing.assert_equal(np.flatnonzero(unknown), [5, 6])


def test_channel_and_domain():
    ways = c.river_only_ways([1, 1, 2, 2, 3], [30, 29, 40, 31, 10], [1, 0, 1, 0, 1])
    np.testing.assert_equal(ways, [1])
    depth = c.road_water_depths([[1, 1, 1, 1]], [1, 0, 1, 1], [1, 1, 0, 1], [0, 0, 0, 1])
    np.testing.assert_equal(depth, [[1, 0, 0, 0]])


def test_protection_and_background():
    """The edge flags and weighted person-events come from the production program."""
    depth = [[0.3, 0.1, 0, 0, 0.2], [0.3, 0.45, 0, 0, 0.4], [0.85, 0.6, 0, 0, 0.3]]
    rates = np.array([0.01, 0.04, 0.01])
    closed = c.depth_closures(depth, rates, [20, 50, 50, 20, 20])
    np.testing.assert_equal(closed, [[1, 0, 0, 0, 0], [1, 0, 0, 0, 1], [1, 1, 0, 0, 1]])
    base = np.zeros_like(closed)
    base[1, 1] = True
    _, people = c.affected(*network(), (80, 120), np.zeros_like(closed), closed, base)
    np.testing.assert_allclose(people * rates, [0.8, 2, 1])
    assert people @ rates == pytest.approx(3.8)


def test_threshold_ties_and_omissions():
    depth = [[0.30], [0.30], [0.299]]
    np.testing.assert_equal(c.depth_closures(depth, [0.02, 0.02, 0.001], [50]),
                            [[True], [False], [False]])
    assert not c.depth_closures([[1]], [0.04], [50]).any()
    assert c.depth_closures(depth, [0, 0.02, 0.001], [50])[1, 0]


def test_same_storm_union():
    wind = [0, 1, 0, 0, 0]
    rain = [1, 0, 0, 0, 0]
    share, people = c.affected(*network(), (80, 120), wind, rain, [0] * 5)
    assert (share, people) == (0.8, 80)
