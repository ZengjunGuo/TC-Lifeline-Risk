"""Power-grid fragility, failure masks and population accounting."""

import sys
from types import SimpleNamespace
from unittest.mock import MagicMock, call

import numpy as np
import pytest

from tclifeline.impact import outage


def test_regional_gate():
    """Production program selections for interior centroid winds at and above the cutoff."""
    assert not outage.wind_selected([])
    assert not outage.wind_selected([30])
    assert outage.wind_selected([30.01])


def test_fragility_curves():
    """Production program probabilities at calm, onset, intermediate and collapse speeds."""
    line, tower = outage.failure_probabilities([0, 30, 40, 45, 59.999, 60, 80])
    np.testing.assert_allclose(
        line, [0, 0, 0.2599012354571426, 0.41418020107272024, 0.9998594371531531, 1, 1],
        rtol=1e-14,
    )
    np.testing.assert_allclose(
        tower, [0.0003185826239431542, 0.006358208378070613, 0.01708689946398698,
                0.027846619213788504, 0.11323280191021409, 0.11324277592101167, 0.475],
        rtol=1e-14,
    )


def test_sparse_draws():
    """Production program draws for two component types and six directed edges."""
    wind = [0, 30, 40, 45, 59.999, 60, 65, 80, 90, 100, 110, 120]
    line, tower = outage.sample_failures(wind)
    np.testing.assert_array_equal(line, [0, 0, 1, 0, 1, 1, 1, 1, 1, 1, 1, 1])
    np.testing.assert_array_equal(tower, [0, 0, 0, 0, 0, 0, 0, 1, 0, 1, 1, 1])
    failed, line_m, tower_m = outage.edge_failures([0, 0, 0, 1, 1, 1, 2, 2, 3, 3, 4, 4], line, tower, 6)
    np.testing.assert_array_equal(failed, [0, 1, 1, 1, 1, 0])
    np.testing.assert_array_equal(line_m, [500, 1000, 1000, 1000, 1000, 0])
    np.testing.assert_array_equal(tower_m, [0, 0, 500, 500, 1000, 0])


def test_component_lengths_are_separate():
    failed, _, _ = outage.edge_failures([0, 0, 1, 1], [1, 0, 0, 0], [0, 1, 1, 1], 2)
    np.testing.assert_array_equal(failed, [False, True])


def test_inventory_cell():
    """Production program point depths on a two-by-two raster with two points outside."""
    coords = [[1, .5], [1.9, 1.5], [2, 1], [-.1, .5], [0, .3], [.5, 1.95]]
    raster = [[0, 1.2192], [1.2, 3]]
    depth = outage.station_depths(raster, coords)
    np.testing.assert_array_equal(depth, [1.2192, 3, np.nan, np.nan, 0, 1.2])
    assert np.isnan(outage.station_depths(raster, coords[:1], supported=False)[0])


def test_overlapping_domains():
    """Production program failure states for complete, conflicting and incomplete observations."""
    missing = [np.nan, np.nan]
    event = [[[1.2192, 1.3], [1, 1.5], [0, 0], [2, 3], missing],
             [[1.5, 1.7], [1, 2], [1.2192, 2], missing, missing]]
    background = np.zeros_like(event)
    background[:, 0] = [1, 1.3]
    background[:, 3] = [1.2192, 1.2192]
    ev, bg, known = outage.station_failures(event, background)
    np.testing.assert_array_equal(known, [1, 1, 0, 1, 0])
    np.testing.assert_array_equal(ev, [[1, 1], [0, 1], [0, 0], [1, 1], [0, 0]])
    np.testing.assert_array_equal(bg, [[0, 1], [0, 0], [0, 0], [1, 1], [0, 0]])


def test_station_linkage():
    graph = MagicMock()
    graph._select_closest_k.return_value = (["line", "line"], ["x", "y"])
    vertex = MagicMock(index=7)
    vertex.__getitem__.return_value = "line"
    graph.graph.vs = [vertex]
    stations = {"name": ["x", "y"]}
    nodes = outage.station_nodes(graph, "lines", stations)
    graph._select_closest_k.assert_called_once_with("lines", stations, k=1, dist_thresh=np.inf, bidir=False)
    np.testing.assert_array_equal(nodes, [7, 7])


def test_cascade_interface(monkeypatch):
    graph = MagicMock()
    model = graph.return_value
    vertices, edges = model.graph.vs, model.graph.es
    vertices.__getitem__.return_value.__getitem__.return_value = [0., 1.]
    monkeypatch.setitem(sys.modules, "climada_petals.engine.networks.nw_calcs", SimpleNamespace(Graph=graph))
    supply = outage.cascade_supply("baseline", "deps", [3, 4], failed_nodes=[2, 2], failed_edges=[5])
    graph.assert_called_once_with("baseline", directed=True)
    model.cascade.assert_called_once_with("deps", initial=True, preselect=False)
    assert vertices.__getitem__.call_args_list == [call([2]), call([3, 4])]
    edges.__getitem__.assert_called_once_with([5])
    for group in (vertices, edges):
        writes = group.__getitem__.return_value.__setitem__
        writes.assert_has_calls([call("func_internal", 0), call("func_tot", 0)])
    np.testing.assert_array_equal(supply, [0, 1])


def test_incremental_outages():
    """Production program user masks and settlement estimate for two regional grids."""
    baseline, event, background = [1, 1, 1, 0, 1], [0, 0, 1, 0, 0], [1, 0, 0, 0, 1]
    np.testing.assert_array_equal(outage.newly_unserved(baseline, event), [1, 1, 0, 0, 1])
    new = outage.newly_unserved(baseline, event, background)
    np.testing.assert_array_equal(new, [1, 0, 0, 0, 1])
    assert outage.settlement_outage([12, 25], [40, 60], 1200) == 444


def test_missing_component_and_empty_grid():
    assert outage.settlement_outage([12, np.nan], [40, 0], 1200) == 360
    assert np.isnan(outage.settlement_outage([12, np.nan], [40, 60], 1200))
    assert np.isnan(outage.settlement_outage([0], [0], 1200))


def test_invalid_inputs():
    for wind in ([-1], [np.inf], [np.nan]):
        with pytest.raises(ValueError):
            outage.failure_probabilities(wind)
    with pytest.raises(ValueError):
        outage.edge_failures([0, 2], [0, 1], [1, 1], 2)
    with pytest.raises(ValueError):
        outage.station_failures([[[2, 1]]], [[[0, 0]]])
    with pytest.raises(ValueError):
        outage.settlement_outage([11], [10], 1200)
