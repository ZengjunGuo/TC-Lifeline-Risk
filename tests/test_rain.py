"""Hourly storm rainfall, native-grid support and selection for water depth simulation."""

import sys
from types import SimpleNamespace

import numpy as np
import pytest

from tclifeline.hazard import rain


def test_track_motion_and_shear():
    """Production program translation and shear from a five-hour synthetic track."""
    lat = np.full(5, 20.)
    u, v = rain.translation_knots(lat, [110, 110.05, 110.1, 110.15, 110.2])
    np.testing.assert_allclose(u, 2.819077862356764, rtol=1e-12)
    np.testing.assert_array_equal(v, np.zeros(5))
    east, north = rain.shear(u, v, [1, 2, 3, 2, 1], [1, 0, -1, 0, 0], lat, 20)
    np.testing.assert_allclose(east, [2.2512947237287873, -2.748705276269152, -7.748705276267917,
                                      -2.748705276267091, 2.251294723732909], rtol=1e-13)
    np.testing.assert_allclose(north, [-12.047694655894313, -7.047694655894314, -2.047694655894314,
                                       -7.047694655894314, -7.047694655894314], rtol=1e-13)


def test_longitude_crossing_and_drift():
    east, _ = rain.translation_knots([0] * 4, [178, 179, -180, -179])
    np.testing.assert_allclose(east, 60)
    _, north = rain.shear(0, 0, 0, 0, -60, -20)
    assert north == pytest.approx(3.75)


def test_humidity_adapter():
    """Production program mixing ratio used as the supplied humidity routine's first output."""
    def moisture(temp, knots):
        np.testing.assert_array_equal(temp, [271])
        np.testing.assert_allclose(knots, [35 * 3600 / 1852])
        return [0.014758165401457737], [0.005]

    np.testing.assert_array_equal(rain.warm_core_ratio(moisture, [271], [35]), [0.014758165401457737])
    with pytest.raises(ValueError):
        rain.warm_core_ratio(moisture, [100], [35])


def test_foreground_cap():
    """Production program rates after the 7 m/s cap and 0.005 m/s subsidence."""
    rates = rain.rain_rate(.02, [-2., .005, .025, 7., 9.], 0., 0.)
    np.testing.assert_allclose(rates, [0, 0, 1.5552, 543.9312, 543.9312], rtol=1e-14)


def test_hourly_components():
    """Production program vertical velocities, mixing ratios and rates at a synthetic cell."""
    q = [0.014758165401457737, 0.015912153746627637, 0.01718539459869509,
         0.0178914788318995, 0.01658060833116258]
    dynamic = [0, 0.5856068295230337, 0.503751343968318, 0.19052300397537456, 0.25786556964974905]
    terrain = [0, -0.01709868347774967, -0.021528581009017535, -0.023651959476516073, -0.02209223914358273]
    shear = [0, -0.3666370112162231, -0.27694685870569635, -0.49653625929221556, -0.4496695694773878]
    np.testing.assert_allclose(rain.rain_rate(q, dynamic, terrain, shear),
                               [0, 12.179718960936917, 13.381797883195278, 0, 0], rtol=1e-14)


def test_c15_time_offsets_and_moving_radius(monkeypatch):
    track = {"q950": 1, "ushear": 1, "vshear": 1}
    track = type("Track", (dict,), {"sizes": {"time": 3}})(track)
    si = type("Track", (dict,), {"attrs": {"latsign": 1}})(
        vmax=SimpleNamespace(values=np.array([10, 20, 30])),
        cp=SimpleNamespace(values=np.full(3, 5e-5)),
        q950=SimpleNamespace(values=np.full(3, .02)),
    )
    r = np.tile([1., 10000., 300000., 300001.], (3, 1))
    distances = {"": r, "+": r + 2000, "-": np.maximum(r - 2000, 0), "dir": np.zeros((3, 4, 2))}

    def dynamic(state, distance, winds, cells, **options):
        assert options["min_c_drag"] == .001 and options["res_radial_m"] == 2000
        assert cells.shape == (2, 2)
        np.testing.assert_array_equal(winds["r,t"][:, 0], [0, 20, 30])
        np.testing.assert_array_equal(winds["r-,t-"][:, 0], [0, 8, 0])
        np.testing.assert_array_equal(winds["r-,t+"][:, 0], [0, 24, 0])
        return np.full((3, 2), .025)

    module = SimpleNamespace(
        _track_to_si_with_q_and_shear=lambda *a, **kw: si,
        _centr_distances=lambda *a, **kw: distances,
        _w_frict_stretch=dynamic,
        _w_topo=lambda *a, **kw: 0,
        _w_shear=lambda *a, **kw: 0,
    )
    monkeypatch.setitem(sys.modules, "climada_petals.hazard", SimpleNamespace(tc_rainfield=module))
    profiles = [([0, 10000, 500000], [0, speed, 0], 10000) for speed in [10, 20, 30]]
    field = rain.tcr_field(track, np.zeros((4, 2)), profiles, "height", "drag")
    np.testing.assert_allclose(field, np.tile([0, 1.5552, 1.5552, 0], (3, 1)))


def test_hourly_screen():
    rates = rain.retained_rain([[10, 20], [30, 40], [50, 60]], [11.99, 12, 12.01])
    np.testing.assert_array_equal(rates, [[0, 0], [30, 40], [50, 60]])


def test_domain_mean():
    """Production program hourly sum and geodesic area weighting on four cells."""
    rates = [[20, 10, 10, 5], [12, 60, 30, 5]]
    assert rain.mean_depth(rates, [1000, 3000, 4000, 2000]) == 42.2
    assert rain.mean_depth([[100]], [1000], domain_m2=2000) == 50


def test_water_depth_criteria():
    assert rain.requires_water_depth(200, 50)
    assert not rain.requires_water_depth(200.01, 100)
    assert not rain.requires_water_depth(100, 49.99)


def test_invalid_support():
    with pytest.raises(ValueError):
        rain.mean_depth([[np.nan]], [100])
    with pytest.raises(ValueError):
        rain.mean_depth([[100]], [0])
    with pytest.raises(ValueError):
        rain.retained_rain([[0, 40]], [5, 6])
    with pytest.raises(ValueError):
        rain.requires_water_depth(0, np.nan)
