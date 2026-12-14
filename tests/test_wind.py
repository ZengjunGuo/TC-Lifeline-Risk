"""Marine wind, gust reference and directional land exposure."""

import math

import numpy as np
import pytest

from tclifeline.hazard import wind


def radial_profile(vmax, outer, coriolis, *options):
    """Return a piecewise linear profile with the C15 Python output order."""
    assert outer == 900_000 and coriolis > 0
    assert options == (0, 0.0015, 0.002, 0, 1, 0, 0.15)
    return [0, 50_000, 300_000], [0, vmax, 8], 120_000, 20, 50_000


def test_outer_boundary():
    """Read radius of maximum wind from the fifth output and close at zero."""
    r, v, rmax = wind.c15_profile(radial_profile, 45, 900_000, -20)
    assert rmax == 50_000
    assert r[-1] == 900_000 and v[-1] == 0
    with pytest.raises(ValueError):
        wind.c15_profile(radial_profile, 45, 900_000, 0)


def test_wind_field():
    """Match both hemispheres across the date line from the production program."""
    args = ([179, -178], [45, 37], [6, 7], [-1, 2], 900_000)
    north = wind.wind_field(radial_profile, [20, 20.25], *args, [20, 20.3, 20.25], [179, -179.9, -178])
    south = wind.wind_field(radial_profile, [-20, -20.25], *args, [-20, -20.3, -20.25], [179, -179.9, -178])
    np.testing.assert_array_equal(north.active, [[True, True, False], [False, True, True]])
    np.testing.assert_allclose(north.peak_ms, [3.3455193042755127, 34.5447883605957, 4.0040602684021])
    np.testing.assert_allclose(south.peak_ms, [3.3455193042755127, 35.630096435546875, 4.0040602684021])
    np.testing.assert_allclose(north.u_ms[:, 1], [-6.281582355499268, 2.8000826835632324])
    np.testing.assert_allclose(south.v_ms[:, 1], [-35.002532958984375, 19.514122009277344])
    assert np.isnan(north.speed_ms[0, 2])


def test_hemisphere_tie():
    """At the eye only the translated background remains, with northern rotation on a tie."""
    field = wind.wind_field(radial_profile, [-1, 1], [0, 0], [30, 32], [10, 10], [0, 0],
                            900_000, [-1, 1], [0, 0])
    assert field.speed_ms[0, 0] == pytest.approx(5.5)
    assert field.v_ms[0, 0] == pytest.approx(5.5 * math.sin(math.radians(20)))


def test_companion():
    """Match the production program's wind at constant normalized momentum."""
    v = wind.companion_wind([0, 50_000, 100_000, 300_000], [0, 45, 37.6, 8], 50_000, 45, -5e-5)
    np.testing.assert_allclose(v, [0, 45, 39.016216216216215, 15.081081081081079], rtol=1e-14)


def test_dem_centers():
    """Points sharing a native cell share the center, including the leading boundary."""
    x, y = wind.dem_centers([4, 4.9, 5], [7, 6.1, 6], (4, 1, 0, 7, 0, -1))
    np.testing.assert_array_equal(x, [4.5, 4.5, 5.5])
    np.testing.assert_array_equal(y, [6.5, 6.5, 5.5])


def test_native_boundary():
    """Match the production program on the leading edge of an arc-second DEM cell."""
    origin = (-115, 1 / 3600, 0, 30, 0, -1 / 3600)
    assert wind.dem_centers(-115, 30, origin) == (-114.99986111111112, 29.999861111111112)


def test_wind_cell():
    """Match the production program's periodic grid and half-cell ties."""
    cells = wind.wind_cell([0.025, -0.025, 0.075], [-179.995, 179.995, 0.019])
    np.testing.assert_array_equal(cells, [[0, 0, 1], [-3600, -3600, 0]])


def test_open_gust():
    """Match the production program's marine-to-open gust conversion."""
    assert wind.OPEN_GUST == pytest.approx(1.0864796423604228, rel=1e-15)
    assert wind.MEAN_RATIO == pytest.approx(40**0.0706 * math.log(500) / math.log(20_000))


def test_terrain_table():
    """Recover the 10 m cyclonic entries of Yang et al. (2014), Table 3.4."""
    values = wind.terrain_multiplier([0.002, 0.02, 0.08, 1.0, 2.0])
    np.testing.assert_allclose(values, [1.028, 0.973, 0.940, 0.879, 0.863], atol=0.000775)
    assert values[1] == pytest.approx(0.9725)
    with pytest.raises(ValueError):
        wind.terrain_multiplier(0.001)


def test_hill_profile():
    """Match the production program's profile center, missing direction and flat terrain."""
    profiles = np.zeros((1, 8, 401))
    profiles[0, 1] = np.maximum(0, 100 - np.abs(np.arange(401) - 200) * 5)
    profiles[0, 2, 0] = np.nan

    def supplied_kernel(line, spacing):
        """Return the center value recorded from the external hill model."""
        assert spacing == 30 and line[200] == 100
        output = np.ones((401, 1))
        output[200] = 1.242130750605327
        return output

    mt = wind.hill_factors(profiles, supplied_kernel)
    np.testing.assert_allclose(mt[0, :3], [1, 1.1800242130750607, np.nan], rtol=1e-14)
    np.testing.assert_allclose(wind.adjust_hill([1, 1.2, 1.39, 1.4, 1.7]), [1, 1.14, 1.3205, 1.26, 1.53])


def test_directional_fetch():
    """Match mixed surfaces and missing-class bounds from the production program."""
    codes = np.zeros((1, 8, 2), int)
    codes[0, :3] = [[80, 111], [30, 121], [0, 50]]
    hill = np.ones((1, 8))
    hill[0, 3] = np.nan
    lengths = np.full_like(codes, 500)
    mapped, bounds = wind.land_factors(codes, lengths, hill, {30: 0.03, 50: 0.5})
    np.testing.assert_allclose(mapped[:, 0, 0], [0.9257783248807595, 0.9532783248807595], rtol=1e-14)
    np.testing.assert_allclose(mapped[:, 0, 1], 0.9511008406144498, rtol=1e-14)
    np.testing.assert_allclose(bounds[:, 0, 2], [0.879056649761519, 0.961556649761519], rtol=1e-14)
    assert np.isnan(mapped[:, 0, 2]).all() and np.isnan(bounds[:, 0, 3]).all()
    with pytest.raises(ValueError):
        wind.land_factors(codes, lengths - 1, hill, {30: 0.03, 50: 0.5})


def test_direction_before_maximum():
    """Match mapped, identified and bounded gusts from the production program."""
    speed = np.array([[40, 20, 10, 24, np.nan], [33, 18, 45, 20, np.nan], [28, 70, 30, np.nan, np.nan]])
    u = np.array([np.zeros(5), -speed[1], speed[2]])
    v = np.array([-speed[0], np.zeros(5), np.zeros(5)])
    field = wind.Wind(speed, u, v, np.isfinite(speed))
    low = np.ones((5, 8))
    low[0, 2] = 1.4
    low[1:, 2] = np.nan
    factors = np.stack([low, low * 1.1])
    bounds = np.where(np.isfinite(factors), factors, np.array([0.9, 1.2])[:, None, None])
    bounds[:, 3, 2] = np.nan
    result = wind.gust_peaks(field, factors, bounds)
    np.testing.assert_allclose(result.peak_ms[0], [50.19535947705153, 76.0535749652296, np.nan, np.nan, np.nan])
    np.testing.assert_allclose(result.bounded_ms[:, 2], [44.002425515597125, 58.66990068746283])
    np.testing.assert_allclose(result.supported_ms[:, 3], [26.075511416650148, 28.683062558315164])
    assert np.isnan(result.bounded_ms[:, 3:]).all()
    assert np.isnan(wind.gust_peaks(field, factors).peak_ms[:, 1:]).all()


def test_incoming_sectors():
    """Eight incoming compass directions select eight distinct factors."""
    theta = np.deg2rad(np.arange(8) * 45)[None, :]
    field = wind.Wind(np.ones_like(theta), -np.sin(theta), -np.cos(theta), np.ones_like(theta, bool))
    values = np.arange(8) * 0.01 + 1
    result = wind.gust_peaks(field, np.broadcast_to(values, (2, 8, 8)))
    np.testing.assert_allclose(result.peak_ms[0], wind.OPEN_GUST * values)


def test_invalid_wind():
    """Reject missing active wind or an inconsistent magnitude."""
    for speed in (np.nan, 10):
        field = wind.Wind([[speed]], [[2]], [[0]], [[True]])
        with pytest.raises(ValueError):
            wind.gust_peaks(field, np.ones((2, 1, 8)))
