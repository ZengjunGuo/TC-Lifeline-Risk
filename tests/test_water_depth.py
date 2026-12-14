from unittest.mock import Mock

import numpy as np
import pytest

from tclifeline.hazard import water_depth


def test_terrain():
    """The author configuration adjusts the DEM and burns channels only on river grids."""
    model = Mock()
    water_depth.prepare_terrain(model, "extent", "basin", 32636, rivers=True)
    model.setup_topobathy.assert_called_once_with(topobathy_fn="merit_hydro", res=100,
                                                  crs=32636, reproj_method="bilinear")
    assert model.setup_mask.call_args.kwargs["connectivity"] == 8
    assert model.setup_river_hydrography.call_args.kwargs["adjust_dem"]
    assert model.setup_river_bathymetry.call_args.kwargs["river_upa"] == 100
    model.setup_manning_roughness.assert_called_once_with(lulc_fn=None, riv_man=.03,
                                                          lnd_man=.1, sea_man=.02)


def test_solver_settings():
    """HydroMT calls specify the roughness, average moisture, boundaries and momentum controls."""
    model = Mock()
    water_depth.configure_sfincs(model, "domain", "outlets", "soil")
    model.setup_config.assert_called_once_with(alpha=.5, theta=1., advection=0, qinf=0.,
                                               huthresh=.05, dtmax=5, dtwnd=60, amprblock=1)
    model.setup_manning_roughness.assert_called_once_with(datasets_rgh=[], manning_land=.1,
                                                          manning_sea=.02, rgh_lev_land=0.)
    model.setup_cn_infiltration.assert_called_once_with(cn="soil", antecedent_moisture="avg",
                                                        reproj_method="med")
    assert model.setup_mask_bounds.call_args.kwargs["btype"] == "outflow"
    river_model = Mock()
    water_depth.configure_sfincs(river_model, "basin", "outlets", "soil", rivers=True)
    assert not river_model.setup_mask_active.call_args.kwargs["reset_mask"]
    river_model.setup_manning_roughness.assert_not_called()


def test_map_rain():
    """The distributed rain interface preserves hourly rates and axis order."""
    model = Mock()
    field = Mock(attrs={})
    model.forcing = {"precip_2d": field}
    water_depth.map_rain(model, "hourly")
    model.setup_precip_forcing_from_grid.assert_called_once_with(precip="hourly", aggregate=False)
    field.transpose.assert_called_once_with("time", "y", "x")
    assert field.attrs["units"] == "mm h-1"


def test_rain_window():
    """The production program preserves the first storm sample and appends five dry days."""
    start, storm, stop = water_depth.simulation_window("2000-01-01", "2000-01-01T02")
    assert storm - start == np.timedelta64(744, "h")
    assert stop - storm == np.timedelta64(122, "h")
    hourly = [[[7, 0]], [[5, 2]], [[0, 3]]]
    event, background = water_depth.paired_rain(hourly)
    assert event.shape == background.shape == (123, 1, 2)
    np.testing.assert_equal(event[:3], hourly)
    assert event.sum() == 17
    assert not np.any(event[3:]) and not np.any(background)


def test_runoff_threshold():
    """At CN 80 the 63.5 mm retention gives a 12.7 mm initial abstraction."""
    assert water_depth.hourly_runoff([.2 * 63.5], 80)[0] == 0
    np.testing.assert_equal(water_depth.hourly_runoff([0, 10], 255), [0., 10.])
    np.testing.assert_equal(water_depth.hourly_runoff([0, 10], 100), [0., 10.])


def test_cama_forcing():
    """Production program values for hourly runoff and single-precision CaMa-Flood inputs."""
    rain = [[5, 0, 2, 3], [35, 50, 1, 2], [12, 50, 0, 0]]
    runoff = water_depth.hourly_runoff(rain, [80, 50, 100, 255])
    np.testing.assert_allclose(runoff, [[0, 0, 2, 3], [8.20803964757709, 0, 1, 2],
                                        [6.816182142306175, 7.9836411609498645, 0, 0]], rtol=1e-15)
    event, base = water_depth.cama_forcing(runoff, [4000, 2000, 500, 1000], [1, 0, 0, 1],
                                     [3000, 6000], [.1, .2])
    np.testing.assert_equal(event, [[.4333333373069763, .699999988079071],
                                    [.2666666805744171, 6.005359649658203],
                                    [5.422427654266357, 4.744121551513672]])
    np.testing.assert_equal(base, np.array([[.1, .2]] * 3, np.float32))


def test_hourly_inflow():
    """The production program keeps negative discharge and preserves each interval volume."""
    table = water_depth.sfincs_discharge([[-2, .5], [0, 1.25], [1, 2]], [1, 0])
    np.testing.assert_equal(table, [[0, .5, -2], [3600, .5, -2], [3600, 1.25, 0],
                                    [7200, 1.25, 0], [7200, 2, 1], [10800, 2, 1], [14400, 2, 1]])
    np.testing.assert_equal(table[:-1:2, 1:].sum(axis=0) * 3600, [13500, -3600])


def test_depth_bounds():
    """The production program resolves reported, censored, initially wet and inactive cells."""
    fill = -9999.
    bed = [[10, 1, 5, 0], [0, 3, 1000, 100]]
    levels = [[[10.3, fill, 5.2, fill], [.5, 3.75, 1000.25, 101]],
              [[10.2, fill, 5.3, fill], [.7, 3.5, 1000.5, 100.5]]]
    states = [[[.1, 0, .8, 0], [0, .1, .25, .25]], [[.2, .03, .2, 0], [.2, .4, .3, .75]]]
    points = [[0, .25], [.045, .4], [.04, .5], [.025, .3], [.03, .35]]
    active = [[1, 1, 1, 0], [1, 1, 1, 1]]
    depth = water_depth.peak_depth(levels, bed, active, fill=fill, snapshots_m=states,
                             point_m=points, point_cells=[[0, 1], [1, 2]])
    np.testing.assert_equal(depth.nominal, [[.3000001907348633, np.nan, .3000001907348633, np.nan],
                                            [.699999988079071, .75, .5, 1.]])
    np.testing.assert_equal(depth.lower, [
        [.2999997138977051, .03999999724328518, .7999999821186066, np.nan],
        [.6999999582767487, .7499998807907104, .4999999850988388, .9999961853027344],
    ])
    np.testing.assert_equal(depth.upper, [
        [.3000006675720215, .050000011920928955, .8000000417232513, np.nan],
        [.7000000178813934, .7500001192092896, .500030517578125, 1.0000038146972656],
    ])
    np.testing.assert_equal(depth.censored, [[False, True, False, False], [False] * 4])


def test_damage_difference():
    """Production program differences include negative attribution and exact cancellation."""
    result = water_depth.damage_difference([10, 0, 2, np.nan], [4, 12, 2, 0])
    np.testing.assert_equal(result, [6., -12., 0., np.nan])


def test_missing_inputs():
    with pytest.raises(ValueError):
        water_depth.hourly_runoff([0, 10], np.nan)
    with pytest.raises(ValueError):
        water_depth.paired_rain([3, np.nan])
    with pytest.raises(ValueError):
        water_depth.sfincs_discharge([[1, 2]], [0, 0])
    with pytest.raises(ValueError):
        water_depth.damage_difference([1], [1, 2])
    with pytest.raises(ValueError):
        water_depth.peak_depth([[[.05]]], [[0]], [[True]], fill=-9999)
