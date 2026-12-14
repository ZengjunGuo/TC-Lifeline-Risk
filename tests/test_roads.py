import numpy as np
import pytest

from tclifeline.impact import roads
from tclifeline.risk import deletion_weights, sampling_variance


def test_cleanup_prices():
    """Koks et al. (2019), Supplementary Tables 1 and 4, on ordinary roads."""
    for tag in ("motorway", "trunk", "primary"):
        assert roads.cleanup_prices(tag) == roads.cleanup_prices(tag + "_link") == (5000, 27500, 50000)
    for tag in ("secondary", "secondary_link"):
        assert roads.cleanup_prices(tag) == (1000, 5500, 10000)
    for tag in ("tertiary", "tertiary_link", "residential", "unclassified"):
        assert roads.cleanup_prices(tag) == (500, 2750, 5000)
    with pytest.raises(ValueError):
        roads.cleanup_prices("footway")


def test_wind_cleanup():
    """Seven segments reproduce the production program's three prices and density bounds."""
    result = roads.wind_cleanup(
        [151 / 3.6, 44, 70, 58, 41.94, 50, np.nan],
        [1.5, .8, .6, 3, 2, 1.5, .1],
        [7200, 30000, 2500, np.nan, 5000, -1, 3000],
        ["trunk_link", "secondary", "residential", "unclassified", "primary", "primary", "motorway"],
        supported_ms=[0, 0, 0, 0, 0, 0, 43],
    )
    assert result["response_known"]
    assert result["weighted_km"] == 2.06
    np.testing.assert_array_equal(result["cost_usd"], [10157.995535809994, 55868.975446954966, 101579.95535809995])
    np.testing.assert_array_equal(result["missing_density_addition_usd"],
                                  [2371.516467504279, 13043.340571273533, 23715.164675042786])


def test_wind_support():
    """One kilometer at half density incurs half the class price at the threshold."""
    cost = roads.wind_cleanup([151 / 3.6], [1], [5000], ["primary"])
    assert cost["cost_usd"][1] == 13750 * 1.5810109783361859
    assert not roads.wind_cleanup([np.nan], [1], [5000], ["primary"])["response_known"]
    assert roads.wind_cleanup([np.nan], [1], [5000], ["primary"], active=False)["response_known"]
    assert roads.wind_cleanup([], [], [], [])["cost_usd"].sum() == 0


def test_replacement_band():
    """Values from the production program cover lane adjustments and mixed surfaces."""
    band = [100000, 300000]
    mixed = roads.replacement_band("tertiary", 2, band, 3,
                                   unpaved_usd_km=[40000, 160000], paved_share=.4)
    np.testing.assert_equal(mixed, [192000, 648000])
    np.testing.assert_equal(roads.replacement_band("tertiary", 2, band, 7), [450000, 1350000])
    np.testing.assert_equal(roads.replacement_band("motorway", 2, band, 1), [100000, 300000])
    np.testing.assert_equal(roads.replacement_band("trunk", 2, band, 3), [250000, 750000])


@pytest.mark.parametrize("road, lit, ratios", [
    ("trunk", "disused", [0, .0045, .0111, .015, .045, .0875, .11, .21, .21]),
    ("motorway", "no", [0, .00255, .00629, .0085, .022, .1125, .14, .195, .195]),
    ("secondary", "yes", [0, .02025, .04995, .0675, .1125, .135, .1575, .20, .20]),
])
def test_damage_ratios(road, lit, ratios):
    """Production program values at all Table 2 knots, two interpolations and the plateau."""
    depth = [0, .15, .37, .5, 1, 1.5, 2, 6, 12]
    np.testing.assert_allclose(roads.damage_ratio(depth, road, lit), ratios, atol=1e-16, rtol=0)


def test_lighting():
    """Lighting changes the cost percentile and curve only for motorways and trunks."""
    def loss(road, lit):
        return roads.water_damage([100], [1], 1, (100, 300), road, lit=lit).loss_usd

    for lit in ("yes", "24/7", "automatic", "disused"):
        assert loss("motorway", lit) == 250 * .045
    for lit in ("Yes", "no", ""):
        assert loss("motorway", lit) == 150 * .022
    assert loss("local", "yes") == 200 * .1125


def test_river_hits():
    """A channel cell excludes every hit on the same polygon ID."""
    ids = [[1, 0, 2, 2]]
    river = [[1, 0, 0, 0]]
    np.testing.assert_equal(roads.river_hits([1, 2, 1], ids, river), [True, False, True])


def test_water_damage():
    """The production program gives 37 cm for two unequal-length hits at 15 and 60 cm."""
    loss = roads.water_damage([14, 15, 60, 95], [.1, .1, .6, .2], 2, (100000, 300000),
                              "trunk", lit="disused", river=[False, False, False, True])
    assert loss == (37, .7, 971.25, True)
    assert roads.water_damage([14, 5000], [1, 1], 2, (100, 300), "trunk").loss_usd == 0
    assert not roads.water_damage([50], [1], 1, (100, 300), "trunk", structure=True).eligible
    assert roads.water_damage([50], [1], 1, (100, 300), "trunk", river=True) == (0, 0., 0., True)


def test_design_years():
    """Koks et al. (2019), Supplementary Table 7."""
    for income, major, other in [("HIC", 50, 20), ("UMC", 20, 10), ("LMC", 10, 10), ("LIC", 10, 10)]:
        for tag in ("trunk", "motorway", "primary", "secondary_link"):
            assert roads.design_years(income, tag) == major
        for tag in ("tertiary", "local"):
            assert roads.design_years(income, tag) == other


def test_annual_rainfall_loss():
    """The production program reranks one way for each omission among 20 climate years."""
    wet = roads.WaterDamage(100, .1, 562.5, True)
    shallow = roads.WaterDamage(20, .1, 75, True)
    dry = roads.WaterDamage(0, 0, 0, False)
    event = [roads.WaterDamage(37, .7, 971.25, True), wet, wet, dry]
    background = [shallow, dry, shallow, roads.WaterDamage(25, .1, 93.75, True)]
    w = [.012, .012, .014, .002]
    weights = np.vstack((w, deletion_weights(w, range(4), range(20))))
    risk = roads.annual_rainfall_loss(event, background, weights, "HIC", "trunk")
    expected = [13.575, 14.289473684210526, 7.184210526315789, 18.426315789473684]
    expected += [14.289473684210526] * 17
    # A fused multiply-add can shift the final dot product by one representable value.
    np.testing.assert_array_max_ulp(risk, expected, maxulp=1)
    assert sampling_variance([0., .012 * 562.5, .014 * 487.5, 0.], [.5] * 4) == 46.0715625


def test_midpoint_and_sign():
    """Equality with the design frequency excludes the storm, and background loss is signed."""
    wet = roads.WaterDamage(30, 1, 100, True)
    dry = roads.WaterDamage(0, 0, 0, False)
    assert roads.annual_rainfall_loss([wet], [dry], [.04], "HIC", "trunk") == 0
    assert roads.annual_rainfall_loss([dry, dry], [dry, wet], [.25, .01], "HIC", "trunk") == -1
    assert roads.annual_rainfall_loss([wet, wet], [dry, wet], [.02, .02], "HIC", "trunk") == 2


def test_invalid_inputs():
    with pytest.raises(ValueError):
        roads.wind_cleanup([50], [-1], [10], ["primary"])
    with pytest.raises(ValueError):
        roads.water_damage([50], [], 1, (0, 100), "local")
    with pytest.raises(ValueError):
        roads.annual_rainfall_loss([], [], [1.], "HIC", "trunk")
