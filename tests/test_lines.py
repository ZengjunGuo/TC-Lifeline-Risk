import numpy as np
import pytest

from tclifeline.impact import lines


def curves():
    return lines.prepare_curves([0, 40, 80], [[0, 0, 0], [0.1, 0.3, 0.2], [0.9, 0.4, 1]])


def test_tags_and_d3_price():
    assert lines.transmission_line("Line")
    assert not lines.transmission_line("minor_line")
    assert not lines.transmission_line("cable")
    assert lines.COST_IDS == (24, 25, 26, 27, 36, 37, 38, 39)
    assert lines.construction_price(dict(zip(lines.COST_IDS, range(1, 9)))) == 4.5
    assert lines.EUR_PER_M == round(234.33437395538596, 2)
    assert lines.EUR_PER_M * lines.USD_PER_EUR == pytest.approx(327.501885148641)


def test_missing_fractions_and_tail():
    table = lines.prepare_curves([0, 10, 20, np.nan],
                                 [[0, 0, 0], [0.7, 0.1, 0.8],
                                  [np.nan, 1, np.nan], [np.nan] * 3])
    np.testing.assert_equal(lines.damage_ratios([20, 95], table), [[0.7, 1, 0.8]] * 2)
    assert np.isnan(lines.damage_ratios([-1, np.nan, np.inf], table)).all()


def test_curve_and_asset_totals():
    """The interpolated fractions, damaged lengths and quartiles come from the production program."""
    gusts = [20, 60, 80, 125]
    expected = [[0.05, 0.15, 0.1], [0.5, 0.35, 0.6], [0.9, 0.4, 1], [0.9, 0.4, 1]]
    np.testing.assert_allclose(lines.damage_ratios(gusts, curves()), expected, rtol=1e-15)
    result = lines.damaged_lengths([100, 50, 100, 300], [0, 0, 1, 1], gusts, curves())
    np.testing.assert_allclose(result, [[30, 32.5, 40], [360, 160, 400]], rtol=1e-15)
    loss = lines.annual_loss([result], [1], [0, 0], 2)
    np.testing.assert_allclose(loss[0], [95384.9240495417, 128544.4899208416,
                                        136322.65969312182], rtol=1e-15)
    assert np.isnan(loss[1]).all()


def test_annualize_before_asset_median():
    result = lines.annual_loss([[[0, 0, 10]], [[0, 10, 0]]], [0.5, 0.5], [0], 1)
    assert result[0, 1] == pytest.approx(5 * 327.501885148641)


def test_incomplete_wind():
    meters = lines.damaged_lengths([1, 1], [0, 0], [5, np.nan], curves())
    assert np.isnan(lines.annual_loss([meters], [1], [0], 1)).all()
    with pytest.raises(ValueError):
        lines.damaged_lengths([-1], [0], [40], curves())
