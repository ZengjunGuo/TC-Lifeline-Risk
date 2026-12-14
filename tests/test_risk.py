from pathlib import Path

import numpy as np
import pytest

from tclifeline import risk


def test_inclusion_once():
    weight = risk.annual_weights([0.1, 0.4], [0.5, 1], [0.25, 1])
    np.testing.assert_allclose(weight, [0.8, 0.4])
    assert risk.annual_risk([10, 5], weight) == 10
    assert risk.sampling_variance([8, 2], [0.25, 1]) == 48
    assert risk.interval(10, [10] * 20, 48).se == np.sqrt(48)
    assert np.isnan(risk.annual_risk([10, np.nan], weight))
    with pytest.raises(ValueError):
        risk.annual_weights(1, 0)


def test_storm_free_years():
    weights = risk.deletion_weights([0.1, 0.2, 0.4], [1, 1, 2], range(20))
    np.testing.assert_allclose(weights.sum(axis=1)[:3], np.array([0.7, 0.4, 0.3]) * 20 / 19)
    with pytest.raises(ValueError):
        risk.yearly_replicates(np.zeros(19))


def test_joint_interval():
    """The paired estimates and limits come from the production program."""
    wind = risk.yearly_replicates(np.arange(1, 21))
    rainfall = risk.yearly_replicates(np.full(20, 10.5))
    result = risk.joint_interval(210, wind, 210, rainfall)
    np.testing.assert_allclose(result, [420, 26.45751311064588, 364.6244250594182,
                                       475.3755749405818], rtol=1e-14)
    assert risk.joint_interval(210, wind, 210, wind[::-1]).se < 1e-12


def test_period_contrast():
    """The ratio, confidence limits and decomposition come from the production program."""
    np.testing.assert_allclose(risk.ratio_interval(30, 5, 50, 4),
                               [5 / 3, 1.1600647937766981, 2.394502266321233], rtol=1e-14)
    assert risk.decompose(10, 4, 12, 6) == (32, 10, 22)
    with pytest.raises(ValueError):
        risk.ratio_interval(0, 1, 1, 1)


def test_baseline_wind_outages():
    """The annual power interruption estimate and interval come from the production program."""
    path = Path(__file__).parents[1] / "examples" / "wind_outages.npz"
    with np.load(path) as events:
        rates = risk.annual_weights(events["parent_rate"], events["inclusion"])
        losses = events["people"]
        year = events["year"]
    point = risk.annual_risk(losses, rates)
    c = np.array([(rates * losses)[year == y].sum() for y in range(1995, 2015)])
    result = risk.interval(point, risk.yearly_replicates(c))
    np.testing.assert_allclose(result, [72243157.50414708, 4534403.76718378,
                                       62752650.41943143, 81733664.58886273], rtol=1e-13)
