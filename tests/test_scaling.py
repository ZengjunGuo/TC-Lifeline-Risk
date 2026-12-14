"""Scaling exponents and cross-equation inference."""

import math

import numpy as np
import pytest

from tclifeline.scaling import difference, ppml


def test_two_size_groups():
    """Group means of one and four give a slope of two when size doubles."""
    fit = ppml([0, 2, 2, 6], [1, 1, 2, 2])
    assert fit.n == 4
    assert fit.beta == pytest.approx(2)
    se = math.sqrt(1.25) / math.log(2)
    assert fit.se == pytest.approx(se)
    assert fit.ci95 == pytest.approx((2 - 1.96 * se, 2 + 1.96 * se))


def test_observed_zero_and_unknown():
    """Exclude missing risk and nonpositive or missing size while keeping zero risk."""
    fit = ppml([0, 2, 2, 6, np.nan, 4, 4, 4], [1, 1, 2, 2, 4, 0, np.nan, -1])
    assert fit == ppml([0, 2, 2, 6], [1, 1, 2, 2])


def test_annual_fit():
    """Match the annual exponent and sandwich error from the production program."""
    fit = ppml([0, 2, 1, 0, 7, 12], [1, 2, 4, 8, 16, 32])
    assert fit.beta == pytest.approx(1.0929261695667878, rel=1e-13)
    assert fit.se == pytest.approx(0.3555926457424508, rel=1e-13)


def test_joint_covariance():
    """Match the paired estimates and joint test from the production program."""
    test = difference([0, 2, 1, 0, 7, 12], [1, 0, 3, 5, 4, 9], [1, 2, 4, 8, 16, 32])
    assert test.left.beta == pytest.approx(1.0929261695667878, rel=1e-13)
    assert test.right.beta == pytest.approx(0.6878731595675259, rel=1e-13)
    assert test.delta == pytest.approx(0.40505300999926186, rel=1e-13)
    assert test.se == pytest.approx(0.5117196239571306, rel=1e-13)
    assert test.z == pytest.approx(0.7915526218576195, rel=1e-13)
    assert test.ci95 == pytest.approx((-0.5979174529567141, 1.4080234729552377), rel=1e-13)


def test_coverage_for_periods_and_indicators():
    """Match both coverage rules from the production programs on incomplete data."""
    a = [0, 2, np.nan, 0, 7, 12]
    b = [1, 0, 3, np.nan, 4, 9]
    size = [1, 2, 4, 8, 16, 32]
    periods = difference(a, b, size)
    assert periods.left.n == periods.right.n == 4
    assert periods.delta == pytest.approx(-0.0724618424191038, abs=1e-13)
    assert periods.se == pytest.approx(0.6465676023217364, rel=1e-13)
    indicators = difference(a, b, size, common=False)
    assert indicators.left.n == indicators.right.n == 5
    assert indicators.delta == pytest.approx(0.3195637863837194, rel=1e-13)
    assert indicators.se == pytest.approx(0.6388019706520583, rel=1e-13)


def test_identical_exponents():
    """A contrast of identical data has zero difference and zero test statistic."""
    risk = [0, 2, 2, 6]
    test = difference(risk, risk, [1, 1, 2, 2])
    assert test.delta == test.z == 0
    assert test.se >= 1e-150


@pytest.mark.parametrize("loss,size", [
    ([1, 2, 3], [1, 2]),
    ([1, 2, -1], [1, 2, 3]),
    ([1, 2, np.nan], [1, 2, 3]),
    ([1, 2, 3], [1, 1, 1]),
])
def test_invalid_sample(loss, size):
    """Reject misaligned vectors, negative loss and unidentifiable designs."""
    with pytest.raises(ValueError):
        ppml(loss, size)
