"""Estimate power laws for annual risk across settlements (Bettencourt et al., 2007).

Poisson pseudo-maximum likelihood retains zero losses (Santos Silva & Tenreyro,
2006). Contrasts use joint score covariances across settlements (Weesie, 1999).
"""

import math
from typing import NamedTuple

import numpy as np

NORMAL_95 = 1.96  # Standard normal, two-sided 95% interval
LOG_MEAN_LIMIT = 700.0  # Study Newton solver, both fits
SINGLE_FIT = (1.0, 1e-12, 200, 1e-10)  # Study annual fit, slope, mean floor, iterations, tolerance
JOINT_FIT = (0.5, 1e-300, 500, 1e-11)  # Study contrast fit, same order
STEP_LIMIT = 2.0  # Study contrast fit, per coefficient
VARIANCE_FLOOR = 1e-300  # Study contrast test


class Exponent(NamedTuple):
    """Scaling exponent with robust standard error and sample size."""

    beta: float
    se: float
    n: int

    @property
    def ci95(self):
        """Return the two-sided 95% interval for the exponent."""
        return self.beta - NORMAL_95 * self.se, self.beta + NORMAL_95 * self.se


class Contrast(NamedTuple):
    """Difference between exponents on aligned settlements."""

    left: Exponent
    right: Exponent
    delta: float
    se: float
    z: float

    @property
    def ci95(self):
        """Return the two-sided 95% interval for the difference."""
        return self.delta - NORMAL_95 * self.se, self.delta + NORMAL_95 * self.se


def _sample(loss, size):
    """Return the mask of observed losses at positive finite settlement sizes."""
    if loss.ndim != 1 or loss.shape != size.shape:
        raise ValueError("Use one loss and one size per settlement")
    eligible = np.isfinite(loss) & np.isfinite(size) & (size > 0)
    if np.any(loss[eligible] < 0):
        raise ValueError("Annual risk cannot be negative")
    return eligible


def _fit(loss, size, joint):
    """Return the exponent and, for contrasts, its settlement influences."""
    n = loss.size
    if n <= 2 or size.min() == size.max():
        raise ValueError("At least three settlements and two distinct sizes are required")
    log_size = np.log(size)
    design = np.column_stack((np.ones(n), log_size - log_size.mean()))
    slope, floor, iterations, tolerance = JOINT_FIT if joint else SINGLE_FIT
    coef = np.array([np.log(max(loss.mean(), floor)), slope])
    for _ in range(iterations):
        mean = np.exp(np.clip(design @ coef, -LOG_MEAN_LIMIT, LOG_MEAN_LIMIT))
        score = design.T @ (loss - mean)
        information = (design * mean[:, None]).T @ design
        step = np.linalg.solve(information, score)
        if joint:
            step = np.clip(step, -STEP_LIMIT, STEP_LIMIT)
        coef += step
        if np.max(np.abs(step)) < tolerance:
            break

    mean = np.exp(design @ coef)
    residual = loss - mean
    inverse = np.linalg.inv((design * mean[:, None]).T @ design)
    if joint:
        scores = design * residual[:, None]
        influence = (scores @ inverse.T)[:, 1] * math.sqrt(n / (n - 2))
        se = np.sqrt((influence ** 2).sum())
    else:
        meat = (design * (residual ** 2)[:, None]).T @ design
        covariance = inverse @ meat @ inverse * n / (n - 2)
        se = np.sqrt(covariance[1, 1])
        influence = None
    return Exponent(float(coef[1]), float(se), n), influence


def ppml(annual_risk, size):
    """Return the exponent of mean annual risk against one settlement attribute.

    Use NaN for unknown risk and zero for observed absence of loss.
    """
    loss = np.asarray(annual_risk, dtype=float)
    size = np.asarray(size, dtype=float)
    mask = _sample(loss, size)
    return _fit(loss[mask], size[mask], joint=False)[0]


def difference(left, right, size, *, common=True):
    """Test the left minus right exponent on aligned settlement vectors.

    Period comparisons use common coverage. For different indicators, pass
    common=False to fit each on its own coverage and share only overlapping scores.
    """
    left = np.asarray(left, dtype=float)
    right = np.asarray(right, dtype=float)
    size = np.asarray(size, dtype=float)
    a, b = _sample(left, size), _sample(right, size)
    if common:
        a = b = a & b
    fit_a, psi_a = _fit(left[a], size[a], joint=True)
    fit_b, psi_b = _fit(right[b], size[b], joint=True)
    if not common:
        # Out-of-sample scores are zero in the joint covariance (Weesie, 1999).
        aligned = np.zeros((2, size.size))
        aligned[0, a], aligned[1, b] = psi_a, psi_b
        psi_a, psi_b = aligned
    covariance = float((psi_a * psi_b).sum())
    variance = fit_a.se ** 2 + fit_b.se ** 2 - 2 * covariance
    se = math.sqrt(max(variance, VARIANCE_FLOOR))
    delta = fit_a.beta - fit_b.beta
    return Contrast(fit_a, fit_b, delta, se, delta / se)
