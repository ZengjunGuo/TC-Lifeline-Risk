"""Annual asset losses and service disruptions from sampled tropical cyclones.

Event totals use inverse inclusion probabilities (Horvitz and Thompson, 1952).
Climate years define the jackknife blocks. The change in annual risk splits
symmetrically into frequency and consequence terms (Shorrocks, 2013).
"""

from typing import NamedTuple

import numpy as np

YEARS = 20  # Study periods, 1995–2014 and 2081–2100.
T_CRITICAL = 2.093  # NIST Student t table, 19 degrees of freedom, 97.5th percentile.
Z_CRITICAL = 1.96  # Standard normal, 97.5th percentile rounded to two decimals.


class Estimate(NamedTuple):
    """Annual estimate, standard error and two-sided 95% limits."""

    value: float
    se: float
    lower: float
    upper: float


def annual_weights(parent_rate, inclusion, second_stage=1.0):
    """Return sampled event rates per year from parent rates and inclusion probabilities."""
    rate, p, q = np.broadcast_arrays(*map(np.asarray, (parent_rate, inclusion, second_stage)))
    if np.any(~np.isfinite(rate) | (rate < 0)):
        raise ValueError("Parent rates must be finite and nonnegative")
    if any(np.any(~((v > 0) & (v <= 1))) for v in (p, q)):
        raise ValueError("Inclusion probabilities must be in (0, 1]")
    return rate / p / q


def annual_risk(loss, annual_weight):
    """Return annual risk along the final event axis, retaining unknown consequences."""
    loss, weight = np.asarray(loss, float), np.asarray(annual_weight, float)
    if weight.ndim != 1 or loss.shape[-1:] != weight.shape or np.any(~np.isfinite(weight) | (weight < 0)):
        raise ValueError("Expected one nonnegative annual weight per event")
    return loss @ weight


def deletion_weights(annual_weight, event_year, years):
    """Return one row of event rates for each omitted year, including storm-free years."""
    year, years = np.asarray(event_year), np.asarray(years)
    w = np.asarray(annual_weight, float)
    if years.shape != (YEARS,) or np.unique(years).size != YEARS:
        raise ValueError("Supply all 20 distinct climate years")
    if w.ndim != 1 or year.shape != w.shape or not np.isin(year, years).all():
        raise ValueError("Every event needs a climate year in the study period")
    if np.any(~np.isfinite(w) | (w < 0)):
        raise ValueError("Expected finite, nonnegative annual weights")
    return w * (YEARS / (YEARS - 1)) * (years[:, None] != year)


def yearly_replicates(contributions):
    """Return delete-year risks from 20 annual-weighted contributions in calendar order."""
    c = np.asarray(contributions, float)
    if c.shape != (YEARS,) or not np.isfinite(c).all():
        raise ValueError("Expected one finite contribution per climate year")
    return (c.sum() - c) * YEARS / (YEARS - 1)


def sampling_variance(weighted_losses, second_stage):
    """Return the second-stage variance from event losses already weighted by both stages."""
    p = np.asarray(second_stage, float)
    loss = np.asarray(weighted_losses, float)
    if p.shape != loss.shape or np.any(~((p > 0) & (p <= 1))):
        raise ValueError("Supply one valid second-stage probability per loss")
    return float(np.sum((1 - p) * loss**2))


def interval(estimate, replicates, extra_variance=0.0):
    """Return the annual estimate and jackknife interval with optional sampling variance."""
    r = np.asarray(replicates, float)
    if r.shape != (YEARS,) or not np.isfinite(r).all() or extra_variance < 0:
        raise ValueError("Expected 20 finite replicates and nonnegative extra variance")
    variance = (YEARS - 1) / YEARS * np.sum((r - r.mean())**2)
    se = float(np.sqrt(variance + extra_variance))
    return Estimate(estimate, se, estimate - T_CRITICAL * se, estimate + T_CRITICAL * se)


def joint_interval(wind, wind_replicates, flood, flood_replicates):
    """Return the wind and rainfall risk interval for replicates omitting the same years."""
    w, f = np.asarray(wind_replicates, float), np.asarray(flood_replicates, float)
    if w.shape != f.shape:
        raise ValueError("Both hazards need the same set of omitted years")
    return interval(wind + flood, w + f)


def ratio_interval(baseline, baseline_se, future, future_se):
    """Return the future-to-baseline ratio and its log-scale 95% limits."""
    if min(baseline, future) <= 0 or min(baseline_se, future_se) < 0:
        raise ValueError("Risks must be positive and standard errors nonnegative")
    ratio = future / baseline
    spread = Z_CRITICAL * np.sqrt((baseline_se / baseline)**2 + (future_se / future)**2)
    return ratio, ratio * np.exp(-spread), ratio * np.exp(spread)


def decompose(rate_before, mean_before, rate_after, mean_after):
    """Return the change in annual risk and its frequency and per-event contributions."""
    frequency = (rate_after - rate_before) * (mean_after + mean_before) / 2
    consequence = (mean_after - mean_before) * (rate_after + rate_before) / 2
    return rate_after * mean_after - rate_before * mean_before, frequency, consequence
