"""Wind damage to overhead transmission lines (Nirandjan et al., 2024).

Supply the converted gust curves from the authors' application. Annual
damage is priced and summarized for each asset before spatial aggregation.
"""

import numpy as np

CURVES = ("W6.1", "W6.2", "W6.3")  # Nirandjan et al. (2024), converted Table D2.
COST_IDS = (24, 25, 26, 27, 36, 37, 38, 39)  # Table D3 v1.1.0, construction and first costs.
EUR_PER_M = 234.33  # Table D3, median of the eight selected entries rounded to cents.
USD_PER_EUR = 1.3976097177  # ECB average exchange rate and US GDP deflator, 2020 to 2025.


def transmission_line(power):
    """Return whether an OpenStreetMap power tag identifies a transmission line."""
    return str(power).strip().lower() == "line"


def construction_price(costs):
    """Return the median in 2020 euros per meter from a Table D3 mapping by cost ID."""
    prices = np.array([costs[key] for key in COST_IDS], float)
    if not np.isfinite(prices).all() or np.any(prices <= 0):
        raise ValueError("Expected positive construction costs")
    return round(float(np.median(prices)), 2)


def prepare_curves(wind_ms, fractions):
    """Return the 10 m gust axis and three damage fractions from the converted Table D2."""
    x, y = np.asarray(wind_ms, float), np.asarray(fractions, float)
    if x.ndim != 1 or y.shape != (x.size, len(CURVES)):
        raise ValueError("Supply W6.1 to W6.3 in columns with one row per gust speed")
    n = np.count_nonzero(np.isfinite(x))
    if not n or x[0] != 0 or not np.all(np.diff(x[:n]) > 0) or np.isfinite(x[n:]).any():
        raise ValueError("Gust speeds must increase from zero before any empty rows")
    if np.any(np.isnan(y).all(axis=0)):
        raise ValueError("Each curve needs at least one damage fraction")
    # The application fills blank fractions with the maximum of their own curve.
    y = np.where(np.isnan(y), np.nanmax(y, axis=0), y)
    if not np.all((y >= 0) & (y <= 1)) or np.any(y[n:] != y[n - 1]):
        raise ValueError("Invalid damage fraction or nonconstant tail")
    return x[:n], y[:n]


def damage_ratios(gust_ms, curves):
    """Interpolate three damage fractions at each segment's peak 3 s land gust in m/s."""
    x, y = curves
    gust = np.atleast_1d(np.asarray(gust_ms, float))
    if gust.ndim != 1:
        raise ValueError("Expected one gust per segment")
    gust = np.where(np.isfinite(gust) & (gust >= 0), gust, np.nan)
    return np.column_stack([np.interp(gust, x, curve) for curve in y.T])


def damaged_lengths(length_m, asset_index, gust_ms, curves):
    """Return equivalent damaged meters per asset and curve for a single storm."""
    length = np.asarray(length_m, float)
    index = np.asarray(asset_index)
    ratios = damage_ratios(gust_ms, curves)
    if length.shape != (len(ratios),) or index.shape != length.shape:
        raise ValueError("Each segment needs an asset, a length and a gust")
    if not np.isfinite(length).all() or np.any(length < 0):
        raise ValueError("Segment lengths must be finite and nonnegative")
    if index.dtype.kind not in "iu" or np.any(index < 0):
        raise ValueError("Use nonnegative integer asset indices")
    damaged = np.zeros((int(index.max()) + 1 if index.size else 0, len(CURVES)))
    np.add.at(damaged, index, ratios * length[:, None])
    return damaged


def annual_loss(event_lengths, annual_weight, asset_settlement, settlement_count):
    """Return settlement quartiles in 2025 USD/year from event by asset by curve lengths.

    Each column sums per-asset quartiles. A settlement without mapped lines,
    or with an unresolved asset, has unknown loss.
    """
    lengths = np.asarray(event_lengths, float)
    weight = np.asarray(annual_weight, float)
    settlement = np.asarray(asset_settlement, int)
    if weight.ndim != 1 or settlement.ndim != 1 or lengths.shape != (
        weight.size, settlement.size, len(CURVES)
    ):
        raise ValueError("Expected one length per event, asset and curve")
    if np.any(lengths < 0) or np.any(weight < 0) or not np.isfinite(weight).all():
        raise ValueError("Lengths and annual weights must be nonnegative")
    if np.any((settlement < 0) | (settlement >= settlement_count)):
        raise ValueError("Asset lies outside the settlement index")
    annual_m = np.tensordot(weight, lengths, axes=1)
    amounts = annual_m * EUR_PER_M * USD_PER_EUR
    quartiles = np.quantile(amounts, [0.25, 0.5, 0.75], axis=1).T
    totals = np.zeros((settlement_count, 3))
    np.add.at(totals, settlement, quartiles)
    totals[np.bincount(settlement, minlength=settlement_count) == 0] = np.nan
    return totals
