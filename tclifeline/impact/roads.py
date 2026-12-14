"""Road asset loss from tropical cyclone winds and rainfall.

Debris removal costs serve as a proxy for wind losses (Koks et al., 2019).
Water depth and inundated length determine pavement losses (van Ginkel et al., 2021).
The design standard is applied separately for each road and set of event weights.
"""

import math
from typing import NamedTuple

import numpy as np

TREE_GUST_KMH = 151.0  # Koks et al. (2019), regional cyclone screen.
DENSITY_CAP = 10_000.0  # Trees per square kilometer, gmtra regional_cyclone.
USD_FACTOR = 122.361624831936 / 77.3945446986751  # World Bank US GDP deflator, 2025 / 2005.

# Koks et al. (2019), Supplementary Tables 1 and 4, USD per kilometer.
CLEANUP_BANDS = {
    "primary": (5000, 50000),
    "secondary": (1000, 10000),
    "tertiary": (500, 5000),
}
PRIMARY_TAGS = ("motorway", "trunk", "primary")  # Koks et al. (2019), Table S4.
LOCAL_TAGS = ("residential", "unclassified")  # Koks et al. (2019), Table S4.

MIN_DEPTH_CM = 15  # Water depth threshold (Eilander et al., 2023), inclusive here.
MAX_DEPTH_CM = 5000  # OSdaMage 2.0 excludes depths at or above 50 m.
LIT_TAGS = ("yes", "24/7", "automatic", "disused")  # OSdaMage 2.0 lighting tags.
EMBANKED = ("motorway", "trunk")  # van Ginkel et al. (2021), Table 2.
BASE_LANES = {"motorway": 4, "trunk": 2, "primary": 2, "secondary": 2,
              "tertiary": 2, "local": 1}  # Study mapping of van Ginkel et al. (2021), Table 1.
TERTIARY = (0.75, 1, 1.5, 1.75, 2, 2.25)  # OSdaMage 2.0, Max_damages H9:M9.
LANE_STEP = 0.25  # van Ginkel et al. (2021), Sect. 2.4.1.
LANE_FLOOR = 0.5  # Study minimum fraction of the base price.

# Depth in m and low/high flow damage fractions (van Ginkel et al., 2021, Table 2).
DEPTH_M = (0, 0.5, 1, 1.5, 2, 6)
# Fractional coefficients of the three curve pairs, van Ginkel et al. (2021), Table 2.
FLOW_CURVES = {
    "lit": ((0, .01, .03, .075, .10, .20), (0, .02, .06, .10, .12, .22)),
    "simple": ((0, .002, .004, .025, .03, .04), (0, .015, .04, .20, .25, .35)),
    "other": ((0, .015, .025, .035, .05), (0, .12, .20, .28, .35)),
}
OTHER_DEPTH_M = (0, 0.5, 1, 2, 6)  # van Ginkel et al. (2021), Table 2, C5 and C6.
BAND_SHARE = {"lit": .75, "simple": .25, "other": .50}  # van Ginkel et al. (2021), Sect. 2.5.
DESIGN_YEARS = {  # Koks et al. (2019), Table S7, major and remaining roads.
    "HIC": (50, 20), "UMC": (20, 10), "LMC": (10, 10), "LIC": (10, 10),
}


def cleanup_prices(highway):
    """Return low, midpoint and high source USD per km for one ordinary OSM highway tag."""
    tag = highway.strip().lower()
    if tag in LOCAL_TAGS:
        group = "tertiary"
    else:
        parent = tag.removesuffix("_link")
        group = "primary" if parent in PRIMARY_TAGS else parent
    if group not in CLEANUP_BANDS:
        raise ValueError("Unsupported highway tag")
    low, high = CLEANUP_BANDS[group]
    return low, (low + high) / 2, high


def wind_cleanup(gust_ms, length_km, trees_km2, highway, *, supported_ms=None, active=True):
    """Return cleanup subtotals and missing-density additions at three prices in 2025 USD.

    Supply one row per ordinary road, with its peak 3 s gust in m/s. An active
    segment can have an incomplete peak but a known gust at another time.
    """
    gust, length, density = (np.asarray(x, float) for x in (gust_ms, length_km, trees_km2))
    if length.ndim != 1 or any(np.shape(v) != length.shape for v in (gust, density, highway)):
        raise ValueError("Supply one gust, length, density and highway tag per segment")
    if np.any((length < 0) | ~np.isfinite(length)):
        raise ValueError("Lengths must be finite and nonnegative")
    active = np.broadcast_to(np.asarray(active, bool), length.shape)
    supported = gust if supported_ms is None else np.broadcast_to(supported_ms, length.shape)
    threshold = TREE_GUST_KMH / 3.6
    hit = active & ((gust >= threshold) | (supported >= threshold))
    unresolved = active & ~np.isfinite(gust) & ~hit
    known = np.isfinite(density)
    weighted = length * np.clip(np.where(known, density, 0), 0, DENSITY_CAP) / DENSITY_CAP
    prices = np.array([cleanup_prices(tag) for tag in highway], float).reshape(-1, 3)
    missing = hit & ~known
    return {
        "cost_usd": (weighted[hit, None] * prices[hit]).sum(axis=0) * USD_FACTOR,
        "missing_density_addition_usd": (length[missing, None] * prices[missing]).sum(axis=0) * USD_FACTOR,
        "weighted_km": weighted[hit].sum(),
        "response_known": not unresolved.any(),
        "unresolved_km": length[unresolved].sum(),
    }


def replacement_band(road_class, length_km, unit_usd_km, lanes, *, unpaved_usd_km=None,
                     paved_share=1.0):
    """Return low and high whole-way costs in 2025 USD from country-specific unit prices.

    Use the observed or assigned lane count and, for unknown surfaces, the
    paved fraction and both price bands for the relevant construction types.
    """
    if road_class not in BASE_LANES or not (length_km > 0 and lanes > 0):
        raise ValueError("Expected a road class, positive length and positive lane count")
    if not 0 <= paved_share <= 1:
        raise ValueError("Paved share must lie in [0, 1]")
    prices = np.asarray(unit_usd_km, float)
    if unpaved_usd_km is not None:
        prices = prices * paved_share + np.asarray(unpaved_usd_km) * (1 - paved_share)
    if prices.shape != (2,) or not 0 <= prices[0] <= prices[1]:
        raise ValueError("Supply a nonnegative low and high price per km")
    if road_class == "tertiary" and float(lanes).is_integer():
        factor = TERTIARY[min(int(lanes), len(TERTIARY)) - 1]
    else:
        factor = max(LANE_FLOOR, 1 + LANE_STEP * (lanes - BASE_LANES[road_class]))
    return prices * factor * length_km


def _curve_group(road_class, lit):
    """Return the curve pair for a classified road and its raw OSM lighting tag."""
    if road_class not in BASE_LANES:
        raise ValueError("Unknown road class")
    if road_class in EMBANKED:
        return "lit" if lit in LIT_TAGS else "simple"
    return "other"


def damage_ratio(depth_m, road_class, lit=""):
    """Return the mean of the two flow-specific damage fractions at each depth."""
    depth = np.asarray(depth_m, float)
    if np.any((depth < 0) | ~np.isfinite(depth)):
        raise ValueError("Depth must be finite and nonnegative")
    group = _curve_group(road_class, lit)
    knots = OTHER_DEPTH_M if group == "other" else DEPTH_M
    low, high = FLOW_CURVES[group]
    return (np.interp(depth, knots, low) + np.interp(depth, knots, high)) / 2


def river_hits(hit_ids, polygon_grid, river_mask):
    """Flag road hits whose polygon IDs intersect channel cells on the full depth grid."""
    grid, mask = np.asarray(polygon_grid), np.asarray(river_mask, bool)
    if grid.shape != mask.shape:
        raise ValueError("Polygon and river grids must align")
    return np.isin(hit_ids, np.unique(grid[mask & (grid > 0)]))


class WaterDamage(NamedTuple):
    """Depth, length and damage for one way, retaining its pre-channel eligibility."""

    depth_cm: int
    length_km: float
    loss_usd: float
    eligible: bool


def water_damage(depth_cm, hit_km, length_km, band_usd, road_class, *, lit="", river=False,
                 structure=False):
    """Return one way's damage in 2025 USD from integer-centimeter polygon intersections.

    Use total way length and replacement cost bounds for the same way.
    River flags refer to whole depth polygons. Structures are bridges or tunnels.
    """
    depth, length = np.asarray(depth_cm), np.asarray(hit_km, float)
    if depth.ndim != 1 or depth.shape != length.shape or np.any(depth != np.floor(depth)):
        raise ValueError("Each intersection needs an integer depth in cm and a length")
    if not length_km > 0 or np.any((length < 0) | ~np.isfinite(length)):
        raise ValueError("Invalid way or intersection length")
    wet = (depth >= MIN_DEPTH_CM) & (depth < MAX_DEPTH_CM) & (not structure)
    keep = wet & ~np.broadcast_to(np.asarray(river, bool), depth.shape)
    if not keep.any():
        return WaterDamage(0, 0., 0., bool(wet.any()))
    low, high = band_usd
    if not 0 <= low <= high:
        raise ValueError("Invalid replacement cost band")
    # Depth averages hits equally, while damaged length sums their lengths.
    cm = int(math.fsum(depth[keep]) / keep.sum())
    km = math.fsum(length[keep])
    base = low + BAND_SHARE[_curve_group(road_class, lit)] * (high - low)
    loss = base / length_km * km * damage_ratio(cm / 100, road_class, lit)
    return WaterDamage(cm, km, float(loss), True)


def design_years(income, road_class):
    """Return the road’s design standard as a return period in years."""
    if income not in DESIGN_YEARS:
        raise ValueError("Expected HIC, UMC, LMC or LIC")
    major = road_class.startswith(PRIMARY_TAGS + ("secondary",))
    return DESIGN_YEARS[income][0 if major else 1]


def annual_rainfall_loss(event, background, annual_weight, income, road_class):
    """Return annual loss from cyclone rainfall for one way, net of background damage.

    Each list holds one WaterDamage per storm. Each row of annual weights
    sets its own exceedance frequencies, including delete-year replicates.
    """
    weights = np.asarray(annual_weight, float)
    if len(event) != len(background) or weights.ndim not in (1, 2) or weights.shape[-1] != len(event):
        raise ValueError("Align events, backgrounds and the final weight axis")
    if np.any((weights < 0) | ~np.isfinite(weights)):
        raise ValueError("Weights must be finite and nonnegative")
    eligible = [i for i, (e, b) in enumerate(zip(event, background)) if e.eligible or b.eligible]
    # Tied depths retain catalog order, including background-only losses.
    order = sorted(eligible, key=lambda i: -event[i].depth_cm)
    w = weights[..., order]
    prior = np.cumsum(w, axis=-1) - w
    keep = prior + w / 2 < 1 / design_years(income, road_class)
    loss = [event[i].loss_usd - background[i].loss_usd for i in order]
    return np.where(keep, w, 0.) @ loss


FloodDamage = WaterDamage
flood_damage = water_damage
flood_risk = annual_rainfall_loss
