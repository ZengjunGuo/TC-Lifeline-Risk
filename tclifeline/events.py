"""Synthetic cyclone catalog, stratified sampling and occurrence rates.

The downscaling interface targets tropical_cyclone_risk v1.1, revision
63a760f, MIT (Lin et al., 2023). Outer radii follow the global quantiles
of Chavas et al. (2016). Sampling uses the full parent catalog.
"""

import math
from datetime import datetime, timedelta

import numpy as np

from .risk import YEARS

TRACKS_PER_YEAR = 5000  # Study design for each forcing year.
OBSERVED = 1698  # IBTrACS events retained for 1995–2014.
SAMPLE_SIZE = 10_000  # Study sample for each 100,000-track period.
GENESIS_MS = 18.0  # Lin et al. (2023), maximum wind criterion in v1.1.
SEED_DAY = 15  # Lin v1.1, nominal day in the seed month.
NORTH = (30, 100, 180, 260)  # Study sampling sector boundaries, degrees east.
SOUTH = (20, 100, 180, 290)  # Study sampling sector boundaries, degrees east.
BANDS_MS = (33, 50, 65)  # Study maximum wind strata, m/s.
EARTH_KM = 6371.0088  # IUGG mean Earth radius, kilometers.
LONG_TRACK_KM = 1000  # Study threshold for end-to-end displacement.
MIN_SAMPLE = 2  # Study minimum per nonsingleton stratum.
SAMPLE_SEED = 20260925  # Study randomization for the primary draw.
RADIUS_SEED = 20260810  # Study randomization for parent-track radii.
RADIUS_KM = (740.7, 881.0, 1054.4)  # Chavas et al. (2016), Table 1, global quartiles.
NORMAL_Q75 = 0.6744897501960817  # Standard normal upper quartile.


def downscale():
    """Run the global Lin model using its configured namelist and prepared forcing files."""
    from scripts import generate_land_masks
    from util import compute

    generate_land_masks.generate_land_masks()
    compute.compute_downscaling_inputs()
    return compute.run_downscaling("GL")


def calibrate(qualified_seeds, observed=OBSERVED):
    """Return the global scale from historical seed counts keyed by climate year."""
    counts = np.array(list(qualified_seeds.values()), float)
    if counts.size != YEARS or not np.all(np.isfinite(counts) & (counts >= TRACKS_PER_YEAR)):
        raise ValueError("Expected 20 annual seed counts covering the accepted tracks")
    if not np.isfinite(observed) or observed <= 0:
        raise ValueError("Calibration requires a positive observed count")
    return observed / np.repeat(1 / counts, TRACKS_PER_YEAR).sum()


def parent_rates(scale, qualified_seeds, event_year):
    """Return event rates per year using the same historical scale for both periods."""
    if len(qualified_seeds) != YEARS or not np.isfinite(scale) or scale <= 0:
        raise ValueError("Expected a positive global scale and 20 climate years")
    seeds = np.array([qualified_seeds.get(year, np.nan) for year in event_year], float)
    if not np.all(np.isfinite(seeds) & (seeds >= TRACKS_PER_YEAR)):
        raise ValueError("Missing or inconsistent seed denominator")
    return scale / (YEARS * seeds)


def sector(lon, lat):
    """Return the threshold-genesis sampling sector, separate from the model seed basin."""
    boundaries = NORTH if lat >= 0 else SOUTH
    names = ("NA", "NI", "WP", "EP", "NA") if lat >= 0 else ("SA", "SI", "AU", "SP", "SA")
    return names[np.searchsorted(boundaries, lon % 360, side="right")]


def displacement(lon1, lat1, lon2, lat2):
    """Return great-circle distance in km between two positions in degrees."""
    east = np.deg2rad((lon2 - lon1 + 180) % 360 - 180)
    north = np.deg2rad(lat2 - lat1)
    product = np.cos(np.deg2rad(lat1)) * np.cos(np.deg2rad(lat2))
    a = np.clip(np.sin(north / 2)**2 + product * np.sin(east / 2)**2, 0, 1)
    return 2 * EARTH_KM * np.arctan2(np.sqrt(a), np.sqrt(1 - a))


def stratum(month, peak_ms, lon1, lat1, lon2, lat2):
    """Return the sampling label for genesis month, maximum wind and threshold endpoints."""
    if not 1 <= month <= 12 or not np.isfinite([peak_ms, lon1, lat1, lon2, lat2]).all():
        raise ValueError("Invalid month or missing stratification attribute")
    quarter = (month - 1) // 3 + 1
    band = np.searchsorted(BANDS_MS, peak_ms, side="right")
    far = displacement(lon1, lat1, lon2, lat2) >= LONG_TRACK_KM
    return f"{sector(lon1, lat1)}|Q{quarter}|V{band}|D{int(far)}"


def track_stratum(year, seed_month, seconds, lon, lat, vmax_ms):
    """Classify a native track from seed-relative time, positions in degrees and wind in m/s."""
    time, x, y, wind = (np.asarray(v, float) for v in (seconds, lon, lat, vmax_ms))
    if wind.ndim != 1 or not (time.shape == x.shape == y.shape == wind.shape):
        raise ValueError("Track coordinates, times and winds must align")
    valid = np.isfinite(wind)
    if not all(np.array_equal(valid, np.isfinite(v)) for v in (x, y)) or np.any(np.diff(valid.astype(int)) > 0):
        raise ValueError("Only common trailing gaps are allowed")
    hits = np.flatnonzero(valid & (wind >= GENESIS_MS))
    if not hits.size:
        raise ValueError("Track never reaches tropical storm strength")
    i, j = hits[0], hits[-1]
    genesis = datetime(year, seed_month, SEED_DAY) + timedelta(seconds=float(time[i]))
    return stratum(genesis.month, wind[valid].max(), x[i], y[i], x[j], y[j])


def allocation(counts, size=SAMPLE_SIZE):
    """Return the proportional allocation in sorted stratum order, capped by population."""
    total = np.asarray(counts)
    if total.ndim != 1 or total.dtype.kind not in "iu" or np.any(total < 1):
        raise ValueError("Expected positive integer stratum counts")
    take = np.minimum(total, MIN_SAMPLE)
    if not isinstance(size, (int, np.integer)) or not take.sum() <= size <= total.sum():
        raise ValueError("Sample size incompatible with stratum counts")
    for _ in range(int(size - take.sum())):
        priority = np.where(take < total, total / (take + 1.0), -np.inf)
        take[priority.argmax()] += 1
    return take


def draw(labels, size=SAMPLE_SIZE, seed=SAMPLE_SEED):
    """Return parent positions in catalog order and their inclusion probabilities."""
    if np.ndim(labels) != 1:
        raise ValueError("Supply one stratum label per parent event")
    _, group, counts = np.unique(labels, return_inverse=True, return_counts=True)
    take = allocation(counts, size)
    rng = np.random.Generator(np.random.PCG64(seed))
    samples = [rng.permutation(np.flatnonzero(group == i))[:n] for i, n in enumerate(take)]
    rows = np.sort(np.concatenate(samples))
    return rows, (take / counts)[group[rows]]


def outer_radii(count=YEARS * TRACKS_PER_YEAR):
    """Return outer radii in meters in parent track order, before sample selection."""
    if count < 1:
        raise ValueError("Expected at least one parent track")
    low, middle, high = RADIUS_KM
    sigma = (math.log(high) - math.log(low)) / (2 * NORMAL_Q75)
    normal = np.random.Generator(np.random.PCG64(RADIUS_SEED)).standard_normal(count)
    km = np.exp(math.log(middle) + sigma * normal)
    # Round in millimeters before converting to meters.
    return np.rint(km * 1_000_000) / 1000
