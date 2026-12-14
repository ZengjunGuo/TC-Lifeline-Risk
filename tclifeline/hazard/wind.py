"""Hourly 10 m marine wind and land gusts (Chavas et al., 2015, Yang et al., 2014).

Supply the C15 v1.0 Python outer-radius solver (CC0-1.0) and the hill routine from
Wind_multipliers tree 127f78b (GPL-3.0). Track rotation follows CLIMADA 6.1.0
(GPL-3.0). The companion wind uses the momentum convention of Emanuel v6.4
(no package license stated) for the rainfall calculation.
"""

import math
from typing import NamedTuple

import numpy as np

EARTH_M = 6_371_008.8  # Mean Earth radius, IUGG
ROTATION_S = 7.2921159e-5  # Study angular velocity, radians per second
GRID_DEG = 0.05  # Xi et al. (2020)
RANGE_M = 300_000.0  # CLIMADA Petals 6.2.0, common evaluation domain
TRANSLATION_FRACTION = 0.55  # Lin & Chavas (2012), paragraph 12
TURN_DEG = 20.0  # Lin & Chavas (2012), paragraph 12
C15_OPTIONS = (0, 0.0015, 0.002, 0, 1.0, 0, 0.15)  # C15 v1.0 outer-radius example
MEAN_RATIO = 0.8141998573808944  # Simiu et al. (2007), p. 1044, z0 = 0.0005 to 0.02 m
MARINE_FACTOR = 1.1116453565632316  # Harper et al. (2010), Appendix D, 60 s at sea
OPEN_FACTOR = 1.483395063855222  # Harper et al. (2010), Appendix D, 3 s over open land
OPEN_GUST = MEAN_RATIO * OPEN_FACTOR / MARINE_FACTOR  # Harper et al. (2010), Appendix E
SECTORS = 8  # Yang et al. (2014), Section 3.2.4
FETCH_M = 1000.0  # Yang et al. (2014), Section 3.2.4
PROFILE_STEP_M = 30.0  # Study elevation sampling
HALF_SPAN_M = 6000  # Study profile extent on each side
MIN_HILL_M = 10  # Wind_multipliers, mh_calc
HILL_BREAK = 1.4  # Yang et al. (2014), Section 3.4.2
HILL_REDUCTION = (0.95, 0.90)  # Yang et al. (2014), Section 3.4.2
WATER_M = (0.002, 0.02)  # Yang et al. (2014), Section 3.2.2
FOREST_M = (1.0, 0.08)  # Yang et al. (2014), Table 3.2, closed and open
ROUGHNESS_M = (0.002, 2.0)  # Yang et al. (2014), Table 3.2
BASE_CLASSES = (20, 30, 40, 50, 60, 70, 90, 100)  # LC100 and WindKit 2.2.0 GWA4 crosswalk
CLOSED_FOREST = (111, 116)  # LC100 closed forest class range
OPEN_FOREST = (121, 126)  # LC100 open forest class range
WATER_CLASSES = (80, 200)  # LC100 inland and open water
TERRAIN_ORIGIN = (2.0, 4.0)  # Yang et al. (2014), Eq. 5, length in meters and category
CYCLONIC_RANGE = (1.5, 3.5, 0.89)  # Yang et al. (2014), Table 3.3, category anchors and upper factor
FETCH_TOL = 1e-8  # Study ray intersection tolerance, fraction of fetch
BOUND_TOL = 1e-10  # Study containment tolerance for multiplier bounds
SPEED_TOL = 2e-5  # Study tolerance for independently rounded float32 vectors, m/s


class Wind(NamedTuple):
    """Hourly marine speeds and eastward and northward components by grid cell."""

    speed_ms: np.ndarray
    u_ms: np.ndarray
    v_ms: np.ndarray
    active: np.ndarray

    @property
    def peak_ms(self):
        """Return the maximum one-minute wind at each cell in the moving domain."""
        return np.fmax.reduce(np.where(self.active, self.speed_ms, np.nan), axis=0)


class Gust(NamedTuple):
    """Lower and upper gusts for identified peaks, mapped hours and exposure bounds."""

    peak_ms: np.ndarray
    supported_ms: np.ndarray
    bounded_ms: np.ndarray


def c15_profile(solver, vmax_ms, outer_radius_m, latitude_deg):
    """Return radius (m), circular wind (m/s) and radius of maximum wind (m).

    Pass the Python ER11E04_nondim_r0input callable and the azimuthal maximum.
    """
    f = abs(2 * ROTATION_S * math.sin(math.radians(latitude_deg)))
    if not (vmax_ms > 0 and outer_radius_m > 0 and f > 0):
        raise ValueError("C15 requires positive intensity, outer radius and Coriolis magnitude")
    r, wind, _, _, rmax = solver(vmax_ms, outer_radius_m, f, *C15_OPTIONS)
    r, wind = np.asarray(r, float), np.asarray(wind, float)
    if (r.ndim != 1 or len(r) < 2 or r.shape != wind.shape or not np.isfinite(r + wind).all()
            or np.any(np.diff(r) <= 0) or not 0 < rmax < outer_radius_m or r[-1] > outer_radius_m):
        raise ValueError("Invalid outer-radius profile")
    # The regular radial grid can end just inside the radius of vanishing wind.
    interior = r < outer_radius_m
    return np.append(r[interior], outer_radius_m), np.append(wind[interior], 0.0), rmax


def companion_wind(radius_m, wind_ms, rmax_m, vmax_ms, coriolis_s):
    """Return the zero-Coriolis wind (m/s) at the same normalized angular momentum."""
    r, v = np.broadcast_arrays(np.asarray(radius_m, float), np.asarray(wind_ms, float))
    f = np.abs(coriolis_s)
    if np.any(r < 0):
        raise ValueError("Radius cannot be negative")
    momentum = r * v + 0.5 * f * r**2
    fraction = momentum / (rmax_m * vmax_ms + 0.5 * f * rmax_m**2)
    return np.divide(rmax_m * vmax_ms * fraction, r, out=np.zeros_like(fraction), where=r > 0)


def _geometry(lat, lon, point_lat, point_lon):
    """Return great-circle range (m) and outward bearing at each point (radians)."""
    eye = math.radians(lat)
    phi = np.deg2rad(point_lat)
    delta = (np.deg2rad(point_lon - lon) + np.pi) % (2 * np.pi) - np.pi
    hav = np.sin((phi - eye) / 2)**2 + math.cos(eye) * np.cos(phi) * np.sin(delta / 2)**2
    arc = 2 * np.arcsin(np.sqrt(np.clip(hav, 0, 1)))
    east = np.sin(delta) * math.cos(eye)
    north = np.sin(phi) * math.cos(eye) * np.cos(delta) - np.cos(phi) * math.sin(eye)
    bearing = np.where(arc <= np.finfo(float).eps, 0.0, np.arctan2(east, north))
    return EARTH_M * arc, bearing


def wind_field(solver, lat, lon, circular_ms, u_ms, v_ms, outer_radius_m, point_lat, point_lon):
    """Return marine winds over all hourly eye positions and grid points.

    Coordinates are degrees. The eastward and northward storm motion components
    u_ms and v_ms use m/s. One outer radius applies to the whole storm.
    """
    lat, lon, intensity, u, v = [np.asarray(a, float) for a in (lat, lon, circular_ms, u_ms, v_ms)]
    pts = np.asarray(point_lat, float), np.asarray(point_lon, float)
    if lat.ndim != 1 or not lat.size or any(a.shape != lat.shape for a in (lon, intensity, u, v)):
        raise ValueError("Provide aligned hourly storm vectors")
    if pts[0].ndim != 1 or pts[0].shape != pts[1].shape or not np.isfinite(pts).all():
        raise ValueError("Provide paired grid coordinates")
    if not np.isfinite([lat, lon, intensity, u, v]).all():
        raise ValueError("Storm inputs must be finite")
    sign = -1 if np.count_nonzero(lat < 0) > np.count_nonzero(lat > 0) else 1
    turn = math.radians(sign * TURN_DEG)
    east = TRANSLATION_FRACTION * (u * math.cos(turn) - v * math.sin(turn))
    north = TRANSLATION_FRACTION * (u * math.sin(turn) + v * math.cos(turn))
    speed, zonal, meridional = np.full((3, lat.size, pts[0].size), np.nan, dtype=np.float32)
    for t in range(lat.size):
        distance, bearing = _geometry(lat[t], lon[t], *pts)
        mask = distance <= RANGE_M
        if not mask.any() or np.any(distance[mask] > outer_radius_m):
            raise ValueError("Hourly grid must intersect the domain and stay inside the wind profile")
        r, wind, _ = c15_profile(solver, intensity[t], outer_radius_m, lat[t])
        speed_rot = sign * np.interp(distance[mask], r, wind)
        ux = east[t] - speed_rot * np.cos(bearing[mask])
        vy = north[t] + speed_rot * np.sin(bearing[mask])
        speed[t, mask] = np.hypot(ux, vy)
        zonal[t, mask], meridional[t, mask] = ux, vy
    if np.any(~np.isfinite(speed).any(axis=0)):
        raise ValueError("Grid contains points outside the storm footprint")
    return Wind(speed, zonal, meridional, np.isfinite(speed))


def dem_centers(x, y, transform):
    """Return containing cell centers in the source CRS for a GDAL affine transform."""
    x0, dx, skew_x, y0, skew_y, dy = transform
    det = dx * dy - skew_x * skew_y
    if det == 0:
        raise ValueError("Singular DEM transform")
    x, y = np.asarray(x, float), np.asarray(y, float)
    # Form the inverse affine before flooring so points on pixel boundaries retain ownership.
    a, b, d, e = np.array([dy, -skew_x, -skew_y, dx]) * (1 / det)
    col = np.floor(a * x + b * y - (a * x0 + b * y0))
    row = np.floor(d * x + e * y - (d * x0 + e * y0))
    return (dx * (col + 0.5) + skew_x * (row + 0.5) + x0,
            skew_y * (col + 0.5) + dy * (row + 0.5) + y0)


dem_centres = dem_centers


def wind_cell(lat, lon):
    """Return nearest wind-grid indices for DEM centers in geographic degrees."""
    lat, lon = np.broadcast_arrays(np.asarray(lat, float), np.asarray(lon, float))
    if not np.isfinite(lat + lon).all() or np.any(abs(lat) > 90):
        raise ValueError("Invalid geographic coordinates")
    half = round(180 / GRID_DEG)
    x = np.rint(((lon + 180) % 360 - 180) / GRID_DEG).astype(int)
    return np.rint(lat / GRID_DEG).astype(int), (x + half) % (2 * half) - half


def roughness(cover, base_z0):
    """Return lower and upper roughness lengths (m) for LC100 classes.

    Supply the GWA4 zero-displacement class lengths as a mapping from code to meters.
    """
    cover = np.asarray(cover)
    z0 = np.full((2, *cover.shape), np.nan)
    for code in BASE_CLASSES:
        if np.any(cover == code):
            z0[:, cover == code] = base_z0[code]
    z0[:, (CLOSED_FOREST[0] <= cover) & (cover <= CLOSED_FOREST[1])] = FOREST_M[0]
    z0[:, (OPEN_FOREST[0] <= cover) & (cover <= OPEN_FOREST[1])] = FOREST_M[1]
    z0[:, np.isin(cover, WATER_CLASSES)] = np.asarray(WATER_M)[:, None]
    return z0


def terrain_multiplier(z0_m):
    """Return the cyclonic 10 m multiplier for roughness length in meters."""
    z = np.asarray(z0_m, float)
    if np.any((z < ROUGHNESS_M[0]) | (z > ROUGHNESS_M[1])):
        raise ValueError("Roughness outside the tabulated range")
    length, reference = TERRAIN_ORIGIN
    low, high, factor = CYCLONIC_RANGE
    category = np.log10(z / length) + reference
    return 1 + (category - low) * (factor - 1) / (high - low)


def adjust_hill(raw):
    """Return topographic multipliers after the Yang et al. (2014) reduction."""
    raw = np.asarray(raw, float)
    reduction = np.where(raw < HILL_BREAK, *HILL_REDUCTION)
    return np.where(raw == 1, 1, raw * reduction)


def hill_factors(profiles_m, kernel=None):
    """Return eight topographic factors at each DEM center from upwind-to-downwind profiles.

    Supply Wind_multipliers' multiplier_calc and elevations at 30 m spacing.
    """
    profiles = np.asarray(profiles_m, float)
    mid = int(HALF_SPAN_M / PROFILE_STEP_M)
    if profiles.ndim != 3 or profiles.shape[1:] != (SECTORS, 2 * mid + 1):
        raise ValueError("Expected cell by eight directions by 401 elevation samples")
    raw = np.full(profiles.shape[:2], np.nan)
    for i, direction in np.ndindex(raw.shape):
        line = profiles[i, direction]
        if not np.isfinite(line).all():
            continue
        if np.ptp(np.floor(line)) < MIN_HILL_M:
            raw[i, direction] = 1
        else:
            if kernel is None:
                from topographic.multiplier_calc import multiplier_calc
                kernel = multiplier_calc
            raw[i, direction] = kernel(line, PROFILE_STEP_M)[mid, 0]
    return adjust_hill(raw)


def land_factors(cover, length_m, hills, base_z0):
    """Return mapped and bounded directional factors, each lower then upper.

    Supply LC100 codes and ray lengths (m) by DEM center, sector and segment.
    Order sectors clockwise from north. Zero-length padding is allowed.
    """
    length = np.asarray(length_m, float)
    hills = np.asarray(hills, float)
    if (length.ndim != 3 or length.shape[1] != SECTORS or np.shape(cover) != length.shape
            or hills.shape != length.shape[:2] or np.any(length < 0)):
        raise ValueError("Inconsistent land inputs or negative segment length")
    weights = length / FETCH_M
    if not np.all(np.abs(weights.sum(axis=-1) - 1) < FETCH_TOL):
        raise ValueError("Every ray must span the full upwind fetch")
    # Higher roughness gives the lower gust. Missing DEM profiles have no bound.
    factors = terrain_multiplier(roughness(cover, base_z0)[::-1])
    known = np.isfinite(factors[0])
    total = np.where(known, weights * factors, 0).sum(axis=-1)
    missing = 1 - np.minimum(np.where(known, weights, 0).sum(axis=-1), 1)
    envelope = total + missing * terrain_multiplier(ROUGHNESS_M[::-1])[:, None, None]
    mapped = np.where(missing < FETCH_TOL, total, np.nan)
    return mapped * hills, envelope * hills


def gust_peaks(wind, factors, envelope=None):
    """Return event maximum land gusts (m/s) by DEM cell for each roughness bound.

    Factors and envelopes have shape (2, cells, 8). Supply wind at the wind-grid
    node associated with each cell center, retaining the stored marine magnitude.
    """
    speed, u, v = [np.asarray(a, float) for a in wind[:3]]
    active = np.asarray(wind.active, bool)
    if speed.ndim != 2 or not (speed.shape == u.shape == v.shape == active.shape):
        raise ValueError("Expected paired hourly winds and domain mask")
    if np.any(active & ((speed < 0) | ~np.isfinite(speed + u + v))):
        raise ValueError("Missing or negative wind inside the moving domain")
    if np.any(np.abs(np.hypot(u[active], v[active]) - speed[active]) > SPEED_TOL):
        raise ValueError("Vector and magnitude disagree")
    angle = np.degrees(np.arctan2(-np.where(active, u, 0), -np.where(active, v, 0))) % 360
    width = 360 / SECTORS
    sector = np.floor((angle + width / 2) / width).astype(int) % SECTORS

    def hourly(values):
        """Return directional gusts and a mask of available hours."""
        values = np.asarray(values, float)
        if values.shape != (2, speed.shape[1], SECTORS):
            raise ValueError("Expected two factors per cell and direction")
        lo, hi = values
        if np.any((lo < 0) | (lo > hi) | (np.isfinite(lo) != np.isfinite(hi))):
            raise ValueError("Expected paired, ordered, nonnegative bounds")
        chosen = values[:, np.arange(speed.shape[1]), sector]
        valid = active & np.isfinite(chosen[0])
        return np.where(valid, speed * OPEN_GUST * chosen, np.nan), valid

    factors = np.asarray(factors, float)
    gust, mapped = hourly(factors)
    supported = np.fmax.reduce(gust, axis=1)
    complete = np.any(active, axis=0) & np.all(~active | mapped, axis=0)
    bounded = np.full_like(supported, np.nan)
    if envelope is not None:
        bounds, available = hourly(envelope)
        if np.any(envelope[0] > factors[0] + BOUND_TOL) or np.any(envelope[1] < factors[1] - BOUND_TOL):
            raise ValueError("Envelope must contain the mapped factors")
        covered = np.any(active, axis=0) & np.all(~active | available, axis=0)
        bounded = np.where(covered, np.fmax.reduce(bounds, axis=1), np.nan)
        # Missing roughness cannot change a peak above every missing hour's upper bound.
        unknown = np.max(np.where(active & ~mapped, bounds[1], -np.inf), axis=0)
        complete |= covered & (unknown <= supported[0])
    return Gust(np.where(complete, supported, np.nan), supported, bounded)
