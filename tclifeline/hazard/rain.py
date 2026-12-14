"""Cyclone rainfall from hourly wind profiles (Zhu et al., 2013, Lu et al., 2018).

The study couples C15 to CLIMADA core 6.1.0 and Petals 6.2.0 (GPL-3.0).
The humidity adapter uses Emanuel’s MATLAB scripts v6.4 (WindRiskTech,
no package license stated). Five mechanisms drive ascent (Xi et al., 2020).
"""

import numpy as np

from .wind import RANGE_M, companion_wind

KNOT_MS = 1852.0 / 3600.0  # International nautical mile per hour.
MS_TO_KNOT = 3600.0 / 1852.0  # Inverse conversion for Emanuel v6.4 inputs.
NM_PER_DEG = 60.0  # Emanuel v6.4, utrans, nautical miles per degree.
MIN_TEMP_K = 100.0  # Emanuel v6.4, qs900b, fill cutoff.
MOTION_SMOOTHING = 0.4  # Emanuel v6.4, utrans.
DRIFT_MS = 1.5  # Emanuel v6.4, raingen.
SHEAR_FACTOR = 5.0  # Emanuel v6.4, raingen.
EFFICIENCY = 0.9  # Xi et al. (2020), section 2a.
DENSITY_RATIO = 0.0012  # Lu et al. (2018), equation 1.
ASCENT_LIMIT_MS = 7.0  # Emanuel v6.4, pointwshortnqdx.
SUBSIDENCE_MS = 0.005  # Lu et al. (2018), radiative cooling.
MS_TO_MM_H = 3_600_000.0  # Meters per second to millimeters per hour.
RADIAL_STEP_M = 2000.0  # CLIMADA Petals, _centr_distances.
MIN_DRAG = 0.001  # CLIMADA Petals, _w_frict_stretch.
EYE_EXCLUSION_M = 1.0  # CLIMADA Petals, compute_rain.
TRACK_LIMIT_KM = 200.0  # Study adaptation of Gori et al. (2022) and Grimley et al. (2026).
MIN_WIND_MS = 12.0  # Study hourly screen informed by Emanuel et al. (2008).
MIN_DEPTH_MM = 50.0  # Study domain-mean threshold for water depth simulation.


def translation_knots(lat_deg, lon_deg):
    """Return smoothed eastward and northward track motion in knots for the shear proxy."""
    lat, lon = np.asarray(lat_deg, float), np.asarray(lon_deg, float)
    if lat.ndim != 1 or lat.shape != lon.shape or len(lat) < 4:
        raise ValueError("Endpoint extrapolation needs at least four consecutive hourly positions")
    delta_lon = (lon[2:] - lon[:-2] + 180) % 360 - 180
    motion = np.empty((2, len(lat)))
    motion[0, 1:-1] = (NM_PER_DEG / 2) * np.cos(np.radians(lat[1:-1])) * delta_lon
    motion[1, 1:-1] = (NM_PER_DEG / 2) * (lat[2:] - lat[:-2])
    motion[:, 0] = 2 * motion[:, 1] - motion[:, 2]
    motion[:, -1] = 2 * motion[:, -2] - motion[:, -3]
    motion[:, 1:-1] += MOTION_SMOOTHING * (
        motion[:, :-2] + motion[:, 2:] - 2 * motion[:, 1:-1]
    )
    return motion[0], motion[1]


def shear(east_knots, north_knots, u850_ms, v850_ms, lat_deg, initial_lat_deg):
    """Return eastward and northward synthetic shear in m/s from motion relative to 850 hPa flow."""
    if initial_lat_deg == 0:
        raise ValueError("The drift sign requires a non-equatorial initial latitude")
    drift_knots = DRIFT_MS * MS_TO_KNOT * np.sign(initial_lat_deg)
    u = np.asarray(east_knots) - np.asarray(u850_ms) * MS_TO_KNOT
    v = np.asarray(north_knots) - drift_knots * np.cos(np.radians(lat_deg))
    v = v - np.asarray(v850_ms) * MS_TO_KNOT
    return SHEAR_FACTOR * KNOT_MS * u, SHEAR_FACTOR * KNOT_MS * v


def warm_core_ratio(qs900b, temperature_600_k, circular_ms):
    """Return 950 hPa saturation mixing ratio in kg/kg from Emanuel's two-output qs900b.

    The supplied callable accepts 600 hPa temperature in K and circular wind in knots.
    """
    temp, speed = np.asarray(temperature_600_k, float), np.asarray(circular_ms, float)
    if temp.shape != speed.shape or not np.all((temp > MIN_TEMP_K) & (speed >= 0)):
        raise ValueError("Expected aligned valid temperatures and circular winds")
    q950, _ = qs900b(temp, speed * MS_TO_KNOT)
    ratio = np.asarray(q950, float).reshape(temp.shape)
    if np.any(~np.isfinite(ratio) | (ratio <= 0)):
        raise ValueError("A finite positive saturation mixing ratio is required")
    return ratio


def rain_rate(q950, friction_stretch_ms, terrain_ms, shear_ms):
    """Return rain in mm/h from mixing ratio (kg/kg) and vertical velocities (m/s).

    Petals combines frictional convergence and vortex stretching in one radial derivative.
    """
    upward = np.asarray(friction_stretch_ms) + terrain_ms + shear_ms
    # The cap precedes radiative subsidence in Emanuel v6.4 and Petals.
    ascent = np.fmax(np.fmin(upward, ASCENT_LIMIT_MS) - SUBSIDENCE_MS, 0)
    return MS_TO_MM_H * EFFICIENCY * DENSITY_RATIO * (np.asarray(q950) * ascent)


def _profile_winds(profiles, radius_m, active, shift):
    """Return C15 wind at current radii using profiles shifted by one hour or unshifted."""
    values = np.zeros_like(radius_m, dtype=float)
    # Shifted profiles include the first physical sample in the centered derivative.
    stop = len(profiles) - int(shift != 0)
    for hour in range(1, stop):
        radii, winds, _ = profiles[hour + shift]
        query = radius_m[hour, active[hour]]
        if np.any(query > radii[-1]):
            raise ValueError("Active radial query exceeds the C15 outer radius")
        values[hour, active[hour]] = np.interp(query, radii, winds)
    return values


def tcr_field(track, centroids, profiles, elevation_tif, drag_tif):
    """Return unsmoothed hourly TCR rates (time by cell, mm/h) before the study wind screen.

    Supply an hourly CLIMADA track with q950, ushear and vshear, a latitude-longitude
    array in degrees, and one (radius_m, wind_ms, rmax_m) profile per hour.
    """
    from climada_petals.hazard import tc_rainfield as tcr

    cells = np.asarray(centroids, float)
    if cells.ndim != 2 or cells.shape[1] != 2:
        raise ValueError("Expected latitude and longitude columns")
    if len(profiles) != track.sizes["time"] or len(profiles) < 3:
        raise ValueError("Centered time differences require at least three aligned profiles")
    if not all(name in track for name in ("q950", "ushear", "vshear")):
        raise ValueError("Supply warm-core humidity and the two shear components")
    si = tcr._track_to_si_with_q_and_shear(track, metric="geosphere")
    distance = tcr._centr_distances(si, cells, metric="geosphere", res_radial_m=RADIAL_STEP_M)
    active = (distance[""] > EYE_EXCLUSION_M) & (distance[""] <= RANGE_M)
    field = np.zeros(active.shape)
    reachable = active.any(axis=0)
    if not reachable.any():
        return field
    cells, active = cells[reachable], active[:, reachable]
    distance = {name: value[:, reachable] for name, value in distance.items()}
    r = distance[""]
    v = _profile_winds(profiles, r, active, 0)
    vmax = si["vmax"].values[:, None]
    f = si["cp"].values[:, None]
    rmax = np.asarray([profile[2] for profile in profiles])[:, None]
    north, east = np.moveaxis(distance["dir"], -1, 0)
    winds = {
        "r,t": v,
        "dir": si.attrs["latsign"] * np.stack((east, -north), axis=-1),
        "nocoriolis": np.where(active, companion_wind(r, v, rmax, vmax, f), 0),
    }
    winds["nocoriolis"][0] = 0
    for side in ("+", "-"):
        for offset, shift in (("", 0), ("+", 1), ("-", -1)):
            winds[f"r{side},t{offset}"] = _profile_winds(profiles, distance[side], active, shift)
        winds[f"r{side}h,t"] = (v + winds[f"r{side},t"]) / 2

    with np.errstate(divide="ignore", invalid="ignore"):
        dynamic = tcr._w_frict_stretch(
            si, distance, winds, cells, res_radial_m=RADIAL_STEP_M,
            c_drag_tif=drag_tif, min_c_drag=MIN_DRAG,
        )
    terrain = tcr._w_topo(si, distance, winds, cells, elevation_tif=elevation_tif)
    baroclinic = tcr._w_shear(si, distance, winds, res_radial_m=RADIAL_STEP_M)
    rates = rain_rate(si["q950"].values[:, None], dynamic, terrain, baroclinic)
    field[:, reachable] = np.where(active, rates, 0.0)
    return field


def retained_rain(rates_mm_h, circular_ms):
    """Return hourly rates at all cells, zeroing hours with axisymmetric wind below 12 m/s."""
    rates, wind = np.asarray(rates_mm_h, float), np.asarray(circular_ms, float)
    if rates.ndim != 2 or wind.shape != (rates.shape[0],):
        raise ValueError("Each row of rain rates needs one axisymmetric wind speed")
    if not np.isfinite(wind).all() or np.any(wind < 0):
        raise ValueError("Axisymmetric wind speeds must be finite and nonnegative")
    return np.where(wind[:, None] >= MIN_WIND_MS, rates, 0.0)


def mean_depth(rates_mm_h, overlap_m2, domain_m2=None):
    """Return the area-weighted storm total in mm from hourly rates and cell overlaps.

    Supply the full domain area when omitting cells with known zero contribution.
    """
    rates, area = np.asarray(rates_mm_h, float), np.asarray(overlap_m2, float)
    if rates.ndim != 2 or area.shape != (rates.shape[1],):
        raise ValueError("Expected a time-by-cell array and one area per cell")
    if np.any(~np.isfinite(rates) | (rates < 0)) or np.any(~np.isfinite(area) | (area < 0)):
        raise ValueError("Rain and cell areas must be finite and nonnegative")
    domain = area.sum() if domain_m2 is None else domain_m2
    if not np.isfinite(domain) or domain <= 0:
        raise ValueError("Model domain must have positive area")
    return float(np.dot(rates.sum(axis=0), area) / domain)


def requires_water_depth(track_distance_km, domain_depth_mm):
    """Return whether a storm passes both the track-to-domain and rainfall screens."""
    values = np.asarray([track_distance_km, domain_depth_mm], float)
    if np.any(~np.isfinite(values) | (values < 0)):
        raise ValueError("Expected finite nonnegative track distance and domain depth")
    return track_distance_km <= TRACK_LIMIT_KM and domain_depth_mm >= MIN_DEPTH_MM


simulate_flood = requires_water_depth
