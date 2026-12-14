"""Water depths with and without tropical cyclone rainfall.

Grid design (Eilander et al., 2023) uses HydroMT 0.4.5 / 0.10.0 (MIT)
and HydroMT-SFINCS 0.2.1 / 1.1.0 (GPL-3.0). SFINCS 2.1.1 Dollerup
(GPL-3.0) simulates inundation (Leijnse et al., 2021). CaMa-Flood
4.30 (Apache-2.0) supplies upstream discharge (Yamazaki et al., 2011).
"""

from typing import NamedTuple

import numpy as np

GRID_M = 100  # Eilander et al. (2023), regular UTM grid.
CONNECTIVITY = 8  # D8 terrain adjustment in HydroMT-SFINCS 0.2.1.
RIVER_AREA_KM2 = 100  # Eilander et al. (2023), section 3.2.1.
MANNING_LAND = 0.1  # Eilander et al. (2023), floodplain.
MANNING_RIVER = 0.03  # Eilander et al. (2023), channels.
MANNING_SEA = 0.02  # Eilander et al. (2023), sea.
SHORE_M = 0.0  # Study elevation split for channel-free grids.
ALPHA = 0.5  # Eilander et al. (2023), Courant factor.
THETA = 1.0  # Dollerup momentum solver, no spatial smoothing.
OUTPUT_THRESHOLD_M = 0.05  # Dollerup depth reporting threshold.
STEP_S = 5  # Study time step cap.
REFRESH_S = 60  # Study precipitation refresh interval.
WARMUP_H = 744  # Study initialization from zero rainfall.
RECESSION_H = 120  # Five additional days (Grimley et al., 2026).
GCN_NODATA = 255  # GCN250 ARC II, Jaafar et al. (2019).
CN_MAX = 100  # HydroMT-SFINCS cn_to_s assigns zero retention to missing CN.
RETENTION_MM = 254.0  # SCS curve number relation, 10 inches in mm.
ABSTRACTION = 0.2  # SCS initial abstraction fraction, HEC-HMS equation 2.


def prepare_terrain(model, envelope, domain, epsg, *, rivers=False):
    """Return a HydroMT-SFINCS 0.2.1 model with MERIT hydrography and optional channel beds.

    Supply an empty model with MERIT Hydro, GRWL and Lin river sources registered.
    The envelope bounds the grid and the domain polygon selects active cells.
    """
    model.setup_region(region={"geom": envelope})
    model.setup_topobathy(topobathy_fn="merit_hydro", res=GRID_M, crs=epsg, reproj_method="bilinear")
    model.setup_mask(mask_fn=domain, drop_area=0., connectivity=CONNECTIVITY, all_touched=True, reset_mask=True)
    model.setup_river_hydrography(hydrography_fn="merit_hydro", adjust_dem=True, outlets="edge")
    if rivers:
        model.setup_river_bathymetry(
            river_geom_fn="rivers_lin2019_v1", river_mask_fn="grwl_mask", rivwth_method="mask",
            river_upa=RIVER_AREA_KM2, constrain_estuary=True,
        )
        model.setup_manning_roughness(lulc_fn=None, riv_man=MANNING_RIVER,
                                      lnd_man=MANNING_LAND, sea_man=MANNING_SEA)
    return model


def configure_sfincs(model, domain, outlets, curve_numbers, *, rivers=False):
    """Configure a migrated HydroMT-SFINCS 1.1.0 grid with buffered outflow polygons."""
    model.setup_mask_active(mask=None if rivers else domain, drop_area=0., fill_area=0.,
                            zmin=-np.inf, connectivity=CONNECTIVITY, all_touched=True, reset_mask=not rivers)
    if not rivers:
        model.setup_manning_roughness(datasets_rgh=[], manning_land=MANNING_LAND,
                                      manning_sea=MANNING_SEA, rgh_lev_land=SHORE_M)
    model.setup_cn_infiltration(cn=curve_numbers, antecedent_moisture="avg", reproj_method="med")
    model.setup_mask_bounds(btype="outflow", include_mask=outlets, all_touched=True, reset_bounds=True)
    model.setup_config(alpha=ALPHA, theta=THETA, advection=0, qinf=0., huthresh=OUTPUT_THRESHOLD_M,
                       dtmax=STEP_S, dtwnd=REFRESH_S, amprblock=1)
    return model


def simulation_window(first, last):
    """Return the start of dry initialization, storm start and simulation stop in UTC."""
    first, last = np.datetime64(first, "s"), np.datetime64(last, "s")
    if last < first or (last - first) % np.timedelta64(1, "h"):
        raise ValueError("Expected an ordered hourly timeline")
    return first - np.timedelta64(WARMUP_H, "h"), first, last + np.timedelta64(RECESSION_H, "h")


def paired_rain(rain_mm_h):
    """Return hourly storm and background forcing with a dry tail after the last track sample."""
    rain = np.asarray(rain_mm_h, np.float32)
    if rain.ndim < 1 or not len(rain) or np.any((rain < 0) | ~np.isfinite(rain)):
        raise ValueError("Supply complete nonnegative hourly rainfall")
    storm = np.zeros((len(rain) + RECESSION_H, *rain.shape[1:]), np.float32)
    storm[:len(rain)] = rain
    return storm, np.zeros_like(storm)


def map_rain(model, precip):
    """Return distributed mm/h forcing from a timed HydroMT-SFINCS 1.1.0 model.

    Supply a georeferenced precip variable in mm per hourly step with time, y and x axes.
    """
    model.setup_precip_forcing_from_grid(precip=precip, aggregate=False)
    field = model.forcing["precip_2d"]
    field.attrs["units"] = "mm h-1"
    return field.transpose("time", "y", "x")


def hourly_runoff(rain_mm_h, curve_number):
    """Return increments of cumulative SCS runoff in mm, with time on the first axis."""
    rain = np.asarray(rain_mm_h, float)
    if rain.ndim < 1 or np.any((rain < 0) | ~np.isfinite(rain)):
        raise ValueError("Rainfall must be finite and nonnegative")
    cn = np.broadcast_to(np.asarray(curve_number, float), rain.shape[1:])
    cn = np.where(cn == GCN_NODATA, CN_MAX, cn)
    if not np.all((cn > 0) & (cn <= CN_MAX)):
        raise ValueError("Expected GCN250 numbers in (0, 100] or its nodata code")
    # Upstream routing uses unrounded retention at the original soil pixels.
    storage = RETENTION_MM * CN_MAX / cn - RETENTION_MM
    total = rain.cumsum(axis=0)
    excess = total - ABSTRACTION * storage
    runoff = np.divide(excess**2, total + (1 - ABSTRACTION) * storage,
                       out=np.zeros_like(total), where=excess > 0)
    return np.diff(runoff, axis=0, prepend=0.)


def cama_forcing(runoff_mm, area_m2, catchment, catchment_area_m2, background_mm_h):
    """Return hourly CaMa-Flood event and background forcing in mm/h on active catchments.

    Each column of runoff holds a pixel or group with common rainfall, soil and
    zero-based catchment index. The background is the mapped mean hourly rate.
    """
    runoff = np.asarray(runoff_mm, float)
    area, node = np.asarray(area_m2, float), np.asarray(catchment)
    basin, mean = np.asarray(catchment_area_m2, float), np.asarray(background_mm_h, np.float32)
    if runoff.ndim != 2 or runoff.shape[1:] != area.shape or node.shape != area.shape:
        raise ValueError("Expected time by pixel runoff and matching pixel areas and catchments")
    if basin.ndim != 1 or mean.shape != basin.shape or node.dtype.kind not in "iu":
        raise ValueError("Expected one mean rate per catchment and integer pixel assignments")
    if np.any((node < 0) | (node >= len(basin))):
        raise ValueError("Each pixel must map to one active catchment")
    if any(not np.isfinite(v).all() for v in (basin, area, mean, runoff)):
        raise ValueError("Missing area or runoff")
    if np.any(basin <= 0) or np.any(area <= 0) or np.any(runoff < 0) or np.any(mean < 0):
        raise ValueError("Expected positive areas and nonnegative runoff")
    base = np.broadcast_to(mean, (len(runoff), len(basin)))
    event = base.copy()
    for i, q in enumerate(runoff):
        volume = np.bincount(node, weights=q * area / 1000, minlength=len(basin))
        event[i] = mean + volume / basin * 1000
    return event, base


def sfincs_discharge(outflw_m3s, inflow_indices):
    """Return a SFINCS time and discharge table from signed CaMa-Flood hourly means.

    Columns of outflw are active nodes. Select unique, non-nested nodes in
    the order of SFINCS sources. The time column is seconds from storm start.
    """
    q, nodes = np.asarray(outflw_m3s, np.float32), np.asarray(inflow_indices)
    if q.ndim != 2 or not len(q) or nodes.ndim != 1 or not len(nodes):
        raise ValueError("Expected hourly discharge and inflow indices")
    if nodes.dtype.kind not in "iu" or np.any((nodes < 0) | (nodes >= q.shape[1])) or len(np.unique(nodes)) != len(nodes):
        raise ValueError("Select each active inflow once")
    selected = q[:, nodes]
    if not np.isfinite(selected).all():
        raise ValueError("Missing discharge at an inflow")
    # Repeated boundaries preserve interval means under linear interpolation.
    clock = np.repeat(np.arange(len(q) + 2), 2)[1:-2] * 3600
    clock[-1] += 3600  # Extend the last value through the terminal interpolation point.
    values = np.repeat(selected, 2, axis=0)
    return np.column_stack((clock, np.vstack((values, selected[-1]))))


def _rounding_bounds(value):
    """Return the midpoints to the adjacent single-precision values."""
    v = np.asarray(value, np.float32)
    exact = v.astype(float)
    return ((exact + np.nextafter(v, np.float32(-np.inf))) / 2,
            (exact + np.nextafter(v, np.float32(np.inf))) / 2)


class PeakDepth(NamedTuple):
    """Maximum water depth and reporting bounds in meters on the active grid."""

    nominal: np.ndarray
    lower: np.ndarray
    upper: np.ndarray
    censored: np.ndarray


def peak_depth(level_m, bed_m, active, *, fill, snapshots_m=None, point_m=None,
               point_cells=None, threshold_m=OUTPUT_THRESHOLD_M):
    """Recover SFINCS peak depths from single-precision stage maxima and bed elevations.

    Stage maxima and optional depth snapshots have time first. The initial depth
    belongs to the closed window. Half-hour point depths start at the same time.
    """
    stage = np.asarray(level_m, np.float32)
    bed = np.asarray(bed_m, np.float32).astype(float)
    active = np.asarray(active, bool)
    limit = np.float32(threshold_m)
    if bed.ndim != 2 or active.shape != bed.shape or stage.shape[1:] != bed.shape or not len(stage):
        raise ValueError("Expected an active grid, bed and matching level grids")
    valid = (stage != fill) & active
    if not np.isfinite(bed[active]).all() or not np.isfinite(stage[valid]).all() or limit <= 0:
        raise ValueError("Invalid SFINCS depth inputs")
    if np.any(valid & (stage - bed.astype(np.float32) <= limit)):
        raise ValueError("Reported depth must exceed the output threshold")
    reported = valid.any(axis=0)
    peak = np.where(valid, stage, -np.inf).max(axis=0)
    lo, hi = _rounding_bounds(np.where(reported, peak, 0.))
    nominal = np.where(reported, peak.astype(float) - bed, np.nan)
    lower = np.where(reported, np.maximum(0., lo - bed), 0.)
    # A missing peak can lie anywhere below the writer's reporting threshold.
    ceiling = bed + _rounding_bounds(limit)[1]
    rounded = ceiling.astype(np.float32)
    last = np.where(rounded > ceiling, np.nextafter(rounded, np.float32(-np.inf)), rounded)
    upper = np.maximum(0., np.where(reported, hi, _rounding_bounds(last)[1]) - bed)
    if snapshots_m is not None:
        saved = np.asarray(snapshots_m, np.float32)
        if saved.shape[1:] != bed.shape or not len(saved) or not np.isfinite(saved[:, active]).all():
            raise ValueError("Incomplete depth snapshots")
        low, high = _rounding_bounds(saved)
        if np.any((low[1:] > upper) & active):
            raise ValueError("Saved depth exceeds the reported maximum")
        upper = np.maximum(upper, np.where(saved[0] < 0, limit, high[0]))
        lower = np.maximum(lower, low.max(axis=0))
    if point_m is not None:
        points = np.asarray(point_m, np.float32)
        cells = np.asarray(point_cells)
        if points.ndim != 2 or cells.shape != (points.shape[1], 2) or not np.isfinite(points).all():
            raise ValueError("Expected half-hour observations and row-column pairs")
        if not len(points) or cells.dtype.kind not in "iu" or np.any((cells < 0) | (cells >= bed.shape)):
            raise ValueError("Point histories require valid grid coordinates")
        where = tuple(cells.T)
        if not active[where].all():
            raise ValueError("Observation outside the active grid")
        # Only the hourly samples enter peak reconstruction.
        hourly = _rounding_bounds(points[::2])[0].max(axis=0)
        lower[where] = np.maximum(lower[where], hourly)
    if np.any(active & (lower > upper)):
        raise ValueError("Snapshots exceed the reported peak interval")
    lower[~active] = upper[~active] = np.nan
    return PeakDepth(nominal, lower, upper, active & ~reported)


def damage_difference(event_loss, background_loss):
    """Return the signed difference after evaluating damage in each simulation separately."""
    event, background = np.asarray(event_loss, float), np.asarray(background_loss, float)
    if event.shape != background.shape:
        raise ValueError("The storm and background must cover the same assets")
    return event - background
