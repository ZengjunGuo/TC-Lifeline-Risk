"""Electricity service disruption from cyclone winds and rainfall.

Wind fragility follows Mühlhofer et al. (2024), global-service-disruptions cad0633 (GPL-3.0).
The cascade uses the networks branch of climada_petals bee6d69 (LGPL-3.0).
Rainfall impacts use water depths at substation coordinates (FEMA, 2024).
"""

import numpy as np

ONSET_MS = 30.0  # Mühlhofer et al. (2024), get_selected_tcs_api and p_fail_pl.
COLLAPSE_MS = 60.0  # Mühlhofer et al. (2024), p_fail_pl.
LINE_EXPONENT = 0.6931  # Mühlhofer et al. (2024), p_fail_pl.
TOWER_LIMIT = 0.95  # Mühlhofer et al. (2024), pt_impf.
TOWER_MIDPOINT_MS = 80.0  # Mühlhofer et al. (2024), pt_impf.
TOWER_SLOPE = 0.1  # Mühlhofer et al. (2024), pt_impf, s/m.
DRAW_SEED = 47  # Mühlhofer et al. (2024), binary_impact_from_prob.
SPACING_M = 500.0  # Mühlhofer et al. (2024), Table S2.
EDGE_LIMIT_M = 500.0  # Mühlhofer et al. (2024), ImpactThresh.
STATION_LIMIT_M = 1.2192  # FEMA Hazus Inventory, Table 10-13, 4 ft.


def wind_selected(interior_wind_ms):
    """Return whether any native wind centroid strictly inside the grid region exceeds 30 m/s."""
    wind = np.asarray(interior_wind_ms, float)
    if np.any(~np.isfinite(wind) | (wind < 0)):
        raise ValueError("Regional wind speeds must be finite and nonnegative")
    return bool(np.any(wind > ONSET_MS))


def failure_probabilities(wind_ms):
    """Return line and tower probabilities at one-minute sustained wind maxima in m/s."""
    v = np.asarray(wind_ms, float)
    if np.any(~np.isfinite(v) | (v < 0)):
        raise ValueError("Point wind speeds must be finite and nonnegative")
    excess = np.clip(v, ONSET_MS, COLLAPSE_MS) - ONSET_MS
    line = np.exp(LINE_EXPONENT * excess / ONSET_MS) - 1
    tower = TOWER_LIMIT / (1 + np.exp(-TOWER_SLOPE * (v - TOWER_MIDPOINT_MS)))
    return np.where(v >= COLLAPSE_MS, 1.0, line), tower


def sample_failures(wind_ms, seed=DRAW_SEED):
    """Return line and tower failure masks in the order of points along directed edges."""
    line, tower = failure_probabilities(wind_ms)
    if line.ndim != 1:
        raise ValueError("Expected a vector of line-point wind speeds")

    def draw(p):
        """Return Bernoulli draws for the stored entries of one impact matrix."""
        # Zero line probabilities consume no draw. Tower probabilities are positive even at calm points.
        active = p > 0
        flags = np.zeros_like(active)
        flags[active] = np.random.RandomState(seed).random_sample(active.sum()) < p[active]
        return flags

    return draw(line), draw(tower)


def edge_failures(point_edge, line_failed, tower_failed, edge_count):
    """Return disconnected edges and failed line and tower lengths in meters."""
    edges = np.asarray(point_edge)
    line, tower = np.asarray(line_failed, bool), np.asarray(tower_failed, bool)
    if edges.ndim != 1 or edges.shape != line.shape or edges.shape != tower.shape:
        raise ValueError("Each point needs one parent edge and two failure states")
    if edges.size and (edges.dtype.kind not in "iu" or np.any((edges < 0) | (edges >= edge_count))):
        raise ValueError("Invalid parent edge")
    line_m, tower_m = (
        SPACING_M * np.bincount(edges[failed].astype(int), minlength=edge_count)
        for failed in (line, tower)
    )
    return np.maximum(line_m, tower_m) > EDGE_LIMIT_M, line_m, tower_m


def station_depths(depth_m, pixel_xy, supported=True):
    """Return depth in meters at inventory points, with NaN for unsupported locations.

    pixel_xy holds fractional column and row coordinates from the inverse raster transform.
    Polygon support requires full footprint coverage and a valid point cell in the footprint.
    """
    depth = np.asarray(depth_m, float)
    xy = np.asarray(pixel_xy, float)
    if depth.ndim != 2 or xy.ndim != 2 or xy.shape[1] != 2:
        raise ValueError("Expected a depth raster and a pair of pixel coordinates per station")
    col, row = np.floor(xy).astype(int).T
    valid = (row >= 0) & (row < depth.shape[0]) & (col >= 0) & (col < depth.shape[1])
    valid &= np.asarray(supported, bool)
    values = np.full(len(xy), np.nan)
    values[valid] = depth[row[valid], col[valid]]
    return values


def station_failures(event_m, background_m):
    """Return event failures, background failures and a mask of known stations.

    Both depth arrays have axes (domain, station, lower/upper bound), in meters.
    Use NaN for a missing observation. Run each bound through the cascade separately.
    """
    event, background = np.asarray(event_m, float), np.asarray(background_m, float)
    if event.ndim != 3 or event.shape != background.shape or event.shape[2] != 2:
        raise ValueError("Depths must align by domain, station and bound")
    depths = np.stack((event, background), axis=2)
    if np.any(depths < 0) or np.any(depths[..., 0] > depths[..., 1]) or np.isinf(depths).any():
        raise ValueError("Invalid station depth interval")
    complete = np.isfinite(depths).all(axis=(2, 3))
    failures = depths >= STATION_LIMIT_M
    observed = complete[:, :, None, None]
    any_failed = (observed & failures).any(axis=0)
    any_functional = (observed & ~failures).any(axis=0)
    # A disagreement in any of the four states excludes the station from both cascades.
    known = complete.any(axis=0) & ~(any_failed & any_functional).any(axis=(1, 2))
    accepted = any_failed & known[:, None, None]
    return accepted[:, 0], accepted[:, 1], known


def station_nodes(graph, line_nodes, stations):
    """Return nearest power-line vertex indices for station points on a CLIMADA graph.

    line_nodes and stations are EPSG:4326 point tables with unique names.
    """
    sources, targets = graph._select_closest_k(line_nodes, stations, k=1, bidir=False, dist_thresh=np.inf)
    indices = {vertex["name"]: vertex.index for vertex in graph.graph.vs}
    nearest = dict(zip(targets, sources))
    return np.array([indices[nearest[name]] for name in stations["name"]], dtype=int)


def cascade_supply(baseline, dependencies, people_nodes, *, failed_edges=(), failed_nodes=()):
    """Return supply at population vertices after an electricity-only CLIMADA cascade.

    baseline is a solved CLIMADA Network. Failure inputs are directed edge or vertex indices.
    """
    from climada_petals.engine.networks.nw_calcs import Graph

    grid = Graph(baseline, directed=True)
    for elements, index in ((grid.graph.es, failed_edges), (grid.graph.vs, failed_nodes)):
        if len(index):
            positions = np.asarray(index)
            if positions.ndim != 1 or positions.dtype.kind not in "iu" or np.any(positions < 0):
                raise ValueError("Expected nonnegative integer vertex or edge indices")
            damaged = elements[np.unique(positions).tolist()]
            damaged["func_internal"] = damaged["func_tot"] = 0
    grid.cascade(dependencies, initial=True, preselect=False)
    users = grid.graph.vs[list(people_nodes)]
    return np.asarray(users["actual_supply_power_line_people"], float)


def newly_unserved(baseline, event, background=None):
    """Return the mask of baseline users losing supply only under the event forcing."""
    before, after = np.asarray(baseline), np.asarray(event)
    if before.shape != after.shape or (background is not None and np.shape(background) != before.shape):
        raise ValueError("Supply arrays must refer to the same users")
    affected = (before > 0) & (after == 0)
    if background is not None:
        affected &= np.asarray(background) != 0
    return affected


def settlement_outage(new_users, retained_users, population_2025):
    """Return the number of people without power from WorldPop counts within a settlement.

    Supply one pair of counts per required power grid. Use NaN for missing components.
    The denominator includes retained users without baseline service.
    """
    lost, total = np.asarray(new_users, float), np.asarray(retained_users, float)
    if lost.shape != total.shape or lost.ndim != 1:
        raise ValueError("Expected matching vectors of regional counts")
    if np.any((lost < 0) | (lost > total) | (total < 0)) or population_2025 < 0:
        raise ValueError("Invalid population counts")
    if total.sum() == 0:
        return np.nan
    affected = np.where((total == 0) & np.isnan(lost), 0.0, lost)
    return float(affected.sum() / total.sum() * population_2025)
