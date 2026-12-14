"""Storm exposure along the pre-storm routes of modeled commuters.

Demand shares use GlODGen (Rong et al., 2025), package 0.1, MIT.
Canopy contact represents potential blockage (Hu et al., 2021).
The water depth threshold for closure follows the passenger-car limit (Pregnolato et al., 2017).
"""

import heapq
import math
from collections import defaultdict

import numpy as np

from .roads import TREE_GUST_KMH

CANOPY_MIN_M = 3.0  # WRI Urban Tree Cover Baseline, Meta canopy heights (Tolan et al., 2024).
CLOSURE_M = 0.30  # Pregnolato et al. (2017), passenger cars.


def _fastest_tree(graph, origin):
    """Return upstream nodes and incoming edges on minimum free-flow time routes."""
    queue = [(0.0, origin)]
    best = {origin: 0.0}
    incoming = {}
    while queue:
        elapsed, node = heapq.heappop(queue)
        if elapsed > best[node]:
            continue
        for end, hours, edge in graph[node]:
            arrival = elapsed + hours
            # Equal travel times retain the first predecessor in the dry network.
            if arrival < best.get(end, math.inf):
                incoming[end] = node, edge
                best[end] = arrival
                heapq.heappush(queue, (arrival, end))
    return incoming


def dry_routes(edges, demand):
    """Return edge indices and unit-sum weights for positive origin-destination pairs.

    Directed edges are (start, end, length_km, speed_kmh).
    Demand rows are (origin, destination, flow).
    """
    graph = defaultdict(list)
    for i, (start, end, km, kmh) in enumerate(edges):
        if min(km, kmh) <= 0 or not np.isfinite([km, kmh]).all():
            raise ValueError("Dry edge lengths and speeds must be positive")
        graph[str(start)].append((str(end), km / kmh, i))
    grouped = defaultdict(list)
    flows = []
    for origin, destination, flow in demand:
        if not np.isfinite(flow) or flow < 0:
            raise ValueError("Demand must be finite and nonnegative")
        if flow > 0:
            grouped[str(origin)].append((len(flows), str(destination)))
            flows.append(flow)
    if not flows:
        raise ValueError("At least one pair must have positive demand")
    routes = [None] * len(flows)
    for origin, pairs in grouped.items():
        parent = _fastest_tree(graph, origin)
        for position, node in pairs:
            path = []
            while node != origin:
                if node not in parent:
                    raise ValueError("A positive demand pair lacks a dry route")
                node, edge = parent[node]
                path.append(edge)
            routes[position] = tuple(reversed(path))
    return routes, np.array(flows) / math.fsum(flows)


def wind_edges(edge, height_m, distance_m, gust_ms, ordinary, valid=True):
    """Return supported blockages and unassessed edges from canopy pixel and road pairs.

    Gusts are peak 3 s values at the canopy cells. Distances are to the
    centerline. The ordinary-road mask excludes bridges and tunnels.
    """
    edge = np.asarray(edge, int)
    ordinary = np.asarray(ordinary, bool)
    height, distance, gust, valid = np.broadcast_arrays(height_m, distance_m, gust_ms, valid)
    if edge.shape != height.shape or np.any((edge < 0) | (edge >= ordinary.size)):
        raise ValueError("Each pixel contact needs an edge in the road network")
    if np.any(distance < 0):
        raise ValueError("Distance must be nonnegative")
    measured = valid.astype(bool) & np.isfinite(height) & np.isfinite(distance)
    reachable = measured & (height >= CANOPY_MIN_M) & (distance <= height)
    hits = reachable & np.isfinite(gust) & (gust >= TREE_GUST_KMH / 3.6)
    missing = ~measured | (reachable & ~np.isfinite(gust))
    return tuple(ordinary & np.isin(np.arange(ordinary.size), edge[m]) for m in (hits, missing))


def river_only_ways(way_id, depth_cm, river_hit):
    """Return ways for which every hit reaching the closure depth is in a river polygon."""
    way, depth, river = map(np.asarray, (way_id, depth_cm, river_hit))
    if way.shape != depth.shape or way.shape != river.shape:
        raise ValueError("Each polygon hit needs a way, depth and river flag")
    deep = depth.astype(int) >= CLOSURE_M * 100
    return np.setdiff1d(way[deep], way[deep & ~river.astype(bool)])


def road_water_depths(depth_m, ordinary, in_domain=True, river_only=False):
    """Return edge depths in meters after domain, road type and river exclusions."""
    depth = np.asarray(depth_m, np.float32)
    exposed = np.asarray(ordinary, bool) & in_domain & ~np.asarray(river_only, bool)
    if depth.ndim != 2 or np.broadcast_shapes(depth.shape, exposed.shape) != depth.shape:
        raise ValueError("Expected event rows and edge columns")
    # Route portions beyond the inundation domain contribute no closure.
    return np.where(exposed, depth, np.float32(0))


def depth_closures(depth_m, annual_weight, design_years):
    """Return protection-adjusted storm closures for each event and edge.

    Recalculate the ranks for each set of delete-year weights.
    """
    depth = np.asarray(depth_m, np.float32)
    weight, standard = np.asarray(annual_weight, float), np.asarray(design_years, float)
    if depth.shape != (weight.size, standard.size) or weight.ndim != 1 or standard.ndim != 1:
        raise ValueError("Expected annual rates by event and design years by edge")
    if not (np.all(weight >= 0) and np.all(standard > 0)):
        raise ValueError("Rates must be nonnegative and design years positive")
    order = np.argsort(-depth, axis=0, kind="stable")
    rates = weight[order]
    midpoint = np.cumsum(rates, axis=0) - rates / 2
    eligible = (rates > 0) & (midpoint < 1 / standard)
    selected = np.empty_like(eligible)
    np.put_along_axis(selected, order, eligible, axis=0)
    return selected & (depth >= CLOSURE_M)


def path_hits(routes, blocked):
    """Return one flag per route for any blocked edge, preserving leading event axes."""
    blocked = np.asarray(blocked, bool)
    return np.stack([blocked[..., list(path)].any(axis=-1) for path in routes], axis=-1)


def affected(routes, shares, commuter_range, wind, flood, background):
    """Return affected demand share and person-events for the same-storm union.

    Supply closure flags for wind and for water depths with and without cyclone
    rainfall. The commuting population is the midpoint of its reference range.
    """
    shares = np.asarray(shares, float)
    if shares.shape != (len(routes),) or np.any(shares < 0) or not np.isclose(shares.sum(), 1):
        raise ValueError("Route weights must be nonnegative shares summing to one")
    low, high = commuter_range
    if not 0 <= low <= high:
        raise ValueError("Expected ordered, nonnegative commuting estimates")
    storm_hits = path_hits(routes, flood)
    rainfall_hits = storm_hits & ~path_hits(routes, background)
    share = (path_hits(routes, wind) | rainfall_hits) @ shares
    return share, share * ((low + high) / 2)


flood_depths = road_water_depths
flood_closures = depth_closures
