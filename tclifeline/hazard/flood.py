"""Compatibility imports for the SFINCS water depth model (Leijnse et al., 2021)."""

from .water_depth import (
    ABSTRACTION, ALPHA, CN_MAX, CONNECTIVITY, GCN_NODATA, GRID_M,
    MANNING_LAND, MANNING_RIVER, MANNING_SEA, OUTPUT_THRESHOLD_M,
    RECESSION_H, REFRESH_S, RETENTION_MM, RIVER_AREA_KM2, SHORE_M,
    STEP_S, THETA, WARMUP_H, PeakDepth, cama_forcing, configure_sfincs,
    damage_difference, hourly_runoff, map_rain, paired_rain, peak_depth,
    prepare_terrain, sfincs_discharge, simulation_window,
)
