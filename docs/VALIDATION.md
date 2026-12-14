# Validation

[Methods](METHODS.md) · [Inputs and model versions](DATA.md) · [Tests](../tests)

## Reproducing the checks

Run `python3 -m pytest -q` after [installation](../README.md#getting-started). Tests use small numerical examples, published anchors and expected values computed with the study programs. The reference column identifies the calculation in those programs. Checks on full study arrays and external solvers are labeled separately. They do not require those inputs in the test suite.

- **People without power.** Run `python3 examples/annual_outages.py`. The ERA5 wind estimate is 72,243,157.50 person-events per year, with a standard error of 4,534,403.77 and a 95% interval of 62,752,650.42 to 81,733,664.59.
- **Scaling.** The 32 annual wind slopes and all 32 robust standard errors agree bit for bit with a fresh run of the study estimator on the same inputs. Against the archived ERA5 table, 10 slopes and one standard error agree bit for bit. Maximum absolute differences are below 7 × 10⁻¹⁶. The test suite includes small fits and paired contrasts. Settlement inputs are excluded.
- **Sampling.** The historical MPI-ESM1-2-LR parent catalog has a frequency of 84.9 storms per year. The inverse-probability estimates are 84.7423 in the historical sample and 96.3413 in the future sample. Sampling changes the estimated frequency. The saved sample permits verification of allocation, weights and radii. An independent reconstruction of every selected parent index requires the full track catalog.
- **Rainfall.** The depths, durations and damage values below are numerical examples. Upstream routing is checked separately from the [settlement estimates](../README.md#availability-and-status).

## Scope of comparison

The checks address implementation and numerical agreement. The downscaling driver, hydraulic model configuration and electricity cascade use small substitute objects in the test suite. Local comparisons also used the external wind profile, hill and rainfall routines. Climate downscaling, the global hydrodynamic runs and the original network cascade were not repeated. Observational biases are summarized in [Availability and status](../README.md#availability-and-status).

### Cyclone catalog

[events.py](../tclifeline/events.py) · [test_events.py](../tests/test_events.py)

The historical observation count uses the first qualifying synoptic report. The MPI input preparation filled missing sea surface temperatures over land after remapping. This can affect potential intensity near land. The comparison uses one model and its own historical baseline. The global frequency multiplier, quarterly strata and randomization are study choices. The [Lin model](DATA.md) supplies the downscaling physics.

| Rule | Evidence | Reference calculation | Test | Result |
|---|---|---|---|---|
| Global model | Lin et al. (2023), v1.1 settings and driver | `run_downscaling` | `test_downscaling_interface` | Call sequence tested with a substitute model. Climate integration runs externally. |
| Seed weighting | Lin et al. (2023), p. 7, IBTrACS selection | `read_reference_counts`, `annual_weights` | `test_global_calibration`, `test_event_rates` | 1,698 observations, MPI historical c = 9768.983619456398. All 20,000 sampled rates in the two study periods match. |
| Threshold track | Lin v1.1 acceptance and track metadata | `build_catalog`, `event_region` | `test_native_endpoints`, `test_geography` | Equality, month rollover, dateline and sector tests pass. |
| Allocation and draw | Study sample and saved strata | `read_catalogue`, `nested_allocation`, `nested_draw` | `test_allocation_and_draw` | All 188 historical and 195 future MPI allocations and 20,000 labels agree. Synthetic draw matches at all eight positions. |
| Outer radius | Chavas et al. (2016), Table 1 | Radius draw, `r0_km_to_metres` | `test_radius_binding` | All 100,000 radii agree at millimeter precision. Fitting and drawing radii are study choices. |

### Wind

[wind.py](../tclifeline/hazard/wind.py) · [test_wind.py](../tests/test_wind.py)

The gust transfer combines the published exposure and peak factors. Its numerical product is specific to the study. The profile calculation uses one outer radius per track. Wind averaging across the original calibration basins is uncertain. The external hill routine supplies the raw speed-up.

[Yang et al. (2014)](https://doi.org/10.11636/Record.2014.033), Tables 3.2–3.4, supplies the interpolation for wind at 10 m. Using the printed terrain categories reproduces all 13 tabulated multipliers to three decimals. The study uses unrounded categories and averages over the first kilometer upwind. The water sensitivity changes the roughness length alone. It retains the same exposure calculation.

| Rule | Evidence | Reference calculation | Test | Result |
|---|---|---|---|---|
| Marine reference | Lin author comment on wind averaging, C15 documentation pp. 1–2 | `compute_wind_field` | `test_wind_field` | One minute is a calibration interpretation. The model author reports differing basin averaging periods. |
| Outer-radius profile | C15 v1.0 example, Python and MATLAB signatures | `profile_for` | `test_outer_boundary` | Radius of maximum wind is fifth in Python and third in MATLAB. |
| Moving domain and grid | Xi and Lin (2022), pp. 927 and 931, Xi et al. (2023), §§2b–c and CLIMADA Petals 6.2.0 | `compute_wind_field` | `test_wind_field` | The 0.05° grid and moving 300 km radius agree with the rainfall domain. The study uses the same radius for wind. |
| Vortex and background | Lin & Chavas (2012), paragraph 12, CLIMADA 6.1.0 `tctrack_to_si` | `compute_wind_field` | `test_wind_field`, `test_hemisphere_tie` | Matched both hemispheres and a date-line crossing. |
| External C15 | C15 v1.0, Python 3 compatibility adaptation | `compute_wind_field` | `test_wind_field` and local two-hour solver run | Three peak winds matched exactly, 3.3455193, 19.245718 and 4.0040603 m/s. |
| Companion wind | Chavas et al. (2015) and Emanuel v6.4 `windprofilem` | C15 profile provider | `test_companion` | Matched all four radii. The transfer to C15 is a study choice. |
| DEM location | Inverse affine and cell-center assignment | `map_points`, `centers` | `test_dem_centers`, `test_native_boundary` | All 3,600 synthetic pixel boundaries matched exactly. |
| Grid indexing | Periodic longitude and half-cell ties | `pack_cell_keys` | `test_wind_cell` | Both date-line neighbors map to the same node. |
| Marine to open gust | Harper et al. (2010), Table 4.1, Eq. 11 and Appendices D–E, Simiu et al. (2007), p. 1044 | `transfer_peak_wind` | `test_open_gust` | 1.0864796423604228, exact agreement |
| Terrain interpolation | Yang et al. (2014), Tables 3.2–3.4 | `terrain_10m_cyclonic` | `test_terrain_table` | Five anchors within table rounding. The report interpolation gives 0.9725 at 0.02 m. |
| Cover and fetch | WindKit 2.2.0 GWA4, Yang et al. (2014), §3.2 | `source_parameters`, `global_fetch` | `test_directional_fetch` | All 22 class endpoints matched locally. Three synthetic rays matched including missing cover. |
| Topography | Wind_multipliers `multiplier_calc`, Yang et al. (2014), §3.4.2 | `ga_profile_center`, `report_adjustment` | `test_hill_profile` | Eight directions matched the external kernel, including a missing profile. |
| Directional gust and missing support | Yang et al. (2014), Eq. 1 and §3.2.4, study coverage rules | `directional_event_peaks` | `test_direction_before_maximum`, `test_incoming_sectors`, `test_invalid_wind` | All five cells matched for mapped, bounded and identified peaks. |

### Rainfall

[rain.py](../tclifeline/hazard/rain.py) · [test_rain.py](../tests/test_rain.py)

The hourly coupling uses Emanuel’s motion-based shear proxy in place of the vertical wind difference used by Lu et al. The warm-core routine returns a 950 hPa saturation mixing ratio. The Python reference and the local field comparison used the same prepared humidity. The MATLAB routine was read but not run.

The Petals calculation uses a momentum-gradient floor, a radial terrain weighting, a shear coefficient of 1 and a half-step drag ceiling of 0.01. The corresponding MATLAB ceiling is 0.005. The study uses a 4,000 m depth, consistent with the executable model. Xi et al. (2020) print 4,000 km. The hourly intensity and domain rainfall filters are study decisions. The external rainfall routine matched the Petals 6.2.0 source byte for byte even though local package metadata reported 6.1.0.

| Rule | Evidence | Reference calculation | Test | Result |
|---|---|---|---|---|
| Track velocity | Emanuel v6.4 utrans and the hourly adaptation | Centered displacement and smoothing | `test_track_motion_and_shear`, `test_longitude_crossing_and_drift` | Both components match at five hours. Dateline crossing gives 60 knots eastward |
| Shear proxy | Emanuel v6.4 raingen | Synthetic shear calculation | `test_track_motion_and_shear`, `test_longitude_crossing_and_drift` | Both components match at five hours. The study uses the sign of the initial latitude |
| Warm-core humidity | Emanuel v6.4 qs900b and the 950 hPa calculation | Saturation mixing ratio | `test_humidity_adapter` | Supplied routine receives 271 K and 35 m/s converted to knots. The reference Python value is 0.0147581654 kg/kg. MATLAB was inspected only |
| Radial and hourly profiles | C15 interpolation and Petals _horizontal_winds | Constant-radius time differences | `test_c15_time_offsets_and_moving_radius` | The first physical profile contributes to the second-hour derivative. The 1 m eye boundary is excluded and 300 km is included |
| Ascent terms | Lu et al. (2018), Eqs. 6–13 and Petals _w_frict_stretch, _w_topo, _w_shear | C15 coupled to Petals | `test_hourly_components` | Frozen five-hour series matches. A separate run with the external routines matched all 25 synthetic cell-hours exactly |
| Net velocity and conversion | Emanuel v6.4 pointwshortnqdx, Lu et al. (2018), Eq. 1 and Xi et al. (2020), §2a | Petals _compute_vertical_velocity and _tcr | `test_foreground_cap` | All five rates match. With 0.02 kg/kg, both 7 and 9 m/s yield 543.9312 mm/h |
| Hourly intensity | Emanuel et al. (2006, 2008) and the study criterion | Study decision at 12 m/s | `test_hourly_screen` | All 708 retained hours among 724 positions in four storms match using axisymmetric wind. A separate boundary test retains 12 m/s. The papers describe storm intensity criteria. The hourly screen is a study choice. |
| Storm accumulation | Hourly summation and area integration | Weighted rain volume | `test_domain_mean`, `test_invalid_support` | Four cells yield 422 m³ over 10,000 m², exactly 42.2 mm. Unknown rain is rejected |
| Water depth simulation criteria | Gori et al. (2022), Grimley et al. (2026), select_TCs_by_AOI_intersect and the study depth rule | Track distance and mean storm depth | `test_water_depth_criteria`, `test_invalid_support` | Boundary tests only. The pair 200 km and 50 mm passes. Either 200.01 km or 49.99 mm fails |

### Water depth from cyclone rainfall

[water_depth.py](../tclifeline/hazard/water_depth.py) · [test_water_depth.py](../tests/test_water_depth.py)

The solver uses a Courant factor of 0.5 from the Eilander configuration. Leijnse et al. report 0.75. The combination of eight-neighbor terrain conditioning and four-face flow can leave small depressions without a drainage path. Input preparation and signed discharge were compared separately from hydrodynamic integration.

| Rule | Evidence | Reference calculation | Test | Result |
|---|---|---|---|---|
| Grid and channels | Eilander et al. methods and author configuration, HydroMT-SFINCS 0.2.1 | `author_hydrography_bridge` | `test_terrain` | Model call arguments checked with a test double. Channel burning is conditional. |
| Momentum and infiltration | [Leijnse et al. (2021)](https://doi.org/10.1016/j.coastaleng.2020.103796), Dollerup source, HydroMT-SFINCS template and Eilander settings | `build_tier`, `setup_migrated_active_mask` | `test_solver_settings` | Interface checked. θ = 1.0 follows Dollerup, while the article and template use 0.9. |
| Distributed forcing | HydroMT-SFINCS 1.1.0 grid precipitation API | `setup_precip_forcing_from_grid` | `test_map_rain` | Call shape, units and axes checked with a test double. |
| Shared state and dry tail | Grimley et al. recession period, study initialization duration | `prepare_grimley_main_pair`, `_write_rain_window` | `test_rain_window` | Both synthetic rainfall arrays agree. The 744 h duration is study-specific. |
| Curve number | Jaafar et al., HEC-HMS reference and HydroMT-SFINCS source | `cumulative_runoff_mm`, `incremental_runoff_mm` | `test_runoff_threshold`, `test_cama_forcing` | All 12 runoff increments agree exactly. |
| Routing inputs | CaMa-Flood native forcing, study area conversion | `global_runoff`, `prepare` | `test_cama_forcing` | Six hourly catchment rates agree exactly. |
| Boundary discharge | CaMa-Flood hourly means and SFINCS step convention | `hourly_dis`, `native_hourly_discharge_values` | `test_hourly_inflow` | Seven rows, signed volumes and times agree exactly. |
| Water depth | Dollerup maximum writer and study observation protocol | `author_peak_depth_bounds`, `impact_peak_bounds` | `test_depth_bounds` | All eight cells match for nominal depth, lower and upper bounds and censoring. |
| Attribution | Paired consequence calculation | `paired_difference`, `city_job` |`test_damage_difference`, `test_missing_inputs` | Three signed differences agree exactly. |

### Road asset loss

[roads.py](../tclifeline/impact/roads.py) · [test_roads.py](../tests/test_roads.py)

The gust threshold follows the numerical value in the authors’ software. The paper describes winds above 42 m/s. The regional price calculation reproduced all 54 low, central and high estimates from 37 completed construction projects. The [price sources](DATA.md#road-construction-prices) distinguish published observations from study assumptions.

Two details matter when preparing road inputs.

- **River overlap.** Cropping a depth map can change the numbering of wet patches. In a saved storm, some road intersections had different depths from the patches with the same numbers on the full map. A small example also reproduced exclusion of an inundated road when the full map assigned its number to a river. This can affect road damage and route closures.
- **Replacement prices.** The annual calculation reads the price stored for each road. A comparison on a synthetic road confirmed that changing a separate summary leaves that price unchanged.

The effect of these two input choices on the preliminary estimates is unknown.

| Rule | Evidence | Reference calculation | Test | Result |
|---|---|---|---|---|
| Road cleanup prices | Koks et al., Tables S1 and S4. Escobedo et al., pp. 101–102. US deflator series. | `koks_road_cleanup_class`, `setup` | `test_cleanup_prices`, `test_wind_support` | All scoped tags and price bounds agree. The 2005 base year is assumed. |
| Density and gust | Crowther et al., Koks et al. and gmtra at 1ffe037 | `cleanup_coefficients`, `road_response` | `test_wind_cleanup` | All six USD values agree exactly. The density cap of 10,000/km² follows the authors’ code. The article states 10/km². |
| Missing density and wind | Study bounds and peak identification | `road_response` | `test_wind_support`, `test_wind_cleanup` | Active unresolved gusts flag the subtotal. Missing density preserves an upper allowance. |
| Way value | van Ginkel et al., Table 1 and OSdaMage 2.0 construction workbook | `replacement_cost`, `lane_factor` | `test_replacement_band` | Four pairs of dollar bounds agree exactly. The study uses a four-lane motorway baseline. The workbook prices two lanes per direction. |
| Damage ratios | van Ginkel et al., Table 2 and OSdaMage 2.0 All_curves sheet | `van_ginkel_damage_ratio` | `test_damage_ratios` | All three curve pairs agree at every integer cm from 0 to 4,999. |
| Lighting and price band | OSdaMage 2.0 lighting selection and van Ginkel et al., §2.5 | `classify_osm_lit`, `select_replacement_damage_base` | `test_lighting` | Four positive tags, all three price selections and exact case match. |
| Channel overlap | Eilander et al., §3.3.1 and study polygon matching | `river_polygons`, `ways` | `test_river_hits` | The same numeric ID is excluded. Cropping before numbering can change which geometry carries that ID. |
| Depth and loss | Eilander et al., Rentschler et al., OSdaMage 2.0 | `ways`, `compute_assets` | `test_water_damage` | The study includes exactly 15 cm. Eilander et al. use a strict threshold for mapping inundation. Applying that threshold to road damage and including equality are study choices. Synthetic damage agrees exactly. |
| Design thresholds | Koks et al., Table S7 and gmtra | `pluvial_design`, `city_job` | `test_design_years` | All four income categories agree. |
| Return frequency and attribution | Study midpoint convention | `city_job` |`test_midpoint_and_sign`, `test_annual_rainfall_loss`, `test_invalid_inputs` | All 21 estimates and the second-stage variance match locally. The test permits one unit in the last place for the matrix product across platforms. |

### Commuting disruption

[commuting.py](../tclifeline/impact/commuting.py) · [test_commuting.py](../tests/test_commuting.py)

Generated origin–destination shares represent assigned demand. They are not observed commuting counts. The reach criterion uses the height of a canopy pixel as its potential fall distance. The service estimator combines blockages on a route before aggregating the affected share.

| Rule | Evidence | Reference calculation | Test | Result |
|---|---|---|---|---|
| Demand and routing | Rong et al. (2025), GlODGen 0.1 and study dry assignment | `dry_paths`, `_event_route_tree` | `test_fastest_routes_and_shares` | Three routes with weights 0.5, 0.3, 0.2 and the union mask agree exactly. |
| Tree contact | WRI definition, Hu et al. (2021) §4.2, Hou and Chen (2020), gust threshold | `centre_event`, `add_centres_to_roads` | `test_canopy_contact` | Equality at all thresholds included. The papers model tree fragility. The deterministic contact screen is a study assumption. |
| River and support | Study overlay and ordinary-road masks | `river_only_ways`, `read_edges` | `test_channel_and_domain` | Channel-only hits, mixed hits, structures and outside portions tested separately. |
| Passability and protection | Pregnolato et al. (2017), Koks et al. (2019) Table S7 | `city_job` | `test_protection_and_background`, `test_threshold_ties_and_omissions` | All 15 edge flags and three event contributions match. Annual difference below 10⁻¹⁵. |
| Union and attribution | Original paths and background flags | `frozen_path_flags`, `new_path_metrics` | `test_same_storm_union`, `test_protection_and_background` | The same-storm fixture gives 80 of 100. Reported aggregate service sums use separate hazard totals. |

### Transmission line asset loss

[lines.py](../tclifeline/impact/lines.py) · [test_lines.py](../tests/test_lines.py)

The interpolation check used the authors’ three-second gust workbook. The public test supplies synthetic curves. The reported annual line loss takes the median across three annual estimates for each asset. A single middle curve or an event-by-event median would generally give a different result.

| Rule | Evidence | Reference calculation | Test | Result |
|---|---|---|---|---|
| Scope and pricing | Nirandjan et al., Table D3 v1.1.0, original construction costs | `classify_nirandjan_line_asset`, `load_nirandjan_line_model` | `test_tags_and_d3_price` | Eight prices give 234.33 EUR/m, or 327.501885148641 USD/m. The study uses construction cost without the application’s reconstruction discount. |
| Interpolation | Author conversion workbook and interpolation code | `nirandjan_line_damage_ratio` | `test_missing_fractions_and_tail`, `test_curve_and_asset_totals` | All three curves matched at 18,001 gusts between 0 and 180 m/s. The study retains input precision. The application casts gusts to half precision. |
| Length | Segment weighted responses | `nirandjan_event_lengths` | `test_curve_and_asset_totals` | Two assets, three curves, all six synthetic lengths agree. |
| Quartiles and coverage | Annual asset calculation | `nirandjan_asset_quantiles`, `nirandjan_annual_report` | `test_annualize_before_asset_median`, `test_incomplete_wind`, `test_curve_and_asset_totals` | All three quartiles agree. Median 128,544.4899208416 USD/year. Empty coverage returns unknown. |

### Electricity service disruption

[outage.py](../tclifeline/impact/outage.py) · [test_outage.py](../tests/test_outage.py)

The study evaluates line and tower failure probabilities directly. The network authors interpolate a table. Their supplement (Table S4) traces the line curve to [Guo et al. (2020), Eq. 2 and §6.1](https://www.mdpi.com/1996-1073/13/14/3681) and the tower curve to [Panteli et al. (2017), Fig. 1](https://doi.org/10.1109/TPWRS.2016.2641463). The logistic tower parameters come from the network authors’ approximation. The [Odisha study](https://arxiv.org/abs/2107.06072) informed a different parameter set.

For one storm in the Philippines, this package reproduced the study’s line and tower results at all 154,328 points. Interpolation gave 7,831 failed line points and direct evaluation gave 7,810. The locations differed more than the counts. Holding the random draw at each point constant changed three outcomes. Drawing only at points with positive probability reassigned the draws and changed another 9,790. The tower outcomes agreed. These counts refer to points along lines. The comparison did not measure the change in people without power.

| Rule | Evidence | Reference calculation | Test | Result |
|---|---|---|---|---|
| Regional wind cutoff | Mühlhofer et al. (2024), p. 726 and get_selected_tcs_api | Native centroid selection | `test_regional_gate` | 30 excluded, 30.01 m/s included |
| Line curve and collapse | ImpFuncsCIWind.p_fail_pl and pl_impf | failure_probabilities | `test_fragility_curves` | Analytic values match. At 60 m/s the study uses 1 and the interpolated author curve gives 0.988372 |
| Tower curve | ImpFuncsCIWind.pt_impf | failure_probabilities | `test_fragility_curves` | Analytic probability 0.475 at 80 m/s and 0.000318583 at zero wind |
| Sparse draws | binary_impact_from_prob and the study’s seeded sampler | sample_failures | `test_sparse_draws` | Both 12-point masks match. The study initializes a generator per component. The source assigns to the seed attribute |
| Length and cutoff | Mühlhofer et al. (2024), Table S2, ImpactThresh and impacts_to_network | edge_failure_lengths | `test_sparse_draws`, `test_component_lengths_are_separate` | All six directed edges match. Two separate 500 m impacts leave the edge connected |
| Station location | FEMA Hazus 6.1 Flood §10.3 and the polygon point-cell calculation | point_service_depth | `test_inventory_cell` | All six cell selections match, including two unknowns |
| Station threshold | Hazus 6.0/6.1 Inventory Table 10-13 and 6.1 Flood §10.4.2 | threshold_state | `test_overlapping_domains` | Study uses the inventory’s 4 ft. Hazus maps substations only and its general utility rule adds 0.1 ft |
| Station overlap | Regional station assembly | merge_station | `test_overlapping_domains` | Five support flags and both pairs of failure masks match |
| Nearest grid node | CLIMADA Petals _select_closest_k and _ckdnearest | RegionContext.run | `test_station_linkage` | Interface check with two stations assigned to one vertex |
| Cascade | CLIMADA Petals Graph.cascade and the electricity-only call | cascade_nodes and wind edge dispatch | `test_cascade_interface` | Interface tested with a substitute graph. The study uses initial=True for an unconditional end-user update |
| New interruptions | Mühlhofer et al. (2024), Fig. 9 and paired supply masks | paired_users | `test_incremental_outages` | Both masks match, with two incremental outages among five groups |
| Regional aggregation | Settlement accounting | aggregate_city |`test_incremental_outages`, `test_missing_component_and_empty_grid`, `test_invalid_inputs` | 37 of 100 retained users give 444 of 1,200 residents, exact match |

### Annual risk

[risk.py](../tclifeline/risk.py) · [test_risk.py](../tests/test_risk.py)

A paired interval omits the same climate year for both hazards. Reusing the annual linear formula after applying a protection threshold would miss changes in event ranks. The protected-road calculations instead use a fresh set of rates for each omission.

| Rule | Evidence | Reference calculation | Test | Result |
|---|---|---|---|---|
| Inverse probabilities | Study sampling design and catalog rates | `annual_weights`, `annual_contribution` | `test_inclusion_once` | Weights 0.8 and 0.4. Unknown responses propagate. |
| Year omission | Reference annual table, NIST Student t table | `annual_interval`, `se` | `test_storm_free_years`, `test_baseline_wind_outages` | Annual outage person-events 72,243,157.50, SE 4,534,403.77, both within 0.000001. |
| Second-stage variance | Conditional variance of the road and commuting estimators | `city_job`, `stats` | `test_inclusion_once` | Example variance 48. Selected baseline tables have zero added variance. |
| Combined uncertainty | Paired climate-year sequences | `joint`, `se` | `test_joint_interval` | Largest SE difference below 10⁻⁸ across three totals. All six limits matched. |
| Future ratio | Study log-scale interval | `ratio` | `test_period_contrast` | 5/3 with limits 1.160065 and 2.394502. |
| Attribution | Shorrocks (2013), marginal contributions | `symmetric_difference` | `test_period_contrast` | 32 = 10 + 22. |

### Settlement scaling

[scaling.py](../tclifeline/scaling.py) · [test_scaling.py](../tests/test_scaling.py)

The standalone and paired estimators have distinct initialization and stopping rules. Their iteration limits do not guarantee convergence. An all-zero outcome has no identifiable slope. None of the compared annual outcomes was all zero.

| Rule | Evidence | Reference calculation | Test | Result |
|---|---|---|---|---|
| Scaling form and zero losses | Bettencourt et al. (2007), Eq. 1, Santos Silva & Tenreyro (2006), Eq. 9 | Annual `ppml` | `test_two_size_groups` | β = 2, SE = √1.25 / ln 2 |
| Scaling coverage | Annual and paired study masks | Annual `main`, period `column` | `test_observed_zero_and_unknown`, `test_invalid_sample` | Observed zeros retained, unknown risk excluded |
| PPML and robust error | Santos Silva & Tenreyro (2006), p. 645, and study solver | Annual `ppml` | `test_annual_fit` | β = 1.09292617, SE = 0.35559265 |
| Joint slope covariance | Weesie (1999), pp. 36–37 | Paired `ppml` and contrast | `test_joint_covariance` | Δ = 0.40505301, SE = 0.51171962 |
| Common and overlapping coverage | Weesie (1999), pp. 35–38, and study masks | Indicator `main` and period comparison | `test_coverage_for_periods_and_indicators` | Four common settlements, five per indicator |
| Variance floor | Study solver | Indicator and period comparisons | `test_identical_exponents` | Equal slopes give z = 0 |
| ERA5 annual slopes and robust errors | Four outcomes × eight attributes, NumPy 1.26.4 | Annual `ppml` | `test_annual_fit` and local settlement comparison | All 32 slopes and errors matched a rerun exactly. Maximum absolute differences from the archived table were 6.66 × 10⁻¹⁶ and 5.83 × 10⁻¹⁶, respectively. |
| ERA5 contrasts | Four indicator pairs × eight attributes | Indicator `ppml` | `test_joint_covariance` and local settlement comparison | All 32 differences, errors and z statistics matched a rerun exactly. |
| Climate contrasts | MPI-ESM1-2-LR, four outcomes × eight attributes | Period `ppml` | `test_joint_covariance` and local settlement comparison | All 32 pairs of slopes, differences, errors of the differences and z statistics matched the archived results exactly. |

## Source coverage

The [methods tables](METHODS.md) link individual equations to the relevant papers and model implementations. The rainfall check used the full Xi and Lin (2022) paper and the relevant methods passages from Xi et al. (2023). The wind check used Yang et al. (2014) and the terrain clauses of AS/NZS 1170.2 (2011 and 2021). The complete 2023 rainfall paper and the 2002 wind commentary were unavailable for review.

The road price checks used the World Bank workbook, the GIRI report and the national references listed in [Data preparation](DATA.md#road-construction-prices). Original national price tables for China and Japan could not be verified.
