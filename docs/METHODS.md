# Methods

[Data and software](DATA.md) · [Numerical comparisons](VALIDATION.md) · [Worked example](../examples/synthetic.py)

## From cyclones to annual risk

The same simulated tropical cyclone drives both the wind and rainfall estimates. Wind can bring trees down across roads and damage transmission infrastructure. Extreme rainfall can leave roads impassable and interrupt power at substations. We estimate the value of damaged assets and the number of people whose service is disrupted for each event.

1. **Event catalog.** Use the global downscaling model for each climate period. Match the historical annual frequency to observed storms, retain that scale for the model’s future period, and draw a stratified probability sample. Each event carries a parent rate and an inclusion probability.
2. **Strong winds.** Hold the outer radius of each storm constant along its track. Evaluate the radial profile and motion at each hour. Line and tower failures depend on sustained wind. Road blockages and asset damage use the local gust after adjusting for wind direction, terrain and cover.
3. **Extreme rainfall.** Use the hourly wind profiles to model rainfall. Select storms by distance and area-weighted rainfall. Simulate water depths with and without cyclone rainfall from a common initial state. Where upstream inflows matter, route runoff separately for each simulation.
4. **Asset loss.** Use estimated debris removal costs as a proxy for wind-related road asset loss. Estimate rainfall-related losses from water depth and the length of road inundated, subtracting damage in the background simulation. For each transmission line, value the equivalent damaged length at the unit construction cost and take the median annual loss across three vulnerability curves.
5. **Service disruption.** Estimate the share of commuters whose pre-storm route contains at least one blocked segment. For electricity, estimate the number of people without power as failures propagate through the grid. Exclude disruption that also occurs in the background simulation when attributing impacts to cyclone rainfall.
6. **Annual risk and scaling.** Apply inverse sampling weights and omit one climate year at a time to estimate uncertainty. Recompute road protection under each set of weights. Fit each annual outcome against each size attribute, retaining observed zeros. Compare slopes using the covariance of their aligned settlement contributions.

A person affected by two cyclones contributes two person-events to the annual total for that service. When both hazards are available for each route, the commuting model can count a route blocked by both wind and rainfall only once per cyclone. The annual combined estimates in the [results](../README.md#results) sum the two hazard totals. An unmapped asset or an unknown service response remains distinct from a measured zero.

## Equations and parameters

Each table identifies the source of a rule and the function that applies it. Study choices include sampling, numerical precision, spatial support and the treatment of missing observations. The functions that pass inputs to an external model are listed alongside that model’s settings.

### Cyclone catalog

[Source code](../tclifeline/events.py) · [Tests](../tests/test_events.py)

| Rule | Value and units | Basis | Function |
|---|---|---|---|
| Global model | GL domain, one forcing period per run | [Lin et al. (2023), §§2–3](https://doi.org/10.1029/2023MS003686), [v1.1 driver](https://github.com/linjonathan/tropical_cyclone_risk/blob/63a760f5ff95d84e7b4f388c40e83f11bcdc418f/run.py) | `events.downscale` |
| Catalog size | 5,000 accepted storms per year × 20 years = 100,000 storms | Study design for each climate period | `events.calibrate` |
| Reference count | 1,698 storms crossing 35 kt in 1995–2014, 84.9 per year | Study selection from [IBTrACS v04r01](DATA.md) | `events.calibrate` |
| Frequency scale | c = observed count / Σᵧ(5,000 / Sᵧ). Keep the historical c for the paired future period | Lin et al. (2023), p. 7, with study seed counts Sᵧ | `events.calibrate` |
| Parent rate | λ = c / (20 Sᵧ) per year for each accepted storm in year y | Study annualization of Lin et al. (2023) | `events.parent_rates` |
| Track endpoints | First and last native maximum wind ≥ 18 m/s. Seed on day 15 of each month, add elapsed seconds for genesis | [Lin settings](https://github.com/linjonathan/tropical_cyclone_risk/blob/v1.1/namelist.py), [acceptance rule](https://github.com/linjonathan/tropical_cyclone_risk/blob/v1.1/util/compute.py) and study time convention | `events.track_stratum` |
| Northern sectors | Latitude ≥ 0°. East longitude modulo 360°, left-inclusive. NI 30–100°, WP 100–180°, EP 180–260°, NA elsewhere | Study sampling regions | `events.sector` |
| Southern sectors | SI 20–100°, AU 100–180°, SP 180–290°, SA elsewhere, same endpoint convention | Study sampling regions | `events.sector` |
| Displacement | Haversine distance from first to last threshold position. Shortest longitude arc, radius 6,371.0088 km | Spherical geometry, IUGG mean radius | `events.displacement` |
| Season | Calendar quarter of threshold genesis, starting in January | Study stratification | `events.stratum` |
| Intensity | Split lifetime maximum at 33, 50 and 65 m/s. Ties enter the higher band | Study stratification | `events.stratum` |
| Distance class | Long if displacement ≥ 1,000 km | Study stratification | `events.stratum` |
| Allocation | 10,000 events. Start with min(2,Nₕ) then add one to the largest Nₕ/(nₕ+1) among nonfull strata. Break ties in sorted order | Study design for stratum population Nₕ and sample nₕ | `events.allocation` |
| Sample | Permute without replacement in each stratum, PCG64 seed 20260925. π = nₕ/Nₕ. Restore parent order | Study design and [Horvitz and Thompson (1952)](https://doi.org/10.1080/01621459.1952.10483446) | `events.draw` |
| Outer radius | Global quartiles 740.7, 881.0 and 1,054.4 km, 578 storms | [Chavas et al. (2016), Table 1](https://doi.org/10.1175/JCLI-D-15-0731.1) | `events.outer_radii` |
| Lognormal fit | ln R = ln Q₂ + Z (ln Q₃ − ln Q₁)/(2 × 0.6744897501960817), Z standard normal | Study quantile match using the normal upper quartile | `events.outer_radii` |
| Radius assignment | PCG64 seed 20260810, once per parent track. Round km × 10⁶ to mm, divide by 1,000 for m | Study randomization and precision | `events.outer_radii` |

### Wind

[Source code](../tclifeline/hazard/wind.py) · [Tests](../tests/test_wind.py)

| Rule | Value and units | Basis | Function |
|---|---|---|---|
| Marine wind convention | 10 m, maximum one-minute sustained wind | [Lin, model author](https://github.com/linjonathan/tropical_cyclone_risk/issues/8#issuecomment-2417076087), C15 near-surface calibration | `wind.wind_field` |
| Outer-radius wind profile | One outer radius per event, hourly maximum azimuthal wind, linear interpolation, zero wind at the outer radius, no extrapolation | [Chavas et al. (2015)](https://doi.org/10.1175/JAS-D-15-0014.1), [Gori et al. (2022)](https://doi.org/10.1038/s41558-021-01272-7) | `wind.c15_profile`, `wind.wind_field` |
| Coriolis magnitude | 2 Ω abs(sin φ), Ω = 7.2921159 × 10⁻⁵ rad/s at latitude φ, nonzero required | [C15 v1.0](https://doi.org/10.4231/CZ4P-D448), study rotation constant | `wind.c15_profile` |
| Surface drag | Cdvary = 0, Cd = 0.0015 | C15 v1.0 outer-radius example | `wind.c15_profile` |
| Radiative subsidence | 0.002 m/s | C15 v1.0 outer-radius example | `wind.c15_profile` |
| Exchange coefficient ratio | CkCdvary = 0, Ck/Cd = 1 | C15 v1.0 outer-radius example | `wind.c15_profile` |
| Eye adjustment | Off (0), inactive exponent 0.15 | C15 v1.0 outer-radius example | `wind.c15_profile` |
| Companion wind | M = rV + fr²/2, Vd = rₘVₘ M/(r Mₘ) for r > 0, Vd(0) = 0 | Study coupling of C15 momentum with [Emanuel v6.4](https://texmex.mit.edu/pub/emanuel/ForAlex/) `windprofilem` | `wind.companion_wind` |
| Range and bearing | Haversine, R = 6,371,008.8 m, bearing at the grid point, zero for arcs within machine epsilon | Study spherical geometry, mean Earth radius | `wind._geometry` |
| Track rotation | Sign s = −1 only for a strict southern majority, equator omitted from both counts | [CLIMADA 6.1.0](https://github.com/CLIMADA-project/climada_python/blob/v6.1.0/climada/hazard/trop_cyclone/trop_cyclone_windfields.py#L1334-L1337) | `wind.wind_field` |
| Background wind | Scale storm motion by 0.55 and rotate by s × 20° counterclockwise | [Lin & Chavas (2012), paragraph 12](https://doi.org/10.1029/2011JD017126), extended to both hemispheres | `wind.wind_field` |
| Marine vector | Add sV(−cos θ, sin θ) to the background for clockwise outward bearing θ from north | Study vector projection | `wind.wind_field` |
| Moving footprint | Range ≤ 300 km at each hour, inactive cells missing | [CLIMADA Petals 6.2.0](https://github.com/CLIMADA-project/climada_petals/blob/v6.2.0/climada_petals/hazard/tc_rainfield.py) rainfall domain adopted for wind in this study. See [Xi and Lin (2022), pp. 927, 931](https://doi.org/10.1175/JHM-D-21-0208.1) for rainfall support. | `wind.wind_field` |
| Marine maximum | Maximum stored speed over active hours only | Study event definition | `wind.Wind.peak_ms` |
| DEM location | Floor inverse affine coordinates and add half a pixel for the cell center | Study spatial assignment | `wind.dem_centers` |
| Wind grid | Nearest 0.05° node to the DEM center, ties to even, longitude periodic | [Xi et al. (2020)](https://doi.org/10.1175/JHM-D-20-0035.1) resolution, study grid assignment | `wind.wind_cell` |
| Mean exposure ratio | (0.02/0.0005)^0.0706 × ln(10/0.02)/ln(10/0.0005) = 0.8141998573808944 | [Simiu et al. (2007), p. 1044](https://www.itl.nist.gov/div898/winds/pdf_files/simiu_vickery_kareem_july_07.pdf), study roughness pair in meters | `wind.gust_peaks` |
| Marine peak factor | 60 s in 3,600 s, turbulence intensity 0.1, G = 1.1116453565632316 | [Harper et al. (2010), Table 4.1, Eqs. D.2–D.7](https://library.wmo.int/idurl/4/48652) | `wind.gust_peaks` |
| Open peak factor | 3 s in 3,600 s, turbulence intensity 1/ln(10/0.02), G = 1.483395063855222 | Harper et al. (2010), Eq. 11 and Eqs. D.2–D.7, [Yang et al. (2014), §3.2.2](https://doi.org/10.11636/Record.2014.033) | `wind.gust_peaks` |
| Marine to open gust | Mean ratio × open G / marine G = 1.0864796423604228 | Harper et al. (2010), Appendix E peak ratio and study exposure transfer | `wind.gust_peaks` |
| Non-forest land | LC100 codes 20, 30, 40, 50, 60, 70, 90, 100 take corresponding zero-displacement lengths in meters | [WindKit 2.2.0](https://pypi.org/project/windkit/2.2.0/) GWA4 base classes and study crosswalk | `wind.roughness` |
| Forest roughness | LC100 111–116 closed forest 1 m, 121–126 open forest 0.08 m | Yang et al. (2014), Table 3.2, study crosswalk | `wind.roughness` |
| Water roughness | LC100 80 and 200 use 0.02 m for main estimates, 0.002 m for sensitivity | [Yang et al. (2014)](https://doi.org/10.11636/Record.2014.033), pp. 18–20. The main setting treats water as rough. The sensitivity uses water category 1 from [AS/NZS 1170.2:2021, §4.2.1](https://webstore.ansi.org/preview-pages/SAI/preview_00-2666920554-primary.pdf#page=38). | `wind.roughness` |
| Terrain category | C = log₁₀(z₀/2) + 4, 0.002 ≤ z₀ ≤ 2 m | Yang et al. (2014), Eq. 5, Table 3.2 | `wind.terrain_multiplier` |
| Cyclonic terrain multiplier | 1 + (C − 1.5)(0.89 − 1)/(3.5 − 1.5) at 10 m | Yang et al. (2014), Tables 3.3–3.4 | `wind.terrain_multiplier` |
| Directional roughness | Length-weighted mean of multipliers over 1,000 m upwind in eight sectors | Yang et al. (2014), §3.2.4. The study weights terrain from the site without a transition lag. | `wind.land_factors` |
| Missing roughness | Fill only the bounds of the unknown fraction with the 2 m and 0.002 m multipliers, length fraction tolerance 10⁻⁸ | Yang et al. (2014), Table 3.2 range, study bounds | `wind.land_factors` |
| Elevation profile | 6 km each side at 30 m intervals, 401 samples, incomplete direction unknown | Study sampling of [Wind_multipliers](https://github.com/GeoscienceAustralia/Wind_multipliers) hill profiles | `wind.hill_factors` |
| Hill speed-up | Floored relief < 10 m gives 1, otherwise use the central result from `multiplier_calc` | Wind_multipliers, `mh_calc` | `wind.hill_factors` |
| Hill adjustment | Keep 1, apply 0.95 below 1.4 and 0.90 at or above 1.4 | Yang et al. (2014), §3.4.2 | `wind.adjust_hill` |
| Local multiplier | Roughness × adjusted hill, building shielding = 1, no additional regional direction factor | Yang et al. (2014), Eq. 1, study exposure assumptions | `wind.land_factors` |
| Incoming direction | atan2(−u, −v) modulo 360°, nearest 45° sector, 22.5° ties clockwise | Yang et al. (2014), §3.2.4, study sector assignment | `wind.gust_peaks` |
| Peak gust | Maximize stored speed × open gust conversion × hourly direction factor | Study hourly application of Yang et al. (2014), Eq. 1 | `wind.gust_peaks` |
| Missing directions | A mapped peak remains identified if every unmapped upper bound is at or below the mapped lower peak | Study coverage rule | `wind.gust_peaks` |
| Numeric checks | Vector norm tolerance 2 × 10⁻⁵ m/s for float32 storage, multiplier containment tolerance 10⁻¹⁰ | Study precision conventions | `wind.gust_peaks` |

### Rainfall

[Source code](../tclifeline/hazard/rain.py) · [Tests](../tests/test_rain.py)

| Rule | Value and units | Basis | Function |
|---|---|---|---|
| Motion for synthetic shear | Centered displacement over two hourly steps, 60 nautical miles per degree. Wrap longitude differences to [−180°, 180°) and multiply by cos(latitude). One knot is 1,852/3,600 m/s | [Emanuel scripts v6.4](https://texmex.mit.edu/pub/emanuel/ForAlex/), utrans, adapted to hourly tracks | `rain.translation_knots` |
| Motion endpoints | Extrapolate linearly from the nearest two interior velocities. Add 0.4 times the second difference once at interior hours | Emanuel v6.4, utrans | `rain.translation_knots` |
| Synthetic shear | Five times motion minus 850 hPa flow, with meridional drift removed before multiplication. Drift is 1.5 cos(latitude) m/s times the sign of the first latitude | Emanuel v6.4, raingen, with the study hemisphere convention | `rain.shear` |
| Warm-core moisture | Supply 600 hPa temperature above 100 K and circular wind in knots. Use the first output, saturation mixing ratio at 950 hPa in kg/kg | Emanuel v6.4, qs900b and raingen | `rain.warm_core_ratio` |
| Rain grid | Hourly rates on a 0.05° grid, evaluated at cell centers with great-circle distance 1 m < r ≤ 300 km from the current eye | [Xi et al. (2020)](https://doi.org/10.1175/JHM-D-20-0035.1), §2a, [Xi and Lin (2022), pp. 927, 931](https://doi.org/10.1175/JHM-D-21-0208.1), [Xi et al. (2023), §§2b–c](https://doi.org/10.1175/JAMC-D-22-0131.1), [CLIMADA Petals 6.2.0](https://github.com/CLIMADA-project/climada_petals/blob/6ecd7af096f126df2da1023fbc5013765566d5e9/climada_petals/hazard/tc_rainfield.py#L826), compute_rain | `rain.tcr_field` |
| Wind differences | Interpolate C15 at r and r ± 2 km, with a zero lower bound. Average adjacent speeds at half steps. Use neighboring hourly profiles at the same radius for the time derivative | Study coupling of C15 to Petals, _centr_distances and _horizontal_winds | `rain.tcr_field`, `rain._profile_winds` |
| First profile | Zero unshifted wind in row one. Retain the physical first profile for the next centered difference. Time offsets vanish at both endpoints | Study implementation of the Petals time differences | `rain.tcr_field` |
| Surface stress | τ = −Cᴅ V × total wind speed. Drag floor 0.001, zero drag gradient below the floor, half-step drag clipped to [0, 0.01] | [Lu et al. (2018)](https://doi.org/10.1175/JAS-D-17-0264.1), Eq. 8 and Petals _w_frict_stretch | `rain.tcr_field` |
| Friction and stretching | Combined radial difference of r² (aH ∂V/∂t − τ) / max(10 m/s, ∂M/∂r), divided by r. M = rV + fr²/2, H = 4,000 m and a = min(1, 2(r/RMW)² − 1) | Lu et al. (2018), Eqs. 6 and 11, with the Petals _w_frict_stretch attenuation and derivative floor | `rain.tcr_field` |
| Terrain ascent | Dot product of translated companion wind and terrain gradient. For r in km, scale translation by clip((300 − r)/50, 0, 1) and slope by clip((150 − r)/30, 0.2, 0.6). Set slope to zero at elevations ≤ −1 m | Lu et al. (2018), Eq. 7 with the Petals _w_topo spatial weights | `rain.tcr_field` |
| Shear ascent | Companion speed × [f + V/(r + 1 m) + ∂V/∂r] × radial shear component, prefactor 1 | Lu et al. (2018), Eq. 12 with the Petals _w_shear prefactor and radius adjustment | `rain.tcr_field` |
| Net ascent | Sum friction, stretching, terrain and shear, cap at 7 m/s, subtract 0.005 m/s of radiative subsidence and retain the positive part | Lu et al. (2018), Eq. 13, Emanuel v6.4 pointwshortnqdx and Petals _compute_vertical_velocity | `rain.rain_rate` |
| Precipitation | Efficiency 0.9 × density ratio 0.0012 × 950 hPa mixing ratio × net ascent in m/s × 3,600,000 to obtain mm/h | [Zhu et al. (2013)](https://doi.org/10.1002/2013GL058284), Lu et al. (2018), Eq. 1, and Xi et al. (2020), §2a | `rain.rain_rate` |
| Hourly screen | Set all cells to zero when the axisymmetric wind speed is below 12 m/s | Study choice informed by the initial intensity in [Emanuel et al. (2008)](https://texmex.mit.edu/ftp/pub/emanuel/PAPERS/Emanuel_etal_2008.pdf#page=4) | `rain.retained_rain` |
| Domain depth | Sum hourly rates over one-hour intervals. Weight storm totals by geodesic cell overlaps in m² and divide by the full hydraulic model domain area in m² | Study application of area weighting to the unsmoothed rainfall grid | `rain.mean_depth` |
| Track proximity | Minimum track-to-domain distance ≤ 200 km, using the track line and the active model polygon | Study adaptation of [Gori et al. (2022)](https://doi.org/10.1038/s41558-021-01272-7), [Grimley et al. (2026)](https://doi.org/10.1029/2025EF007367) and [their intersection criterion](https://github.com/lgrimley/probabilistic_TCfldHzd/blob/1d5d33ae0d5e27a4e3206b09edac7dcea14dc2a9/src/utils.py#L146) | `rain.requires_water_depth` |
| Water depth simulation | Require both track proximity and domain-mean storm rainfall ≥ 50 mm | Study selection criterion | `rain.requires_water_depth` |

### Water depth from cyclone rainfall

[Source code](../tclifeline/hazard/water_depth.py) · [Tests](../tests/test_water_depth.py)

| Rule | Value and units | Basis | Function |
|---|---|---|---|
| SFINCS grid | 100 m regular UTM grid, MERIT Hydro bilinear elevation, eight-neighbor active mask, no area pruning | [Eilander et al. (2023)](https://doi.org/10.5194/nhess-23-823-2023), §3.2.1, study domain masks | `water_depth.prepare_terrain` |
| Drainage | D8 terrain adjustment. Four-face connectivity on burned channels only. | [HydroMT-SFINCS 0.2.1](https://github.com/Deltares/hydromt_sfincs/blob/v0.2.1/hydromt_sfincs/sfincs.py), Eilander et al., §3.2.1 | `water_depth.prepare_terrain` |
| Channel threshold | Upstream area 100 km², GRWL width mask, Lin river geometry and bankfull discharge | [Eilander et al. configuration](https://doi.org/10.5281/zenodo.7274465) | `water_depth.prepare_terrain` |
| Manning roughness | Land 0.10, river 0.03, sea 0.02 s m⁻¹ᐟ³. Channel-free grids use land at bed elevation ≥ 0 m. | Eilander et al., §3.2.1 and configuration. Elevation split from HydroMT-SFINCS. | `water_depth.prepare_terrain`, `water_depth.configure_sfincs` |
| Infiltration | GCN250 average antecedent condition, median reprojection, constant infiltration term 0 | [Jaafar et al. (2019)](https://doi.org/10.1038/s41597-019-0155-x), [HydroMT-SFINCS 1.1.0](https://github.com/Deltares/hydromt_sfincs/blob/v1.1.0/hydromt_sfincs/sfincs.py) | `water_depth.configure_sfincs` |
| Momentum | Courant factor 0.5, θ = 1.0 disables spatial smoothing, advection off | Eilander et al. configuration, [Dollerup source](https://github.com/Deltares/SFINCS/tree/v2.1.1_Dollerup_release) and HydroMT-SFINCS input template | `water_depth.configure_sfincs` |
| Integration and rain timing | Time step capped at 5 s, meteorological refresh every 60 s, block precipitation input | Study solver settings. SFINCS interpolates between refresh fields. | `water_depth.configure_sfincs` |
| Output threshold | Report a peak when stage minus bed exceeds 0.05 m | Dollerup depth writer, [HydroMT-SFINCS template](https://github.com/Deltares/hydromt_sfincs/blob/v1.1.0/hydromt_sfincs/data/sfincs/sfincs.inp) | `water_depth.configure_sfincs`, `water_depth.peak_depth` |
| Initialization | Same model state after 744 h of zero rain and constant background flow where present | Study duration, with a shared restart for the two simulations | `water_depth.simulation_window` |
| Storm window | Start at the first track sample and finish 120 h after the last sample | Study clock, five-day recession following [Grimley et al. (2026)](https://doi.org/10.1029/2025EF007367) | `water_depth.simulation_window`, `water_depth.paired_rain` |
| Distributed rainfall | Hourly mm as mm/h, no spatial averaging, terminal dry samples. Background rainfall is zero. | HydroMT-SFINCS 1.1.0, study paired simulations | `water_depth.map_rain`, `water_depth.paired_rain` |
| Curve number nodata | GCN250 code 255 maps to CN 100, zero retention | GCN250 and [HydroMT-SFINCS cn_to_s](https://github.com/Deltares/hydromt_sfincs/blob/v1.1.0/hydromt_sfincs/workflows/landuse.py) | `water_depth.hourly_runoff` |
| Soil retention | S = 25,400 / CN − 254 mm for 0 < CN ≤ 100 | [HEC-HMS SCS curve number model](https://www.hec.usace.army.mil/confluence/hmsdocs/hmstrm/canopy-surface-infiltration-and-runoff-volume/infiltration/scs-curve-number-loss-model) | `water_depth.hourly_runoff` |
| Cumulative runoff | Zero for P ≤ 0.2S, otherwise (P − 0.2S)² / (P + 0.8S) mm. Difference consecutive totals. | HEC-HMS, equations 1–3 | `water_depth.hourly_runoff` |
| Catchment forcing | Sum hourly runoff × pixel area / 1,000 in m³, divide by unit catchment area and multiply by 1,000 for mm/h. Add to background in single-precision output. | Study coupling to [CaMa-Flood 4.30](https://github.com/global-hydrodynamics/CaMa-Flood_v4/tree/v4.30), [Yamazaki et al. (2011)](https://doi.org/10.1029/2010WR009726) | `water_depth.cama_forcing` |
| Routed inflow | Signed hourly outflw in m³/s at unique non-nested inflows. Repeat endpoints every 3,600 s and extend the last value one hour. | CaMa-Flood 4.30 output routine and study SFINCS boundary interpolation | `water_depth.sfincs_discharge` |
| Peak depth | Maximum reported stage minus bed in m. Single-precision interval endpoints halfway to each neighboring float. Active unreported peaks are censored, inactive cells unknown. | Dollerup output convention, study rounding bounds | `water_depth.peak_depth`, `water_depth._rounding_bounds` |
| Saved depth | Include the initial state and use hourly samples from half-hour point histories to tighten the lower endpoint | Study observation protocol | `water_depth.peak_depth` |
| Attributable damage | Storm loss minus background loss on matching assets, retaining the sign | Study attribution for paired simulations | `water_depth.damage_difference` |

### Road asset loss

[Source code](../tclifeline/impact/roads.py) · [Tests](../tests/test_roads.py)

Following [Koks et al. (2019)](https://doi.org/10.1038/s41467-019-10442-3), we use the estimated cost of removing fallen trees as a proxy for wind-related road asset loss. The estimate depends on road class, exposed length and local tree density. For rainfall, we apply depth–damage functions to the replacement value of the inundated portion of each road, then subtract the corresponding loss without cyclone rainfall.

| Rule | Value and units | Basis | Function |
|---|---|---|---|
| Cleanup classes | Motorway, trunk and primary map to primary. Secondary and tertiary retain their class. Links follow the parent. Residential and unclassified map to tertiary. | [Koks et al. (2019)](https://doi.org/10.1038/s41467-019-10442-3), Table S4, 12 retained tags | `roads.cleanup_prices` |
| Primary cleanup cost | 5,000–50,000 USD/km, midpoint 27,500 | Koks et al., Table S1 | `roads.cleanup_prices` |
| Secondary cleanup cost | 1,000–10,000 USD/km, midpoint 5,500 | Koks et al., Table S1 | `roads.cleanup_prices` |
| Tertiary cleanup cost | 500–5,000 USD/km, midpoint 2,750 | Koks et al., Table S1 | `roads.cleanup_prices` |
| Cleanup price year | 122.361624831936 / 77.3945446986751 = 1.5810109783361859 | [US GDP deflator](https://data.worldbank.org/indicator/NY.GDP.DEFL.ZS?locations=US), 2025/2005. Study assumes 2005 from the Florida claims in [Escobedo et al. (2009)](https://doi.org/10.48044/jauf.2009.018). | `roads.wind_cleanup` |
| Tree failure factor | Clamp trees/km² to [0, 10,000] and divide by 10,000 | [Crowther et al. (2015)](https://doi.org/10.1038/nature14967), [gmtra regional cyclone model](https://github.com/ElcoK/gmtra/blob/1ffe03798ab4b8d6bc6bd09c2d876a6f7994b891/gmtra/damage.py#L764-L788) | `roads.wind_cleanup` |
| Cleanup trigger | Active ordinary road with event or supported 3 s gust ≥ 151 / 3.6 m/s | Koks et al., gmtra cyclone screen. A supported crossing resolves an incomplete peak. | `roads.wind_cleanup` |
| Cleanup cost | Sum length in km × tree factor × price for hits, then apply price conversion | [gmtra](https://github.com/ElcoK/gmtra/blob/1ffe03798ab4b8d6bc6bd09c2d876a6f7994b891/gmtra/damage.py#L256-L267), study price midpoints | `roads.wind_cleanup` |
| Missing tree density | Contribution 0, additional upper allowance at factor 1 | Study bounds on the gmtra factor | `roads.wind_cleanup` |
| Base lanes | Motorway 4, trunk through tertiary 2, local 1 | Study adaptation of [van Ginkel et al. (2021)](https://doi.org/10.5194/nhess-21-1011-2021), Table 1, and [OSdaMage 2.0](https://doi.org/10.5281/zenodo.4588800) | `roads.replacement_band` |
| Lane multiplier | max(0.5, 1 + 0.25 × excess lanes) | van Ginkel et al., §2.4.1. Floor is a study assumption. | `roads.replacement_band` |
| Tertiary lanes | Integer counts 1–6 use 0.75, 1, 1.5, 1.75, 2, 2.25. Larger counts use the final entry. | OSdaMage 2.0, Max_damages H9:M9 | `roads.replacement_band` |
| Replacement bounds | Multiply unit prices by lane factor and way length in km. Weight paved and unpaved prices by their shares for unknown surfaces. | Study valuation using van Ginkel et al., Table 1, and [regional and national cost bands](DATA.md#road-construction-prices) | `roads.replacement_band` |
| Lighting | Exact tags yes, 24/7, automatic or disused on motorway or trunk | OSdaMage 2.0, lighting selection | `roads._curve_group` |
| C1 and C2 | Lit motorway/trunk at 0, 0.5, 1, 1.5, 2, 6 m. Damage (%) 0, 1, 3, 7.5, 10, 20 and 0, 2, 6, 10, 12, 22. | van Ginkel et al., Table 2 | `roads.damage_ratio` |
| C3 and C4 | Other motorway/trunk at the same depths. Damage (%) 0, 0.2, 0.4, 2.5, 3, 4 and 0, 1.5, 4, 20, 25, 35. | van Ginkel et al., Table 2 | `roads.damage_ratio` |
| C5 and C6 | Remaining roads at 0, 0.5, 1, 2, 6 m. Damage (%) 0, 1.5, 2.5, 3.5, 5 and 0, 12, 20, 28, 35. | van Ginkel et al., Table 2 | `roads.damage_ratio` |
| Flow combination | Mean of two linearly interpolated fractions. Plateau beyond 6 m. | van Ginkel et al., §2.5, OSdaMage 2.0 | `roads.damage_ratio` |
| Channel exclusion | Flag every hit with an ID of a four-connected integer-depth polygon touching a channel cell on the full grid. | Study rule for matching polygon identifiers. Permanent water and road–river overlap are discussed in [Eilander et al. (2023)](https://doi.org/10.5194/nhess-23-823-2023), §3.3.1, and van Ginkel et al., §4 | `roads.river_hits` |
| Water depth screen | 15 ≤ depth < 5,000 cm, excluding bridges and tunnels | Study includes equality at 15 cm. Eilander et al., §3.3.1, [Rentschler et al. (2022)](https://pmc.ncbi.nlm.nih.gov/articles/PMC9240081/), OSdaMage 2.0 upper filter | `roads.water_damage` |
| Way depth | Truncate the unweighted mean of eligible hit depths to whole cm, then divide by 100 for m | OSdaMage 2.0, road overlay | `roads.water_damage` |
| Cost band position | Linear interpolation at 75% for lit motorway/trunk, 25% for other motorway/trunk and 50% elsewhere | van Ginkel et al., §2.5 | `roads.water_damage` |
| Pavement damage | Whole-way value / way length × sum of eligible hit lengths × damage fraction | van Ginkel et al., §§2.3.1 and 2.5 | `roads.water_damage` |
| Protection standard | Motorway through secondary / remaining roads in years. High income 50/20, upper middle 20/10, lower middle and low 10/10. | Koks et al., Table S7, [gmtra](https://github.com/ElcoK/gmtra/blob/1ffe03798ab4b8d6bc6bd09c2d876a6f7994b891/gmtra/utils.py#L505-L545) | `roads.design_years` |
| Protection frequency | Sort each way by decreasing event depth, preserving ties. Retain if preceding annual weight plus half the current weight is strictly below 1 / design years. | Study conversion of Koks et al., Table S7 to weighted events | `roads.annual_rainfall_loss` |
| Annual pavement loss | Sum retained weight × (storm damage − background damage). Recompute the frequency cut in every omission. | Paired attribution and resampling in this study | `roads.annual_rainfall_loss` |

### Commuting disruption

[Source code](../tclifeline/impact/commuting.py) · [Tests](../tests/test_commuting.py)

| Rule | Value and units | Basis | Function |
|---|---|---|---|
| Demand | pᵢⱼ = flowᵢⱼ / Σ flow over positive pairs. Use generated commuting flows | [Rong et al. (2025), §3](https://arxiv.org/html/2505.15870v1), study normalization | `commuting.dry_routes` |
| Route choice | Directed free-flow time = km / (km/h). Assign each pair to one minimum-time path. Retain the first predecessor on a tie | [Dijkstra (1959), Problem 2](https://ir.cwi.nl/pub/9256/9256D.pdf#page=2), study all-or-nothing assignment | `commuting.dry_routes`, `commuting._fastest_tree` |
| Tree cover | Valid canopy pixel, H ≥ 3 m | [WRI urban tree cover baseline](https://coolcities.wri.org/data-and-methods/tree_cover_baseline) using Tolan et al. (2024) | `commuting.wind_edges` |
| Tree contact | Centerline distance d ≤ H, peak canopy-cell gust ≥ 151 / 3.6 m/s, ordinary roads only. Track unresolved pairs separately | Study reach rule informed by Hu et al. (2021) and Hou and Chen (2020), Koks et al. (2019) gust threshold | `commuting.wind_edges` |
| Channel hits | Exclude a way if every polygon hit of at least 30 cm belongs to the river set | Study river screen paired with the passenger-car limit | `commuting.river_only_ways` |
| Road support | Zero closure depth outside the SFINCS domain, on bridges, tunnels and excluded ways | Study routing boundary and channel rule | `commuting.road_water_depths` |
| Passability | Edge depth ≥ 0.30 m, single-precision depth comparison | [Pregnolato et al. (2017), passenger cars](https://doi.org/10.1016/j.trd.2017.06.020), study precision | `commuting.depth_closures` |
| Protection | Descending edge depths, stable ties. Positive rate and cumulative rate minus half the current rate < 1/T. Use T from roads.design_years | Study weighted-event adaptation of Koks et al. (2019), Table S7 | `commuting.depth_closures` |
| Route indicator | A path is hit if any edge is closed. Count each path once | Study pre-storm route rule | `commuting.path_hits` |
| Storm union | I = wind hit OR (closure with cyclone rainfall AND no background closure) at the pair level | Study paired attribution and same-event union | `commuting.affected` |
| Commuters affected | X = Σ pᵢⱼ Iᵢⱼ, N = C X. C is the mean of lower and upper road commuter estimates | Study commuting reference applied to GlODGen shares | `commuting.affected` |

### Transmission line asset loss

[Source code](../tclifeline/impact/lines.py) · [Tests](../tests/test_lines.py)

| Rule | Value and units | Basis | Function |
|---|---|---|---|
| Line category | OpenStreetMap power=line, excluding minor_line, independent of voltage and circuit count | Study transmission inventory, [OpenStreetMap](https://wiki.openstreetmap.org/wiki/Tag:power%3Dline) | `lines.transmission_line` |
| Construction cost | Median of eight construction or first costs, IDs 24–27 and 36–39, 234.33437395538596 rounded to 234.33 EUR/m in 2020 | [Nirandjan et al. (2024), Table D3 v1.1.0](https://doi.org/10.5281/zenodo.13889558), study price choice | `lines.construction_price`, `lines.annual_loss` |
| Currency factor | 1.1421961089494 × 122.361624831936 / 100, rounded to 1.3976097177 USD 2025 per EUR 2020 | [ECB annual USD/EUR](https://data.ecb.europa.eu/data/datasets/EXR/EXR.A.USD.EUR.SP00.A) and [US GDP deflator](https://data.worldbank.org/indicator/NY.GDP.DEFL.ZS?locations=US) | `lines.annual_loss` |
| Wind curves | W6.1, W6.2 and W6.3, 10 m height and 3 s duration. Fill blanks with the curve maximum, discard empty wind rows only for a flat tail | [Nirandjan application, converted Table D2](https://github.com/snirandjan/gmhcira/tree/858b377e1026d3a9d41dc75e2949777642f7507d) | `lines.prepare_curves` |
| Damage fraction | Linear interpolation against gust in m/s with constant endpoints. Negative or nonfinite winds stay unknown | Nirandjan application with study wind precision | `lines.damage_ratios` |
| Damaged length | Sum segment length in m × damage fraction per asset, storm and curve | Nirandjan et al. (2024), study segment integration | `lines.damaged_lengths` |
| Asset loss | Annualize each curve by asset, multiply by construction cost and currency factor. Take linear 25th, 50th and 75th percentiles per asset, then sum. No mapped lines or an incomplete asset yields unknown loss | Study aggregation using the three vulnerability curves | `lines.annual_loss` |

### Electricity service disruption

[Source code](../tclifeline/impact/outage.py) · [Tests](../tests/test_outage.py)

| Rule | Value and units | Basis | Function |
|---|---|---|---|
| Grid selection | At least one native event maximum strictly inside the administrative polygon exceeds 30 m/s, one-minute sustained wind | [Mühlhofer et al. (2024)](https://doi.org/10.1016/j.oneear.2024.03.010), p. 726, [get_selected_tcs_api](https://github.com/Evelyn-M/global-service-disruptions/blob/cad063322ae27dfa3b0e7fffd5874306070a3d92/main_scripts/impacts_cascades_generic.py#L357) | `outage.wind_selected` |
| Line fragility | Zero up to 30 m/s, exp[0.6931(v − 30)/30] − 1 for 30 < v < 60 m/s | [Guo et al. (2020), Eq. 2 and §6.1](https://www.mdpi.com/1996-1073/13/14/3681). Mühlhofer et al. (2024), [p_fail_pl](https://github.com/Evelyn-M/global-service-disruptions/blob/cad063322ae27dfa3b0e7fffd5874306070a3d92/main_scripts/impacts_cascades_generic.py#L215) | `outage.failure_probabilities` |
| Line collapse | Probability 1 at v ≥ 60 m/s | Guo et al. (2020), Eq. 2, includes twice the design speed in the collapse branch | `outage.failure_probabilities` |
| Tower fragility | 0.95 / (1 + exp[−0.1(v − 80)]), v in m/s, including v = 0 | Mühlhofer et al. (2024), Table S4, approximation to [Panteli et al. (2017), Fig. 1](https://doi.org/10.1109/TPWRS.2016.2641463). Parameters from [pt_impf](https://github.com/Evelyn-M/global-service-disruptions/blob/cad063322ae27dfa3b0e7fffd5874306070a3d92/main_scripts/impacts_cascades_generic.py#L263) | `outage.failure_probabilities` |
| Point draws | One Bernoulli draw per positive probability, in point order. Restart MT19937 with seed 47 per component and grid-event pair | Study implementation of Mühlhofer et al. (2024), [binary_impact_from_prob](https://github.com/Evelyn-M/global-service-disruptions/blob/cad063322ae27dfa3b0e7fffd5874306070a3d92/main_scripts/impacts_cascades_generic.py#L426) | `outage.sample_failures` |
| Failed length | 500 m per failed point, tallied separately for lines and towers | Mühlhofer et al. (2024), p. 726 and Table S2, binary_to_origres | `outage.edge_failures` |
| Directed disconnection | Either failed length strictly exceeds 500 m | Mühlhofer et al. (2024), ImpactThresh and impacts_to_network | `outage.edge_failures` |
| Station depth | Cell containing the inventory point, floor of inverse-transformed column and row. Polygons require complete coverage | FEMA Hazus 6.1 Flood Model Technical Manual §10.3 and study support rule | `outage.station_depths` |
| Station failure | Depth ≥ 1.2192 m (4 ft), separately for event and background | Study application of FEMA Hazus 6.0 and 6.1 Inventory Technical Manuals, Table 10-13, ESSL/ESSM/ESSH | `outage.station_failures` |
| Overlapping domains | One station per grid and event. Require agreement of all complete paired threshold states for both depth bounds. Unknown stations cause no node removal | Study treatment of incomplete water depth coverage | `outage.station_failures` |
| Station link | One nearest line node per station in longitude and latitude, no distance cutoff | Study application of [CLIMADA Petals network calculations](https://github.com/CLIMADA-project/climada_petals/blob/bee6d69a1e51506e3f9143a72d03689b75080340/climada_petals/engine/networks/nw_calcs.py#L98), _select_closest_k | `outage.station_nodes` |
| Electricity cascade | On a directed graph set both functional states of each failed element to zero. Recompute end-user supply even after a single iteration | Mühlhofer et al. (2024), Table S3 and Note S1, [Graph.cascade](https://github.com/CLIMADA-project/climada_petals/blob/bee6d69a1e51506e3f9143a72d03689b75080340/climada_petals/engine/networks/nw_calcs.py#L742) with the study’s electricity-only settings | `outage.cascade_supply` |
| Incremental interruption | Baseline supply > 0, event supply = 0 and, for rainfall, background supply ≠ 0 at the same user | Mühlhofer et al. (2024), Fig. 9 and study paired-run rule | `outage.newly_unserved` |
| People without power | Sum newly interrupted WorldPop counts over grids, divide by all retained counts inside the settlement, multiply by 2025 population | Study settlement estimator. Missing required grids or no retained population give an unknown estimate | `outage.settlement_outage` |

### Annual risk

[Source code](../tclifeline/risk.py) · [Tests](../tests/test_risk.py)

| Rule | Value and units | Basis | Function |
|---|---|---|---|
| Annual weight | w = λ / π, or λ / (π π₂) with conditional sampling | [Horvitz and Thompson (1952), Eq. 6](https://ww2.arb.ca.gov/sites/default/files/2025-09/Horvitz-GeneralizationSamplingWithout-1952.pdf#page=8), [inverse probability estimator](https://online.stat.psu.edu/stat506/Lesson03) | `risk.annual_weights` |
| Annual risk | R = Σₑ wₑ Lₑ, preserving unknown loss. L in 2025 USD or person-events | Study application of inverse probability weighting | `risk.annual_risk` |
| Year omission | Exclude one year and scale the other rates by 20/19, including when the omitted year has no storms | Study design, 20 climate-year blocks | `risk.deletion_weights` |
| Linear omission | R₍ᵧ₎ = (R − Cᵧ) × 20/19 for annual-weighted contributions Cᵧ. Re-rank protected roads for each omission | Delete-group jackknife for additive responses | `risk.yearly_replicates` |
| Second sampling stage | V₂ = Σ(1 − π₂)(w L)² for independent conditional draws. In the reported baseline V₂ is zero | Study conditional sampling estimator | `risk.sampling_variance` |
| Standard error | SE² = (19/20) Σᵧ(R₍ᵧ₎ − mean of replicates)² + V₂ | Delete-group jackknife and optional independent variance | `risk.interval` |
| Annual interval | R ± 2.093 SE, 95% limits, 19 degrees of freedom | [NIST Student t table](https://www.itl.nist.gov/div898/handbook/eda/section3/eda3672.htm), study rounding | `risk.interval` |
| Joint interval | Add estimates and pair replicates by omitted year before calculating the SE | Study paired climate-year estimator | `risk.joint_interval` |
| Period ratio | r = F/H, limits r exp(±1.96 √[(SEₕ/H)² + (SEᶠ/F)²]) | First-order delta method for independent periods, 95% normal quantile | `risk.ratio_interval` |
| Symmetric decomposition | ΔR = Δλ (μ₁ + μ₂)/2 + Δμ (λ₁ + λ₂)/2. Here λ is storm frequency and μ mean consequence per storm | [Shorrocks (2013)](https://doi.org/10.1007/s10888-011-9214-z), averaging both factor orders | `risk.decompose` |

### Settlement scaling

[Source code](../tclifeline/scaling.py) · [Tests](../tests/test_scaling.py)

Each fit compares settlements of different sizes within one climate period. For two settlements with a size ratio of two, the fitted ratio of expected annual risks is 2ᵝ. Within each sector we compare the exponents for asset loss and service disruption. Their difference measures how much more steeply one outcome scales than the other. The covariance accounts for the settlements shared by the two fits.

| Rule | Value and units | Basis | Function |
|---|---|---|---|
| Annual scaling | Mean risk = exp(α + β ln S), one size attribute per fit | [Bettencourt et al. (2007), Eq. 1](https://wiki.santafe.edu/images/images/3/36/Bettencourt_et_al_2007.pdf#page=2), extended from population to other size attributes in this study | `scaling.ppml` |
| Estimation sample | Finite observed loss ≥ 0, finite size > 0, at least three rows and two distinct sizes for two-parameter inference | [Santos Silva & Tenreyro (2006), Eq. 9](https://personal.lse.ac.uk/tenreyro/jensen08k.pdf#page=5) and study coverage | `scaling._sample`, `scaling._fit` |
| PPML score | Xᵀ(y − μ) = 0, X = [1, ln S − mean(ln S)] | Santos Silva & Tenreyro (2006), Eq. 9, with study centering | `scaling._fit` |
| Newton increment | H⁻¹Xᵀ(y − μ), H = Xᵀ diag(μ) X | Derivative of the PPML score | `scaling._fit` |
| Annual fit start | β = 1, intercept = ln(max(mean risk, 10⁻¹²)) | Study solver | `scaling._fit` |
| Annual convergence | Largest absolute increment < 10⁻¹⁰, at most 200 iterations | Study solver | `scaling._fit` |
| Contrast fit start | β = 0.5, intercept = ln(max(mean risk, 10⁻³⁰⁰)) | Study solver | `scaling._fit` |
| Contrast increment | Each coefficient step clipped to [−2, 2] | Study solver | `scaling._fit` |
| Contrast convergence | Largest absolute increment < 10⁻¹¹, at most 500 iterations | Study solver | `scaling._fit` |
| Iterative mean | Clip linear predictor to [−700, 700] during iteration, evaluate final mean without clipping | Study solver | `scaling._fit` |
| Robust variance | H⁻¹ Xᵀ diag((y − μ)²) X H⁻¹ | Santos Silva & Tenreyro (2006), p. 645, [Weesie (1999), p. 36](https://www.stata.com/products/stb/journals/stb52.pdf#page=36) | `scaling._fit` |
| Finite sample factor | Multiply variance by n/(n − 2) or each slope influence by √(n/(n − 2)) | Study HC1 convention, two coefficients | `scaling._fit` |
| Coverage across fits | Both periods observed for period comparisons, indicator-specific coverage with zero influence outside each sample for indicator comparisons | Study design and Weesie (1999), pp. 35–38 | `scaling.difference` |
| Paired covariance | Sum of products of aligned slope influences | Weesie (1999), p. 36 | `scaling.difference` |
| Contrast test | Δ = β₁ − β₂, V = SE₁² + SE₂² − 2 Cov, z = Δ/√V | Weesie (1999), p. 37, scalar Wald contrast | `scaling.difference` |
| Variance floor | V ≥ 10⁻³⁰⁰ before taking the square root | Study solver | `scaling.difference` |
| Scaling intervals | β or Δ ± 1.96 SE | Two-sided 95% normal approximation | `scaling.Exponent.ci95`, `scaling.Contrast.ci95` |
