# Data preparation

The [examples](../examples) run offline with NumPy. The global assessment uses the external products below. Obtain the inputs from their providers under the terms on each record. No raw data, settlement records, third-party software or pretrained weights are distributed here.

## Included event totals

[wind_outages.npz](../examples/wind_outages.npz) contains four numeric vectors for the same 10,000 sampled ERA5 storms, in catalog order. Read it with `numpy.load`. Weighting each storm’s affected population by its annual rate gives person-events per year. A resident who loses power in two storms contributes to both.

| Field | Meaning |
|---|---|
| `year` | Climate year in 1995–2014 |
| `parent_rate` | Occurrences per year of the corresponding parent storm before sampling |
| `inclusion` | Stratum sampling fraction, between zero and one |
| `people` | Estimated number of people without power due to the storm’s winds, summed across settlements before annual weighting |

[Annual outages](../examples/annual_outages.py) divides the rate by the inclusion probability once. [Synthetic risk](../examples/synthetic.py) constructs its own storm winds, exposure and settlement sizes.

## Climate and cyclones

| Source and access | Preparation | Terms |
|---|---|---|
| ERA5 [single levels](https://cds.climate.copernicus.eu/datasets/reanalysis-era5-single-levels) and [pressure levels](https://cds.climate.copernicus.eu/datasets/reanalysis-era5-pressure-levels) | For 1995–2014 prepare monthly sea surface temperature, pressure, temperature and humidity profiles, daily horizontal winds at 250 and 850 hPa, and mean runoff for upstream routing. | Copernicus Climate Change Service, CC BY 4.0 for the current product |
| [CMIP6 via ESGF](https://esgf-data.dkrz.de/search/cmip6-dkrz/) | MPI-ESM1-2-LR, member r1i1p1f1, historical 1995–2014 and SSP5-8.5 2081–2100. Obtain monthly tos, psl, ta and hus and daily ua and va. Retain the climate calendar. | [CMIP6 model licenses](https://wcrp-cmip.github.io/CMIP6_CVs/docs/CMIP6_source_id_licenses.html), CC BY 4.0 for MPI-ESM1-2-LR |
| [IBTrACS v04r01](https://www.ncei.noaa.gov/products/international-best-track-archive) | Select nonprovisional tropical storms at 00, 06, 12 or 18 UTC. Count the first 35 kt crossing in the historical window, using the US series when available and WMO otherwise. The WMO fallback retains the reporting agency’s averaging period. | NOAA NCEI public archive, cite the dataset and contributing agencies |
| [Lin et al. model v1.1](https://github.com/linjonathan/tropical_cyclone_risk/tree/63a760f5ff95d84e7b4f388c40e83f11bcdc418f) | Prepare the model namelist and forcing for one period. Run `events.downscale` with the external checkout on the Python path. Record the number of qualified seeds in each year. | MIT |
| [Climate Data Operators 2.6.1](https://code.mpimet.mpg.de/projects/cdo) | For the MPI catalogs, remap sea surface temperature bilinearly to the atmospheric grid with extrapolation off. Apply four-neighbor distance weighting to the remaining missing cells on the remapped grid. ERA5 retains its land mask. | GPL-2.0 or later |

The model interface calls the upstream global driver. The study also used deterministic random streams, periodic longitude handling, calendar alignment, covariance checks and isolation of rejected tracks. These run-specific adaptations are external to this package. For the probability sample, provide hourly longitudes, latitudes, elapsed seconds, native maximum winds, seed month and year. Keep circular winds separate for the radial profile and hourly rainfall screen. Assign outer radii in parent order before subsetting tracks.

## Wind and rainfall

| Source and access | Preparation | Terms |
|---|---|---|
| [Chavas wind model v1.0](https://doi.org/10.4231/CZ4P-D448) | Supply a Python 3 compatible callable for `ER11E04_nondim_r0input` with the Python return order. The archived Python implementation targets Python 2. | CC0-1.0 on the archive record. The original bundle also carries a distribution notice. |
| [USGS 3DEP](https://www.usgs.gov/3d-elevation-program) and [FABDEM 1.2](https://data.bris.ac.uk/data/dataset/s5hqmjcdj8yo2ibzi9b4ew3sn) | Use native one-arcsecond elevation in meters. Use 3DEP in the United States and FABDEM elsewhere. Sample directional profiles at DEM cell centers. | USGS public domain and [FABDEM CC BY-NC-SA 4.0](https://data.bris.ac.uk/datasets/s5hqmjcdj8yo2ibzi9b4ew3sn/license.txt) |
| [CGLS LC100 2019 v3.0.1](https://doi.org/10.5281/zenodo.3939050), [Global Wind Atlas 4](https://doi.org/10.11583/DTU.28955279.v2), [WindKit 2.2.0](https://pypi.org/project/windkit/2.2.0/) | Crosswalk land cover to the GWA4 micro-scale roughness classes. Supply non-forest roughness lengths in meters and clipped ray lengths by direction. | LC100 and GWA4 CC BY 4.0, WindKit BSD-3-Clause |
| [Geoscience Australia Wind_multipliers](https://github.com/GeoscienceAustralia/Wind_multipliers) | Use tree `127f78b02b019b8e7b2eae30edf3009990f5cf10`. Supply the topographic `multiplier_calc` callable for hill profiles. | GPL-3.0 |
| [Emanuel rainfall scripts v6.4](https://texmex.mit.edu/pub/emanuel/ForAlex/) | Sample the 600 hPa temperature at track positions with bilinear interpolation and periodic longitude. Pass temperature in K and circular wind to the humidity adapter. Compute motion on the complete hourly track. | WindRiskTech notice. No package license was identified. |
| [CLIMADA core 6.1.0](https://github.com/CLIMADA-project/climada_python/tree/v6.1.0) and [Petals 6.2.0](https://github.com/CLIMADA-project/climada_petals/tree/6ecd7af096f126df2da1023fbc5013765566d5e9) | Prepare a CLIMADA track with q950 in kg/kg and shear components in m/s. Obtain the topography_land_360as and c_drag_500 rasters through CLIMADA. Pass cell centers in latitude, longitude order. | GPL-3.0 for both packages. Raster terms follow their provider records. |
| [Grimley et al. event selection](https://github.com/lgrimley/probabilistic_TCfldHzd/tree/1d5d33ae0d5e27a4e3206b09edac7dcea14dc2a9) | Use the active SFINCS domain for the buffered track intersection. Compute geodesic overlaps between rainfall cells and that domain. | MIT |

## Water depth and upstream inflow

Use hourly cyclone rainfall to simulate water depths at roads and substations. Run the same domain without cyclone rainfall to isolate the additional asset loss and service disruption attributable to the storm.

| Source and access | Preparation | Terms |
|---|---|---|
| [Eilander et al. model configuration](https://doi.org/10.5281/zenodo.7274465) | Use the regular-grid recipe, a local UTM projection, the active domain and outlet geometries. | GPL-3.0 |
| [HydroMT](https://github.com/Deltares/hydromt) and [HydroMT-SFINCS](https://github.com/Deltares/hydromt_sfincs) | Use 0.4.5 with 0.2.1 for terrain preparation. Migrate the grid, elevations, roughness and masks into 0.10.0 with 1.1.0 for configuration and rainfall mapping. Keep these environments separate. | HydroMT MIT, HydroMT-SFINCS GPL-3.0 |
| [MERIT Hydro v1.0.1](https://developers.google.com/earth-engine/datasets/catalog/MERIT_Hydro_v1_0_1), [GRWL v1.01](https://doi.org/10.5281/zenodo.1297434), [Lin river network](https://doi.org/10.5281/zenodo.3552776) | Register elevation, drainage, water mask and river geometry with bankfull discharge in the [HydroMT catalog](https://deltares.github.io/hydromt/v1.3.0/user_guide/data_catalog/data_existing_cat.html). | MERIT CC BY-NC 4.0 or ODbL 1.0, GRWL CC BY 4.0, HydroMT Lin river layer CC BY-NC 4.0 |
| [GCN250 v1](https://doi.org/10.6084/m9.figshare.7756202.v1) | Use the average antecedent condition (ARC II) grid. Maintain the original pixels for upstream runoff. | CC BY 4.0 |
| [SFINCS 2.1.1 Dollerup](https://github.com/Deltares/SFINCS/tree/v2.1.1_Dollerup_release) | Run storm and background inputs from the same restart. Retain bed elevation, active mask, maximum stage and hourly observations. The study used a mixed-precision GPU build derived from this version. | GPL-3.0 |
| [CaMa-Flood 4.30](https://github.com/global-hydrodynamics/CaMa-Flood_v4/tree/v4.30) | Where upstream discharge is required, prepare the global six-arcminute map, unit catchment areas and matching monthly restart. Use hourly signed flow at distinct, nonnested inlet locations. | Apache-2.0 for software. Obtain maps separately under their archive terms. |

The public functions prepare forcing and read numerical arrays. Run the hydrodynamic and river models externally. Retain a common georeferenced grid for background and storm outputs. Derive asset impacts separately for the two runs before subtraction.

## Settlements, roads and power lines

| Source and access | Preparation | Terms |
|---|---|---|
| [GHS Urban Centre Database R2024A](https://data.jrc.ec.europa.eu/dataset/1a338be6-7eaf-480c-9664-3a8ade88cbcd) | Use the urban center boundaries and the 2025 attributes listed [below](#settlement-attributes). | European Commission reuse terms, CC BY 4.0 with the rights identified for individual layers |
| [OpenStreetMap Planet](https://planet.openstreetmap.org/) | Use the August 3, 2026 snapshot. Retain road tags for class, lanes, lighting, surface, bridges and tunnels. Measure way and exposed lengths in km, transmission segments in m. Retain substation points and footprints. | [OpenStreetMap contributors, ODbL 1.0](https://www.openstreetmap.org/copyright) |
| [Crowther tree density, revision 01](https://elischolar.library.yale.edu/yale_fes_data/1/) and [Koks et al. model](https://github.com/ElcoK/gmtra/tree/1ffe03798ab4b8d6bc6bd09c2d876a6f7994b891) | Match density in trees/km² to ordinary road segments. Keep missing density separate. Use the study price midpoints. | Yale record CC BY-ND 4.0, gmtra AGPL-3.0 |
| [OSdaMage 2.0](https://doi.org/10.5281/zenodo.4588800), [van Ginkel et al.](https://doi.org/10.5194/nhess-21-1011-2021) and [World Bank ROCKS, June 2018](https://www.worldbank.org/content/dam/doingBusiness/media/Special-Reports/ROCKS-Update-June-2018.xlsx) | Prepare per-km construction bands from the study’s national and regional references, including ROCKS 2018 actual new construction. Supply the relevant terrain and surface bands and paved shares. Use settlement income group for the design period. | [OSdaMage code](https://github.com/keesvanginkel/OSdaMage) MIT. Price records have source-specific terms. |
| [WRI urban tree cover](https://coolcities.wri.org/data-and-methods/tree_cover_baseline) and [Meta canopy heights](https://registry.opendata.aws/dataforgood-fb-forests/) | Use one-meter canopy heights and validity masks. For each pixel–edge contact retain centerline distance and peak gust at the pixel. | CC BY 4.0, credit the original height map |
| [GlODGen 0.1](https://github.com/tsinghua-fib-lab/generate-od-pubtools) and [Rong et al.](https://arxiv.org/abs/2505.15870) | Generate commuting flows, map origins and destinations to the directed free-flow network and normalize positive flows. Supply lower and upper estimates of the road commuting population using local estimates or income-group references. | MIT for the software. Imagery, population inputs and model weights retain their provider terms. |
| [Nirandjan et al. v1.1.0](https://doi.org/10.5281/zenodo.13889558) and [gmhcira](https://github.com/snirandjan/gmhcira/tree/858b377e1026d3a9d41dc75e2949777642f7507d) | Read construction prices from Table D3. Use the application’s converted Table D2 sheet W_Vuln_V10m_3sec. Supply gust speed in m/s and W6.1, W6.2 and W6.3 as fractional damage columns. | Tables CC BY 4.0, application MIT |
| [ECB exchange rates](https://data.ecb.europa.eu/data/datasets/EXR/EXR.A.USD.EUR.SP00.A) and [World Bank GDP deflator](https://data.worldbank.org/indicator/NY.GDP.DEFL.ZS?locations=US) | Use the 2020 annual USD/EUR average and US deflator ratios to 2025. The [price tables](METHODS.md#road-asset-loss) give the exact factors. | ECB reuse terms with attribution, World Development Indicators CC BY 4.0 |

### Road construction prices

Supply lower and upper unit prices in 2025 US dollars per kilometer. For regional estimates, use actual new construction in [World Bank ROCKS, June 2018](https://www.worldbank.org/content/dam/doingBusiness/media/Special-Reports/ROCKS-Update-June-2018.xlsx), sheet *All*. Adjust each cost from its observation year and group by region and lane class. The study retains regional groups with two observations and pools smaller groups globally.

[GIRI, Tables 8–10](https://giri.unepgrid.ch/sites/default/files/2023-11/2.4-INGENIAR-CDRI-Background-Report-Risk-model.pdf#page=48) gives terrain classes, highway rates and structure costs. The study applies the highway ratios to all ordinary road classes. The multipliers are 1 for slopes up to 10°, 1.715/1.090 above 10° through 25°, and 2.120/1.090 above 25°. Unknown slope receives a factor of 1. Bridges and tunnels are excluded from pavement damage.

National price bands are study assumptions. [Brooks and Liscow, Table 1](https://www.leahbrooks.org/leahweb/papers/2019-11-01_brooks_liscow_nber_volume_draft_v2.pdf#page=36) gives US construction costs per mile. [BITRE, Table 3](https://www.bitre.gov.au/sites/default/files/cr_003.pdf#page=5) gives Australian costs per lane-kilometer. These sources inform typical costs. The study sets the bounds separately.

### Settlement attributes

Join observations by settlement identifier. Fit each measure separately and align settlement rows before comparing slopes. Keep unknown inventory and service coverage as missing values.

| Measure | Definition | Unit |
|---|---|---|
| Population | Residents in the settlement (`GC_POP_TOT_2025`) | People |
| Settlement area | Entire area within the settlement boundary (`GC_UCA_KM2_2025`) | km² |
| Building footprint | Ground area covered by buildings (`GH_BUS_TOT_2025` divided by 1,000,000) | km² |
| Building volume | Total volume of buildings (`GH_BUV_TOT_2025`) | m³ |
| Nonresidential footprint | Ground area covered by nonresidential buildings (`GH_BUS_NRE_2025` divided by 1,000,000) | km² |
| Road length | Total length of ordinary road segments | km |
| Power line length | Total length of transmission lines | km |
| Substations | Number of substations | Count |

## Electricity infrastructure and service disruption

| Source and access | Preparation | Terms |
|---|---|---|
| [Global service disruptions](https://github.com/Evelyn-M/global-service-disruptions/tree/cad063322ae27dfa3b0e7fffd5874306070a3d92) and [study archive](https://doi.org/10.3929/ethz-b-000648007) | Use the authors’ regional network preparation and solve baseline supply. Retain point order, directed edge indices and user identities across simulations. | GPL-3.0 for the application. Refer to the archive for data terms. |
| [CLIMADA Petals network branch](https://github.com/CLIMADA-project/climada_petals/tree/bee6d69a1e51506e3f9143a72d03689b75080340) and [trails](https://github.com/BenDickens/trails/tree/a89a1a901c7be38cdcb7a59339587e518ab8f14d) | Use a separate environment from rainfall Petals. Prepare the power-line to population dependency with one link, no distance limit and a 0.6 threshold. Supply a solved network to the cascade interface. | Network branch LGPL-3.0, trails MIT |
| [Gridfinder 1.1.1](https://doi.org/10.5281/zenodo.3628142) and [Global Power Plant Database 1.3](https://datasets.wri.org/dataset/globalpowerplantdatabase) | Clip the grid to each region. Use estimated 2017 generation, supplement missing plants with OSM records and connect plants to their nearest grid nodes. | CC BY 4.0 for both datasets |
| [WorldPop](https://hub.worldpop.org/) and [World Bank electricity access](https://data.worldbank.org/indicator/EG.ELC.ACCS.ZS) | Use 2020 UN-adjusted population at 1 km and country access rates to allocate connections. Retain both the national target and the allocation actually reached. | CC BY 4.0 |
| [IEA electricity data](https://www.iea.org/data-and-statistics) | Use national final electricity consumption for 2020. Allocate demand by connected population and scale generation to the same national total. | IEA dataset-specific terms |
| [FEMA Hazus manuals](https://www.fema.gov/flood-maps/products-tools/hazus/user-technical-manuals) | Use Inventory 6.0 and 6.1, Table 10-13, with Flood 6.1, chapter 10. Match a covered substation’s coordinate to the containing cell and nearest line node. | FEMA public technical documentation |

A simulated connection represents reference network access. For each event, aggregate newly unserved users and retained users over the required grids before applying the settlement population. Missing grids leave the settlement estimate unknown.
