<div align="center">

# A global assessment of tropical cyclone risks to road transport and electricity infrastructure across human settlements

**Zengjun Guo** · Peking University

[Results](#results) · [Methods](docs/METHODS.md) · [Getting started](#getting-started) · [Data](docs/DATA.md) · [Validation](docs/VALIDATION.md)

</div>

**How well do direct asset losses capture the disruption of essential services during tropical cyclones?** We model strong winds and extreme rainfall from the same storms to compare damage to roads and power lines with interruptions to commuting and electricity supply.

Our preliminary results show that **extreme rainfall extends commuting disruption far inland**. For cyclone winds, **the relationship between asset loss and service disruption reverses across sectors**. As settlement size increases, commuting disruption grows faster than road asset loss, while power line losses grow faster than the number of people without power.

![A simulated tropical cyclone produces wind and rainfall fields. The model links these fields to asset loss and service disruption, then compares annual risk across settlements.](assets/framework.png)

The baseline spans 1995–2014. We model wind across 3,330 settlements worldwide.

## Method

1. **Tropical cyclones.** We generate synthetic storms from ERA5 and CMIP6 with the [Lin et al. model](https://doi.org/10.1029/2023MS003686), calibrate their frequency against historical observations and draw a stratified sample.
2. **Strong winds.** We combine the [Chavas et al. wind profile](https://doi.org/10.1175/JAS-D-15-0014.1) with storm motion and account for local terrain and surface roughness.
3. **Extreme rainfall.** We model [hourly rainfall](https://doi.org/10.1175/JAS-D-17-0264.1) for the same storms. We run [SFINCS](https://doi.org/10.1016/j.coastaleng.2020.103796) with and without cyclone rainfall to estimate water depths along roads and at substations.
4. **Asset loss.** We estimate [road asset loss](docs/METHODS.md#road-asset-loss) from [wind exposure](https://doi.org/10.1038/s41467-019-10442-3) and [water depth along roads](https://doi.org/10.5194/nhess-21-1011-2021). We estimate [transmission line losses](https://doi.org/10.5281/zenodo.13889558) from wind gusts, exposed length and construction costs.
5. **Service disruption.** We estimate how many commuters encounter a blocked segment on their [route to work](https://arxiv.org/abs/2505.15870) and how many people are left without power as [failures spread through the grid](https://doi.org/10.1016/j.oneear.2024.03.010).
6. **Annual risk and scaling.** We weight each storm by its annual rate divided by its sampling probability. We fit [Poisson regressions](https://personal.lse.ac.uk/tenreyro/jensen08k.pdf) to compare how annual asset losses and service disruptions scale with settlement size, including settlements with zero risk.

## Results

### Extreme rainfall extends commuting disruption inland

We compare wind and rainfall in **947 settlements representing 10.3% of the 2025 population** in the study area. Rainfall accounts for **91% of commuting disruption** in this group. Settlements more than 100 km inland account for **51%** of rainfall-related disruption, compared with **11%** for wind.

![Wind and rainfall impacts on commuting in the same Asian settlements. Rainfall disrupts journeys to work across a wider inland area, particularly in South Asia.](assets/wind-rainfall.png)

The maps show the same set of Asian settlements with estimates for both hazards. Darker dots indicate more affected commuters per year on a shared logarithmic scale.

<details>
<summary>Annual asset losses and service disruption across the study area</summary>

Combining wind estimates across the study area with rainfall estimates for the subset above gives **US$0.46 billion** in expected annual asset losses. Rainfall accounts for **84% of road asset loss** in this total. We estimate **5.0 million person-events** of commuting disruption and **72 million person-events** of electricity service disruption per year.

A person affected by two storms counts twice. These totals also count both impacts when wind and rainfall disrupt the same service for the same person in one storm. With paired route data, the [commuting model](tclifeline/impact/commuting.py) can count each affected route once per storm.

</details>

### The geography of service disruption differs from that of asset loss

For both wind and rainfall, high-income economies account for a smaller share of affected commuters than of road asset losses. For wind, their share of people without power is also smaller than their share of power line losses.

![Shares of annual risk by income group. High-income economies account for a larger share of asset losses than of service disruption in each comparison.](assets/income.png)

For cyclone winds, **Japan ranks second** in annual asset losses to both roads and power lines. **The Philippines ranks second** in the number of commuters affected and the number of people without power.

<details>
<summary>Wind risk by settlement and country</summary>

The maps show expected annual wind impacts in the ERA5 baseline. Each dot marks a settlement, with gray indicating zero estimated risk. Bars show totals by latitude.

**Road transport** · [Full-size map](assets/road-risk.png?raw=true)

![Annual road asset loss and commuters affected by cyclone winds, with regional views and totals by latitude.](assets/road-risk.png)

**Electricity infrastructure** · [Full-size map](assets/electricity-risk.png?raw=true)

![Annual power line asset loss and people without power due to cyclone winds, with regional views and totals by latitude.](assets/electricity-risk.png)

The curves rank settlements separately for each outcome. The bars show the five largest annual totals by country or territory with 95% intervals.

![China has the largest estimates for all four wind impacts. Japan follows for asset losses and the Philippines for service disruption.](assets/concentration.png)

</details>

### Larger settlements face more commuting disruption per resident

For a settlement with twice the population, the model predicts **less than twice the road asset loss but more than twice as many affected commuters** from cyclone winds. Power line asset loss and the number of people without power both scale approximately in proportion to population.

![Annual wind risk against population. The fitted curve is shallower than the proportional reference for road asset loss and steeper for commuters affected. Both electricity estimates are close to proportional.](assets/population.png)

Open circles show positive annual risk. Group means (colored dots) and fitted lines (solid) include zero values. The dashed line marks proportional scaling (β = 1). Each panel reports β and its 95% confidence interval.

### Asset loss scales more steeply than service disruption for electricity

Across [**eight measures of settlement size**](docs/DATA.md#settlement-attributes), from population to building volume and road length, the estimated scaling exponents for wind-related commuting disruption (**1.02–1.31**) consistently exceed those for road asset loss (**0.53–0.91**). For electricity, the estimated exponent for power line asset loss exceeds that for people without power in every comparison.

![Scaling exponents for four wind impacts across eight measures of settlement size, with estimates for infrastructure length, built form and risk per unit as functions of population.](assets/scaling.png)

For roads, the 95% confidence interval for the [difference between the two exponents](docs/METHODS.md#settlement-scaling) excludes zero for every measure. For electricity, population is the only measure for which the interval includes zero.

### Projected wind risk rises while scaling patterns change little

Under SSP5-8.5, MPI-ESM1-2-LR projects higher wind-related asset losses and service disruption in East and Southeast Asia and lower impacts in the Americas. Across the study area, **commuting disruption** shows the largest relative increase. The expected annual number of affected commuters in 2081–2100 is **1.72 times** the estimate for 1995–2014, holding population and infrastructure constant.

The ratios compare the two periods within the same climate model. The ERA5 column shows the baseline estimates from reanalysis.

| Wind impact | ERA5 annual estimate | MPI late-century / historical (95% interval) |
|---|---:|---:|
| Road asset loss | US$24.93 million | 1.23 (0.81–1.89) |
| Power line asset loss | US$307.60 million | 1.44 (1.03–2.02) |
| Commuters affected | 3.61 million person-events | 1.72 (1.25–2.36) |
| People without power | 72.24 million person-events | 1.46 (1.15–1.84) |

The interval for road asset loss includes no change. Across the four outcomes and eight measures of settlement size, the largest absolute change in a scaling exponent is 0.054. Of the 32 individual 95% intervals for these changes, only three exclude zero, all for people without power.

**Implications for adaptation.** Assessments that consider only wind can miss inland routes exposed to extreme rainfall. Ranking roads by expected asset loss can also overlook routes that many commuters depend on. For electricity, tracing failures through the grid helps identify which disruptions would leave the most people without power.

## Getting started

Use Python 3.10 or later. The numerical methods and examples require NumPy. The test extra adds pytest.

```bash
git clone https://github.com/ZengjunGuo/TC-Lifeline-Risk.git
cd TC-Lifeline-Risk
python3 -m pip install -e '.[test]'
python3 -m pytest -q
python3 examples/annual_outages.py
python3 examples/synthetic.py
```

The [electricity example](examples/annual_outages.py) reproduces the estimated annual number of people without power due to cyclone winds and its 95% interval. The [synthetic example](examples/synthetic.py) estimates annual road asset loss from sampled storms and fits its relationship with population. Both run offline after installation.

## Data

[Data preparation](docs/DATA.md) lists the input products, external models, licenses and units. The included [event totals](docs/DATA.md#included-event-totals) give the estimated number of people without power in each simulated wind event and the inputs needed to estimate annual risk. Raw inputs, settlement tables and event-by-settlement matrices are excluded.

## Availability and status

- **Coverage.** We model wind across 3,330 settlements. Rainfall estimates cover **947 settlements representing 10.3% of the 2025 population** in the study area, predominantly inland. We sum known responses for each indicator. The combined totals reflect this partial rainfall coverage.
- **Climate.** The baseline spans 1995–2014. The future comparison covers wind alone for MPI-ESM1-2-LR under SSP5-8.5 in 2081–2100, relative to that model’s historical period.
- **Known biases.** Modeled cyclone rainfall exceeds gauge estimates, and simulated storms pass inland settlements too often. The hydraulic model omits small streams, which can reduce drainage and overestimate water depths, as discussed by [Eilander et al. (2023)](https://doi.org/10.5194/nhess-23-823-2023). Water can also collect in low cells surrounded by higher terrain on all four faces.
- **Software.** The repository provides the scientific calculations and interfaces. Global job scheduling, storage and external model installations are separate. [Validation](docs/VALIDATION.md) distinguishes numerical comparisons from interface checks.
- **Publication.** Results are preliminary. The manuscript is in preparation.

## Citation

We will add the official citation here when the paper is published.

## Acknowledgments

We thank the [model and data authors](docs/DATA.md), the Copernicus Climate Change Service, the CMIP6 modeling community and [OpenStreetMap contributors](https://www.openstreetmap.org/copyright). Map outlines come from [Natural Earth](https://www.naturalearthdata.com/).

## License

The original code is available under the [MIT License](LICENSE). External models and input products retain their respective licenses.
