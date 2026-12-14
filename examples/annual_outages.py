"""Estimate the number of people without power due to cyclone winds in the ERA5 baseline."""

from pathlib import Path

import numpy as np

from tclifeline import risk

with np.load(Path(__file__).with_name("wind_outages.npz")) as data:
    rate = risk.annual_weights(data["parent_rate"], data["inclusion"])
    people = data["people"]
    year = data["year"]

annual = risk.annual_risk(people, rate)
by_year = np.array([(rate * people)[year == y].sum() for y in range(1995, 2015)])
estimate = risk.interval(annual, risk.yearly_replicates(by_year))

print(f"People without power (person-events per year)  {estimate.value:,.2f}")
print(f"Climate-year standard error                    {estimate.se:,.2f}")
print(f"95% interval                                   {estimate.lower:,.2f} to {estimate.upper:,.2f}")
