"""Estimate wind-related road asset loss and its scaling across six synthetic settlements."""

import numpy as np

from tclifeline import events, risk, scaling
from tclifeline.hazard.wind import Wind, gust_peaks
from tclifeline.impact.roads import wind_cleanup

population = np.array([5000, 9000, 14000, 28000, 42000, 80000])
road_km = np.array([7, 9, 17, 21, 29, 45])
trees_km2 = np.array([3200, 6300, 4700, 5100, 3900, 5400])
exposure = np.array([0.73, 0.94, 1.05, 0.89, 1.15, 1.00])
factors = np.ones((2, len(population), 8))

peak_ms = np.array([26, 28, 30, 32, 35, 37, 41, 43, 46, 48, 51, 55])
labels = [events.stratum(6, speed, 130, 15, 135, 18) for speed in peak_ms]
selected, pi = events.draw(labels, size=8)
rates = risk.annual_weights(np.full(selected.size, 0.01), pi)

losses = []
for storm in selected:
    speed = np.outer([0.7, 1.0, 0.8], exposure * peak_ms[storm])
    wind = Wind(speed, -speed, np.zeros_like(speed), np.ones_like(speed, bool))
    gust = gust_peaks(wind, factors).peak_ms[0]
    cost = [wind_cleanup([g], [km], [trees], ["secondary"])["cost_usd"][1]
            for g, km, trees in zip(gust, road_km, trees_km2)]
    losses.append(cost)

annual = risk.annual_risk(np.asarray(losses).T, rates)
fit = scaling.ppml(annual, population)
print("Population    Annual road asset loss (2025 USD)")
for size, loss in zip(population, annual):
    print(f"{size:10,d}    {loss:,.2f}")
print(f"Scaling exponent {fit.beta:.3f}   Robust standard error {fit.se:.3f}")
