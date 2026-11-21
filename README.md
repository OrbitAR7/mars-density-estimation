# mars-density-estimation

[![CI](https://github.com/OrbitAR7/mars-density-estimation/actions/workflows/CI.yml/badge.svg)](https://github.com/OrbitAR7/mars-density-estimation/actions/workflows/CI.yml)

How well can a spacecraft estimate the Martian atmosphere's density from its own measurements, and how far ahead is that estimate useful? Two small Monte Carlo studies, one for atmospheric entry and one for an aerobraking drag pass.

Both are built on two of my Julia packages:
- [EstimationToolkit.jl](https://github.com/OrbitAR7/EstimationToolkit.jl): the EKF and UKF filters and the NEES/NIS consistency statistics.
- [orbital-mechanics-jl](https://github.com/OrbitAR7/orbital-mechanics-jl): adaptive Dormand-Prince integration with event detection for the truth trajectories.

| Study | Question | Result |
|---|---|---|
| [`entry/`](entry/) | During an MSL-class Mars entry, can a filter that estimates a density scale factor stay statistically consistent when the density error changes with altitude? | Not with process noise that is constant in time. Descent rate drops from 1.3 km/s to 0.14 km/s, so the filter's normalized error swings 36× across the descent. Scaling the process noise by altitude descended cuts the swing to 5×, at equal or better accuracy. |
| [`aerobraking/`](aerobraking/) | During an Odyssey-class aerobraking pass, how early can an accelerometer-fed filter predict the periapsis heat rate? | With only a bias and a scale-height error in the density, a filter that also estimates the vertical density slope reaches 10% error 105 s before periapsis, against 64 s for a scalar filter. With 15% along-track density waves, the lead drops to 5–9 s at a 100 km wave scale, within 2 to 3 points of the Bayes-optimal predictor, and accelerometer noise barely matters. |

![entry](entry/figures/density_ratio_consistency.png)

![aerobraking](aerobraking/figures/periapsis_prediction.png)

## Running

Julia 1.11 or later.

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. entry/test/runtests.jl
julia --project=. entry/run.jl          # about 35 s; rewrites entry/figures and entry/results
julia --project=. aerobraking/test/runtests.jl
julia --project=. aerobraking/run.jl    # about 90 s; rewrites aerobraking/figures and aerobraking/results
```

Every number in the READMEs comes from `results/summary.md` in each study. Those files include every configuration, the parameter sources and the tables left out here.

## Layout

```
entry/         planar Mars entry, density-ratio filter consistency
aerobraking/   single drag pass, periapsis heat-rate prediction
  src/         model, truth generation, filters, Monte Carlo driver
  run.jl       reproduces the figure and results/summary.md
  test/        physics and filter checks
```

## Limits

Both studies use simplified planar dynamics and synthetic density errors, not Mars-GRAM or flight data. The density-error statistics are illustrative assumptions, so the curves show how the answer depends on them rather than predicting a particular mission. The details are in each study's README.
