# mars-density-estimation

[![CI](https://github.com/OrbitAR7/mars-density-estimation/actions/workflows/CI.yml/badge.svg)](https://github.com/OrbitAR7/mars-density-estimation/actions/workflows/CI.yml)

How well can a spacecraft estimate the Martian atmosphere's density from its own measurements, how far ahead is that estimate useful, and what does it buy when it feeds back into control? Three small Monte Carlo studies: atmospheric entry, a single aerobraking drag pass, and corridor control over an aerobraking campaign.

All three are built on two of my Julia packages:
- [EstimationToolkit.jl](https://github.com/OrbitAR7/EstimationToolkit.jl): the EKF and UKF filters and the NEES/NIS consistency statistics.
- [orbital-mechanics-jl](https://github.com/OrbitAR7/orbital-mechanics-jl): adaptive Dormand-Prince integration with event detection for the truth trajectories.

| Study | Question | Result |
|---|---|---|
| [`entry/`](entry/) | During an MSL-class Mars entry, can a filter that estimates a density scale factor stay statistically consistent when the density error changes with altitude? | Not with process noise that is constant in time. Descent rate drops from 1.3 km/s to 0.14 km/s, so the filter's normalized error swings 36× across the descent. Scaling the process noise by altitude descended cuts the swing to 5×, at equal or better accuracy. |
| [`aerobraking/`](aerobraking/) | During an Odyssey-class aerobraking pass, how early can an accelerometer-fed filter predict the periapsis heat rate? | With only a bias and a scale-height error in the density, a filter that also estimates the vertical density slope reaches 10% error 105 s before periapsis, against 64 s for a scalar filter. With 15% along-track density waves, the lead drops to 5–9 s at a 100 km wave scale, within 2 to 3 points of the Bayes-optimal predictor, and accelerometer noise barely matters. |
| [`campaign/`](campaign/) | Over a 120-pass aerobraking campaign, how much does feeding in-flight density estimates to the periapsis corridor controller reduce heat-rate corridor violations and maneuver ΔV, and how does that depend on the orbit-to-orbit correlation of density? | It depends on the correlation ρ. A pass-to-pass Kalman filter closes 27% of the open-loop-to-oracle gap in upper-bound exceedances at ρ = 0 and 77% at ρ = 0.95. Persistence of the last pass is worse than the open-loop model at ρ = 0 (33.3% of passes above the bound against 30.4%) and spends 25 m/s doing it. Feeding forward the pass-average density instead of the periapsis value cuts exceedances by 0.7–1.9 more points, because the local wave does not persist. |

![entry](entry/figures/density_ratio_consistency.png)

![aerobraking](aerobraking/figures/periapsis_prediction.png)

![campaign](campaign/figures/corridor_control.png)

## Running

Julia 1.11 or later.

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. entry/test/runtests.jl
julia --project=. entry/run.jl          # about 35 s; rewrites entry/figures and entry/results
julia --project=. aerobraking/test/runtests.jl
julia --project=. aerobraking/run.jl    # about 90 s; rewrites aerobraking/figures and aerobraking/results
julia --project=. campaign/test/runtests.jl
julia -t auto --project=. campaign/run.jl   # about 16 min on 6 threads; rewrites campaign/figures and campaign/results
```

Every number in the READMEs comes from `results/summary.md` in each study. Those files include every configuration, the parameter sources and the tables left out here.

## Layout

```
entry/         planar Mars entry, density-ratio filter consistency
aerobraking/   single drag pass, periapsis heat-rate prediction
campaign/      120-pass campaign, closed-loop heat-rate corridor control (uses aerobraking/src)
  src/         model, truth generation, filters, Monte Carlo driver
  run.jl       reproduces the figure and results/summary.md
  test/        physics and filter checks
```

## Limits

All three studies use simplified planar dynamics and synthetic density errors, not Mars-GRAM or flight data. The density-error statistics are illustrative assumptions, so the curves show how the answer depends on them rather than predicting a particular mission. The details are in each study's README.
