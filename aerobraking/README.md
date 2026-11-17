# Predicting the peak heat rate of a Mars aerobraking pass

During a drag pass, solar-panel heating peaks near periapsis. Guidance that holds a heat-rate limit needs to know the density there. Aerobraking simulations often assume that knowledge is good to about 1%. This study asks what an onboard accelerometer can actually supply, and how far ahead:

- How well can a filter fed by the drag acceleration predict the periapsis heat rate from the inbound leg, as a function of lead time?
- Which limits it: sensor noise, error in the density scale height, or small-scale density waves along the track?

## Setup

| | |
|---|---|
| Vehicle | Odyssey-class: 461 kg, 11.03 m², C_D 2.2, panels fixed |
| Orbit | apoapsis radius 28,524 km; periapsis 111.36 km, where the nominal pass peaks at 0.15 W/cm², 1.5× a 0.1 W/cm² limit; atmosphere interface 160 km |
| Atmosphere | exponential, ρ = 8.749e-7 kg/m³ at 90 km, scale height 6.31 km |
| Heat rate | free-molecular approximation, 0.5 ρV³ |
| Truth density | nominal × k, where log k = orbit bias (σ 0.2) + scale-height error (σ 10%) + waves along track (σ 15%, correlation length 50, 100 or 300 km) |
| Wave spectrum | first-order Gauss-Markov and the smoother Matérn-3/2, both reported |
| Accelerometer | drag magnitude at 1 Hz, noise 1e-5 to 1e-3 m/s² |
| Filters | EKF with a scalar state, log k; and a two-state version, the log density ratio at periapsis altitude plus its vertical slope |
| Process noise | tuned once on separate seeds |
| Reference curves | the nominal model; persistence, i.e. last pass's bias, assuming 0.7 pass-to-pass correlation; the Bayes-optimal predictor given the truth's wave statistics |
| Monte Carlo | 300 runs per configuration |

## Result

![figure](figures/periapsis_prediction.png)

Accelerometer noise 1e-4 m/s², error measured against the heat rate at periapsis:

| Truth | Filter | Lead time to 10% RMS error | RMS error 60 s before periapsis |
|---|---|---|---|
| no waves | scalar | 64 s | 8.4% |
| no waves | two-state | 105 s | 1.0% |
| waves, L = 100 km, first-order / Matérn-3/2 | two-state | 5 s / 9 s | 20.7% / 24.6% |
| waves, L = 300 km, first-order / Matérn-3/2 | two-state | 13 s / 23 s | 16.6% / 18.3% |
| waves, L = 100 km, Bayes-optimal predictor | | | 18.7% |
| waves, L = 100 km, nominal model / persistence | | | 23.0% / 21.7% |

- **Without waves,** estimating the vertical slope pays off. The two-state filter reaches 10% about 40 s earlier than the scalar one. Lead time depends on sensor noise: 130 s at 1e-5 m/s² and 68 s at 1e-3 m/s².
- **With waves,** the lead time collapses to a few seconds before periapsis. The filters stay within 2 to 3 points of the Bayes-optimal predictor, so a better filter would gain little. Accelerometer noise between 1e-5 and 3e-4 m/s² does not change the lead time.
- **The heat-rate maximum moves.** With waves it can fall off periapsis, in about half the runs after it. On average it exceeds the periapsis value by 18% (first-order) or 11% (Matérn-3/2) at L = 100 km. Much of that excess comes from how rough the wave process is assumed to be.
- **Accelerometer bias:** an unmodelled 1e-5 m/s² bias has a negligible effect.

## Limits

- **Assumed density statistics.** The wave amplitude and scales, bias and scale-height spreads, and noise range are illustrative, not fitted to flight data. The wave results depend on the spectrum, which is why both spectra are reported.
- **No thermal model or controller.** In practice the binding constraint is panel temperature, and thermal lag smooths spikes lasting a few seconds. Instantaneous heat rate is a proxy here.
- **One unexplained case.** With the no-wave-tuned process noise at 1e-5 m/s², the two-state filter's RMS error stays at 5.8% from 60 s to 30 s before periapsis, while the neighbouring noise levels fall to 0.1–0.3%. A few runs probably settle on a wrong slope. Not investigated.
- **Perfect navigation and C_D·A.** A drag-coefficient error looks exactly like a density error to the accelerometer.
- **No prior from the previous pass.** The filter prior is N(0, 0.3²) in log k and does not use the previous pass's estimate.
- **No real atmosphere.** No comparison with Mars-GRAM or flight data.

## Run

From the repository root:

```bash
julia --project=. aerobraking/test/runtests.jl   # 13 tests
julia --project=. aerobraking/run.jl
```

This study uses `process_noise_cov(model, x, dt)` and `monte_carlo_consistency` from EstimationToolkit.jl.
