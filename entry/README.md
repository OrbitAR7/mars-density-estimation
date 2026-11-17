# Density-ratio filter consistency during Mars entry

Entry guidance can adapt to the atmosphere by estimating a density scale factor `k = ρ_true / ρ_nominal` along with the vehicle state. The usual model for `k` is a random walk in time. This study asks whether such a filter stays statistically consistent when the density error is a function of altitude, and how its process noise should be set.

## Setup

| | |
|---|---|
| Vehicle | MSL-class: 2800 kg, 2.25 m base radius; C_D 1.45, L/D 0.24 |
| Entry | 125 km, 5.85 km/s, flight-path angle −15.5°; constant bank fitted to 632 km downrange at 10 km |
| Dynamics | planar, inverse-square gravity, non-rotating Mars, exponential nominal density |
| Measurements | position and velocity at 1 Hz, σ = 100 m and 0.2 m/s, from 60 km down to 10 km |
| Filter | EKF and UKF on `[x, y, vx, vy, k]` |
| Truth density error | bias (σ 0.10) plus a Gauss-Markov term in altitude with an 8 km correlation length, growing from σ 0.10 at 10 km to 0.30 at 60 km |
| Monte Carlo | 200 runs per configuration, seeded; the same truth runs for every filter |

Three process-noise models for `k` are compared:

- **time:** `Q = q·dt`
- **altitude:** `Q = q_h·|ḣ|·dt`, scaled by the estimated descent rate
- **matched:** built from the truth's own statistics, as a reference

## Result

![figure](figures/density_ratio_consistency.png)

EKF, altitude-varying truth. NEES of `k` is the mean over runs in each altitude band; a consistent filter gives 1.

| Process noise | NEES 60–40 km | 40–20 km | 20–10 km | RMS error of k, 60–40 / 40–20 / 20–10 km |
|---|---|---|---|---|
| time, q = 1e-4 /s | 54 | 17.5 | 0.70 | 0.136 / 0.047 / 0.012 |
| time, q = 1e-3 /s (lowest overall RMS) | 5.7 | 1.57 | 0.16 | 0.115 / 0.040 / 0.015 |
| altitude, q_h = 1e-6 /m | 4.6 | 1.72 | 0.71 | 0.113 / 0.040 / 0.012 |
| altitude, q_h = 3e-6 /m | 1.57 | 0.57 | 0.32 | 0.107 / 0.040 / 0.012 |
| matched | 0.32 | 0.21 | 0.30 | 0.103 / 0.039 / 0.012 |

- **No constant-in-time q is consistent over the whole descent.** The density error depends on altitude, and the descent rate falls from 1292 m/s at 60 km to 137 m/s at 10 km. A random walk in time therefore sees `k` change about nine times faster at the top than at the bottom.
- **Indexing the random walk by altitude** cuts the swing in NEES from 36× to 5×, with equal or lower RMS error in every band.
- **The EKF and UKF agree** to the third or fourth significant digit.
- **With a pure bias error,** the plain filter is consistent: NEES 0.94 / 0.97 / 0.83 at q = 0.

`results/summary.md` also has open-loop predictions of the 10 km downrange point, using `k = 1`, a frozen estimate of `k`, and a correlation-aware predictor. Freezing `k` helps only from about 20 km down. That outcome follows largely from the chosen 8 km correlation length.

## Limits

- **Synthetic density error.** The truth model is defined in altitude, which favours the altitude-indexed process noise by construction. The general point stands (the error is spatial, and descent rate changes ninefold); the exact numbers depend on the chosen statistics.
- **No guidance in the loop.** Bank angle is constant, and there are no winds and no bank-angle state.
- **Unexplained conservatism.** The matched model's NEES of 0.2–0.3 is below 1 for reasons not isolated. Likely causes are that a random walk's variance grows without bound while the truth is stationary, and that the truth is interpolated on a 500 m grid.
- **Trajectory shape.** Constant bank with an altitude trigger puts 77% of the filter steps below 20 km.

## Run

From the repository root:

```bash
julia --project=. entry/test/runtests.jl   # 15 tests
julia --project=. entry/run.jl
```
