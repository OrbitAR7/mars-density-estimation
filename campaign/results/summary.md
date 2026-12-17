# Results summary: closed-loop corridor control over a Mars aerobraking campaign

Everything below is produced by `run.jl` (evaluation seeds 1-300, one campaign each; calibration seeds 50001-50200). Every controller and every value of rho sees the same random numbers, so the comparisons are paired. Fractions are per pass, averaged over campaigns. Brackets are bootstrap 95% confidence intervals over campaigns (4000 resamples).

Campaign: 120 drag passes from apoapsis radius 28524 km (period 17.1 h). The apoapsis falls to about 15145 km in about 57 days (oracle, rho = 0.8). Initial periapsis altitude 112.84 km for every controller with a 50% target (nominal model plus the calibrated peak offset at 0.14 W/cm^2).

Corridor: peak freestream heat rate 0.5 rho V^3 between 0.11 and 0.17 W/cm^2; flight-allowable proxy 1.8 x 0.17 = 0.306 W/cm^2. A maneuver is commanded at an apoapsis when the predicted peak of the next pass is outside the corridor (dead band); it puts the predicted peak at the target. Executed dV has a 2% (1-sigma) error.

## 0. Limitations (read first)

- The density statistics (campaign bias sd 0.3, orbit-to-orbit sd 0.2-0.4, the correlation sweep, waves sd 0.15 at L = 100 km) are assumptions chosen to bracket published mission numbers (section 9), not a fitted Mars model. The orbit-to-orbit variation is a stationary AR(1) process in the pass index; real variability changes with season, latitude and local time (Odyssey saw much smaller variability inside the polar vortex).
- Planar two-body motion between passes: no J2 periapsis drift, no latitude or local-time trends, no walk-in, endgame or walkout, no local-solar-time target. Odyssey's operations corridor exploited a predictable periapsis drift; that is absent here.
- Instantaneous heat rate is the corridor variable; there is no thermal model. Panel temperature, the real constraint, smooths spikes of a few seconds.
- Navigation, Cd*A and the apoapsis radius are known exactly to the controller. Only the maneuver execution error (2%) and, for the ground-style baseline, the tracking error of the drag dV (7%) are modelled.
- Along-track waves are independent from pass to pass. Real longitudinal waves are partly persistent; Odyssey operations found wave models of limited predictive value.
- The pass-to-pass filter knows the true sigma_mu and sigma_b, and (except the fixed-rho variant) the true rho. Section 4 shows what a wrong rho costs.
- The ground-style baseline is a simplified model of daily operations (one decision per 24 h period, persistence of the last tracked pass). It is not a reconstruction of how any mission team decided.

## 1. Calibration (1000 single passes, seeds 50001-50200, periapsis 104-118 km, apoapsis 14,000-28,524 km)

| quantity | mean | sd |
|---|---|---|
| log(peak heat rate) - log(nominal-model periapsis value at the true m) | 0.1655 | 0.1251 |
| periapsis estimate (two-state EKF, c at periapsis) - m | 0.0030 | 0.1517 |
| pass-average estimate (accelerometer-integrated drag dV / model) - m | 0.0104 | 0.0895 |
| ground-style estimate (tracking drag dV / model, 7% noise) - m | 0.0131 | 0.1156 |

m = mu + b_n is the pass's log density ratio without waves and scale-height error. Every controller adds the mean peak offset (0.166, a factor of 1.18) to its prediction; its sd (0.125) is in-pass variability that no pass-to-pass predictor can know. The pass-to-pass filter subtracts the mean of its summary and uses the variance as its measurement noise.

Wave contribution: the waves alone have sd 0.15 at a point. The periapsis estimate carries the local wave value (sd 0.152 in total); the drag-weighted average over the pass removes most of it (sd 0.089).

## 2. Expected vs obtained (sigma_b = 0.3, passes 61-120)

Expected one-step prediction error of log peak heat rate, from the model before the runs: open loop sqrt(sigma_mu^2 + sigma_b^2 + s^2); oracle s; persistence sqrt(2(1-rho) sigma_b^2 + R + s^2); pass-to-pass filter sqrt(P + s^2) with P the steady-state one-step variance of a scalar AR(1) Kalman filter (mu treated as known); running mean: the exact error variance of predicting b_n by the mean of the earlier passes' summaries, plus s^2. s = calibrated in-pass sd, R = calibrated summary variance. 'filter's own' is the filter's predicted variance plus s^2, averaged over the same passes. 'exceedance at target' is the upper-bound exceedance if every pass were flown at the 50% target with that error; the dead band lets passes sit anywhere in the corridor, so the obtained rate is expected to be higher.

| controller | rho | expected RMS | obtained RMS | filter's own | exceedance at target (from expected RMS) | obtained exceedance, same passes |
|---|---|---|---|---|---|---|
| open loop (nominal model) | 0.00 | 0.442 | 0.425 | 0.442 | 33.0% | 28.9% |
| open loop (nominal model) | 0.50 | 0.442 | 0.424 | 0.442 | 33.0% | 28.8% |
| open loop (nominal model) | 0.80 | 0.442 | 0.422 | 0.442 | 33.0% | 29.0% |
| open loop (nominal model) | 0.95 | 0.442 | 0.416 | 0.442 | 33.0% | 29.1% |
| ground-style: tracking dV, persistence, daily maneuvers | 0.00 | 0.457 | 0.458 | - | 33.6% | 32.7% |
| ground-style: tracking dV, persistence, daily maneuvers | 0.50 | 0.345 | 0.344 | - | 28.7% | 29.6% |
| ground-style: tracking dV, persistence, daily maneuvers | 0.80 | 0.255 | 0.252 | - | 22.3% | 24.6% |
| ground-style: tracking dV, persistence, daily maneuvers | 0.95 | 0.195 | 0.191 | - | 16.0% | 17.1% |
| onboard persistence (periapsis estimate) | 0.00 | 0.468 | 0.471 | - | 33.9% | 33.5% |
| onboard persistence (periapsis estimate) | 0.50 | 0.359 | 0.359 | - | 29.4% | 28.7% |
| onboard persistence (periapsis estimate) | 0.80 | 0.273 | 0.272 | - | 23.9% | 23.4% |
| onboard persistence (periapsis estimate) | 0.95 | 0.218 | 0.216 | - | 18.7% | 17.5% |
| running mean (filter assumes rho = 0) | 0.00 | 0.327 | 0.326 | 0.327 | 27.6% | 23.0% |
| running mean (filter assumes rho = 0) | 0.50 | 0.327 | 0.324 | 0.327 | 27.6% | 23.7% |
| running mean (filter assumes rho = 0) | 0.80 | 0.326 | 0.321 | 0.327 | 27.6% | 24.8% |
| running mean (filter assumes rho = 0) | 0.95 | 0.313 | 0.309 | 0.327 | 26.8% | 26.9% |
| pass-to-pass filter, periapsis estimate | 0.00 | 0.325 | 0.327 | 0.327 | 27.5% | 23.8% |
| pass-to-pass filter, periapsis estimate | 0.50 | 0.296 | 0.297 | 0.298 | 25.6% | 25.4% |
| pass-to-pass filter, periapsis estimate | 0.80 | 0.240 | 0.240 | 0.241 | 20.9% | 21.2% |
| pass-to-pass filter, periapsis estimate | 0.95 | 0.183 | 0.181 | 0.184 | 14.4% | 15.9% |
| pass-to-pass filter, pass-average estimate | 0.00 | 0.325 | 0.326 | 0.327 | 27.5% | 23.0% |
| pass-to-pass filter, pass-average estimate | 0.50 | 0.291 | 0.292 | 0.293 | 25.3% | 24.6% |
| pass-to-pass filter, pass-average estimate | 0.80 | 0.229 | 0.228 | 0.230 | 19.8% | 20.0% |
| pass-to-pass filter, pass-average estimate | 0.95 | 0.170 | 0.168 | 0.170 | 12.7% | 13.9% |
| oracle (knows mu + b of the next pass) | 0.00 | 0.125 | 0.124 | 0.125 | 6.0% | 8.1% |
| oracle (knows mu + b of the next pass) | 0.50 | 0.125 | 0.123 | 0.125 | 6.0% | 8.3% |
| oracle (knows mu + b of the next pass) | 0.80 | 0.125 | 0.123 | 0.125 | 6.0% | 9.4% |
| oracle (knows mu + b of the next pass) | 0.95 | 0.125 | 0.123 | 0.125 | 6.0% | 9.0% |

RMS values are in log units (0.10 is about 10%), pooled over all campaigns. For the filters the expected value treats mu as known, so the obtained value can be slightly higher.

Open loop is the one row where 300 campaigns are a small sample: its error is dominated by mu, which is drawn once per campaign. The 300 evaluation draws have mean mu^2 = 0.82 sigma_mu^2 (expected 1). With the sample's own mu and late-campaign b, the expected value becomes:

| rho | expected (population) | expected (this sample of mu and b) | obtained |
|---|---|---|---|
| 0.00 | 0.442 | 0.424 | 0.425 |
| 0.50 | 0.442 | 0.422 | 0.424 |
| 0.80 | 0.442 | 0.419 | 0.422 |
| 0.95 | 0.442 | 0.414 | 0.416 |

## 3. Main results (sigma_b = 0.3, target 50%, 300 campaigns per row)

### rho = 0.0

| controller | above upper bound | below lower bound | above flight-allowable proxy (passes, all campaigns) | maneuvers | maneuver dV [m/s] | apoapsis reduction [km] | duration [days] | max peak [W/cm^2], mean over campaigns | prediction RMS, passes 61-120 |
|---|---|---|---|---|---|---|---|---|---|
| open loop (nominal model) | 30.4% [27.8%, 33.1%] | 29.8% | 1099 | 0.0 | 0.00 | 13791 | 55.3 | 0.332 | 0.425 |
| ground-style: tracking dV, persistence, daily maneuvers | 32.8% [32.4%, 33.3%] | 30.3% | 1495 | 34.0 | 10.32 | 14221 | 54.6 | 0.445 | 0.458 |
| ground-style information, maneuvers every orbit | 32.8% [32.4%, 33.1%] | 30.9% | 1502 | 75.6 | 23.85 | 14213 | 54.7 | 0.457 | 0.459 |
| onboard persistence (periapsis estimate) | 33.3% [32.9%, 33.6%] | 31.1% | 1631 | 77.3 | 25.25 | 14258 | 54.6 | 0.474 | 0.471 |
| running mean (filter assumes rho = 0) | 24.4% [23.4%, 25.5%] | 28.1% | 317 | 0.9 | 0.12 | 13529 | 55.9 | 0.321 | 0.326 |
| pass-to-pass filter, periapsis estimate | 25.2% [24.2%, 26.2%] | 27.3% | 338 | 1.0 | 0.13 | 13594 | 55.8 | 0.324 | 0.327 |
| pass-to-pass filter, pass-average estimate | 24.4% [23.4%, 25.5%] | 28.1% | 317 | 0.9 | 0.12 | 13529 | 55.9 | 0.321 | 0.326 |
| pass-to-pass filter assuming rho = 0.8 | 29.6% [29.2%, 30.0%] | 28.2% | 732 | 52.3 | 12.11 | 13932 | 55.3 | 0.381 | 0.389 |
| pass-to-pass filter + 95% risk margin | 4.9% [4.7%, 5.2%] | 63.5% | 10 | 120.0 | 0.83 | 11058 | 61.9 | 0.231 | 0.326 |
| oracle (knows mu + b of the next pass) | 7.9% [7.6%, 8.2%] | 5.6% | 0 | 73.3 | 21.60 | 13414 | 56.5 | 0.204 | 0.124 |

### rho = 0.5

| controller | above upper bound | below lower bound | above flight-allowable proxy (passes, all campaigns) | maneuvers | maneuver dV [m/s] | apoapsis reduction [km] | duration [days] | max peak [W/cm^2], mean over campaigns | prediction RMS, passes 61-120 |
|---|---|---|---|---|---|---|---|---|---|
| open loop (nominal model) | 30.4% [27.7%, 33.1%] | 29.5% | 1100 | 0.0 | 0.00 | 13799 | 55.3 | 0.330 | 0.424 |
| ground-style: tracking dV, persistence, daily maneuvers | 29.4% [29.0%, 29.9%] | 27.1% | 682 | 32.4 | 9.03 | 13938 | 55.3 | 0.372 | 0.344 |
| ground-style information, maneuvers every orbit | 27.9% [27.6%, 28.3%] | 25.4% | 377 | 63.3 | 16.48 | 13833 | 55.5 | 0.334 | 0.344 |
| onboard persistence (periapsis estimate) | 28.6% [28.2%, 28.9%] | 26.1% | 494 | 66.6 | 18.12 | 13878 | 55.4 | 0.352 | 0.359 |
| running mean (filter assumes rho = 0) | 25.1% [24.0%, 26.3%] | 27.8% | 354 | 1.1 | 0.15 | 13580 | 55.8 | 0.321 | 0.324 |
| pass-to-pass filter, periapsis estimate | 25.4% [24.9%, 25.9%] | 23.9% | 211 | 21.0 | 3.65 | 13706 | 55.8 | 0.313 | 0.297 |
| pass-to-pass filter, pass-average estimate | 24.7% [24.2%, 25.2%] | 23.8% | 179 | 23.1 | 4.09 | 13662 | 55.9 | 0.307 | 0.292 |
| pass-to-pass filter assuming rho = 0.8 | 25.2% [24.8%, 25.7%] | 23.8% | 202 | 39.7 | 8.10 | 13698 | 55.8 | 0.310 | 0.303 |
| pass-to-pass filter + 95% risk margin | 4.9% [4.6%, 5.1%] | 57.3% | 5 | 120.0 | 8.42 | 11416 | 61.0 | 0.222 | 0.292 |
| oracle (knows mu + b of the next pass) | 8.3% [8.0%, 8.5%] | 6.5% | 0 | 58.2 | 13.93 | 13398 | 56.5 | 0.206 | 0.123 |

### rho = 0.8

| controller | above upper bound | below lower bound | above flight-allowable proxy (passes, all campaigns) | maneuvers | maneuver dV [m/s] | apoapsis reduction [km] | duration [days] | max peak [W/cm^2], mean over campaigns | prediction RMS, passes 61-120 |
|---|---|---|---|---|---|---|---|---|---|
| open loop (nominal model) | 30.3% [27.6%, 33.1%] | 29.2% | 1188 | 0.0 | 0.00 | 13806 | 55.3 | 0.318 | 0.422 |
| ground-style: tracking dV, persistence, daily maneuvers | 23.9% [23.4%, 24.3%] | 21.6% | 158 | 26.6 | 6.34 | 13678 | 55.9 | 0.301 | 0.252 |
| ground-style information, maneuvers every orbit | 21.4% [21.1%, 21.8%] | 19.0% | 40 | 47.5 | 10.35 | 13596 | 56.0 | 0.271 | 0.252 |
| onboard persistence (periapsis estimate) | 23.0% [22.7%, 23.4%] | 20.6% | 83 | 53.9 | 12.62 | 13646 | 55.9 | 0.286 | 0.272 |
| running mean (filter assumes rho = 0) | 25.5% [24.2%, 26.8%] | 27.2% | 368 | 1.4 | 0.18 | 13619 | 55.8 | 0.311 | 0.321 |
| pass-to-pass filter, periapsis estimate | 21.2% [20.8%, 21.7%] | 19.2% | 47 | 23.8 | 4.28 | 13594 | 56.0 | 0.274 | 0.240 |
| pass-to-pass filter, pass-average estimate | 20.0% [19.5%, 20.4%] | 18.3% | 35 | 25.7 | 4.67 | 13548 | 56.1 | 0.268 | 0.228 |
| pass-to-pass filter assuming rho = 0.8 | 20.0% [19.5%, 20.4%] | 18.3% | 35 | 25.7 | 4.67 | 13548 | 56.1 | 0.268 | 0.228 |
| pass-to-pass filter + 95% risk margin | 4.6% [4.4%, 4.8%] | 41.9% | 0 | 102.4 | 8.31 | 12076 | 59.6 | 0.209 | 0.228 |
| oracle (knows mu + b of the next pass) | 8.9% [8.7%, 9.3%] | 7.8% | 0 | 36.4 | 7.08 | 13379 | 56.5 | 0.207 | 0.123 |

### rho = 0.95

| controller | above upper bound | below lower bound | above flight-allowable proxy (passes, all campaigns) | maneuvers | maneuver dV [m/s] | apoapsis reduction [km] | duration [days] | max peak [W/cm^2], mean over campaigns | prediction RMS, passes 61-120 |
|---|---|---|---|---|---|---|---|---|---|
| open loop (nominal model) | 30.6% [27.5%, 33.6%] | 28.1% | 1110 | 0.0 | 0.00 | 13788 | 55.4 | 0.288 | 0.416 |
| ground-style: tracking dV, persistence, daily maneuvers | 16.9% [16.4%, 17.4%] | 14.8% | 20 | 18.1 | 3.58 | 13502 | 56.3 | 0.249 | 0.191 |
| ground-style information, maneuvers every orbit | 15.0% [14.7%, 15.4%] | 13.3% | 9 | 31.8 | 6.04 | 13453 | 56.4 | 0.238 | 0.191 |
| onboard persistence (periapsis estimate) | 17.4% [17.0%, 17.7%] | 15.3% | 13 | 42.6 | 8.94 | 13509 | 56.2 | 0.252 | 0.216 |
| running mean (filter assumes rho = 0) | 25.9% [24.1%, 27.7%] | 24.7% | 326 | 1.4 | 0.18 | 13673 | 55.9 | 0.286 | 0.309 |
| pass-to-pass filter, periapsis estimate | 15.9% [15.5%, 16.4%] | 13.8% | 9 | 11.8 | 1.92 | 13486 | 56.3 | 0.243 | 0.181 |
| pass-to-pass filter, pass-average estimate | 14.0% [13.6%, 14.4%] | 12.7% | 9 | 12.0 | 1.95 | 13439 | 56.4 | 0.236 | 0.168 |
| pass-to-pass filter assuming rho = 0.8 | 14.1% [13.6%, 14.6%] | 13.1% | 9 | 12.1 | 1.98 | 13423 | 56.4 | 0.236 | 0.174 |
| pass-to-pass filter + 95% risk margin | 3.5% [3.3%, 3.7%] | 25.8% | 0 | 58.3 | 3.76 | 12512 | 58.6 | 0.196 | 0.168 |
| oracle (knows mu + b of the next pass) | 9.0% [8.6%, 9.3%] | 8.2% | 0 | 13.7 | 2.26 | 13362 | 56.6 | 0.207 | 0.123 |

## 4. Paired differences (sigma_b = 0.3, target 50%): above-upper-bound fraction, A minus B

| A | B | rho = 0.0 | rho = 0.5 | rho = 0.8 | rho = 0.95 |
|---|---|---|---|---|---|
| pass-to-pass filter, pass-average estimate | open loop (nominal model) | -6.0% [-8.4%, -3.6%] | -5.7% [-8.2%, -3.0%] | -10.4% [-13.0%, -7.8%] | -16.5% [-19.4%, -13.6%] |
| pass-to-pass filter, pass-average estimate | ground-style: tracking dV, persistence, daily maneuvers | -8.4% [-9.4%, -7.3%] | -4.7% [-5.3%, -4.2%] | -3.9% [-4.4%, -3.4%] | -2.9% [-3.4%, -2.4%] |
| pass-to-pass filter, pass-average estimate | onboard persistence (periapsis estimate) | -8.8% [-9.9%, -7.8%] | -3.9% [-4.4%, -3.3%] | -3.1% [-3.6%, -2.6%] | -3.3% [-3.8%, -2.8%] |
| pass-to-pass filter, pass-average estimate | pass-to-pass filter, periapsis estimate | -0.8% [-1.6%, 0.1%] | -0.7% [-1.1%, -0.3%] | -1.3% [-1.6%, -0.9%] | -1.9% [-2.3%, -1.5%] |
| pass-to-pass filter, pass-average estimate | running mean (filter assumes rho = 0) | 0.0% [0.0%, 0.0%] | -0.4% [-1.4%, 0.5%] | -5.5% [-6.7%, -4.3%] | -11.9% [-13.6%, -10.3%] |
| pass-to-pass filter assuming rho = 0.8 | pass-to-pass filter, pass-average estimate | 5.2% [4.2%, 6.1%] | 0.6% [0.2%, 0.9%] | 0.0% [0.0%, 0.0%] | 0.1% [-0.3%, 0.4%] |
| ground-style information, maneuvers every orbit | ground-style: tracking dV, persistence, daily maneuvers | -0.1% [-0.5%, 0.4%] | -1.5% [-1.9%, -1.1%] | -2.5% [-2.9%, -2.0%] | -1.9% [-2.4%, -1.4%] |
| oracle (knows mu + b of the next pass) | pass-to-pass filter, pass-average estimate | -16.6% [-17.7%, -15.5%] | -16.4% [-16.9%, -15.9%] | -11.0% [-11.5%, -10.6%] | -5.0% [-5.5%, -4.6%] |

Same, maneuver dV per campaign [m/s]:

| A | B | rho = 0.0 | rho = 0.5 | rho = 0.8 | rho = 0.95 |
|---|---|---|---|---|---|
| pass-to-pass filter, pass-average estimate | open loop (nominal model) | 0.12 [0.11, 0.13] | 4.09 [3.99, 4.20] | 4.67 [4.58, 4.75] | 1.95 [1.89, 2.01] |
| pass-to-pass filter, pass-average estimate | ground-style: tracking dV, persistence, daily maneuvers | -10.20 [-10.38, -10.02] | -4.94 [-5.09, -4.78] | -1.67 [-1.79, -1.55] | -1.63 [-1.72, -1.54] |
| pass-to-pass filter, pass-average estimate | onboard persistence (periapsis estimate) | -25.13 [-25.47, -24.79] | -14.03 [-14.23, -13.83] | -7.95 [-8.12, -7.79] | -6.99 [-7.16, -6.83] |
| pass-to-pass filter, pass-average estimate | pass-to-pass filter, periapsis estimate | -0.01 [-0.01, 0.00] | 0.44 [0.34, 0.53] | 0.39 [0.30, 0.48] | 0.03 [-0.03, 0.09] |
| pass-to-pass filter, pass-average estimate | running mean (filter assumes rho = 0) | 0.00 [0.00, 0.00] | 3.95 [3.85, 4.05] | 4.49 [4.40, 4.58] | 1.77 [1.72, 1.83] |
| pass-to-pass filter assuming rho = 0.8 | pass-to-pass filter, pass-average estimate | 11.98 [11.78, 12.20] | 4.01 [3.91, 4.11] | 0.00 [0.00, 0.00] | 0.03 [-0.02, 0.08] |
| ground-style information, maneuvers every orbit | ground-style: tracking dV, persistence, daily maneuvers | 13.54 [13.24, 13.84] | 7.45 [7.24, 7.66] | 4.01 [3.87, 4.16] | 2.46 [2.34, 2.57] |
| oracle (knows mu + b of the next pass) | pass-to-pass filter, pass-average estimate | 21.48 [21.20, 21.76] | 9.84 [9.69, 9.99] | 2.42 [2.32, 2.52] | 0.31 [0.25, 0.37] |

## 5. Gap closed: share of the open-loop-to-oracle gap in upper-bound exceedance closed by each controller (sigma_b = 0.3)

| controller | rho = 0.0 | rho = 0.5 | rho = 0.8 | rho = 0.95 |
|---|---|---|---|---|
| ground-style: tracking dV, persistence, daily maneuvers | -10.6% | 4.1% | 30.3% | 63.2% |
| ground-style information, maneuvers every orbit | -10.2% | 10.9% | 41.8% | 72.0% |
| onboard persistence (periapsis estimate) | -12.6% | 8.1% | 34.1% | 61.1% |
| running mean (filter assumes rho = 0) | 26.6% | 23.8% | 22.9% | 21.5% |
| pass-to-pass filter, periapsis estimate | 23.3% | 22.5% | 42.7% | 67.8% |
| pass-to-pass filter, pass-average estimate | 26.6% | 25.6% | 48.6% | 76.6% |
| pass-to-pass filter assuming rho = 0.8 | 3.7% | 23.1% | 48.6% | 76.2% |
| pass-to-pass filter + 95% risk margin | 113.1% | 115.4% | 120.3% | 125.2% |

A negative share means more exceedances than open loop. A share above 100% means fewer exceedances than the oracle at the same nominal target; the risk-margin controller buys that by flying lower in the corridor (section 7).

## 6. Sensitivity to the orbit-to-orbit sd sigma_b (target 50%): above upper bound / maneuver dV [m/s]

| controller | sigma_b | rho = 0.0 | rho = 0.5 | rho = 0.8 | rho = 0.95 |
|---|---|---|---|---|---|
| open loop (nominal model) | 0.2 | 27.1% / 0.00 | 27.1% / 0.00 | 26.9% / 0.00 | 27.1% / 0.00 |
| open loop (nominal model) | 0.3 | 30.4% / 0.00 | 30.4% / 0.00 | 30.3% / 0.00 | 30.6% / 0.00 |
| open loop (nominal model) | 0.4 | 33.5% / 0.00 | 33.2% / 0.00 | 33.2% / 0.00 | 33.8% / 0.00 |
| ground-style: tracking dV, persistence, daily maneuvers | 0.2 | 26.6% / 6.76 | 23.3% / 5.89 | 18.9% / 4.31 | 14.0% / 2.74 |
| ground-style: tracking dV, persistence, daily maneuvers | 0.3 | 32.8% / 10.32 | 29.4% / 9.03 | 23.9% / 6.34 | 16.9% / 3.58 |
| ground-style: tracking dV, persistence, daily maneuvers | 0.4 | 36.5% / 13.87 | 34.0% / 12.23 | 27.9% / 8.55 | 19.5% / 4.56 |
| onboard persistence (periapsis estimate) | 0.2 | 27.5% / 17.00 | 23.4% / 13.04 | 19.1% / 10.00 | 15.9% / 8.11 |
| onboard persistence (periapsis estimate) | 0.3 | 33.3% / 25.25 | 28.6% / 18.12 | 23.0% / 12.62 | 17.4% / 8.94 |
| onboard persistence (periapsis estimate) | 0.4 | 36.8% / 34.05 | 32.6% / 23.93 | 26.6% / 15.75 | 19.3% / 10.08 |
| pass-to-pass filter, periapsis estimate | 0.2 | 18.9% / 0.11 | 18.3% / 0.98 | 16.9% / 1.72 | 13.3% / 0.84 |
| pass-to-pass filter, periapsis estimate | 0.3 | 25.2% / 0.13 | 25.4% / 3.65 | 21.2% / 4.28 | 15.9% / 1.92 |
| pass-to-pass filter, periapsis estimate | 0.4 | 30.2% / 0.13 | 29.9% / 6.98 | 25.0% / 7.41 | 18.3% / 3.26 |
| pass-to-pass filter, pass-average estimate | 0.2 | 17.3% / 0.11 | 17.8% / 1.36 | 15.3% / 1.96 | 11.7% / 0.90 |
| pass-to-pass filter, pass-average estimate | 0.3 | 24.4% / 0.12 | 24.7% / 4.09 | 20.0% / 4.67 | 14.0% / 1.95 |
| pass-to-pass filter, pass-average estimate | 0.4 | 29.5% / 0.13 | 29.4% / 7.46 | 24.0% / 7.76 | 16.3% / 3.36 |
| pass-to-pass filter + 95% risk margin | 0.2 | 4.3% / 0.53 | 4.4% / 4.98 | 3.9% / 4.32 | 2.9% / 1.89 |
| pass-to-pass filter + 95% risk margin | 0.3 | 4.9% / 0.83 | 4.9% / 8.42 | 4.6% / 8.31 | 3.5% / 3.76 |
| pass-to-pass filter + 95% risk margin | 0.4 | 5.0% / 0.97 | 4.9% / 11.10 | 4.9% / 11.35 | 4.1% / 6.01 |
| oracle (knows mu + b of the next pass) | 0.2 | 8.4% / 12.25 | 8.9% / 7.25 | 9.1% / 3.39 | 8.5% / 1.06 |
| oracle (knows mu + b of the next pass) | 0.3 | 7.9% / 21.60 | 8.3% / 13.93 | 8.9% / 7.08 | 9.0% / 2.26 |
| oracle (knows mu + b of the next pass) | 0.4 | 7.4% / 30.49 | 7.9% / 20.33 | 8.7% / 11.04 | 8.9% / 3.80 |

## 7. Corridor target sweep (rho = 0.8, sigma_b = 0.3): the safety-progress trade

| controller | target | above upper bound | below lower bound | above flight-allowable proxy (passes) | maneuvers | maneuver dV [m/s] | apoapsis reduction [km] |
|---|---|---|---|---|---|---|---|
| open loop (nominal model) | 10% | 18.2% | 45.1% | 494 | 0.8 | 0.03 | 12423 |
| open loop (nominal model) | 30% | 23.5% | 36.9% | 738 | 0.0 | 0.00 | 13103 |
| open loop (nominal model) | 50% | 30.3% | 29.2% | 1188 | 0.0 | 0.00 | 13806 |
| open loop (nominal model) | 70% | 37.2% | 22.7% | 1679 | 0.0 | 0.00 | 14461 |
| ground-style: tracking dV, persistence, daily maneuvers | 10% | 14.7% | 33.4% | 52 | 28.8 | 5.92 | 12841 |
| ground-style: tracking dV, persistence, daily maneuvers | 30% | 19.3% | 26.6% | 96 | 26.9 | 6.26 | 13292 |
| ground-style: tracking dV, persistence, daily maneuvers | 50% | 23.9% | 21.6% | 158 | 26.6 | 6.34 | 13678 |
| ground-style: tracking dV, persistence, daily maneuvers | 70% | 29.3% | 17.7% | 220 | 27.2 | 6.26 | 14063 |
| onboard persistence (periapsis estimate) | 10% | 14.1% | 31.9% | 21 | 56.4 | 11.38 | 12860 |
| onboard persistence (periapsis estimate) | 30% | 18.4% | 25.4% | 45 | 54.1 | 12.32 | 13272 |
| onboard persistence (periapsis estimate) | 50% | 23.0% | 20.6% | 83 | 53.9 | 12.62 | 13646 |
| onboard persistence (periapsis estimate) | 70% | 27.8% | 16.6% | 149 | 55.0 | 12.40 | 13998 |
| pass-to-pass filter, pass-average estimate | 10% | 13.4% | 28.3% | 19 | 31.4 | 4.20 | 12944 |
| pass-to-pass filter, pass-average estimate | 30% | 16.5% | 22.2% | 23 | 26.1 | 4.52 | 13280 |
| pass-to-pass filter, pass-average estimate | 50% | 20.0% | 18.3% | 35 | 25.7 | 4.67 | 13548 |
| pass-to-pass filter, pass-average estimate | 70% | 23.7% | 15.9% | 41 | 28.2 | 4.60 | 13795 |
| pass-to-pass filter + 95% risk margin | 10% | 4.5% | 42.4% | 0 | 102.4 | 8.25 | 12052 |
| pass-to-pass filter + 95% risk margin | 30% | 4.6% | 41.9% | 0 | 102.4 | 8.27 | 12076 |
| pass-to-pass filter + 95% risk margin | 50% | 4.6% | 41.9% | 0 | 102.4 | 8.31 | 12076 |
| pass-to-pass filter + 95% risk margin | 70% | 4.6% | 41.9% | 0 | 102.4 | 8.34 | 12076 |
| oracle (knows mu + b of the next pass) | 10% | 5.3% | 21.4% | 0 | 42.1 | 6.50 | 12718 |
| oracle (knows mu + b of the next pass) | 30% | 6.7% | 11.5% | 0 | 36.7 | 6.93 | 13087 |
| oracle (knows mu + b of the next pass) | 50% | 8.9% | 7.8% | 0 | 36.4 | 7.08 | 13379 |
| oracle (knows mu + b of the next pass) | 70% | 13.6% | 6.5% | 0 | 38.4 | 6.96 | 13671 |

For the risk-margin controller the target is min(target, the level whose predicted 95th percentile is the upper bound), so its rows differ only where the nominal target is lower than the margin level.

## 8. Dynamic-pressure corridor (sigma_b = 0.3, target 50%)

With q = 0.5 rho V^3, the peak dynamic pressure is q / V. A dynamic-pressure corridor with the same bounds at the initial periapsis speed (4662 m/s), 0.236-0.365 N/m^2, flags these fractions of passes (the controllers still steer the heat rate). Periapsis speed falls by about 6% over the campaign, so a fixed dynamic-pressure corridor is slightly harder to meet late in the campaign.

| controller | rho = 0.0: above / below | rho = 0.5: above / below | rho = 0.8: above / below | rho = 0.95: above / below |
|---|---|---|---|---|
| open loop (nominal model) | 32.7% / 27.9% | 32.6% / 27.7% | 32.5% / 27.4% | 32.9% / 26.3% |
| ground-style: tracking dV, persistence, daily maneuvers | 34.9% / 28.3% | 31.7% / 25.2% | 26.4% / 19.5% | 19.7% / 12.6% |
| ground-style information, maneuvers every orbit | 34.8% / 28.9% | 30.3% / 23.5% | 24.0% / 16.7% | 17.9% / 11.1% |
| onboard persistence (periapsis estimate) | 35.2% / 29.2% | 30.9% / 24.0% | 25.6% / 18.3% | 20.1% / 12.9% |
| running mean (filter assumes rho = 0) | 26.6% / 25.9% | 27.2% / 25.7% | 27.8% / 25.0% | 28.4% / 22.4% |
| pass-to-pass filter, periapsis estimate | 27.4% / 25.1% | 27.7% / 21.6% | 23.8% / 16.9% | 18.9% / 11.6% |
| pass-to-pass filter, pass-average estimate | 26.6% / 25.9% | 27.1% / 21.6% | 22.7% / 16.1% | 16.7% / 10.5% |
| pass-to-pass filter assuming rho = 0.8 | 31.9% / 26.2% | 27.7% / 21.6% | 22.7% / 16.1% | 16.8% / 10.9% |
| pass-to-pass filter + 95% risk margin | 5.4% / 61.5% | 5.5% / 55.0% | 5.5% / 38.8% | 4.5% / 22.5% |
| oracle (knows mu + b of the next pass) | 10.5% / 4.2% | 10.9% / 4.9% | 11.5% / 6.1% | 11.6% / 6.3% |

## 9. Parameter provenance

| parameter | value | provenance |
|---|---|---|
| vehicle, nominal atmosphere, initial apoapsis radius, wave model, accelerometer, two-state EKF and its process noise | as ../aerobraking | ../aerobraking/results/summary.md, section 12 and section 1 (q_c = 0.003, q_g = 1e-17) |
| corridor 0.11-0.17 W/cm^2 freestream heat rate, dead band, target as a fraction of the corridor width | | Mars example of the NASA autonomous aerobraking software (Maddock et al., AAS 11-476, 2011; Maddock et al., AIAA/AAS Astrodynamics Specialist Conference, 2012) |
| flight-allowable proxy | 1.8 x upper bound | Odyssey upper-corridor margin of 80-100% of the flight allowable limit (Tartabini, Munk, Powell, AIAA 2002-4537) |
| daily maneuver opportunity, 24 h look-ahead | | Odyssey operations: one maneuver slot per 24 h planning period early in aerobraking (Tartabini et al. 2002) |
| persistence predictor | | Odyssey operations (Tolson et al., AIAA 2002-4533): actual/predicted next-orbit density had mean 1.10 and sd 0.49 over the main phase |
| campaign bias sd sigma_mu | 0.3 | assumed; Odyssey Monte Carlo held a dust-opacity factor (uniform 0.3-1.6) fixed per run (Tartabini et al. 2002) |
| orbit-to-orbit sd sigma_b | 0.3 (0.2, 0.4) | assumed, bracketing 21% (Odyssey planning Monte Carlo, Tartabini et al. 2002) and about 40% 1-sigma (MGS, quoted by Tolson et al. 2002) |
| orbit-to-orbit correlation rho | 0, 0.5, 0.8, 0.95 | swept; the Odyssey planning Monte Carlo drew a new independent scale factor at each pass, i.e. rho = 0 |
| in-pass wave amplitude | 0.15 | ../aerobraking; TGO accelerometer perturbation amplitudes 'vary between a few and ~20% from pass to pass' (Jesch et al., Atmosphere 10:620, 2019) |
| maneuver execution error | 2% 1-sigma | assumed |
| radio-tracking drag dV error | 7% 1-sigma | Odyssey: tracking vs accelerometer drag dV differed by 7% RMS (Tolson et al. 2002); used as the tracking error, which overstates it if the accelerometer shares the difference |
| accelerometer-integrated drag dV noise | 1e-4 m/s^2 per 1 Hz sample over the pass | ../aerobraking main accelerometer noise |
| campaign length | 120 passes | chosen to stay in the main phase (periapsis-to-interface time <= 215 s, so the existing noise and wave grids cover every pass) |

Monte Carlo on 6 threads (results do not depend on the thread count). Wall time of the Monte Carlo: 949 s.
