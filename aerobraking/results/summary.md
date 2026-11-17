# Results summary: predicting the peak heat rate of a Mars aerobraking pass

Everything below is produced by `run.jl` (seeds: evaluation 1-300, tuning 10001-10100). All errors are relative errors of the predicted peak heat rate, predicted = 0.5 rho_nom(h_p) exp(c_hat) V_p^3. 
**Two truth targets are reported.** *peak*: the actual maximum of 0.5 rho V^3 over the whole pass (this can occur after periapsis, where no inbound data can see it). *periapsis*: 0.5 rho V^3 at the periapsis event, which is what the filters actually estimate and what the analytic wave floor describes. With waves on the two differ systematically (see section 2).

Periapsis altitude solved so the nominal uncontrolled peak is 0.15 W/cm^2: **h_p = 111.363 km** (peak 0.15000 W/cm^2 = 1.50x the 0.1 W/cm^2 limit; periapsis speed 4662.3 m/s; periapsis at 190.1 s after the 160 km interface). The actual periapsis of perturbed passes differs from h_p by a mean of -1.87 m (no waves) to -1.89 m (L=300 km); the prediction uses rho_nom(h_p).

Heat rate model: q = 0.5 rho V^3 (free molecular, full accommodation, flat plate normal to flow), W/m^2 converted to W/cm^2. Filters start at the 160 km interface (the EKF weights low-SNR samples by their noise, so the earliest samples carry almost no information) and update at 1 Hz until periapsis.

## 0. Limitations (read first)

- The wave amplitude (0.15) and correlation scales (50, 100, 300 km), the bias and scale-height spreads, and the accelerometer noise range are illustrative assumptions, not fitted to flight data (provenance table, section 12). The wave-limited results depend on the wave spectrum: both a first-order Gauss-Markov and a Matern-3/2 process are reported (section 9); neither is a validated model of Mars gravity waves.
- Panel temperature, not instantaneous heat rate, is the binding constraint in practice, and thermal lag smooths spikes lasting a few seconds. No thermal model, controller, panel actuation or margin is modelled here; the peak heat-rate error is a proxy.
- The filter prior is N(0, 0.3^2) for log k (c) and does not use the previous pass's estimate.
- The scalar tuning grid is flat within sampling resolution (RMS at 60 s varies by 2.6% between q_t = 1e-6 and 3e-2, against a sampling resolution of about 7% for 100 runs), so q_t is weakly identified. The waves-tuned Q is the main result; a separate no-wave tuning is reported in section 11.
- The prediction uses the true periapsis speed of each run (nearly free information: the relative spread of V_p^3 across runs is 1.5e-04).
- Position and velocity are exact and Cd*A is exact; a Cd error would be indistinguishable from a density error.

## 1. Process-noise tuning (tuning seeds 10001-10100, waves L=100 km, sigma_acc = 1e-4, objective = RMS error at 60 s lead)

Tuning target: the heat rate **at the periapsis event** (what the filter estimates). The grid for the pass-maximum target is also given; it would have chosen q_t = 1.0e-6, q_c = 0.03, q_g = 1.0e-12.

**Chosen (frozen for every configuration): q_t = 1e-05 /s (scalar); q_c = 0.003 /s, q_g = 1e-17 /(m^2 s) (two-state).** Grid minimum is interior for q_t and q_c. For q_g the objective is flat between 1e-17 and 1e-14 (ties; the first is taken), so g is effectively constant.

Scalar grid (RMS at 60 s lead, target = periapsis value | pass maximum):

| q_t [1/s] | RMS (periapsis) | RMS (pass max) |
|---|---|---|
| 1e-07 | 0.2325 | 0.2154 |
| 3e-07 | 0.2267 | 0.2134 |
| 1e-06 | 0.2193 | 0.2124 |
| 3e-06 | 0.2149 | 0.2138 |
| 1e-05 | 0.2138 | 0.2166 |
| 3e-05 | 0.2145 | 0.2193 |
| 0.0001 | 0.2155 | 0.2216 |
| 0.0003 | 0.2159 | 0.2231 |
| 0.001 | 0.2162 | 0.2242 |
| 0.003 | 0.2166 | 0.2249 |
| 0.01 | 0.2169 | 0.2253 |
| 0.03 | 0.217 | 0.2254 |

Two-state grid, RMS at 60 s lead vs. periapsis value (rows q_c [1/s], columns q_g [1/(m^2 s)]):

| q_c \ q_g | 1e-17 | 1e-16 | 1e-15 | 1e-14 | 1e-13 | 1e-12 |
|---|---|---|---|---|---|---|
| 1e-07 | 0.2738 | 0.2738 | 0.2739 | 0.2755 | 0.2853 | 0.2923 |
| 3e-07 | 0.2729 | 0.2729 | 0.2731 | 0.2746 | 0.2845 | 0.2921 |
| 1e-06 | 0.2702 | 0.2702 | 0.2704 | 0.2719 | 0.2821 | 0.2914 |
| 3e-06 | 0.2642 | 0.2642 | 0.2643 | 0.2658 | 0.2762 | 0.2894 |
| 1e-05 | 0.2523 | 0.2523 | 0.2524 | 0.2537 | 0.2633 | 0.2832 |
| 3e-05 | 0.2396 | 0.2396 | 0.2397 | 0.2405 | 0.2474 | 0.2704 |
| 0.0001 | 0.2277 | 0.2277 | 0.2277 | 0.2281 | 0.2314 | 0.249 |
| 0.0003 | 0.2192 | 0.2192 | 0.2193 | 0.2194 | 0.2207 | 0.2302 |
| 0.001 | 0.2136 | 0.2136 | 0.2136 | 0.2137 | 0.2141 | 0.2175 |
| 0.003 | 0.212 | 0.212 | 0.212 | 0.212 | 0.2121 | 0.2131 |
| 0.01 | 0.2121 | 0.2121 | 0.2121 | 0.2121 | 0.2121 | 0.2123 |
| 0.03 | 0.2126 | 0.2126 | 0.2126 | 0.2126 | 0.2126 | 0.2126 |

No-wave tuning (disjoint seeds 40001-40100, no waves, sigma_acc = 1e-4, 60 s lead, vs periapsis value): q_t = 0.003, q_c = 1e-07, q_g = 1e-17 (results in section 11).

Sensitivity: tuning at 15 s lead instead gives q_t = 3e-07, q_c = 3e-07, q_g = 1e-17; results with those values are in section 6.

Statistical resolution of the tuning objective: 100 runs, so an RMS differs by about 7% (1/sqrt(2N)) between seed sets; differences in the grid smaller than that are not significant.

## 2. Expected vs obtained (analytic estimates made before the runs, h_p near 111 km)

| quantity | expected | obtained | verdict |
|---|---|---|---|
| altitude at 190 s before periapsis | 160 km | 159.9 km | ok |
| altitude at 118 s | 130 km | 130.2 km | ok |
| altitude at 81 s | 120 km | 120.3 km | ok |
| periapsis speed | about 4.66 km/s | 4.662 km/s | ok |
| periapsis drag acceleration | about 0.018 m/s^2 | 0.0169 m/s^2 | 7% lower (within factor 2) |
| Gaussian sigma of a(t) | about 48 s | 48.2 s (fit at 20 s), 48.2 s (at 40 s) | ok |
| nominal peak heat rate | 0.15 to 0.16 W/cm^2 | 0.1500 W/cm^2 | ok (by construction) |
| single-sample SNR = 1 altitude, sigma_acc = 1e-05 | 144 km | 158.2 km (186 s before periapsis) | DISAGREES by about 14 km: a = sigma_acc here; the expected altitudes correspond to a = 10 sigma_acc (SNR 10) |
| single-sample SNR = 1 altitude, sigma_acc = 0.0001 | 129 km | 143.7 km (155 s before periapsis) | DISAGREES by about 14 km: a = sigma_acc here; the expected altitudes correspond to a = 10 sigma_acc (SNR 10) |
| single-sample SNR = 1 altitude, sigma_acc = 0.001 | 115 km | 129.2 km (115 s before periapsis) | DISAGREES by about 14 km: a = sigma_acc here; the expected altitudes correspond to a = 10 sigma_acc (SNR 10) |
| scalar extrapolation error, 10% scale-height error, from 130 km | about 30% | formula 29.9%; simulated RMS (no waves, sigma_acc 1e-5 / 1e-4): 36.9% / 41.3% | obtained higher than the formula; see note |
| scalar extrapolation error from 120 km | about 14% | formula 14.1%; simulated RMS (no waves, 1e-5 / 1e-4): 15.7% / 18.2% | obtained higher than the formula; see note |
| two-state vs scalar, no waves (RMS ratio scalar/two-state at 118 s / 81 s, sigma_acc 1e-5) | several times better | 3.3x / 2.9x |  |
| same ratio at sigma_acc 1e-4 |  | 2.6x / 2.7x |  |
| same ratio, waves L=100 km (sigma_acc 1e-5) | less so | 1.64x / 1.18x |  |
| wave-limited error 1 s before the peak (sigma_a 0.15, L 100 km) | 4.6% | formula with nominal track 4.48%; oracle (knows z up to s) 4.44%; two-state EKF at 1e-5: 4.5% | oracle matches formula; EKF is also within about 0.1 percentage points at 1 s lead |

Note on the scale-height rows: the simulated scalar RMS also contains the estimation noise of c and, for 1e-4, SNR~1 at 130 km. The formula line is the scale-height term alone. The two-state advantage on the scalar filter is measured against the periapsis value.

## 3. Baselines (no in-pass information), RMS and P90 of |relative error|

| truth | nominal RMS (vs pass max) | nominal RMS (vs periapsis) | persistence RMS (vs max) | persistence RMS (vs periapsis) | persistence P90 (max) | persistence P90 (periapsis) |
|---|---|---|---|---|---|---|
| no waves | 17.9% | 17.9% | 14.8% | 14.8% | 23.7% | 23.7% |
| waves L=50 km | 25.3% | 22.9% | 23.4% | 21.9% | 35.1% | 36.3% |
| waves L=100 km | 23.2% | 23.0% | 21.3% | 21.7% | 33.6% | 37.2% |
| waves L=300 km | 22.1% | 23.1% | 20.6% | 22.0% | 35.7% | 33.5% |

Persistence uses the previous pass's log(1+b_prev) = 0.7 log(1+b) + sqrt(1-0.49) * 0.2 xi (correlation 0.7 is **assumed**), applied without shrinkage. Errors are against the pass maximum.

## 4. Wave floor check (oracle: knows the orbit bias exactly and z exactly up to the current along-track position)

| truth | lead [s] | along-track to periapsis | formula (nominal track) | formula averaged over runs | oracle vs periapsis value | oracle vs pass maximum |
|---|---|---|---|---|---|---|
| waves L=50 km | 1 | 4.7 km | 6.2% | 6.2% | 6.2% | 20.4% |
| waves L=50 km | 5 | 23.3 km | 11.7% | 11.7% | 10.8% | 20.0% |
| waves L=50 km | 15 | 69.9 km | 14.5% | 14.5% | 14.7% | 20.5% |
| waves L=50 km | 30 | 139.9 km | 15.0% | 15.0% | 14.9% | 20.8% |
| waves L=50 km | 60 | 279.7 km | 15.0% | 15.0% | 14.8% | 20.7% |
| waves L=100 km | 1 | 4.7 km | 4.5% | 4.5% | 4.4% | 16.1% |
| waves L=100 km | 5 | 23.3 km | 9.2% | 9.2% | 8.3% | 15.8% |
| waves L=100 km | 15 | 69.9 km | 13.0% | 13.0% | 13.4% | 16.6% |
| waves L=100 km | 30 | 139.9 km | 14.5% | 14.5% | 14.6% | 17.4% |
| waves L=100 km | 60 | 279.7 km | 15.0% | 15.0% | 14.8% | 17.6% |
| waves L=300 km | 1 | 4.7 km | 2.6% | 2.6% | 2.6% | 9.3% |
| waves L=300 km | 5 | 23.3 km | 5.7% | 5.7% | 5.1% | 9.3% |
| waves L=300 km | 15 | 69.9 km | 9.2% | 9.2% | 9.6% | 10.7% |
| waves L=300 km | 30 | 139.9 km | 11.7% | 11.7% | 11.7% | 12.4% |
| waves L=300 km | 60 | 279.7 km | 13.8% | 13.8% | 14.1% | 14.3% |

The formula describes the error in predicting log k at a fixed along-track point. The pass maximum is a selection over the whole pass (and can be outbound), so even a perfect oracle has a lead-independent shortfall against it; that is why the 'vs pass maximum' column does not go to zero.

## 5. Every configuration (300 runs each; same truth draws and accelerometer-noise draws for both filters and all sigma_acc)

### target = heat rate at the periapsis event

| truth | filter | sigma_acc | RMS@120s | RMS@90s | RMS@60s | RMS@30s | RMS@15s | RMS@5s | RMS@1s | P90@60s | P90@30s | lead to 10% (first) | lead to 10% (sustained) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| no waves | scalar | 1e-05 | 38.5% | 19.6% | 8.4% | 2.1% | 0.5% | 0.1% | 0.1% | 13.1% | 3.3% | 65 | 65 |
| no waves | scalar | 3e-05 | 41.2% | 20.5% | 8.6% | 2.1% | 0.5% | 0.2% | 0.1% | 13.3% | 3.3% | 64 | 64 |
| no waves | scalar | 0.0001 | 42.8% | 22.9% | 9.5% | 2.4% | 0.7% | 0.3% | 0.3% | 15.0% | 3.8% | 61 | 61 |
| no waves | scalar | 0.0003 | 39.7% | 24.6% | 11.6% | 3.3% | 1.2% | 0.7% | 0.6% | 18.9% | 5.1% | 55 | 55 |
| no waves | scalar | 0.001 | 26.8% | 24.3% | 13.4% | 5.5% | 3.1% | 2.0% | 1.8% | 22.2% | 8.7% | 49 | 49 |
| no waves | two-state | 1e-05 | 11.5% | 6.5% | 3.0% | 0.8% | 0.2% | 0.1% | 0.1% | 4.2% | 1.0% | 112 | 112 |
| no waves | two-state | 3e-05 | 13.0% | 6.6% | 2.9% | 0.8% | 0.3% | 0.2% | 0.2% | 4.6% | 1.2% | 107 | 107 |
| no waves | two-state | 0.0001 | 17.9% | 8.3% | 3.7% | 1.1% | 0.7% | 0.6% | 0.6% | 5.7% | 1.7% | 98 | 98 |
| no waves | two-state | 0.0003 | 24.1% | 11.8% | 5.3% | 2.0% | 1.8% | 1.7% | 1.5% | 8.2% | 3.3% | 82 | 82 |
| no waves | two-state | 0.001 | 26.2% | 19.5% | 9.0% | 4.2% | 4.1% | 4.0% | 3.6% | 14.7% | 7.0% | 63 | 63 |
| waves L=50 km | scalar | 1e-05 | 44.4% | 28.7% | 22.0% | 22.1% | 19.7% | 12.4% | 6.3% | 34.3% | 34.0% | 2 | 2 |
| waves L=50 km | scalar | 3e-05 | 46.4% | 28.8% | 21.6% | 21.9% | 19.6% | 12.3% | 6.4% | 34.5% | 33.6% | 2 | 2 |
| waves L=50 km | scalar | 0.0001 | 48.1% | 30.0% | 21.1% | 21.5% | 19.3% | 12.5% | 7.5% | 34.2% | 33.0% | 2 | 2 |
| waves L=50 km | scalar | 0.0003 | 45.8% | 31.5% | 21.1% | 20.5% | 18.7% | 13.4% | 9.5% | 35.6% | 32.1% | 1 | 1 |
| waves L=50 km | scalar | 0.001 | 33.7% | 31.6% | 22.1% | 19.7% | 18.2% | 15.0% | 12.8% | 37.1% | 31.0% | never | never |
| waves L=50 km | two-state | 1e-05 | 26.5% | 22.2% | 21.5% | 22.1% | 19.7% | 12.4% | 6.3% | 33.4% | 34.8% | 2 | 2 |
| waves L=50 km | two-state | 3e-05 | 27.0% | 22.3% | 21.3% | 22.1% | 19.7% | 12.4% | 6.3% | 33.3% | 35.0% | 2 | 2 |
| waves L=50 km | two-state | 0.0001 | 29.1% | 23.0% | 21.3% | 22.0% | 19.7% | 12.4% | 6.3% | 33.2% | 34.5% | 2 | 2 |
| waves L=50 km | two-state | 0.0003 | 31.8% | 25.0% | 21.5% | 22.0% | 19.7% | 12.3% | 6.6% | 33.2% | 33.9% | 2 | 2 |
| waves L=50 km | two-state | 0.001 | 32.6% | 29.1% | 22.4% | 21.9% | 19.7% | 12.8% | 7.7% | 35.7% | 34.0% | 2 | 2 |
| waves L=100 km | scalar | 1e-05 | 44.7% | 28.8% | 21.3% | 19.8% | 16.3% | 9.1% | 4.5% | 34.6% | 30.8% | 6 | 6 |
| waves L=100 km | scalar | 3e-05 | 47.0% | 29.2% | 21.1% | 19.7% | 16.3% | 9.1% | 4.6% | 34.4% | 30.6% | 5 | 5 |
| waves L=100 km | scalar | 0.0001 | 48.8% | 30.7% | 20.9% | 19.5% | 16.3% | 9.4% | 5.4% | 34.2% | 31.2% | 5 | 5 |
| waves L=100 km | scalar | 0.0003 | 46.5% | 32.1% | 21.2% | 18.9% | 16.3% | 10.8% | 7.4% | 34.1% | 30.0% | 4 | 4 |
| waves L=100 km | scalar | 0.001 | 34.2% | 32.0% | 22.3% | 18.6% | 16.4% | 12.9% | 10.9% | 36.6% | 31.1% | never | never |
| waves L=100 km | two-state | 1e-05 | 26.4% | 22.7% | 20.9% | 19.8% | 16.4% | 9.1% | 4.5% | 32.8% | 30.8% | 6 | 6 |
| waves L=100 km | two-state | 3e-05 | 26.7% | 22.6% | 20.7% | 19.8% | 16.4% | 9.1% | 4.5% | 32.7% | 31.0% | 6 | 6 |
| waves L=100 km | two-state | 0.0001 | 28.5% | 23.1% | 20.7% | 19.7% | 16.4% | 9.0% | 4.6% | 33.4% | 31.3% | 5 | 5 |
| waves L=100 km | two-state | 0.0003 | 31.5% | 25.0% | 21.0% | 19.8% | 16.4% | 9.1% | 4.9% | 33.0% | 31.5% | 5 | 5 |
| waves L=100 km | two-state | 0.001 | 32.7% | 29.3% | 22.0% | 20.0% | 16.7% | 9.9% | 6.1% | 34.3% | 32.9% | 5 | 5 |
| waves L=300 km | scalar | 1e-05 | 45.0% | 27.8% | 17.8% | 13.4% | 10.4% | 5.3% | 2.6% | 29.4% | 21.4% | 13 | 13 |
| waves L=300 km | scalar | 3e-05 | 47.7% | 28.4% | 17.8% | 13.4% | 10.4% | 5.3% | 2.7% | 28.5% | 21.9% | 13 | 13 |
| waves L=300 km | scalar | 0.0001 | 49.8% | 30.2% | 18.1% | 13.4% | 10.5% | 5.6% | 3.2% | 29.2% | 21.8% | 13 | 13 |
| waves L=300 km | scalar | 0.0003 | 47.2% | 31.8% | 19.3% | 13.4% | 10.7% | 6.7% | 4.6% | 31.4% | 22.5% | 12 | 12 |
| waves L=300 km | scalar | 0.001 | 34.4% | 31.4% | 20.9% | 14.2% | 11.4% | 8.7% | 7.3% | 34.2% | 23.7% | 9 | 9 |
| waves L=300 km | two-state | 1e-05 | 23.6% | 20.6% | 16.9% | 13.4% | 10.4% | 5.3% | 2.6% | 26.2% | 21.3% | 13 | 13 |
| waves L=300 km | two-state | 3e-05 | 23.9% | 20.3% | 16.7% | 13.4% | 10.4% | 5.3% | 2.6% | 26.2% | 21.5% | 13 | 13 |
| waves L=300 km | two-state | 0.0001 | 25.9% | 20.5% | 16.6% | 13.3% | 10.5% | 5.3% | 2.7% | 26.2% | 21.9% | 13 | 13 |
| waves L=300 km | two-state | 0.0003 | 30.3% | 22.3% | 16.8% | 13.5% | 10.6% | 5.4% | 3.1% | 26.9% | 22.5% | 13 | 13 |
| waves L=300 km | two-state | 0.001 | 32.1% | 27.5% | 18.0% | 14.0% | 11.2% | 6.7% | 4.6% | 28.9% | 23.2% | 11 | 11 |

### target = maximum over the pass

| truth | filter | sigma_acc | RMS@120s | RMS@90s | RMS@60s | RMS@30s | RMS@15s | RMS@5s | RMS@1s | P90@60s | P90@30s | lead to 10% (first) | lead to 10% (sustained) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| no waves | scalar | 1e-05 | 38.5% | 19.6% | 8.4% | 2.1% | 0.5% | 0.1% | 0.1% | 13.1% | 3.3% | 65 | 65 |
| no waves | scalar | 3e-05 | 41.2% | 20.5% | 8.6% | 2.1% | 0.5% | 0.2% | 0.1% | 13.3% | 3.3% | 64 | 64 |
| no waves | scalar | 0.0001 | 42.8% | 22.9% | 9.5% | 2.4% | 0.7% | 0.3% | 0.3% | 15.0% | 3.8% | 61 | 61 |
| no waves | scalar | 0.0003 | 39.7% | 24.6% | 11.6% | 3.3% | 1.2% | 0.7% | 0.6% | 18.9% | 5.1% | 55 | 55 |
| no waves | scalar | 0.001 | 26.8% | 24.3% | 13.4% | 5.5% | 3.1% | 2.0% | 1.8% | 22.2% | 8.7% | 49 | 49 |
| no waves | two-state | 1e-05 | 11.5% | 6.5% | 3.0% | 0.8% | 0.2% | 0.1% | 0.1% | 4.2% | 1.0% | 112 | 112 |
| no waves | two-state | 3e-05 | 13.0% | 6.6% | 2.9% | 0.8% | 0.3% | 0.2% | 0.2% | 4.6% | 1.2% | 107 | 107 |
| no waves | two-state | 0.0001 | 17.9% | 8.3% | 3.7% | 1.1% | 0.7% | 0.6% | 0.6% | 5.7% | 1.7% | 98 | 98 |
| no waves | two-state | 0.0003 | 24.1% | 11.8% | 5.3% | 2.0% | 1.8% | 1.7% | 1.5% | 8.2% | 3.3% | 82 | 82 |
| no waves | two-state | 0.001 | 26.2% | 19.5% | 9.0% | 4.2% | 4.1% | 4.0% | 3.6% | 14.7% | 7.0% | 63 | 63 |
| waves L=50 km | scalar | 1e-05 | 37.1% | 26.9% | 23.5% | 23.2% | 21.7% | 20.5% | 20.5% | 36.3% | 37.0% | never | never |
| waves L=50 km | scalar | 3e-05 | 38.2% | 26.9% | 23.5% | 23.1% | 21.6% | 20.5% | 20.4% | 37.1% | 36.5% | never | never |
| waves L=50 km | scalar | 0.0001 | 39.0% | 27.3% | 23.3% | 22.9% | 21.2% | 20.4% | 20.2% | 36.1% | 35.6% | never | never |
| waves L=50 km | scalar | 0.0003 | 36.5% | 27.7% | 22.9% | 22.3% | 20.8% | 19.8% | 19.7% | 36.0% | 34.4% | never | never |
| waves L=50 km | scalar | 0.001 | 28.3% | 27.1% | 23.1% | 21.5% | 20.4% | 19.5% | 19.3% | 36.7% | 34.2% | never | never |
| waves L=50 km | two-state | 1e-05 | 28.6% | 25.4% | 24.0% | 23.4% | 21.7% | 20.5% | 20.5% | 36.4% | 37.4% | never | never |
| waves L=50 km | two-state | 3e-05 | 28.3% | 25.0% | 23.7% | 23.3% | 21.7% | 20.5% | 20.5% | 36.5% | 37.2% | never | never |
| waves L=50 km | two-state | 0.0001 | 29.6% | 25.2% | 23.8% | 23.3% | 21.8% | 20.5% | 20.5% | 35.4% | 37.1% | never | never |
| waves L=50 km | two-state | 0.0003 | 30.5% | 25.9% | 24.0% | 23.3% | 21.8% | 20.6% | 20.5% | 36.9% | 36.7% | never | never |
| waves L=50 km | two-state | 0.001 | 30.0% | 27.8% | 25.0% | 23.3% | 21.8% | 20.8% | 20.7% | 38.7% | 37.1% | never | never |
| waves L=100 km | scalar | 1e-05 | 38.4% | 26.1% | 21.1% | 19.8% | 17.6% | 16.2% | 16.1% | 33.5% | 32.0% | never | never |
| waves L=100 km | scalar | 3e-05 | 40.0% | 26.4% | 21.1% | 19.7% | 17.5% | 16.2% | 16.1% | 33.8% | 31.9% | never | never |
| waves L=100 km | scalar | 0.0001 | 41.0% | 27.3% | 21.0% | 19.6% | 17.3% | 16.1% | 15.9% | 33.6% | 31.5% | never | never |
| waves L=100 km | scalar | 0.0003 | 38.5% | 28.0% | 21.0% | 19.2% | 17.2% | 15.7% | 15.5% | 34.1% | 30.7% | never | never |
| waves L=100 km | scalar | 0.001 | 28.6% | 27.4% | 21.4% | 18.6% | 17.0% | 15.7% | 15.4% | 34.6% | 30.2% | never | never |
| waves L=100 km | two-state | 1e-05 | 26.8% | 23.3% | 21.4% | 19.9% | 17.6% | 16.2% | 16.1% | 33.4% | 32.3% | never | never |
| waves L=100 km | two-state | 3e-05 | 26.6% | 22.9% | 21.2% | 19.9% | 17.6% | 16.2% | 16.1% | 32.9% | 32.3% | never | never |
| waves L=100 km | two-state | 0.0001 | 28.1% | 23.2% | 21.3% | 19.9% | 17.7% | 16.2% | 16.1% | 33.3% | 32.3% | never | never |
| waves L=100 km | two-state | 0.0003 | 29.7% | 24.2% | 21.5% | 19.9% | 17.7% | 16.2% | 16.2% | 34.3% | 30.8% | never | never |
| waves L=100 km | two-state | 0.001 | 29.5% | 26.9% | 22.6% | 20.0% | 17.9% | 16.6% | 16.4% | 35.7% | 31.4% | never | never |
| waves L=300 km | scalar | 1e-05 | 41.1% | 25.6% | 17.1% | 13.5% | 11.1% | 9.4% | 9.3% | 28.1% | 21.4% | 9 | 9 |
| waves L=300 km | scalar | 3e-05 | 43.4% | 26.2% | 17.2% | 13.5% | 11.1% | 9.4% | 9.3% | 28.7% | 21.4% | 9 | 9 |
| waves L=300 km | scalar | 0.0001 | 45.0% | 27.7% | 17.5% | 13.5% | 11.0% | 9.4% | 9.2% | 28.2% | 21.4% | 9 | 9 |
| waves L=300 km | scalar | 0.0003 | 42.3% | 28.9% | 18.4% | 13.5% | 11.1% | 9.4% | 9.0% | 29.7% | 21.8% | 8 | 8 |
| waves L=300 km | scalar | 0.001 | 30.5% | 28.2% | 19.6% | 13.9% | 11.6% | 9.9% | 9.4% | 31.1% | 23.4% | 5 | 5 |
| waves L=300 km | two-state | 1e-05 | 23.1% | 20.1% | 16.8% | 13.6% | 11.1% | 9.4% | 9.3% | 26.4% | 21.8% | 9 | 9 |
| waves L=300 km | two-state | 3e-05 | 23.1% | 19.7% | 16.5% | 13.6% | 11.1% | 9.4% | 9.3% | 25.3% | 21.3% | 9 | 9 |
| waves L=300 km | two-state | 0.0001 | 25.0% | 19.9% | 16.5% | 13.6% | 11.2% | 9.4% | 9.4% | 26.1% | 21.5% | 9 | 9 |
| waves L=300 km | two-state | 0.0003 | 28.6% | 21.3% | 16.7% | 13.6% | 11.3% | 9.5% | 9.5% | 28.3% | 21.2% | 9 | 7 |
| waves L=300 km | two-state | 0.001 | 29.7% | 25.7% | 18.0% | 14.1% | 11.8% | 10.2% | 10.0% | 29.3% | 23.5% | 1 | never |

'first' = largest lead (scanning 150 s down to 0 s) at which RMS < 10%; 'sustained' = largest lead such that RMS < 10% at every shorter lead. '>=150' means already below 10% at 150 s; 'never' means not below 10% at any lead.

Compact lead-time-to-10% table (target = periapsis value; the pass-maximum version is in section 5):

| truth | filter | sigma_acc=1e-05 | sigma_acc=3e-05 | sigma_acc=0.0001 | sigma_acc=0.0003 | sigma_acc=0.001 |
|---|---|---|---|---|---|---|
| no waves | scalar | 65 | 64 | 61 | 55 | 49 |
| no waves | two-state | 112 | 107 | 98 | 82 | 63 |
| waves L=50 km | scalar | 2 | 2 | 2 | 1 | never |
| waves L=50 km | two-state | 2 | 2 | 2 | 2 | 2 |
| waves L=100 km | scalar | 6 | 5 | 5 | 4 | never |
| waves L=100 km | two-state | 6 | 6 | 5 | 5 | 5 |
| waves L=300 km | scalar | 13 | 13 | 13 | 12 | 9 |
| waves L=300 km | two-state | 13 | 13 | 13 | 13 | 11 |

Wave-floor-implied lead (analytic floor = 10%, nominal track): L=50 km: 3 s; L=100 km: 6 s; L=300 km: 18 s.

## 6. Sensitivity cases

### Accelerometer bias 1e-5 m/s^2, unknown to the filter, sigma_acc = 1e-4 (RMS, target = periapsis value; cells show no bias / bias)

| truth | filter | RMS@60 s (no bias / bias) | RMS@30 s | RMS@5 s | RMS@30 s vs pass max |
|---|---|---|---|---|---|
| no waves | scalar | 9.5% / 9.5% | 2.4% / 2.4% | 0.3% / 0.3% | 2.4% / 2.4% |
| no waves | two-state | 3.7% / 4.4% | 1.1% / 1.2% | 0.6% / 0.6% | 1.1% / 1.2% |
| waves L=100 km | scalar | 20.9% / 21.0% | 19.5% / 19.5% | 9.4% / 9.4% | 19.6% / 19.6% |
| waves L=100 km | two-state | 20.7% / 20.4% | 19.7% / 19.7% | 9.0% / 9.0% | 19.9% / 20.0% |

Bias 1e-5 m/s^2 is 0.06% of the periapsis acceleration; it acts as a density error of 1e-5/a(t) (10% at a = 1e-4, 144 km; 1% at a = 1e-3, 129 km; 0.06% at periapsis).

### Tuned at 15 s lead instead of 60 s (sigma_acc = 1e-4, target = periapsis value)

| truth | filter | RMS@60 s (60-tuned / 15-tuned) | @30 s | @15 s | @5 s |
|---|---|---|---|---|---|
| no waves | scalar | 9.5% / 12.7% | 2.4% / 4.3% | 0.7% / 1.8% | 0.3% / 0.9% |
| no waves | two-state | 3.7% / 1.0% | 1.1% / 0.3% | 0.7% / 0.2% | 0.6% / 0.2% |
| waves L=100 km | scalar | 20.9% / 21.7% | 19.5% / 18.5% | 16.3% / 16.3% | 9.4% / 11.9% |
| waves L=100 km | two-state | 20.7% / 26.0% | 19.7% / 20.7% | 16.4% / 17.1% | 9.0% / 12.2% |

## 7. Consistency: run-averaged NEES in 10 s lead bins (`monte_carlo_consistency`, 95% chi-square bounds, 300 runs, sigma_acc = 1e-4)

Bounds for a consistent filter: dof 1: [0.846, 1.166]; dof 2: [1.780, 2.233] (bin 190-200 s holds fewer runs, its own bounds are used for the marks). A trailing '-' marks a mean below its lower bound (under-confident), '+' above the upper bound (over-confident).

| lead bin [s] | scalar log k, no waves | scalar log k, waves L=100 | two-state c, no waves | two-state c, waves L=100 | two-state [c,g], no waves | two-state [c,g], waves L=100 | scalar alt-scaled Q, no waves | scalar alt-scaled Q, waves |
|---|---|---|---|---|---|---|---|---|
| 0-10 | 0.67- | 70.27+ | 0.97 | 1.04 | 1.42- | 1.62- | 1.08 | 652.68+ |
| 10-20 | 0.72- | 71.53+ | 0.87 | 0.94 | 1.42- | 1.64- | 1.26+ | 275.82+ |
| 20-30 | 0.92 | 65.88+ | 0.65- | 0.72- | 1.41- | 1.61- | 1.59+ | 152.78+ |
| 30-40 | 1.23+ | 74.39+ | 0.55- | 0.65- | 1.42- | 1.61- | 1.86+ | 123.80+ |
| 40-50 | 1.79+ | 75.55+ | 0.50- | 0.61- | 1.40- | 1.58- | 2.24+ | 97.16+ |
| 50-60 | 2.89+ | 77.90+ | 0.50- | 0.60- | 1.43- | 1.61- | 2.88+ | 81.67+ |
| 60-70 | 4.92+ | 70.95+ | 0.50- | 0.62- | 1.39- | 1.58- | 3.98+ | 62.81+ |
| 70-80 | 7.09+ | 69.54+ | 0.48- | 0.59- | 1.35- | 1.54- | 4.91+ | 54.45+ |
| 80-90 | 9.12+ | 60.37+ | 0.50- | 0.62- | 1.32- | 1.53- | 5.87+ | 44.43+ |
| 90-100 | 9.44+ | 44.68+ | 0.49- | 0.62- | 1.21- | 1.49- | 5.98+ | 32.34+ |
| 100-110 | 8.05+ | 27.97+ | 0.52- | 0.63- | 1.25- | 1.56- | 5.35+ | 20.55+ |
| 110-120 | 5.48+ | 16.14+ | 0.55- | 0.66- | 1.18- | 1.46- | 4.02+ | 12.56+ |
| 120-130 | 2.92+ | 6.94+ | 0.59- | 0.67- | 1.25- | 1.56- | 2.42+ | 6.08+ |
| 130-140 | 1.78+ | 3.54+ | 0.50- | 0.57- | 1.23- | 1.53- | 1.65+ | 3.35+ |
| 140-150 | 1.48+ | 1.92+ | 0.38- | 0.46- | 1.24- | 1.44- | 1.46+ | 1.89+ |
| 150-160 | 2.04+ | 2.19+ | 0.28- | 0.37- | 1.28- | 1.36- | 2.03+ | 2.18+ |
| 160-170 | 3.47+ | 3.66+ | 0.23- | 0.35- | 1.14- | 1.26- | 3.45+ | 3.64+ |
| 170-180 | 5.31+ | 5.54+ | 0.26- | 0.43- | 0.97- | 1.13- | 5.29+ | 5.52+ |
| 180-190 | 6.91+ | 7.33+ | 0.31- | 0.56- | 0.83- | 1.08- | 6.90+ | 7.32+ |
| 190-200 | 7.82+ | 8.33+ | 0.36- | 0.66- | 0.89- | 1.18- | 7.82+ | 8.33+ |

Fraction of bins inside the bounds (waves L=100): scalar 0.00, two-state c 0.10, two-state [c,g] 0.00, scalar alt-scaled Q 0.00. No waves: scalar 0.05, c 0.10, [c,g] 0.00, alt-scaled 0.05.

Altitude-scaled process noise Q = q_h |hdot| dt with q_h = q_t / |hdot(60 s)| = 6.15e-08 /m (so the two filters have equal Q at 60 s lead; q_h was not tuned separately; |hdot| = 163 m/s there). hdot is read from the known trajectory through a side channel (see API friction). Its RMS error vs. periapsis value at 60 | 30 | 5 s: no waves 9.4% | 2.5% | 0.3%; waves 20.9% | 19.4% | 10.6%.

## 9. Wave-spectrum sensitivity: first-order Gauss-Markov (GM1) vs Matern-3/2 (M32)

M32 = second-order Gauss-Markov, autocorrelation (1 + lam r) exp(-lam r). Mapping: same sigma_a = 0.15 and the same integral scale int_0^inf rho(r) dr = L_a, which gives lam = 2/L_a (GM1: rho = exp(-r/L_a), integral scale L_a). Same random draws for bias, eps and accelerometer noise; only the wave process differs. sigma_acc = 1e-4. 'lead' = lead time to 10% RMS (first below), vs periapsis value | vs pass maximum.

| L_a | filter | spectrum | RMS@60 s (periapsis) | RMS@30 s (periapsis) | RMS@60 s (pass max) | RMS@30 s (pass max) | lead to 10% (periapsis | max) |
|---|---|---|---|---|---|---|---|
| L=50 km | scalar | GM1 | 21.1% | 21.5% | 23.3% | 22.9% | 2 | never |
| L=50 km | scalar | M32 | 22.8% | 21.6% | 21.1% | 19.1% | 4 | never |
| L=50 km | two-state | GM1 | 21.3% | 22.0% | 23.8% | 23.3% | 2 | never |
| L=50 km | two-state | M32 | 22.2% | 22.1% | 21.1% | 19.7% | 4 | never |
| L=100 km | scalar | GM1 | 20.9% | 19.5% | 21.0% | 19.6% | 5 | never |
| L=100 km | scalar | M32 | 25.8% | 20.3% | 22.5% | 15.9% | 8 | never |
| L=100 km | two-state | GM1 | 20.7% | 19.7% | 21.3% | 19.9% | 5 | never |
| L=100 km | two-state | M32 | 24.6% | 20.2% | 21.6% | 15.8% | 9 | never |
| L=300 km | scalar | GM1 | 18.1% | 13.4% | 17.5% | 13.5% | 13 | 9 |
| L=300 km | scalar | M32 | 20.4% | 12.4% | 19.6% | 11.6% | 22 | 24 |
| L=300 km | two-state | GM1 | 16.6% | 13.3% | 16.5% | 13.6% | 13 | 9 |
| L=300 km | two-state | M32 | 18.3% | 11.8% | 17.7% | 11.0% | 23 | 26 |

Full sigma_acc sweep, L_a = 100 km, two-state / scalar, lead to 10% (vs periapsis value; vs pass maximum in parentheses):

| filter | spectrum | sigma_acc=1e-05 | sigma_acc=3e-05 | sigma_acc=0.0001 | sigma_acc=0.0003 | sigma_acc=0.001 |
|---|---|---|---|---|---|---|
| scalar | GM1 | 6 (never) | 5 (never) | 5 (never) | 4 (never) | never (never) |
| scalar | M32 | 9 (never) | 9 (never) | 8 (never) | 6 (never) | 1 (never) |
| two-state | GM1 | 6 (never) | 6 (never) | 5 (never) | 5 (never) | 5 (never) |
| two-state | M32 | 9 (never) | 9 (never) | 9 (never) | 9 (never) | 7 (never) |

Bayes bound (posterior sd of log k at periapsis, section 10) by spectrum, sigma_acc = 1e-4: 
| L_a | spectrum | @60 s | @30 s | @10 s | @5 s | @1 s |
|---|---|---|---|---|---|---|
| L=50 km | GM1 | 18.4% | 17.0% | 14.5% | 12.0% | 6.2% |
| L=50 km | M32 | 18.5% | 17.1% | 13.7% | 8.8% | 2.0% |
| L=100 km | GM1 | 18.7% | 16.4% | 12.2% | 9.4% | 4.5% |
| L=100 km | M32 | 19.0% | 16.5% | 8.9% | 4.8% | 1.1% |
| L=300 km | GM1 | 16.2% | 12.5% | 7.9% | 5.8% | 2.7% |
| L=300 km | M32 | 15.2% | 9.2% | 3.2% | 1.6% | 0.6% |

## 10. Pass-maximum excess over the periapsis value, q_peak / q_peri - 1 (300 evaluation runs per row)

| L_a | spectrum | mean | median | P90 | max | min | peak after periapsis |
|---|---|---|---|---|---|---|---|
| L=50 km | GM1 | 24.6% | 21.9% | 43.4% | 103.0% | 0.0% | 46% |
| L=50 km | M32 | 18.4% | 15.8% | 35.5% | 92.0% | 0.0% | 52% |
| L=100 km | GM1 | 17.8% | 15.9% | 31.9% | 71.8% | 0.0% | 49% |
| L=100 km | M32 | 11.0% | 8.8% | 22.9% | 57.4% | -0.0% | 50% |
| L=300 km | GM1 | 9.1% | 7.9% | 16.9% | 33.5% | 0.1% | 51% |
| L=300 km | M32 | 2.5% | 1.6% | 6.5% | 16.9% | -0.0% | 46% |

The earlier note (a range of 2 to 48% and a mean of about 15%) was wrong: it came from an eyeballed 20-run scratch sample (seeds 1-20, L=100 km, which gives a mean of 17.3% and a range of 2.3% to 48.5%), not from the 300 evaluation runs, and it had no minimum of 0 because small samples rarely include a run whose peak sits at periapsis. The table above is the full evaluation set.

## 11. No-wave results with no-wave-tuned Q (vs periapsis value; waves-tuned Q for comparison)

No-wave tuned: q_t = 0.003 /s; q_c = 1e-07 /s, q_g = 1e-17 /(m^2 s). Waves-tuned: q_t = 1e-05, q_c = 0.003, q_g = 1e-17.

| filter | sigma_acc | lead to 10% (no-wave Q) | lead to 10% (waves Q) | RMS@60 (no-wave Q) | RMS@60 (waves Q) | RMS@30 (no-wave Q) | RMS@30 (waves Q) |
|---|---|---|---|---|---|---|---|
| scalar | 1e-05 | 65 | 65 | 8.4% | 8.4% | 2.1% | 2.1% |
| scalar | 3e-05 | 65 | 64 | 8.4% | 8.6% | 2.1% | 2.1% |
| scalar | 0.0001 | 64 | 61 | 8.4% | 9.5% | 2.2% | 2.4% |
| scalar | 0.0003 | 62 | 55 | 8.8% | 11.6% | 2.8% | 3.3% |
| scalar | 0.001 | 57 | 49 | 10.5% | 13.4% | 4.5% | 5.5% |
| two-state | 1e-05 | 130 | 112 | 5.8% | 3.0% | 5.8% | 0.8% |
| two-state | 3e-05 | 120 | 107 | 0.3% | 2.9% | 0.1% | 0.8% |
| two-state | 0.0001 | 105 | 98 | 1.0% | 3.7% | 0.3% | 1.1% |
| two-state | 0.0003 | 88 | 82 | 3.0% | 5.3% | 0.8% | 2.0% |
| two-state | 0.001 | 68 | 63 | 8.1% | 9.0% | 2.6% | 4.2% |

### Bayes bound vs filters, first-order waves, sigma_acc = 1e-4 (RMS vs periapsis value; Bayes bound is the posterior sd of log k, which approximates the relative error when small)

| L_a | lead [s] | Bayes bound | two-state EKF | scalar EKF | oracle (knows orbit bias exactly) |
|---|---|---|---|---|---|
| L=50 km | 60 | 18.4% | 21.3% | 21.1% | 14.8% |
| L=50 km | 30 | 17.0% | 22.0% | 21.5% | 14.9% |
| L=50 km | 10 | 14.5% | 17.3% | 17.0% | 13.6% |
| L=100 km | 60 | 18.7% | 20.7% | 20.9% | 14.8% |
| L=100 km | 30 | 16.4% | 19.7% | 19.5% | 14.6% |
| L=100 km | 10 | 12.2% | 13.6% | 13.7% | 11.6% |
| L=300 km | 60 | 16.2% | 16.6% | 18.1% | 14.1% |
| L=300 km | 30 | 12.5% | 13.3% | 13.4% | 11.7% |
| L=300 km | 10 | 7.9% | 8.3% | 8.5% | 7.7% |

The Bayes bound assumes the truth's wave statistics, sigma_a, L_a and the bias/eps priors are known and the data are the linearised log-acceleration on the nominal track; it is the best any predictor without the wave realisation can do under those assumptions.

Lead time to 10% for the Bayes bound (first-order waves) by sigma_acc: L=50 km: 3/3/3/2/2; L=100 km: 5/5/5/5/5; L=300 km: 17/17/17/16/15 s (sigma_acc 1e-5, 3e-5, 1e-4, 3e-4, 1e-3).

## 12. Parameter provenance

| parameter | value | provenance |
|---|---|---|
| mu_Mars, R_Mars | 4.2828e13 m^3/s^2, 3396.2 km | Odyssey-class aerobraking values |
| nominal density | 8.748923e-7 kg/m^3 * exp((90 km - h)/6308.28 m) | Odyssey-class aerobraking values |
| mass, area, Cd | 461 kg, 11.03 m^2, 2.2 (constant) | Odyssey-class aerobraking values |
| atmosphere interface, apoapsis radius | 160 km, 28523.95 km | Odyssey-class aerobraking values |
| heat-rate limit | 0.1 W/cm^2 | Odyssey-class aerobraking values |
| heat-rate formula | 0.5 rho V^3 (free molecular, flat plate normal to flow) | assumed; the free-molecular (Schaaf-Chambre) heat rate approaches it at high speed ratio and 90 deg incidence |
| target nominal peak / chosen h_p | 0.15 W/cm^2 / 111.363 km | assumed (1.5x the limit); h_p solved here |
| orbit-to-orbit bias sigma(log(1+b)) | 0.2 | assumed |
| scale-height error sigma(eps) | 0.10 | assumed |
| wave amplitude sigma_a, correlation length L_a | 0.15; 50, 100, 300 km | assumed |
| wave spectrum | first-order Gauss-Markov in along-track distance | assumed; rougher than real gravity waves at short scales |
| accelerometer noise sigma_acc | 1e-5 to 1e-3 m/s^2 at 1 Hz | assumed sweep |
| accelerometer bias (sensitivity case) | 1e-5 m/s^2 | assumed |
| navigation | position and velocity exact | assumed |
| filter prior | c ~ N(0, 0.3^2), g ~ N(0, (0.15/H)^2) | assumed |
| process noise (main) | q_t=1e-05, q_c=0.003, q_g=1e-17 | tuned on seeds 10001-10100 (waves L=100 km) |
| process noise (no-wave results) | q_t=0.003, q_c=1e-07, q_g=1e-17 | tuned on seeds 40001-40100 (no waves) |
| Matern-3/2 wave spectrum | lam = 2/L_a, same sigma_a | assumed; alternative to the first-order model |
| persistence baseline correlation | 0.7 | assumed |
| non-rotating planet, no winds, planar | - | assumed |


Wall time of `run.jl`: 87.2 s.
