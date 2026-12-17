# Closing the loop: density estimates in aerobraking corridor control

The [`aerobraking/`](../aerobraking/) study found that with along-track density waves, an accelerometer-fed filter predicts a pass's peak heat rate only a few seconds ahead. That is far too late for the periapsis maneuvers that keep an aerobraking campaign inside its heat-rate corridor, which are made at apoapsis, half an orbit earlier. This study asks the question one level up, over a campaign of 120 drag passes:

- How much do in-flight density estimates reduce corridor violations and maneuver ΔV, compared with an open-loop density model and with ground-style operations?
- How does that depend on how strongly density is correlated from one orbit to the next?
- Which estimate from the previous pass should feed the next prediction: the density at periapsis, or the average over the whole pass?

## Context

Mars aerobraking missions (Odyssey, MRO) keep the peak heat rate of each pass inside a corridor and correct periapsis with small maneuvers at apoapsis (Tartabini, Munk and Powell, AIAA 2002-4537; Prince and Striepe, AAS 07-244). Odyssey operations predicted the next pass mostly by persistence (the last pass's density). The ratio of actual to predicted density had a standard deviation of 0.49 (Tolson et al., AIAA 2002-4533). NASA's autonomous aerobraking software moves the estimator and the maneuver logic on board (Maddock et al., AAS 11-476 and 2012), and Falcone and Putnam studied autonomous maneuver decisions with reinforcement learning (IEEE TAES, 2023).

Two details from that literature frame the question. First, the Odyssey planning Monte Carlo drew a new, independent density scale factor at every pass (Tartabini et al. 2002). In that model, the orbit-to-orbit correlation is zero, and no predictor can beat the mean. Second, the autonomous-software study compared its runs against a ground runout flown in a different (nominal) atmosphere, as the paper itself notes. This study makes the comparison controlled: every controller flies the same density realisations, and the orbit-to-orbit correlation is swept.

Related work I could only read as abstracts: Prince and Tolson, "Onboard Atmospheric Modeling and Prediction for Autonomous Aerobraking Missions" (AAS 11-477, 2011), and Beshaj and Morselli, "Onboard guidance and control algorithms for increased autonomous aerobraking capabilities at Mars" (Advances in Space Research 74, 2024). Both build onboard next-pass prediction and may overlap with parts of this study.

## Setup

| | |
|---|---|
| Passes | each drag pass is the [`aerobraking/`](../aerobraking/) truth simulation (Odyssey-class vehicle, exponential atmosphere, 0.5 ρV³ heat rate), started from the current orbit |
| Between passes | planar two-body; impulsive maneuvers at apoapsis with 2% execution error |
| Campaign | 120 passes from apoapsis radius 28,524 km (17 h period); apoapsis falls to about 15,000 km in about 56 days |
| Corridor | peak heat rate 0.11–0.17 W/cm² (the Mars example of the NASA autonomous aerobraking software); flight-allowable proxy 1.8 × 0.17 W/cm² (Odyssey's 80% margin) |
| Control law | dead band: if the predicted peak of the next pass is outside the corridor, move periapsis so the prediction sits at the target (50% of the corridor) |
| Density | log k = μ + b_n + scale-height error + waves; μ fixed per campaign (sd 0.3); b_n varies from orbit to orbit (sd 0.3, also 0.2 and 0.4) with correlation ρ = 0, 0.5, 0.8, 0.95; scale-height error (sd 10%) and waves (sd 0.15, L = 100 km) new every pass |
| Monte Carlo | 300 campaigns per configuration, same random numbers for every controller and every ρ |

Controllers, all with the same control law and differing only in how they predict the next pass's density:

| Controller | Next-pass density | Maneuvers |
|---|---|---|
| open loop | nominal model | every orbit if needed |
| ground-style | last pass's drag ΔV from radio tracking (7% error) | once per 24 h |
| onboard persistence | last pass's periapsis estimate from the two-state filter of `aerobraking/` | every orbit |
| running mean | Kalman filter that assumes ρ = 0 | every orbit |
| pass-to-pass filter | Kalman filter on [μ, b_n] with the true ρ, fed the periapsis estimate or the pass-average estimate (accelerometer-integrated drag ΔV over the model's) | every orbit |
| … + 95% risk margin | same filter; flies so that the predicted 95th percentile of the peak is inside the corridor | every orbit |
| oracle | knows μ + b_n of the next pass, but not its waves | every orbit |

## Result

![figure](figures/corridor_control.png)

Orbit-to-orbit sd 0.3, target at 50% of the corridor; all numbers from [`results/summary.md`](results/summary.md):

| Controller | Passes above the upper bound, ρ = 0 / 0.5 / 0.8 / 0.95 | Maneuver ΔV per campaign [m/s], same ρ |
|---|---|---|
| open loop | 30.4% / 30.4% / 30.3% / 30.6% | 0 / 0 / 0 / 0 |
| ground-style | 32.8% / 29.4% / 23.9% / 16.9% | 10.3 / 9.0 / 6.3 / 3.6 |
| onboard persistence | 33.3% / 28.6% / 23.0% / 17.4% | 25.3 / 18.1 / 12.6 / 8.9 |
| pass-to-pass filter, pass-average estimate | 24.4% / 24.7% / 20.0% / 14.0% | 0.1 / 4.1 / 4.7 / 2.0 |
| oracle | 7.9% / 8.3% / 8.9% / 9.0% | 21.6 / 13.9 / 7.1 / 2.3 |

- **The value of in-flight estimates depends on the orbit-to-orbit correlation.** The pass-to-pass filter closes 27% of the open-loop-to-oracle gap in upper-bound exceedances at ρ = 0 (by learning the campaign bias μ), and 49% and 77% at ρ = 0.8 and 0.95.
- **Persistence is worse than the open-loop model when the correlation is low.** At ρ = 0 it exceeds the upper bound on 33.3% of passes against 30.4% for open loop, and it exceeds the flight-allowable proxy on 1631 passes against 1099 over the 300 campaigns, while spending 25 m/s. It chases variation that does not persist. Ground-style operations do the same at lower cost. Both beat open loop only at ρ = 0.5 and above, and by just 1 to 2 points at 0.5.
- **The pass-to-pass filter does better than persistence at every correlation:** 3.1 to 8.8 percentage points fewer exceedances, with 7 to 25 m/s less ΔV per campaign. It also beats the daily ground-style baseline by 2.9 to 8.4 points with 1.6 to 10.2 m/s less ΔV.
- **Feed the pass average forward, not the periapsis value.** The periapsis estimate carries the local wave, which does not persist to the next pass. Its error against the persistent density has sd 0.152, against 0.089 for the pass average. Using the pass average cuts exceedances by a further 0.7 to 1.9 points for ρ ≥ 0.5 (paired 95% intervals exclude zero).
- **A wrong correlation costs most when the truth is uncorrelated.** A filter that assumes ρ = 0.8 when the truth is ρ = 0 exceeds the upper bound on 29.6% of passes instead of 24.4% and spends 12 m/s more.
- **In-pass waves set a floor.** Even the oracle exceeds the upper bound on 8–9% of passes, because the peak varies within a pass (sd 0.125 in log heat rate) and the dead band lets passes sit near the top of the corridor.
- **Using the predicted uncertainty trades progress for safety.** The risk-margin controller holds exceedances to 3.5–4.9% at every ρ, with no flight-allowable-proxy passes at ρ ≥ 0.8. The price is 26–64% of passes below the lower bound and 930 to 2,470 km less apoapsis reduction after 120 passes than the same filter without the margin.
- **A lower fixed target does not do the margin's job.** Moving the filter's target down to 10% of the corridor only brings exceedances to 13.4% (ρ = 0.8). The margin works on the upper edge of the dead band, which a lower target leaves where it is. It reaches 4.6%, close to the oracle at a 10% target (5.3%), but with less progress than any fixed target tested: 12,076 km of apoapsis reduction against 12,944 km for the filter at 10%.

The analytic one-step prediction errors match the simulated ones to within 0.005 in log heat rate for persistence, the filters, the running mean and the oracle. Open loop matches once the 300 sampled campaign biases are used instead of their population variance (section 2 of the summary).

## Limits

- **Assumed density statistics.** The bias, orbit-to-orbit spread, correlation and wave parameters bracket published mission numbers but are not fitted to them. Orbit-to-orbit variation is a stationary AR(1) process in the pass index. Real variability changes with latitude, season and local time; Odyssey saw much less of it inside the polar vortex.
- **Simplified orbit and operations.** Planar two-body motion, no J2 periapsis drift (which Odyssey's corridor strategy used), no walk-in, walkout or local-time target. The ground-style baseline is a simple model of daily operations, not a reconstruction of any mission's decisions.
- **No thermal model.** Instantaneous heat rate stands in for solar-array temperature.
- **Perfect navigation and Cd·A.** Only maneuver execution error and, for the ground-style baseline, tracking error are modelled.
- **Waves independent from pass to pass.** Real longitudinal waves are partly persistent.
- **The filter knows σ_μ and σ_b, and the true ρ** except in the fixed-ρ variant.

## Run

From the repository root:

```bash
julia --project=. campaign/test/runtests.jl   # 33 tests, about 10 s
julia -t auto --project=. campaign/run.jl     # about 16 min on 6 threads; rewrites figures/ and results/
```

The pass model and filters come from [`aerobraking/src`](../aerobraking/src/). This study only adds an optional apoapsis-radius argument to its `initial_state` and `simulate`; the default leaves that study's results unchanged.
