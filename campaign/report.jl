# Figure and results/summary.md (included by run.jl; uses its variables)
using Plots
using Distributions: Normal, cdf
mkpath(joinpath(@__DIR__, "figures")); mkpath(joinpath(@__DIR__, "results"))

const STD = AC.DensityStats()
get_m(k, ρ; σb = SB_MAIN, f = 0.5) = RES[(k, ρ, σb, f)]
col(v, s) = [getfield(x, s) for x in v]
avg(k, ρ, s; kw...) = mean(col(get_m(k, ρ; kw...), s))
"RMS prediction error pooled over campaigns (every campaign has the same number of late passes)."
poolrms(k, ρ; kw...) = sqrt(mean(abs2, col(get_m(k, ρ; kw...), :rmse_late)))
pct(x) = @sprintf("%.1f%%", 100x)

"Bootstrap 95% CI of the mean of `x` (campaigns resampled; fixed seed)."
function boot(x; B = 4000, seed = 1)
    rng = Xoshiro(seed); n = length(x)
    ms = [mean(x[rand(rng, 1:n, n)]) for _ in 1:B]
    return mean(x), quantile(ms, 0.025), quantile(ms, 0.975)
end
"Paired difference a - b of a per-campaign metric, with bootstrap CI."
pdiff(ka, kb, ρ, s; kw...) = boot(col(get_m(ka, ρ; kw...), s) .- col(get_m(kb, ρ; kw...), s))
fmtci(t; f = pct) = string(f(t[1]), " [", f(t[2]), ", ", f(t[3]), "]")

# ---------------------------------------------------------------------------------------------
# Analytic expectations
# ---------------------------------------------------------------------------------------------
"Steady-state one-step predicted variance of b for a scalar AR(1) Kalman filter with measurement variance R."
function riccati(ρ, σb, R)
    P = σb^2
    for _ in 1:10_000
        P = ρ^2 * P * R / (P + R) + σb^2 * (1 - ρ^2)
    end
    return P
end
"""
Error variance of predicting m_n by the mean of the n - 1 earlier summaries (what a filter that assumes rho = 0
converges to), averaged over the late passes: Var(b_n - mean(b_1..b_{n-1})) + R / (n - 1). mu cancels.
"""
function mean_predictor_var(ρ, σb, R)
    v = map(LATE) do n
        N = n - 1
        vbar = sum(ρ^abs(i - j) for i in 1:N, j in 1:N) / N^2
        cbar = sum(ρ^(n - i) for i in 1:N) / N
        σb^2 * (1 + vbar - 2cbar) + R / N
    end
    return mean(v)
end
function expected_rmse(k, ρ; σb = SB_MAIN)
    s2 = cal.spk^2
    k === :open && return sqrt(STD.σmu^2 + σb^2 + s2)
    k === :oracle && return sqrt(s2)
    k === :persist && return sqrt(2(1 - ρ) * σb^2 + cal.R.peri + s2)
    k in (:ground, :ground_orbit) && return sqrt(2(1 - ρ) * σb^2 + cal.R.track + s2)
    k === :mean && return sqrt(mean_predictor_var(ρ, σb, cal.R.avg) + s2)
    k === :kf_peri && return sqrt(riccati(ρ, σb, cal.R.peri) + s2)
    k in (:kf_avg, :kf_risk) && return sqrt(riccati(ρ, σb, cal.R.avg) + s2)
    return NaN
end
"Upper-bound exceedance if every pass were flown exactly at the 50% target with Gaussian log error sd `s`."
exc_at_target(s) = 1 - cdf(Normal(), log(AC.Q_U / (AC.Q_L + 0.5 * (AC.Q_U - AC.Q_L))) / s)

# ---------------------------------------------------------------------------------------------
# Figure
# ---------------------------------------------------------------------------------------------
default(fontfamily = "Helvetica", guidefontsize = 10, tickfontsize = 9, legendfontsize = 8, titlefontsize = 10, dpi = 200,
        grid = true, gridalpha = 0.15, foreground_color_axis = :gray40, foreground_color_border = :gray40)
# categorical slots in fixed order (validated reference palette); open loop and oracle are neutral references
const STYLE = Dict(
    :kf_avg  => (c = "#257de0", ls = :solid, m = :circle,   lab = "pass-to-pass filter, pass-average estimate"),
    :kf_peri => (c = "#f47230", ls = :solid, m = :diamond,  lab = "pass-to-pass filter, periapsis estimate"),
    :kf_risk => (c = "#00b894", ls = :solid, m = :utriangle, lab = "pass-to-pass filter + 95% risk margin"),
    :persist => (c = "#f2a600", ls = :dash,  m = :square,   lab = "onboard persistence (periapsis estimate)"),
    :ground  => (c = "#ee7fac", ls = :dash,  m = :dtriangle, lab = "ground-style: tracking dV, persistence, daily"),
    :mean    => (c = "#008a17", ls = :dash,  m = :hexagon,  lab = "running mean (filter assumes rho = 0)"),
    :open    => (c = "#666666", ls = :dot,   m = :xcross,   lab = "open loop (nominal model)"),
    :oracle  => (c = "#191919", ls = :dot,   m = :star5,    lab = "oracle (knows mu + b of the next pass)"),
)
const FIGKEYS = [:open, :ground, :persist, :mean, :kf_peri, :kf_avg, :kf_risk, :oracle]
xt = (RHOS, string.(RHOS))
pa = plot(; xlabel = "orbit-to-orbit correlation of density, rho", ylabel = "passes above the 0.17 W/cm^2 upper bound",
          xticks = xt, xlims = (-0.05, 1.0), ylims = (0, 0.36), yticks = (0:0.05:0.35, ["$(i)%" for i in 0:5:35]),
          legend = false, title = "(a) upper-bound exceedance, target 50%", left_margin = 8Plots.mm, bottom_margin = 8Plots.mm)
pb = plot(; xlabel = "orbit-to-orbit correlation of density, rho", ylabel = "maneuver dV per 120-pass campaign [m/s]",
          xticks = xt, xlims = (-0.05, 1.0), legend = false, title = "(b) maneuver cost, target 50%",
          left_margin = 8Plots.mm, bottom_margin = 8Plots.mm)
for k in FIGKEYS
    s = STYLE[k]
    plot!(pa, RHOS, [avg(k, ρ, :fU) for ρ in RHOS], c = s.c, ls = s.ls, lw = 2, marker = s.m, ms = 5, msw = 0)
    plot!(pb, RHOS, [avg(k, ρ, :dv) for ρ in RHOS], c = s.c, ls = s.ls, lw = 2, marker = s.m, ms = 5, msw = 0)
end
pc = plot(; xlabel = "apoapsis reduction after 120 passes [km]", ylabel = "passes above the upper bound",
          yticks = (0:0.05:0.40, ["$(i)%" for i in 0:5:40]), ylims = (0, 0.41),
          legend = :outerright, title = @sprintf("(c) rho = %.1f: target at 10, 30, 50, 70%% of the corridor", RHO_PARETO),
          left_margin = 8Plots.mm, bottom_margin = 8Plots.mm)
for k in FIGKEYS
    s = STYLE[k]
    if k in PARETO_KEYS
        xs = [avg(k, RHO_PARETO, :drop; f) for f in TARGETS]; ys = [avg(k, RHO_PARETO, :fU; f) for f in TARGETS]
        plot!(pc, xs, ys, c = s.c, ls = s.ls, lw = 2, marker = s.m, ms = 5, msw = 0, label = s.lab)
    else
        plot!(pc, [NaN], [NaN], c = s.c, ls = s.ls, lw = 2, marker = s.m, ms = 5, msw = 0, label = s.lab)
    end
end
let k = :kf_avg
    for f in TARGETS
        annotate!(pc, avg(k, RHO_PARETO, :drop; f) + 40, avg(k, RHO_PARETO, :fU; f) - 0.006,
                  text("$(round(Int, 100f))%", 8, :gray30, :left))
    end
end
annotate!(pc, avg(:kf_risk, RHO_PARETO, :drop; f = 0.5) + 20, avg(:kf_risk, RHO_PARETO, :fU; f = 0.5) + 0.065,
          text("risk margin:\nsame point for\nevery target", 8, :gray30, :left))
fig = plot(pa, pb, pc; layout = @layout([a b c{0.42w}]), size = (2000, 600),
           plot_title = @sprintf("Heat-rate corridor control over a %d-pass Mars aerobraking campaign (%d campaigns per point, sigma_b = %.1f)",
                                 AC.NPASS, length(EVAL_SEEDS), SB_MAIN), plot_titlefontsize = 12)
savefig(fig, joinpath(@__DIR__, "figures", "corridor_control.png"))

# ---------------------------------------------------------------------------------------------
# summary.md
# ---------------------------------------------------------------------------------------------
io = IOBuffer()
pr(args...) = println(io, args...)
hp0 = AC.initial_hp(CD[:open], cal)
nm(k) = CD[k].name
ref = get_m(:oracle, 0.8)

pr("# Results summary: closed-loop corridor control over a Mars aerobraking campaign\n")
pr("Everything below is produced by `run.jl` (evaluation seeds $(first(EVAL_SEEDS))-$(last(EVAL_SEEDS)), one campaign each; calibration seeds $(first(CAL_SEEDS))-$(last(CAL_SEEDS))). ",
   "Every controller and every value of rho sees the same random numbers, so the comparisons are paired. Fractions are per pass, averaged over campaigns. ",
   "Brackets are bootstrap 95% confidence intervals over campaigns (4000 resamples).\n")
@printf(io, "Campaign: %d drag passes from apoapsis radius %.0f km (period %.1f h). The apoapsis falls to about %.0f km in about %.0f days (oracle, rho = 0.8). ",
        AC.NPASS, AC.R_APO0 / 1e3, AC.period(AC.R_MARS + hp0, AC.R_APO0) / 3600, (AC.R_APO0 / 1e3 - mean(col(ref, :drop))), mean(col(ref, :days)))
@printf(io, "Initial periapsis altitude %.2f km for every controller with a 50%% target (nominal model plus the calibrated peak offset at 0.14 W/cm^2).\n\n", hp0 / 1e3)
pr("Corridor: peak freestream heat rate 0.5 rho V^3 between 0.11 and 0.17 W/cm^2; flight-allowable proxy 1.8 x 0.17 = 0.306 W/cm^2. ",
   "A maneuver is commanded at an apoapsis when the predicted peak of the next pass is outside the corridor (dead band); it puts the predicted peak at the target. ",
   "Executed dV has a 2% (1-sigma) error.\n")

pr("## 0. Limitations (read first)\n")
pr("- The density statistics (campaign bias sd 0.3, orbit-to-orbit sd 0.2-0.4, the correlation sweep, waves sd 0.15 at L = 100 km) are assumptions chosen to bracket published mission numbers (section 9), not a fitted Mars model. The orbit-to-orbit variation is a stationary AR(1) process in the pass index; real variability changes with season, latitude and local time (Odyssey saw much smaller variability inside the polar vortex).")
pr("- Planar two-body motion between passes: no J2 periapsis drift, no latitude or local-time trends, no walk-in, endgame or walkout, no local-solar-time target. Odyssey's operations corridor exploited a predictable periapsis drift; that is absent here.")
pr("- Instantaneous heat rate is the corridor variable; there is no thermal model. Panel temperature, the real constraint, smooths spikes of a few seconds.")
pr("- Navigation, Cd*A and the apoapsis radius are known exactly to the controller. Only the maneuver execution error (2%) and, for the ground-style baseline, the tracking error of the drag dV (7%) are modelled.")
pr("- Along-track waves are independent from pass to pass. Real longitudinal waves are partly persistent; Odyssey operations found wave models of limited predictive value.")
pr("- The pass-to-pass filter knows the true sigma_mu and sigma_b, and (except the fixed-rho variant) the true rho. Section 4 shows what a wrong rho costs.")
pr("- The ground-style baseline is a simplified model of daily operations (one decision per 24 h period, persistence of the last tracked pass). It is not a reconstruction of how any mission team decided.\n")

pr("## 1. Calibration ($(cal.npass) single passes, seeds $(first(CAL_SEEDS))-$(last(CAL_SEEDS)), periapsis 104-118 km, apoapsis 14,000-28,524 km)\n")
pr("| quantity | mean | sd |")
pr("|---|---|---|")
@printf(io, "| log(peak heat rate) - log(nominal-model periapsis value at the true m) | %.4f | %.4f |\n", cal.dpk, cal.spk)
@printf(io, "| periapsis estimate (two-state EKF, c at periapsis) - m | %.4f | %.4f |\n", cal.bias.peri, sqrt(cal.R.peri))
@printf(io, "| pass-average estimate (accelerometer-integrated drag dV / model) - m | %.4f | %.4f |\n", cal.bias.avg, sqrt(cal.R.avg))
@printf(io, "| ground-style estimate (tracking drag dV / model, 7%% noise) - m | %.4f | %.4f |\n\n", cal.bias.track, sqrt(cal.R.track))
pr("m = mu + b_n is the pass's log density ratio without waves and scale-height error. Every controller adds the mean peak offset (",
   @sprintf("%.3f", cal.dpk), ", a factor of ", @sprintf("%.2f", exp(cal.dpk)), ") to its prediction; its sd (", @sprintf("%.3f", cal.spk),
   ") is in-pass variability that no pass-to-pass predictor can know. The pass-to-pass filter subtracts the mean of its summary and uses the variance as its measurement noise.\n")
@printf(io, "Wave contribution: the waves alone have sd %.2f at a point. The periapsis estimate carries the local wave value (sd %.3f in total); the drag-weighted average over the pass removes most of it (sd %.3f).\n\n",
        STD.σa, sqrt(cal.R.peri), sqrt(cal.R.avg))

pr("## 2. Expected vs obtained (sigma_b = 0.3, passes $(first(LATE))-$(last(LATE)))\n")
pr("Expected one-step prediction error of log peak heat rate, from the model before the runs: open loop sqrt(sigma_mu^2 + sigma_b^2 + s^2); oracle s; persistence sqrt(2(1-rho) sigma_b^2 + R + s^2); ",
   "pass-to-pass filter sqrt(P + s^2) with P the steady-state one-step variance of a scalar AR(1) Kalman filter (mu treated as known); running mean: the exact error variance of predicting b_n by the mean of the earlier passes' summaries, plus s^2. ",
   "s = calibrated in-pass sd, R = calibrated summary variance. 'filter's own' is the filter's predicted variance plus s^2, averaged over the same passes. ",
   "'exceedance at target' is the upper-bound exceedance if every pass were flown at the 50% target with that error; the dead band lets passes sit anywhere in the corridor, so the obtained rate is expected to be higher.\n")
pr("| controller | rho | expected RMS | obtained RMS | filter's own | exceedance at target (from expected RMS) | obtained exceedance, same passes |")
pr("|---|---|---|---|---|---|---|")
for k in (:open, :ground, :persist, :mean, :kf_peri, :kf_avg, :oracle), ρ in RHOS
    e = expected_rmse(k, ρ); o = poolrms(k, ρ)
    pv = avg(k, ρ, :pv_late)
    @printf(io, "| %s | %.2f | %.3f | %.3f | %s | %s | %s |\n", nm(k), ρ, e, o, isnan(pv) ? "-" : @sprintf("%.3f", sqrt(pv)),
            pct(exc_at_target(e)), pct(avg(k, ρ, :nU_late) / length(LATE)))
end
pr()
pr("RMS values are in log units (0.10 is about 10%), pooled over all campaigns. For the filters the expected value treats mu as known, so the obtained value can be slightly higher.\n")
# open loop: its error is dominated by mu, drawn once per campaign, so 300 campaigns are a small sample of it
umu2 = mean(abs2, [AC.campaign_draw(s).umu for s in EVAL_SEEDS])
pr("Open loop is the one row where 300 campaigns are a small sample: its error is dominated by mu, which is drawn once per campaign. ",
   @sprintf("The %d evaluation draws have mean mu^2 = %.2f sigma_mu^2 (expected 1). ", length(EVAL_SEEDS), umu2),
   "With the sample's own mu and late-campaign b, the expected value becomes:\n")
pr("| rho | expected (population) | expected (this sample of mu and b) | obtained |")
pr("|---|---|---|---|")
for ρ in RHOS
    b2 = mean(mean(abs2, AC.ar1(AC.campaign_draw(s).ub, SB_MAIN, ρ)[LATE]) for s in EVAL_SEEDS)
    @printf(io, "| %.2f | %.3f | %.3f | %.3f |\n", ρ, expected_rmse(:open, ρ), sqrt(STD.σmu^2 * umu2 + b2 + cal.spk^2), poolrms(:open, ρ))
end
pr()

pr("## 3. Main results (sigma_b = 0.3, target 50%, $(length(EVAL_SEEDS)) campaigns per row)\n")
for ρ in RHOS
    pr("### rho = $ρ\n")
    pr("| controller | above upper bound | below lower bound | above flight-allowable proxy (passes, all campaigns) | maneuvers | maneuver dV [m/s] | apoapsis reduction [km] | duration [days] | max peak [W/cm^2], mean over campaigns | prediction RMS, passes 61-120 |")
    pr("|---|---|---|---|---|---|---|---|---|---|")
    for k in KEYS
        v = get_m(k, ρ)
        @printf(io, "| %s | %s | %s | %d | %.1f | %.2f | %.0f | %.1f | %.3f | %.3f |\n", nm(k), fmtci(boot(col(v, :fU))), pct(mean(col(v, :fL))),
                sum(col(v, :nFA)), mean(col(v, :nman)), mean(col(v, :dv)), mean(col(v, :drop)), mean(col(v, :days)),
                mean(col(v, :qmax)) * AC.W_M2_TO_W_CM2, poolrms(k, ρ))
    end
    pr()
end

pr("## 4. Paired differences (sigma_b = 0.3, target 50%): above-upper-bound fraction, A minus B\n")
comps = [(:kf_avg, :open), (:kf_avg, :ground), (:kf_avg, :persist), (:kf_avg, :kf_peri), (:kf_avg, :mean), (:kf_fixed, :kf_avg),
         (:ground_orbit, :ground), (:oracle, :kf_avg)]
pr("| A | B | " * join(["rho = $ρ" for ρ in RHOS], " | ") * " |")
pr("|---|---|" * repeat("---|", length(RHOS)))
for (a, b) in comps
    pr("| $(nm(a)) | $(nm(b)) | " * join([fmtci(pdiff(a, b, ρ, :fU)) for ρ in RHOS], " | ") * " |")
end
pr()
pr("Same, maneuver dV per campaign [m/s]:\n")
pr("| A | B | " * join(["rho = $ρ" for ρ in RHOS], " | ") * " |")
pr("|---|---|" * repeat("---|", length(RHOS)))
for (a, b) in comps
    pr("| $(nm(a)) | $(nm(b)) | " * join([fmtci(pdiff(a, b, ρ, :dv); f = x -> @sprintf("%.2f", x)) for ρ in RHOS], " | ") * " |")
end
pr()

pr("## 5. Gap closed: share of the open-loop-to-oracle gap in upper-bound exceedance closed by each controller (sigma_b = 0.3)\n")
pr("| controller | " * join(["rho = $ρ" for ρ in RHOS], " | ") * " |")
pr("|---|" * repeat("---|", length(RHOS)))
for k in KEYS
    k in (:open, :oracle) && continue
    pr("| $(nm(k)) | " * join([pct((avg(:open, ρ, :fU) - avg(k, ρ, :fU)) / (avg(:open, ρ, :fU) - avg(:oracle, ρ, :fU))) for ρ in RHOS], " | ") * " |")
end
pr()
pr("A negative share means more exceedances than open loop. A share above 100% means fewer exceedances than the oracle at the same nominal target; the risk-margin controller buys that by flying lower in the corridor (section 7).\n")

pr("## 6. Sensitivity to the orbit-to-orbit sd sigma_b (target 50%): above upper bound / maneuver dV [m/s]\n")
pr("| controller | sigma_b | " * join(["rho = $ρ" for ρ in RHOS], " | ") * " |")
pr("|---|---|" * repeat("---|", length(RHOS)))
for k in SENS_KEYS, σb in [SB_SENS[1], SB_MAIN, SB_SENS[2]]
    pr("| $(nm(k)) | $σb | " * join([@sprintf("%s / %.2f", pct(avg(k, ρ, :fU; σb)), avg(k, ρ, :dv; σb)) for ρ in RHOS], " | ") * " |")
end
pr()

pr("## 7. Corridor target sweep (rho = $RHO_PARETO, sigma_b = $SB_MAIN): the safety-progress trade\n")
pr("| controller | target | above upper bound | below lower bound | above flight-allowable proxy (passes) | maneuvers | maneuver dV [m/s] | apoapsis reduction [km] |")
pr("|---|---|---|---|---|---|---|---|")
for k in PARETO_KEYS, f in TARGETS
    v = get_m(k, RHO_PARETO; f)
    @printf(io, "| %s | %d%% | %s | %s | %d | %.1f | %.2f | %.0f |\n", nm(k), round(Int, 100f), pct(mean(col(v, :fU))), pct(mean(col(v, :fL))),
            sum(col(v, :nFA)), mean(col(v, :nman)), mean(col(v, :dv)), mean(col(v, :drop)))
end
pr()
pr("For the risk-margin controller the target is min(target, the level whose predicted 95th percentile is the upper bound), so its rows differ only where the nominal target is lower than the margin level.\n")

pr("## 8. Dynamic-pressure corridor (sigma_b = 0.3, target 50%)\n")
vp0 = AC.peri_speed(AC.R_MARS + hp0, AC.R_APO0)
@printf(io, "With q = 0.5 rho V^3, the peak dynamic pressure is q / V. A dynamic-pressure corridor with the same bounds at the initial periapsis speed (%.0f m/s), %.3f-%.3f N/m^2, flags these fractions of passes (the controllers still steer the heat rate). Periapsis speed falls by about 6%% over the campaign, so a fixed dynamic-pressure corridor is slightly harder to meet late in the campaign.\n\n",
        vp0, AC.Q_L / vp0, AC.Q_U / vp0)
pr("| controller | " * join(["rho = $ρ: above / below" for ρ in RHOS], " | ") * " |")
pr("|---|" * repeat("---|", length(RHOS)))
for k in KEYS
    pr("| $(nm(k)) | " * join([pct(avg(k, ρ, :fUp)) * " / " * pct(avg(k, ρ, :fLp)) for ρ in RHOS], " | ") * " |")
end
pr()

pr("## 9. Parameter provenance\n")
pr("| parameter | value | provenance |")
pr("|---|---|---|")
pr("| vehicle, nominal atmosphere, initial apoapsis radius, wave model, accelerometer, two-state EKF and its process noise | as ../aerobraking | ../aerobraking/results/summary.md, section 12 and section 1 (q_c = 0.003, q_g = 1e-17) |")
pr("| corridor 0.11-0.17 W/cm^2 freestream heat rate, dead band, target as a fraction of the corridor width | | Mars example of the NASA autonomous aerobraking software (Maddock et al., AAS 11-476, 2011; Maddock et al., AIAA/AAS Astrodynamics Specialist Conference, 2012) |")
pr("| flight-allowable proxy | 1.8 x upper bound | Odyssey upper-corridor margin of 80-100% of the flight allowable limit (Tartabini, Munk, Powell, AIAA 2002-4537) |")
pr("| daily maneuver opportunity, 24 h look-ahead | | Odyssey operations: one maneuver slot per 24 h planning period early in aerobraking (Tartabini et al. 2002) |")
pr("| persistence predictor | | Odyssey operations (Tolson et al., AIAA 2002-4533): actual/predicted next-orbit density had mean 1.10 and sd 0.49 over the main phase |")
pr("| campaign bias sd sigma_mu | 0.3 | assumed; Odyssey Monte Carlo held a dust-opacity factor (uniform 0.3-1.6) fixed per run (Tartabini et al. 2002) |")
pr("| orbit-to-orbit sd sigma_b | 0.3 (0.2, 0.4) | assumed, bracketing 21% (Odyssey planning Monte Carlo, Tartabini et al. 2002) and about 40% 1-sigma (MGS, quoted by Tolson et al. 2002) |")
pr("| orbit-to-orbit correlation rho | 0, 0.5, 0.8, 0.95 | swept; the Odyssey planning Monte Carlo drew a new independent scale factor at each pass, i.e. rho = 0 |")
pr("| in-pass wave amplitude | 0.15 | ../aerobraking; TGO accelerometer perturbation amplitudes 'vary between a few and ~20% from pass to pass' (Jesch et al., Atmosphere 10:620, 2019) |")
pr("| maneuver execution error | 2% 1-sigma | assumed |")
pr("| radio-tracking drag dV error | 7% 1-sigma | Odyssey: tracking vs accelerometer drag dV differed by 7% RMS (Tolson et al. 2002); used as the tracking error, which overstates it if the accelerometer shares the difference |")
pr("| accelerometer-integrated drag dV noise | 1e-4 m/s^2 per 1 Hz sample over the pass | ../aerobraking main accelerometer noise |")
pr("| campaign length | $(AC.NPASS) passes | chosen to stay in the main phase (periapsis-to-interface time <= 215 s, so the existing noise and wave grids cover every pass) |")
pr()
@printf(io, "Monte Carlo on %d threads (results do not depend on the thread count). Wall time of the Monte Carlo: %.0f s.\n", nthr, t_mc)

write(joinpath(@__DIR__, "results", "summary.md"), String(take!(io)))
println("wrote figures/corridor_control.png and results/summary.md")
