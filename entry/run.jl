# Reproduces everything: julia --project=. run.jl
ENV["GKSwstype"] = "100"
using Printf, Statistics, LinearAlgebra, StaticArrays
using Plots
include(joinpath(@__DIR__, "src", "EntryDensity.jl"))
const FE = EntryDensity

const N_RUNS = 200
const SEED = 2023
t_start = time()

# ---- bank angle and nominal trajectory ---------------------------------------
bank, dr_nom, _ = FE.choose_bank()
@printf("bank = %.3f deg, nominal downrange = %.2f km (target %.0f km)\n", rad2deg(bank), dr_nom / 1e3, FE.TARGET_DOWNRANGE / 1e3)
p = FE.Vehicle(; bank)
nominal_rows = map([60e3, 40e3, 30e3, 20e3, 10e3]) do h
    xe, te = FE.fly_to_altitude(FE.entry_state(), FE.rho_nom, p, h)
    (h, te, norm(xe[3:4]), -FE.radial_rate(xe), FE.downrange(xe))
end
t60 = nominal_rows[1][2]; t20 = nominal_rows[4][2]; t10 = nominal_rows[5][2]
nominal_frac_below20 = (t10 - t20) / (t10 - t60)

# ---- Monte Carlo -----------------------------------------------------------
out, truth = FE.run_all(p; n = N_RUNS, seed = SEED)
frac_below20 = mean(mean(FE.altitude(x) < 20e3 for x in tr.x) for fam in keys(truth) for tr in truth[fam])
M = Dict(k => FE.metrics(v) for (k, v) in out)
fams = (:bias, :varying); kinds = (:ekf, :ukf)
cfgs = FE.CONFIGS
key(fam, kind, c) = (fam, kind, c[1], Float64(c[2]))
cfg_label(c) = c[1] === :time ? @sprintf("time q=%g /s", c[2]) : c[1] === :altitude ? @sprintf("altitude q_h=%g /m", c[2]) : "matched (oracle)"

# ---- selections (EKF, altitude-varying family) ---------------------------------
time_cfgs = filter(c -> c[1] === :time, cfgs); alt_cfgs = filter(c -> c[1] === :altitude, cfgs)
c_time = time_cfgs[argmin([M[key(:varying, :ekf, c)].rms_all for c in time_cfgs])]
c_alt = alt_cfgs[argmin([sum(abs(log(m)) for (m, _, _) in M[key(:varying, :ekf, c)].coarse_nees) for c in alt_cfgs])]
c_matched = (:matched, 0.0)
@printf("lowest-RMS time q = %g; altitude q_h closest to NEES 1 = %g\n", c_time[2], c_alt[2])

# ---- sensitivity to filter acceleration noise (bias family, time q = 0, EKF) ----------
sens = map([1e-2, 1e-3, 1e-4]) do σa
    recs = [FE.run_filter(tr, :ekf, :time, 0.0, p; σa) for tr in truth[:bias]]
    mk, _ = FE.pooled(recs, :nees_k); mx, _ = FE.pooled(recs, :nees_x)
    cn = FE.binned(recs, FE.nees_k_step, FE.BANDS)
    (σa, mk, mx, cn)
end

# ---- summary.md ------------------------------------------------------------
fmt(x) = isnan(x) ? "n/a" : @sprintf("%.3g", x)
pm(t) = @sprintf("%.3g ± %.2g", t[1], t[2])
famname = Dict(:bias => "bias (constant in altitude)", :varying => "altitude-varying")
bandlbl = ["60-40 km", "40-20 km", "20-10 km"]
open(joinpath(@__DIR__, "results", "summary.md"), "w") do io
    println(io, "# Results summary\n")
    println(io, "## Scope (read first)\n")
    println(io, "This study models neither closed-loop guidance nor Mars-GRAM; the truth density error is a synthetic Gauss-Markov process. A guidance loop that re-estimates k continuously is a much easier setting than the frozen open-loop prediction used here, so the prediction results say nothing about closed-loop performance. The outcome of the frozen-k prediction follows largely from the truth statistics chosen here (an 8 km correlation length in altitude with an error that grows with altitude).\n")
    println(io, "Prior mismatch: the filter starts with sigma_k0 = 0.3, while the bias family's truth spread is 0.15 (altitude-varying family: bias spread 0.10 plus the Gauss-Markov part), so early k-NEES is expected to be below 1 for the bias family.\n")
    @printf(io, "Bank angle chosen: %.3f deg; nominal downrange at 10 km: %.2f km (target 632 km, error %.3f km).\n\n",
            rad2deg(bank), dr_nom / 1e3, (dr_nom - FE.TARGET_DOWNRANGE) / 1e3)
    @printf(io, "Monte Carlo: %d runs per configuration, seed %d. Same truth runs (and measurement noise) for every filter and process-noise setting.\n", N_RUNS, SEED)
    @printf(io, "Truth run length: %d to %d steps (1 Hz) for the bias family, %d to %d for the altitude-varying family.\n\n",
            minimum(length.(truth[:bias])), maximum(length.(truth[:bias])), minimum(length.(truth[:varying])), maximum(length.(truth[:varying])))

    println(io, "## Nominal trajectory (nominal density, bank fitted to 632 km)\n")
    println(io, "| altitude | time since entry [s] | speed [m/s] | descent rate [m/s] | downrange [km] |")
    println(io, "|---|---|---|---|---|")
    for (h, t, v, hd, d) in nominal_rows
        @printf(io, "| %.0f km | %.1f | %.0f | %.0f | %.1f |\n", h / 1e3, t, v, hd, d / 1e3)
    end
    @printf(io, "\nOn the nominal path the filter phase (60 to 10 km) takes %.0f s, of which %.0f s (%.0f%%) is below 20 km; in the truth runs (mean over runs and families) %.0f%% of the 1 Hz steps lie below 20 km. Any statistic pooled over time is therefore dominated by the low-altitude phase.\n\n",
            t10 - t60, t10 - t20, 100 * nominal_frac_below20, 100 * frac_below20)

    println(io, "## Process-noise models for k\n")
    println(io, "- time: Q_k = q dt, q in 1/s (swept 0 to 1e-2).")
    println(io, "- altitude: Q_k = q_h |hdot_hat| dt, q_h in 1/m, hdot_hat the radial velocity of the current estimate. Uses no knowledge of the truth statistics.")
    println(io, "- matched: Q_k = 2 s(h_hat)^2 |hdot_hat| dt / L with the truth model's s(h) and L = 8 km. **Oracle-matched: uses the truth model's statistics.** It is also run on the bias family, where its statistics do not apply.")
    @printf(io, "\nSelections used in the figure and prediction tables (EKF, altitude-varying family): time q with lowest overall RMS k error = %g /s; altitude q_h whose three coarse-band k-NEES values are closest to 1 in log terms = %g /m.\n\n", c_time[2], c_alt[2])

    println(io, "## How the consistency numbers are computed\n")
    println(io, "- **Altitude-binned k-NEES (headline).** Steps are binned by the TRUE altitude of each step. Per run: mean k-NEES of that run's steps in the bin. Across runs: the mean and a 95% CI (1.96 x standard error across the runs; runs are independent, steps within a run are not). A consistent filter gives 1; the 95% chi-square interval for a 200-run average of 1-dof samples is [$(@sprintf("%.2f", FE.chi_bounds(1, 200)[1]))," * " $(@sprintf("%.2f", FE.chi_bounds(1, 200)[2]))] (reference only, since per-run bin means average correlated steps).")
    println(io, "- k RMS error is binned the same way: sqrt of the across-run mean of each run's mean squared error in the bin (this is run-weighted, so it differs slightly from the sample-pooled RMS in earlier versions).")
    println(io, "- *In-band* is the old fraction of time-since-start steps (with at least $(FE.MIN_RUNS_ALIVE) runs alive) whose run-average lies inside the 95% chi-square band. **Weak: steps within a run are autocorrelated and the step count is dominated by the low-altitude phase.**")
    println(io, "- NEES(5) and NIS columns are means pooled over all steps and runs (time-weighted).\n")

    println(io, "## Consistency and accuracy, coarse bands\n")
    println(io, "k-NEES: mean ± 95% CI across runs. RMS k error in the same bands. Nothing omitted.\n")
    for fam in fams, kind in kinds
        println(io, "### ", famname[fam], ", ", uppercase(string(kind)), "\n")
        println(io, "| process noise | k-NEES 60-40 | k-NEES 40-20 | k-NEES 20-10 | RMS k 60-40 | RMS k 40-20 | RMS k 20-10 | k-NEES in-band (weak) | NEES(5) mean | NIS(4) mean |")
        println(io, "|---|---|---|---|---|---|---|---|---|---|")
        for c in cfgs
            m = M[key(fam, kind, c)]
            @printf(io, "| %s | %s | %s | %s | %s | %s | %s | %.2f | %s | %s |\n", cfg_label(c), pm.(m.coarse_nees)..., fmt.(first.(m.coarse_rms))..., m.frac_k, fmt(m.nees_x), fmt(m.nis))
        end
        println(io)
    end

    println(io, "## Consistency and accuracy, 5 km altitude bins\n")
    binlbl = [@sprintf("%d-%d", FE.FINE_BINS[i][1] / 1e3, FE.FINE_BINS[i][2] / 1e3) for i in eachindex(FE.FINE_BINS)]
    for fam in fams, kind in kinds
        println(io, "### k-NEES by bin [km], ", famname[fam], ", ", uppercase(string(kind)), "\n")
        println(io, "| process noise | ", join(binlbl, " | "), " |"); println(io, "|---|", "---|"^length(binlbl))
        for c in cfgs
            println(io, "| ", cfg_label(c), " | ", join(pm.(M[key(fam, kind, c)].fine_nees), " | "), " |")
        end
        println(io, "\n### RMS k error by bin [km], ", famname[fam], ", ", uppercase(string(kind)), "\n")
        println(io, "| process noise | ", join(binlbl, " | "), " |"); println(io, "|---|", "---|"^length(binlbl))
        for c in cfgs
            println(io, "| ", cfg_label(c), " | ", join(fmt.(first.(M[key(fam, kind, c)].fine_rms)), " | "), " |")
        end
        println(io)
    end

    println(io, "## Deploy-point prediction: absolute downrange error at 10 km [m], median / 95th percentile\n")
    println(io, "Open-loop integration from the filter estimate at the first step where the *estimated* altitude is at or below the checkpoint. Predictors: (a) k = 1; (b) k frozen at the filter mean (floored at 0.2); (c) **oracle-statistics predictor: uses the truth model's statistics, an upper bound on what a correlation-aware predictor could do**: k_pred(h) = 1 + beta(h)(k_hat - 1), beta(h) = (0.10^2 + s_c s(h) rho(h)) / (0.10^2 + s_c^2), s_c = s(checkpoint altitude), rho = exp(-|h_c - h|/8 km), floored at 0.2; (d) reference: the *true* state at the same step with k = 1. `n` is the number of runs scored for (a)/(b)/(c)/(d); a run is not scored when the filter's estimated altitude never reached the checkpoint (see note below).\n")
    sel = [(:time, 0.0), (:time, 1e-4), (:time, 1e-3), c_alt, c_matched]
    println(io, "| family | filter | process noise | checkpoint | n | (a) k=1 | (b) frozen k_hat | (c) oracle-statistics | (d) true state, k=1 |")
    println(io, "|---|---|---|---|---|---|---|---|---|")
    for fam in fams, kind in kinds, c in sel, (j, hc) in enumerate(FE.CHECKPOINTS)
        m = M[key(fam, kind, c)]
        a, b, cc, o = m.dep_none[j], m.dep_adapt[j], m.dep_corr[j], m.dep_oracle[j]
        @printf(io, "| %s | %s | %s | %.0f km | %d/%d/%d/%d | %s / %s | %s / %s | %s / %s | %s / %s |\n", fam, uppercase(string(kind)), cfg_label(c), hc / 1e3,
                a[3], b[3], cc[3], o[3], fmt(a[1]), fmt(a[2]), fmt(b[1]), fmt(b[2]), fmt(cc[1]), fmt(cc[2]), fmt(o[1]), fmt(o[2]))
    end
    nmiss = Dict(c => 200 - M[key(:varying, :ekf, c)].dep_none[3][3] for c in cfgs)
    println(io, "\nNot-scored runs at the 20 km checkpoint (EKF, altitude-varying): ", join(["$(cfg_label(c)): $(nmiss[c])" for c in cfgs if nmiss[c] > 0], "; "), ".")
    println(io, "Cause (checked on run 5 at time q=0): the filter diverged. With k_hat stuck near 3 and sigma_k ~ 3e-4 the filter ignores the measurements, the position estimate drifts about 12 km from truth, and the *estimated* altitude never reaches the 20 km checkpoint, so the prediction is never made. It is not a negative or zero k_hat in the prediction.\n")

    println(io, "## Sensitivity to the filter's acceleration noise (bias family, EKF, time q = 0)\n")
    println(io, "| sigma_a [m/s^2] | k-NEES pooled mean | k-NEES 60-40 | 40-20 | 20-10 | NEES(5) pooled mean |")
    println(io, "|---|---|---|---|---|---|")
    for (σa, mk, mx, cn) in sens
        @printf(io, "| %g | %s | %s | %s | %s | %s |\n", σa, fmt(mk), pm.(cn)..., fmt(mx))
    end
    println(io, "\nAcceleration noise model: white acceleration with PSD S = sigma_a^2 * (1 s) [m^2/s^3], so sigma_a is the 1-sigma acceleration disturbance over 1 s; truth has none.\n")

    println(io, "## Parameters: source\n")
    println(io, "| parameter | value | source |")
    println(io, "|---|---|---|")
    rows = [
        ("Entry altitude, speed, flight-path angle", "125 km, 5.85 km/s, -15.5 deg", "MSL-class entry studies"),
        ("Vehicle mass, base radius", "2800 kg, 2.25 m", "MSL-class entry studies"),
        ("Target downrange at 10 km", "632 km", "MSL-class entry studies"),
        ("Filter start altitude", "60 km (first downward crossing)", "MSL-class entry studies"),
        ("Parachute-trigger altitude", "10 km", "MSL-class entry studies"),
        ("Measurement noise", "100 m per position axis, 0.2 m/s per velocity axis", "MSL-class entry studies"),
        ("Measured quantities", "full position and velocity", "MSL-class entry studies"),
        ("Measurement rate", "1 Hz", "assumed"),
        ("C_D, L/D", "1.45, 0.24", "assumed (MSL-like)"),
        ("Bank angle", @sprintf("%.3f deg, constant (fitted to 632 km)", rad2deg(bank)), "assumed / fitted here"),
        ("Nominal density", "0.0158 exp(-h/9354) kg/m^3", "assumed"),
        ("Mars mu, radius", "4.2828e13 m^3/s^2, 3396.2 km", "standard values"),
        ("Gravity / planet model", "inverse-square, non-rotating sphere, planar", "assumed"),
        ("Truth family (i)", "k = 1 + b, b ~ N(0, 0.15^2)", "synthetic"),
        ("Truth family (ii)", "k = 1 + b + s(h) z(h); b ~ N(0, 0.10^2); s: 0.10 at 10 km to 0.30 at 60 km; z GM, 8 km correlation, 0.5 km grid; k >= 0.2", "synthetic (10-20% at low altitude, growing with altitude)"),
        ("k process models", "time / altitude / matched random walk (above)", "assumed; matched uses the truth statistics"),
        ("q sweeps", "time: 0, 1e-6..1e-2 per s; altitude: 1e-7, 3e-7, 1e-6, 3e-6, 1e-5, 3e-5 per m", "chosen"),
        ("Filter initial k, sigma_k0", "1.0, 0.3", "assumed"),
        ("Acceleration noise (filter only)", "sigma_a = 1e-2 m/s^2, PSD sigma_a^2 * 1 s; truth has none", "assumed"),
        ("Filter propagation", "RK4, substeps <= 0.25 s; k clamped at >= 0 inside the dynamics", "assumed"),
        ("UKF parameters", "alpha=1, beta=2, kappa=0 (as in the toolkit's NRHO example)", "assumed"),
        ("Truth integrator", "Dormand-Prince 5(4), rtol 1e-10, atol 1e-6 (OrbitalMechanics.integrate)", "tool setting"),
        ("Monte Carlo", "$N_RUNS runs, seed $SEED (+1000*family+run)", "chosen"),
    ]
    for r in rows
        println(io, "| ", join(r, " | "), " |")
    end
end

# ---- figure ------------------------------------------------------------------
default(fontfamily = "sans-serif", framestyle = :box, grid = true, gridalpha = 0.25, legendfontsize = 7,
        guidefontsize = 10, tickfontsize = 9, titlefontsize = 9)
col_time, col_match, col_alt = :dodgerblue3, :darkorange2, :crimson
# Panel A
h_of(r) = r.alt ./ 1e3
r_t = out[key(:varying, :ekf, c_time)][1]; r_m = out[key(:varying, :ekf, c_matched)][1]
sel = findall(h -> 10 <= h <= 60, h_of(r_t))
pA = plot(h_of(r_t)[sel], r_t.ktrue[sel]; label = "true k(h)", color = :black, lw = 2, ls = :dash, xflip = true,
          xlabel = "altitude [km]", ylabel = "density ratio k", legend = :bottomright,
          title = @sprintf("A. one run, EKF: time q=%g /s (lowest RMS) vs matched (oracle)", c_time[2]))
plot!(pA, h_of(r_t)[sel], r_t.khat[sel]; ribbon = 3 .* r_t.sk[sel], fillalpha = 0.2, color = col_time, lw = 2, label = "time-q estimate, 3σ")
plot!(pA, h_of(r_m)[sel], r_m.khat[sel]; ribbon = 3 .* r_m.sk[sel], fillalpha = 0.2, color = col_match, lw = 2, label = "matched estimate, 3σ")
# Panels B, C
xs = [(b[1] + b[2]) / 2e3 for b in FE.FINE_BINS]
muted = [get(cgrad([Plots.RGB(0.78, 0.82, 0.90), Plots.RGB(0.28, 0.32, 0.45)]), t) for t in range(0, 1, length(time_cfgs))]
lo95, hi95 = FE.chi_bounds(1, 200)
pB = plot(xs, fill(hi95, length(xs)); fillrange = fill(lo95, length(xs)), fillalpha = 0.25, color = :gray, lw = 0, label = "95% χ² band (200 runs)",
          yscale = :log10, xflip = true, xlabel = "true altitude [km]", ylabel = "k-NEES (1 dof), mean over runs", legend = :topleft,
          title = "B. altitude-binned k-NEES, altitude-varying, EKF")
pC = plot(; yscale = :log10, xflip = true, xlabel = "true altitude [km]", ylabel = "RMS error of k", legend = :bottomleft, title = "C. altitude-binned RMS k error, same runs")
for (j, c) in enumerate(time_cfgs)
    m = M[key(:varying, :ekf, c)]
    ys = max.(first.(m.fine_nees), 1e-3)
    plot!(pB, xs, ys; color = muted[j], lw = 1.4, label = "time q=$(c[2])")
    plot!(pC, xs, first.(m.fine_rms); color = muted[j], lw = 1.4, label = "time q=$(c[2])")
end
for (c, col, lbl) in ((c_alt, col_alt, @sprintf("altitude q_h=%g /m", c_alt[2])), (c_matched, col_match, "matched (oracle)"))
    m = M[key(:varying, :ekf, c)]
    mv = first.(m.fine_nees); ci = [x[2] for x in m.fine_nees]
    plot!(pB, xs, mv; yerror = (min.(ci, 0.95 .* mv), ci), color = col, lw = 3, marker = :circle, ms = 3, label = lbl)
    plot!(pC, xs, first.(m.fine_rms); color = col, lw = 3, marker = :circle, ms = 3, label = lbl)
end
hline!(pB, [1.0]; color = :black, ls = :dot, label = "")
fig = plot(pA, pB, pC; layout = (1, 3), size = (1800, 580), dpi = 200, left_margin = 14Plots.mm, bottom_margin = 10Plots.mm, right_margin = 4Plots.mm)
mkpath(joinpath(@__DIR__, "figures"))
savefig(fig, joinpath(@__DIR__, "figures", "density_ratio_consistency.png"))

# console digest
for c in cfgs
    m = M[key(:varying, :ekf, c)]
    @printf("varying EKF %-28s NEES %s | RMS %s\n", cfg_label(c), join([@sprintf("%.3g±%.2g", a, b) for (a, b, _) in m.coarse_nees], " "), join([@sprintf("%.3g", a) for (a, _, _) in m.coarse_rms], " "))
end
@printf("total wall time: %.1f s\n", time() - t_start)
