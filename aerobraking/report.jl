# Figure and summary.md (included by run.jl; uses its variables)
mkpath(joinpath(@__DIR__, "figures")); mkpath(joinpath(@__DIR__, "results"))
leads = collect(AB.LEADS)

# ---------------------------------------------------------------------------------------------
# Figure
# ---------------------------------------------------------------------------------------------
default(fontfamily = "Helvetica", guidefontsize = 10, tickfontsize = 9, legendfontsize = 7, titlefontsize = 11, dpi = 200)
tickleads = [150, 120, 90, 60, 30, 0]
ticklabs = [@sprintf("%d s\n%.0f km", n, hnom(n) / 1e3) for n in tickleads]
cS, cT = :royalblue, :darkorange
pa = plot(; xlabel = "time before periapsis (tick labels: lead, nominal altitude)", ylabel = "RMS relative error of predicted peak heat rate",
          yscale = :log10, ylims = (4e-3, 3.0), xlims = (0, 160), xflip = true, xticks = (tickleads, ticklabs),
          legend = :outerright, title = "(a) sigma_acc = 1e-4, 300 runs; target = heat rate at periapsis; waves = first-order Gauss-Markov, L=100 km",
          left_margin = 12Plots.mm, bottom_margin = 12Plots.mm, yticks = ([0.01, 0.03, 0.1, 0.3, 1.0], ["1%", "3%", "10%", "30%", "100%"]))
off, w100 = :off, :L100
plot!(pa, leads, R[(off, :scalar, SA_MAIN)].rms_pe, c = cS, lw = 1.5, alpha = 0.55, label = "scalar EKF, no waves (waves-tuned Q)")
plot!(pa, leads, R[(w100, :scalar, SA_MAIN)].rms_pe, c = cS, lw = 2.5, label = "scalar EKF, waves L=100 km")
plot!(pa, leads, R[(off, :two, SA_MAIN)].rms_pe, c = cT, lw = 1.5, alpha = 0.55, label = "two-state EKF, no waves (waves-tuned Q)")
plot!(pa, leads, R0[(:two, SA_MAIN)].rms_pe, c = cT, lw = 1.5, ls = :dashdot, alpha = 0.55, label = "two-state EKF, no waves (no-wave-tuned Q)")
plot!(pa, leads, R[(w100, :two, SA_MAIN)].rms_pe, c = cT, lw = 2.5, label = "two-state EKF, waves L=100 km")
plot!(pa, leads, RM[(w100, :two, SA_MAIN)].rms_pe, c = cT, lw = 1.0, ls = :dot, label = "two-state EKF, Matern-3/2 waves L=100 km")
plot!(pa, leads, [scale_height_curve(n) for n in leads], c = :black, lw = 1.5, ls = :dash, label = "analytic: 10% x (h-h_p)/H  (scalar)")
plot!(pa, leads, BB[(:ou, :L100)], c = :seagreen, lw = 1.8, ls = :dash, label = "Bayes bound (knows the truth's wave statistics)")
plot!(pa, leads, ORC[:L100][1], c = :seagreen, lw = 1.0, ls = :dot, label = "oracle: knows the orbit bias exactly (and z up to now)")
hline!(pa, [AB.rms(BASEP[:L100][1])], c = :gray, lw = 1.5, ls = :dashdot, label = "baseline: nominal k=1 (waves on)")
hline!(pa, [AB.rms(BASEP[:L100][2])], c = :purple, lw = 1.5, ls = :dashdot, label = "persistence (assumes 0.7 pass-to-pass correlation)")
hs1, ls1 = snr1(SA_MAIN)
vline!(pa, [ls1], c = :red, lw = 1, ls = :dot, label = @sprintf("single-sample SNR = 1, %.0f km", hs1 / 1e3))

pb = plot(; xlabel = "accelerometer noise sigma_acc [m/s^2] (1 Hz, 1-sigma)", ylabel = "lead time to 10% RMS error [s]",
          xscale = :log10, ylims = (-4, 160), xticks = ([1e-5, 1e-4, 1e-3], ["1e-5", "1e-4", "1e-3"]), legend = :topright, legendfontsize = 6,
          title = "(b) two-state EKF; target = heat rate at periapsis", bottom_margin = 12Plots.mm, left_margin = 10Plots.mm)
cols = Dict(:off => :black, :L50 => :firebrick, :L100 => :darkorange, :L300 => :royalblue)
for c in CFGS
    if c[1] === :off
        ys = [(v = LT0[(:two, s)][1]; isnan(v) ? 0.0 : v) for s in SIG_ACC]
        plot!(pb, SIG_ACC, ys, c = :black, lw = 2, marker = :circle, ms = 4, label = "no waves (no-wave-tuned Q)")
    else
        ys = [(v = LT[(c[1], :two, s)][2][1]; isnan(v) ? 0.0 : v) for s in SIG_ACC]
        plot!(pb, SIG_ACC, ys, c = cols[c[1]], lw = 2, marker = :circle, ms = 4, label = @sprintf("waves L=%g km (first-order GM)", c[3]))
        ym = [(v = LTM[(c[1], :two, s)][2][1]; isnan(v) ? 0.0 : v) for s in (c[1] === :L100 ? SIG_ACC : [SA_MAIN])]
        plot!(pb, c[1] === :L100 ? SIG_ACC : [SA_MAIN], ym, c = cols[c[1]], lw = 1, ls = :dot, marker = :square, ms = 3, label = @sprintf("  same, Matern-3/2, L=%g km", c[3]))
        plot!(pb, SIG_ACC, [(v = BBLEAD[(c[1], s)]; isnan(v) ? 0.0 : v) for s in SIG_ACC], c = cols[c[1]], lw = 1.2, ls = :dash, label = @sprintf("  Bayes bound, L=%g km", c[3]))
    end
end
fig = plot(pa, pb, layout = grid(1, 2, widths = [0.66, 0.34]), size = (1900, 760), dpi = 200)
savefig(fig, joinpath(@__DIR__, "figures", "periapsis_prediction.png"))
println("figure written")

# ---------------------------------------------------------------------------------------------
# summary.md
# ---------------------------------------------------------------------------------------------
function tbl(io, header, rows)
    println(io, "| ", join(header, " | "), " |")
    println(io, "|", join(fill("---", length(header)), "|"), "|")
    for r in rows
        println(io, "| ", join(string.(r), " | "), " |")
    end
    println(io)
end
rmsat(r, n) = r[n+1]
g(x; d = 3) = isnan(x) ? "n/a" : @sprintf("%.*g", d, x)

open(joinpath(@__DIR__, "results", "summary.md"), "w") do io
    println(io, "# Results summary: predicting the peak heat rate of a Mars aerobraking pass\n")
    println(io, "Everything below is produced by `run.jl` (seeds: evaluation 1-300, tuning 10001-10100). All errors are relative errors of the predicted peak heat rate, predicted = 0.5 rho_nom(h_p) exp(c_hat) V_p^3. ")
    println(io, "**Two truth targets are reported.** *peak*: the actual maximum of 0.5 rho V^3 over the whole pass (this can occur after periapsis, where no inbound data can see it). *periapsis*: 0.5 rho V^3 at the periapsis event, which is what the filters actually estimate and what the analytic wave floor describes. With waves on the two differ systematically (see section 2).\n")
    @printf(io, "Periapsis altitude solved so the nominal uncontrolled peak is 0.15 W/cm^2: **h_p = %.3f km** (peak %.5f W/cm^2 = %.2fx the 0.1 W/cm^2 limit; periapsis speed %.1f m/s; periapsis at %.1f s after the 160 km interface). The actual periapsis of perturbed passes differs from h_p by a mean of %s m (no waves) to %s m (L=300 km); the prediction uses rho_nom(h_p).\n\n",
            hp / 1e3, nom.qpeak * 1e-4, nom.qpeak * 1e-4 / AB.Q_LIMIT, nom.Vp, nom.tp, g(hperi_shift[1]), g(hperi_shift[4]))
    println(io, "Heat rate model: q = 0.5 rho V^3 (free molecular, full accommodation, flat plate normal to flow), W/m^2 converted to W/cm^2. Filters start at the 160 km interface (the EKF weights low-SNR samples by their noise, so the earliest samples carry almost no information) and update at 1 Hz until periapsis.\n")

    println(io, "## 0. Limitations (read first)\n")
    println(io, "- The wave amplitude (0.15) and correlation scales (50, 100, 300 km), the bias and scale-height spreads, and the accelerometer noise range are illustrative assumptions, not fitted to flight data (provenance table, section 12). The wave-limited results depend on the wave spectrum: both a first-order Gauss-Markov and a Matern-3/2 process are reported (section 9); neither is a validated model of Mars gravity waves.")
    println(io, "- Panel temperature, not instantaneous heat rate, is the binding constraint in practice, and thermal lag smooths spikes lasting a few seconds. No thermal model, controller, panel actuation or margin is modelled here; the peak heat-rate error is a proxy.")
    println(io, "- The filter prior is N(0, 0.3^2) for log k (c) and does not use the previous pass's estimate.")
    @printf(io, "- The scalar tuning grid is flat within sampling resolution (RMS at 60 s varies by %.1f%% between q_t = 1e-6 and 3e-2, against a sampling resolution of about 7%% for 100 runs), so q_t is weakly identified. The waves-tuned Q is the main result; a separate no-wave tuning is reported in section 11.\n", 100 * (maximum(grids.scalar[:peri][3:end]) / minimum(grids.scalar[:peri][3:end]) - 1))
    @printf(io, "- The prediction uses the true periapsis speed of each run (nearly free information: the relative spread of V_p^3 across runs is %.1e).\n", vp3_spread)
    println(io, "- Position and velocity are exact and Cd*A is exact; a Cd error would be indistinguishable from a density error.\n")

    # --- 1 tuning
    println(io, "## 1. Process-noise tuning (tuning seeds 10001-10100, waves L=100 km, sigma_acc = 1e-4, objective = RMS error at 60 s lead)\n")
    println(io, "Tuning target: the heat rate **at the periapsis event** (what the filter estimates). The grid for the pass-maximum target is also given; it would have chosen q_t = $(qt_pk), q_c = $(qc_pk), q_g = $(qg_pk).\n")
    @printf(io, "**Chosen (frozen for every configuration): q_t = %g /s (scalar); q_c = %g /s, q_g = %g /(m^2 s) (two-state).** Grid minimum is interior for q_t and q_c. For q_g the objective is flat between 1e-17 and 1e-14 (ties; the first is taken), so g is effectively constant.\n\n", qt, qc, qg)
    println(io, "Scalar grid (RMS at 60 s lead, target = periapsis value | pass maximum):\n")
    tbl(io, ["q_t [1/s]", "RMS (periapsis)", "RMS (pass max)"], [[g(AB.TUNE_QT[i]), g(grids.scalar[:peri][i], d = 4), g(grids.scalar[:peak][i], d = 4)] for i in eachindex(AB.TUNE_QT)])
    println(io, "Two-state grid, RMS at 60 s lead vs. periapsis value (rows q_c [1/s], columns q_g [1/(m^2 s)]):\n")
    tbl(io, vcat(["q_c \\ q_g"], [g(x) for x in AB.TUNE_QG]),
        [vcat([g(AB.TUNE_QT[i])], [g(grids.two[:peri][i, j], d = 4) for j in eachindex(AB.TUNE_QG)]) for i in eachindex(AB.TUNE_QT)])
    @printf(io, "No-wave tuning (disjoint seeds %d-%d, no waves, sigma_acc = 1e-4, 60 s lead, vs periapsis value): q_t = %g, q_c = %g, q_g = %g (results in section 11).\n\n", first(AB.NOWAVE_SEEDS), last(AB.NOWAVE_SEEDS), qt0, qc0, qg0)
    @printf(io, "Sensitivity: tuning at 15 s lead instead gives q_t = %g, q_c = %g, q_g = %g; results with those values are in section 6.\n\n", qt15, qc15, qg15)
    @printf(io, "Statistical resolution of the tuning objective: 100 runs, so an RMS differs by about 7%% (1/sqrt(2N)) between seed sets; differences in the grid smaller than that are not significant.\n\n")

    # --- 2 expected vs obtained
    println(io, "## 2. Expected vs obtained (analytic estimates made before the runs, h_p near 111 km)\n")
    hs130 = hnom(118); hs120 = hnom(81)
    a0 = nom.a_true[end]
    σt20 = 20 / sqrt(2 * log(a0 / nom.a_true[idx(20)])); σt40 = 40 / sqrt(2 * log(a0 / nom.a_true[idx(40)]))
    sc_off(n, s) = rmsat(R[(:off, :scalar, s)].rms_pe, n); two_off(n, s) = rmsat(R[(:off, :two, s)].rms_pe, n)
    sc_w(n, s) = rmsat(R[(:L100, :scalar, s)].rms_pe, n); two_w(n, s) = rmsat(R[(:L100, :two, s)].rms_pe, n)
    rows = Any[
        ["altitude at 190 s before periapsis", "160 km", @sprintf("%.1f km", hnom(190) / 1e3), "ok"],
        ["altitude at 118 s", "130 km", @sprintf("%.1f km", hnom(118) / 1e3), "ok"],
        ["altitude at 81 s", "120 km", @sprintf("%.1f km", hnom(81) / 1e3), "ok"],
        ["periapsis speed", "about 4.66 km/s", @sprintf("%.3f km/s", nom.Vp / 1e3), "ok"],
        ["periapsis drag acceleration", "about 0.018 m/s^2", @sprintf("%.4f m/s^2", a0), "7% lower (within factor 2)"],
        ["Gaussian sigma of a(t)", "about 48 s", @sprintf("%.1f s (fit at 20 s), %.1f s (at 40 s)", σt20, σt40), "ok"],
        ["nominal peak heat rate", "0.15 to 0.16 W/cm^2", @sprintf("%.4f W/cm^2", nom.qpeak * 1e-4), "ok (by construction)"],
    ]
    for (σ, exp_) in zip((1e-5, 1e-4, 1e-3), ("144 km", "129 km", "115 km"))
        h_, l_ = snr1(σ)
        push!(rows, [@sprintf("single-sample SNR = 1 altitude, sigma_acc = %g", σ), exp_, @sprintf("%.1f km (%.0f s before periapsis)", h_ / 1e3, l_), "DISAGREES by about 14 km: a = sigma_acc here; the expected altitudes correspond to a = 10 sigma_acc (SNR 10)"])
    end
    f130 = scale_height_curve(118); f120 = scale_height_curve(81)
    push!(rows, ["scalar extrapolation error, 10% scale-height error, from 130 km", "about 30%",
                 @sprintf("formula %.1f%%; simulated RMS (no waves, sigma_acc 1e-5 / 1e-4): %.1f%% / %.1f%%", 100 * f130, 100sc_off(118, 1e-5), 100sc_off(118, 1e-4)), "obtained higher than the formula; see note"])
    push!(rows, ["scalar extrapolation error from 120 km", "about 14%",
                 @sprintf("formula %.1f%%; simulated RMS (no waves, 1e-5 / 1e-4): %.1f%% / %.1f%%", 100 * f120, 100sc_off(81, 1e-5), 100sc_off(81, 1e-4)), "obtained higher than the formula; see note"])
    push!(rows, ["two-state vs scalar, no waves (RMS ratio scalar/two-state at 118 s / 81 s, sigma_acc 1e-5)", "several times better",
                 @sprintf("%.1fx / %.1fx", sc_off(118, 1e-5) / two_off(118, 1e-5), sc_off(81, 1e-5) / two_off(81, 1e-5)), ""])
    push!(rows, ["same ratio at sigma_acc 1e-4", "", @sprintf("%.1fx / %.1fx", sc_off(118, 1e-4) / two_off(118, 1e-4), sc_off(81, 1e-4) / two_off(81, 1e-4)), ""])
    push!(rows, ["same ratio, waves L=100 km (sigma_acc 1e-5)", "less so",
                 @sprintf("%.2fx / %.2fx", sc_w(118, 1e-5) / two_w(118, 1e-5), sc_w(81, 1e-5) / two_w(81, 1e-5)), ""])
    fl1 = wave_floor(snom_to_peak(1), 0.15, 100.0)
    push!(rows, ["wave-limited error 1 s before the peak (sigma_a 0.15, L 100 km)", "4.6%",
                 @sprintf("formula with nominal track %.2f%%; oracle (knows z up to s) %.2f%%; two-state EKF at 1e-5: %.1f%%", 100 * fl1, 100 * ORC[:L100][1][2], 100 * two_w(1, 1e-5)), "oracle matches formula; EKF is also within about 0.1 percentage points at 1 s lead"])
    tbl(io, ["quantity", "expected", "obtained", "verdict"], rows)
    println(io, "Note on the scale-height rows: the simulated scalar RMS also contains the estimation noise of c and, for 1e-4, SNR~1 at 130 km. The formula line is the scale-height term alone. The two-state advantage on the scalar filter is measured against the periapsis value.\n")

    # --- 3 baselines
    println(io, "## 3. Baselines (no in-pass information), RMS and P90 of |relative error|\n")
    rows = Any[]
    for c in CFGS
        en, ep = BASE[c[1]]; enp, epp = BASEP[c[1]]
        push!(rows, [cname(c), fmtp(AB.rms(en)), fmtp(AB.rms(enp)), fmtp(AB.rms(ep)), fmtp(AB.rms(epp)), fmtp(quantile(abs.(ep), 0.9)), fmtp(quantile(abs.(epp), 0.9))])
    end
    tbl(io, ["truth", "nominal RMS (vs pass max)", "nominal RMS (vs periapsis)", "persistence RMS (vs max)", "persistence RMS (vs periapsis)", "persistence P90 (max)", "persistence P90 (periapsis)"], rows)
    println(io, "Persistence uses the previous pass's log(1+b_prev) = 0.7 log(1+b) + sqrt(1-0.49) * 0.2 xi (correlation 0.7 is **assumed**), applied without shrinkage. Errors are against the pass maximum.\n")

    # --- 4 oracle / floor
    println(io, "## 4. Wave floor check (oracle: knows the orbit bias exactly and z exactly up to the current along-track position)\n")
    rows = Any[]
    for c in CFGS[2:4], n in (1, 5, 15, 30, 60)
        push!(rows, [cname(c), n, @sprintf("%.1f km", snom_to_peak(n)), fmtp(wave_floor(snom_to_peak(n), 0.15, c[3])),
                     fmtp(ORC_AN[c[1]][n+1]), fmtp(ORC[c[1]][1][n+1]), fmtp(ORC[c[1]][2][n+1])])
    end
    tbl(io, ["truth", "lead [s]", "along-track to periapsis", "formula (nominal track)", "formula averaged over runs", "oracle vs periapsis value", "oracle vs pass maximum"], rows)
    println(io, "The formula describes the error in predicting log k at a fixed along-track point. The pass maximum is a selection over the whole pass (and can be outbound), so even a perfect oracle has a lead-independent shortfall against it; that is why the 'vs pass maximum' column does not go to zero.\n")

    # --- 5 main tables
    println(io, "## 5. Every configuration (300 runs each; same truth draws and accelerometer-noise draws for both filters and all sigma_acc)\n")
    for (tgt, title, k) in ((:pe, "target = heat rate at the periapsis event", 2), (:pk, "target = maximum over the pass", 1))
        println(io, "### $title\n")
        rows = Any[]
        for c in CFGS, kd in KINDS, s in SIG_ACC
            r = R[(c[1], kd, s)]
            rr = tgt === :pe ? r.rms_pe : r.rms_pk; pp = tgt === :pe ? r.p90_pe : r.p90_pk
            lt = LT[(c[1], kd, s)][k]
            push!(rows, vcat([cname(c), kname(kd), g(s)], [fmtp(rmsat(rr, n)) for n in REPORT_LEADS],
                             [fmtp(rmsat(pp, 60)), fmtp(rmsat(pp, 30)), fmtl(lt[1]), fmtl(lt[2])]))
        end
        tbl(io, vcat(["truth", "filter", "sigma_acc"], ["RMS@$(n)s" for n in REPORT_LEADS], ["P90@60s", "P90@30s", "lead to 10% (first)", "lead to 10% (sustained)"]), rows)
    end
    println(io, "'first' = largest lead (scanning 150 s down to 0 s) at which RMS < 10%; 'sustained' = largest lead such that RMS < 10% at every shorter lead. '>=150' means already below 10% at 150 s; 'never' means not below 10% at any lead.\n")
    println(io, "Compact lead-time-to-10% table (target = periapsis value; the pass-maximum version is in section 5):\n")
    rows = Any[]
    for c in CFGS, kd in KINDS
        push!(rows, vcat([cname(c), kname(kd)], [fmtl(LT[(c[1], kd, s)][2][1]) for s in SIG_ACC]))
    end
    tbl(io, vcat(["truth", "filter"], ["sigma_acc=$(g(s))" for s in SIG_ACC]), rows)
    println(io, "Wave-floor-implied lead (analytic floor = 10%, nominal track): " * join([@sprintf("L=%g km: %.0f s", c[3], floor_lead(c[3])) for c in CFGS[2:4]], "; ") * ".\n")

    # --- 6 bias
    println(io, "## 6. Sensitivity cases\n")
    println(io, "### Accelerometer bias 1e-5 m/s^2, unknown to the filter, sigma_acc = 1e-4 (RMS, target = periapsis value; cells show no bias / bias)\n")
    rows = Any[]
    for c in (CFGS[1], CFGS[3]), kd in KINDS
        b = RB[(c[1], kd)]; r0 = R[(c[1], kd, SA_MAIN)]
        push!(rows, [cname(c), kname(kd), @sprintf("%s / %s", fmtp(rmsat(r0.rms_pe, 60)), fmtp(rmsat(b.rms_pe, 60))),
                     @sprintf("%s / %s", fmtp(rmsat(r0.rms_pe, 30)), fmtp(rmsat(b.rms_pe, 30))),
                     @sprintf("%s / %s", fmtp(rmsat(r0.rms_pe, 5)), fmtp(rmsat(b.rms_pe, 5))),
                     @sprintf("%s / %s", fmtp(rmsat(r0.rms_pk, 30)), fmtp(rmsat(b.rms_pk, 30)))])
    end
    tbl(io, ["truth", "filter", "RMS@60 s (no bias / bias)", "RMS@30 s", "RMS@5 s", "RMS@30 s vs pass max"], rows)
    println(io, "Bias 1e-5 m/s^2 is 0.06% of the periapsis acceleration; it acts as a density error of 1e-5/a(t) (10% at a = 1e-4, 144 km; 1% at a = 1e-3, 129 km; 0.06% at periapsis).\n")
    println(io, "### Tuned at 15 s lead instead of 60 s (sigma_acc = 1e-4, target = periapsis value)\n")
    rows = Any[]
    for c in (CFGS[1], CFGS[3]), kd in KINDS
        r = R15[(c[1], kd)]; r0 = R[(c[1], kd, SA_MAIN)]
        push!(rows, vcat([cname(c), kname(kd)], [@sprintf("%s / %s", fmtp(rmsat(r0.rms_pe, n)), fmtp(rmsat(r.rms_pe, n))) for n in (60, 30, 15, 5)]))
    end
    tbl(io, ["truth", "filter", "RMS@60 s (60-tuned / 15-tuned)", "@30 s", "@15 s", "@5 s"], rows)

    # --- 7 NEES
    println(io, "## 7. Consistency: run-averaged NEES in 10 s lead bins (`monte_carlo_consistency`, 95% chi-square bounds, 300 runs, sigma_acc = 1e-4)\n")
    b1 = chisq_mean_bounds(1, 300); b2 = chisq_mean_bounds(2, 300)
    @printf(io, "Bounds for a consistent filter: dof 1: [%.3f, %.3f]; dof 2: [%.3f, %.3f] (bin 190-200 s holds fewer runs, its own bounds are used for the marks). A trailing '-' marks a mean below its lower bound (under-confident), '+' above the upper bound (over-confident).\n\n", b1..., b2...)
    mark(c, i) = (m = c.mean[i]; isnan(m) ? "n/a" : @sprintf("%.2f%s", m, m < c.lower[i] ? "-" : (m > c.upper[i] ? "+" : "")))
    cols_ = [("scalar log k", :scalar, :off), ("scalar log k", :scalar, :L100), ("two-state c", :c, :off), ("two-state c", :c, :L100), ("two-state [c,g]", :cg, :off), ("two-state [c,g]", :cg, :L100)]
    hdr = vcat(["lead bin [s]"], ["$(a), $(b === :off ? "no waves" : "waves L=100")" for (a, _, b) in cols_], ["scalar alt-scaled Q, no waves", "scalar alt-scaled Q, waves"])
    rows = Any[]
    for i in 1:20
        push!(rows, vcat(["$(10(i-1))-$(10i)"], [mark(NEES[(b, w)], i) for (_, w, b) in cols_], [mark(NEES_ALT[:off], i), mark(NEES_ALT[:L100], i)]))
    end
    tbl(io, hdr, rows)
    frac(c) = c.fraction_inside
    @printf(io, "Fraction of bins inside the bounds (waves L=100): scalar %.2f, two-state c %.2f, two-state [c,g] %.2f, scalar alt-scaled Q %.2f. No waves: scalar %.2f, c %.2f, [c,g] %.2f, alt-scaled %.2f.\n\n",
            frac(NEES[(:L100, :scalar)]), frac(NEES[(:L100, :c)]), frac(NEES[(:L100, :cg)]), frac(NEES_ALT[:L100]),
            frac(NEES[(:off, :scalar)]), frac(NEES[(:off, :c)]), frac(NEES[(:off, :cg)]), frac(NEES_ALT[:off]))
    @printf(io, "Altitude-scaled process noise Q = q_h |hdot| dt with q_h = q_t / |hdot(60 s)| = %.3g /m (so the two filters have equal Q at 60 s lead; q_h was not tuned separately; |hdot| = %.0f m/s there). hdot is read from the known trajectory through a side channel (see API friction). Its RMS error vs. periapsis value at 60 | 30 | 5 s: no waves %s | %s | %s; waves %s | %s | %s.\n\n",
            qh, hd60, fmtp(rmsat(R_ALT[:off].rms_pe, 60)), fmtp(rmsat(R_ALT[:off].rms_pe, 30)), fmtp(rmsat(R_ALT[:off].rms_pe, 5)),
            fmtp(rmsat(R_ALT[:L100].rms_pe, 60)), fmtp(rmsat(R_ALT[:L100].rms_pe, 30)), fmtp(rmsat(R_ALT[:L100].rms_pe, 5)))

    # --- 9 spectrum
    println(io, "## 9. Wave-spectrum sensitivity: first-order Gauss-Markov (GM1) vs Matern-3/2 (M32)\n")
    println(io, "M32 = second-order Gauss-Markov, autocorrelation (1 + lam r) exp(-lam r). Mapping: same sigma_a = 0.15 and the same integral scale int_0^inf rho(r) dr = L_a, which gives lam = 2/L_a (GM1: rho = exp(-r/L_a), integral scale L_a). Same random draws for bias, eps and accelerometer noise; only the wave process differs. sigma_acc = 1e-4. 'lead' = lead time to 10% RMS (first below), vs periapsis value | vs pass maximum.\n")
    rows = Any[]
    for c in CFGS[2:4], kd in KINDS, (sp, RR, LL) in ((:GM1, R, LT), (:M32, RM, LTM))
        r = RR[(c[1], kd, SA_MAIN)]; lt = LL[(c[1], kd, SA_MAIN)]
        push!(rows, [@sprintf("L=%g km", c[3]), kname(kd), sp, fmtp(rmsat(r.rms_pe, 60)), fmtp(rmsat(r.rms_pe, 30)), fmtp(rmsat(r.rms_pk, 60)), fmtp(rmsat(r.rms_pk, 30)), @sprintf("%s | %s", fmtl(lt[2][1]), fmtl(lt[1][1]))])
    end
    tbl(io, ["L_a", "filter", "spectrum", "RMS@60 s (periapsis)", "RMS@30 s (periapsis)", "RMS@60 s (pass max)", "RMS@30 s (pass max)", "lead to 10% (periapsis | max)"], rows)
    println(io, "Full sigma_acc sweep, L_a = 100 km, two-state / scalar, lead to 10% (vs periapsis value; vs pass maximum in parentheses):\n")
    rows = Any[]
    for kd in KINDS, (sp, LL) in ((:GM1, LT), (:M32, LTM))
        push!(rows, vcat([kname(kd), sp], [@sprintf("%s (%s)", fmtl(LL[(:L100, kd, s)][2][1]), fmtl(LL[(:L100, kd, s)][1][1])) for s in SIG_ACC]))
    end
    tbl(io, vcat(["filter", "spectrum"], ["sigma_acc=$(g(s))" for s in SIG_ACC]), rows)
    println(io, "Bayes bound (posterior sd of log k at periapsis, section 10) by spectrum, sigma_acc = 1e-4: ")
    rows = Any[]
    for c in CFGS[2:4], sp in (:ou, :m32)
        b = BB[(sp, c[1])]
        push!(rows, [@sprintf("L=%g km", c[3]), sp === :ou ? "GM1" : "M32", [fmtp(b[n+1]) for n in (60, 30, 10, 5, 1)]...])
    end
    tbl(io, ["L_a", "spectrum", "@60 s", "@30 s", "@10 s", "@5 s", "@1 s"], rows)

    # --- 10 pass max + Bayes
    println(io, "## 10. Pass-maximum excess over the periapsis value, q_peak / q_peri - 1 (300 evaluation runs per row)\n")
    rows = Any[]
    for c in CFGS[2:4], sp in (:ou, :m32)
        st = PKX[(sp, c[1])]
        push!(rows, [@sprintf("L=%g km", c[3]), sp === :ou ? "GM1" : "M32", fmtp(st.mean), fmtp(st.median), fmtp(st.p90), fmtp(st.max), fmtp(st.min), @sprintf("%.0f%%", 100 * st.after)])
    end
    tbl(io, ["L_a", "spectrum", "mean", "median", "P90", "max", "min", "peak after periapsis"], rows)
    println(io, "The earlier note (a range of 2 to 48% and a mean of about 15%) was wrong: it came from an eyeballed 20-run scratch sample (seeds 1-20, L=100 km, which gives a mean of 17.3% and a range of 2.3% to 48.5%), not from the 300 evaluation runs, and it had no minimum of 0 because small samples rarely include a run whose peak sits at periapsis. The table above is the full evaluation set.\n")
    println(io, "## 11. No-wave results with no-wave-tuned Q (vs periapsis value; waves-tuned Q for comparison)\n")
    @printf(io, "No-wave tuned: q_t = %g /s; q_c = %g /s, q_g = %g /(m^2 s). Waves-tuned: q_t = %g, q_c = %g, q_g = %g.\n\n", qt0, qc0, qg0, qt, qc, qg)
    rows = Any[]
    for kd in KINDS, s in SIG_ACC
        a0 = R0[(kd, s)]; a1 = R[(:off, kd, s)]
        push!(rows, [kname(kd), g(s), fmtl(LT0[(kd, s)][1]), fmtl(LT[(:off, kd, s)][2][1]), fmtp(rmsat(a0.rms_pe, 60)), fmtp(rmsat(a1.rms_pe, 60)), fmtp(rmsat(a0.rms_pe, 30)), fmtp(rmsat(a1.rms_pe, 30))])
    end
    tbl(io, ["filter", "sigma_acc", "lead to 10% (no-wave Q)", "lead to 10% (waves Q)", "RMS@60 (no-wave Q)", "RMS@60 (waves Q)", "RMS@30 (no-wave Q)", "RMS@30 (waves Q)"], rows)
    println(io, "### Bayes bound vs filters, first-order waves, sigma_acc = 1e-4 (RMS vs periapsis value; Bayes bound is the posterior sd of log k, which approximates the relative error when small)\n")
    rows = Any[]
    for c in CFGS[2:4], n in (60, 30, 10)
        push!(rows, [@sprintf("L=%g km", c[3]), n, fmtp(BB[(:ou, c[1])][n+1]), fmtp(rmsat(R[(c[1], :two, SA_MAIN)].rms_pe, n)), fmtp(rmsat(R[(c[1], :scalar, SA_MAIN)].rms_pe, n)), fmtp(rmsat(ORC[c[1]][1], n))])
    end
    tbl(io, ["L_a", "lead [s]", "Bayes bound", "two-state EKF", "scalar EKF", "oracle (knows orbit bias exactly)"], rows)
    println(io, "The Bayes bound assumes the truth's wave statistics, sigma_a, L_a and the bias/eps priors are known and the data are the linearised log-acceleration on the nominal track; it is the best any predictor without the wave realisation can do under those assumptions.\n")
    println(io, "Lead time to 10% for the Bayes bound (first-order waves) by sigma_acc: " * join([@sprintf("L=%g km: %s", c[3], join([fmtl(BBLEAD[(c[1], s)]) for s in SIG_ACC], "/")) for c in CFGS[2:4]], "; ") * " s (sigma_acc 1e-5, 3e-5, 1e-4, 3e-4, 1e-3).\n")

    # --- 8 provenance
    println(io, "## 12. Parameter provenance\n")
    tbl(io, ["parameter", "value", "provenance"], [
        ["mu_Mars, R_Mars", "4.2828e13 m^3/s^2, 3396.2 km", "Odyssey-class aerobraking values"],
        ["nominal density", "8.748923e-7 kg/m^3 * exp((90 km - h)/6308.28 m)", "Odyssey-class aerobraking values"],
        ["mass, area, Cd", "461 kg, 11.03 m^2, 2.2 (constant)", "Odyssey-class aerobraking values"],
        ["atmosphere interface, apoapsis radius", "160 km, 28523.95 km", "Odyssey-class aerobraking values"],
        ["heat-rate limit", "0.1 W/cm^2", "Odyssey-class aerobraking values"],
        ["heat-rate formula", "0.5 rho V^3 (free molecular, flat plate normal to flow)", "assumed; the free-molecular (Schaaf-Chambre) heat rate approaches it at high speed ratio and 90 deg incidence"],
        ["target nominal peak / chosen h_p", @sprintf("0.15 W/cm^2 / %.3f km", hp / 1e3), "assumed (1.5x the limit); h_p solved here"],
        ["orbit-to-orbit bias sigma(log(1+b))", "0.2", "assumed"],
        ["scale-height error sigma(eps)", "0.10", "assumed"],
        ["wave amplitude sigma_a, correlation length L_a", "0.15; 50, 100, 300 km", "assumed"],
        ["wave spectrum", "first-order Gauss-Markov in along-track distance", "assumed; rougher than real gravity waves at short scales"],
        ["accelerometer noise sigma_acc", "1e-5 to 1e-3 m/s^2 at 1 Hz", "assumed sweep"],
        ["accelerometer bias (sensitivity case)", "1e-5 m/s^2", "assumed"],
        ["navigation", "position and velocity exact", "assumed"],
        ["filter prior", "c ~ N(0, 0.3^2), g ~ N(0, (0.15/H)^2)", "assumed"],
        ["process noise (main)", @sprintf("q_t=%g, q_c=%g, q_g=%g", qt, qc, qg), "tuned on seeds 10001-10100 (waves L=100 km)"],
        ["process noise (no-wave results)", @sprintf("q_t=%g, q_c=%g, q_g=%g", qt0, qc0, qg0), "tuned on seeds 40001-40100 (no waves)"],
        ["Matern-3/2 wave spectrum", "lam = 2/L_a, same sigma_a", "assumed; alternative to the first-order model"],
        ["persistence baseline correlation", "0.7", "assumed"],
        ["non-rotating planet, no winds, planar", "-", "assumed"],
    ])
    @printf(io, "\nWall time of `run.jl`: %.1f s.\n", time() - t_start)
end
println("summary written")
