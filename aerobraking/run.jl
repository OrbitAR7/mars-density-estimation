# Reproduces everything:  DYLD_LIBRARY_PATH=/opt/homebrew/opt/openssl@3/lib julia --project=. run.jl
ENV["GKSwstype"] = "100"
using Printf, Statistics, LinearAlgebra, StaticArrays, Plots
using EstimationToolkit: monte_carlo_consistency, chisq_mean_bounds
include(joinpath(@__DIR__, "src", "AeroBrake.jl"))
const AB = AeroBrake
const H = AB.H_SCALE
t_start = time()

# ---- configuration ------------------------------------------------------------------------
const SIG_ACC = [1e-5, 3e-5, 1e-4, 3e-4, 1e-3]
const CFGS = [(:off, 0.0, NaN), (:L50, 0.15, 50.0), (:L100, 0.15, 100.0), (:L300, 0.15, 300.0)]
cname(c) = c[1] === :off ? "no waves" : @sprintf("waves L=%g km", c[3])
const KINDS = (:scalar, :two)
kname(k) = k === :scalar ? "scalar" : "two-state"
const SA_MAIN = 1e-4
const BIAS = 1e-5
const REPORT_LEADS = [120, 90, 60, 30, 15, 5, 1]
fmtp(x) = isnan(x) ? "n/a" : @sprintf("%.1f%%", 100x)
fmtl(x) = isnan(x) ? "never" : (x >= 150 ? ">=150" : @sprintf("%d", x))

# ---- periapsis and nominal pass --------------------------------------------------------------
hp, nom = AB.solve_periapsis(0.15)
ns_nom = length(nom.lead)
idx(n) = ns_nom - n                      # sample index of lead n in the nominal pass
@printf("periapsis altitude %.3f km, nominal peak %.5f W/cm2, tp = %.2f s\n", hp / 1e3, nom.qpeak * 1e-4, nom.tp)
hnom(n) = nom.h[idx(n)]
snom_to_peak(n) = (nom.sp - nom.s[idx(n)]) / 1e3     # km along track to periapsis

# ---- tuning (separate seeds) -------------------------------------------------------------------
println("tuning ...")
qt, qc, qg, grids = AB.tune_q(hp; lead = 60, target = :peri)
qt_pk, qc_pk, qg_pk, _ = AB.tune_q(hp; lead = 60, target = :peak)
qt15, qc15, qg15, grids15 = AB.tune_q(hp; lead = 15, target = :peri)
@printf("tuned: q_t = %g, q_c = %g, q_g = %g (peak-target would pick %g, %g, %g; 15 s lead picks %g, %g, %g)\n",
        qt, qc, qg, qt_pk, qc_pk, qg_pk, qt15, qc15, qg15)
qof(kind) = kind === :scalar ? (qt,) : (qc, qg)
# separate no-wave tuning (disjoint seeds, same objective), used for the no-wave results in addition to the waves-tuned Q
qt0, qc0, qg0, grids0 = AB.tune_q(hp; lead = 60, target = :peri, σa = 0.0, seeds = AB.NOWAVE_SEEDS)
@printf("no-wave tuned: q_t = %g, q_c = %g, q_g = %g\n", qt0, qc0, qg0)
qof0(kind) = kind === :scalar ? (qt0,) : (qc0, qg0)

# ---- truth sets ---------------------------------------------------------------------------------
println("truth ...")
PASSES = Dict{Symbol,Vector{AB.Pass}}(); DRAWS = Dict{Symbol,Vector{AB.Draw}}()
for c in CFGS
    PASSES[c[1]], DRAWS[c[1]] = AB.make_passes(hp, AB.EVAL_SEEDS; σa = c[2], La = isnan(c[3]) ? 100.0 : c[3])
end
PASSES_M = Dict{Symbol,Vector{AB.Pass}}()       # Matern-3/2 waves, same draws (common random numbers)
for c in CFGS[2:4]
    PASSES_M[c[1]], _ = AB.make_passes(hp, AB.EVAL_SEEDS; σa = c[2], La = c[3], spec = :m32)
end
hperi_shift = [mean(p.hperi - hp for p in PASSES[c[1]]) for c in CFGS]
smax = maximum(p.s_end for c in CFGS for p in PASSES[c[1]]) / 1e3
@printf("max along-track length %.0f km (z grid %d km)\n", smax, AB.NZ)

# ---- main Monte Carlo ----------------------------------------------------------------------------
println("Monte Carlo ...")
struct Res
    Epk::Matrix{Float64}; Epe::Matrix{Float64}
    rms_pk::Vector{Float64}; p90_pk::Vector{Float64}; rms_pe::Vector{Float64}; p90_pe::Vector{Float64}
end
function evaluate(cfg, kind, σacc; bias = 0.0, q = qof(kind), spec = :ou)
    P = spec === :ou ? PASSES[cfg[1]] : PASSES_M[cfg[1]]
    outs = AB.run_all_filters(kind, P, DRAWS[cfg[1]], σacc; q, bias)
    Epk = AB.rel_errors(outs, P; target = :peak)
    Epe = AB.rel_errors(outs, P; target = :peri)
    return Res(Epk, Epe, AB.rms_by_lead(Epk), AB.p90_by_lead(Epk), AB.rms_by_lead(Epe), AB.p90_by_lead(Epe)), outs
end
R = Dict{Tuple{Symbol,Symbol,Float64},Res}()
OUTS = Dict{Tuple{Symbol,Symbol,Float64},Vector{AB.FiltOut}}()
for c in CFGS, k in KINDS, s in SIG_ACC
    R[(c[1], k, s)], OUTS[(c[1], k, s)] = evaluate(c, k, s)
end
LT = Dict(key => (AB.lead_to_threshold(r.rms_pk), AB.lead_to_threshold(r.rms_pe)) for (key, r) in R)

# ---- Matern-3/2 spectrum sensitivity (waves on) and no-wave results with no-wave-tuned Q -------------------------
RM = Dict{Tuple{Symbol,Symbol,Float64},Res}(); LTM = Dict{Tuple{Symbol,Symbol,Float64},Any}()
for c in CFGS[2:4], k in KINDS, s in (c[1] === :L100 ? SIG_ACC : [SA_MAIN])
    RM[(c[1], k, s)], _ = evaluate(c, k, s; spec = :m32)
    LTM[(c[1], k, s)] = (AB.lead_to_threshold(RM[(c[1], k, s)].rms_pk), AB.lead_to_threshold(RM[(c[1], k, s)].rms_pe))
end
R0 = Dict{Tuple{Symbol,Float64},Res}(); LT0 = Dict{Tuple{Symbol,Float64},Any}()
for k in KINDS, s in SIG_ACC
    R0[(k, s)], _ = evaluate(CFGS[1], k, s; q = qof0(k))
    LT0[(k, s)] = AB.lead_to_threshold(R0[(k, s)].rms_pe)
end
# pass-maximum excess over the periapsis value
PKX = Dict((sp, c[1]) => AB.peak_excess_stats(sp === :ou ? PASSES[c[1]] : PASSES_M[c[1]]) for c in CFGS[2:4], sp in (:ou, :m32))
vp3_spread = std([p.Vp^3 for p in PASSES[:L100]]) / mean([p.Vp^3 for p in PASSES[:L100]])
# Bayes bound (posterior sd of log k at periapsis; known wave statistics, unknown bias and eps, noisy data)
println("Bayes bound ...")
BB = Dict((sp, c[1]) => AB.bayes_bound(nom, SA_MAIN, c[3]; spec = sp, leads = AB.LEADS) for c in CFGS[2:4], sp in (:ou, :m32))
BBLEAD = Dict{Tuple{Symbol,Float64},Float64}()      # (cfg, sigma_acc) => lead to 10% posterior sd, first-order waves
for c in CFGS[2:4], s in SIG_ACC
    b = AB.bayes_bound(nom, s, c[3]; leads = 0:60)
    i = findlast(<(0.1), b)
    BBLEAD[(c[1], s)] = i === nothing ? NaN : Float64(i - 1)
end

# ---- baselines ---------------------------------------------------------------------------------------
BASE = Dict(c[1] => AB.baseline_errors(PASSES[c[1]], DRAWS[c[1]]) for c in CFGS)
BASEP = Dict(c[1] => AB.baseline_errors(PASSES[c[1]], DRAWS[c[1]]; target = :peri) for c in CFGS)

# ---- bias sensitivity ---------------------------------------------------------------------------
RB = Dict{Tuple{Symbol,Symbol},Res}()
for c in (CFGS[1], CFGS[3]), k in KINDS
    RB[(c[1], k)], _ = evaluate(c, k, SA_MAIN; bias = BIAS)
end

# ---- sensitivity: tuned at 15 s lead ------------------------------------------------------------------
R15 = Dict{Tuple{Symbol,Symbol},Res}()
for c in (CFGS[1], CFGS[3]), k in KINDS
    R15[(c[1], k)], _ = evaluate(c, k, SA_MAIN; q = k === :scalar ? (qt15,) : (qc15, qg15))
end

# ---- NEES with monte_carlo_consistency ---------------------------------------------------------------
NEES = Dict{Tuple{Symbol,Symbol},Any}()
for c in (CFGS[1], CFGS[3])
    for (what, kind, dof) in ((:scalar, :scalar, 1), (:c, :two, 1), (:cg, :two, 2))
        runs, bins = AB.nees_series(OUTS[(c[1], kind, SA_MAIN)], PASSES[c[1]], what)
        NEES[(c[1], what)] = monte_carlo_consistency(runs, bins, dof; nbins = 20)
    end
end
# altitude-scaled process noise: q_h chosen so that q_h |hdot| = q_t at 60 s lead (not tuned separately)
hd60 = abs(nom.hdot[idx(60)])
qh = qt / hd60
NEES_ALT = Dict{Symbol,Any}(); R_ALT = Dict{Symbol,Res}()
for c in (CFGS[1], CFGS[3])
    outs = AB.run_all_filters(:scalar, PASSES[c[1]], DRAWS[c[1]], SA_MAIN; q = (qt,), mode = :altitude, qh)
    runs, bins = AB.nees_series(outs, PASSES[c[1]], :scalar)
    NEES_ALT[c[1]] = monte_carlo_consistency(runs, bins, 1; nbins = 20)
    Epk = AB.rel_errors(outs, PASSES[c[1]]; target = :peak); Epe = AB.rel_errors(outs, PASSES[c[1]]; target = :peri)
    R_ALT[c[1]] = Res(Epk, Epe, AB.rms_by_lead(Epk), AB.p90_by_lead(Epk), AB.rms_by_lead(Epe), AB.p90_by_lead(Epe))
end

# ---- oracle (knows z up to the current s) and analytic curves ------------------------------------------------
function oracle_errors(passes; target = :peri)
    E = zeros(length(AB.LEADS), length(passes))
    for (j, p) in enumerate(passes)
        ns = length(p.lead)
        for n in AB.LEADS
            i = ns - n
            Δs = (p.sp - p.s[i]) / 1e3
            ĉ = p.lb + exp(-Δs / p.La) * (p.c_true[i] - p.lb)
            tgt = target === :peri ? p.qperi : p.qpeak
            E[n+1, j] = AB.predicted_peak(ĉ, p) / tgt - 1
        end
    end
    return E
end
wave_floor(Δs_km, σa, La) = σa * sqrt(max(1 - exp(-2 * max(Δs_km, 0.0) / La), 0.0))
scale_height_curve(n; σeps = 0.1) = σeps * (hnom(n) - hp) / H
function analytic_oracle_rms(passes)       # exact-formula average over the runs' own Δs
    return [sqrt(mean(wave_floor((p.sp - p.s[length(p.lead)-n]) / 1e3, p.σa, p.La)^2 for p in passes)) for n in AB.LEADS]
end
ORC = Dict(c[1] => (AB.rms_by_lead(oracle_errors(PASSES[c[1]]; target = :peri)),
                    AB.rms_by_lead(oracle_errors(PASSES[c[1]]; target = :peak))) for c in CFGS[2:4])
ORC_AN = Dict(c[1] => analytic_oracle_rms(PASSES[c[1]]) for c in CFGS[2:4])
# wave-floor-implied lead time to 10 %: smallest-lead scan of the analytic floor on the nominal track
function floor_lead(La; thr = 0.1, σa = 0.15)
    ls = [n for n in AB.LEADS if wave_floor(snom_to_peak(n), σa, La) < thr]
    return isempty(ls) ? 0.0 : Float64(maximum(ls))
end
# single-sample SNR = 1 altitude (nominal a(h) = sigma_acc) by log interpolation on the 1 Hz nominal profile
function snr1(σ)
    for i in 1:ns_nom-1
        if nom.a_true[i] < σ <= nom.a_true[i+1]
            f = (log(σ) - log(nom.a_true[i])) / (log(nom.a_true[i+1]) - log(nom.a_true[i]))
            return nom.h[i] + f * (nom.h[i+1] - nom.h[i]), Float64(nom.lead[i] - f)
        end
    end
    return NaN, NaN
end

wall_mc = time() - t_start
include(joinpath(@__DIR__, "report.jl"))
@printf("total wall time %.1f s\n", time() - t_start)
