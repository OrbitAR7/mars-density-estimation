# ---------------------------------------------------------------------------
# Monte Carlo driver and metrics
# ---------------------------------------------------------------------------
const LEADS = 0:150            # lead times in the error tables [s]

"Relative peak-prediction error matrix [lead+1, run] for given filter outputs."
function rel_errors(outs::Vector{FiltOut}, passes::Vector{Pass}; target = :peak)
    E = fill(NaN, length(LEADS), length(passes))
    for (j, (o, p)) in enumerate(zip(outs, passes))
        ns = length(p.lead)
        tgt = target === :peak ? p.qpeak : p.qperi
        for n in LEADS
            i = ns - n                      # lead[i] == n
            E[n+1, j] = predicted_peak(o.c[i], p) / tgt - 1
        end
    end
    return E
end

rms_by_lead(E) = [sqrt(mean(abs2, @view E[i, :])) for i in 1:size(E, 1)]
p90_by_lead(E) = [quantile(abs.(@view E[i, :]), 0.9) for i in 1:size(E, 1)]

"Baseline errors (lead independent): nominal k = 1, and persistence of the previous pass's bias (corr 0.7, assumed)."
function baseline_errors(passes::Vector{Pass}, draws::Vector{Draw}; ρ = 0.7, σb = 0.2, target = :peak)
    tg(p) = target === :peak ? p.qpeak : p.qperi
    en = [0.5 * rho_nom(p.hp) * p.Vp^3 / tg(p) - 1 for p in passes]
    ep = map(zip(passes, draws)) do (p, d)
        lbprev = ρ * d.lb + sqrt(1 - ρ^2) * σb * d.xi
        predicted_peak(lbprev, p) / tg(p) - 1
    end
    return en, ep
end

rms(v) = sqrt(mean(abs2, v))

"""
Lead time [s] at which the RMS error first falls below `thr` when scanning from 150 s down to 0 s.
Returns (first, sustained): `first` = largest lead with rms < thr (NaN if never); `sustained` = largest lead
such that rms < thr at every lead below it (NaN if rms at 0 s is already above thr).
"""
function lead_to_threshold(r::Vector{Float64}, thr = 0.1)
    idx = findlast(<(thr), r)                     # largest lead index with rms < thr
    first_ = idx === nothing ? NaN : Float64(LEADS[idx])
    j = findfirst(≥(thr), r)                      # smallest lead with rms >= thr
    sustained = j === nothing ? Float64(LEADS[end]) : (j == 1 ? NaN : Float64(LEADS[j-1]))
    return first_, sustained
end

"Make passes and draws for seeds with the given wave configuration."
function make_passes(hp, seeds; σa = 0.0, La = 100.0, σeps = 0.1, spec = :ou)
    draws = [draw(s; σeps) for s in seeds]
    passes = [simulate(make_truth(hp, d; σa, La, spec)) for d in draws]
    return passes, draws
end

"All filter outputs for a set of passes."
function run_all_filters(kind, passes, draws, σacc; q, bias = 0.0, mode = :time, qh = 0.0)
    [run_filter(kind, p, d.w, σacc; q, bias, mode, qh) for (p, d) in zip(passes, draws)]
end

"RMS rel. error at `lead` of a tuning candidate."
function tuning_objective(kind, passes, draws, σacc, q; lead = 60, target = :peri)
    outs = run_all_filters(kind, passes, draws, σacc; q)
    E = rel_errors(outs, passes; target)
    return rms(@view E[lead+1, :])
end

"""
NEES per run (vector over samples) and the 10 s lead bin of each sample, for use with
`monte_carlo_consistency`. `what` = :scalar (log k at current altitude), :c (two-state c),
:cg (two-state [c, g], dof 2).
"""
function nees_series(outs::Vector{FiltOut}, passes::Vector{Pass}, what::Symbol)
    runs = Vector{Vector{Float64}}(); bins = Vector{Vector{Int}}()
    for (o, p) in zip(outs, passes)
        ns = length(p.lead)
        v = zeros(ns)
        for i in 1:ns
            if what === :scalar
                lk = p.c_true[i] + p.eps * (p.h[i] - p.hp) / H_SCALE
                v[i] = nees(SVector(lk), SVector(o.c[i]), SMatrix{1,1}(o.Pcc[i]))
            elseif what === :c
                v[i] = nees(SVector(p.c_true[i]), SVector(o.c[i]), SMatrix{1,1}(o.Pcc[i]))
            else
                v[i] = nees(SVector(p.c_true[i], p.eps / H_SCALE), SVector(o.c[i], o.g[i]),
                            SMatrix{2,2}(o.Pcc[i], o.Pcg[i], o.Pcg[i], o.Pgg[i]))
            end
        end
        push!(runs, v); push!(bins, [fld(l, 10) + 1 for l in p.lead])
    end
    return runs, bins
end

# ---------------------------------------------------------------------------
# Process-noise tuning (once, on a seed set disjoint from the evaluation seeds)
# ---------------------------------------------------------------------------
const EVAL_SEEDS = 1:300
const TUNE_SEEDS = 10001:10100
const TUNE_QT = [1e-7, 3e-7, 1e-6, 3e-6, 1e-5, 3e-5, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2]   # 1/s
const TUNE_QG = [1e-17, 1e-16, 1e-15, 1e-14, 1e-13, 1e-12]                # 1/(m^2 s)

"""
Grid search of the random-walk process noise: minimise the RMS relative error of the predicted heat rate at
periapsis at `lead` s (default 60) at sigma_acc = 1e-4, on `seeds` (disjoint from the evaluation seeds), for the
given truth (default: first-order waves sigma_a = 0.15, L_a = 100 km; pass `σa = 0.0` for the no-wave tuning).
`target = :peri` scores against the heat rate at the periapsis event (what the filter estimates);
`:peak` against the maximum along the pass. Returns (q_t, q_c, q_g, grids) with grids a NamedTuple.
"""
function tune_q(hp; σacc = 1e-4, lead = 60, target = :peri, σa = 0.15, La = 100.0, seeds = TUNE_SEEDS)
    passes, draws = make_passes(hp, seeds; σa, La)
    obj(kind, q, t) = tuning_objective(kind, passes, draws, σacc, q; lead, target = t)
    gs = Dict(t => [obj(:scalar, (qt,), t) for qt in TUNE_QT] for t in (:peri, :peak))
    gt = Dict(t => [obj(:two, (qc, qg), t) for qc in TUNE_QT, qg in TUNE_QG] for t in (:peri, :peak))
    qt = TUNE_QT[argmin(gs[target])]
    I = argmin(gt[target])
    return qt, TUNE_QT[I[1]], TUNE_QG[I[2]], (; scalar = gs, two = gt)
end
const NOWAVE_SEEDS = 40001:40100

"Pass-maximum excess over the periapsis value: q_peak / q_peri - 1 (mean, median, P90, max, fraction of runs with the peak after periapsis)."
function peak_excess_stats(passes)
    r = [p.qpeak / p.qperi - 1 for p in passes]
    return (mean = mean(r), median = median(r), p90 = quantile(r, 0.9), max = maximum(r), min = minimum(r),
            after = mean([p.tpeak > 0 for p in passes]))
end

"""
Bayes-optimal (Gaussian-process) error of predicting log k at periapsis from the inbound accelerometer data,
for a truth with known wave statistics (sigma_a, L_a, spectrum), unknown bias lb ~ N(0, sigma_b^2), unknown
scale-height error eps ~ N(0, sigma_e^2) and noisy data. Data: y_i = lb + eps u_i + sigma_a z(s_i) + n_i with
n_i ~ N(0, (sigma_acc / a_nom_i)^2) (log-acceleration noise, linearised) on the nominal track; target
t = lb + sigma_a z(s_p). Returns the posterior standard deviation of t at each lead in `leads` (a lower bound
for the RMS log error of any predictor that does not know the wave realisation). Computed by Gaussian-process
regression; the Matern-3/2 kernel is an option.
"""
function bayes_bound(nom::Pass, σacc, La; spec = :ou, σa = 0.15, σb = 0.2, σe = 0.1, leads = 0:150)
    ns = length(nom.lead)
    s = nom.s ./ 1e3; sp = nom.sp / 1e3; u = (nom.h .- nom.hp) ./ H_SCALE
    R = (σacc ./ nom.a_true) .^ 2
    ker(Δ) = spec === :ou ? exp(-abs(Δ) / La) : (λ = 2 / La; (1 + λ * abs(Δ)) * exp(-λ * abs(Δ)))
    out = Float64[]
    for n in leads
        idx = 1:(ns-n)
        K = [σb^2 + σe^2 * u[i] * u[j] + σa^2 * ker(s[i] - s[j]) for i in idx, j in idx] + Diagonal(R[idx])
        k = [σb^2 + σa^2 * ker(s[i] - sp) for i in idx]
        push!(out, sqrt(max(σb^2 + σa^2 - k' * (Symmetric(K) \ k), 0.0)))
    end
    return out
end
