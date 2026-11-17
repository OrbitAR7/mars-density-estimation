# ---------------------------------------------------------------------------
# Monte Carlo driver and metrics
# ---------------------------------------------------------------------------

const CHECKPOINTS = [40e3, 30e3, 20e3]
const BANDS = [(60e3, 40e3), (40e3, 20e3), (20e3, 10e3)]
const BIN_EDGES = collect(60e3:-5e3:10e3)           # 10 bins of 5 km
const ALT_Q = [1e-7, 3e-7, 1e-6, 3e-6, 1e-5, 3e-5]  # 1/m
const SIGMA_B = 0.10                                  # truth bias spread of the varying family

const CONFIGS = vcat([(:time, q) for q in Q_SWEEP], [(:altitude, q) for q in ALT_Q], [(:matched, 0.0)])

struct RunRecord
    nees_k::Vector{Float64}
    nees_x::Vector{Float64}
    nis::Vector{Float64}            # NaN at step 1 (no update there)
    khat::Vector{Float64}
    sk::Vector{Float64}
    ktrue::Vector{Float64}
    alt::Vector{Float64}            # true altitude at each step
    pred_none::Vector{Float64}      # signed downrange error [m] at each checkpoint, k = 1
    pred_adapt::Vector{Float64}     # k frozen at filter mean (floored at K_FLOOR)
    pred_corr::Vector{Float64}      # oracle-statistics correlation-aware predictor
    pred_oracle::Vector{Float64}    # true state at the same step, k = 1
end

"""Open-loop downrange [m] at the 10 km event from state x (4-vector) with density rho_of_h(h)."""
function predict_downrange(x4, rho_of_h, p::Vehicle)
    try
        xe, _ = fly_to_altitude(SVector{4,Float64}(x4), rho_of_h, p, H_DEPLOY; t_max = 800.0, rtol = 1e-9, atol = 1e-5)
        return downrange(xe)
    catch
        return NaN
    end
end

"""ORACLE-STATISTICS predictor: k_pred(h) = 1 + beta(h) (k_hat - 1), uses the truth model's statistics."""
function corr_rho(k̂, hc)
    sc = s_of_h(hc)
    return h -> begin
        β = (SIGMA_B^2 + sc * s_of_h(h) * exp(-abs(hc - h) / CORR_LEN)) / (SIGMA_B^2 + sc^2)
        max(1 + β * (k̂ - 1), K_FLOOR) * rho_nom(h)
    end
end

function run_filter(tr::TruthRun, kind::Symbol, mode::Symbol, param::Real, p::Vehicle; σa = SIGMA_ACC)
    n = length(tr)
    dyn = EntryDynamics(p, mode, param; σa)
    meas = PosVelMeasurement()
    filt = initial_filter(kind, tr.y[1])
    nk = fill(NaN, n); nx = fill(NaN, n); ni = fill(NaN, n)
    kh = zeros(n); sk = zeros(n)
    pn = fill(NaN, 3); pa = fill(NaN, 3); pc = fill(NaN, 3); po = fill(NaN, 3)
    done = falses(3)
    dr_truth = downrange(tr.x_event)
    for i in 1:n
        if i > 1
            set_state_hint!(dyn, state_estimate(filt))
            predict!(filt, dyn, nothing, MEAS_DT)
            update!(filt, meas, tr.y[i])
            ni[i] = nis(filt)
        end
        x̂ = state_estimate(filt)
        P = covariance(filt)
        xt5 = SVector(tr.x[i][1], tr.x[i][2], tr.x[i][3], tr.x[i][4], tr.kt[i])
        nx[i] = nees(xt5, x̂, P)
        nk[i] = nees(SVector(tr.kt[i]), SVector(x̂[5]), SMatrix{1,1}(P[5, 5]))
        kh[i] = x̂[5]; sk[i] = sqrt(P[5, 5])
        h_est = altitude(x̂)
        for (c, hc) in enumerate(CHECKPOINTS)
            if !done[c] && h_est <= hc
                done[c] = true
                x4 = SVector(x̂[1], x̂[2], x̂[3], x̂[4])
                kf = max(x̂[5], K_FLOOR)
                pn[c] = predict_downrange(x4, rho_nom, p) - dr_truth
                pa[c] = predict_downrange(x4, h -> kf * rho_nom(h), p) - dr_truth
                pc[c] = predict_downrange(x4, corr_rho(x̂[5], hc), p) - dr_truth
                po[c] = predict_downrange(tr.x[i], rho_nom, p) - dr_truth
            end
        end
    end
    return RunRecord(nk, nx, ni, kh, sk, tr.kt, [altitude(s) for s in tr.x], pn, pa, pc, po)
end

"""All configurations: Dict{(family, filter, mode, param) => Vector{RunRecord}}."""
function run_all(p::Vehicle; n = 200, seed = 2023, configs = CONFIGS, families = (:bias, :varying),
                 filters = (:ekf, :ukf), verbose = true)
    out = Dict{Tuple{Symbol,Symbol,Symbol,Float64},Vector{RunRecord}}()
    truth = Dict{Symbol,Vector{TruthRun}}()
    for fam in families
        t0 = time()
        truth[fam] = make_truth_set(fam, p; n, seed)
        verbose && @printf("truth %-8s: %d runs, %.1fs, steps/run %d..%d\n", fam, n, time() - t0,
                           minimum(length.(truth[fam])), maximum(length.(truth[fam])))
        for kind in filters, (mode, q) in configs
            t0 = time()
            out[(fam, kind, mode, Float64(q))] = [run_filter(tr, kind, mode, q, p) for tr in truth[fam]]
            verbose && @printf("  %-8s %s %-8s %-7g %.1fs\n", fam, kind, mode, q, time() - t0)
        end
    end
    return out, truth
end

# --- metrics ---------------------------------------------------------------

chi_bounds(dof, N; α = 0.05) = (quantile(Chisq(N * dof), α / 2) / N, quantile(Chisq(N * dof), 1 - α / 2) / N)

"""Run-averaged statistic versus time-since-start. Returns (mean_t, N_t)."""
function run_average(recs, field::Symbol)
    L = maximum(length(getfield(r, field)) for r in recs)
    s = zeros(L); c = zeros(Int, L)
    for r in recs
        v = getfield(r, field)
        for i in eachindex(v)
            isnan(v[i]) && continue
            s[i] += v[i]; c[i] += 1
        end
    end
    return s ./ max.(c, 1), c
end

const MIN_RUNS_ALIVE = 100

"""WEAK (steps within a run are autocorrelated): fraction of time steps whose run-average is in the chi-square band."""
function frac_in_bounds(recs, field::Symbol, dof)
    m, c = run_average(recs, field)
    idx = [i for i in eachindex(m) if c[i] >= MIN_RUNS_ALIVE]
    return count(i -> (b = chi_bounds(dof, c[i]); b[1] <= m[i] <= b[2]), idx) / length(idx)
end

pooled(recs, field) = (v = filter(!isnan, reduce(vcat, getfield.(recs, field))); (mean(v), length(v)))

"""
Altitude-binned statistic. `f(r, i)` gives the per-step value of run `r` at step `i`. Steps are binned by TRUE
altitude, bin (hi, lo]. Per run: mean of its steps in the bin. Across runs: mean and 95% CI (1.96 * standard error;
runs are independent, steps are not). Returns (mean, ci, nruns) for each bin.
"""
function binned(recs, f, bins)
    map(bins) do (hi, lo)
        v = Float64[]
        for r in recs
            idx = [i for i in eachindex(r.alt) if r.alt[i] <= hi && r.alt[i] > lo]
            isempty(idx) && continue
            push!(v, mean(f(r, i) for i in idx))
        end
        (mean(v), 1.96 * std(v) / sqrt(length(v)), length(v))
    end
end

const FINE_BINS = [(BIN_EDGES[i], BIN_EDGES[i+1]) for i in 1:length(BIN_EDGES)-1]
const nees_k_step = (r, i) -> r.nees_k[i]
const sqerr_step = (r, i) -> (r.khat[i] - r.ktrue[i])^2

"""Binned RMS of the k error: sqrt of the across-run mean of per-run mean squared error (CI propagated by sqrt)."""
function binned_rms(recs, bins)
    map(binned(recs, sqerr_step, bins)) do (m, ci, n)
        (sqrt(m), ci / (2 * sqrt(m)), n)
    end
end

overall_rms(recs) = (v = reduce(vcat, [[(r.khat[i] - r.ktrue[i])^2 for i in eachindex(r.khat)] for r in recs]); sqrt(mean(v)))

function deploy_stats(recs, field::Symbol)
    map(1:3) do c
        e = abs.(filter(!isnan, [getfield(r, field)[c] for r in recs]))
        isempty(e) ? (NaN, NaN, 0) : (median(e), quantile(e, 0.95), length(e))
    end
end

"""Metrics for one configuration."""
function metrics(recs)
    mk, nk = pooled(recs, :nees_k); mx, nx = pooled(recs, :nees_x); mn, nn = pooled(recs, :nis)
    (; nees_k = mk, nees_k_b = chi_bounds(1, nk), frac_k = frac_in_bounds(recs, :nees_k, 1),
       nees_x = mx, nees_x_b = chi_bounds(5, nx), frac_x = frac_in_bounds(recs, :nees_x, 5),
       nis = mn, nis_b = chi_bounds(4, nn), frac_nis = frac_in_bounds(recs, :nis, 4),
       fine_nees = binned(recs, nees_k_step, FINE_BINS), coarse_nees = binned(recs, nees_k_step, BANDS),
       fine_rms = binned_rms(recs, FINE_BINS), coarse_rms = binned_rms(recs, BANDS),
       rms_all = overall_rms(recs),
       dep_none = deploy_stats(recs, :pred_none), dep_adapt = deploy_stats(recs, :pred_adapt),
       dep_corr = deploy_stats(recs, :pred_corr), dep_oracle = deploy_stats(recs, :pred_oracle))
end
