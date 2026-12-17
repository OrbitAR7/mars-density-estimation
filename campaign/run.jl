# Reproduces everything (from the repository root):
#   DYLD_LIBRARY_PATH=/opt/homebrew/opt/openssl@3/lib julia -t auto --project=. campaign/run.jl
# Results do not depend on the thread count. Set CAMPAIGN_CACHE=/some/file.jls to reuse the Monte Carlo when only
# report.jl changed.
ENV["GKSwstype"] = "100"
using Printf, Statistics, Random, Serialization
include(joinpath(@__DIR__, "src", "AeroCampaign.jl"))
const AC = AeroCampaign
using .AC: Controller
t_start = time()

# ---- configuration ----------------------------------------------------------------------------
const EVAL_SEEDS = 1:300
const CAL_SEEDS = 50001:50200          # calibration, disjoint from the evaluation seeds
const RHOS = [0.0, 0.5, 0.8, 0.95]
const SB_MAIN = 0.3
const SB_SENS = [0.2, 0.4]
const RHO_PARETO = 0.8
const TARGETS = [0.1, 0.3, 0.5, 0.7]
const LATE = 61:AC.NPASS                # passes used for the late-campaign prediction error

const CTRL = [
    :open         => Controller(name = "open loop (nominal model)", predictor = :open),
    :ground       => Controller(name = "ground-style: tracking dV, persistence, daily maneuvers", predictor = :persist, summary = :track, cadence = :daily),
    :ground_orbit => Controller(name = "ground-style information, maneuvers every orbit", predictor = :persist, summary = :track),
    :persist      => Controller(name = "onboard persistence (periapsis estimate)", predictor = :persist, summary = :peri),
    :mean         => Controller(name = "running mean (filter assumes rho = 0)", predictor = :kf, summary = :avg, kf_rho = 0.0),
    :kf_peri      => Controller(name = "pass-to-pass filter, periapsis estimate", predictor = :kf, summary = :peri),
    :kf_avg       => Controller(name = "pass-to-pass filter, pass-average estimate", predictor = :kf, summary = :avg),
    :kf_fixed     => Controller(name = "pass-to-pass filter assuming rho = 0.8", predictor = :kf, summary = :avg, kf_rho = 0.8),
    :kf_risk      => Controller(name = "pass-to-pass filter + 95% risk margin", predictor = :kf, summary = :avg, risk = true),
    :oracle       => Controller(name = "oracle (knows mu + b of the next pass)", predictor = :oracle),
]
const CD = Dict(CTRL)
const KEYS = first.(CTRL)
const SENS_KEYS = [:open, :ground, :persist, :kf_peri, :kf_avg, :kf_risk, :oracle]
const PARETO_KEYS = [:open, :ground, :persist, :kf_avg, :kf_risk, :oracle]

with_target(c::Controller, f) = Controller(; name = c.name, predictor = c.predictor, summary = c.summary,
                                            cadence = c.cadence, kf_rho = c.kf_rho, risk = c.risk, target = f)

"Campaign metrics plus the late-campaign prediction error and the predictor's own variance there."
function mets(r::AC.CampaignResult, cal)
    m = AC.metrics(r)
    e = log.(r.q[LATE]) .- r.lqhat[LATE]
    pv = r.pvar[LATE]
    return merge(m, (rmse_late = sqrt(mean(abs2, e)), pv_late = all(isnan, pv) ? NaN : mean(pv) + cal.spk^2,
                     nU_late = count(r.q[LATE] .> AC.Q_U)))
end

cache = get(ENV, "CAMPAIGN_CACHE", "")
if !isempty(cache) && isfile(cache)
    println("loading cached Monte Carlo from $cache")
    cal, RES, nthr, t_mc = deserialize(cache)
else
    println("calibration ...")
    cal = AC.calibrate(CAL_SEEDS)
    RES = Dict{Tuple{Symbol,Float64,Float64,Float64},Vector}()
    function run_cfg!(k, ρ, σb, f)
        st = AC.DensityStats(; ρ, σb)
        rs = AC.run_many(with_target(CD[k], f), collect(EVAL_SEEDS), st, cal)
        RES[(k, ρ, σb, f)] = [mets(r, cal) for r in rs]
    end
    println("Monte Carlo on $(Threads.nthreads()) threads ...")
    for ρ in RHOS, k in KEYS
        run_cfg!(k, ρ, SB_MAIN, 0.5)
    end
    println("  main done, $(round(time() - t_start)) s")
    for σb in SB_SENS, ρ in RHOS, k in SENS_KEYS
        run_cfg!(k, ρ, σb, 0.5)
    end
    for f in TARGETS, k in PARETO_KEYS
        haskey(RES, (k, RHO_PARETO, SB_MAIN, f)) || run_cfg!(k, RHO_PARETO, SB_MAIN, f)
    end
    nthr = Threads.nthreads()
    t_mc = time() - t_start
    isempty(cache) || serialize(cache, (cal, RES, nthr, t_mc))
end
println("Monte Carlo finished in $(round(t_mc)) s")

include(joinpath(@__DIR__, "report.jl"))
@printf("wall time %.0f s\n", time() - t_start)
