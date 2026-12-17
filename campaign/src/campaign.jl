# ---------------------------------------------------------------------------
# Corridor control over a campaign
# ---------------------------------------------------------------------------
const Q_L = 0.11e4                  # corridor lower bound, freestream heat rate [W/m^2] (0.11 W/cm^2)
const Q_U = 0.17e4                  # corridor upper bound [W/m^2] (0.17 W/cm^2)
const Q_FA = 1.8 * Q_U              # flight-allowable proxy: upper bound x 1.8 (80% margin)
const SIG_EXEC = 0.02               # maneuver execution error, relative, 1-sigma (assumed)
const Z95 = 1.6448536269514722      # standard normal 95th percentile
const DAY = 86400.0

"""
A corridor controller. At each decision opportunity (an apoapsis) it predicts the next pass's peak heat rate from
the nominal model, its current density estimate and the calibrated peak offset. If the prediction is outside the
corridor (dead band) it commands an apoapsis maneuver that puts the predicted peak at `target`.
- predictor: `:open` (nominal model, m = 0), `:persist` (last pass's summary), `:kf` (pass-to-pass Kalman filter),
  `:oracle` (knows m_n = mu + b_n of the next pass; not its waves or scale-height error)
- summary: which pass summary feeds `:persist` / `:kf`: `:peri`, `:avg` or `:track` (see PassSummary)
- cadence: `:orbit` (a decision at every apoapsis) or `:daily` (at the first apoapsis of each 24 h period)
- kf_rho: correlation assumed by the filter; NaN means the truth's value
- risk: if true, the upper check and the maneuver target use the 95th percentile of the predicted peak, from the
  filter's predicted variance plus the calibrated in-pass spread (`:kf` only); the target becomes
  min(target, the level whose 95th percentile is the upper bound)
- target: maneuver target as a fraction of the corridor width (0 = lower bound, 1 = upper bound)
"""
Base.@kwdef struct Controller
    name::String
    predictor::Symbol
    summary::Symbol = :peri
    cadence::Symbol = :orbit
    kf_rho::Float64 = NaN
    risk::Bool = false
    target::Float64 = 0.5
end

target_q(c::Controller) = Q_L + c.target * (Q_U - Q_L)

"Per-pass record of one campaign."
struct CampaignResult
    q::Vector{Float64}        # peak heat rate of each pass [W/m^2]
    pdyn::Vector{Float64}     # peak dynamic pressure, q / V_p [Pa]
    lqhat::Vector{Float64}    # predicted log peak heat rate before the pass (after any maneuver)
    pvar::Vector{Float64}     # predictor's variance of m for the pass (NaN if it has none)
    hp::Vector{Float64}       # periapsis altitude flown [m]
    ra::Vector{Float64}       # apoapsis radius before the pass [m]
    dv::Vector{Float64}       # executed maneuver dV before the pass [m/s] (0 = none)
    t::Vector{Float64}        # time of the decision apoapsis [s]
    ra_end::Float64
end

"Initial periapsis altitude: nominal model (m = 0) prediction at the controller's target."
initial_hp(c::Controller, cal::Calibration) = solve_hp(log(target_q(c)) - cal.dpk, R_APO0, 0.0)

function run_campaign(c::Controller, d::CampaignDraw, st::DensityStats, cal::Calibration; npass = NPASS)
    ct = campaign_truth(d, st)
    ρkf = isnan(c.kf_rho) ? st.ρ : c.kf_rho
    kf = PassKF(st.σmu, st.σb, ρkf)
    bias = getfield(cal.bias, c.summary); R = getfield(cal.R, c.summary)
    need_peri = c.summary === :peri && c.predictor in (:persist, :kf)
    hp = initial_hp(c, cal); ra = R_APO0; t = 0.0; next_slot = 0.0
    ylast = NaN
    q = zeros(npass); pd = zeros(npass); lqh = zeros(npass); pv = zeros(npass)
    hps = zeros(npass); ras = zeros(npass); dvs = zeros(npass); ts = zeros(npass)
    lqU, lqL, lqT = log(Q_U), log(Q_L), log(target_q(c))
    for n in 1:npass
        # --- prediction for pass n -------------------------------------------------------------
        if c.predictor === :open
            mh, vm = 0.0, st.σmu^2 + st.σb^2
        elseif c.predictor === :oracle
            mh, vm = ct.m[n], 0.0
        elseif c.predictor === :persist
            mh, vm = n == 1 ? (0.0, st.σmu^2 + st.σb^2) : (ylast, NaN)
        else
            mh, vm = kf_mean(kf), kf_var(kf)
        end
        sq = (c.risk && !isnan(vm)) ? sqrt(vm + cal.spk^2) : 0.0
        # --- decision at the apoapsis before pass n --------------------------------------------------
        allowed = c.cadence === :orbit || t >= next_slot
        if c.cadence === :daily && allowed
            next_slot = (floor(t / DAY) + 1) * DAY
        end
        if allowed
            lq = logq_model(hp, ra, mh) + cal.dpk
            lqtgt = c.risk ? min(lqT, lqU - Z95 * sq) : lqT
            # lower check against min(bound, target): with the risk margin the target can sit below the lower
            # bound, and re-targeting every pass would only churn maneuvers
            if lq + Z95 * sq > lqU || lq < min(lqL, lqtgt)
                hcmd = solve_hp(lqtgt - cal.dpk, ra, mh)
                hp_new, _, dva = apo_maneuver(hp, hcmd, ra, SIG_EXEC * d.uexec[n])
                hp = hp_new; dvs[n] = dva
            end
        end
        lqh[n] = logq_model(hp, ra, mh) + cal.dpk; pv[n] = vm
        hps[n] = hp; ras[n] = ra; ts[n] = t
        # --- the pass ------------------------------------------------------------------------------
        P0 = period(R_MARS + hp, ra)
        p = AB.simulate(pass_truth(ct, d, n, hp); ra)
        q[n] = p.qpeak; pd[n] = p.qpeak / p.Vp
        if c.predictor in (:persist, :kf)
            sm = summarize(p, d, n, hp, ra; need_peri)
            y = getfield(sm, c.summary) - bias
            ylast = y
            if c.predictor === :kf
                kf_update!(kf, y, R); kf_step!(kf)
            end
        end
        ra, rp = post_orbit(p); hp = rp - R_MARS
        t += (P0 + period(rp, ra)) / 2
    end
    return CampaignResult(q, pd, lqh, pv, hps, ras, dvs, ts, ra)
end

"Campaign metrics (fractions are per pass)."
function metrics(r::CampaignResult; pU = Q_U / peri_speed(R_MARS + r.hp[1], R_APO0), pL = Q_L / peri_speed(R_MARS + r.hp[1], R_APO0))
    e = log.(r.q) .- r.lqhat
    return (fU = mean(r.q .> Q_U), fL = mean(r.q .< Q_L), nFA = count(r.q .> Q_FA),
            fUp = mean(r.pdyn .> pU), fLp = mean(r.pdyn .< pL),
            nman = count(!=(0.0), r.dv), dv = sum(abs, r.dv), drop = (R_APO0 - r.ra_end) / 1e3,
            days = r.t[end] / DAY, qmax = maximum(r.q), rmse = sqrt(mean(abs2, e)), bias = mean(e))
end

"Run one controller over many campaigns (threads over campaigns; results are independent of the thread count)."
function run_many(c::Controller, seeds, st::DensityStats, cal::Calibration)
    out = Vector{CampaignResult}(undef, length(seeds))
    Threads.@threads for i in eachindex(seeds)
        out[i] = run_campaign(c, campaign_draw(seeds[i]), st, cal)
    end
    return out
end
