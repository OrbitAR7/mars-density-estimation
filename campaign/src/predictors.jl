# ---------------------------------------------------------------------------
# What each pass tells the controller (pass summaries), the calibration of those summaries, and the
# pass-to-pass Kalman filter
# ---------------------------------------------------------------------------
const SIG_ACC = 1e-4            # accelerometer noise [m/s^2] at 1 Hz (main value of ../aerobraking)
const QC, QG = 0.003, 1e-17     # two-state EKF process noise, frozen in ../aerobraking (results/summary.md, section 1)
const SIG_TRACK = 0.07          # relative error of the radio-tracking drag dV per pass (assumed; see summary)

"""
Summaries of one pass, each an estimate of the pass's log density ratio m_n = mu + b_n (before bias correction):
- `peri`: the two-state EKF of ../aerobraking (inbound accelerometer data), c at the periapsis sample. It carries
  the local wave value sigma_a z(s_p), which does not persist to the next pass.
- `avg` : log of the drag energy loss over the nominal-model loss on the same orbit, i.e. the accelerometer-integrated
  drag dV relative to the model. It averages the waves along the whole pass. Includes the noise of integrating the
  1 Hz accelerometer samples.
- `track`: the same ratio from radio tracking, with SIG_TRACK relative error.
"""
struct PassSummary
    peri::Float64
    avg::Float64
    track::Float64
end

"Nominal (k = 1) drag pass on the same orbit."
nominal_pass(hp, ra) = AB.simulate(AB.make_truth(hp, AB.Draw(0.0, 0.0, zeros(AB.NZ), zeros(AB.NW), 0.0)); ra)

function summarize(p::AB.Pass, d::CampaignDraw, n::Int, hp, ra; need_peri = true)
    peri = NaN
    if need_peri
        o = AB.run_filter(:two, p, d.w[:, n], SIG_ACC; q = (QC, QG))
        peri = o.c[end]
    end
    pn = nominal_pass(hp, ra)
    dEn = pn.E0 - pn.E1
    ratio = (p.E0 - p.E1) / dEn
    dvn = dEn / pn.Vp                                   # nominal drag dV [m/s] (dE ~ V dV near periapsis)
    σint = SIG_ACC * sqrt(2 * pn.tp) / dvn              # 1 Hz samples over the whole pass, each with SIG_ACC
    avg = log(ratio) + σint * d.uacc[n]
    track = log(ratio) + SIG_TRACK * d.utrack[n]
    return PassSummary(peri, avg, track)
end

"""
Calibration on separate seeds, from single passes at random periapsis altitudes and apoapsis radii across the
campaign's range, using the truth m_n:
- dpk, spk: mean and sd of log(q_peak) - logq_model(hp, ra, m_n). The pass maximum exceeds the nominal-model
  periapsis value because of the waves (and slightly because the perturbed periapsis is lower). Every controller
  adds dpk to its prediction; spk is the part of the peak that no pass-to-pass predictor can know.
- bias and variance of each summary minus m_n: the measurement model of the pass-to-pass filter.
"""
struct Calibration
    dpk::Float64; spk::Float64
    bias::NamedTuple{(:peri, :avg, :track),NTuple{3,Float64}}
    R::NamedTuple{(:peri, :avg, :track),NTuple{3,Float64}}
    npass::Int
end

function calibrate(seeds; st = DensityStats(), passes_per_seed = 5, hp_range = (104e3, 118e3), ra_range = (14e6, R_APO0))
    rng = Xoshiro(424242)
    ek = Float64[]; e1 = Float64[]; e2 = Float64[]; e3 = Float64[]
    for s in seeds
        d = campaign_draw(s); ct = campaign_truth(d, st)
        for n in 1:passes_per_seed
            hp = hp_range[1] + rand(rng) * (hp_range[2] - hp_range[1])
            ra = ra_range[1] + rand(rng) * (ra_range[2] - ra_range[1])
            p = AB.simulate(pass_truth(ct, d, n, hp); ra)
            sm = summarize(p, d, n, hp, ra)
            push!(ek, log(p.qpeak) - logq_model(hp, ra, ct.m[n]))
            push!(e1, sm.peri - ct.m[n]); push!(e2, sm.avg - ct.m[n]); push!(e3, sm.track - ct.m[n])
        end
    end
    return Calibration(mean(ek), std(ek), (peri = mean(e1), avg = mean(e2), track = mean(e3)),
                       (peri = var(e1), avg = var(e2), track = var(e3)), length(ek))
end

# ---------------------------------------------------------------------------
# Pass-to-pass Kalman filter on x = [mu, b]: mu constant, b AR(1) with correlation rho; y_n = mu + b_n + v_n
# ---------------------------------------------------------------------------
mutable struct PassKF
    x::SVector{2,Float64}
    P::SMatrix{2,2,Float64,4}
    ρ::Float64
    qb::Float64
end
"Prior for the first pass: the stationary distribution of the truth model with the assumed rho."
PassKF(σmu, σb, ρ) = PassKF(SVector(0.0, 0.0), SMatrix{2,2,Float64}(σmu^2, 0.0, 0.0, σb^2), ρ, σb^2 * (1 - ρ^2))

kf_mean(f::PassKF) = f.x[1] + f.x[2]
kf_var(f::PassKF) = f.P[1, 1] + f.P[2, 2] + 2f.P[1, 2]

function kf_update!(f::PassKF, y, R)
    H = SVector(1.0, 1.0)
    S = H' * f.P * H + R
    K = f.P * H / S
    f.x = f.x + K * (y - H' * f.x)
    f.P = (I - K * H') * f.P
    f.P = (f.P + f.P') / 2
    return f
end

"Time update from pass n to pass n + 1."
function kf_step!(f::PassKF)
    F = SMatrix{2,2,Float64}(1.0, 0.0, 0.0, f.ρ)
    f.x = F * f.x
    f.P = F * f.P * F' + SMatrix{2,2,Float64}(0.0, 0.0, 0.0, f.qb)
    return f
end
