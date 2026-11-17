# ---------------------------------------------------------------------------
# Filters on the raw drag-acceleration measurement
#   scalar   : x = [log k]            (k at the current altitude)
#   two-state: x = [c, g], log k(h) = c + g (h - hp)
# Random-walk dynamics; the measurement is a = A(h, V) exp(log k(h)) + noise, with
# A(h, V) = 0.5 rho_nom(h) V^2 Cd A / m built from the (exactly) known h and V.
# ---------------------------------------------------------------------------
const C0_SIGMA = 0.3
const G0_SIGMA = 0.15 / H_SCALE

"""
Random-walk model. `mode = :time`: Q = diag(q) dt. `mode = :altitude` (scalar only): Q = qh |hdot| dt, with
hdot read from `ctx[1]`. The known-trajectory quantity hdot is not part of the filter state, so it has to
be handed to `process_noise_cov(model, x, dt)` through this side channel (API friction, see summary).
"""
struct LogKModel{N} <: AbstractDynamicsModel{N,0,N}
    q::SVector{N,Float64}
    mode::Symbol
    qh::Float64
    ctx::Vector{Float64}
end
LogKModel(q::SVector{N,Float64}; mode = :time, qh = 0.0) where {N} = LogKModel{N}(q, mode, qh, [0.0])

propagate(::LogKModel, x, u, dt) = x
jacobian_x(::LogKModel{N}, x::SVector, u, dt) where {N} = one(SMatrix{N,N,Float64})
function process_noise_cov(m::LogKModel{N}, x, dt) where {N}
    d = m.mode === :altitude ? SVector{N,Float64}(ntuple(_ -> m.qh * abs(m.ctx[1]), N)) : m.q
    return SMatrix{N,N,Float64}(Diagonal(d * dt))
end

"Accelerometer measurement model. ctx = [A(h,V), h - hp] is the known (non-state) input at the current step."
struct AccelMeas{N} <: AbstractMeasurementModel{N,1,1}
    σ::Float64
    ctx::Vector{Float64}
end
AccelMeas{N}(σ) where {N} = AccelMeas{N}(σ, [0.0, 0.0])
measure(m::AccelMeas{1}, x::SVector) = SVector(m.ctx[1] * exp(x[1]))
measure(m::AccelMeas{2}, x::SVector) = SVector(m.ctx[1] * exp(x[1] + x[2] * m.ctx[2]))
jacobian_x(m::AccelMeas{1}, x::SVector) = SMatrix{1,1,Float64}(m.ctx[1] * exp(x[1]))
function jacobian_x(m::AccelMeas{2}, x::SVector)
    a = m.ctx[1] * exp(x[1] + x[2] * m.ctx[2])
    return SMatrix{1,2,Float64}(a, a * m.ctx[2])
end
measurement_noise_cov(m::AccelMeas) = SMatrix{1,1,Float64}(m.σ^2)

"Filter output per 1 Hz sample (same ordering as Pass.lead)."
struct FiltOut
    c::Vector{Float64}; g::Vector{Float64}
    Pcc::Vector{Float64}; Pgg::Vector{Float64}; Pcg::Vector{Float64}
end

function _run(::Val{N}, p::Pass, w::Vector{Float64}, σacc::Float64, bias::Float64, q, mode, qh) where {N}
    dyn = LogKModel(SVector{N,Float64}(q); mode, qh)
    meas = AccelMeas{N}(σacc)
    x0 = N == 1 ? SVector(0.0) : SVector(0.0, 0.0)
    P0 = N == 1 ? SMatrix{1,1,Float64}(C0_SIGMA^2) : SMatrix{2,2,Float64}(C0_SIGMA^2, 0.0, 0.0, G0_SIGMA^2)
    f = ExtendedKalmanFilter(x0, P0)
    ns = length(p.lead)
    c = zeros(ns); g = zeros(ns); Pcc = zeros(ns); Pgg = zeros(ns); Pcg = zeros(ns)
    for i in 1:ns
        if i > 1
            dyn.ctx[1] = p.hdot[i-1]
            predict!(f, dyn, nothing, 1.0)
        end
        meas.ctx[1] = 0.5 * rho_nom(p.h[i]) * p.V[i]^2 * BETA
        meas.ctx[2] = p.h[i] - p.hp
        y = SVector(p.a_true[i] + bias + σacc * w[p.lead[i]+1])
        update!(f, meas, y)
        x = state_estimate(f); P = covariance(f)
        c[i] = x[1]; Pcc[i] = P[1, 1]
        if N == 2
            g[i] = x[2]; Pgg[i] = P[2, 2]; Pcg[i] = P[1, 2]
        end
    end
    return FiltOut(c, g, Pcc, Pgg, Pcg)
end

"""
Run one filter over one pass. `kind` is `:scalar` (q = q_t) or `:two` (q = (q_c, q_g)).
`mode = :altitude` uses Q = qh |hdot| dt (scalar only). `bias` is an accelerometer bias unknown to the filter.
"""
function run_filter(kind::Symbol, p::Pass, w, σacc; q, bias = 0.0, mode = :time, qh = 0.0)
    kind === :scalar ? _run(Val(1), p, w, σacc, bias, (q[1],), mode, qh) :
                       _run(Val(2), p, w, σacc, bias, (q[1], q[2]), mode, qh)
end

"Predicted peak heat rate [W/m^2] from an estimate ĉ of log k at the nominal periapsis altitude."
predicted_peak(ĉ, p::Pass) = 0.5 * rho_nom(p.hp) * exp(ĉ) * p.Vp^3
