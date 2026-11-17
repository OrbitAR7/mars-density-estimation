# ---------------------------------------------------------------------------
# Filter models for EstimationToolkit: state [x, y, vx, vy, k]
# ---------------------------------------------------------------------------

const SUBSTEP_MAX = 0.25        # s
const SIGMA_ACC = 1e-2          # m/s^2 numerical-health process noise
const SIGMA_K0 = 0.3
const Q_SWEEP = [0.0, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2]

@inline function deriv5(x, p::Vehicle)
    kk = max(x[5], 0.0)
    d = deriv4(x, kk * rho_nom(altitude(x)), p)
    return SVector(d[1], d[2], d[3], d[4], zero(x[5]))
end

"""
Filter dynamics. `mode` selects the process noise on k:
  :time      Q_k = q dt                              (q in 1/s)
  :altitude  Q_k = q_h |hdot_hat| dt                 (q_h in 1/m)
  :matched   Q_k = 2 s(h_hat)^2 |hdot_hat| dt / L    ORACLE-MATCHED: uses the truth model's statistics
Q_k needs the current estimate, but the toolkit's `process_noise_cov(model, dt)` does not receive
the state, so the driver stores (h_hat, hdot_hat) in `hh` before each `predict!` (API friction).
Acceleration disturbance: white acceleration with power spectral density S = sigma_a^2 * TAU
[m^2/s^3], TAU = 1 s, so sigma_a is the 1-sigma acceleration disturbance averaged over 1 s.
"""
struct EntryDynamics <: AbstractDynamicsModel{5,0,5}
    p::Vehicle
    mode::Symbol
    param::Float64
    σa::Float64
    hh::Base.RefValue{Tuple{Float64,Float64}}
end
EntryDynamics(p, mode::Symbol, param; σa = SIGMA_ACC) = EntryDynamics(p, mode, Float64(param), σa, Ref((60e3, -300.0)))
EntryDynamics(p, q::Real) = EntryDynamics(p, :time, q)

const TAU_ACC = 1.0             # s

@inline radial_rate(x) = (x[1] * x[3] + x[2] * x[4]) / sqrt(x[1]^2 + x[2]^2)
set_state_hint!(m::EntryDynamics, x̂) = (m.hh[] = (altitude(x̂), radial_rate(x̂)); m)

function propagate(m::EntryDynamics, x, u, dt)
    n = max(1, ceil(Int, dt / SUBSTEP_MAX - 1e-9))
    h = dt / n
    f = s -> deriv5(s, m.p)
    for _ in 1:n
        x = rk4(f, x, h)
    end
    return x
end

# AD Jacobian by the toolkit default (ForwardDiff through `propagate`).

function process_noise_cov(m::EntryDynamics, dt)
    S = m.σa^2 * TAU_ACC                  # acceleration PSD [m^2/s^3]
    Qpp, Qpv, Qvv = S * dt^3 / 3, S * dt^2 / 2, S * dt
    h, hd = m.hh[]
    Qk = m.mode === :time ? m.param * dt :
         m.mode === :altitude ? m.param * abs(hd) * dt :
         m.mode === :matched ? 2 * s_of_h(h)^2 * abs(hd) * dt / CORR_LEN :
         error("unknown process-noise mode $(m.mode)")
    return @SMatrix [Qpp 0.0 Qpv 0.0 0.0;
                     0.0 Qpp 0.0 Qpv 0.0;
                     Qpv 0.0 Qvv 0.0 0.0;
                     0.0 Qpv 0.0 Qvv 0.0;
                     0.0 0.0 0.0 0.0 Qk]
end

struct PosVelMeasurement <: AbstractMeasurementModel{5,4,4} end
measure(::PosVelMeasurement, x) = SVector(x[1], x[2], x[3], x[4])
jacobian_x(::PosVelMeasurement, x::SVector) = SMatrix{4,5,Float64}(1,0,0,0, 0,1,0,0, 0,0,1,0, 0,0,0,1, 0,0,0,0)
measurement_noise_cov(::PosVelMeasurement) = SMatrix{4,4,Float64}(Diagonal(MEAS_SIGMA .^ 2))

function initial_filter(kind::Symbol, y0)
    x0 = SVector(y0[1], y0[2], y0[3], y0[4], 1.0)
    P0 = SMatrix{5,5,Float64}(Diagonal(SVector(SIG_POS^2, SIG_POS^2, SIG_VEL^2, SIG_VEL^2, SIGMA_K0^2)))
    if kind === :ekf
        return ExtendedKalmanFilter(x0, P0)
    elseif kind === :ukf
        return UnscentedKalmanFilter(x0, P0; α = 1.0, β = 2.0, κ = 0.0)
    end
    error("unknown filter $kind")
end
