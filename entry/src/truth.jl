# ---------------------------------------------------------------------------
# Truth density-error families and truth trajectories
# ---------------------------------------------------------------------------

const K_FLOOR = 0.2
const GRID_DH = 500.0           # m
const GRID_TOP = 130e3          # m
const CORR_LEN = 8e3            # m
const S_LOW, S_HIGH = 0.10, 0.30
const MEAS_DT = 1.0             # s   ASSUMED rate
const SIG_POS = 100.0           # m
const SIG_VEL = 0.2             # m/s

"""Truth density-ratio profile k_true(h). `kind` is :bias or :varying."""
struct DensityProfile
    kind::Symbol
    b::Float64
    z::Vector{Float64}          # Gauss-Markov samples on the altitude grid (empty for :bias)
end

@inline s_of_h(h) = h <= 10e3 ? S_LOW : h >= 60e3 ? S_HIGH : S_LOW + (S_HIGH - S_LOW) * (h - 10e3) / 50e3

function draw_profile(rng::AbstractRNG, kind::Symbol)
    if kind === :bias
        return DensityProfile(:bias, 0.15 * randn(rng), Float64[])
    elseif kind === :varying
        b = 0.10 * randn(rng)
        n = round(Int, GRID_TOP / GRID_DH) + 1
        ρ = exp(-GRID_DH / CORR_LEN)
        z = zeros(n)
        z[1] = randn(rng)
        for i in 2:n
            z[i] = ρ * z[i-1] + sqrt(1 - ρ^2) * randn(rng)
        end
        return DensityProfile(:varying, b, z)
    else
        error("unknown family $kind")
    end
end

function k_true(pr::DensityProfile, h)
    pr.kind === :bias && return max(1 + pr.b, K_FLOOR)
    u = clamp(h / GRID_DH, 0.0, length(pr.z) - 1 - 1e-9)
    i = floor(Int, u)
    w = u - i
    z = (1 - w) * pr.z[i+1] + w * pr.z[i+2]
    return max(1 + pr.b + s_of_h(h) * z, K_FLOOR)
end

"""One truth run sampled at 1 Hz from the 60 km crossing to the 10 km event."""
struct TruthRun
    profile::DensityProfile
    x::Vector{SVector{4,Float64}}     # states at t = 0, 1, ... (x[1] is the filter-start state)
    kt::Vector{Float64}               # k_true(h) at each sample
    y::Vector{SVector{4,Float64}}     # noisy measurements (same draws for every filter / q)
    x_event::SVector{4,Float64}       # state at the 10 km event
    t_event::Float64
end
Base.length(tr::TruthRun) = length(tr.x)

const MEAS_SIGMA = SVector(SIG_POS, SIG_POS, SIG_VEL, SIG_VEL)

"""Simulate one truth run for a given density profile and vehicle (bank angle)."""
function simulate_truth(profile::DensityProfile, p::Vehicle, rng::AbstractRNG; rtol = 1e-10, atol = 1e-6)
    rho(h) = k_true(profile, h) * rho_nom(h)
    x60, _ = fly_to_altitude(entry_state(), rho, p, H_FILTER_START; rtol, atol)
    f = x -> deriv4(x, rho(altitude(x)), p)
    xs = [x60]
    x = x60
    xev = x60
    tev = 0.0
    while true
        xn = integrate(f, x, MEAS_DT; rtol, atol, h0 = 0.05)
        if altitude(xn) <= H_DEPLOY
            xev, dt_ev = integrate_to_event(f, x_ -> altitude(x_) - H_DEPLOY, x; t_max = MEAS_DT + 1.0, rtol, atol, h0 = 0.05)
            tev = (length(xs) - 1) * MEAS_DT + dt_ev
            break
        end
        push!(xs, xn)
        x = xn
        length(xs) > 3000 && error("truth run did not reach 10 km")
    end
    kt = [k_true(profile, altitude(s)) for s in xs]
    ys = [s + MEAS_SIGMA .* SVector{4}(randn(rng, 4)) for s in xs]
    return TruthRun(profile, xs, kt, ys, xev, tev)
end

"""Reproducible set of truth runs: run i of a family uses seed `seed + 1000*fam_id + i`."""
function make_truth_set(kind::Symbol, p::Vehicle; n = 200, seed = 2023)
    fam_id = kind === :bias ? 1 : 2
    return [begin
                rng = MersenneTwister(seed + 1000 * fam_id + i)
                simulate_truth(draw_profile(rng, kind), p, rng)
            end for i in 1:n]
end
