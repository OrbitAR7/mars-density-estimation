# ---------------------------------------------------------------------------
# Truth: density ratio k = exp(lb + eps (h-hp)/H + sigma_a z(s)), drag pass integration
# ---------------------------------------------------------------------------
const NZ = 4000          # z grid nodes (1 km spacing) -> 4000 km of track
const NW = 400           # accelerometer noise draws (indexed by lead time in s)
const DT_FINE = 0.25     # s, internal march / peak search step

"All random draws of one run, independent of the sweep configuration (common random numbers)."
struct Draw
    lb::Float64            # log(1+b)
    eps::Float64
    zinn::Vector{Float64}  # driving noise of the Gauss-Markov process
    w::Vector{Float64}     # unit accelerometer noise, index = lead time + 1
    xi::Float64            # for the persistence baseline
    zinn2::Vector{Float64} # driving noise of the Matern-3/2 process (2 per step + 2 initial); drawn last so earlier streams are unchanged
end
Draw(lb, eps, zinn, w, xi) = Draw(lb, eps, zinn, w, xi, zeros(2NZ + 2))

function draw(seed::Integer; σb = 0.2, σeps = 0.1)
    rng = Xoshiro(seed)
    lb = σb * randn(rng); eps = σeps * randn(rng)
    zinn = randn(rng, NZ); w = randn(rng, NW); xi = randn(rng)
    zinn2 = randn(rng, 2NZ + 2)
    return Draw(lb, eps, zinn, w, xi, zinn2)
end

struct Truth
    hp::Float64
    lb::Float64
    eps::Float64
    σa::Float64
    La::Float64            # km
    z::Vector{Float64}     # unit-variance GM on a 1 km grid
    on::Bool               # false: vacuum (test)
end

"""
Matern-3/2 (second-order Gauss-Markov) unit-variance process on the 1 km grid, from the exact discretisation of
z'' + 2 lam z' + lam^2 z = white noise, state [z, z'], stationary covariance diag(1, lam^2). Autocorrelation
rho(r) = (1 + lam r) exp(-lam r). Integral scale  int_0^inf rho = 2/lam; matching the first-order process
(rho = exp(-r/La), integral scale La) gives lam = 2/La.
"""
function matern32_grid(La, e::Vector{Float64})
    λ = 2 / La
    F = [0.0 1.0; -λ^2 -2λ]; A0 = exp(F)
    Pinf = [1.0 0.0; 0.0 λ^2]
    Q = Pinf - A0 * Pinf * A0'
    A = SMatrix{2,2,Float64}(A0)                       # static: tiny matrices, avoid BLAS threading overhead
    Lq = SMatrix{2,2,Float64}(Matrix(cholesky(Symmetric(Q + 1e-14I)).L))
    x = SMatrix{2,2,Float64}(Matrix(cholesky(Pinf).L)) * SVector(e[1], e[2])
    z = zeros(NZ)
    for i in 1:NZ
        z[i] = x[1]
        x = A * x + Lq * SVector(e[2i+1], e[2i+2])
    end
    return z
end

function make_truth(hp, d::Draw; σa = 0.0, La = 100.0, on = true, spec = :ou)
    z = zeros(NZ)
    if σa > 0 && spec === :m32
        z = matern32_grid(La, d.zinn2)
    elseif σa > 0
        φ = exp(-1 / La); sq = sqrt(1 - φ^2)
        z[1] = d.zinn[1]
        for i in 2:NZ
            z[i] = φ * z[i-1] + sq * d.zinn[i]
        end
    end
    return Truth(hp, d.lb, d.eps, σa, La, z, on)
end

@inline function zval(T::Truth, s)
    T.σa == 0 && return 0.0
    u = s / 1000.0
    i = clamp(floor(Int, u), 0, NZ - 2)
    w = u - i
    return (1 - w) * T.z[i+1] + w * T.z[i+2]
end

@inline logk(T::Truth, h, s) = T.lb + T.eps * (h - T.hp) / H_SCALE + T.σa * zval(T, s)

function deriv(x::SVector{5,Float64}, T::Truth)
    r = sqrt(x[1]^2 + x[2]^2); v = sqrt(x[3]^2 + x[4]^2)
    g = -MU / r^3
    k = 0.0
    if T.on
        h = r - R_MARS
        k = -0.5 * rho_nom(h) * exp(logk(T, h, x[5])) * BETA * v
    end
    return SVector(x[3], x[4], g * x[1] + k * x[3], g * x[2] + k * x[4], v)
end

"One simulated drag pass, sampled at 1 Hz on a grid aligned so the last sample is exactly periapsis."
struct Pass
    hp::Float64
    lb::Float64; eps::Float64; σa::Float64; La::Float64
    tp::Float64; Vp::Float64; hperi::Float64; sp::Float64
    qpeak::Float64          # max 0.5 rho V^3 over the whole pass [W/m^2]
    qperi::Float64          # 0.5 rho V^3 at the periapsis event
    tpeak::Float64          # time of the peak minus tp [s]
    cperi::Float64          # lb + sigma_a z(s_p): log k at periapsis (without the eps term)
    lead::Vector{Int}       # N, N-1, ..., 0   [s before periapsis]
    h::Vector{Float64}; V::Vector{Float64}; s::Vector{Float64}; hdot::Vector{Float64}
    a_true::Vector{Float64}
    c_true::Vector{Float64}    # lb + sigma_a z(s_n)
    E0::Float64; E1::Float64; L0::Float64; L1::Float64; s_end::Float64
end

"""
Truth pass. 1: `integrate_to_event` finds periapsis (r.v = 0) from the 160 km inbound state. 2: march in
0.25 s `integrate` segments on a grid ending exactly at periapsis (so 1 Hz samples land on integer lead
times), through the outbound leg to 160 km, tracking the peak of 0.5 rho V^3. `ra` is the apoapsis radius of the
incoming orbit (default: the fixed Odyssey-class value used throughout this study).
"""
function simulate(T::Truth; rtol = 1e-10, atol = 1e-9, ra = R_APO)
    f = x -> deriv(x, T)
    x0 = initial_state(T.hp, ra)
    g = x -> x[1] * x[3] + x[2] * x[4]
    xp, tp = integrate_to_event(f, g, x0; t_max = 1500.0, rtol, atol)
    N = floor(Int, tp)
    frac = tp - N
    x = frac > 1e-9 ? integrate(f, x0, frac; rtol, atol, h0 = frac) : x0
    lead = Int[]; hh = Float64[]; VV = Float64[]; ss = Float64[]; hd = Float64[]
    at = Float64[]; ct = Float64[]
    qpeak = 0.0; tpeak = 0.0
    function rec1hz(x, n)
        h = altitude(x); V = speed(x)
        push!(lead, n); push!(hh, h); push!(VV, V); push!(ss, x[5])
        push!(hd, (x[1] * x[3] + x[2] * x[4]) / sqrt(x[1]^2 + x[2]^2))
        ρ = T.on ? rho_nom(h) * exp(logk(T, h, x[5])) : 0.0
        push!(at, 0.5 * ρ * V^2 * BETA)
        push!(ct, T.lb + T.σa * zval(T, x[5]))
    end
    function qof(x)
        T.on || return 0.0
        h = altitude(x)
        return heat_rate(rho_nom(h) * exp(logk(T, h, x[5])), speed(x))
    end
    rec1hz(x, N)
    qpeak = qof(x); tpeak = -Float64(N)
    for m in 1:4N
        x = integrate(f, x, DT_FINE; rtol, atol, h0 = DT_FINE)
        q = qof(x)
        if q > qpeak; qpeak = q; tpeak = -(4N - m) * DT_FINE; end
        m % 4 == 0 && rec1hz(x, N - m ÷ 4)
    end
    # outbound leg to the 160 km interface
    steps = 0
    while sqrt(x[1]^2 + x[2]^2) <= R_ATM && steps < 4000
        x = integrate(f, x, DT_FINE; rtol, atol, h0 = DT_FINE)
        q = qof(x)
        steps += 1
        if q > qpeak; qpeak = q; tpeak = steps * DT_FINE; end
    end
    hp_act = altitude(xp)
    qperi = qof(xp)
    cperi = T.lb + T.σa * zval(T, xp[5])
    return Pass(T.hp, T.lb, T.eps, T.σa, T.La, tp, speed(xp), hp_act, xp[5], qpeak, qperi, tpeak, cperi,
                lead, hh, VV, ss, hd, at, ct, energy(x0), energy(x), angmom(x0), angmom(x), x[5])
end

"""
Choose the periapsis altitude such that the nominal (uncontrolled, k = 1) peak heat rate equals `target`
[W/cm^2]; bisection on the full pass simulation. Returns (hp, nominal Pass).
"""
function solve_periapsis(target = 0.15; lo = 100e3, hi = 125e3)
    peak(hp) = begin
        d = Draw(0.0, 0.0, zeros(NZ), zeros(NW), 0.0)
        simulate(make_truth(hp, d)).qpeak * W_M2_TO_W_CM2
    end
    for _ in 1:60
        mid = (lo + hi) / 2
        peak(mid) > target ? (lo = mid) : (hi = mid)   # higher periapsis -> lower heat rate
        hi - lo < 1e-3 && break
    end
    hp = (lo + hi) / 2
    d = Draw(0.0, 0.0, zeros(NZ), zeros(NW), 0.0)
    return hp, simulate(make_truth(hp, d))
end
