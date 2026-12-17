# ---------------------------------------------------------------------------
# Campaign density model. Pass n (1, 2, ..., NPASS):
#   log k_n(h, s) = mu + b_n + eps_n (h - h_p) / H + sigma_a z_n(s)
#   mu   : campaign-constant model bias, N(0, sigma_mu^2)
#   b_n  : orbit-to-orbit variation, stationary AR(1) in the pass index, sd sigma_b, lag-one correlation rho
#   eps_n: scale-height error, independent per pass (as in ../aerobraking)
#   z_n  : along-track waves, first-order Gauss-Markov in distance, independent per pass (as in ../aerobraking)
# All randomness is drawn from unit-variance streams that do not depend on the controller, rho or sigma_b, so
# every controller and every rho sees the same random numbers (common random numbers, paired comparisons).
# ---------------------------------------------------------------------------
const NPASS = 120

"Unit-variance random streams of one campaign."
struct CampaignDraw
    umu::Float64
    ub::Vector{Float64}       # AR(1) innovations, length NPASS
    ueps::Vector{Float64}     # scale-height error, per pass
    uexec::Vector{Float64}    # maneuver execution error, per decision opportunity (= per pass)
    utrack::Vector{Float64}   # radio-tracking drag-dV noise, per pass
    uacc::Vector{Float64}     # noise of the accelerometer-integrated drag dV, per pass
    zinn::Matrix{Float64}     # wave driving noise, NZ x NPASS
    w::Matrix{Float64}        # unit accelerometer noise, NW x NPASS (index = lead time + 1)
end

function campaign_draw(seed::Integer)
    rng = Xoshiro(seed)
    umu = randn(rng)
    ub = randn(rng, NPASS); ueps = randn(rng, NPASS)
    uexec = randn(rng, NPASS); utrack = randn(rng, NPASS); uacc = randn(rng, NPASS)
    zinn = randn(rng, AB.NZ, NPASS); w = randn(rng, AB.NW, NPASS)
    return CampaignDraw(umu, ub, ueps, uexec, utrack, uacc, zinn, w)
end

"Density statistics of the truth."
Base.@kwdef struct DensityStats
    σmu::Float64 = 0.3       # campaign-constant bias (log)
    σb::Float64 = 0.3        # orbit-to-orbit sd (log)
    ρ::Float64 = 0.8         # lag-one correlation of b between consecutive passes
    σeps::Float64 = 0.1      # scale-height error
    σa::Float64 = 0.15       # along-track wave amplitude
    La::Float64 = 100.0      # wave correlation length [km]
end

"AR(1) sequence b_1..b_N, stationary from the first pass: b_1 = sigma_b u_1, b_n = rho b_{n-1} + sigma_b sqrt(1-rho^2) u_n."
function ar1(u::AbstractVector, σ, ρ)
    b = similar(u, Float64)
    b[1] = σ * u[1]
    s = σ * sqrt(1 - ρ^2)
    for n in 2:length(u)
        b[n] = ρ * b[n-1] + s * u[n]
    end
    return b
end

"Realised campaign density: mu and the sequence m_n = mu + b_n."
struct CampaignTruth
    st::DensityStats
    μ::Float64
    m::Vector{Float64}       # mu + b_n
    eps::Vector{Float64}
end

function campaign_truth(d::CampaignDraw, st::DensityStats)
    μ = st.σmu * d.umu
    m = μ .+ ar1(d.ub, st.σb, st.ρ)
    return CampaignTruth(st, μ, m, st.σeps .* d.ueps)
end

"AeroBrake truth of pass `n` at periapsis altitude `hp`."
function pass_truth(ct::CampaignTruth, d::CampaignDraw, n::Int, hp)
    zi = d.zinn[:, n]
    dr = AB.Draw(ct.m[n], ct.eps[n], zi, zeros(AB.NW), 0.0)   # w is passed to the filter separately
    return AB.make_truth(hp, dr; σa = ct.st.σa, La = ct.st.La)
end
