"""
AeroCampaign: closed-loop heat-rate corridor control over a Mars aerobraking campaign. Each drag pass is the
`AeroBrake` truth simulation of ../../aerobraking (same vehicle, atmosphere, waves and accelerometer filter); between
passes the orbit is two-body, and periapsis is moved by impulsive maneuvers at apoapsis. The study compares the
density predictors that feed the corridor controller. See ../README.md.
"""
module AeroCampaign

using LinearAlgebra, StaticArrays, Random, Statistics, Printf

include(joinpath(@__DIR__, "..", "..", "aerobraking", "src", "AeroBrake.jl"))
using .AeroBrake
const AB = AeroBrake
using .AeroBrake: MU, R_MARS, RHO_REF, H_REF, H_SCALE, W_M2_TO_W_CM2

include("density.jl")
include("orbit.jl")
include("predictors.jl")
include("campaign.jl")

end # module
