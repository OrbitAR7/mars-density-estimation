"""
AeroBrake: how well can an accelerometer-fed filter predict the peak heat rate of a Mars
aerobraking drag pass from the inbound leg?  See ../README.md.

Planar two-body + drag truth (OrbitalMechanics.integrate / integrate_to_event), density-ratio EKFs
on the raw acceleration measurement (EstimationToolkit), and the Monte Carlo driver.
"""
module AeroBrake

using LinearAlgebra, StaticArrays, Random, Statistics, Printf
using OrbitalMechanics: integrate, integrate_to_event
using EstimationToolkit
import EstimationToolkit: propagate, measure, jacobian_x, process_noise_cov,
                          measurement_noise_cov, predict!, update!, state_estimate,
                          covariance, nees

include("model.jl")
include("truth.jl")
include("filters.jl")
include("montecarlo.jl")

end # module
