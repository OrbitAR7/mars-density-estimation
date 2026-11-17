"""
Is a scalar atmospheric density-ratio filter statistically consistent when the true
density error varies with altitude?  See ../README.md and ../../README.md.

Planar 3-DoF Mars entry, truth generation, EKF/UKF models built on EstimationToolkit,
truth/event integration from OrbitalMechanics, and the Monte Carlo driver.
"""
module EntryDensity

using LinearAlgebra, StaticArrays, Random, Statistics, Printf
using Distributions: Chisq, quantile
using OrbitalMechanics: integrate, integrate_to_event
using EstimationToolkit
import EstimationToolkit: propagate, measure, jacobian_x, process_noise_cov,
                          measurement_noise_cov, predict!, update!, state_estimate,
                          covariance, nees, nis

include("model.jl")
include("truth.jl")
include("filters.jl")
include("montecarlo.jl")

end # module
