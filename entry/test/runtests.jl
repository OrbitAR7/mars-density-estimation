using Test, LinearAlgebra, StaticArrays, Random
include(joinpath(@__DIR__, "..", "src", "EntryDensity.jl"))
const FE = EntryDensity

@testset "EntryDensity" begin

    @testset "1. conservation with zero density" begin
        p = FE.Vehicle(bank = 0.5)
        x0 = FE.entry_state()
        f = x -> FE.deriv4(x, 0.0, p)
        xe, te = FE.fly_to_altitude(x0, h -> 0.0, p, FE.H_DEPLOY; rtol = 1e-13, atol = 1e-8)
        energy(x) = 0.5 * (x[3]^2 + x[4]^2) - FE.MU / hypot(x[1], x[2])
        angmom(x) = x[1] * x[4] - x[2] * x[3]
        # also check on a mid-arc state
        xm = FE.integrate(f, x0, te / 2; rtol = 1e-13, atol = 1e-8)
        for x in (xm, xe)
            @test abs(energy(x) / energy(x0) - 1) < 1e-8
            @test abs(angmom(x) / angmom(x0) - 1) < 1e-8
        end
        @test te > 50      # the arc is non-trivial
    end

    @testset "2. Allen-Eggers ballistic entry at -30 deg" begin
        p = FE.Vehicle(ld = 0.0)
        γ = deg2rad(30)
        x0 = FE.entry_state(γ = -γ)
        βinv = p.cdam                                  # C_D A / m
        f = x -> FE.deriv4(x, FE.rho_nom(FE.altitude(x)), p)
        x = x0; amax = 0.0; hmax = NaN
        for _ in 1:4000
            x = FE.integrate(f, x, 0.05; rtol = 1e-11, atol = 1e-7)
            h = FE.altitude(x)
            h < 5e3 && break
            a = 0.5 * FE.rho_nom(h) * (x[3]^2 + x[4]^2) * βinv
            a > amax && (amax = a; hmax = h)
        end
        a_ae = FE.V_ENTRY^2 * sin(γ) / (2 * ℯ * FE.H_SCALE)
        h_ae = FE.H_SCALE * log(FE.RHO0 * FE.H_SCALE * FE.CD * FE.AREA / (FE.MASS * sin(γ)))
        @info "Allen-Eggers" amax a_ae rel_err = amax / a_ae - 1 hmax_km = hmax / 1e3 h_ae_km = h_ae / 1e3
        @test abs(amax / a_ae - 1) < 0.08
        @test abs(hmax - h_ae) < 3e3
    end

    @testset "3. EKF recovers constant k = 1.25" begin
        p = FE.Vehicle(bank = 0.8139)
        rng = MersenneTwister(7)
        tr = FE.simulate_truth(FE.DensityProfile(:bias, 0.25, Float64[]), p, rng)
        @test all(tr.kt .≈ 1.25)
        rec = FE.run_filter(tr, :ekf, :time, 1e-5, p)
        @info "final k" khat = rec.khat[end] sigma = rec.sk[end]
        @test abs(rec.khat[end] - 1.25) < 0.05
        @test abs(rec.khat[end] - 1.25) < 3 * rec.sk[end]
    end

    @testset "4. reproducibility" begin
        p = FE.Vehicle(bank = 0.8139)
        a = FE.make_truth_set(:varying, p; n = 3, seed = 11)
        b = FE.make_truth_set(:varying, p; n = 3, seed = 11)
        c = FE.make_truth_set(:varying, p; n = 3, seed = 12)
        @test all(a[i].x == b[i].x && a[i].y == b[i].y for i in 1:3)
        @test a[1].y != c[1].y
        ra = FE.run_filter(a[1], :ukf, :time, 1e-4, p); rb = FE.run_filter(b[1], :ukf, :time, 1e-4, p)
        @test ra.khat == rb.khat && ra.nees_k == rb.nees_k
        # same truth for different filters and q: truth set does not depend on them
        @test FE.make_truth_set(:bias, p; n = 2, seed = 5)[2].y == FE.make_truth_set(:bias, p; n = 2, seed = 5)[2].y
    end

    @testset "5. matched process noise: k-NEES by coarse band" begin
        p = FE.Vehicle(bank = 0.8139)
        T = FE.make_truth_set(:varying, p; n = 50, seed = 2023)
        recs = [FE.run_filter(tr, :ekf, :matched, 0.0, p) for tr in T]
        vals = [m for (m, _, _) in FE.binned(recs, FE.nees_k_step, FE.BANDS)]
        @info "matched coarse-band k-NEES (60-40, 40-20, 20-10 km)" vals
        @test all(0.1 .< vals .< 3)
    end
end
