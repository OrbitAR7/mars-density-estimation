using Test, Statistics, Random
include(joinpath(@__DIR__, "..", "src", "AeroCampaign.jl"))
const AC = AeroCampaign
const AB = AC.AB
const d0 = AB.Draw(0.0, 0.0, zeros(AB.NZ), zeros(AB.NW), 0.0)

@testset "AeroCampaign" begin
    @testset "pass model: default apoapsis unchanged, other apoapsis is the requested orbit" begin
        hp = 111.363e3
        a = AB.simulate(AB.make_truth(hp, d0)); b = AB.simulate(AB.make_truth(hp, d0); ra = AB.R_APO)
        @test a.qpeak == b.qpeak && a.E1 == b.E1
        ra = 15e6
        x0 = AB.initial_state(hp, ra)
        @test abs(AB.energy(x0) / (-AB.MU / (AB.R_MARS + hp + ra)) - 1) < 1e-12
    end
    @testset "two-body: post-pass orbit in vacuum and apoapsis maneuvers" begin
        hp, ra = 110e3, 20e6
        p = AB.simulate(AB.make_truth(hp, d0; on = false); ra, rtol = 1e-12, atol = 1e-9)
        ra1, rp1 = AC.post_orbit(p)
        @test abs(ra1 - ra) < 1.0 && abs(rp1 - (AB.R_MARS + hp)) < 1.0
        for hcmd in (105e3, 112e3, 118e3)
            h, dv, dva = AC.apo_maneuver(hp, hcmd, ra, 0.0)
            @test abs(h - hcmd) < 1.0
            @test dv == dva && sign(dv) == sign(hcmd - hp)
        end
        # the maneuver keeps the apoapsis: integrate the post-burn state in vacuum
        h, dv, _ = AC.apo_maneuver(hp, 115e3, ra, 0.0)
        p2 = AB.simulate(AB.make_truth(h, d0; on = false); ra, rtol = 1e-12, atol = 1e-9)
        ra2, rp2 = AC.post_orbit(p2)
        @test abs(ra2 - ra) < 1.0 && abs(rp2 - (AB.R_MARS + 115e3)) < 1.0
        @test abs(dv) < 1.0                                   # a 5 km periapsis raise costs well under 1 m/s at apoapsis
        @test abs(AC.solve_hp(AC.logq_model(108e3, ra, 0.2), ra, 0.2) - 108e3) < 0.05
    end
    @testset "AR(1) orbit-to-orbit sampler: stationary variance and lag-one correlation" begin
        for ρ in (0.0, 0.5, 0.95)
            bs = [AC.ar1(randn(Xoshiro(k), 400), 0.3, ρ) for k in 1:400]
            @test abs(mean(var.(bs)) / 0.09 - 1) < 0.1 + (ρ > 0.9 ? 0.1 : 0.0)
            v1 = mean(b[1]^2 for b in bs)                       # stationary from the first pass
            @test abs(v1 / 0.09 - 1) < 0.2
            r = mean(cor(b[1:end-1], b[2:end]) for b in bs)
            @test abs(r - ρ) < 0.02
        end
    end
    @testset "pass-to-pass Kalman filter is consistent when its model is the truth" begin
        st = AC.DensityStats(ρ = 0.8)
        R = 0.01
        ratio = zeros(4); ks = (1, 5, 20, 60)
        nrun = 2000
        for k in 1:nrun
            rng = Xoshiro(70000 + k)
            μ = st.σmu * randn(rng); m = μ .+ AC.ar1(randn(rng, 60), st.σb, st.ρ)
            f = AC.PassKF(st.σmu, st.σb, st.ρ)
            for n in 1:60
                j = findfirst(==(n), ks)
                j === nothing || (ratio[j] += (m[n] - AC.kf_mean(f))^2 / AC.kf_var(f) / nrun)
                AC.kf_update!(f, m[n] + sqrt(R) * randn(rng), R); AC.kf_step!(f)
            end
        end
        @test all(0.9 .< ratio .< 1.1)                     # 95% chi-square bound for 2000 runs: about [0.94, 1.06]
    end
    @testset "oracle with no in-pass variability stays in the corridor" begin
        st = AC.DensityStats(ρ = 0.8, σeps = 0.0, σa = 0.0)
        cal = AC.calibrate(60001:60010; st)
        @test cal.spk < 0.01
        c = AC.Controller(name = "oracle", predictor = :oracle)
        for s in 1:3
            r = AC.run_campaign(c, AC.campaign_draw(s), st, cal)
            @test all(AC.Q_L .<= r.q .<= AC.Q_U)
            @test maximum(abs.(log.(r.q) .- r.lqhat)) < 0.03
        end
    end
    @testset "common random numbers and reproducibility" begin
        d = AC.campaign_draw(7)
        a = AC.campaign_truth(d, AC.DensityStats(ρ = 0.5)); b = AC.campaign_truth(AC.campaign_draw(7), AC.DensityStats(ρ = 0.5))
        @test a.m == b.m
        st = AC.DensityStats()
        cal = AC.calibrate(60001:60005; st)
        c = AC.Controller(name = "kf", predictor = :kf, summary = :avg)
        r1 = AC.run_campaign(c, AC.campaign_draw(3), st, cal); r2 = AC.run_campaign(c, AC.campaign_draw(3), st, cal)
        @test r1.q == r2.q && r1.dv == r2.dv
        rt = AC.run_many(c, [3, 4], st, cal)
        @test rt[1].q == r1.q
    end
    @testset "daily cadence: at most one maneuver per 24 h period" begin
        st = AC.DensityStats(ρ = 0.0, σb = 0.4)
        cal = AC.calibrate(60001:60005; st)
        c = AC.Controller(name = "ground", predictor = :persist, summary = :track, cadence = :daily)
        r = AC.run_campaign(c, AC.campaign_draw(11), st, cal)
        days = floor.(Int, r.t[r.dv .!= 0] ./ AC.DAY)
        @test length(days) > 5 && allunique(days)
    end
end
