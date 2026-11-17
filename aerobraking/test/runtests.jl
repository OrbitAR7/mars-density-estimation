using Test, Statistics, Random
include(joinpath(@__DIR__, "..", "src", "AeroBrake.jl"))
const AB = AeroBrake
const hp, nom = AB.solve_periapsis(0.15)
const qt, qc, qg, _ = AB.tune_q(hp; lead = 60, target = :peri)   # same frozen tuning as run.jl

@testset "AeroBrake" begin
    @testset "1 vacuum conserves energy and angular momentum" begin
        d = AB.Draw(0.0, 0.0, zeros(AB.NZ), zeros(AB.NW), 0.0)
        p = AB.simulate(AB.make_truth(hp, d; on = false); rtol = 1e-12, atol = 1e-9)
        @test abs(p.E1 - p.E0) / abs(p.E0) < 1e-9
        @test abs(p.L1 - p.L0) / abs(p.L0) < 1e-9
    end
    @testset "2 nominal peak heat rate 0.15 W/cm^2 within 1%" begin
        @test abs(nom.qpeak * AB.W_M2_TO_W_CM2 / 0.15 - 1) < 0.01
    end
    @testset "3 scalar filter, no waves, eps = 0, sigma_acc = 1e-4: c within 3 sigma" begin
        seeds = 20001:20100
        draws = [AB.draw(s; σeps = 0.0) for s in seeds]
        ps = [AB.simulate(AB.make_truth(hp, d)) for d in draws]
        outs = AB.run_all_filters(:scalar, ps, draws, 1e-4; q = (qt,))
        ok = count(zip(outs, ps)) do (o, p)
            abs(o.c[end] - p.c_true[end]) < 3 * sqrt(o.Pcc[end])
        end
        @test ok >= 90
    end
    @testset "4 two-state filter, no waves: recovers eps/H within 3 sigma" begin
        seeds = 30001:30100
        draws = [AB.draw(s) for s in seeds]
        ps = [AB.simulate(AB.make_truth(hp, d)) for d in draws]
        outs = AB.run_all_filters(:two, ps, draws, 1e-4; q = (qc, qg))
        ok = count(zip(outs, ps)) do (o, p)
            abs(o.g[end] - p.eps / AB.H_SCALE) < 3 * sqrt(o.Pgg[end])
        end
        @test ok >= 85
    end
    @testset "5 oracle wave floor matches the analytic formula within 15%" begin
        draws = [AB.draw(s; σeps = 0.0) for s in 1:300]
        ps = [AB.simulate(AB.make_truth(hp, d; σa = 0.15, La = 100.0)) for d in draws]
        for n in (5, 15, 40)
            e = map(ps) do p
                i = length(p.lead) - n
                Δs = (p.sp - p.s[i]) / 1e3
                ĉ = p.lb + exp(-Δs / p.La) * (p.c_true[i] - p.lb)
                p.qperi / AB.predicted_peak(ĉ, p) - 1
            end
            an = sqrt(mean(0.15^2 * (1 - exp(-2 * (p.sp - p.s[length(p.lead)-n]) / 1e3 / 100.0)) for p in ps))
            @test abs(sqrt(mean(abs2, e)) / an - 1) < 0.15
        end
    end
    @testset "6 seeded reproducibility" begin
        a, da = AB.make_passes(hp, 5:7; σa = 0.15, La = 100.0)
        b, db = AB.make_passes(hp, 5:7; σa = 0.15, La = 100.0)
        oa = AB.run_all_filters(:two, a, da, 1e-4; q = (qc, qg)); ob = AB.run_all_filters(:two, b, db, 1e-4; q = (qc, qg))
        @test all(a[i].qpeak == b[i].qpeak for i in 1:3)
        @test all(oa[i].c == ob[i].c for i in 1:3)
    end
    @testset "7 Matern-3/2 sampler: unit variance and stated autocorrelation" begin
        La = 50.0; λ = 2 / La
        zs = [AB.matern32_grid(La, randn(Xoshiro(900 + k), 2AB.NZ + 2)) for k in 1:100]
        @test abs(mean(var.(zs)) - 1) < 0.1                       # unit variance, 100 independent 4000 km tracks
        for lag in (1, 25)
            ρ = (1 + λ * lag) * exp(-λ * lag)
            est = mean(mean(z[1:end-lag] .* z[1+lag:end]) for z in zs)
            @test abs(est - ρ) < 0.05
        end
    end
end
