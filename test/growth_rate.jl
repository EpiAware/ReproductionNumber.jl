@testitem "GrowthRate closed form" begin
    using ReproductionNumber: GrowthRate
    using Distributions
    @test reproduction_number(GrowthRate(Gamma(2.5, 2.0)), 0.0) == 1
    for r in (-0.1, 0.05, 0.2)
        θ = 4.0
        @test reproduction_number(GrowthRate(Exponential(θ)), r) ≈ 1 + r * θ
        a = 2.5
        @test reproduction_number(GrowthRate(Gamma(a, θ)), r) ≈
            (1 + r * θ)^a
    end
    @inferred reproduction_number(GrowthRate(Gamma(2.5, 2.0)), 0.1)
end

@testitem "growth_rate inverts the closed form" begin
    using ReproductionNumber: GrowthRate
    using Distributions
    for gt in (Gamma(2.5, 2.0), Exponential(5.0), Erlang(3, 2.0))
        m = GrowthRate(gt)
        for r in (-0.15, -0.05, 0.0, 0.05, 0.15)
            @test growth_rate(m, reproduction_number(m, r)) ≈ r atol = 1.0e-8
        end
    end
end

@testitem "GrowthRate keeps the shape of its input" begin
    using ReproductionNumber: GrowthRate
    using Distributions
    m = GrowthRate(Gamma(2.5, 2.0))
    r = [0.1 0.12 0.08; 0.05 0.06 0.04]
    R = reproduction_number(m, r)
    @test size(R) == size(r)
    @test R[2, 3] == reproduction_number(m, r[2, 3])
    @test growth_rate(m, R) ≈ r
    @test length(reproduction_number(m, [0.05, 0.1, 0.15])) == 3
end

@testitem "GrowthRate on the discretised GT" begin
    using ReproductionNumber: GrowthRate
    using ComposableRecurrences, CensoredDistributions, Distributions
    CR = ComposableRecurrences
    gt = Gamma(2.5, 2.0)
    d = double_interval_censored(gt, Uniform(0.0, 1.0); interval = 1)
    @test_throws ArgumentError GrowthRate(d)
    m = GrowthRate(d; lags = 40)
    @test reproduction_number(m, 0.1) ==
        CR.growth_gain(Recurrence(d; lags = 40), 0.1)
    # A continuous GT discretised on lags gives the same result.
    @test reproduction_number(GrowthRate(gt; lags = 40), 0.1) ≈
        reproduction_number(m, 0.1)
    @test round(reproduction_number(m, 0.1); digits = 3) ≈ 1.605
    for r in (-0.05, 0.0, 0.1)
        @test growth_rate(m, reproduction_number(m, r)) ≈ r atol = 1.0e-8
    end
    masses = [0.2, 0.5, 0.3]
    @test reproduction_number(GrowthRate(masses), 0.1) ≈
        1 / sum(masses .* exp.(-0.1 .* (1:3)))
    @inferred reproduction_number(m, 0.1)
end
