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

@testitem "GrowthRate closed form for a composite GT" begin
    using ReproductionNumber: GrowthRate
    using Distributions, ConvolvedDistributions
    # The mgf of a sum of independent delays is the product of their mgfs.
    a, b = Gamma(2.0, 1.5), Gamma(1.5, 1.0)
    gt = convolved(a, b)
    for r in (-0.05, 0.1)
        @test reproduction_number(GrowthRate(gt), r) ≈
            1 / (mgf(a, -r) * mgf(b, -r))
    end
    @test reproduction_number(
        GrowthRate(gt), growth_rate(GrowthRate(gt), 1.5)
    ) ≈ 1.5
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

@testitem "growth_rate finds its root in few mgf calls" begin
    using ReproductionNumber: GrowthRate
    using Distributions
    # A Gamma GT that counts its mgf calls.
    struct CountedGamma <: ContinuousUnivariateDistribution
        law::Gamma{Float64}
        calls::Base.RefValue{Int}
    end
    function Distributions.mgf(d::CountedGamma, t::Real)
        d.calls[] += 1
        return mgf(d.law, t)
    end
    Distributions.mean(d::CountedGamma) = mean(d.law)
    function calls(law, R)
        n = Ref(0)
        ReproductionNumber._euler_lotka_root(CountedGamma(law, n), R)
        return n[]
    end
    # Bisection took 67 calls above R = 1 and 186 to 387 below.
    @test calls(Gamma(2.5, 2.0), 1.5) <= 20
    @test calls(Gamma(2.5, 2.0), 0.8) <= 110
    # An integer shape, whose mgf formula still evaluates past its pole at
    # t = 0.5, with the root close to the pole.
    @test calls(Gamma(2.0, 2.0), 0.05) <= 110
    r = growth_rate(GrowthRate(Gamma(2.0, 2.0)), 0.05)
    @test mgf(Gamma(2.0, 2.0), -r) * 0.05 ≈ 1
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
    # The GT masses from lag 1 with day 0 as the same-day weight.
    function kept(gt, lags)
        m = ComposableRecurrences.delay_masses(gt, lags)
        return Recurrence(m[2:end]; same_day = m[1])
    end
    CR = ComposableRecurrences
    gt = Gamma(2.5, 2.0)
    d = double_interval_censored(gt, Uniform(0.0, 1.0); interval = 1)
    # A max_delay of 40 caps the default, which runs to lag 21.
    m = GrowthRate(d; max_delay = 40)
    @test reproduction_number(m, 0.1) ==
        CR.growth_gain(kept(d, 22), 0.1)
    # A continuous GT discretised on the same lags gives the same result.
    @test reproduction_number(GrowthRate(gt; max_delay = 40), 0.1) ≈
        reproduction_number(m, 0.1)
    # With day 0 kept, it is close to the closed form's 1.577.
    @test round(reproduction_number(m, 0.1); digits = 3) ≈ 1.576
    for r in (-0.05, 0.0, 0.1)
        @test growth_rate(m, reproduction_number(m, r)) ≈ r atol = 1.0e-8
    end
    masses = [0.2, 0.5, 0.3]
    @test reproduction_number(GrowthRate(masses), 0.1) ≈
        1 / sum(masses .* exp.(-0.1 .* (1:3)))
    @inferred reproduction_number(m, 0.1)
end

@testitem "growth_rate's derivative is exact in any time unit" begin
    using ReproductionNumber: GrowthRate
    using Distributions, ForwardDiff
    # The same Gamma GT in days and in seconds.
    s = 86400.0
    days(R) = growth_rate(GrowthRate(Gamma(2.5, 2.0)), R)
    secs(R) = growth_rate(GrowthRate(Gamma(2.5, 2.0 * s)), R) * s
    for R in (0.7, 1.0, 1.5)
        ∂ = ForwardDiff.derivative(days, R)
        @test ForwardDiff.derivative(secs, R) ≈ ∂
    end
    # For an Exponential GT with mean 5, r = (R - 1) / 5, also next to the
    # pole at small R.
    e(R) = growth_rate(GrowthRate(Exponential(5.0)), R)
    for R in (5.0e-5, 1.0e-5, 1.0, 2.0)
        @test e(R) ≈ (R - 1) / 5
        @test ForwardDiff.derivative(e, R) ≈ 0.2
    end
end

@testitem "R's derivative at a growth rate of zero is the GT mean" begin
    using ReproductionNumber: GrowthRate
    using Distributions, ForwardDiff
    gts = (Uniform(1.0, 3.0), TriangularDist(1.0, 3.0, 2.0), Gamma(2.5, 2.0))
    for gt in gts
        f(r) = reproduction_number(GrowthRate(gt), r)
        @test f(0.0) == 1
        @test ForwardDiff.derivative(f, 0.0) ≈ mean(gt)
    end
end
