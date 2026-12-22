@testitem "GrowthRate refuses a decline past the mgf pole" begin
    using ReproductionNumber: GrowthRate
    using Distributions
    # The mgf of Exponential(5) is infinite at -r >= 0.2.
    m = GrowthRate(Exponential(5.0))
    @test reproduction_number(m, -0.1) ≈ 0.5
    @test_throws DomainError reproduction_number(m, -0.3)
    # A Gamma with a fractional shape throws past the pole in Distributions.
    @test_throws DomainError reproduction_number(
        GrowthRate(Gamma(2.5, 2.0)), -0.6
    )
end

@testitem "growth_rate solves far from R = 1" begin
    using ReproductionNumber: GrowthRate
    using Distributions
    cases = (
        (Gamma(2.5, 2.0), 50.0, 1.8909),
        (Gamma(2.5, 2.0), 0.001, -0.4685),
        (Uniform(1.0, 10.0), 1000.0, 3.4672),
        (Uniform(1.0, 10.0), 0.001, -0.9),
        (Exponential(5.0), 0.2, -0.16),
    )
    for (gt, R, r) in cases
        m = GrowthRate(gt)
        @test growth_rate(m, R) ≈ r atol = 1.0e-4
        @test reproduction_number(m, growth_rate(m, R)) ≈ R rtol = 1.0e-8
    end
    # A root far out, where Newton's method from the start overshoots.
    m = GrowthRate(Gamma(0.1, 50.0))
    @test reproduction_number(m, growth_rate(m, 1000.0)) ≈ 1000 rtol = 1.0e-8
    @test growth_rate(GrowthRate(Gamma(2.5, 2.0)), 1.0) == 0
    @inferred growth_rate(GrowthRate(Gamma(2.5, 2.0)), 1.5)
end

@testitem "growth_rate refuses an R no rate gives" begin
    using ReproductionNumber: GrowthRate
    using Distributions
    m = GrowthRate(Gamma(2.5, 2.0))
    @test_throws DomainError growth_rate(m, 0.0)
    @test_throws DomainError growth_rate(m, -1.0)
    # Poisson(1) puts exp(-1) of its mass at zero, so R = 1 / M(-r) stays
    # below e.
    @test_throws DomainError growth_rate(GrowthRate(Poisson(1.0)), 3.0)
    @test growth_rate(GrowthRate(Poisson(1.0)), 2.5) > 0
end

@testitem "growth_rate differentiates through the root" begin
    using ReproductionNumber: GrowthRate
    using Distributions, ForwardDiff
    f(R) = growth_rate(GrowthRate(Gamma(2.5, 2.0)), R)
    for R in (0.01, 1.5, 50.0)
        h = 1.0e-6 * R
        @test ForwardDiff.derivative(f, R) ≈ (f(R + h) - f(R - h)) / 2h rtol =
            1.0e-6
    end
    g(a) = growth_rate(GrowthRate(Gamma(a, 2.0)), 1.5)
    @test ForwardDiff.derivative(g, 2.5) ≈
        (g(2.5 + 1.0e-6) - g(2.5 - 1.0e-6)) / 2.0e-6 rtol = 1.0e-6
end

@testitem "GrowthRate refuses a time-varying recurrence" begin
    using ReproductionNumber: GrowthRate
    using ComposableRecurrences: Recurrence, TimeVarying
    r = Recurrence(TimeVarying([0.8 0.7; 0.2 0.3]))
    @test_throws "no single growth rate" GrowthRate(r)
    @test GrowthRate(Recurrence([0.2, 0.5, 0.3])) isa GrowthRate
end
