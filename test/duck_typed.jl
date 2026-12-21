@testsnippet DuckLaws begin
    using Distributions, ComposableRecurrences, ConvolvedDistributions
    import Distributions: pdf, cdf, logpdf, ccdf, quantile, mean, var,
        maximum, minimum, mgf
    # A law that is not a `Distribution`: it forwards the methods it has to
    # the law it wraps, as a user-defined law would implement them.
    struct DuckLaw{D}
        law::D
    end
    for f in (:pdf, :cdf, :logpdf, :ccdf, :quantile, :mgf)
        @eval $f(d::DuckLaw, x::Real) = $f(d.law, x)
    end
    for f in (:mean, :var, :maximum, :minimum)
        @eval $f(d::DuckLaw) = $f(d.law)
    end
    Base.eltype(::Type{DuckLaw{D}}) where {D} = eltype(D)
    ConvolvedDistributions.pgf(d::DuckLaw, s::Real) =
        ConvolvedDistributions.pgf(d.law, s)
    function ComposableRecurrences.delay_masses(d::DuckLaw, lags; width = 1)
        return ComposableRecurrences.delay_masses(d.law, lags; width)
    end
end

@testitem "Offspring summaries take a duck-typed law" setup = [DuckLaws] begin
    using ReproductionNumber: Offspring
    law = NegativeBinomial(0.5, 0.2)
    duck = DuckLaw(law)
    @test !(duck isa Distribution)
    @test reproduction_number(Offspring(), duck) == reproduction_number(
        Offspring(), law
    )
    @test extinction_probability(duck; generations = 50) ≈
        extinction_probability(law; generations = 50)
    for top in (0.1, 0.2, 0.5)
        @test transmission_share(duck; top) ≈ transmission_share(law; top)
        @test case_share(duck; top) ≈ case_share(law; top)
    end
end

@testitem "controlled takes duck-typed laws" setup = [DuckLaws] begin
    using ReproductionNumber: Offspring
    law = NegativeBinomial(0.5, 0.2)
    duck = DuckLaw(law)
    @test reproduction_number(Offspring(), controlled(duck, 0.3)) ≈
        0.3 * mean(law)
    @test mean(controlled(duck, Beta(2.0, 4.0))) ≈ mean(law) / 3
    # A law for p with all its mass at one value is the fixed-p law.
    @test mean(controlled(duck, Dirac(0.3))) ≈ 0.3 * mean(law)
end

@testitem "GT methods take a duck-typed law" setup = [DuckLaws] begin
    using ReproductionNumber: GrowthRate, Incidence, Instantaneous, Case
    using CensoredDistributions
    gt = Gamma(2.5, 2.0)
    duck = DuckLaw(gt)
    # The closed form, through the law's `mgf`.
    @test reproduction_number(GrowthRate(duck), 0.1) ≈
        reproduction_number(GrowthRate(gt), 0.1)
    # The discretised GT, through its `delay_masses`, `cdf` and `maximum`.
    @test reproduction_number(GrowthRate(duck; max_delay = 30), 0.1) ≈
        reproduction_number(GrowthRate(gt; max_delay = 30), 0.1)
    Rt = fill(1.2, 10)
    history = fill(10.0, 22)
    y = reproduction_number(Incidence(gt), Rt; history)
    @test reproduction_number(Incidence(duck), Rt; history) ≈ y
    @test mean.(reproduction_number(Instantaneous(duck), y; history)) ≈
        mean.(reproduction_number(Instantaneous(gt), y; history))
    @test reproduction_number(Case(duck), y; history) ≈
        reproduction_number(Case(gt), y; history)
end

@testitem "A number or an array is not a law" begin
    using ReproductionNumber: GrowthRate, Incidence, Offspring
    for bad in (2.0, 3, [0.2, 0.5, 0.3])
        @test_throws ArgumentError reproduction_number(Offspring(), bad)
        @test_throws ArgumentError extinction_probability(bad; generations = 5)
        @test_throws ArgumentError controlled(bad, 0.5)
        @test_throws ArgumentError transmission_share(bad; top = 0.2)
        @test_throws ArgumentError case_share(bad; top = 0.2)
    end
    @test_throws ArgumentError GrowthRate(2.0)
    @test_throws ArgumentError Incidence(2.0)
end
