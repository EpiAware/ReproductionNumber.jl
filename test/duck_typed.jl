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
    # The law for p need not be a Distributions type either.
    @test mean(controlled(duck, DuckLaw(Beta(2.0, 4.0)))) ≈ mean(law) / 3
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
    for bad in (2.0, 3, [0.2, 0.5, 0.3], nothing, "law")
        @test_throws ArgumentError reproduction_number(Offspring(), bad)
        @test_throws ArgumentError extinction_probability(bad; generations = 5)
        @test_throws ArgumentError controlled(bad, 0.5)
        @test_throws ArgumentError transmission_share(bad; top = 0.2)
        @test_throws ArgumentError case_share(bad; top = 0.2)
    end
    @test_throws ArgumentError GrowthRate(2.0)
    @test_throws ArgumentError Incidence(2.0)
end

@testitem "Errors name the law and the methods it needs" setup = [
    DuckLaws,
] begin
    using ReproductionNumber: Offspring
    msg = "must be a law with `mean` and `minimum`, got a value of type Float64"
    @test_throws msg reproduction_number(Offspring(), 2.0)
    # An array of numbers is not an array of laws.
    msg = "or an array of laws, got a Vector{Float64}"
    @test_throws msg reproduction_number(Offspring(), [0.2, 0.5, 0.3])
    @test reproduction_number(Offspring(), [Poisson(1.0), Poisson(2.0)]) ==
        [1.0, 2.0]
    # A law for p needs its range.
    struct NoRange end
    msg = "law for `p` must be a law with `minimum` and `maximum`"
    @test_throws msg controlled(DuckLaw(Poisson(2.0)), NoRange())
    msg = "must be a law with `minimum` and `pgf`"
    @test_throws msg extinction_probability(NoRange(); generations = 5)
end

@testitem "A law may declare its methods on an abstract supertype" begin
    using ReproductionNumber: Offspring, _has_law_method
    using Distributions: mean
    import Distributions
    abstract type AbstractLaw end
    struct SubLaw <: AbstractLaw end
    Distributions.mean(::AbstractLaw) = 2.0
    Distributions.minimum(::AbstractLaw) = 0
    Base.eltype(::Type{<:AbstractLaw}) = Int
    @test reproduction_number(Offspring(), SubLaw()) == 2.0
    @test _has_law_method(mean, Tuple{SubLaw})
    # A method that takes anything is not a method for the law, whether its
    # argument is untyped or a bare type variable.
    catch_all(x) = x
    any_type(x::T) where {T} = x
    @test !_has_law_method(catch_all, Tuple{SubLaw})
    @test !_has_law_method(any_type, Tuple{SubLaw})
    # A method defined after the first check is seen.
    later(::Int) = 1
    @test !_has_law_method(later, Tuple{SubLaw})
    @eval later(::AbstractLaw) = 1
    @test Base.invokelatest(_has_law_method, later, Tuple{SubLaw})
end

@testitem "The law check costs nothing on repeat calls" begin
    using ReproductionNumber: Offspring
    using Distributions: NegativeBinomial
    # The first call caches the check for the law's type, so later calls
    # allocate nothing.
    function repeat_allocs(f, law)
        f(law)
        return @allocated f(law)
    end
    law = NegativeBinomial(0.5, 0.2)
    @test repeat_allocs(law -> reproduction_number(Offspring(), law), law) == 0
    @test repeat_allocs(law -> controlled(law, 0.3), law) == 0
end
