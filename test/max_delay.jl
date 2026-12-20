@testitem "max_delay defaults to the 1 - cutoff quantile" begin
    using ReproductionNumber: Incidence, Instantaneous, Case
    using ComposableRecurrences, CensoredDistributions, Distributions
    gt = Gamma(2.5, 2.0)
    Rt = fill(1.2, 10)
    history = fill(10.0, 25)
    # The 0.999 quantile is 20.5 days and the 0.99 quantile 15.1 days.
    for (kwargs, lags) in (((;), 21), ((; cutoff = 0.01), 16))
        y = reproduction_number(Incidence(gt; kwargs...), Rt; history)
        @test y == Recurrence(gt; lags)(Rt; history)
    end
    incidence = fill(12.0, 10)
    @test reproduction_number(Case(gt), incidence; history) ==
        reproduction_number(Case(gt; max_delay = 21), incidence; history)
    @test mean.(reproduction_number(Instantaneous(gt), incidence; history)) ==
        mean.(
        reproduction_number(
            Instantaneous(gt; max_delay = 21), incidence; history
        )
    )
end

@testitem "A truncated generation time runs to its upper bound" begin
    using ReproductionNumber: Incidence, GrowthRate
    using ComposableRecurrences, CensoredDistributions, Distributions
    gt = truncated(Gamma(2.5, 2.0); upper = 12.0)
    Rt = fill(1.2, 10)
    history = fill(10.0, 12)
    @test reproduction_number(Incidence(gt), Rt; history) ==
        Recurrence(gt; lags = 12)(Rt; history)
    @test reproduction_number(GrowthRate(gt), 0.1) ==
        ComposableRecurrences.growth_gain(Recurrence(gt; lags = 12), 0.1)
end

@testitem "A GT with no mgf is discretised by default" begin
    using ReproductionNumber: GrowthRate
    using ComposableRecurrences, CensoredDistributions, Distributions
    d = double_interval_censored(
        Gamma(2.5, 2.0), Uniform(0.0, 1.0); interval = 1
    )
    lags = ceil(Int, quantile(d, 0.999))
    @test reproduction_number(GrowthRate(d), 0.1) ==
        ComposableRecurrences.growth_gain(Recurrence(d; lags), 0.1)
end

@testitem "A max_delay that leaves out too much mass is an error" begin
    using ReproductionNumber: GrowthRate, Incidence, Instantaneous, Case
    using CensoredDistributions, Distributions
    gt = Gamma(2.5, 2.0)
    # 0.00125 of the mass lies past 20 days, and 0.0104 past 15.
    for method in (GrowthRate, Incidence, Instantaneous, Case)
        @test_throws "leaves out" method(gt; max_delay = 20)
        @test method(gt; max_delay = 20, cutoff = 2.0e-3) isa method
        @test_throws ArgumentError method(gt; max_delay = 15, cutoff = 2.0e-3)
        @test_throws ArgumentError method(gt; max_delay = 0)
        @test_throws ArgumentError method(gt; cutoff = 0.0)
        @test_throws ArgumentError method(gt; cutoff = 1.0)
    end
    # Daily masses already fix the lags.
    @test_throws ArgumentError Incidence([0.2, 0.5, 0.3]; max_delay = 3)
end
