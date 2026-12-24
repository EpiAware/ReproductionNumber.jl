@testitem "max_delay defaults to the 1 - cutoff quantile" begin
    using ReproductionNumber: Incidence, Instantaneous, Case
    using ComposableRecurrences, CensoredDistributions, Distributions
    # The GT masses from lag 1 with day 0 as the same-day weight.
    function kept(gt, lags)
        m = ComposableRecurrences.delay_masses(gt, lags)
        return Recurrence(m[2:end]; same_day = m[1])
    end
    gt = Gamma(2.5, 2.0)
    Rt = fill(1.2, 10)
    history = fill(10.0, 25)
    # The 0.999 quantile is 20.5 days and the 0.99 quantile 15.1 days, so
    # the kernels run to lags 21 and 16, read from lag 0.
    for (kwargs, lags) in (((;), 22), ((; cutoff = 0.01), 17))
        y = reproduction_number(Incidence(gt; kwargs...), Rt; history)
        @test y == kept(gt, lags)(Rt; history)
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

@testitem "The default kernel keeps all but cutoff of the GT mass" begin
    using ReproductionNumber: Incidence
    using ComposableRecurrences, CensoredDistributions, Distributions
    CR = ComposableRecurrences
    lags_of(gt; kwargs...) = ReproductionNumber._gt_lags(gt, nothing, 1.0e-3)
    # The masses the kernel reads, lags 0 to max_delay. ComposedDistributions
    # keeps 0.99934 of each of the first three on the same lags.
    for gt in (Gamma(2.5, 2.0), NegativeBinomial(3, 0.4), Poisson(8))
        masses = CR.delay_masses(gt, lags_of(gt))
        @test sum(masses) >= 1 - 1.0e-3
        @test sum(masses) ≈ 0.99934 atol = 5.0e-5
    end
    gt = LogNormal(1.5, 0.5)
    @test sum(CR.delay_masses(gt, lags_of(gt))) >= 1 - 1.0e-3
    # A GT on a whole-day bound keeps the mass on that bound.
    for gt in (Dirac(3.0), truncated(Poisson(8); upper = 10))
        @test sum(CR.delay_masses(gt, lags_of(gt))) ≈ 1
    end
    y = reproduction_number(
        Incidence(Dirac(3.0)), fill(1.0, 6); history = fill(5.0, 3)
    )
    @test all(≈(5.0), y)
end

@testitem "A truncated generation time runs to its upper bound" begin
    using ReproductionNumber: Incidence, GrowthRate
    using ComposableRecurrences, CensoredDistributions, Distributions
    # The GT masses from lag 1 with day 0 as the same-day weight.
    function kept(gt, lags)
        m = ComposableRecurrences.delay_masses(gt, lags)
        return Recurrence(m[2:end]; same_day = m[1])
    end
    gt = truncated(Gamma(2.5, 2.0); upper = 12.0)
    Rt = fill(1.2, 10)
    history = fill(10.0, 13)
    @test reproduction_number(Incidence(gt), Rt; history) ==
        kept(gt, 13)(Rt; history)
    @test reproduction_number(GrowthRate(gt), 0.1) ==
        ComposableRecurrences.growth_gain(kept(gt, 13), 0.1)
end

@testitem "A GT with no mgf is discretised by default" begin
    using ReproductionNumber: GrowthRate
    using ComposableRecurrences, CensoredDistributions, Distributions
    # The GT masses from lag 1 with day 0 as the same-day weight.
    function kept(gt, lags)
        m = ComposableRecurrences.delay_masses(gt, lags)
        return Recurrence(m[2:end]; same_day = m[1])
    end
    d = double_interval_censored(
        Gamma(2.5, 2.0), Uniform(0.0, 1.0); interval = 1
    )
    lags = ceil(Int, quantile(d, 0.999)) + 1
    @test reproduction_number(GrowthRate(d), 0.1) ==
        ComposableRecurrences.growth_gain(kept(d, lags), 0.1)
end

@testitem "max_delay sets the number of days" begin
    using ReproductionNumber: Incidence
    using ComposableRecurrences, CensoredDistributions, Distributions
    gt = Gamma(2.5, 2.0)
    Rt = fill(1.2, 10)
    history = fill(10.0, 25)
    # The default runs to day 21, where the mass left is under the cutoff.
    @test ReproductionNumber._gt_lags(gt, nothing, 1.0e-3) == 22
    @test reproduction_number(Incidence(gt; max_delay = 21), Rt; history) ==
        reproduction_number(Incidence(gt), Rt; history)
    # A longer one keeps more of the GT mass, whatever the GT.
    for max_delay in (30, 100.0)
        @test ReproductionNumber._gt_lags(gt, max_delay, 1.0e-3) ==
            Int(max_delay) + 1
    end
    @test reproduction_number(Incidence(gt; max_delay = 30), Rt; history) ==
        reproduction_number(
        Incidence(ComposableRecurrences.Recurrence(gt; lags = 31)), Rt;
        history
    )
    # An infinite one is an error, as the number of days must be finite.
    @test_throws "must be a finite number" Incidence(gt; max_delay = Inf)
    # A fractional one is rounded up to a whole day.
    @test ReproductionNumber._gt_lags(gt, 20.2, 2.0e-3) == 22
    # The default is the shortest length within the cutoff, so a shorter one
    # leaves out too much.
    msg = "raise `max_delay` to at least 21"
    @test_throws msg Incidence(gt; max_delay = 19.5)
end

@testitem "A max_delay that leaves out too much mass is an error" begin
    using ReproductionNumber: GrowthRate, Incidence, Instantaneous, Case
    using CensoredDistributions, Distributions
    gt = Gamma(2.5, 2.0)
    # 0.00125 of the mass lies past 20 days, and 0.0104 past 15.
    for method in (GrowthRate, Incidence, Instantaneous, Case)
        msg = "raise `max_delay` to at least 21"
        @test_throws msg method(gt; max_delay = 20)
        @test method(gt; max_delay = 20, cutoff = 2.0e-3) isa method
        @test_throws ArgumentError method(gt; max_delay = 15, cutoff = 2.0e-3)
        for bad in (0, 0.5, -1, NaN, "20")
            @test_throws ArgumentError method(gt; max_delay = bad)
        end
        for bad in (0.0, 1.0, "0.01")
            @test_throws ArgumentError method(gt; cutoff = bad)
        end
    end
    # Daily masses already fix the lags.
    @test_throws ArgumentError Incidence([0.2, 0.5, 0.3]; max_delay = 3)
end

@testitem "The max_delay error also stops a gradient" begin
    using ReproductionNumber: Incidence
    using CensoredDistributions, Distributions, ForwardDiff
    # The cut-off mass is checked on the parameter values, so a gradient
    # through a too-short max_delay raises the same error.
    f(θ) = sum(
        reproduction_number(
            Incidence(Gamma(θ[1], θ[2]); max_delay = 20), fill(1.2, 5);
            history = fill(10.0, 20)
        )
    )
    @test_throws "raise `max_delay` to at least 21" ForwardDiff.gradient(
        f, [2.5, 2.0]
    )
    g(θ) = sum(
        reproduction_number(
            Incidence(Gamma(θ[1], θ[2]); max_delay = 25), fill(1.2, 5);
            history = fill(10.0, 25)
        )
    )
    @test all(isfinite, ForwardDiff.gradient(g, [2.5, 2.0]))
end
