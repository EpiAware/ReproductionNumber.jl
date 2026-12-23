@testitem "Incidence equals the direct ComposableRecurrences call" begin
    using ReproductionNumber: Incidence
    using ComposableRecurrences, CensoredDistributions, Distributions
    # The GT masses from lag 1 with day 0 as the same-day weight.
    function kept(gt, lags)
        m = ComposableRecurrences.delay_masses(gt, lags)
        return Recurrence(m[2:end]; same_day = m[1])
    end
    gt = Gamma(2.5, 2.0)
    Rt = [fill(1.5, 30); fill(0.8, 30)]
    history = fill(10.0, 20)
    y = reproduction_number(Incidence(gt), Rt; history = history)
    # The default runs to the 0.999 quantile, 20.5 days, so to lag 21,
    # which is 22 lags from lag 0.
    @test y == kept(gt, 22)(Rt; history = history)
    @test size(y) == size(Rt)
end

@testitem "Incidence is flat at Rt = 1 with normalised GT masses" begin
    using ReproductionNumber: Incidence
    masses = [0.2, 0.5, 0.3]
    y = reproduction_number(
        Incidence(masses), ones(10); history = fill(5.0, 3)
    )
    @test all(≈(5.0), y)
    @inferred reproduction_number(
        Incidence(masses), ones(10); history = fill(5.0, 3)
    )
end

@testitem "Incidence over strata matches each stratum alone" begin
    using ReproductionNumber: Incidence
    using CensoredDistributions, Distributions
    m = Incidence(Gamma(2.5, 2.0))
    Rt = [fill(1.5, 30); fill(0.8, 30)]
    Rm = permutedims([Rt 0.9 .* Rt])
    history = [fill(10.0, 1, 20); fill(4.0, 1, 20)]
    y = reproduction_number(m, Rm; history = history)
    @test size(y) == size(Rm)
    @test y[1, :] ≈ reproduction_number(m, Rt; history = fill(10.0, 20))
    @test y[2, :] ≈
        reproduction_number(m, 0.9 .* Rt; history = fill(4.0, 20))
end
