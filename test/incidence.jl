@testitem "Incidence and Instantaneous alone and over strata" begin
    using ReproductionNumber: Incidence, Instantaneous
    using ComposableRecurrences, CensoredDistributions, Distributions
    # The GT masses from lag 1 with day 0 as the same-day weight.
    function kept(gt, lags)
        m = ComposableRecurrences.delay_masses(gt, lags)
        return Recurrence(m[2:end]; same_day = m[1])
    end
    gt = Gamma(2.5, 2.0)
    Rt = [fill(1.5, 30); fill(0.8, 30)]
    y = reproduction_number(Incidence(gt), Rt; history = fill(10.0, 20))
    # The default runs to the 0.999 quantile, 20.5 days, so to lag 21,
    # which is 22 lags from lag 0.
    @test y == kept(gt, 22)(Rt; history = fill(10.0, 20))
    @test size(y) == size(Rt)
    # Over strata, each stratum matches the stratum alone.
    Rm = permutedims([Rt 0.9 .* Rt])
    H = [fill(10.0, 1, 20); fill(4.0, 1, 20)]
    ym = reproduction_number(Incidence(gt), Rm; history = H)
    @test size(ym) == size(Rm)
    inst = Instantaneous(gt; window = 7)
    post = reproduction_number(inst, ym; history = H)
    @test size(post) == size(ym)
    for (i, h) in ((1, 10.0), (2, 4.0))
        history = fill(h, 20)
        @test ym[i, :] ≈ reproduction_number(Incidence(gt), Rm[i, :]; history)
        alone = reproduction_number(inst, ym[i, :]; history)
        @test shape.(post[i, :]) ≈ shape.(alone)
        @test scale.(post[i, :]) ≈ scale.(alone)
    end
end

@testitem "Incidence is flat at Rt = 1 with normalised GT masses" begin
    using ReproductionNumber: Incidence
    masses = [0.2, 0.5, 0.3]
    y = @inferred reproduction_number(
        Incidence(masses), ones(10); history = fill(5.0, 3)
    )
    @test all(≈(5.0), y)
end
