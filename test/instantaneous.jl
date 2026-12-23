@testsnippet LoopReference begin
    using Distributions
    # A loop implementation of the instantaneous Rt posterior, independent of
    # ComposableRecurrences.
    function loop_reference(w, I, history, window, prior)
        L, T = length(w), length(I)
        x = [history[(end - L + 1):end]; I]
        Λ = [sum(w[l] * x[L + t - l] for l in 1:L) for t in 1:T]
        a, b = params(prior)
        return map(1:T) do t
            s = max(1, t - window + 1):t
            Gamma(a + sum(I[s]), 1 / (1 / b + sum(Λ[s])))
        end
    end
end

@testitem "Instantaneous matches a loop implementation" setup = [LoopReference] begin
    using ReproductionNumber: Instantaneous
    w = [0.1, 0.3, 0.4, 0.2]
    I = [12.0, 15, 20, 18, 25, 30, 28, 35, 33, 40]
    history = [5.0, 7, 8, 10]
    prior = Gamma(1.0, 5.0)
    post = reproduction_number(
        Instantaneous(w; window = 3, prior = prior), I; history = history
    )
    ref = loop_reference(w, I, history, 3, prior)
    @test size(post) == size(I)
    @test shape.(post) ≈ shape.(ref)
    @test scale.(post) ≈ scale.(ref)
    @inferred reproduction_number(
        Instantaneous(w; window = 3, prior = prior), I; history = history
    )
end

@testitem "Instantaneous uses CR pressure for the total infectiousness" begin
    using ComposableRecurrences
    CR = ComposableRecurrences
    w = [0.1, 0.3, 0.4, 0.2]
    I = [12.0, 15, 20, 18]
    history = [5.0, 7, 8, 10]
    Λ = CR.pressure(Recurrence(w), I; history = history)
    x = [history; I]
    @test Λ ≈ [sum(w[l] * x[4 + t - l] for l in 1:4) for t in 1:4]
end

@testitem "Instantaneous posterior mean tends to 1 at constant incidence" begin
    using ReproductionNumber: Instantaneous
    using Distributions
    w = [0.2, 0.5, 0.3]
    post = reproduction_number(
        Instantaneous(w; window = 50), fill(100.0, 60); history = fill(100.0, 3)
    )
    @test mean(post[end]) ≈ 1 atol = 1.0e-3
end

@testitem "Instantaneous over strata matches each stratum alone" begin
    using ReproductionNumber: Instantaneous
    using CensoredDistributions, Distributions
    m = Instantaneous(Gamma(2.5, 2.0); window = 7)
    I1 = 10.0 .* exp.(0.05 .* (1:30))
    I2 = 4.0 .* exp.(-0.02 .* (1:30))
    H = [fill(8.0, 1, 20); fill(5.0, 1, 20)]
    post = reproduction_number(m, permutedims([I1 I2]); history = H)
    @test size(post) == (2, 30)
    for (i, Ii, h) in ((1, I1, 8.0), (2, I2, 5.0))
        alone = reproduction_number(m, Ii; history = fill(h, 20))
        @test shape.(post[i, :]) ≈ shape.(alone)
        @test scale.(post[i, :]) ≈ scale.(alone)
    end
end

@testitem "Instantaneous checks its window" begin
    using ReproductionNumber: Instantaneous
    @test_throws ArgumentError Instantaneous([0.5, 0.5]; window = 0)
end

@testitem "Instantaneous uses each day alone by default" begin
    using ReproductionNumber: Instantaneous
    using Distributions
    w = [0.2, 0.5, 0.3]
    I = [10.0, 30, 5, 20]
    history = fill(10.0, 3)
    post = reproduction_number(Instantaneous(w), I; history = history)
    one_day = reproduction_number(
        Instantaneous(w; window = 1), I; history = history
    )
    @test Instantaneous(w).window == 1
    @test shape.(post) == shape.(one_day)
    @test scale.(post) == scale.(one_day)
end

@testitem "Instantaneous matches a hand-worked posterior" begin
    using ReproductionNumber: Instantaneous
    using Distributions
    # GT masses 0.2, 0.5, 0.3 on lags 1 to 3; history 2, 4, 6 (6 the day
    # before day 1); incidence 5, 8, 10, 6; the EpiEstim-style prior with
    # mean 5 and sd 5 is Gamma(1, 5), shape a = 1 and rate 1/b = 0.2.
    # Pressure:
    #   Λ1 = 0.2*6 + 0.5*4 + 0.3*2 = 3.8
    #   Λ2 = 0.2*5 + 0.5*6 + 0.3*4 = 5.2
    #   Λ3 = 0.2*8 + 0.5*5 + 0.3*6 = 5.9
    #   Λ4 = 0.2*10 + 0.5*8 + 0.3*5 = 7.5
    # Posterior Gamma(a + ΣI, 1 / (1/b + ΣΛ)) over the window:
    #   window 1: shapes 6, 9, 11, 7; rates 4.0, 5.4, 6.1, 7.7
    #   window 3: day 1 and 2 cut short; shapes 1+5, 1+13, 1+23, 1+24 =
    #     6, 14, 24, 25; rates 0.2+3.8, 0.2+9.0, 0.2+14.9, 0.2+18.6 =
    #     4.0, 9.2, 15.1, 18.8
    w = [0.2, 0.5, 0.3]
    history = [2.0, 4.0, 6.0]
    I = [5.0, 8.0, 10.0, 6.0]
    prior = Gamma(1.0, 5.0)
    @test mean(prior) == 5
    @test std(prior) == 5
    expected = Dict(
        1 => ([6.0, 9.0, 11.0, 7.0], [4.0, 5.4, 6.1, 7.7]),
        3 => ([6.0, 14.0, 24.0, 25.0], [4.0, 9.2, 15.1, 18.8]),
    )
    for (window, (shapes, rates)) in expected
        m = Instantaneous(w; window = window, prior = prior)
        post = reproduction_number(m, I; history = history)
        ref = Gamma.(shapes, inv.(rates))
        @test shape.(post) ≈ shapes
        @test inv.(scale.(post)) ≈ rates
        @test mean.(post) ≈ shapes ./ rates
        for q in (0.025, 0.975)
            @test quantile.(post, q) ≈ quantile.(ref, q)
        end
    end
    # The default window is 1; day 1 has mean 6 / 4 = 1.5.
    post = reproduction_number(Instantaneous(w), I; history = history)
    @test mean(post[1]) ≈ 1.5
end

@testitem "Instantaneous combines strata with the same pieces" begin
    using ReproductionNumber: Instantaneous
    using Distributions: Gamma, scale, shape
    w = [0.6, 0.4]
    inc = [10.0 12 9 7 5 3; 4 6 8 9 6 2]
    h = fill(5.0, 2, 2)
    m = Instantaneous(w; window = 2, prior = Gamma(1.0, 2.0))
    pooled = reproduction_number(m, inc; history = h, groups = [1, 1])
    @test size(pooled) == (1, 6)
    total = reproduction_number(
        m, vec(sum(inc; dims = 1)); history = vec(sum(h; dims = 1))
    )
    @test shape.(vec(pooled)) ≈ shape.(total)
    @test scale.(vec(pooled)) ≈ scale.(total)
end
