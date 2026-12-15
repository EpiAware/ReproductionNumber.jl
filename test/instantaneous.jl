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
    using Distributions
    w = [0.2, 0.5, 0.3]
    post = reproduction_number(
        Instantaneous(w; window = 50), fill(100.0, 60); history = fill(100.0, 3)
    )
    @test mean(post[end]) ≈ 1 atol = 1.0e-3
end

@testitem "Instantaneous over strata matches each stratum alone" begin
    using CensoredDistributions, Distributions
    m = Instantaneous(Gamma(2.5, 2.0); window = 7, lags = 20)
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
    @test_throws ArgumentError Instantaneous([0.5, 0.5]; window = 0)
end

@testitem "Instantaneous uses each day alone by default" begin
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
