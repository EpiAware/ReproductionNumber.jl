@testitem "Instantaneous matches a loop implementation" begin
    using ReproductionNumber: Instantaneous
    using Distributions
    # A loop implementation of the posterior, independent of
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
    w = [0.1, 0.3, 0.4, 0.2]
    I = [12.0, 15, 20, 18, 25, 30, 28, 35, 33, 40]
    history = [5.0, 7, 8, 10]
    prior = Gamma(1.0, 5.0)
    m = Instantaneous(w; window = 3, prior = prior)
    post = @inferred reproduction_number(m, I; history = history)
    ref = loop_reference(w, I, history, 3, prior)
    @test size(post) == size(I)
    @test shape.(post) ≈ shape.(ref)
    @test scale.(post) ≈ scale.(ref)
    # At constant incidence the posterior mean tends to 1.
    flat = Instantaneous([0.2, 0.5, 0.3]; window = 50)
    post = reproduction_number(flat, fill(100.0, 60); history = fill(100.0, 3))
    @test mean(post[end]) ≈ 1 atol = 1.0e-3
    @test_throws ArgumentError Instantaneous([0.5, 0.5]; window = 0)
end

@testitem "Instantaneous matches a hand-worked posterior" begin
    using ReproductionNumber: Instantaneous
    using ComposableRecurrences: Recurrence, pressure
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
    # The total infectiousness is the ComposableRecurrences pressure.
    @test pressure(Recurrence(w), I; history = history) ≈ [3.8, 5.2, 5.9, 7.5]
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
    # The default uses each day alone; day 1 has mean 6 / 4 = 1.5.
    @test Instantaneous(w).window == 1
    post = reproduction_number(Instantaneous(w), I; history = history)
    one_day = reproduction_number(
        Instantaneous(w; window = 1), I; history = history
    )
    @test shape.(post) == shape.(one_day)
    @test scale.(post) == scale.(one_day)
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
