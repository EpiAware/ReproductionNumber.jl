@testitem "RenewalSeries scores each day around the renewal" begin
    using ReproductionNumber: RenewalSeries
    using Distributions
    w = [0.5, 0.3, 0.2]
    R = [1.2, 1.1, 0.9, 1.0]
    h = [4.0, 6.0, 8.0]
    I = [9, 10, 8, 9]
    d = RenewalSeries(w, R; history = h, noise = Poisson)
    # A loop over days, independent of ComposableRecurrences.
    x = [h; I]
    μ = [R[t] * sum(w[l] * x[3 + t - l] for l in 1:3) for t in 1:4]
    @test logpdf(d, I) ≈ sum(logpdf.(Poisson.(μ), I))
    @test size(d) == (4,)
    @test eltype(d) == Int
    @test length(rand(d)) == 4
    # A number history is the same count on every day.
    @test logpdf(RenewalSeries(w, R; history = 5.0, noise = Poisson), I) ≈
        logpdf(RenewalSeries(w, R; history = fill(5.0, 3), noise = Poisson), I)
end

@testitem "RenewalSeries expects what the renewal runs" begin
    using ReproductionNumber: RenewalSeries, Incidence
    using Distributions
    gt = Gamma(2.5, 2.0)
    R = [fill(1.4, 10); fill(0.8, 10)]
    # A GT law keeps its same-day share, which is solved for as the renewal
    # solves it, so the expected series is the renewal's own run.
    y = reproduction_number(Incidence(gt), R; history = 10.0)
    d = RenewalSeries(gt, R; history = 10.0, noise = μ -> Normal(μ, 1.0))
    @test logpdf(d, y) ≈ length(y) * logpdf(Normal(), 0)
    # The same for places mixed by a coupling.
    K = [0.9 0.1; 0.2 0.8]
    R2 = permutedims(hcat(R, 0.9 .* R))
    y2 = reproduction_number(Incidence(gt; coupling = K), R2; history = 10.0)
    d2 = RenewalSeries(
        gt, R2; history = 10.0, noise = μ -> Normal(μ, 1.0), coupling = K
    )
    @test logpdf(d2, y2) ≈ length(y2) * logpdf(Normal(), 0)
    @test size(rand(d2)) == size(R2)
end

@testitem "RenewalSeries draws scatter around the expected series" begin
    using ReproductionNumber: RenewalSeries, Incidence
    using Distributions, Random
    w = [0.2, 0.5, 0.3]
    R = fill(1.0, 30)
    d = RenewalSeries(w, R; history = 100.0, noise = Poisson)
    draws = reduce(hcat, (rand(Xoshiro(i), d) for i in 1:2000))
    # At R = 1 from a flat history the expected count stays at 100.
    @test mean(draws[1, :]) ≈ 100 rtol = 0.02
    @test mean(draws[end, :]) ≈ 100 rtol = 0.05
end

@testitem "RenewalSeries refuses what it cannot score" begin
    using ReproductionNumber: RenewalSeries, Incidence
    using Distributions
    gt = Gamma(2.5, 2.0)
    R = fill(1.0, 5)
    @test_throws "history needs the last" RenewalSeries(
        gt, R; history = fill(1.0, 3), noise = Poisson
    )
    d = RenewalSeries([0.5, 0.5], R; history = 1.0, noise = Poisson)
    @test_throws "missing days" logpdf(d, [1, missing, 1, 1, 1])
    depleted = Incidence(gt; population = 1000).recurrence
    @test_throws "modifiers" RenewalSeries(
        depleted, R; history = 1.0, noise = Poisson
    )
    # A day with R w0 >= 1 has no finite expected value.
    d = RenewalSeries(
        [0.6, 0.4], fill(3.0, 5); history = 1.0, noise = Poisson,
        same_day = 0.5
    )
    @test logpdf(d, fill(1, 5)) == -Inf
end
