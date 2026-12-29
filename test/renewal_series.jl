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

@testitem "InfectionNoise follows EpiSewer's variance and cap" begin
    using ReproductionNumber: InfectionNoise, infection_sd
    using Distributions
    μ, ξ, u, k = 40.0, 0.1, 0.5, 10.0
    c = sqrt(1 / μ + ξ^2)
    capped = u - log(1 + exp(k * (u - c))) / k
    noise = InfectionNoise()
    @test infection_sd(noise, μ) ≈ capped * μ
    @test infection_sd(InfectionNoise(; cv_cap = Inf), μ) ≈ c * μ
    # The cap turns negative for large μ with no overdispersion, where the
    # uncapped value is used.
    @test infection_sd(InfectionNoise(; overdispersion = 0.0), 5.0e6) ≈
        sqrt(5.0e6)
    # A small μ is held at the cap.
    @test infection_sd(noise, 1.0e-4) / 1.0e-4 ≈ u rtol = 1.0e-3
    for F in (LogNormal, Gamma)
        d = InfectionNoise(; dist = F)(μ)
        @test mean(d) ≈ μ
        @test std(d) ≈ infection_sd(noise, μ)
    end
    # The normal family is its own law, which matches Distributions'
    # truncated normal.
    d = noise(μ)
    σ = infection_sd(noise, μ)
    ref = truncated(Normal(μ, σ); lower = 0)
    @test minimum(d) == 0
    @test params(d) == (μ, σ)
    for x in (0.0, 5.0, 40.0, 90.0)
        @test logpdf(d, x) ≈ logpdf(ref, x)
        @test cdf(d, x) ≈ cdf(ref, x)
    end
    @test logpdf(d, -1.0) == -Inf
    @test cdf(d, Inf) == 1
    @test cdf(d, -1.0) == 0
    # Its gradient at the ends of the support is zero, not NaN, for a law
    # that is truncated or censored again.
    using ForwardDiff
    for x in (-1.0, Inf)
        g = ForwardDiff.derivative(m -> cdf(noise(m), x), μ)
        @test g == 0
    end
    @test mean(d) ≈ mean(ref)
    @test var(d) ≈ var(ref)
    small = noise(0.5)
    ref = truncated(Normal(0.5, infection_sd(noise, 0.5)); lower = 0)
    @test logpdf(small, 0.3) ≈ logpdf(ref, 0.3)
    @test mean(small) ≈ mean(ref)
    @test_throws "discrete" InfectionNoise(; dist = Poisson)
    @test_throws "overdispersion" InfectionNoise(; overdispersion = -1.0)
end

@testitem "RenewalSeries scores an impossible expectation -Inf" begin
    using ReproductionNumber: RenewalSeries, InfectionNoise
    using Distributions, ForwardDiff
    noise = InfectionNoise()
    w = [0.5, 0.5]
    x = [1.0, 1.0]
    @test logpdf(RenewalSeries(w, [1.0, 1.0]; history = 0.0, noise), x) ==
        -Inf
    @test logpdf(RenewalSeries(w, [Inf, 1.0]; history = 1.0, noise), x) ==
        -Inf
    @test logpdf(RenewalSeries(w, [NaN, 1.0]; history = 1.0, noise), x) ==
        -Inf
    # Near zero, the score and its gradient stay finite.
    f = θ -> logpdf(
        RenewalSeries(
            w, exp.(θ[1:2]); history = exp(θ[3]), noise = InfectionNoise()
        ),
        exp.(θ[4:5])
    )
    θ = log.([1.0e-3, 1.0e-3, 1.0e-3, 1.0e-3, 1.0e-3])
    @test isfinite(f(θ))
    @test all(isfinite, ForwardDiff.gradient(f, θ))
end

@testitem "RenewalSeries maps to and from the real line for Turing" begin
    using ReproductionNumber: RenewalSeries, InfectionNoise
    using Bijectors: VectorBijectors as VB
    using .VB: inverse, with_logabsdet_jacobian
    w = [0.5, 0.5]
    for R in ([1.1, 1.0, 0.9], [1.1 1.0 0.9; 1.2 0.8 1.0])
        d = RenewalSeries(w, R; history = 5.0, noise = InfectionNoise())
        x = rand(d)
        to, from = VB.to_linked_vec(d), VB.from_linked_vec(d)
        y = to(x)
        @test y ≈ vec(log.(x))
        @test from(y) ≈ x
        @test size(from(y)) == size(x)
        @test VB.linked_vec_length(d) == length(x)
        @test length(VB.linked_optic_vec(d)) == length(x)
        @test last(with_logabsdet_jacobian(to, x)) ≈ -sum(log.(x))
        @test last(with_logabsdet_jacobian(from, y)) ≈ sum(y)
        @test inverse(to)(y) ≈ x
    end
end

@testitem "A product of InfectionNoise laws maps to the real line by logs" begin
    using ReproductionNumber: InfectionNoise
    using Distributions
    using Bijectors: VectorBijectors as VB
    using .VB: with_logabsdet_jacobian
    noise = InfectionNoise()
    for μ in ([4.0, 10.0, 25.0, 60.0], [12.0])
        d = product_distribution(noise.(μ))
        # The generic transform, as for Distributions' truncated normals.
        generic = product_distribution(
            [truncated(Normal(params(l)...); lower = 0) for l in d.v]
        )
        x = [3.0, 9.0, 30.0, 55.0][1:length(μ)]
        y, ladj = with_logabsdet_jacobian(VB.to_linked_vec(d), x)
        yg, ladjg = with_logabsdet_jacobian(VB.to_linked_vec(generic), x)
        @test y ≈ yg
        @test ladj ≈ ladjg
        x2, ladj2 = with_logabsdet_jacobian(VB.from_linked_vec(d), y)
        x2g, ladj2g = with_logabsdet_jacobian(VB.from_linked_vec(generic), y)
        @test x2 ≈ x
        @test x2 ≈ x2g
        @test ladj2 ≈ ladj2g
        @test VB.linked_vec_length(d) == length(μ)
        @test length(VB.linked_optic_vec(d)) == length(μ)
    end
end

@testitem "InfectionNoise's normal law has a quantile" begin
    using ReproductionNumber: PositiveNormal
    using Distributions, ForwardDiff
    for (μ, σ) in ((10.0, 3.0), (0.5, 2.0), (-3.0, 1.0), (60.0, 2.0))
        d, ref = PositiveNormal(μ, σ), truncated(Normal(μ, σ); lower = 0)
        for p in (0.01, 0.3, 0.5, 0.99)
            @test quantile(d, p) ≈ quantile(ref, p) rtol = 1.0e-8
        end
        # Near 0 the answer is as accurate as μ + σ z can be.
        tiny = 1.0e-12
        @test quantile(d, tiny) ≈ quantile(ref, tiny) atol = 1.0e-13 * abs(μ)
        @test quantile(d, 0.0) == 0
        @test quantile(d, 1.0) == Inf
    end
    # Far below 0, where the mass above 0 is tiny, it still inverts the cdf.
    for μ in (-20.0, -40.0)
        d = PositiveNormal(μ, 1.0)
        for p in (0.01, 0.3, 0.99)
            q = quantile(d, p)
            @test isfinite(q)
            @test cdf(d, q) ≈ p rtol = 1.0e-9
        end
    end
    # Its gradient matches finite differences.
    f = θ -> quantile(PositiveNormal(θ[1], θ[2]), θ[3])
    for θ in ([10.0, 3.0, 0.3], [-20.0, 1.0, 0.3])
        h = 1.0e-6
        fd = map(1:3) do i
            e = (1:3) .== i
            (f(θ .+ h .* e) - f(θ .- h .* e)) / (2h)
        end
        @test ForwardDiff.gradient(f, θ) ≈ fd rtol = 1.0e-5
    end
end

@testitem "RenewalSeries draws from standard normal scores" begin
    using ReproductionNumber: RenewalSeries, InfectionNoise
    using Distributions, Random
    const RN = ReproductionNumber
    # The plain loop: each day's expected value from the days drawn before,
    # then the noise's quantile at the score's probability.
    function by_loop(d, z)
        x = zeros(size(d.R))
        n = ndims(x)
        ξ = RN._day_overdispersion(d.noise, d.R)
        for t in axes(d.R, n)
            past = selectdim(x, n, 1:t)
            a = d.add isa AbstractArray ? selectdim(d.add, n, 1:t) : d.add
            means = RN._series_means(d, past, selectdim(d.R, n, 1:t), a)
            μ = selectdim(means, n, t:t)
            p = cdf.(Normal(), selectdim(z, n, t:t))
            laws = RN._law_at.(Ref(d.noise), μ, RN._day(ξ, n, t))
            selectdim(x, n, t:t) .= quantile.(laws, p)
        end
        return x
    end
    w = [0.2, 0.5, 0.3]
    gt = Gamma(2.5, 2.0)
    K = [0.9 0.1; 0.2 0.8]
    noise = InfectionNoise()
    series = (
        RenewalSeries(w, fill(1.2, 30); history = 10.0, noise),
        RenewalSeries(gt, fill(1.1, 30); history = 10.0, noise),
        RenewalSeries(
            w, fill(1.2, 30); history = 10.0,
            noise = InfectionNoise(; dist = LogNormal)
        ),
        RenewalSeries(
            w, fill(1.1, 2, 30); history = 10.0, noise = InfectionNoise(),
            coupling = K
        ),
        RenewalSeries(
            gt, fill(1.1, 2, 30); history = 10.0, noise = InfectionNoise()
        ),
        RenewalSeries(
            w, fill(1.2, 30); history = 10.0,
            noise = InfectionNoise(; dist = Gamma)
        ),
        RenewalSeries(
            w, fill(1.2, 30); history = 10.0, noise = μ -> Gamma(μ, 1.0)
        ),
        # Imports and an overdispersion by day, with a same-day share and
        # for coupled places.
        RenewalSeries(
            gt, fill(1.1, 30); history = 10.0, add = [fill(3.0, 5); zeros(25)],
            noise = InfectionNoise(; overdispersion = range(0.05, 0.3, 30))
        ),
        RenewalSeries(
            w, fill(1.1, 2, 30); history = 10.0, coupling = K, add = 1.0,
            noise = InfectionNoise(;
                dist = LogNormal, overdispersion = fill(0.1, 2, 30)
            )
        ),
    )
    for d in series
        z = randn(Xoshiro(1), size(d.R))
        @test d(z) ≈ by_loop(d, z) rtol = 1.0e-8
    end
    d = first(series)
    @test_throws DimensionMismatch d(zeros(29))
    @test_throws "discrete" RenewalSeries(
        w, fill(1.0, 5); history = 1.0, noise = Poisson
    )(zeros(5))
    @test_throws "same-day share" RenewalSeries(
        gt, fill(1.1, 2, 5); history = 1.0, noise = InfectionNoise(),
        coupling = K
    )(zeros(2, 5))
end

@testitem "RenewalSeries drawn from scores changes variables exactly" begin
    using ReproductionNumber: RenewalSeries, InfectionNoise
    using Distributions, ForwardDiff, LinearAlgebra, Random
    # Each day's infections rise with its own score and the days before
    # only, so the slopes are lower triangular and the density of the
    # scores is the series' density plus the log of the diagonal.
    for d in (
            RenewalSeries(
                Gamma(2.5, 2.0), fill(1.1, 20); history = 10.0,
                noise = InfectionNoise()
            ),
            RenewalSeries(
                [0.2, 0.5, 0.3], fill(1.2, 20); history = 10.0,
                noise = InfectionNoise(; dist = LogNormal)
            ),
            RenewalSeries(
                [0.2, 0.5, 0.3], fill(1.2, 20); history = 10.0,
                noise = InfectionNoise(; dist = Gamma)
            ),
        )
        z = randn(Xoshiro(2), 20)
        J = ForwardDiff.jacobian(d, z)
        @test istril(J)
        @test sum(logpdf.(Normal(), z)) ≈
            logpdf(d, d(z)) + sum(log.(diag(J))) rtol = 1.0e-8
    end
end

@testitem "RenewalSeries drawn from extreme scores stays finite" begin
    using ReproductionNumber: RenewalSeries, InfectionNoise
    using Distributions, ForwardDiff
    for dist in (Normal, LogNormal, Gamma), history in (1.0e-6, 10.0, 1.0e7),
            z in (-30.0, -10.0, 10.0, 30.0)
        d = RenewalSeries(
            [0.2, 0.5, 0.3], fill(1.0, 4); history,
            noise = InfectionNoise(; dist)
        )
        x = d(fill(z, 4))
        @test all(isfinite, x)
        @test all(>=(0), x)
        @test all(isfinite, ForwardDiff.gradient(z -> sum(d(z)), fill(z, 4)))
    end
end

@testitem "RenewalSeries adds imports and reads overdispersion by day" begin
    using ReproductionNumber: RenewalSeries, InfectionNoise, infection_sd
    using Distributions, Random
    w = [0.5, 0.3, 0.2]
    R = [1.2, 1.1, 0.9, 1.0]
    h = [4.0, 6.0, 8.0]
    I = [9.0, 10.0, 8.0, 9.0]
    a = [2.0, 0.0, 1.0, 0.5]
    ξ = [0.1, 0.2, 0.3, 0.4]
    x = [h; I]
    q = [sum(w[l] * x[3 + t - l] for l in 1:3) for t in 1:4]
    # Imports join each day's expected value before the noise.
    noise = InfectionNoise(; overdispersion = ξ)
    d = RenewalSeries(w, R; history = h, noise, add = a)
    μ = R .* q .+ a
    by_day = [InfectionNoise(; overdispersion = ξ[t])(μ[t]) for t in 1:4]
    @test logpdf(d, I) ≈ sum(logpdf.(by_day, I))
    @test length(rand(Xoshiro(1), d)) == 4
    # With a same-day share they are solved with the rest.
    d = RenewalSeries(
        w, R; history = h, noise = InfectionNoise(), same_day = 0.2, add = 1.0
    )
    μ = (R .* q .+ 1.0) ./ (1 .- 0.2 .* R)
    @test logpdf(d, I) ≈ sum(logpdf.(InfectionNoise().(μ), I))
    # A noise by day has no law without the day, and each value fits R.
    @test_throws "overdispersion by day" noise(3.0)
    @test_throws "overdispersion by day" infection_sd(noise, 3.0)
    @test_throws DimensionMismatch RenewalSeries(
        w, R; history = h, noise, add = [1.0, 2.0]
    )
    @test_throws DimensionMismatch RenewalSeries(
        w, R; history = h,
        noise = InfectionNoise(; overdispersion = [0.1, 0.2])
    )
    @test_throws "at least 0" InfectionNoise(; overdispersion = [0.1, -0.2])
end
