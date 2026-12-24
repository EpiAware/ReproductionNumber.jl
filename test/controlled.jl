@testitem "controlled with a fixed p" begin
    using ReproductionNumber: Offspring
    using ConvolvedDistributions: extinction_probability
    using Distributions
    law = NegativeBinomial(0.5, 0.2)
    for p in (0.1, 0.3, 0.9)
        c = controlled(law, p)
        @test mean(c) ≈ p * mean(law)
        @test reproduction_number(Offspring(), c) ≈ p * mean(law)
    end
    # A negative binomial keeps its dispersion, and so its extinction.
    k = 0.5
    thin(R, p) = NegativeBinomial(k, k / (k + R * p))
    c = controlled(thin(2.0, 1), 0.3)
    @test [pdf(c, x) for x in 0:10] ≈ [pdf(thin(2.0, 0.3), x) for x in 0:10]
    @test extinction_probability(
        controlled(thin(4.0, 1), 0.5); generations = 200
    ) ≈ extinction_probability(thin(4.0, 0.5); generations = 200)
    # Full and no survival.
    @test [pdf(controlled(law, 1.0), x) for x in 0:10] ≈
        [pdf(law, x) for x in 0:10]
    @test pdf(controlled(Poisson(2.0), 0.0), 0) ≈ 1
    for bad in (1.5, -0.1, NaN)
        @test_throws "must lie on [0, 1]" controlled(law, bad)
    end
end

@testitem "controlled is differentiable at full and no survival" begin
    using Distributions, ForwardDiff
    nb(R, k) = NegativeBinomial(k, k / (k + R))
    # The mean is p R, so its derivative in p is R at every p, the ends
    # included.
    for p in (0.0, 0.5, 1.0)
        f = x -> mean(controlled(nb(2.0, 0.5), x[1]))
        @test ForwardDiff.gradient(f, [p]) ≈ [2.0]
    end
    # The chance of no secondary case is the law's PGF at 1 - p, so its
    # second derivative in p is the PGF's at 1 - p, the ends included.
    k, q = 0.5, 0.5 / 2.5
    pgf_nb(s) = (q / (1 - (1 - q) * s))^k
    d2(f, p) = ForwardDiff.derivative(
        x -> ForwardDiff.derivative(f, x), p
    )
    for p in (0.0, 1.0)
        zero_cases(x) = pdf(controlled(NegativeBinomial(k, q), x), 0)
        @test d2(zero_cases, p) ≈ d2(x -> pgf_nb(1 - x), p)
        @test isfinite(d2(zero_cases, p))
    end
end

@testitem "controlled with a law for p" begin
    using ConvolvedDistributions: extinction_probability
    using Distributions
    law = NegativeBinomial(0.5, 0.5 / (0.5 + 4.0))
    plaw = Beta(2.0, 4.0)
    c = controlled(law, plaw)
    @test mean(c) ≈ mean(plaw) * mean(law)
    @test sum(pdf(c, x) for x in 0:2000) ≈ 1 atol = 1.0e-6
    # Sharing p within a case adds variance and makes extinction likelier.
    fixed = controlled(law, mean(plaw))
    @test var(c) >= var(fixed)
    @test extinction_probability(c; generations = 100) >=
        extinction_probability(fixed; generations = 100)
    # A point mass for p is the fixed-p law.
    @test [pdf(controlled(law, Dirac(0.3)), x) for x in 0:10] ≈
        [pdf(controlled(law, 0.3), x) for x in 0:10]
    @test_throws "needs to lie on [0, 1]" controlled(
        Poisson(2.0), Uniform(0.5, 1.5)
    )
end

@testitem "controlled Poisson with a Beta law for p" begin
    using Distributions, QuadGK
    # Thinning a Poisson(R) by p gives Poisson(pR), so mixing over p gives
    # mean R E[p], variance R E[p] + R^2 Var(p) and P(0) = E[exp(-pR)].
    R, plaw = 2.0, Beta(2.0, 4.0)
    c = controlled(Poisson(R), plaw)
    @test mean(c) ≈ R * mean(plaw)
    @test var(c) ≈ R * mean(plaw) + R^2 * var(plaw)
    @test pdf(c, 0) ≈ quadgk(p -> pdf(plaw, p) * exp(-p * R), 0, 1)[1]
    @test sum(pdf(c, x) for x in 0:100) ≈ 1
end

@testitem "controlled PGF with a law for p matches Monte Carlo" begin
    using ConvolvedDistributions, Distributions, Random
    law = NegativeBinomial(0.5, 0.5 / (0.5 + 4.0))
    c = controlled(law, Beta(2.0, 4.0))
    rng = Xoshiro(1)
    for s in (0.2, 0.6, 0.9)
        mc = mean(s^rand(rng, c) for _ in 1:200_000)
        @test ConvolvedDistributions.pgf(c, s) ≈ mc atol = 5.0e-3
    end
end

@testitem "controlled keeps all its probability" begin
    using Distributions, ConvolvedDistributions
    law = Poisson(2.0)
    # A two-point law: half the cases isolated early, half late.
    two = controlled(law, DiscreteNonParametric([0.2, 0.8], [0.5, 0.5]))
    @test mean(two) ≈ 1.0
    @test sum(pdf(two, k) for k in 0:60) ≈ 1
    @test pdf(two, 1) ≈ (
        pdf(controlled(law, 0.2), 1) +
            pdf(controlled(law, 0.8), 1)
    ) / 2
    # Laws with a rough end, which the mixture once lost mass at.
    for p in (Beta(0.1, 0.1), Beta(0.3, 0.3), Beta(4.0, 0.45))
        @test mean(controlled(law, p)) ≈ 2 * mean(p) rtol = 1.0e-6
    end
end
