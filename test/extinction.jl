@testitem "Poisson extinction probability" begin
    using Distributions
    # Subcritical: the process dies out.
    q_sub = extinction_probability(Poisson(0.8); generations = 500)
    @test q_sub ≈ 1 atol = 1.0e-6
    # Supercritical: the smallest root of s = exp(R (s - 1)).
    R = 2.0
    q = extinction_probability(Poisson(R); generations = 200)
    @test q ≈ exp(R * (q - 1))
    @test 0 < q < 1
    @inferred extinction_probability(Poisson(R); generations = 10)
    # No generations, no extinction yet.
    @test extinction_probability(Poisson(R); generations = 0) == 0
    @test_throws "at least 0" extinction_probability(
        Poisson(R); generations = -1
    )
end

@testitem "Negative binomial extinction is the PGF fixed point" begin
    using Distributions
    R, k = 2.0, 0.5
    p = k / (k + R)
    q(n) = extinction_probability(NegativeBinomial(k, p); generations = n)
    G(s) = (p / (1 - (1 - p) * s))^k
    @test q(200) ≈ G(q(200))
    # The first generations by hand.
    @test q(3) ≈ G(G(G(0.0)))
    @test round(q(50); digits = 3) == 0.64
end
