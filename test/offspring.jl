@testitem "Offspring R is the mean of the offspring law" begin
    using ReproductionNumber: Offspring
    using Distributions
    R, k = 2.0, 0.5
    nb = NegativeBinomial(k, k / (k + R))
    @test reproduction_number(Offspring(), nb) ≈ R
    @test (@inferred reproduction_number(Offspring(), Poisson(1.3))) == 1.3
    @test reproduction_number(Offspring(), Geometric(0.25)) == 3.0
    # An offspring law counts cases.
    msg = "an offspring law counts secondary cases"
    @test_throws msg reproduction_number(Offspring(), Normal(-3, 1))
    @test_throws msg transmission_share(Gamma(2.0, 1.0); top = 0.2)
end
