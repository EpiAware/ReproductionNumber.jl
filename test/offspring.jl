@testitem "Offspring R is the mean of the offspring law" begin
    using ReproductionNumber: Offspring
    using Distributions
    R, k = 2.0, 0.5
    @test reproduction_number(Offspring(), NegativeBinomial(k, k / (k + R))) ≈ R
    @test reproduction_number(Offspring(), Poisson(1.3)) == 1.3
    @test reproduction_number(Offspring(), Geometric(0.25)) == 3.0
    @inferred reproduction_number(Offspring(), Poisson(1.3))
end
