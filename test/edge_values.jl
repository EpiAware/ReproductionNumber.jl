@testitem "NextGeneration at a defective dominant eigenvalue" begin
    using ReproductionNumber: NextGeneration
    using LinearAlgebra: I
    V = Matrix(1.0I, 2, 2)
    @test reproduction_number(NextGeneration(V), [2.0 1.0; 0.0 2.0]) ≈ 2
    @test reproduction_number(NextGeneration(V), [0.0 1.0; 0.0 0.0]) == 0
end

@testitem "Shares at a law with no transmission and at tiny top" begin
    using Distributions: NegativeBinomial, Poisson
    msg = "the offspring law has mean 0"
    @test_throws msg case_share(Poisson(0.0); top = 0.5)
    @test_throws msg transmission_share(Poisson(0.0); top = 0.5)
    # The round-off in the mass left does not shrink with `top`, so each
    # law ends at any `top`, however small.
    laws = (
        Poisson(1.5), Poisson(2.0), Poisson(7.3),
        NegativeBinomial(0.5, 0.5 / (0.5 + 2.5)),
    )
    for law in laws, top in (1.0e-17, 1.0e-30, 1.0e-300)
        @test 0 <= transmission_share(law; top) <= 1.0e-12
        @test 0 <= case_share(law; top) <= 1.0e-12
    end
end

@testitem "end_of_outbreak counts a discrete generation time's mass at 0" begin
    using Distributions: Poisson, pdf
    # One case at 0: no case at or after 0 infected by it is exp(-R P(G > 0)).
    p = end_of_outbreak(Poisson(1.5), Poisson(2.0), [0.0]; at = 0.0)
    @test p ≈ exp(-1.5 * (1 - pdf(Poisson(2.0), 0)))
end

@testitem "Offspring laws count cases" begin
    using ReproductionNumber: Offspring
    using Distributions: Gamma, Normal
    msg = "an offspring law counts secondary cases"
    @test_throws msg reproduction_number(Offspring(), Normal(-3, 1))
    @test_throws msg transmission_share(Gamma(2.0, 1.0); top = 0.2)
end

@testitem "extinction_probability at generation 0" begin
    using Distributions: Poisson
    @test extinction_probability(Poisson(2.0); generations = 0) == 0
    @test_throws "at least 0" extinction_probability(
        Poisson(2.0); generations = -1
    )
end
