# PACKAGE-OWNED.
#
# Plaice tests, in their own environment, as Wren, which samples through
# Plaice, and Turing do not install together:
#
#   julia --project=test/plaice -e 'using Pkg; Pkg.instantiate()'
#   julia --project=test/plaice test/plaice/runtests.jl
#
# A continuous RenewalSeries maps to the real line and back, as Wren samples
# it.

using Plaice, ReproductionNumber, Test
using ReproductionNumber: RenewalSeries, InfectionNoise
using Plaice: inverse, with_logabsdet_jacobian

@testset "RenewalSeries through Plaice" begin
    w = [0.5, 0.5]
    @testset "$(ndims(R)) dimensions" for R in (
            [1.1, 1.0, 0.9], [1.1 1.0 0.9; 1.2 0.8 1.0],
        )
        d = RenewalSeries(w, R; history = 5.0, noise = InfectionNoise())
        x = rand(d)
        to = Plaice.to_unconstrained_vec(d)
        from = Plaice.from_unconstrained_vec(d)
        y = to(x)
        @test y ≈ vec(log.(x))
        @test from(y) ≈ x
        @test size(from(y)) == size(x)
        @test Plaice.unconstrained_vec_length(d) == length(x)
        @test length(Plaice.unconstrained_optic_vec(d)) == length(x)
        @test last(with_logabsdet_jacobian(to, x)) ≈ -sum(log.(x))
        @test last(with_logabsdet_jacobian(from, y)) ≈ sum(y)
        @test inverse(to)(y) ≈ x
    end
end
