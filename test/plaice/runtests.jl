# PACKAGE-OWNED.
#
# Plaice tests, in their own environment, as Wren, which samples through
# Plaice, and Turing do not install together:
#
#   julia --project=test/plaice -e 'using Pkg; Pkg.instantiate()'
#   julia --project=test/plaice test/plaice/runtests.jl
#
# A continuous RenewalSeries, and a product of InfectionNoise's laws, map to
# the real line and back, as Wren samples them.

using Plaice, ReproductionNumber, Test, Wren, Distributions
import Enzyme, Mooncake, ForwardDiff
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

@testset "A product of InfectionNoise laws through Plaice" begin
    noise = InfectionNoise()
    @testset "$(length(μ)) laws" for μ in ([4.0, 10.0, 25.0, 60.0], [12.0])
        d = product_distribution(noise.(μ))
        # The generic transform, as for Distributions' truncated normals.
        generic = product_distribution(
            [truncated(Normal(params(l)...); lower = 0) for l in d.v]
        )
        x = [3.0, 9.0, 30.0, 55.0][1:length(μ)]
        to, tog = Plaice.to_unconstrained_vec(d),
            Plaice.to_unconstrained_vec(generic)
        y, ladj = with_logabsdet_jacobian(to, x)
        yg, ladjg = with_logabsdet_jacobian(tog, x)
        @test y ≈ yg
        @test ladj ≈ ladjg
        from = Plaice.from_unconstrained_vec(d)
        fromg = Plaice.from_unconstrained_vec(generic)
        @test first(with_logabsdet_jacobian(from, y)) ≈ x
        @test last(with_logabsdet_jacobian(from, y)) ≈
            last(with_logabsdet_jacobian(fromg, y))
        @test Plaice.unconstrained_vec_length(d) == length(μ)
    end
end

# Seeding days with the noise around given values, in a Wren model.
@wren function seeding(y, base)
    s ~ LogNormal(0, 0.2)
    seeds ~ product_distribution(InfectionNoise().(base .* s))
    for t in eachindex(y)
        @observe y[t] ~ Poisson(seeds[t])
    end
end

@testset "Gradients through a Wren model with seeding days" begin
    base = [8.0, 10.0, 12.0, 15.0, 20.0, 26.0]
    y = [7, 11, 12, 14, 22, 25]
    θ = [0.1; log.(base .* 1.1)]
    lp, ref = Wren.lp_and_grad(
        Wren.VecModel(seeding(y, base), AutoForwardDiff()), θ
    )
    @testset "$name" for (name, ad) in (
            "Enzyme reverse" => AutoEnzyme(; mode = Enzyme.Reverse),
            "Mooncake reverse" => AutoMooncake(),
        )
        lp2, g = Wren.lp_and_grad(Wren.VecModel(seeding(y, base), ad), θ)
        @test lp2 ≈ lp
        @test g ≈ ref
    end
end
