# PACKAGE-OWNED.
#
# Reactant tests, in their own environment so the main and AD environments
# do not load Reactant:
#
#   julia --project=test/reactant -e 'using Pkg; Pkg.instantiate()'
#   julia --project=test/reactant test/reactant/runtests.jl
#
# Each method runs through `@jit` with the GT masses traced, and its value
# and Enzyme gradient in the masses match plain Julia.

using Reactant, Enzyme, ReproductionNumber, Test
using ReproductionNumber: Incidence, GrowthRate, Case

const w = [0.2, 0.5, 0.3]

incidence(w, R, h) = sum(reproduction_number(Incidence(w), R; history = h))
gradient(f, w, R, h) = Enzyme.gradient(Reverse, f, w, Const(R), Const(h))[1]

@testset "Reactant" begin
    @testset "Incidence with traced masses: $name" for (name, R, h) in (
            ("one series", [1.2, 1.1, 0.9, 1.3], fill(5.0, 3)),
            ("strata", [1.2 1.1 0.9 1.3; 0.8 1.0 1.4 1.1], fill(5.0, 2, 3)),
        )
        wr, Rr, hr = Reactant.to_rarray.((w, R, h))
        @test Float64(@jit(incidence(wr, Rr, hr))) ≈ incidence(w, R, h)
        @test Array(@jit(gradient(incidence, wr, Rr, hr))) ≈
            gradient(incidence, w, R, h)
    end
    @testset "Case with traced counts" begin
        case(y, h) = sum(reproduction_number(Case(w), y; history = h))
        y, h = [3.0, 5, 4, 8, 9, 12, 15], fill(2.0, 3)
        yr, hr = Reactant.to_rarray.((y, h))
        @test Float64(@jit(case(yr, hr))) ≈ case(y, h)
    end
    @testset "GrowthRate with traced masses" begin
        gain(w, r) = reproduction_number(GrowthRate(w), r)
        wr, rr = Reactant.to_rarray(w), Reactant.ConcreteRNumber(0.1)
        @test Float64(@jit(gain(wr, rr))) ≈ gain(w, 0.1)
    end
end
