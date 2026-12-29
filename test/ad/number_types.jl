# PACKAGE-OWNED.
#
# Arrays whose element type allows a float beside something that is not one.
# A column that could hold `missing` and holds none is converted where it
# enters, and the scenario matrix checks it on every backend. Arrays of
# `Real` and of `Union{Int, Float64}` are converted too, but Enzyme reads the
# caller's array before any conversion: it refuses an array of `Real` without
# runtime activity, and a `Union{Int, Float64}` array in every mode. These
# items check that each backend either refuses with an error or gives
# ForwardDiff's gradient, never a different number.

@testsnippet NumberTypes begin
    using ReproductionNumber, Distributions, Test
    using ReproductionNumber: RenewalSeries, InfectionNoise
    import DifferentiationInterface as DI
    import ForwardDiff
    # A length read at run time, so the compiler cannot see it.
    const NT_DAYS = parse(Int, "37")
    const NT_XI = 0.05 .+ 0.2 .* abs.(sin.(1:NT_DAYS))
    const NT_SERIES = round.(10.0 .* exp.(0.02 .* (1:NT_DAYS)))
    const NT_XI_REAL = convert(Vector{Real}, NT_XI)
    const NT_SERIES_REAL = convert(Vector{Real}, NT_SERIES)
    const NT_XI_MIXED = Vector{Union{Int, Float64}}(NT_XI)
    const NT_SERIES_MIXED = let v = Vector{Union{Int, Float64}}(NT_SERIES)
        v[3] = round(Int, v[3])
        v
    end
    function nt_law(θ, ξ)
        return RenewalSeries(
            [0.2, 0.5, 0.3], fill(1.1 * exp(θ[1]), NT_DAYS);
            history = fill(8.0 * exp(θ[2]), 3),
            noise = InfectionNoise(; overdispersion = ξ)
        )
    end
    nt_real(θ) = logpdf(nt_law(θ, NT_XI_REAL), NT_SERIES_REAL)
    nt_mixed(θ) = logpdf(nt_law(θ, NT_XI_MIXED), NT_SERIES_MIXED)
    const NT_THETA = [0.05, 0.1]
    # The gradient, or `nothing` when the backend refuses with an error.
    function nt_gradient(f, backend)
        return try
            DI.gradient(f, backend, NT_THETA)
        catch
            nothing
        end
    end
    nt_right(g, f) = g ≈ ForwardDiff.gradient(f, NT_THETA)
end

@testitem "Mixed number types under Enzyme reverse" tags = [
    :ad, :enzyme, :enzyme_reverse,
] setup = [NumberTypes] begin
    import Enzyme
    plain = DI.AutoEnzyme(; mode = Enzyme.Reverse)
    mode = Enzyme.set_runtime_activity(Enzyme.Reverse)
    runtime = DI.AutoEnzyme(; mode)
    @test nt_gradient(nt_real, plain) === nothing
    @test nt_right(nt_gradient(nt_real, runtime), nt_real)
    @test nt_gradient(nt_mixed, plain) === nothing
    @test nt_gradient(nt_mixed, runtime) === nothing
end

@testitem "Mixed number types under Enzyme forward" tags = [
    :ad, :enzyme, :enzyme_forward,
] setup = [NumberTypes] begin
    import Enzyme
    plain = DI.AutoEnzyme(; mode = Enzyme.Forward)
    mode = Enzyme.set_runtime_activity(Enzyme.Forward)
    runtime = DI.AutoEnzyme(; mode)
    @test nt_gradient(nt_real, plain) === nothing
    @test nt_right(nt_gradient(nt_real, runtime), nt_real)
    @test nt_gradient(nt_mixed, plain) === nothing
    @test nt_gradient(nt_mixed, runtime) === nothing
end

@testitem "Mixed number types under Mooncake" tags = [
    :ad, :mooncake, :mooncake_reverse,
] setup = [NumberTypes] begin
    import Mooncake
    backend = DI.AutoMooncake(; config = nothing)
    @test nt_right(nt_gradient(nt_real, backend), nt_real)
    @test nt_right(nt_gradient(nt_mixed, backend), nt_mixed)
end

@testitem "Mixed number types under ReverseDiff" tags = [
    :ad, :reversediff,
] setup = [NumberTypes] begin
    import ReverseDiff
    backend = DI.AutoReverseDiff()
    @test nt_right(nt_gradient(nt_real, backend), nt_real)
    @test nt_right(nt_gradient(nt_mixed, backend), nt_mixed)
end
