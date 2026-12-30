# PACKAGE-OWNED.
#
# Arrays whose element type allows a float beside something that is not one.
# A column that could hold `missing` and holds none is converted where it
# enters, and the scenario matrix checks it on every backend. Arrays of
# `Real` and of `Union{Int, Float64}` are converted too, but Enzyme reads the
# caller's array before any conversion: it refuses an array of `Real` without
# runtime activity, and a `Union{Int, Float64}` array in every mode. Daily
# masses in an array of `Real` are refused the same way. These items check
# that each backend either refuses with Enzyme's error or gives ForwardDiff's
# gradient, never a different number.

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
    # Daily masses in an array of `Real`, beside a fitted R and history.
    const NT_MASSES_REAL = Real[0.2, 0.5, 0.3]
    nt_masses(θ) = sum(
        reproduction_number(
            ReproductionNumber.Incidence(NT_MASSES_REAL),
            fill(1.1 * exp(θ[1]), NT_DAYS); history = fill(5.0 * exp(θ[2]), 3)
        )
    )
    const NT_THETA = [0.05, 0.1]
    # The gradient, or the error when the backend refuses.
    function nt_gradient(f, backend)
        return try
            DI.gradient(f, backend, NT_THETA)
        catch e
            e
        end
    end
    # A refusal raised by Enzyme itself, not some other mistake.
    nt_refused(g) = g isa Exception &&
        startswith(string(parentmodule(typeof(g))), "Enzyme")
    nt_right(g, f) = g ≈ ForwardDiff.gradient(f, NT_THETA)
end

@testitem "Mixed number types under Enzyme reverse" tags = [
    :ad, :enzyme, :enzyme_reverse,
] setup = [NumberTypes] begin
    import Enzyme
    plain = DI.AutoEnzyme(; mode = Enzyme.Reverse)
    mode = Enzyme.set_runtime_activity(Enzyme.Reverse)
    runtime = DI.AutoEnzyme(; mode)
    @test isfinite(nt_real(NT_THETA))
    @test isfinite(nt_mixed(NT_THETA))
    @test nt_refused(nt_gradient(nt_real, plain))
    @test nt_right(nt_gradient(nt_real, runtime), nt_real)
    @test nt_refused(nt_gradient(nt_mixed, plain))
    @test nt_refused(nt_gradient(nt_mixed, runtime))
    @test nt_refused(nt_gradient(nt_masses, plain))
    @test nt_right(nt_gradient(nt_masses, runtime), nt_masses)
end

@testitem "Mixed number types under Enzyme forward" tags = [
    :ad, :enzyme, :enzyme_forward,
] setup = [NumberTypes] begin
    import Enzyme
    plain = DI.AutoEnzyme(; mode = Enzyme.Forward)
    mode = Enzyme.set_runtime_activity(Enzyme.Forward)
    runtime = DI.AutoEnzyme(; mode)
    @test isfinite(nt_real(NT_THETA))
    @test isfinite(nt_mixed(NT_THETA))
    @test nt_refused(nt_gradient(nt_real, plain))
    @test nt_right(nt_gradient(nt_real, runtime), nt_real)
    @test nt_refused(nt_gradient(nt_mixed, plain))
    @test nt_refused(nt_gradient(nt_mixed, runtime))
    @test nt_refused(nt_gradient(nt_masses, plain))
    @test nt_right(nt_gradient(nt_masses, runtime), nt_masses)
end

@testitem "Mixed number types under Mooncake" tags = [
    :ad, :mooncake, :mooncake_reverse,
] setup = [NumberTypes] begin
    import Mooncake
    backend = DI.AutoMooncake(; config = nothing)
    @test nt_right(nt_gradient(nt_real, backend), nt_real)
    @test nt_right(nt_gradient(nt_mixed, backend), nt_mixed)
    @test nt_right(nt_gradient(nt_masses, backend), nt_masses)
end

@testitem "Mixed number types under ReverseDiff" tags = [
    :ad, :reversediff,
] setup = [NumberTypes] begin
    import ReverseDiff
    backend = DI.AutoReverseDiff()
    @test nt_right(nt_gradient(nt_real, backend), nt_real)
    @test nt_right(nt_gradient(nt_mixed, backend), nt_mixed)
    @test nt_right(nt_gradient(nt_masses, backend), nt_masses)
end
