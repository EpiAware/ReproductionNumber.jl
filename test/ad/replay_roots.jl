# PACKAGE-OWNED.
#
# A root, an eigenpair or a loop bound found on plain values is worked out
# again on each replay of a compiled ReverseDiff tape. Each tape is recorded
# at one point and replayed at others, and checked against a fresh value and
# ForwardDiff.

@testitem "Roots, eigenpairs and shares replay" tags = [
    :ad, :reversediff_compiled,
] begin
    using ReproductionNumber, ReverseDiff, ForwardDiff, Distributions
    using DiffResults: GradientResult, value, gradient
    using ReproductionNumber: GrowthRate, NextGeneration

    function check_replay(f, at, runs)
        tape = ReverseDiff.compile(ReverseDiff.GradientTape(f, at))
        for run in runs
            res = ReverseDiff.gradient!(GradientResult(run), tape, run)
            @test value(res) ≈ f(run)
            @test gradient(res) ≈ ForwardDiff.gradient(f, run)
        end
        return nothing
    end

    @testset "growth_rate, closed form" begin
        # The log shape and scale of a Gamma GT, and log R.
        f = function (θ)
            m = GrowthRate(Gamma(exp(θ[1]), exp(θ[2])))
            return growth_rate(m, exp(θ[3]))
        end
        at = [log(2.5), log(2.0), log(1.5)]
        check_replay(f, at, (at .+ [0.1, -0.1, 0.2], at .+ [-0.2, 0.1, -0.6]))
    end

    function groups(θ)
        x = exp.(θ)
        return [x[1] x[2]; x[3] x[4]], x[5]
    end
    g0 = log.([0.4, 0.1, 0.2, 0.3, 0.25])
    moves = (
        g0 .+ [0.1, -0.2, 0.3, 0.0, 0.1], g0 .+ [-0.3, 0.2, 0.1, 0.4, -0.1],
    )

    @testset "NextGeneration" begin
        f = function (θ)
            F, γ = groups(θ)
            V = [γ zero(γ); zero(γ) γ]
            return reproduction_number(NextGeneration(V), F)
        end
        check_replay(f, g0, moves)
    end

    @testset "next_generation_eigen" begin
        f = function (θ)
            F, γ = groups(θ)
            V = [γ zero(γ); -0.05 γ + 0.1]
            λ, w, u = ReproductionNumber.next_generation_eigen(F, V; r = 0.1)
            return λ + w[1] - 2 * w[2] + u[1] + 3 * u[2]
        end
        check_replay(f, g0, moves)
    end

    # Log R and log k of a negative binomial; the larger moves change the
    # boundary of the top share, and so the length of its sums.
    function negbin(θ)
        R, k = exp(θ[1]), exp(θ[2])
        return NegativeBinomial(k, k / (k + R))
    end
    s0 = log.([2.5, 0.16])
    shares = (s0 .+ [0.05, 0.05], s0 .+ [0.5, -0.4], s0 .+ [-0.6, 0.8])

    @testset "transmission_share" begin
        f = θ -> transmission_share(negbin(θ); top = 0.2)
        check_replay(f, s0, shares)
    end

    @testset "case_share" begin
        f = θ -> case_share(negbin(θ); top = 0.8)
        check_replay(f, s0, shares)
    end
end
