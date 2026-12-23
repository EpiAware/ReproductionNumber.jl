@testitem "NextGeneration for SIR and SEIR" begin
    using ReproductionNumber: NextGeneration
    β, σ, γ = 0.5, 0.2, 0.25
    @test reproduction_number(NextGeneration(fill(γ, 1, 1)), fill(β, 1, 1)) ≈
        β / γ
    F = [0.0 β; 0.0 0.0]
    V = [σ 0.0; -σ γ]
    @test reproduction_number(NextGeneration(V), F) ≈ β / γ
    @inferred reproduction_number(NextGeneration(V), F)
end

@testitem "NextGeneration gradient for SEIR" begin
    using ReproductionNumber: NextGeneration
    using ForwardDiff
    # R0 = β / γ, so the gradient in (β, σ, γ) is (1 / γ, 0, -β / γ^2).
    function R0(θ)
        β, σ, γ = θ
        F = [zero(β) β; zero(β) zero(β)]
        V = [σ zero(σ); -σ γ]
        return reproduction_number(NextGeneration(V), F)
    end
    β, σ, γ = 0.5, 0.2, 0.25
    exact = [1 / γ, 0, -β / γ^2]
    @test ForwardDiff.gradient(R0, [β, σ, γ]) ≈ exact atol = 1.0e-10
end

@testitem "NextGeneration for an Erlang infectious period" begin
    using ReproductionNumber: NextGeneration
    β, mean_period, n = 0.3, 4.0, 3
    k = n / mean_period
    # Stages 1 to n of the infectious period, each transmitting at β.
    F = zeros(n, n)
    F[1, :] .= β
    V = [i == j ? k : (i == j + 1 ? -k : 0.0) for i in 1:n, j in 1:n]
    @test reproduction_number(NextGeneration(V), F) ≈ β * mean_period
end

@testitem "NextGeneration for two groups" begin
    using ReproductionNumber: NextGeneration
    using LinearAlgebra
    B = [0.4 0.1; 0.2 0.3]
    γ = 0.25
    tr, dt = sum(diag(B)), det(B)
    R0 = (tr + sqrt(tr^2 - 4dt)) / 2 / γ
    @test reproduction_number(NextGeneration(Matrix(γ * I, 2, 2)), B) ≈ R0
    # Groups that only infect each other give a real dominant eigenvalue.
    C = [0.0 0.4; 0.1 0.0]
    @test reproduction_number(NextGeneration(Matrix(γ * I, 2, 2)), C) ≈
        sqrt(0.4 * 0.1) / γ
end

@testitem "NextGeneration over time" begin
    using ReproductionNumber: NextGeneration
    V = [0.2 0.0; -0.2 0.25]
    Fs = [[0.0 b; 0.0 0.0] for b in (0.25, 0.5, 0.75)]
    @test reproduction_number(NextGeneration(V), Fs) ≈ [1.0, 2.0, 3.0]
end

@testitem "NextGeneration from a LoweredDistributions lowering" begin
    using ReproductionNumber: NextGeneration
    using LoweredDistributions, Distributions
    β, mean_period, n = 0.3, 4.0, 3
    chain = lower(Gamma(n, mean_period / n))
    F = zeros(n, n)
    F[1, :] .= β
    m = NextGeneration(chain)
    @test m.V == -permutedims(LoweredDistributions.subgenerator(chain))
    @test reproduction_number(m, F) ≈ β * mean_period
end

@testitem "NextGeneration from a piecewise chain" begin
    using ReproductionNumber: NextGeneration
    using LoweredDistributions, QuadGK, ForwardDiff
    using LoweredDistributions: ctmc, transition_probability
    chain = ctmc(:e => (:i => 0.5,), :i => (:r => 0.5,))
    F = [0.0 1.0; 0.0 0.0]
    # R0 is the expected time in i from a start in e.
    infectious(m, breaks) = quadgk(
        t -> transition_probability(m, t)[1, 2], 0, breaks..., Inf
    )[1]
    faster = PiecewiseCTMC(chain, [4.0], [1.0, 3.0])
    @test reproduction_number(NextGeneration(faster), F) ≈ 1.4586588670535
    @test reproduction_number(NextGeneration(faster), F) ≈
        infectious(faster, [4.0])
    # A zero multiplier freezes the chain on its interval.
    frozen = PiecewiseCTMC(chain, [1.0, 2.0, 5.0], [2.0, 0.0, 0.5, 3.0])
    @test reproduction_number(NextGeneration(frozen), F) ≈
        infectious(frozen, [1.0, 2.0, 5.0])
    # Multipliers of one give the chain's own R0.
    same = PiecewiseCTMC(chain, [1.0, 2.5], [1.0, 1.0, 1.0])
    @test reproduction_number(NextGeneration(same), F) ≈
        reproduction_number(NextGeneration(chain), F)
    # A multiplier at or near zero keeps its digits and its derivative.
    paused(c) = PiecewiseCTMC(chain, [1.0, 2.0], [1.0, c, 1.0])
    R(c) = reproduction_number(NextGeneration(paused(c)), F)
    exact(c) = infectious(paused(c), [1.0, 2.0])
    @test R(0.0) ≈ exact(0.0) rtol = 1.0e-12
    @test R(1.0e-12) ≈ exact(1.0e-12) rtol = 1.0e-12
    @test R(1.0e-12) < R(0.0)
    slope = ForwardDiff.derivative(exact, 0.0)
    @test ForwardDiff.derivative(R, 0.0) ≈ slope rtol = 1.0e-6
    stuck = PiecewiseCTMC(chain, [1.0], [1.0, 0.0])
    @test_throws "stay infected for ever" NextGeneration(stuck)
end

@testitem "NextGeneration agrees with the SEIR generation time" begin
    using ReproductionNumber: GrowthRate, NextGeneration
    using ConvolvedDistributions, Distributions, LinearAlgebra, QuadGK
    β, σ, γ = 0.5, 0.2, 0.25
    F = [0.0 β; 0.0 0.0]
    V = [σ 0.0; -σ γ]
    R0 = reproduction_number(NextGeneration(V), F)
    # A case infects at rate β while in I, so its infectiousness at age τ is
    # β times the I entry of exp(-V τ) from E. Its integral is R0, and
    # divided by R0 it is the generation-time density, Exp(σ) + Exp(γ).
    kernel(τ) = β * exp(-V * τ)[2, 1]
    @test quadgk(kernel, 0, Inf)[1] ≈ R0
    gt = convolved(Exponential(1 / σ), Exponential(1 / γ))
    for τ in (0.5, 3.0, 10.0)
        @test kernel(τ) ≈ R0 * pdf(gt, τ)
    end
    # The Jacobian of the infected compartments, F - V, grows at rate r,
    # which solves the Euler–Lotka equation R0 E[exp(-r T)] = 1.
    r = maximum(real, eigvals(F - V))
    @test R0 * mgf(gt, -r) ≈ 1
    @test growth_rate(GrowthRate(gt), R0) ≈ r
end

@testitem "next_generation_eigen gives the dominant eigen-decomposition" begin
    using ReproductionNumber: NextGeneration, next_generation_eigen
    using LinearAlgebra
    F = [0.4 0.1; 0.2 0.3]
    V = [0.25 0.0; -0.05 0.35]
    for r in (0.0, 0.1)
        λ, w, u = next_generation_eigen(F, V; r)
        K = F / (V + r * I)
        @test λ ≈ maximum(real, eigvals(K))
        @test K * w ≈ λ * w
        @test transpose(K) * u ≈ λ * u
        @test sum(w) ≈ 1
        @test dot(u, w) ≈ 1
        @test all(>(0), w)
        @test all(>(0), u)
    end
    λ0, _, _ = next_generation_eigen(F, V)
    @test λ0 ≈ reproduction_number(NextGeneration(V), F)
end

@testitem "next_generation_eigen for a single entry stage" begin
    using ReproductionNumber: next_generation_eigen
    β, σ, γ = 0.5, 0.2, 0.25
    F = [0.0 β; 0.0 0.0]
    V = [σ 0.0; -σ γ]
    λ, w, u = next_generation_eigen(F, V)
    @test λ ≈ β / γ
    @test w ≈ [1.0, 0.0]
    @test u[1] ≈ 1
end

@testitem "next_generation_eigen derivatives match finite differences" begin
    using ReproductionNumber: next_generation_eigen
    using ForwardDiff
    function f(θ, r)
        x = exp.(θ)
        F = [x[1] x[2]; x[3] x[4]]
        V = [x[5] zero(x[5]); -0.05 x[5] + 0.1]
        λ, w, u = next_generation_eigen(F, V; r)
        return [λ; w; u]
    end
    θ = log.([0.4, 0.1, 0.2, 0.3, 0.25])
    h = 1.0e-6
    for r in (0.0, 0.1)
        J = ForwardDiff.jacobian(t -> f(t, r), θ)
        Jfd = reduce(
            hcat, map(eachindex(θ)) do i
                e = [j == i ? h : 0.0 for j in eachindex(θ)]
                (f(θ + e, r) - f(θ - e, r)) / 2h
            end
        )
        @test J ≈ Jfd rtol = 1.0e-6
    end
end

@testitem "NextGeneration with a repeated or zero dominant eigenvalue" begin
    using ReproductionNumber: NextGeneration
    using ForwardDiff
    # Two identical groups that do not mix share the dominant eigenvalue.
    γ = 0.25
    V = [γ 0.0; 0.0 γ]
    @test reproduction_number(NextGeneration(V), [0.5 0.0; 0.0 0.5]) ≈ 2
    g = ForwardDiff.gradient(
        b -> reproduction_number(NextGeneration(V), [b 0.0; 0.0 b]), [0.5]
    )
    @test g ≈ [1 / γ]
    # No transmission gives R0 = 0, as on a day with no contacts.
    Vseir = [0.2 0.0; -0.2 0.25]
    @test reproduction_number(NextGeneration(Vseir), zeros(2, 2)) == 0
    g0 = ForwardDiff.gradient(
        b -> reproduction_number(NextGeneration(Vseir), [0.0 b[1]; 0.0 0.0]),
        [0.0]
    )
    @test g0 ≈ [1 / 0.25]
end

@testitem "NextGeneration when a smaller eigenvalue is repeated" begin
    using ReproductionNumber: NextGeneration
    using ForwardDiff, LinearAlgebra
    # Next-generation matrices often have several zero eigenvalues, some
    # without a full set of eigenvectors. The left vector of the dominant
    # one must not depend on them.
    Ks = (
        [2.0 1 0; 0 0.5 1; 0 0 0.5],
        [2.0 1 1; 0 0 1; 0 0 0],
        [1.5 1 1 1; 0 0 1 0; 0 0 0 1; 0 0 0 0],
    )
    # The slopes of the dominant eigenvalue in the bottom-left entry at 0.
    expected = (4 / 9, 3 / 4, 38 / 27)
    for (K, slope) in zip(Ks, expected)
        n = size(K, 1)
        V = Matrix(1.0I, n, n)
        along(t) = K + t * [i == n && j == 1 for i in 1:n, j in 1:n]
        R(t) = reproduction_number(NextGeneration(V), along(t))
        dominant(t) = maximum(real, eigvals(along(t)))
        @test ForwardDiff.derivative(R, 0.0) ≈ slope rtol = 1.0e-8
        for t in (0.0, 0.1)
            @test R(t) ≈ dominant(t)
            h = 1.0e-6
            fd = (dominant(t + h) - dominant(t - h)) / 2h
            @test ForwardDiff.derivative(R, t) ≈ fd rtol = 1.0e-5
        end
    end
end

@testitem "NextGeneration gradient with a small gap at any scale" begin
    using ReproductionNumber: NextGeneration
    using ForwardDiff, LinearAlgebra
    # The two largest eigenvalues are about 1.3% apart. Whether λ is simple
    # must not depend on the scale of K.
    K0 = [
        1.0 0.02 0.0 0.1 0.0 0.0
        0.0 0.99 0.02 0.0 0.1 0.0
        0.0 0.0 0.5 0.1 0.0 0.2
        0.1 0.0 0.0 0.3 0.1 0.0
        0.0 0.1 0.0 0.0 0.2 0.1
        0.0 0.0 0.1 0.0 0.0 0.1
    ]
    V = Matrix(1.0I, 6, 6)
    for scale in (1.0e-6, 1.0, 1.0e6)
        K = scale .* K0
        g = ForwardDiff.gradient(
            k -> reproduction_number(NextGeneration(V), reshape(k, 6, 6)),
            vec(K)
        )
        # dλ/dK = y w' / y'w, from the right and left eigenvectors.
        e = eigen(K)
        w = real.(e.vectors[:, argmax(real.(e.values))])
        el = eigen(permutedims(K))
        y = real.(el.vectors[:, argmax(real.(el.values))])
        exact = vec(y * permutedims(w)) ./ dot(y, w)
        @test g ≈ exact rtol = 1.0e-8
    end
end

@testitem "next_generation_eigen explains an undetermined mix" begin
    using ReproductionNumber: next_generation_eigen
    γ = 0.25
    V = [γ 0.0; 0.0 γ]
    # Identical groups that do not mix: the eigenvalue is repeated.
    @test_throws "is repeated" next_generation_eigen([0.5 0.0; 0.0 0.5], V)
    # No transmission.
    @test_throws "no transmission" next_generation_eigen(zeros(2, 2), V)
    # Groups that do not mix but differ are still determined.
    λ, w, u = next_generation_eigen([0.5 0.0; 0.0 0.3], V)
    @test λ ≈ 2
    @test w ≈ [1.0, 0.0]
end

@testitem "next_generation_eigen checks the growth rate" begin
    using ReproductionNumber: next_generation_eigen
    # Two stages: the slowest exit rate of V is 0.2, so r must be above -0.2.
    F = [0.6 0.2; 0.3 0.3]
    V = [0.4 0.0; 0.0 0.2]
    for r in (-0.2, -0.21, -0.25, -0.3, -0.39, Inf, -Inf, NaN)
        @test_throws ArgumentError next_generation_eigen(F, V; r)
    end
    λ, w, u = next_generation_eigen(F, V; r = -0.1)
    @test λ > 0
    @test sum(w) ≈ 1
    # Four stages in a chain, the last the slowest, leaving at rate 0.2.
    V4 = [
        0.8 0.0 0.0 0.0; -0.8 0.8 0.0 0.0; 0.0 -0.8 0.8 0.0; 0.0 0.0 -0.8 0.2
    ]
    F4 = zeros(4, 4)
    F4[1, :] .= 0.3
    for r in (-0.2, -0.25, -0.5)
        @test_throws ArgumentError next_generation_eigen(F4, V4; r)
    end
    @test first(next_generation_eigen(F4, V4; r = -0.1)) > 0
end

@testitem "NextGeneration refuses matrices of the wrong sign" begin
    using ReproductionNumber: NextGeneration, next_generation_eigen
    F = [0.0 0.5; 0.0 0.0]
    # The generator, the negative of V.
    @test_throws "rates out of each infected stage" reproduction_number(
        NextGeneration([-0.2 0.0; 0.2 -0.25]), F
    )
    @test_throws "F needs non-negative rates" reproduction_number(
        NextGeneration([1.0 0.0; 0.0 1.0]), [-2.0 0.0; 0.0 -3.0]
    )
    @test_throws "rates out of each infected stage" next_generation_eigen(
        F, [-0.2 0.0; 0.2 -0.25]
    )
end
