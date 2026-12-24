@testsnippet SEIRMatrices begin
    using ReproductionNumber: NextGeneration, next_generation_eigen
    # SEIR: I infects at rate β, E leaves at rate σ and I at rate γ.
    β, σ, γ = 0.5, 0.2, 0.25
    F = [0.0 β; 0.0 0.0]
    V = [σ 0.0; -σ γ]
end

@testitem "NextGeneration for SIR and SEIR" setup = [SEIRMatrices] begin
    using ForwardDiff
    sir = NextGeneration(fill(γ, 1, 1))
    @test reproduction_number(sir, fill(β, 1, 1)) ≈ β / γ
    @test (@inferred reproduction_number(NextGeneration(V), F)) ≈ β / γ
    # A single entry stage.
    λ, w, u = next_generation_eigen(F, V)
    @test λ ≈ β / γ
    @test w ≈ [1.0, 0.0]
    @test u[1] ≈ 1
    # Over time, one F a day.
    Fs = [[0.0 b; 0.0 0.0] for b in (0.25, 0.5, 0.75)]
    @test reproduction_number(NextGeneration(V), Fs) ≈ [1.0, 2.0, 3.0]
    # R0 = β / γ, so the gradient in (β, σ, γ) is (1 / γ, 0, -β / γ^2).
    function R0(θ)
        b, s, g = θ
        Fθ = [zero(b) b; zero(b) zero(b)]
        Vθ = [s zero(s); -s g]
        return reproduction_number(NextGeneration(Vθ), Fθ)
    end
    exact = [1 / γ, 0, -β / γ^2]
    @test ForwardDiff.gradient(R0, [β, σ, γ]) ≈ exact atol = 1.0e-10
end

@testitem "NextGeneration for an Erlang infectious period" begin
    using ReproductionNumber: NextGeneration
    using LoweredDistributions, Distributions
    β, mean_period, n = 0.3, 4.0, 3
    k = n / mean_period
    # Stages 1 to n of the infectious period, each transmitting at β.
    F = zeros(n, n)
    F[1, :] .= β
    V = [i == j ? k : (i == j + 1 ? -k : 0.0) for i in 1:n, j in 1:n]
    # The same stages from a LoweredDistributions lowering.
    chain = lower(Gamma(n, mean_period / n))
    lowered = NextGeneration(chain)
    @test lowered.V == -permutedims(LoweredDistributions.subgenerator(chain))
    for m in (NextGeneration(V), lowered)
        @test reproduction_number(m, F) ≈ β * mean_period
    end
end

@testitem "NextGeneration for two groups" begin
    using ReproductionNumber: NextGeneration
    using LinearAlgebra
    B = [0.4 0.1; 0.2 0.3]
    γ = 0.25
    tr, dt = sum(diag(B)), det(B)
    # Groups that only infect each other give a real dominant eigenvalue.
    cases = (
        (B, (tr + sqrt(tr^2 - 4dt)) / 2 / γ),
        ([0.0 0.4; 0.1 0.0], sqrt(0.4 * 0.1) / γ),
    )
    m = NextGeneration(Matrix(γ * I, 2, 2))
    for (K, R0) in cases
        @test reproduction_number(m, K) ≈ R0
    end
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
    # A zero multiplier freezes the chain on its interval.
    frozen = PiecewiseCTMC(chain, [1.0, 2.0, 5.0], [2.0, 0.0, 0.5, 3.0])
    for (m, breaks) in ((faster, [4.0]), (frozen, [1.0, 2.0, 5.0]))
        @test reproduction_number(NextGeneration(m), F) ≈
            infectious(m, breaks)
    end
    # Multipliers of one give the chain's own R0.
    same = PiecewiseCTMC(chain, [1.0, 2.5], [1.0, 1.0, 1.0])
    @test reproduction_number(NextGeneration(same), F) ≈
        reproduction_number(NextGeneration(chain), F)
    # A multiplier at or near zero keeps its digits and its derivative.
    paused(c) = PiecewiseCTMC(chain, [1.0, 2.0], [1.0, c, 1.0])
    R(c) = reproduction_number(NextGeneration(paused(c)), F)
    exact(c) = infectious(paused(c), [1.0, 2.0])
    for c in (0.0, 1.0e-12)
        @test R(c) ≈ exact(c) rtol = 1.0e-12
    end
    @test R(1.0e-12) < R(0.0)
    slope = ForwardDiff.derivative(exact, 0.0)
    @test ForwardDiff.derivative(R, 0.0) ≈ slope rtol = 1.0e-6
    stuck = PiecewiseCTMC(chain, [1.0], [1.0, 0.0])
    @test_throws "stay infected for ever" NextGeneration(stuck)
end

@testitem "NextGeneration agrees with the SEIR generation time" setup = [
    SEIRMatrices,
] begin
    using ReproductionNumber: GrowthRate
    using ConvolvedDistributions, Distributions, LinearAlgebra, QuadGK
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
    using ForwardDiff, LinearAlgebra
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
    # Derivatives match finite differences, in log rates around F and V.
    function f(θ, r)
        x = exp.(θ)
        Fθ = [x[1] x[2]; x[3] x[4]]
        Vθ = [x[5] zero(x[5]); -0.05 x[5] + 0.1]
        λ, w, u = next_generation_eigen(Fθ, Vθ; r)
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

@testitem "NextGeneration with a repeated, defective or zero eigenvalue" begin
    using ReproductionNumber: NextGeneration, next_generation_eigen
    using ForwardDiff
    γ = 0.25
    V = [γ 0.0; 0.0 γ]
    R(V, F) = reproduction_number(NextGeneration(V), F)
    # Two identical groups that do not mix share the dominant eigenvalue,
    # which leaves the mix undetermined.
    @test R(V, [0.5 0.0; 0.0 0.5]) ≈ 2
    g = ForwardDiff.gradient(b -> R(V, [b 0.0; 0.0 b]), [0.5])
    @test g ≈ [1 / γ]
    @test_throws "is repeated" next_generation_eigen([0.5 0.0; 0.0 0.5], V)
    # Groups that do not mix but differ are still determined.
    λ, w, u = next_generation_eigen([0.5 0.0; 0.0 0.3], V)
    @test λ ≈ 2
    @test w ≈ [1.0, 0.0]
    # A dominant eigenvalue without a full set of eigenvectors.
    @test R([1.0 0.0; 0.0 1.0], [2.0 1.0; 0.0 2.0]) ≈ 2
    @test R([1.0 0.0; 0.0 1.0], [0.0 1.0; 0.0 0.0]) == 0
    # No transmission gives R0 = 0, as on a day with no contacts.
    Vseir = [0.2 0.0; -0.2 0.25]
    @test R(Vseir, zeros(2, 2)) == 0
    g0 = ForwardDiff.gradient(b -> R(Vseir, [0.0 b[1]; 0.0 0.0]), [0.0])
    @test g0 ≈ [1 / 0.25]
    @test_throws "no transmission" next_generation_eigen(zeros(2, 2), V)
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

@testitem "NextGeneration checks the growth rate and signs" setup = [
    SEIRMatrices,
] begin
    # The slowest exit rate of V is 0.2, so r must be above -0.2: from two
    # stages, and from four in a chain with the last the slowest.
    V4 = [
        0.8 0.0 0.0 0.0; -0.8 0.8 0.0 0.0; 0.0 -0.8 0.8 0.0; 0.0 0.0 -0.8 0.2
    ]
    F4 = zeros(4, 4)
    F4[1, :] .= 0.3
    cases = (
        (
            [0.6 0.2; 0.3 0.3], [0.4 0.0; 0.0 0.2],
            (-0.2, -0.21, -0.25, -0.3, -0.39, Inf, -Inf, NaN),
        ),
        (F4, V4, (-0.2, -0.25, -0.5)),
    )
    for (Fr, Vr, bad) in cases
        for r in bad
            @test_throws ArgumentError next_generation_eigen(Fr, Vr; r)
        end
        λ, w, u = next_generation_eigen(Fr, Vr; r = -0.1)
        @test λ > 0
        @test sum(w) ≈ 1
    end
    # The generator, the negative of V, is refused.
    msg = "rates out of each infected stage"
    @test_throws msg reproduction_number(NextGeneration(-V), F)
    @test_throws msg next_generation_eigen(F, -V)
    # F in place of V is refused when the method is built.
    @test_throws "not swapped" NextGeneration(F)
    @test_throws "F needs non-negative rates" reproduction_number(
        NextGeneration([1.0 0.0; 0.0 1.0]), [-2.0 0.0; 0.0 -3.0]
    )
end
