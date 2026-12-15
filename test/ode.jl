@testitem "Rt along a solved SEIR model" begin
    using ReproductionNumber: NextGeneration
    using OrdinaryDiffEqTsit5
    function seir!(du, u, p, t)
        S, E, I, R = u
        β, σ, γ = p
        N = S + E + I + R
        du[1] = -β * S * I / N
        du[2] = β * S * I / N - σ * E
        du[3] = σ * E - γ * I
        du[4] = γ * I
        return nothing
    end
    β, σ, γ = 0.5, 0.2, 0.25
    prob = ODEProblem(seir!, [9990.0, 0.0, 10.0, 0.0], (0.0, 150.0), (β, σ, γ))
    sol = solve(prob, Tsit5(); saveat = 1.0)
    F(u, p, t) = [0.0 p[1] * u[1] / sum(u); 0.0 0.0]
    method = NextGeneration([σ 0.0; -σ γ])
    Rt = reproduction_number(method, F, sol)
    @test length(Rt) == length(sol.t)
    # For SEIR, Rt is R0 S(t) / N with R0 = β / γ.
    @test Rt ≈ [(β / γ) * u[1] / sum(u) for u in sol.u]
    @test Rt[1] > 1 > Rt[end]
end

@testitem "Rt along a solution uses the parameters and time" begin
    using ReproductionNumber: NextGeneration
    using OrdinaryDiffEqTsit5, ForwardDiff
    decay!(du, u, p, t) = (du .= -p[1] .* u; nothing)
    sol = solve(
        ODEProblem(decay!, [1.0, 1.0], (0.0, 2.0), (0.5,)), Tsit5();
        saveat = 1.0
    )
    V = [0.25 0.0; 0.0 0.25]
    # Transmission that falls over time and scales with the state.
    F(u, p, t) = [0.0 u[1] * exp(-t); p[1] * u[2] 0.0]
    Rt = reproduction_number(NextGeneration(V), F, sol)
    @test Rt ≈ [
        reproduction_number(NextGeneration(V), F(u, (0.5,), t))
            for (u, t) in zip(sol.u, sol.t)
    ]
    # The derivative in a transmission parameter passes through F.
    g = ForwardDiff.derivative(
        b -> sum(
            reproduction_number(
                NextGeneration(V), (u, p, t) -> b .* F(u, p, t), sol
            )
        ),
        1.0
    )
    @test g ≈ sum(Rt)
end
