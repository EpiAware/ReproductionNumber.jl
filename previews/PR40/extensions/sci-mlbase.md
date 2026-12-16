# SciMLBase

Loading SciMLBase, for example through OrdinaryDiffEq, lets [`NextGeneration`](/lib/public#ReproductionNumber.NextGeneration) give Rt along a solved compartmental model. `reproduction_number(NextGeneration(V), F, sol)` evaluates `F(u, p, t)` at the state of each saved time of `sol`, and returns Rt at `sol.t`. The [Rt along a compartmental model](/tutorials/rt-along-an-ode#rt-along-an-ode) tutorial shows the same Rt built by hand.

```julia
using ReproductionNumber, OrdinaryDiffEqTsit5
using ReproductionNumber: NextGeneration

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
Rt = reproduction_number(NextGeneration([σ 0.0; -σ γ]), F, sol)
round.(Rt[[1, 50, 100, 151]]; digits = 2)
```

```ansi
4-element Vector{Float64}:
 2.0
 1.64
 0.47
 0.41
```

Rt starts at R0 = β / γ = 2 and falls as the susceptibles are used up.
