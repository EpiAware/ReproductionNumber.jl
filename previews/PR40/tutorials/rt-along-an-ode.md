# Rt along a compartmental model

R0 holds at the start of an epidemic, when everyone is susceptible. Along a solved compartmental model, the next-generation matrix changes as the susceptibles are used up, and its spectral radius is the reproduction number at each time. [`NextGeneration`](/lib/public#ReproductionNumber.NextGeneration) gives it from the state of the model, with no ODE-specific code. The ODE solver, OrdinaryDiffEq, is a docs dependency only.

## Solve an SEIR model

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
u0 = [9990.0, 0.0, 10.0, 0.0]
sol = solve(ODEProblem(seir!, u0, (0.0, 150.0), (β, σ, γ)), Tsit5(); saveat = 1.0)
sol.u[end]
```

```ansi
4-element Vector{Float64}:
 2033.910885977221
    3.6651986922672926
    4.313304975316784
 7958.110610355196
```

## Rt along the trajectory

New infections enter E at rate $\beta S(t) / N$ per infectious person, so $F$ depends on the state. $V$ holds the transitions out of E and I, as for R0. A vector of $F$, one per saved time, gives Rt along the trajectory.

```julia
V = [σ 0.0; -σ γ]
F(u) = [0.0 β * u[1] / sum(u); 0.0 0.0]
Rt = reproduction_number(NextGeneration(V), [F(u) for u in sol.u])
round.(Rt[[1, 50, 100, 151]]; digits = 2)
```

```ansi
4-element Vector{Float64}:
 2.0
 1.64
 0.47
 0.41
```

For SEIR this is $R_0 S(t) / N$, with $R_0 = \beta / \gamma$.

```julia
S_share = [u[1] / sum(u) for u in sol.u]
maximum(abs.(Rt .- (β / γ) .* S_share))
```

```ansi
0.0
```

Rt falls below one about when the infectious compartment peaks, and the epidemic then declines.

```julia
using CairoMakie, AlgebraOfGraphics, DataFramesMeta
set_theme!(theme_latexfonts(); fontsize = 14)

df = vcat(
    DataFrame(day = sol.t, value = Rt, series = "Rt"),
    DataFrame(
        day = sol.t, value = [u[3] for u in sol.u] ./ maximum(u[3] for u in sol.u),
        series = "Infectious, scaled to its peak",
    ),
)
draw(
    data(df) *
        mapping(:day => "Day", :value => "", color = :series => "") *
        visual(Lines, linewidth = 2)
)
```

![](qveffcz.png){width=600px height=450px}
