# Rt along a solved compartmental model: NextGeneration with F evaluated at
# the state of an ODE solution at each saved time.
module ReproductionNumberSciMLBaseExt

using ReproductionNumber: ReproductionNumber, NextGeneration
using SciMLBase: AbstractODESolution

@doc raw"""
Rt along a solved compartmental model.

`F(u, p, t)` gives the new-infection rates into the infected compartments at
state `u`, parameters `p` and time `t`, such as ``\beta S(t) / N`` for SEIR.
Rt at each saved time of `sol` is the R0 of `F` there, with the transitions
`V` of `method`.

# Arguments

  - `method`: a [`NextGeneration`](@ref) method holding ``V``.
  - `F`: a function `F(u, p, t)` returning the matrix ``F`` at a state.
  - `sol`: an ODE solution.

# Examples

```julia
using ReproductionNumber, OrdinaryDiffEqTsit5
using ReproductionNumber: NextGeneration

sol = solve(ODEProblem(seir!, u0, (0.0, 150.0), (β, σ, γ)), Tsit5())
F(u, p, t) = [0.0 p[1] * u[1] / sum(u); 0.0 0.0]
Rt = reproduction_number(NextGeneration([σ 0.0; -σ γ]), F, sol)
```
"""
function ReproductionNumber.reproduction_number(
        method::NextGeneration, F, sol::AbstractODESolution
    )
    p = sol.prob.p
    return map(
        (u, t) -> ReproductionNumber.reproduction_number(method, F(u, p, t)),
        sol.u, sol.t
    )
end

end
