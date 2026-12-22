@doc raw"""
The probability that a branching process with offspring law `law` has died
out by generation `generations`, from one initial case.

With ``G`` the probability generating function (PGF) of the offspring law,

```math
q_g = G(q_{g-1}), \qquad q_0 = 0,
```

and ``q_g`` tends to the extinction probability as ``g`` grows.
ComposableRecurrences iterates the PGF, with ConvolvedDistributions' `pgf`.
Any law with a `pgf` works, including a [`controlled`](@ref) law.

The map holds the law, so ComposableRecurrences differentiates the iteration
by plain AD rather than its own rule, and says so once per session.

# Arguments

  - `law`: the offspring law on the non-negative integers: any law with
    `pgf`, `minimum` and an integer `eltype`; see [Laws](@ref laws).

# Keyword Arguments

  - `generations`: the number of generations to iterate.

# Examples

```julia
using ReproductionNumber, Distributions
R, k = 2.0, 0.5
extinction_probability(NegativeBinomial(k, k / (k + R)); generations = 50)
# 0.640
```
"""
function extinction_probability(
        law; generations::Integer
    )
    _check_offspring_law(law; binary = (pgf,))
    generations >= 0 || throw(
        ArgumentError("`generations` must be at least 0, got $(generations)")
    )
    T = float(safe_partype(law))
    # One case, alive at generation 0.
    generations == 0 && return zero(T)
    q = CR.Transform(s -> pgf(law, s))
    run = Recurrence([one(T)]; modifiers = (q,))
    return run(; history = [zero(T)], stop = generations)[end]
end
