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
A `Transform` that takes a distribution as its parameter would let it use
the rule.

# Arguments

  - `law`: the offspring law on the non-negative integers: any law with
    `pgf`, such as a Distributions or ConvolvedDistributions law.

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
    _check_law(law, "offspring law"; binary = (pgf,))
    q = CR.Transform(s -> pgf(law, s))
    T = float(safe_partype(law))
    run = Recurrence([one(T)]; modifiers = (q,))
    return run(; history = [zero(T)], stop = generations)[end]
end
