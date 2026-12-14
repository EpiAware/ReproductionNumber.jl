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
A `Transform` that takes a distribution as its parameter
(ComposableRecurrences.jl#1114) would let it use the rule.

# Arguments

  - `law`: the offspring law, a discrete distribution on the non-negative
    integers.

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
        law::DiscreteUnivariateDistribution; generations::Integer
    )
    q = CR.Transform(s -> pgf(law, s))
    T = float(partype(law))
    run = Recurrence([one(T)]; modifiers = (q,))
    return run(; history = [zero(T)], stop = generations)[end]
end
