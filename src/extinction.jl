@doc raw"""
The probability that a branching process with offspring law `law` has died
out by generation `generations`, from one initial case.

With ``G`` the probability generating function (PGF) of the offspring law,

```math
q_g = G(q_{g-1}), \qquad q_0 = 0,
```

and ``q_g`` tends to the extinction probability as ``g`` grows.
ComposableRecurrences iterates the PGF, with ConvolvedDistributions' `pgf`.

Until ComposableRecurrences' `Transform` takes a distribution in its
parameters (ComposableRecurrences.jl#1114), the law is passed as its
parameters and rebuilt from them in each step.
So `law` must be a Distributions family whose constructor takes its
`params`.

# Arguments

  - `law`: the offspring law, a discrete distribution on the non-negative
    integers.

# Keyword Arguments

  - `generations`: the number of generations to iterate.

# Examples

```jldoctest
julia> using ReproductionNumber, Distributions

julia> R, k = 2.0, 0.5;

julia> q = extinction_probability(NegativeBinomial(k, k / (k + R)); generations = 50);

julia> round(q; digits = 3)
0.64
```
"""
function extinction_probability(
        law::DiscreteUnivariateDistribution; generations::Integer
    )
    family = typeof(law).name.wrapper
    G = (s, θ) -> pgf(family(θ...), s)
    q = CR.Transform(G, params(law))
    T = float(partype(law))
    run = Recurrence([one(T)]; modifiers = (q,))
    return run(; history = [zero(T)], stop = generations)[end]
end
