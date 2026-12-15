@doc raw"""
The offspring law under control, where each transmission survives an
intervention with probability `p`.

With a fixed `p`, each of the ``Z`` secondary cases of the offspring law
survives independently, so the controlled law is the compound

```math
Z_c = \sum_{i=1}^{Z} B_i, \qquad B_i \sim \mathrm{Bernoulli}(p),
```

with mean ``p R``.
ConvolvedDistributions builds it with `compound`, which gives its `pmf`,
`mean` and `pgf`.
A typical `p` is the share of transmission before isolation, from the
generation time and the time to isolation.

With a law for `p`, one ``p`` is drawn per case and shared by all of its
contacts, as for isolation at a per-case time.
The result is the ConvolvedDistributions mixture
`mixed(q -> compound(law, Bernoulli(q)), p)` of the fixed-`p` laws over `p`,
whose PGF is ``\mathbb{E}_p\left[G(1 - p + p s)\right]`` with ``G`` the
PGF of `law`.
A `Dirac` law for `p` gives the fixed-`p` law.

# Arguments

  - `law`: the offspring law, a discrete distribution on the non-negative
    integers.
  - `p`: the probability that a transmission survives the intervention, or
    a law for it on ``[0, 1]``.

# Examples

```jldoctest
julia> using ReproductionNumber, Distributions

julia> using ReproductionNumber: Offspring

julia> law = controlled(NegativeBinomial(0.5, 0.2), 0.3);

julia> reproduction_number(Offspring(), law) ≈ 0.3 * mean(NegativeBinomial(0.5, 0.2))
true

julia> mean(controlled(NegativeBinomial(0.5, 0.2), Beta(2.0, 4.0))) ≈ 2.0 / 6.0 * 2.0
true
```
"""
function controlled(law::DiscreteUnivariateDistribution, p::Real)
    return compound(law, Bernoulli(p))
end

function controlled(law::DiscreteUnivariateDistribution, p::Dirac)
    return controlled(law, p.value)
end

function controlled(
        law::DiscreteUnivariateDistribution, p::ContinuousUnivariateDistribution
    )
    return mixed(q -> compound(law, Bernoulli(q)), p)
end
