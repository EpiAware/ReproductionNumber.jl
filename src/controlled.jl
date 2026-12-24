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
A law for `p` with all its mass at one value, such as `Dirac`, gives the
fixed-`p` law.

# Arguments

  - `law`: the offspring law on the non-negative integers: any law with
    `mean`, `minimum`, `pdf` and an integer `eltype`; see [Laws](@ref laws).
  - `p`: the probability that a transmission survives the intervention, or
    a law for it on ``[0, 1]``; see [Laws](@ref laws).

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
function controlled(law, p::Real)
    _check_offspring_law(law; unary = (mean,))
    # Checked on its value alone: ForwardDiff orders a dual by its partials
    # when the values are equal, so a `p` of one seeded with a positive
    # partial is above one, and `Bernoulli`'s own check would refuse it.
    nondifferentiable(_check_survival)(p)
    return compound(law, Bernoulli(p; check_args = false))
end

function _check_survival(p)
    0 <= p <= 1 || throw(
        DomainError(p, "`p` is a probability, so it must lie on [0, 1]")
    )
    return nothing
end

# A law for `p` is mixed over, unless it holds all its mass at one value.
# A discrete law is summed over its support; a continuous one is integrated
# by ConvolvedDistributions, and its total probability checked.
function controlled(law, p)
    _check_offspring_law(law; unary = (mean,))
    _check_law(p, "law for `p`"; unary = (minimum, maximum))
    lo, hi = minimum(p), maximum(p)
    0 <= lo && hi <= 1 || throw(
        ArgumentError(
            "`p` is a probability, so its law needs to lie on [0, 1], got " *
                "[$(lo), $(hi)]"
        )
    )
    lo == hi && return controlled(law, lo)
    p isa DiscreteUnivariateDistribution && return MixtureModel(
        [compound(law, Bernoulli(q)) for q in support(p)], probs(p)
    )
    _check_mass(law, p)
    return mixed(_Survivors(law), p)
end

# The offspring that survive control, for a survival probability `q`. A
# callable struct, not a closure, so ConvolvedDistributions rebuilds the
# offspring law with its parameters and a compiled ReverseDiff tape can
# replay it.
struct _Survivors{L}
    law::L
end
(s::_Survivors)(q) = compound(s.law, Bernoulli(q))

# The mixed law's total probability, its PGF at one, on plain values.
function _check_mass(law, p)
    total = nondifferentiable(
        () -> pgf(
            mixed(_Survivors(_plain_gt(law)), _plain_gt(p)),
            1.0
        )
    )()
    abs(total - 1) <= 1.0e-6 || throw(
        ArgumentError(
            "the controlled law holds a total probability of $(total), not " *
                "one: the integral over the law for `p` is not accurate " *
                "enough for this law"
        )
    )
    return nothing
end
