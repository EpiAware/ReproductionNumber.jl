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
The result is a `ReproductionNumber.Controlled` law, whose PGF is
``\mathbb{E}_p\left[G(1 - p + p s)\right]`` with ``G`` the PGF of `law`.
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
    return Controlled(law, p)
end

@doc raw"""
An offspring law `law` controlled with a survival probability drawn once per
case from the law `p` on ``[0, 1]``.

Its `pdf` and `pgf` average those of the fixed-``p`` law over `p`, by
Gauss–Legendre quadrature from ConvolvedDistributions, and it is sampled by
drawing ``p`` and then the fixed-``p`` law.
Build it with [`controlled`](@ref).
The `law` and `p` fields hold the two laws.
"""
struct Controlled{
        L <: DiscreteUnivariateDistribution,
        P <: ContinuousUnivariateDistribution,
    } <: DiscreteUnivariateDistribution
    "The offspring law without control."
    law::L
    "The law of the per-case survival probability."
    p::P
end

# The fixed-p law, and an expectation over p on its support within [0, 1].
_given(d::Controlled, q) = compound(d.law, Bernoulli(q))
function _expect(f, d::Controlled)
    lo, hi = max(0, minimum(d.p)), min(1, maximum(d.p))
    return gl_integrate(q -> pdf(d.p, q) * f(q), lo, hi)
end

function Distributions.pdf(d::Controlled, x::Real)
    return _expect(q -> pdf(_given(d, q), x), d)
end
Distributions.logpdf(d::Controlled, x::Real) = log(pdf(d, x))
Distributions.mean(d::Controlled) = mean(d.law) * mean(d.p)
function Distributions.var(d::Controlled)
    m, v = mean(d.law), var(d.law)
    Ep, Ep2 = mean(d.p), var(d.p) + mean(d.p)^2
    return Ep2 * v + (Ep - Ep2) * m + m^2 * var(d.p)
end
Base.minimum(::Controlled) = 0
Base.maximum(d::Controlled) = maximum(d.law)
Distributions.insupport(d::Controlled, x::Real) = insupport(d.law, x)
function Distributions.partype(d::Controlled)
    return promote_type(partype(d.law), partype(d.p))
end
function Base.rand(rng::AbstractRNG, d::Controlled)
    return rand(rng, _given(d, rand(rng, d.p)))
end
function ConvolvedDistributions.pgf(d::Controlled, s::Real)
    return _expect(q -> pgf(d.law, 1 - q + q * s), d)
end
