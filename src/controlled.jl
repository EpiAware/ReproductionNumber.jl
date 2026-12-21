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
    `mean`, `pdf` and an integer `eltype`; see [Laws](@ref laws).
  - `p`: the probability that a transmission survives the intervention, or
    a law for it on ``[0, 1]``; see [Laws](@ref laws).

# Examples

```jldoctest
julia> using ReproductionNumber, Distributions

julia> using ReproductionNumber: Offspring, controlled

julia> law = controlled(NegativeBinomial(0.5, 0.2), 0.3);

julia> reproduction_number(Offspring(), law) ≈ 0.3 * mean(NegativeBinomial(0.5, 0.2))
true

julia> mean(controlled(NegativeBinomial(0.5, 0.2), Beta(2.0, 4.0))) ≈ 2.0 / 6.0 * 2.0
true
```
"""
function controlled(law, p::Real)
    _check_law(law, "offspring law"; unary = (mean,))
    return compound(law, Bernoulli(p))
end

# A law for `p` is mixed over, unless it holds all its mass at one value.
function controlled(law, p)
    _check_law(law, "offspring law"; unary = (mean,))
    _check_law(p, "law for `p`"; unary = (minimum, maximum))
    lo, hi = minimum(p), maximum(p)
    lo == hi && return controlled(law, lo)
    return mixed(q -> compound(law, Bernoulli(q)), p)
end
