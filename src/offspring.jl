@doc raw"""
R from an offspring law.

The reproduction number is the mean of the offspring law,

```math
R = \mathbb{E}[Z],
```

where ``Z`` is the number of secondary cases of one case.
The law can come from anywhere: fitted upstream, taken from the literature,
or built with another transform.

# Examples

```jldoctest
julia> using ReproductionNumber, Distributions

julia> using ReproductionNumber: Offspring

julia> R, k = 2.0, 0.5;

julia> reproduction_number(Offspring(), NegativeBinomial(k, k / (k + R)))
2.0
```
"""
struct Offspring <: ReproductionMethod end

@doc raw"""
R as the mean of the offspring law `law`.

# Arguments

  - `method`: an [`Offspring`](@ref) method.
  - `law`: the offspring law, a discrete distribution on the non-negative
    integers.
"""
function reproduction_number(::Offspring, law::DiscreteUnivariateDistribution)
    return mean(law)
end
