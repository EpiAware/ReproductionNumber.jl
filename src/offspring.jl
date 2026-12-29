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
  - `law`: the offspring law on the non-negative integers: any law with
    `mean`, `minimum` and an integer `eltype`; see [Laws](@ref laws).

# Examples

```jldoctest
julia> using ReproductionNumber, Distributions

julia> using ReproductionNumber: Offspring

julia> reproduction_number(Offspring(), NegativeBinomial(0.5, 0.25))
1.5
```
"""
function reproduction_number(::Offspring, law)
    _check_offspring_law(law; unary = (mean,))
    return mean(law)
end

# An array of laws maps to an array of R, as for any method. An array of
# numbers, such as daily masses, is not an array of laws.
function reproduction_number(method::Offspring, laws::AbstractArray)
    eltype(laws) <: Number && throw(
        ArgumentError(
            "an `Offspring` method takes an offspring law or an array of " *
                "laws, got a $(typeof(laws)); pass the law, such as a " *
                "`DiscreteNonParametric` over the counts"
        )
    )
    return map(law -> reproduction_number(method, law), laws)
end
