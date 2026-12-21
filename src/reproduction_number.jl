@doc raw"""
Supertype of every reproduction number method.

A concrete method holds only what its method needs, and selects the method
through dispatch on [`reproduction_number`](@ref).
"""
abstract type ReproductionMethod end

@doc raw"""
Reproduction number from `x` by `method`.

Every reproduction number in the package comes through this function.
Each method type adds its own methods.

The dimension rule matches ComposableRecurrences: a scalar maps to a scalar,
a vector is over time, and a matrix is strata (rows) by time (columns).
A method keeps the shape of `x` unless its docstring says otherwise.

An elementwise method implements only the scalar method.
The array method below lifts it to vectors and matrices, so no method writes
its own broadcasting.
A method that needs the whole series implements its vector and matrix
methods itself, and these take precedence over the lift.

# Arguments

  - `method`: the method, a subtype of [`ReproductionMethod`](@ref).
  - `x`: the data the method uses, as a scalar, a vector over time or a
    matrix of strata by time.

# Examples

```jldoctest
julia> using ReproductionNumber

julia> using ReproductionNumber: ReproductionMethod

julia> struct Double <: ReproductionMethod end

julia> ReproductionNumber.reproduction_number(::Double, x::Real) = 2x;

julia> reproduction_number(Double(), [1.0 2.0; 3.0 4.0])
2×2 Matrix{Float64}:
 2.0  4.0
 6.0  8.0
```
"""
function reproduction_number(method::ReproductionMethod, x::AbstractArray)
    return map(xi -> reproduction_number(method, xi), x)
end
