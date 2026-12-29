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

# A number for `history` is the same count on every lag of the kernel, in
# every stratum, so a caller need not know how many lags the GT gives.
_full_history(r, history, x) = history
_full_history(r, history::Real, x::AbstractVector) =
    fill(float(history), CR.nlags(r))
_full_history(r, history::Real, x::AbstractMatrix) =
    fill(float(history), size(x, 1), CR.nlags(r))

# Counts or a history whose element type may hold a float beside something
# that is not one, such as a column that could hold `missing` and holds
# none, as numbers of one concrete type (`_as_numbers`), which refuses a
# missing day. The choice reads the element type only, so the result's type
# is known to the compiler; other element types go to `_check_counts`.
function _as_counts(x::AbstractArray{T}) where {T}
    return _as_counts(x, Val(!isconcretetype(T) && nonmissingtype(T) <: Real))
end
_as_counts(x, ::Val{false}) = x
_as_counts(x, ::Val{true}) = _as_numbers(x, "incidence")
_history_numbers(h) = h
_history_numbers(h::AbstractArray) = _as_numbers(h, "history")

# Incidence counts cases, so a negative entry is a mistake in the data.
function _check_counts(incidence)
    eltype(incidence) <: Number || _counts_error(incidence)
    negative = any(<(0), incidence)
    # A traced array, as under Reactant, has no values to check.
    negative isa Bool || return nothing
    negative || return nothing
    throw(
        ArgumentError(
            "incidence counts cases, so it cannot be negative; got " *
                "$(minimum(incidence))"
        )
    )
end

@noinline function _counts_error(incidence)
    T = eltype(incidence)
    T >: Missing && nonmissingtype(T) <: Number && throw(
        ArgumentError(
            "incidence needs a count for every day; got a " *
                "$(typeof(incidence)) with missing days"
        )
    )
    throw(
        ArgumentError(
            "incidence must be case counts per day, as numbers; got a " *
                "$(typeof(incidence)). Count a line list's onsets per day " *
                "first"
        )
    )
end
