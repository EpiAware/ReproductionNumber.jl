@doc raw"""
Infections and the infection pressure that led to them, over strata and
time.

R is always infections divided by the pressure that led to them, so the
methods that work R out of a series share three pieces:
[`transmission`](@ref) builds a `Transmission` from a model,
[`combine`](@ref) sums it over strata and days, and
`reproduction_number(t::Transmission)` divides.
A model that is not a ComposableRecurrences `Recurrence` can build a
`Transmission` from its own infections and pressure.

# Arguments

  - `infections`: the infections, a vector over time or a matrix of strata
    by time.
  - `pressure`: the pressure that led to them, of the same shape.

# Examples

```jldoctest
julia> using ReproductionNumber

julia> using ReproductionNumber: Transmission

julia> t = Transmission([2.0 3.0; 1.0 1.0], [1.0 2.0; 2.0 0.0]);

julia> reproduction_number(t)
2×2 Matrix{Float64}:
 2.0    1.5
 0.5  NaN
```
"""
struct Transmission{I <: AbstractVecOrMat, P <: AbstractVecOrMat}
    "The infections, strata by time."
    infections::I
    "The pressure that led to them, strata by time."
    pressure::P
    function Transmission(
            infections::AbstractVecOrMat, pressure::AbstractVecOrMat
        )
        size(infections) == size(pressure) || throw(
            DimensionMismatch(
                "infections are $(size(infections)) but pressure is " *
                    "$(size(pressure))"
            )
        )
        return new{typeof(infections), typeof(pressure)}(infections, pressure)
    end
end

@doc raw"""
How infections are attributed to strata: to the stratum that causes them,
[`ByCause`](@ref), or where they happen, [`ByPlace`](@ref).

A new attribution is a subtype with a [`transmission`](@ref) method.
"""
abstract type Attribution end

@doc raw"""
Attribute infections to the stratum that causes them; see
[`transmission`](@ref).
"""
struct ByCause <: Attribution end

@doc raw"""
Attribute infections to the stratum where they happen; see
[`transmission`](@ref).
"""
struct ByPlace <: Attribution end

@doc raw"""
The infections `y` of a renewal `r` and the pressure that led to them.

For each stratum ``i``, ``p_i`` is its kernel convolution of its own
infections, and ``(K p)_i`` the pressure reaching it through the coupling
``K``.
With `by = ByCause()`, the default, each stratum is credited with the
infections it causes, in proportion to its share of the pressure on each
stratum, and set against its own pressure ``p_j``:

```math
C_j = p_j \sum_i K_{ij} \frac{y_i - a_i}{(K p)_i},
```

where ``a`` are the infections added from outside (`add`), which no
stratum caused.
With `by = ByPlace()` the infections in stratum ``i``, less those added from
outside, are set against ``(K p)_i``, the pressure reaching it.
Imported infections stay in the pressure, since they infect others.

Without a coupling the two agree.
Combined over all strata they agree when each column of ``K`` sums to one.
With a raw contact matrix they do not: `ByCause()` divides by ``\sum p``
and gives a reproduction number, while `ByPlace()` divides by
``\sum K p`` and gives the multiplier on the contact matrix.
R combined over strata is an average over who is infectious now, not the
dominant eigenvalue of the next-generation matrix; for that, see
[`NextGeneration`](@ref ReproductionNumber.NextGeneration).

Depletion stays in, so this is the effective R: each infection a stratum
causes counts as drawn from the pool of the stratum it lands in.
This needs no modifier undone while each modifier acts on each stratum
alone.
`ByCause()` does not support a modifier that moves infections between
strata, such as a `Redistribute`; use `ByPlace()` there.
Infections added from outside are not supported together with a modifier,
since they pass through it; pass a recurrence without modifiers, or
infections that do not include the imports.
With `ByCause()`, infections in a stratum with no pressure on it cannot be
credited to any stratum, so they drop out of every stratum's count; pass
imports as `add` so they are not mistaken for local transmission.

# Arguments

  - `r`: the renewal `Recurrence`.
  - `y`: its infections, a vector over time or a matrix of strata by time.

# Keyword Arguments

  - `history`: the infections before the first time, padded with zeros or
    cut to the kernel's lags, with one row per stratum for a matrix.
  - `by`: an [`Attribution`](@ref); `ByCause()` by default.
  - `add`: the infections added from outside, as passed to the model, or
    `nothing`.

# Examples

```jldoctest
julia> using ReproductionNumber

julia> using ReproductionNumber: transmission

julia> using ComposableRecurrences: Recurrence

julia> r = Recurrence([0.6, 0.4]; coupling = [0.9 0.1; 0.0 1.0]);

julia> t = transmission(r, [2.0 3.0; 4.0 6.0]; history = ones(2, 2));

julia> t.pressure
2×2 Matrix{Float64}:
 1.0  1.6
 1.0  2.8
```
"""
@inline function transmission(
        r::Recurrence, y::AbstractVecOrMat; history,
        by::Attribution = ByCause(), add = nothing
    )
    # Inlined for Enzyme's default mode: it passes on a recurrence.
    _check_add(r, add)
    return transmission(by, r, y, _without(y, add); history = history)
end

# `x` is `y` less the infections added from outside; the pressure comes
# from all of `y`.
# Inlined for Enzyme's default mode: it builds or passes on a recurrence.
@inline function transmission(::ByPlace, r::Recurrence, y, x; history)
    return Transmission(x, CR.pressure(r, y; history = history))
end
# Inlined for Enzyme's default mode: it builds or passes on a recurrence.
@inline function transmission(::ByCause, r::Recurrence, y, x; history)
    _check_undone(r)
    p = CR.pressure(Recurrence(r.kernel), y; history = history)
    r.coupling isa UniformScaling && return Transmission(x, p)
    q = CR.pressure(r, y; history = history)
    share = _ratio_or_zero.(x, q)
    return Transmission(p .* (_coupling_matrix(r.coupling)' * share), p)
end

_without(y, ::Nothing) = y
function _without(y, add)
    x = y .- _added(add, y)
    _check_imports(y, x)
    return x
end

# Imports larger than the infections, beyond rounding, would give a
# negative R, so they are an error that names the stratum and the day.
const _check_imports = nondifferentiable(
    function (y, x)
        tol = sqrt(eps(float(eltype(y))))
        i = findfirst(k -> x[k] < -tol * max(abs(y[k]), 1), eachindex(x))
        i === nothing && return nothing
        where = x isa AbstractVector ? "day $(i)" :
            "stratum $(Tuple(CartesianIndices(x)[i])[1]), day " *
            "$(Tuple(CartesianIndices(x)[i])[2])"
        throw(
            ArgumentError(
                "the infections added from outside are larger than the " *
                    "infections on $(where); `add` must be part of the " *
                    "infections, as the model adds it"
            )
        )
    end
)

# `add` read as the recurrence reads it: a number, a vector over time, a
# strata × time matrix, or a `PerStratum` of one value per stratum or of a
# strata × time matrix.
_added(a::Real, y) = a
_added(a::AbstractVector, y::AbstractVector) = _check_added(a, y, length(y))
function _added(a::AbstractVector, y::AbstractMatrix)
    return reshape(_check_added(a, y, size(y, 2)), 1, :)
end
_added(a::AbstractMatrix, y::AbstractMatrix) = _check_added(a, y, size(y))
_added(a::CR.PerStratum{<:AbstractVector}, y::AbstractMatrix) =
    reshape(_check_added(a.x, y, size(y, 1)), :, 1)
_added(a::CR.PerStratum{<:AbstractMatrix}, y::AbstractMatrix) =
    _check_added(a.x, y, size(y))
_added(a, y) = _bad_added(a, y)

function _check_added(a, y, n)
    (a isa AbstractVector ? length(a) : size(a)) == n && return a
    return _bad_added(a, y)
end
function _bad_added(a, y)
    throw(
        ArgumentError(
            "`add` takes a number, a vector over time, a strata × time " *
                "matrix or a `PerStratum`, as the recurrence does, matching " *
                "infections of size $(size(y)); got $(summary(a))"
        )
    )
end

function _check_add(r::Recurrence, add)
    (add === nothing || isempty(r.modifiers)) && return nothing
    throw(
        ArgumentError(
            "infections added from outside are not supported with " *
                "modifiers, as they pass through them; pass a recurrence " *
                "without modifiers, or infections without the imports"
        )
    )
end

# Depletion is kept as it is; any other modifier changes what a stratum
# causes and needs to be undone.
function _check_undone(r::Recurrence)
    all(m -> m isa CR.Depletion, values(r.modifiers)) && return nothing
    throw(
        ArgumentError(
            "`ByCause()` does not support a modifier that moves " *
                "infections between strata; use `ByPlace()` for the " *
                "infections in each stratum over the pressure reaching it"
        )
    )
end

# The barrier stops Enzyme's default mode treating a caller's constant
# matrix, handed back here, as one that could be differentiated.
_coupling_matrix(c::AbstractMatrix) = _given(c)
@inline _given(x) = Base.compilerbarrier(:const, x)
function _coupling_matrix(c)
    throw(
        ArgumentError(
            "`ByCause()` needs a constant coupling matrix, got a " *
                "$(nameof(typeof(c)))"
        )
    )
end

@doc raw"""
Sum a [`Transmission`](@ref) over groups of strata and over days.

Infections and pressure are summed separately, so the R of a group is the
R that a renewal fitted to its summed infections gives, and the R over a
window is the pressure-weighted mean of the daily R.

# Arguments

  - `t`: a [`Transmission`](@ref).

# Keyword Arguments

  - `groups`: `nothing` to keep the strata, a label per stratum, or a
    groups × strata matrix of weights for groups that overlap or are
    weighted; see [`group_weights`](@ref).
    With labels, the rows follow the order in which they first appear.
  - `window`: the number of days, ending at each day, to sum over; `1` by
    default.

# Examples

```jldoctest
julia> using ReproductionNumber

julia> using ReproductionNumber: Transmission, combine

julia> t = Transmission([2.0 3.0; 1.0 1.0], [1.0 2.0; 2.0 2.0]);

julia> reproduction_number(combine(t; groups = [1, 1]))
1×2 Matrix{Float64}:
 1.0  1.0
```
"""
function combine(t::Transmission; groups = nothing, window::Integer = 1)
    return Transmission(
        _combined(t.infections, groups, window),
        _combined(t.pressure, groups, window)
    )
end

# Always a new array, even for one day and no groups, so a series that is
# not differentiated is never stored beside one that is.
function _combined(x, groups, window::Integer)
    window >= 1 || throw(ArgumentError("window must be at least 1"))
    g = _grouped(x, groups)
    T = size(g, ndims(g))
    starts = max.(1, (1:T) .- (window - 1))
    return CR.window_sums(g, starts, 1:T)
end

_grouped(x, groups) = groups === nothing ? x : _apply_groups(x, groups)
function _apply_groups(x::AbstractMatrix, groups)
    W = group_weights(groups, size(x, 1))
    size(W, 2) == size(x, 1) || throw(
        DimensionMismatch(
            "the group weights cover $(size(W, 2)) strata, but there are " *
                "$(size(x, 1))"
        )
    )
    return W * x
end
function _apply_groups(::AbstractVector, groups)
    throw(ArgumentError("`groups` needs a matrix of strata by time"))
end

@doc raw"""
The groups × strata matrix of weights that `groups` stands for.

A matrix is used as it is.
A vector holds a label per stratum, and gives a row of ones and zeros for
each label, in the order the labels first appear.
A type of your own can add a method.

# Arguments

  - `groups`: the groups.
  - `n`: the number of strata.

# Examples

```jldoctest
julia> using ReproductionNumber: group_weights

julia> group_weights(["b", "a", "b"], 3)
2×3 Matrix{Float64}:
 1.0  0.0  1.0
 0.0  1.0  0.0
```
"""
group_weights(groups::AbstractMatrix, n::Integer) = groups
function group_weights(groups::AbstractVector, n::Integer)
    length(groups) == n || throw(
        ArgumentError(
            "`groups` needs one label per stratum, got $(length(groups)) " *
                "for $(n) strata"
        )
    )
    labels = unique(groups)
    return [Float64(g == s) for g in labels, s in groups]
end

@doc raw"""
R from a [`Transmission`](@ref): its infections over its pressure.

`NaN` where the pressure is at or below `min_pressure`, so a plot leaves a
gap.
A floor above zero is useful for a stratum with almost no infections, where
R jumps from day to day on very little pressure.

# Arguments

  - `t`: a [`Transmission`](@ref), often from [`combine`](@ref).

# Keyword Arguments

  - `min_pressure`: the pressure at or below which R is `NaN`; `0` by
    default.
"""
function reproduction_number(t::Transmission; min_pressure::Real = 0)
    # A broadcast of one scalar function, so the test for no pressure is
    # made again each time a compiled ReverseDiff tape is replayed.
    return _ratio_or_nan.(t.infections, t.pressure, min_pressure)
end

# `NaN` at or below the floor. The divisor is kept away from zero, so no
# derivative there is infinite, and the result is a branch, not `ifelse`,
# whose reverse pass would multiply the `NaN` by a zero adjoint; either
# would give `NaN` gradients for the entries that are kept.
function _ratio_or_nan(num, den, floor)
    none = _at_most(den, floor)
    # One in place of the pressure where there is none, by arithmetic: a
    # select here is folded into the division, which then runs at zero.
    safe = den + none * (one(den) - den)
    ratio = num / safe
    T = float(promote_type(typeof(num), typeof(den)))
    return none ? T(NaN) : ratio
end

# Zero where there is no pressure, as nothing there can be attributed. The
# divisor is one there, by arithmetic, as in `_ratio_or_nan`.
function _ratio_or_zero(num, den)
    none = _at_most(den, 0)
    ratio = num / (den + none * (one(den) - den))
    return ifelse(none, zero(ratio), ratio)
end

# `den <= floor` on the value alone. ForwardDiff orders a dual by its
# partials when the values are equal, so a pressure of zero seeded with a
# positive partial, as in ReverseDiff's broadcast, is above zero; a bound just
# above the floor keeps the values apart. It is at least the smallest normal
# float, as XLA, under Reactant, flushes smaller ones to zero.
function _at_most(den, floor)
    bound = float(floor)
    return den < max(nextfloat(bound), floatmin(bound))
end
