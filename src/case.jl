@doc raw"""
The case reproduction number, from daily incidence and a generation time
(GT).

With ``w`` the daily GT masses on lags ``1, \dots, L``, the infection
pressure at time ``t`` is ``\Lambda_t = \sum_{l} w_l I_{t-l}``, and a case at
time ``t`` was infected by a case at time ``s`` with probability
``w_{t-s} / \Lambda_t``.
Summing over the cases each one could have infected gives the case
reproduction number of a case at time ``s``,

```math
R_s = \sum_{l=1}^{L} w_l \frac{I_{s+l}}{\Lambda_{s+l}},
```

the same for every case at ``s``.
A time with cases but no possible infector (``\Lambda_t = 0``) adds nothing.
ComposableRecurrences computes both sums: ``\Lambda`` forward in time, and
``R`` as the same pressure run backward in time.
With strata mixed by a `coupling` matrix ``K``, a case in stratum ``i`` at
``t`` was infected from stratum ``j`` with weight ``K_{ij}``, so the backward
sum mixes by ``K^\top``:
``R_{s,j} = \sum_i K_{ij} \sum_l w_l I_{s+l,i} / \Lambda_{s+l,i}``.
The kernel must be shared by all strata and constant over time, the
coupling a constant matrix, and the recurrence must have no modifiers.
Cases near the end have few later cases to count, so their R is biased
down.

`Case(gt; max_delay, cutoff, kwargs...)` passes other keywords to its
`Recurrence`.
`max_delay` and `cutoff` set the GT discretisation, and a GT law needs the
same methods, as for [`Incidence`](@ref ReproductionNumber.Incidence).
A continuous `gt` needs `using CensoredDistributions` first.
`Case(masses)` takes the daily GT masses on lags 1, 2, … directly, with no
same-day share.
ComposableRecurrences' `delay_masses` starts at lag 0, so pass the GT law
rather than its output.
`Case(r)` uses a built ComposableRecurrences `Recurrence` `r` as it is.
The `recurrence` field holds the renewal recurrence.

A line list becomes daily incidence by counting the onsets on each day:

```julia
incidence = [count(==(t), onsets) for t in first_day:last_day]
```

# Examples

```jldoctest
julia> using ReproductionNumber

julia> using ReproductionNumber: Case

julia> m = Case([0.5, 0.5]);

julia> reproduction_number(m, [1.0, 1.0, 1.0]; history = [0.0, 0.0])
3-element Vector{Float64}:
 1.5
 0.5
 0.0
```

# References

Wallinga J, Teunis P (2004). Different epidemic curves for severe acute
respiratory syndrome reveal similar impacts of control measures.
*American Journal of Epidemiology* 160(6), 509–516.
"""
struct Case{R <: Recurrence} <: ReproductionMethod
    "The renewal recurrence over the GT."
    recurrence::R
    function Case(
            gt; max_delay = nothing, cutoff = 1.0e-3, kwargs...
        )
        recurrence = _gt_recurrence(gt; max_delay, cutoff, kwargs...)
        return new{typeof(recurrence)}(recurrence)
    end
end

@doc raw"""
The case reproduction number at each time, from `incidence`.

The output has the shape of `incidence`.

# Arguments

  - `method`: a [`Case`](@ref) method.
  - `incidence`: the incidence, a vector over time or a matrix of strata by
    time.

# Keyword Arguments

  - `history`: the incidence before the first time, padded with zeros or
    cut to the GT lags, with one row per stratum for a matrix `incidence`.
    A number is the same count on every one of those days, in every stratum.
    These cases can be infectors but get no R of their own.

# Examples

```jldoctest
julia> using ReproductionNumber

julia> using ReproductionNumber: Case

julia> reproduction_number(
           Case([0.5, 0.5]), [10.0, 10.0, 10.0]; history = fill(10.0, 2)
       )
3-element Vector{Float64}:
 1.0
 0.5
 0.0
```
"""
@inline function reproduction_number(
        method::Case, incidence::AbstractVecOrMat; history
    )
    # A thin inlined method, so Enzyme sees where a caller's arrays come
    # from, such as an untyped global; the work is in the function it calls.
    return _case(method, incidence, history)
end

function _case(method, counts, history)
    incidence = _as_counts(counts)
    _check_counts(incidence)
    history = _history_numbers(
        _full_history(method.recurrence, history, incidence)
    )
    Λ = CR.pressure(method.recurrence, incidence; history = history)
    # Cases with no possible infector add nothing. A broadcast of one scalar
    # function, so a compiled ReverseDiff tape makes the test on each replay.
    infected = _ratio_or_zero.(incidence, Λ)
    dims = ndims(incidence)
    backward = CR.pressure(
        _backward(method.recurrence), reverse(infected; dims = dims);
        # Plain zeros: `zero` of a ReverseDiff tracked array freezes this
        # pressure at the point a compiled tape was recorded.
        history = zeros(size(history))
    )
    return reverse(backward; dims = dims)
end

# The recurrence the backward sum runs on: the same kernel, with the coupling
# transposed, so each case's share goes back to the stratum that infected it.
function _backward(r::Recurrence)
    isempty(r.modifiers) || throw(
        ArgumentError("`Case` reads incidence, so it takes no modifiers")
    )
    (; kernel, same_day) = CR.kernel_parts(r)
    kernel isa AbstractVector{<:Number} || _backward_error(
        "one kernel shared by all strata and constant over time",
        nameof(typeof(kernel))
    )
    # The backward sum runs time in reverse, so the same-day weight may vary
    # over strata but not over time.
    _constant_in_time(same_day) || _backward_error(
        "a same-day weight constant over time", nameof(typeof(same_day))
    )
    # The kernel keeps its same-day weight.
    return Recurrence(r.kernel; coupling = _transposed(r.coupling))
end

_constant_in_time(::Union{Nothing, Number, CR.PerStratum}) = true
_constant_in_time(_) = false

@noinline function _backward_error(need, got)
    throw(ArgumentError("`Case` needs $(need), got a $(got)"))
end

_transposed(c::UniformScaling) = c
_transposed(c::AbstractMatrix) = permutedims(c)
function _transposed(c)
    throw(
        ArgumentError(
            "`Case` needs a constant coupling matrix, got a " *
                "$(nameof(typeof(c)))"
        )
    )
end

# Zero where there is no pressure. The divisor is one there, by arithmetic:
# a select would be folded into the division, which then runs at zero.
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

# A one-line summary of a renewal method: its name, its recurrence and any
# settings. It describes the method; it is not code that rebuilds it.
function Base.show(io::IO, m::Union{Incidence, Instantaneous, Case})
    print(io, nameof(typeof(m)), "(")
    show(io, MIME"text/plain"(), m.recurrence)
    _show_settings(io, m)
    return print(io, ")")
end

_show_settings(io, m) = nothing
function _show_settings(io, m::Instantaneous)
    a, b = params(m.prior)
    print(io, "; window = ", m.window)
    return print(io, ", prior = Gamma(", a, ", ", b, ")")
end
