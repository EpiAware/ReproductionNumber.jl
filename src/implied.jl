@doc raw"""
R worked out from the infections a fitted model returns.

A renewal model with several strata, or with depletion, has R as a
parameter, but the R its infections carry can differ from it.
`Implied` works R out from those infections and the model's own
`Recurrence`, never by rebuilding it from the parameters:

```math
R_j(t) = \frac{\sum_{s \in W} C_j(s)}{\sum_{s \in W} p_j(s)},
```

where ``C_j`` are the infections stratum ``j`` causes, ``p_j`` its
pressure and ``W`` the `window` days ending at ``t``; see
[`transmission`](@ref).
It is the effective R: depletion stays in.
Strata combined with `groups` sum both before dividing, which gives the R
that a renewal fitted to the group's summed infections gives.
A window with no pressure gives `NaN`.

`Implied(r; window, by)` takes the model's `Recurrence` `r`; a
generation-time law or daily masses also work, as for
[`Instantaneous`](@ref ReproductionNumber.Instantaneous), with the same
`max_delay` and `cutoff`.
`by = ByCause()`, the default, gives the infections each stratum causes,
and `by = ByPlace()` the infections in each stratum over the pressure
reaching it; with a raw contact matrix they differ when combined, as
[`transmission`](@ref) explains.
R combined over strata is an average over who is infectious now, not the
dominant eigenvalue of the next-generation matrix, which
[`NextGeneration`](@ref ReproductionNumber.NextGeneration) gives.
`Instantaneous` is for observed counts and adds the uncertainty of a count;
`Implied` is for infections a model has already drawn, so it adds none.
On posterior draws, work R out draw by draw, so strata stay correlated.
The `recurrence`, `window` and `by` fields hold these choices.

# Examples

```jldoctest
julia> using ReproductionNumber

julia> using ReproductionNumber: Implied, Incidence

julia> w = [0.2, 0.5, 0.3];

julia> I = reproduction_number(Incidence(w), fill(1.5, 10); history = ones(3));

julia> R = reproduction_number(Implied(w; window = 7), I; history = ones(3));

julia> round.(R[[1, 10]]; digits = 3)
2-element Vector{Float64}:
 1.5
 1.5
```
"""
struct Implied{R <: Recurrence, B <: Attribution} <: ReproductionMethod
    "The renewal recurrence of the model."
    recurrence::R
    "The window length in days."
    window::Int
    "How infections are attributed to strata, an [`Attribution`](@ref)."
    by::B
    # Inlined for Enzyme's default mode: it builds a recurrence.
    @inline function Implied(
            gt; window::Integer = 1, by::Attribution = ByCause(),
            max_delay = nothing, cutoff = 1.0e-3, kwargs...
        )
        window >= 1 || throw(ArgumentError("window must be at least 1"))
        recurrence = _gt_recurrence(gt; max_delay, cutoff, kwargs...)
        return new{typeof(recurrence), typeof(by)}(
            recurrence, Int(window), by
        )
    end
end

@doc raw"""
R at each time from the `infections` a model returns.

The output has the shape of `infections`, or one row per group with
`groups`.
It is [`transmission`](@ref), then [`combine`](@ref), then the ratio.

# Arguments

  - `method`: an [`Implied`](@ref) method.
  - `infections`: the infections, a vector over time or a matrix of strata
    by time.

# Keyword Arguments

  - `history`: the infections before the first time, padded with zeros or
    cut to the generation-time lags, with one row per stratum for a matrix.
  - `groups`: strata to combine, as for [`combine`](@ref).
  - `min_pressure`: the pressure at or below which R is `NaN`; `0` by
    default.
  - `add`: the infections added from outside, as passed to the model, or
    `nothing`; they are taken off the infections, as no stratum caused them.
"""
@inline function reproduction_number(
        method::Implied, infections::AbstractVecOrMat; history,
        groups = nothing, min_pressure::Real = 0, add = nothing
    )
    # Inlined for Enzyme's default mode: it passes on a recurrence.
    t = transmission(
        method.recurrence, infections; history = history, by = method.by,
        add = add
    )
    combined = combine(t; groups = groups, window = method.window)
    return reproduction_number(combined; min_pressure = min_pressure)
end
