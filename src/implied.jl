@doc raw"""
R worked out from the infections a fitted model returns.

A renewal model with several places, or with depletion, has R as a
parameter, but the R its infections carry differs from it.
`Implied` works R out from those infections and the model's own
`Recurrence`, never by rebuilding it from the parameters.

For a place ``p`` with infections ``I_p`` and its own infection pressure

```math
\Lambda_p(t) = \sum_{l=1}^{L} w_l I_p(t - l),
```

the R over a window ``W`` ending at ``t`` is

```math
R_p(t) = \frac{\sum_{s \in W} I_p(s)}{\sum_{s \in W} \Lambda_p(s)},
```

the pressure-weighted mean of the daily ``I_p(s) / \Lambda_p(s)``.
This is the effective R: it includes the depletion of the pool.
Places combined with `groups` sum both the infections and the pressure,

```math
R_G(t) = \frac{\sum_{p \in G} \sum_{s \in W} I_p(s)}
    {\sum_{p \in G} \sum_{s \in W} \Lambda_p(s)},
```

which is the R that a renewal fitted to the group's summed infections
gives.
A window with no pressure gives `NaN`, so a plot leaves a gap.

`Implied(r; window)` takes the model's `Recurrence` `r`, so the
generation time is the model's own.
A generation-time law or daily masses also work, as for
[`Instantaneous`](@ref ReproductionNumber.Instantaneous), with the same
`max_delay` and `cutoff`.
`Instantaneous` is for observed counts and adds the uncertainty of a count;
`Implied` is for infections a model has already drawn, so it adds none.
Use it draw by draw on posterior draws, so places stay correlated.
The `recurrence` and `window` fields hold these choices.

When places mix, through the coupling of `r` or a modifier that moves
infections between places such as a `Redistribute`, the infections in a
place are partly caused elsewhere, so the R of each place on its own is not
given yet; combine places with `groups`, which take the R of the summed
infections whatever the mixing.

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
struct Implied{R <: Recurrence} <: ReproductionMethod
    "The renewal recurrence of the model."
    recurrence::R
    "The window length in days."
    window::Int
    function Implied(
            gt; window::Integer = 1, max_delay = nothing, cutoff = 1.0e-3,
            kwargs...
        )
        window >= 1 || throw(ArgumentError("window must be at least 1"))
        recurrence = _gt_recurrence(gt; max_delay, cutoff, kwargs...)
        return new{typeof(recurrence)}(recurrence, Int(window))
    end
end

@doc raw"""
R at each time from the `infections` a model returns.

The output has the shape of `infections`, or one row per group with
`groups`.

# Arguments

  - `method`: an [`Implied`](@ref) method.
  - `infections`: the infections, a vector over time or a matrix of places
    by time.

# Keyword Arguments

  - `history`: the infections before the first time, padded with zeros or
    cut to the generation-time lags, with one row per place for a matrix.
  - `groups`: a label for each place; places with the same label are
    combined, and the rows follow the order in which the labels first
    appear.
"""
function reproduction_number(
        method::Implied, infections::AbstractVecOrMat; history,
        groups = nothing
    )
    r = method.recurrence
    groups === nothing && _check_unmixed(r)
    Λ = CR.pressure(_own_pressure(r), infections; history = history)
    I, Λ = _grouped(infections, groups), _grouped(Λ, groups)
    T = size(I, ndims(I))
    starts = max.(1, (1:T) .- (method.window - 1))
    sum_I = CR.window_sums(I, starts, 1:T)
    sum_Λ = CR.window_sums(Λ, starts, 1:T)
    return _ratio_or_nan.(sum_I, sum_Λ)
end

# The recurrence without its coupling and modifiers, so each place's
# pressure comes from its own infections.
_own_pressure(r::Recurrence) = Recurrence(r.kernel)

# The R of each place on its own needs the infections that place causes.
# A coupling, or a modifier that moves infections between places such as a
# `Redistribute`, makes those differ from the infections that happen there,
# so only depletion is taken as it is.
function _check_unmixed(r::Recurrence)
    r.coupling isa UniformScaling &&
        all(m -> m isa CR.Depletion, values(r.modifiers)) && return nothing
    throw(
        ArgumentError(
            "places mix, through the coupling or a modifier other than " *
                "depletion, so the R of each place on its own needs the " *
                "mixing undone, which is not available yet; pass `groups` " *
                "to combine places"
        )
    )
end

_grouped(x, ::Nothing) = x
function _grouped(x::AbstractMatrix, groups::AbstractVector)
    length(groups) == size(x, 1) || throw(
        ArgumentError(
            "`groups` needs one label per place, got $(length(groups)) " *
                "for $(size(x, 1)) places"
        )
    )
    return _membership(groups) * x
end
function _grouped(::AbstractVector, ::AbstractVector)
    throw(ArgumentError("`groups` needs a matrix of places by time"))
end

# A groups × places matrix of ones and zeros. The labels carry no
# derivative, so it is a constant.
function _membership(groups)
    labels = unique(groups)
    return [Float64(g == p) for g in labels, p in groups]
end

# `NaN` without pressure, with the division kept finite for the derivative.
function _ratio_or_nan(num, den)
    none = iszero(den)
    ratio = num / ifelse(none, one(den), den)
    return ifelse(none, oftype(ratio, NaN), ratio)
end
