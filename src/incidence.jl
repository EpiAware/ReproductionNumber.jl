@doc raw"""
The renewal forward map from Rt to expected incidence.

Incidence at time ``t`` is

```math
I_t = R_t \sum_{l=1}^{L} w_l I_{t-l},
```

where ``w`` are the daily generation time (GT) masses on ``L`` lags.
ComposableRecurrences runs the recurrence, so
`Incidence(gt; max_delay, cutoff, kwargs...)` passes other keywords to its
`Recurrence`, such as `coupling` to mix strata.
A continuous `gt` is discretised on daily lags up to `max_delay`.
Without `max_delay`, a truncated GT runs to its upper bound, and any other
GT to its `1 - cutoff` quantile, with `cutoff = 1e-3` by default.
A given `max_delay` that leaves out more than `cutoff` of the GT mass raises
an error.
ComposableRecurrences' CensoredDistributions extension does the
discretisation, so load `using CensoredDistributions` first.
`Incidence(masses)` takes the daily GT masses directly.

This is the forward map only.
Estimating Rt from observed incidence happens elsewhere, and its output is
passed in here.

# Examples

```jldoctest
julia> using ReproductionNumber

julia> using ReproductionNumber: Incidence

julia> m = Incidence([0.2, 0.5, 0.3]);

julia> reproduction_number(m, fill(1.0, 4); history = fill(10.0, 3))
4-element Vector{Float64}:
 10.0
 10.0
 10.0
 10.0
```
"""
struct Incidence{R <: Recurrence} <: ReproductionMethod
    "The renewal recurrence over the GT."
    recurrence::R
    function Incidence(
            gt; max_delay::Union{Nothing, Integer} = nothing,
            cutoff::Real = 1.0e-3, kwargs...
        )
        recurrence = _gt_recurrence(gt; max_delay, cutoff, kwargs...)
        return new{typeof(recurrence)}(recurrence)
    end
end

@doc raw"""
Expected incidence from `Rt` through the renewal recurrence of `method`.

The output has the shape of `Rt`.

# Arguments

  - `method`: an [`Incidence`](@ref) method.
  - `Rt`: the reproduction number, a vector over time or a matrix of strata
    by time.

# Keyword Arguments

  - `history`: the seeding incidence, at least as long as the GT lags, with
    one row per stratum for a matrix `Rt`.
"""
function reproduction_number(method::Incidence, Rt::AbstractVecOrMat; history)
    return method.recurrence(Rt; history = history)
end
