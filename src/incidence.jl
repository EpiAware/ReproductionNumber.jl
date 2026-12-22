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
A `gt` distribution is discretised on daily lags up to `max_delay`, the
largest delay the kernel includes.
Without `max_delay`, a GT with a finite upper bound, such as a truncated one,
runs to that bound, and any other GT to its `1 - cutoff` quantile, with
`cutoff = 1e-3` by default.
`max_delay` is a cap: a larger value changes nothing, and a smaller one that
leaves out more than `cutoff` of the GT mass raises an error.
`cutoff` bounds the GT mass past `max_delay`; the renewal kernel also drops
lag 0, so it keeps the GT mass from lag 1 to `max_delay`.
`history` needs at least as many days as the longest kernel: a shorter one is
padded with zeros.
A default length that follows the GT parameters is fixed when a compiled
ReverseDiff tape is recorded.
Inside a fit, leave `max_delay` unset, or set it generously, since a
parameter value that moves mass past it raises an error.
ComposableRecurrences' CensoredDistributions extension does the
discretisation, so load `using CensoredDistributions` first.
A GT law needs `cdf`, `maximum` and a ComposableRecurrences `delay_masses`
method, and under AD a law that is not a Distributions type also needs an
`EpiAwareADTools.primal_distribution` method; see [Laws](@ref laws).
`Incidence(masses)` takes the daily GT masses directly.
`Incidence(r)` uses a built ComposableRecurrences `Recurrence` `r` as it is,
such as a model's own renewal with its coupling and modifiers.

This is the forward map.
[`Instantaneous`](@ref ReproductionNumber.Instantaneous) and
[`Case`](@ref ReproductionNumber.Case) estimate Rt from incidence.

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
            gt; max_delay = nothing, cutoff = 1.0e-3, kwargs...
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
