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
Cases near the end have few later cases to count, so their R is biased
down.

`Case(gt; max_delay, cutoff, kwargs...)` passes other keywords to its
`Recurrence`.
A continuous `gt` is discretised on daily lags up to `max_delay`.
Without `max_delay`, a truncated GT runs to its upper bound, and any other
GT to its `1 - cutoff` quantile, with `cutoff = 1e-3` by default.
A given `max_delay` that leaves out more than `cutoff` of the GT mass raises
an error.
A continuous `gt` needs `using CensoredDistributions` first.
`Case(masses)` takes the daily GT masses on lags 1, 2, … directly.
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
            gt; max_delay::Union{Nothing, Integer} = nothing,
            cutoff::Real = 1.0e-3, kwargs...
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

  - `history`: the incidence before the first time, at least as long as the
    GT lags, with one row per stratum for a matrix `incidence`. These cases
    can be infectors but get no R of their own.
"""
function reproduction_number(
        method::Case, incidence::AbstractVecOrMat; history
    )
    Λ = CR.pressure(method.recurrence, incidence; history = history)
    # Cases with no possible infector add nothing. The mask is held out of
    # differentiation, so no zero is divided by zero.
    none = _no_pressure(Λ)
    infected = incidence .* (1 .- none) ./ (Λ .+ none)
    dims = ndims(incidence)
    backward = CR.pressure(
        method.recurrence, reverse(infected; dims = dims);
        history = zero(history)
    )
    return reverse(backward; dims = dims)
end

const _no_pressure = nondifferentiable(Λ -> float.(iszero.(Λ)))
