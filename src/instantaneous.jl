@doc raw"""
The instantaneous reproduction number Rt, with its conjugate Gamma posterior.

The total infectiousness at time ``t`` is

```math
\Lambda_t = \sum_{l=1}^{L} w_l I_{t-l},
```

where ``w`` are the daily generation time (GT) masses on ``L`` lags.
With a `Gamma(a, b)` prior (shape, scale) on Rt, the posterior from the
`window` days ending at ``t`` is

```math
R_t \mid I \sim \mathrm{Gamma}\left(
    a + \sum_{s} I_s,\;
    \left(\frac{1}{b} + \sum_{s} \Lambda_s\right)^{-1}
\right),
\qquad s = \max(1, t - \mathrm{window} + 1), \dots, t.
```

The default `window = 1` uses each day alone; a wider window pools days.
Early times use the days available.
With a window of 1 and few cases a day, the default prior `Gamma(1, 5)`
(mean 5) pulls a low Rt upwards; pass another, such as
`prior = Gamma(1.0, 1.0)`, or widen the window.
ComposableRecurrences computes ``\Lambda``, so
`Instantaneous(gt; window, prior, max_delay, cutoff, kwargs...)` passes other
keywords to its `Recurrence`.
`max_delay` and `cutoff` set the GT discretisation, and a GT law needs the
same methods, as for [`Incidence`](@ref ReproductionNumber.Incidence).
ComposableRecurrences' CensoredDistributions extension does the
discretisation, so load `using CensoredDistributions` first.
`Instantaneous(masses; window, prior)` takes the daily GT masses on lags 1,
2, … directly, with no same-day share.
ComposableRecurrences' `delay_masses` starts at lag 0, so pass the GT law
rather than its output.
`Instantaneous(r; window, prior)` uses a built ComposableRecurrences
`Recurrence` `r` as it is.
The `recurrence`, `window` and `prior` fields hold these choices.
The conjugate reproduction number tutorial in the ComposableRecurrences
docs builds the same posterior and checks its coverage.

# Examples

```jldoctest
julia> using ReproductionNumber, Distributions

julia> using ReproductionNumber: Instantaneous

julia> m = Instantaneous([0.2, 0.5, 0.3]; window = 3);

julia> post = reproduction_number(m, fill(10.0, 6); history = fill(10.0, 3));

julia> round.(mean.(post); digits = 3)
6-element Vector{Float64}:
 1.078
 1.04
 1.026
 1.026
 1.026
 1.026
```

# References

Cori A, Ferguson NM, Fraser C, Cauchemez S (2013). A new framework and
software to estimate time-varying reproduction numbers during epidemics.
*American Journal of Epidemiology* 178(9), 1505–1512.
"""
struct Instantaneous{R <: Recurrence, P <: Gamma} <: ReproductionMethod
    "The renewal recurrence over the GT."
    recurrence::R
    "The window length in days."
    window::Int
    "The Gamma prior on Rt, as shape and scale."
    prior::P
    function Instantaneous(
            gt; window::Integer = 1, prior::Gamma = Gamma(1.0, 5.0),
            max_delay = nothing, cutoff = 1.0e-3, kwargs...
        )
        window >= 1 || throw(ArgumentError("window must be at least 1"))
        recurrence = _gt_recurrence(gt; max_delay, cutoff, kwargs...)
        return new{typeof(recurrence), typeof(prior)}(
            recurrence, Int(window), prior
        )
    end
end

@doc raw"""
The Gamma posterior of Rt at each time, from `incidence`.

The output has the shape of `incidence`.
It does not compile under Reactant, as a Distributions `Gamma` cannot hold
traced numbers; the posterior is in closed form, so there is little to gain.

# Arguments

  - `method`: an [`Instantaneous`](@ref) method.
  - `incidence`: the incidence, a vector over time or a matrix of strata by
    time. It counts cases per unit of the GT's time, so a GT in days takes
    daily counts.

# Keyword Arguments

  - `history`: the incidence before the first time, padded with zeros or
    cut to the GT lags, with one row per stratum for a matrix `incidence`.
    A number is the same count on every one of those days, in every stratum.

# Examples

```jldoctest
julia> using ReproductionNumber, Distributions

julia> using ReproductionNumber: Instantaneous

julia> post = reproduction_number(
           Instantaneous([0.2, 0.5, 0.3]; window = 3), [10.0, 12, 14, 16];
           history = fill(10.0, 3)
       );

julia> round.(mean.(post); digits = 2)
4-element Vector{Float64}:
 1.08
 1.14
 1.21
 1.33
```
"""
@inline function reproduction_number(
        method::Instantaneous, incidence::AbstractVecOrMat; history
    )
    # A thin inlined method, so Enzyme sees where a caller's arrays come
    # from, such as an untyped global; the work is in the function it calls.
    return _instantaneous(method, incidence, history)
end

function _instantaneous(method, counts, history)
    incidence = _as_counts(counts)
    _check_counts(incidence)
    history = _history_numbers(
        _full_history(method.recurrence, history, incidence)
    )
    Λ = CR.pressure(method.recurrence, incidence; history = history)
    a, b = params(method.prior)
    T = size(incidence, ndims(incidence))
    starts = max.(1, (1:T) .- (method.window - 1))
    sum_I = CR.window_sums(incidence, starts, 1:T)
    sum_Λ = CR.window_sums(Λ, starts, 1:T)
    return Gamma.(a .+ sum_I, inv.(inv(b) .+ sum_Λ))
end
