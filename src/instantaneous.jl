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

# Arguments

  - `method`: an [`Instantaneous`](@ref) method.
  - `incidence`: the incidence, a vector over time or a matrix of strata by
    time.

# Keyword Arguments

  - `history`: the incidence before the first time, padded with zeros or
    cut to the GT lags, with one row per stratum for a matrix `incidence`.
  - `groups`: strata to combine, as for [`combine`](@ref); the posterior of
    a group pools its strata's counts and pressure.
    The counts are set against the pressure reaching each stratum, so with a
    raw contact matrix a group's Rt is the multiplier on the matrix; see
    [`transmission`](@ref).
  - `add`: imported cases, taken off the counts but kept in the pressure, or
    `nothing`.
"""
function reproduction_number(
        method::Instantaneous, incidence::AbstractVecOrMat; history,
        groups = nothing, add = nothing
    )
    # The pieces of `transmission(...; by = ByPlace())` and `combine`, on
    # plain arrays: a struct holding the counts beside the pressure would mix
    # an array that is not differentiated with one that is.
    _check_add(method.recurrence, add)
    Λ = CR.pressure(method.recurrence, incidence; history = history)
    sum_I = _combined(_without(incidence, add), groups, method.window)
    sum_Λ = _combined(Λ, groups, method.window)
    a, b = params(method.prior)
    return Gamma.(a .+ sum_I, inv.(inv(b) .+ sum_Λ))
end
