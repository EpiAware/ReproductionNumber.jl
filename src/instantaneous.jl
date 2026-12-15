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
ComposableRecurrences computes ``\Lambda``, so
`Instantaneous(gt; window, prior, kwargs...)` takes the keywords of its
`Recurrence`, such as `lags`.
A continuous `gt` is discretised by ComposableRecurrences' CensoredDistributions
extension, so load `using CensoredDistributions` first.
`Instantaneous(masses; window, prior)` takes the daily GT masses directly.
The `recurrence`, `window` and `prior` fields hold these choices.

# Examples

```jldoctest
julia> using ReproductionNumber, Distributions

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
            gt; window::Integer = 1, prior::Gamma = Gamma(1.0, 5.0), kwargs...
        )
        window >= 1 || throw(ArgumentError("window must be at least 1"))
        recurrence = Recurrence(gt; kwargs...)
        return new{typeof(recurrence), typeof(prior)}(
            recurrence, Int(window), prior
        )
    end
end

@doc raw"""
The Gamma posterior of Rt at each time, from `incidence`.

The output has the shape of `incidence`.

# Arguments

  - `method`: a [`Instantaneous`](@ref) method.
  - `incidence`: the incidence, a vector over time or a matrix of strata by
    time.

# Keyword Arguments

  - `history`: the incidence before the first time, at least as long as the
    GT lags, with one row per stratum for a matrix `incidence`.
"""
function reproduction_number(
        method::Instantaneous, incidence::AbstractVecOrMat; history
    )
    Λ = CR.pressure(method.recurrence, incidence; history = history)
    a, b = params(method.prior)
    sum_I = _sliding_sums(incidence, method.window)
    sum_Λ = _sliding_sums(Λ, method.window)
    return Gamma.(a .+ sum_I, inv.(inv(b) .+ sum_Λ))
end

# Sums over the `window` times ending at each time, as differences of
# cumulative sums; early times sum the times available. This is
# ComposableRecurrences' `window_sums`, written out because that needs Enzyme
# runtime activity in forward mode when its input is constant, as observed
# incidence is.
function _sliding_sums(x::AbstractVector, window::Int)
    T = length(x)
    c = cumsum(vcat(zero(eltype(x)), x))
    return c[(1:T) .+ 1] .- c[max.((1:T) .- window, 0) .+ 1]
end

function _sliding_sums(x::AbstractMatrix, window::Int)
    return mapreduce(
        i -> permutedims(_sliding_sums(x[i, :], window)), vcat, axes(x, 1)
    )
end
