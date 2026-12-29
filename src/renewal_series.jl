@doc raw"""
The law of an infection series that varies at random around what the
renewal equation expects from the days before.

`RenewalSeries(generation, R; history, noise)` is a distribution over the
days of `R`, a vector for one place or a matrix with one row per place and
one column per day.
Each day's infections ``I_t`` are drawn as

```math
I_t \sim \mathrm{noise}(\mu_t), \qquad
\mu_t = R_t \left(w_0 I_t + \sum_{l=1}^{L} w_l I_{t-l}\right),
```

where ``w`` are the daily generation time (GT) masses, ``w_0`` the share on
the day of infection, and ``I_{t-l}`` before the first day come from
`history`.
The same-day term, ComposableRecurrences' `same_day`, is solved for, as its
`Recurrence` solves it, so ``\mu_t = R_t q_t / (1 - R_t w_0)``, with ``q_t``
the sum over the earlier days.
With a `coupling` that mixes places, ``q_t`` is mixed by it, and the
same-day term is solved as a linear system for each day.

`logpdf` scores a whole series at once: the expected values come from one
ComposableRecurrences `pressure` call on the series itself, through the law's
`recurrence` over the earlier days.
`rand` draws a day at a time.
`d(z)` gives the series whose standard normal scores are `z`, one per day
and place in the shape of `R`, as a model draws them with
`z ~ product_distribution(Fill(Normal(), n))`.
It needs a continuous noise, and takes a same-day share only without a
`coupling`.
It is the form to try when a fit of the infections mixes badly, or for tools
that want independent inputs; each step costs more, so it is not faster.

# Arguments

  - `generation`: the GT, as [`Incidence`](@ref) takes it: a distribution,
    the daily masses on lags 1, 2, …, or a built ComposableRecurrences
    `Recurrence` without modifiers.
  - `R`: the reproduction number, a vector over days or a matrix of places
    by days.

# Keyword Arguments

  - `history`: the infections before the first day, which are known and not
    drawn: at least the GT's number of lags, with one row per place, or one
    number for the same count on each of those days.
  - `noise`: any callable from the expected number ``\mu`` to a
    distribution, such as [`InfectionNoise`](@ref), EpiSewer's, or
    `μ -> Poisson(μ)`.
    A struct with a call method suits Enzyme better than a closure.
    A `NegativeBinomial` suits observed counts.
  - `max_delay` and `cutoff`: how a GT distribution is discretised, as for
    [`Incidence`](@ref).
  - `coupling`: how places mix, a matrix, as ComposableRecurrences'
    `Recurrence` takes it.
  - `same_day`: the share on the day of infection, for GT masses given on
    lags 1, 2, …; a GT distribution brings its own.
  - `add`: expected infections from outside, such as imports, added to each
    day's expected value before the noise, as ComposableRecurrences' `add`
    joins before its modifiers: one number, one per day, or places by days.
    With a same-day share they are solved with the rest, so
    ``\mu_t = (R_t q_t + a_t) / (1 - R_t w_0)``.

A day where ``R_t w_0 \ge 1``, or a mixed system that cannot be solved, has
no finite expected value, and `logpdf` is `-Inf` there.
A series with `missing` days is an error, as each day feeds every later
expectation.
For a forecast, pass the future `R` and the last fitted days as `history`.
Under Enzyme's reverse mode, `R` and `history` both read from untyped
globals, with the GT differentiated, raise Enzyme's runtime activity error;
pass either as an argument, or turn on runtime activity.

# Examples

```jldoctest
julia> using ReproductionNumber, Distributions

julia> using ReproductionNumber: RenewalSeries

julia> d = RenewalSeries([0.5, 0.5], [1.0, 1.0]; history = [10.0, 10.0],
           noise = Poisson);

julia> logpdf(d, [10, 10]) ≈ 2 * logpdf(Poisson(10.0), 10)
true
```
"""
struct RenewalSeries{N, S <: ValueSupport, Rc, W, Rt, H, A, F} <:
    Distribution{ArrayLikeVariate{N}, S}
    "The renewal recurrence over the earlier days, lags 1 on."
    recurrence::Rc
    "The GT share on the day of infection, or `nothing`."
    same_day::W
    "The reproduction number, places by days."
    R::Rt
    "The known infections before the first day."
    history::H
    "The expected infections added on each day, or `nothing`."
    add::A
    "The law of a day's infections given their expected value."
    noise::F
    function RenewalSeries(
            recurrence::Rc, same_day::W, R::Rt, history::H, add::A, noise::F
        ) where {Rc, W, Rt <: AbstractVecOrMat, H, A, F}
        S = _noise_support(noise, R)
        N = ndims(R)
        return new{N, S, Rc, W, Rt, H, A, F}(
            recurrence, same_day, R, history, add, noise
        )
    end
end

@inline function RenewalSeries(
        generation, R::AbstractVecOrMat; history, noise,
        max_delay = nothing, cutoff = 1.0e-3, coupling = nothing,
        same_day = nothing, add = nothing
    )
    # A thin inlined method, so Enzyme sees where a caller's arrays come
    # from, such as an untyped global; the work is in the function it calls.
    # Its keywords are named, as a splatted rest gives Enzyme wrong
    # gradients when an untyped global is among them.
    return _renewal_series(
        generation, R, history, noise, max_delay, cutoff, coupling, same_day,
        add
    )
end

function _renewal_series(
        generation, R, history, noise, max_delay, cutoff, coupling, same_day,
        add
    )
    kw = _recurrence_keywords(coupling, same_day)
    r = _gt_recurrence(generation; max_delay, cutoff, kw...)
    return _renewal_series(r, R, history, noise, add)
end

_recurrence_keywords(::Nothing, ::Nothing) = (;)
_recurrence_keywords(coupling, ::Nothing) = (; coupling)
_recurrence_keywords(::Nothing, same_day) = (; same_day)
_recurrence_keywords(coupling, same_day) = (; coupling, same_day)

function _renewal_series(r, R, history, noise, add)
    throw(
        ArgumentError(
            "RenewalSeries takes a renewal `Recurrence`; got a $(typeof(r))"
        )
    )
end
function _renewal_series(r::Recurrence, R, history, noise, add)
    isempty(r.modifiers) || throw(
        ArgumentError(
            "RenewalSeries takes a renewal without modifiers, such as " *
                "susceptible depletion"
        )
    )
    # Copies of one concrete number type, as Enzyme's default mode refuses a
    # law that holds a caller's constant arrays beside the parameters being
    # differentiated, and gives wrong gradients for a copy of mixed types.
    R = _own_numbers(R, "R")
    h = _own_numbers(_full_history(r, history, R), "history")
    _check_series_history(h, CR.nlags(r), R)
    _day_overdispersion(noise, R)  # an overdispersion by day fits R
    parts = CR.kernel_parts(r)
    earlier = Recurrence(parts.kernel; coupling = r.coupling)
    return RenewalSeries(
        earlier, parts.same_day, R, h, _by_day(add, R, "add"), noise
    )
end

# A value given once, over days or as places by days, as an array the shape
# of `R`, or kept as one number.
_by_day(::Nothing, R, name) = nothing
_by_day(x::Real, R, name) = x
function _by_day(x::AbstractVector, R::AbstractVector, name)
    _check_days(x, R, name)
    return _own_numbers(x, name)
end
function _by_day(x::AbstractVector, R::AbstractMatrix, name)
    _check_days(x, R, name)
    return repeat(permutedims(_as_numbers(x, name)), size(R, 1))
end
function _by_day(x::AbstractMatrix, R::AbstractMatrix, name)
    size(x) == size(R) || throw(
        DimensionMismatch(
            "$(name) has size $(size(x)); it is one number, one per day, or " *
                "places by days as R, $(size(R))"
        )
    )
    return _own_numbers(x, name)
end
function _by_day(x, R, name)
    throw(
        ArgumentError(
            "$(name) is one number, one per day, or places by days as R; " *
                "got a $(typeof(x))"
        )
    )
end
function _check_days(x, R, name)
    length(x) == size(R, ndims(R)) || throw(
        DimensionMismatch(
            "$(name) has $(length(x)) days and R has $(size(R, ndims(R)))"
        )
    )
    return nothing
end

function _check_series_history(h, L, R)
    n = size(h, ndims(h))
    n >= L || throw(
        ArgumentError(
            "history needs the last $(L) days, one per lag of the GT; got " *
                "$(n). It is the infections already known, not drawn again"
        )
    )
    ndims(R) == 1 || size(h, 1) == size(R, 1) || throw(
        DimensionMismatch(
            "history has $(size(h, 1)) places and R has $(size(R, 1))"
        )
    )
    return nothing
end

_value_support(::Distribution{F, S}) where {F, S} = S

Base.size(d::RenewalSeries) = size(d.R)
Base.length(d::RenewalSeries) = length(d.R)
Base.eltype(::Type{<:RenewalSeries{N, Discrete}}) where {N} = Int
Base.eltype(d::RenewalSeries{N, Continuous}) where {N} = float(eltype(d.R))

# The expected infections on each day, given the series up to that day.
function _series_means(d::RenewalSeries, x, R = d.R, a = d.add)
    q = CR.pressure(d.recurrence, x; history = d.history)
    v = _added(R .* q, a)
    return _solve_same_day(d.same_day, d.recurrence.coupling, R, v)
end

# The renewal's step with the added infections, before the same-day share.
_added(v, ::Nothing) = v
_added(v, a) = v .+ a

# Day `t` of a value given by day, along dimension `n`.
_day(::Nothing, n, t) = nothing
_day(x::Real, n, t) = x
_day(x::AbstractArray, n, t) = selectdim(x, n, t:t)

_solve_same_day(::Nothing, C, R, v) = v
function _solve_same_day(w::Number, C::UniformScaling, R, v)
    return v ./ (1 .- (C.λ * w) .* R)
end
function _solve_same_day(w::Number, C::AbstractMatrix, R, v)
    return _solve_same_day(fill(w, size(C, 1)), C, R, v)
end
function _solve_same_day(w::AbstractVector, C::AbstractMatrix, R, v)
    # (I - diag(R_t) C diag(w)) μ_t = v_t on each day.
    cols = map(axes(R, 2)) do t
        A = I - Diagonal(view(R, :, t)) * C * Diagonal(w)
        A \ v[:, t]
    end
    return reduce(hcat, cols)
end
function _solve_same_day(w, C, R, v)
    throw(
        ArgumentError(
            "RenewalSeries takes a same-day share as one number, with no " *
                "coupling or a matrix coupling; got $(typeof(w)) with " *
                "$(typeof(C))"
        )
    )
end

function Distributions._logpdf(d::RenewalSeries{1}, x::AbstractVector{<:Real})
    return _series_logpdf(d, x)
end
function Distributions._logpdf(d::RenewalSeries{2}, x::AbstractMatrix{<:Real})
    return _series_logpdf(d, x)
end

function _series_logpdf(d, series)
    x = _as_numbers(series, "the series")
    μ = _series_means(d, x)
    for m in μ
        _admissible(d.noise, m) || return oftype(float(m), -Inf)
    end
    ξ = _day_overdispersion(d.noise, d.R)
    return sum(logpdf.(_law_at.(Ref(d.noise), μ, ξ), x))
end

# An array that may hold `missing` is scored when it holds none, as numbers.
function Distributions.logpdf(d::RenewalSeries, x::AbstractArray{>:Missing})
    any(ismissing, x) && throw(
        ArgumentError(
            "the series has missing days, and each day feeds every later " *
                "expectation; give infections as parameters, and put missing " *
                "observations in the observation model"
        )
    )
    return logpdf(d, _as_numbers(x, "the series"))
end

function Base.rand(rng::AbstractRNG, d::RenewalSeries)
    x = zeros(eltype(d), size(d))
    n = ndims(x)
    ξs = _day_overdispersion(d.noise, d.R)
    for t in axes(d.R, n)
        # Day t's expectation reads only the days before it, and the
        # same-day term is solved for that day alone.
        past = selectdim(x, n, 1:t)
        q = CR.pressure(d.recurrence, past; history = d.history)
        Rt = selectdim(d.R, n, t:t)
        v = _added(Rt .* selectdim(q, n, t:t), _day(d.add, n, t))
        μ = _solve_same_day(d.same_day, d.recurrence.coupling, Rt, v)
        ξ = _day(ξs, n, t)
        selectdim(x, n, t) .= rand.(rng, vec(_law_at.(Ref(d.noise), μ, ξ)))
    end
    return x
end

# == Drawn from standard normal scores ==

function (d::RenewalSeries{N, Continuous})(
        scores::AbstractArray{<:Any, N}
    ) where {N}
    z = _as_numbers(scores, "z")
    size(z) == size(d.R) || throw(
        DimensionMismatch(
            "z needs one score per day and place, the size of R, " *
                "$(size(d.R)); got $(size(z))"
        )
    )
    return _score_recurrence(d, z)(d.R; history = d.history, add = d.add)
end
function (d::RenewalSeries{N, Discrete})(z) where {N}
    throw(
        ArgumentError(
            "a series drawn from standard normal scores needs a continuous " *
                "noise; this one is discrete"
        )
    )
end

# The renewal over the earlier days with the noise as its modifier: each
# day's expected value, its same-day share solved as the density solves it,
# goes to the noise's value at that day's score, which the days after read.
function _score_recurrence(d, z)
    C = d.recurrence.coupling
    θ = _same_day_params(d.same_day, C, d.R, _score_params(d.noise, z, d.R))
    noise = CR.Transform(_score_map(d.noise, d.same_day), θ)
    kernel = CR.kernel_parts(d.recurrence).kernel
    return Recurrence(kernel; coupling = C, modifiers = (noise,))
end

_same_day_params(::Nothing, C, R, θ) = θ
function _same_day_params(w::Number, ::UniformScaling, R, θ)
    return (; θ..., R = _over_days(R), w = w)
end
function _same_day_params(w, C, R, θ)
    throw(
        ArgumentError(
            "a series drawn from standard normal scores takes a same-day " *
                "share as one number, without a coupling; this one has a " *
                "same-day share of type $(typeof(w)) with a " *
                "$(typeof(C)) coupling. Give the GT as masses on lags 1, " *
                "2, … to leave the same-day share out"
        )
    )
end

_over_days(z::AbstractVector) = CR.TimeVarying(z)
_over_days(z::AbstractMatrix) = CR.TimeVarying(CR.PerStratum(z))

# The expected value from the renewal's step `v`, with the same-day share
# solved, μ = v / (1 - R w), or `v` itself without one.
_expected(v, θ, ::Val{false}) = v
_expected(v, θ, ::Val{true}) = v / (1 - θ.R * θ.w)

# InfectionNoise's parameters are read as the modifier's, so a gradient
# reaches them through ComposableRecurrences' rule. Each of its laws is μ
# times the law with mean 1 and the same coefficient of variation, which
# stays smooth as μ goes to 0.
struct InfectionScore{F, S} end
function (::InfectionScore{F, S})(v, θ) where {F, S}
    μ = _expected(v, θ, Val(S))
    cv = _capped_cv(θ.ξ, θ.u, θ.k, μ)
    return μ * _from_score(_noise_law(F, one(cv), cv), θ.z)
end
function _score_map(::InfectionNoise{F}, same_day) where {F}
    return InfectionScore{F, same_day !== nothing}()
end
function _score_params(n::InfectionNoise, z, R)
    ξ = _day_overdispersion(n, R)
    return (;
        z = _over_days(z), ξ = ξ isa Real ? ξ : _over_days(ξ), u = n.cv_cap,
        k = n.cv_sharpness,
    )
end

# Any other noise is held by the map, and its law's quantile is used.
struct LawScore{S, F}
    noise::F
end
function (m::LawScore{S})(v, θ) where {S}
    return _from_score(m.noise(_expected(v, θ, Val(S))), θ.z)
end
function _score_map(noise, same_day)
    return LawScore{same_day !== nothing, typeof(noise)}(noise)
end
_score_params(noise, z, R) = (; z = _over_days(z))
