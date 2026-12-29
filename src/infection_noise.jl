@doc raw"""
The noise of a day's infections around their expected number, as Adrian
Lison's EpiSewer writes it.

`InfectionNoise(; dist, overdispersion, cv_cap, cv_sharpness)` is a callable
from the expected number ``\mu`` to the law of the day's infections, for the
`noise` of a [`RenewalSeries`](@ref).
The law has mean ``\mu`` and standard deviation ``\sigma``, from a
coefficient of variation that falls as ``\mu`` grows, as a negative binomial's
does:

```math
c = \sqrt{1 / \mu + \xi^2}, \qquad
c' = u - \frac{1}{k} \log\left(1 + e^{k (u - c)}\right), \qquad
\sigma = c' \mu,
```

with ``\xi`` the `overdispersion`, so the variance is
``\mu (1 + \mu \xi^2)`` before the cap, and ``\xi = 0`` leaves the Poisson
variance.
Inside a [`RenewalSeries`](@ref) the overdispersion may differ by day: one
per day, or places by days as `R`.
Such a noise has no law at ``\mu`` alone, as it needs the day.
The cap ``u``, `cv_cap`, keeps a small ``\mu`` from giving very wide draws,
and ``k``, `cv_sharpness`, sets how sharply it bends.
Where ``c' \le 0``, as for ``\xi = 0`` and ``\mu`` in the millions, the
uncapped ``c`` is used; `cv_cap = Inf` turns the cap off.
[`infection_sd`](@ref) gives ``\sigma`` on its own.

`dist` is the family matched to that mean and standard deviation:

  - `Normal`, the default, as EpiSewer uses it, truncated below at 0, with
    its own density, as a Distributions `Truncated` is slower to
    differentiate when many are scored.
    ``\mu`` is the mean before the truncation, so the mean of a day is a
    little above it: up to 2.8% at the cap, where ``\mu / \sigma = 2``.
  - `LogNormal` and `Gamma`, which are positive and have mean ``\mu``.

An expected number that is zero, negative or not finite gives no law, and a
[`RenewalSeries`](@ref) scores it `-Inf`.

A noise written by hand with `truncated(d, 0, Inf)` has NaN gradients, as
Distributions differentiates its cdf at `Inf`; write `truncated(d; lower = 0)`
or EpiAwareADTools' `truncated_ad_safe` instead.

# Examples

```jldoctest
julia> using ReproductionNumber, Distributions

julia> using ReproductionNumber: InfectionNoise, infection_sd

julia> noise = InfectionNoise(; overdispersion = 0.1, cv_cap = Inf);

julia> infection_sd(noise, 100.0) ≈ sqrt(100 * (1 + 100 * 0.1^2))
true

julia> mean(InfectionNoise(; dist = Gamma)(100.0)) ≈ 100
true
```
"""
struct InfectionNoise{F, X, U, K}
    "The overdispersion ``\\xi``."
    overdispersion::X
    "The cap ``u`` on the coefficient of variation."
    cv_cap::U
    "How sharply the cap bends, ``k``."
    cv_sharpness::K
    function InfectionNoise{F}(
            overdispersion::X, cv_cap::U, cv_sharpness::K
        ) where {F, X, U, K}
        _check_noise(F, overdispersion, cv_cap, cv_sharpness)
        return new{F, X, U, K}(overdispersion, cv_cap, cv_sharpness)
    end
end

@inline function InfectionNoise(;
        dist::Type = Normal, overdispersion = 0.1, cv_cap = 0.5,
        cv_sharpness = 10.0
    )
    return InfectionNoise{dist}(_owned(overdispersion), cv_cap, cv_sharpness)
end

# A copy of a caller's array, as Enzyme's default mode refuses a constant
# array, such as an untyped global, held beside parameters it differentiates.
_owned(x) = x
_owned(x::AbstractArray) = copy(x)

function _check_noise(F, ξ, u, k)
    F in (Normal, LogNormal, Gamma) || throw(
        ArgumentError(
            "InfectionNoise takes `dist = Normal`, `LogNormal` or `Gamma`; " *
                "got $(F). A discrete law cannot be sampled by gradients"
        )
    )
    _nonnegative(ξ) || throw(
        ArgumentError("`overdispersion` must be at least 0; got $(ξ)")
    )
    primal(u) > 0 && primal(k) > 0 || throw(
        ArgumentError(
            "`cv_cap` and `cv_sharpness` must be positive; got $(u) and $(k)"
        )
    )
    return nothing
end

@doc raw"""
    infection_sd(noise, μ)

The standard deviation of a day's infections with expected number `μ`, under
`noise`, from the variance and cap of [`InfectionNoise`](@ref).

# Arguments

  - `noise`: an [`InfectionNoise`](@ref).
  - `μ`: the expected number of infections, above 0.

# Examples

```jldoctest
julia> using ReproductionNumber: InfectionNoise, infection_sd

julia> infection_sd(InfectionNoise(; cv_cap = Inf), 100.0) ≈ sqrt(200)
true
```
"""
function infection_sd(noise::InfectionNoise, μ)
    return _capped_sd(noise.overdispersion, noise.cv_cap, noise.cv_sharpness, μ)
end

function _capped_sd(ξ, u, k, μ)
    isinf(u) && return sqrt(μ * (1 + ξ^2 * μ))
    return _capped_cv(ξ, u, k, μ) * μ
end

# The coefficient of variation, sqrt(1 / μ + ξ²) softly capped at u.
function _capped_cv(ξ, u, k, μ)
    # Where the cap is fully on it is u. Taking that branch also keeps the
    # derivative finite as μ goes to 0, where 1 / μ overflows.
    b = (u + 50 / k)^2 - ξ^2
    b > 0 && μ * b < 1 && return u + zero(μ)
    c = sqrt(inv(μ) + ξ^2)
    isinf(u) && return c
    # A softplus written so that it neither overflows nor loses its tail.
    x = k * (u - c)
    capped = u - (max(x, zero(x)) + log1p(exp(-abs(x)))) / k
    return ifelse(capped > 0, capped, c)
end

function (noise::InfectionNoise{F})(μ) where {F}
    return _noise_law(F, μ, infection_sd(noise, μ))
end

_nonnegative(ξ::Real) = primal(ξ) >= 0
_nonnegative(ξ::AbstractArray) = all(_nonnegative, ξ)

# An overdispersion by day is read by the series, which knows the day.
@noinline function _needs_day()
    throw(
        ArgumentError(
            "this InfectionNoise has an overdispersion by day, which a " *
                "RenewalSeries reads day by day; it has no law at μ alone"
        )
    )
end
(::InfectionNoise{F, <:AbstractArray})(μ) where {F} = _needs_day()
infection_sd(::InfectionNoise{F, <:AbstractArray}, μ) where {F} = _needs_day()

# A noise's support, and its law at μ with the day's overdispersion `ξ`,
# which is `nothing` for a noise that has none.
_noise_support(noise, R) = _value_support(noise(one(float(eltype(R)))))
_noise_support(::InfectionNoise, R) = Continuous
_day_overdispersion(noise, R) = nothing
function _day_overdispersion(n::InfectionNoise, R)
    return _by_day(n.overdispersion, R, "overdispersion")
end
_law_at(noise, μ, ξ) = noise(μ)
function _law_at(n::InfectionNoise{F}, μ, ξ) where {F}
    return _noise_law(F, μ, _capped_sd(ξ, n.cv_cap, n.cv_sharpness, μ))
end

_noise_law(::Type{Normal}, μ, σ) = PositiveNormal(promote(μ, σ)...)

# A normal kept above 0, with its own density, which is cheaper to
# differentiate than a Distributions `Truncated` when many are scored.
struct PositiveNormal{T <: Real} <: ContinuousUnivariateDistribution
    μ::T
    σ::T
end

PositiveNormal(μ::Real, σ::Real) = PositiveNormal(promote(μ, σ)...)

Distributions.params(d::PositiveNormal) = (d.μ, d.σ)
Base.minimum(d::PositiveNormal) = zero(d.μ)
Base.maximum(d::PositiveNormal) = oftype(float(d.μ), Inf)
Distributions.insupport(::PositiveNormal, x::Real) = x >= 0

# The log of the mass of the untruncated normal above 0.
_log_mass(d::PositiveNormal) = logcdf(Normal(), d.μ / d.σ)

function Distributions.logpdf(d::PositiveNormal, x::Real)
    z = (x - d.μ) / d.σ
    lp = -z^2 / 2 - log(d.σ) - log(2π) / 2 - _log_mass(d)
    return ifelse(x < 0, oftype(lp, -Inf), lp)
end
Distributions.pdf(d::PositiveNormal, x::Real) = exp(logpdf(d, x))
function Distributions.cdf(d::PositiveNormal, x::Real)
    # Past the support the cdf is a constant, written as one so that its
    # gradient is zero rather than the NaN the normal's cdf gives at Inf.
    x < 0 && return zero(float(d.μ))
    isinf(x) && return one(float(d.μ))
    # 1 - Q(z) / Q(a) in logs, which keeps its digits when the mean is far
    # below 0 and both tail masses are small.
    a, z = -d.μ / d.σ, (x - d.μ) / d.σ
    return -expm1(logccdf(Normal(), z) - logccdf(Normal(), a))
end
function Distributions.mean(d::PositiveNormal)
    a = d.μ / d.σ
    return d.μ + d.σ * exp(logpdf(Normal(), a) - logcdf(Normal(), a))
end
function Distributions.var(d::PositiveNormal)
    a = d.μ / d.σ
    λ = exp(logpdf(Normal(), a) - logcdf(Normal(), a))
    return d.σ^2 * (1 - a * λ - λ^2)
end
# The quantile of the untruncated normal's standard score: on the lower tail
# when most of the mass is above 0 and on the upper tail when most is below,
# both in logs, so neither a mean far from 0 nor a tail probability loses
# digits.
function Distributions.quantile(d::PositiveNormal, p::Real)
    iszero(p) && return zero(float(d.μ + p))
    isone(p) && return oftype(float(d.μ + p), Inf)
    return _positive_normal_at(d, log(p), log1p(-p))
end

# The value of `d` whose cdf has log `lp` and log complement `lq`, so that a
# caller holding the two tails, such as a standard normal score, never forms
# a probability that has lost its digits.
function _positive_normal_at(d::PositiveNormal, lp, lq)
    a = -d.μ / d.σ
    # log Q(s) = log Q(a) + log(1 - p), exact in logs; it keeps its digits
    # where Q(s) is small, and the lower tail where Φ(s) is.
    upper = logccdf(Normal(), a) + lq
    z = if upper < log(oftype(upper, 0.5))
        _score_from_logccdf(upper)
    else
        # log(Φ(a) + p (1 - Φ(a))), the lower tail of the score.
        x, y = logcdf(Normal(), a), lp + logccdf(Normal(), a)
        m = max(x, y)
        _score_from_logcdf(m + log1p(exp(-abs(x - y))))
    end
    return max(d.μ + d.σ * z, zero(z))
end

# The standard normal score with log cdf, or log ccdf, `l`. The inverse is
# found on plain numbers, and one Newton step from it carries the derivative,
# ``dz/dl = Φ(z) / φ(z)`` or ``-Q(z) / φ(z)``, so every AD backend has it.
function _score_from_logcdf(l)
    z0 = nondifferentiable(x -> invlogcdf(Normal(), x))(l)
    slope = exp(logcdf(Normal(), z0) - logpdf(Normal(), z0))
    return z0 + (l - logcdf(Normal(), z0)) * slope
end
function _score_from_logccdf(l)
    z0 = nondifferentiable(x -> invlogccdf(Normal(), x))(l)
    slope = exp(logccdf(Normal(), z0) - logpdf(Normal(), z0))
    return z0 - (l - logccdf(Normal(), z0)) * slope
end

function Base.rand(rng::AbstractRNG, d::PositiveNormal)
    return rand(rng, truncated(Normal(d.μ, d.σ); lower = zero(d.μ)))
end
function _noise_law(::Type{LogNormal}, μ, σ)
    s2 = log1p((σ / μ)^2)
    return LogNormal(log(μ) - s2 / 2, sqrt(s2))
end
function _noise_law(::Type{Gamma}, μ, σ)
    cv2 = (σ / μ)^2
    return Gamma(inv(cv2), μ * cv2)
end

# Whether `noise` has a law at the expected number `μ`.
_admissible(noise, μ) = isfinite(μ) && μ >= 0
_admissible(::InfectionNoise, μ) = isfinite(μ) && μ > 0

# The value of a law at the standard normal score `z`, its quantile at
# Φ(z), from the two tails of `z` rather than Φ(z) itself, which for a large
# `z` has lost its digits.
function _from_score(d::PositiveNormal, z)
    return _positive_normal_at(d, logcdf(Normal(), z), logccdf(Normal(), z))
end
_from_score(d::LogNormal, z) = exp(d.μ + d.σ * z)
# The gamma quantile at the score: found on plain numbers from the tail that
# keeps its digits, then one Newton step through ADTools' log cdf, which
# carries the derivative in the shape, as `_score_from_logcdf` does for z.
function _from_score(d::Gamma, z)
    lp, lq = logcdf(Normal(), z), logccdf(Normal(), z)
    T = promote_type(typeof(lp), Distributions.partype(d))
    upper = lq < log(oftype(lq, 0.5))
    x0 = if upper
        nondifferentiable(_gamma_upper)(shape(d), scale(d), lq)
    else
        nondifferentiable(_gamma_lower)(shape(d), scale(d), lp)
    end
    # At the edges of the support the quantile carries no derivative.
    (x0 > 0 && isfinite(x0)) || return T(x0)
    lf = logpdf_ad_safe(d, x0)
    if upper
        l = logccdf_ad_safe(d, x0)
        return T(x0 + (l - lq) * exp(l - lf))
    end
    l = logcdf_ad_safe(d, x0)
    return T(x0 - (l - lp) * exp(l - lf))
end

_gamma_lower(α, θ, lp) = Distributions.quantile(Gamma(α, θ), exp(lp))

# The gamma quantile with log survival `lq`. Far in the tail, where
# SpecialFunctions' inverse fails for a shape below 1, Newton steps on the
# log survival, which is close to linear there, start from its slope of -1/θ,
# well above the mean.
function _gamma_upper(α, θ, lq)
    (α >= 1 || lq > -300) && return cquantile(Gamma(α, θ), exp(lq))
    d = Gamma(α, θ)
    x = -θ * lq
    for _ in 1:100
        l = logccdf(d, x)
        step = (l - lq) * exp(l - logpdf(d, x))
        x += step
        abs(step) <= 4 * eps(x) && break
    end
    return x
end
_from_score(d, z) = Distributions.quantile(d, cdf(Normal(), z))
