# The number of lags, from lag 0, that ComposableRecurrences reads a
# discretised generation time (GT) on, for a largest included delay of
# `steps` days: `steps + 1`.
# The renewal recurrence holds lag 0 as its same-day weight, and its kernel
# covers lags 1 to `steps`.
# This follows ComposedDistributions' rule for a delay's length.
#
# Without `max_delay`, a GT with a finite upper bound, such as a truncated
# one, runs to that bound, and any other GT to its (1 - cutoff) quantile.
# A `max_delay` sets the length; one that leaves out more than `cutoff` of
# the GT mass is an error.
# The choice is held out of differentiation: it picks a whole number of lags.
# A compiled ReverseDiff tape keeps the number it was recorded with, so the
# check is made again on each replay: a GT that has moved so that those lags
# leave out more than `cutoff` of its mass is an error there too.
function _gt_lags(gt, max_delay, cutoff)
    _check_cutoff(cutoff)
    _check_max_delay(max_delay)
    # A replay keeps the recorded number of lags, which the check allows or
    # refuses.
    lags = nondifferentiable(
        () -> _plain_gt_lags(_plain_gt(gt), max_delay, cutoff);
        accept = (_, _) -> true
    )()
    nondifferentiable(
        () -> _check_lags(_plain_gt(gt), lags, max_delay, cutoff)
    )()
    return lags
end

function _check_cutoff(cutoff)
    cutoff isa Real && 0 < cutoff < 1 || throw(
        ArgumentError("`cutoff` must be a number in (0, 1), got $(cutoff)")
    )
    return nothing
end

function _check_max_delay(max_delay)
    max_delay === nothing && return nothing
    max_delay isa Real && isinf(max_delay) && throw(
        ArgumentError(
            "`max_delay` must be a finite number of days; leave it unset " *
                "for a length that follows the generation time"
        )
    )
    max_delay isa Real && max_delay >= 1 || throw(
        ArgumentError(
            "`max_delay` must be a number of days of at least 1, the " *
                "first lag of the renewal kernel, got $(max_delay)"
        )
    )
    return nothing
end

# A GT with plain float parameters is used as it is; one carrying AD
# numbers is rebuilt on their values first.
function _plain_gt(gt)
    return safe_partype(gt) <: AbstractFloat ? gt : primal_distribution(gt)
end

function _plain_gt_lags(gt, max_delay, cutoff)
    # A fractional `max_delay` is rounded up to a whole day.
    _fixed_length(max_delay) && return ceil(Int, max_delay) + 1
    return _default_steps(gt, cutoff) + 1
end

_fixed_length(max_delay) = max_delay !== nothing

function _default_steps(gt, cutoff)
    upper = Float64(maximum(gt))
    return isfinite(upper) ? max(1, ceil(Int, upper)) :
        _quantile_steps(gt, 1 - cutoff)
end

# The lags 0 to `lags - 1` may leave out at most `cutoff` of the GT mass.
function _check_lags(gt, lags, max_delay, cutoff)
    left_out = 1 - cdf(gt, lags - 1)
    left_out > cutoff || return nothing
    steps = _default_steps(gt, cutoff)
    lost = round(left_out; sigdigits = 3)
    _fixed_length(max_delay) && throw(
        ArgumentError(
            "`max_delay = $(max_delay)` leaves out $(lost) of the " *
                "generation time mass, more than `cutoff = $(cutoff)`; " *
                "raise `max_delay` to at least $(steps), or leave it unset " *
                "to use the default"
        )
    )
    throw(
        ArgumentError(
            "this compiled tape was recorded with $(lags - 1) days of the " *
                "generation time, which leave out $(lost) of its mass here, " *
                "more than `cutoff = $(cutoff)`; pass `max_delay` of at " *
                "least $(steps) to fix the number of days"
        )
    )
end

# The smallest whole number of days `n`, at least 1, with
# `cdf(gt, n) >= target`: doubling to bracket it, then bisection.
function _quantile_steps(gt, target)
    reached(n) = cdf(gt, n) >= target
    hi = 1
    while !reached(hi)
        hi > 2^40 && throw(
            ArgumentError(
                "the generation time does not reach its " *
                    "$(target) quantile on a finite number of days"
            )
        )
        hi *= 2
    end
    lo = hi ÷ 2
    while hi - lo > 1
        mid = (lo + hi) ÷ 2
        reached(mid) ? (hi = mid) : (lo = mid)
    end
    return hi
end

# The recurrence over a GT: a GT law, anything with a `cdf` and a
# `maximum`, is discretised on lags up to its largest included delay, and
# daily masses and a built `Recurrence` are used as they are.
#
# A GT law keeps its mass on day 0, the cases a case infects on its own day,
# as the recurrence's same-day weight, so the masses sum to one and flat
# incidence has R = 1. Nothing is rescaled.
function _gt_recurrence(gt; max_delay, cutoff, kwargs...)
    _check_law(gt, "generation time"; unary = (maximum,), binary = (cdf,))
    masses = CR.delay_masses(gt, _gt_lags(gt, max_delay, cutoff))
    return Recurrence(masses[2:end]; same_day = masses[1], kwargs...)
end

# Inlined for Enzyme's default mode, which cannot otherwise differentiate a
# call that returns a recurrence. The functions that build or pass on a
# recurrence (`Implied`, `transmission`) are inlined for the same reason.
@inline function _gt_recurrence(
        masses::AbstractVector{<:Number}; max_delay, cutoff, kwargs...
    )
    max_delay === nothing || throw(
        ArgumentError(
            "`max_delay` applies to a generation time distribution; daily " *
                "masses already set the number of lags"
        )
    )
    # A copy, as Enzyme's default mode refuses a recurrence that holds a
    # caller's constant masses beside a coupling being differentiated.
    return Recurrence(copy(masses); kwargs...)
end

function _gt_recurrence(r::Recurrence; max_delay, cutoff, kwargs...)
    max_delay === nothing && isempty(kwargs) || throw(
        ArgumentError(
            "a built `Recurrence` is used as it is, so it takes no " *
                "`max_delay` or `Recurrence` keywords"
        )
    )
    return r
end

# A law is anything with the methods a caller uses. `unary` are called on the
# law alone, such as `mean`, and `binary` with a point, such as `pdf`. A
# number or an array is not a law, even though `mean` applies to it.
function _check_law(law, what; unary = (), binary = ())
    bad = law isa Number || law isa AbstractArray
    bad && _law_error(law, what, unary, binary)
    # The check looks only at the law's type, so it is held out of AD, which
    # cannot run method reflection.
    T = typeof(law)
    has = nondifferentiable(
        () -> all(f -> _has_law_method(f, Tuple{T}), unary) &&
            all(f -> _has_law_method(f, Tuple{T, Float64}), binary)
    )()
    has || _law_error(law, what, unary, binary)
    return nothing
end

# An offspring law also counts cases: it has a `minimum` of at least zero and
# integer values, as ConvolvedDistributions' `compound` needs.
function _check_offspring_law(law; unary = (), binary = ())
    _check_law(law, "offspring law"; unary = (unary..., minimum), binary)
    eltype(law) <: Integer && minimum(law) >= 0 || throw(
        ArgumentError(
            "an offspring law counts secondary cases, so it needs integer " *
                "values from zero; got one with eltype $(eltype(law)) and " *
                "minimum $(minimum(law))"
        )
    )
    return nothing
end

@noinline function _law_error(law, what, unary, binary)
    names = join(("`$(f)`" for f in (unary..., binary...)), ", ", " and ")
    throw(
        ArgumentError(
            "the $(what) must be a law with $(names), got a value of " *
                "type $(typeof(law))"
        )
    )
end

# Whether `f` has a method for the argument types `types` that is written
# for the law, not a catch-all fallback such as Statistics' `mean(itr)`.
# The rule looks at the declared type of the law argument of the method
# `which` picks: it is a catch-all when that type is `Any`, or a bare type
# variable with upper bound `Any` (`f(x::T) where {T}`). Any narrower
# declaration passes, including an abstract supertype of the law
# (`mean(::AbstractLaw)`) or a `Union`. So the rule rejects methods that take
# anything; it does not prove the method suits the law.
# The lookup (`hasmethod` and `which`, a few microseconds) is cached per pair
# of function and argument types, as ConvolvedDistributions caches
# `_has_own_quantile`. The cached answer is refreshed when the world age moves,
# so a method defined later is still seen. Reads and writes take
# `_LAW_METHOD_LOCK`, so concurrent callers are safe.
const _LAW_METHOD_CACHE = Dict{Tuple{DataType, DataType}, Tuple{UInt, Bool}}()
const _LAW_METHOD_LOCK = ReentrantLock()

function _has_law_method(f::F, ::Type{S}) where {F, S}
    # The key is known at compile time, so a cached read does not allocate.
    key = (F, S)
    world = Base.tls_world_age()
    hit = @lock _LAW_METHOD_LOCK get(_LAW_METHOD_CACHE, key, nothing)
    hit !== nothing && hit[1] == world && return hit[2]
    own = _lookup_law_method(f, S)
    @lock _LAW_METHOD_LOCK _LAW_METHOD_CACHE[key] = (world, own)
    return own
end

function _lookup_law_method(f, types)
    hasmethod(f, types) || return false
    arg = Base.unwrap_unionall(which(f, types).sig).parameters[2]
    arg isa TypeVar && (arg = arg.ub)
    return arg !== Any
end
