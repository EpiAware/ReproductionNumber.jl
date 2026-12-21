# The number of lags, from lag 0, that ComposableRecurrences reads a
# discretised generation time (GT) on, for a largest included delay of
# `steps` days: `steps + 1`.
# The renewal recurrence drops lag 0, so its kernel covers lags 1 to `steps`.
# This follows ComposedDistributions' rule for a delay's length.
#
# Without `max_delay`, a GT with a finite upper bound, such as a truncated
# one, runs to that bound, and any other GT to its (1 - cutoff) quantile.
# A `max_delay` caps that length: a larger one changes nothing, and a smaller
# one that leaves out more than `cutoff` of the GT mass is an error.
# The choice is held out of differentiation: it picks a whole number of lags.
function _gt_lags(gt, max_delay, cutoff)
    _check_cutoff(cutoff)
    _check_max_delay(max_delay)
    return nondifferentiable(
        () -> _plain_gt_lags(_plain_gt(gt), max_delay, cutoff)
    )()
end

function _check_cutoff(cutoff)
    cutoff isa Real && 0 < cutoff < 1 || throw(
        ArgumentError("`cutoff` must be a number in (0, 1), got $(cutoff)")
    )
    return nothing
end

function _check_max_delay(max_delay)
    max_delay === nothing && return nothing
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
    upper = Float64(maximum(gt))
    steps = isfinite(upper) ? max(1, ceil(Int, upper)) :
        _quantile_steps(gt, 1 - cutoff)
    max_delay === nothing && return steps + 1
    # A fractional `max_delay` is rounded up to a whole day.
    isfinite(max_delay) || return steps + 1
    cap = ceil(Int, max_delay)
    cap >= steps && return steps + 1
    left_out = 1 - cdf(gt, cap)
    left_out > cutoff && throw(
        ArgumentError(
            "`max_delay = $(max_delay)` leaves out " *
                "$(round(left_out; sigdigits = 3)) of the generation time " *
                "mass, more than `cutoff = $(cutoff)`; raise `max_delay` " *
                "to at least $(steps), or leave it unset to use the default"
        )
    )
    return cap + 1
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
# daily masses are used as they are.
function _gt_recurrence(gt; max_delay, cutoff, kwargs...)
    _check_law(gt, "generation time"; unary = (maximum,), binary = (cdf,))
    return Recurrence(gt; lags = _gt_lags(gt, max_delay, cutoff), kwargs...)
end

function _gt_recurrence(
        masses::AbstractVector{<:Real}; max_delay, cutoff, kwargs...
    )
    max_delay === nothing || throw(
        ArgumentError(
            "`max_delay` applies to a generation time distribution; daily " *
                "masses already set the number of lags"
        )
    )
    return Recurrence(masses; kwargs...)
end

# A law is anything with the methods a caller uses. `unary` are called on the
# law alone, such as `mean`, and `binary` with a point, such as `pdf`. A
# number or an array is not a law, even though `mean` applies to it.
function _check_law(law, what; unary = (), binary = ())
    names = join(("`$(f)`" for f in (unary..., binary...)), ", ", " and ")
    function fail()
        throw(
            ArgumentError(
                "the $(what) must be a law with $(names), got a value of " *
                    "type $(typeof(law))"
            )
        )
    end
    (law isa Number || law isa AbstractArray) && fail()
    # The check looks only at the law's type, so it is held out of AD, which
    # cannot run method reflection.
    T = typeof(law)
    has = nondifferentiable(
        () -> all(f -> _has_law_method(f, Tuple{T}), unary) &&
            all(f -> _has_law_method(f, Tuple{T, Float64}), binary)
    )()
    has || fail()
    return nothing
end

# A method for the law's type, not a fallback that takes anything, such as
# Statistics' `mean(itr)` over an iterable.
function _has_law_method(f, types)
    hasmethod(f, types) || return false
    sig = Base.unwrap_unionall(which(f, types).sig)
    return sig.parameters[2] !== Any
end
