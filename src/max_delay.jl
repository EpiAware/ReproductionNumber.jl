# The longest generation time (GT) delay, in days, that a discretised GT
# runs to, which ComposableRecurrences takes as its `lags`.
# A given `max_delay` must leave out at most `cutoff` of the GT mass.
# Without one, a GT with a finite upper bound, such as a truncated one, runs
# to that bound, and any other GT to its (1 - cutoff) quantile.
# The choice is held out of differentiation: it picks a whole number of lags.
function _max_delay(gt::UnivariateDistribution, max_delay, cutoff::Real)
    _check_cutoff(cutoff)
    return nondifferentiable(
        () -> _plain_max_delay(_plain_gt(gt), max_delay, cutoff)
    )()
end

function _check_cutoff(cutoff::Real)
    0 < cutoff < 1 || throw(
        ArgumentError("`cutoff` must be in (0, 1), got $(cutoff)")
    )
    return nothing
end

# A GT with plain float parameters is used as it is; one carrying AD
# numbers is rebuilt on their values first.
function _plain_gt(gt)
    return partype(gt) <: AbstractFloat ? gt : primal_distribution(gt)
end

function _plain_max_delay(gt, ::Nothing, cutoff)
    upper = maximum(gt)
    delay = isfinite(upper) ? upper : quantile(gt, 1 - cutoff)
    return max(1, ceil(Int, delay))
end

function _plain_max_delay(gt, max_delay::Integer, cutoff)
    max_delay >= 1 || throw(
        ArgumentError("`max_delay` must be at least 1, got $(max_delay)")
    )
    left_out = ccdf(gt, max_delay)
    left_out <= cutoff || throw(
        ArgumentError(
            "`max_delay = $(max_delay)` leaves out " *
                "$(round(left_out; sigdigits = 3)) of the generation time " *
                "mass, more than `cutoff = $(cutoff)`; raise `max_delay`, " *
                "or leave it out to use the (1 - cutoff) quantile"
        )
    )
    return Int(max_delay)
end

# The recurrence over a GT: a distribution is discretised on `max_delay`
# daily lags, and daily masses are used as they are.
function _gt_recurrence(
        gt::UnivariateDistribution; max_delay, cutoff, kwargs...
    )
    return Recurrence(gt; lags = _max_delay(gt, max_delay, cutoff), kwargs...)
end

function _gt_recurrence(masses; max_delay, cutoff, kwargs...)
    max_delay === nothing || throw(
        ArgumentError(
            "`max_delay` applies to a generation time distribution; daily " *
                "masses already set the number of lags"
        )
    )
    return Recurrence(masses; kwargs...)
end
