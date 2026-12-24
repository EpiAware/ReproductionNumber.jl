# The number of lags, from lag 0, that ComposableRecurrences reads a
# discretised generation time (GT) on, for a largest included delay of
# `steps` days: `steps + 1`.
# The renewal recurrence holds lag 0 as its same-day weight, and its kernel
# covers lags 1 to `steps`.
# ComposableRecurrences' `delay_lags` sets it: without `max_delay`, a GT
# with a finite upper bound, such as a truncated one, runs to that bound, and
# any other GT to its (1 - cutoff) quantile.
# A `max_delay` sets the length; one that leaves out more than `cutoff` of
# the GT mass is an error.
# The count carries no derivative. A compiled ReverseDiff tape keeps the
# number it was recorded with, and `delay_lags` checks it again on each
# replay: a GT that has moved so that those lags leave out more than
# `cutoff` of its mass is an error there too.
# The kernel needs lag 1, so a GT with all its mass on day 0 still gets it.
function _gt_lags(gt, max_delay, cutoff)
    _check_cutoff(cutoff)
    _check_max_delay(max_delay)
    return max(2, _delay_lags(gt, max_delay, cutoff))
end

# `delay_lags` reads the values of a Distributions law's parameters itself,
# and checks the count again on a replay.
function _delay_lags(gt::UnivariateDistribution, max_delay, cutoff)
    return CR.delay_lags(gt; max_delay, cutoff)
end

# Any other law is rebuilt on its values, with its `primal_distribution`,
# which falls back to `map_params`, and counted out of differentiation.
# On a replay the count is worked out again: fewer lags than were recorded
# keep the recorded ones, and more are an error.
function _delay_lags(gt, max_delay, cutoff)
    count = () -> CR.delay_lags(_plain_gt(gt); max_delay, cutoff)
    return nondifferentiable(count; accept = _fewer_lags)()
end

function _fewer_lags(recorded, needed)
    needed <= recorded || throw(
        ArgumentError(
            "a gradient recorded with $(recorded - 1) days of the " *
                "generation time, and replayed at new parameters, needs " *
                "$(needed - 1); pass `max_delay` of at least $(needed - 1) " *
                "to fix the number of days"
        )
    )
    return true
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

# The recurrence over a GT: a GT law, anything with a `cdf`, a `minimum`
# and a `maximum`, is discretised on lags up to its largest included delay, and
# daily masses and a built `Recurrence` are used as they are.
#
# A GT law keeps its mass on day 0, the cases a case infects on its own day,
# as the recurrence's same-day weight, so the masses sum to one and flat
# incidence has R = 1. Nothing is rescaled.
function _gt_recurrence(gt; max_delay, cutoff, kwargs...)
    _check_law(
        gt, "generation time"; unary = (minimum, maximum), binary = (cdf,)
    )
    masses = CR.delay_masses(gt, _gt_lags(gt, max_delay, cutoff))
    return Recurrence(masses[2:end]; same_day = masses[1], kwargs...)
end

function _gt_recurrence(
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
        () -> all(f -> has_own_method(f, Tuple{T}), unary) &&
            all(f -> has_own_method(f, Tuple{T, Float64}), binary)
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
