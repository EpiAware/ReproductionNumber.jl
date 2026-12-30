@doc raw"""
The probability that an outbreak is over at time `at`: that no case after
`at` is infected by the cases so far.

With ``G`` the probability generating function (PGF) of the offspring law
and ``F`` the cumulative distribution function of the generation time,

```math
P(\text{over at } T) = \prod_{i} G\left(F(T - t_i)\right),
```

over the cases with onset times ``t_i``.
A case after ``T`` contributes ``G(0)``, the probability that it infects no
one, since none of its infectees can have been infected by ``T``.
For Poisson offspring with mean ``R`` this is
``\exp\left(-R \sum_i \left(1 - F(T - t_i)\right)\right)``.
The PGF comes from ConvolvedDistributions, and ``F`` from EpiAwareADTools'
`cdf_ad_safe`, so it is differentiable in the parameters of both laws.

# Arguments

  - `law`: the offspring law, with a `pgf`.
  - `gt`: the generation time.
  - `onsets`: the onset time of each case.

# Keyword Arguments

  - `at`: the time to evaluate at; a vector gives one probability per time.

# Examples

```jldoctest
julia> using ReproductionNumber, Distributions

julia> p = end_of_outbreak(Poisson(1.5), Gamma(2.5, 2.0), [0.0, 3.0, 5.0]; at = [10.0, 20.0]);

julia> round.(p; digits = 3)
2-element Vector{Float64}:
 0.344
 0.976
```
"""
@inline function end_of_outbreak(law, gt, onsets::AbstractVector; at)
    # A thin inlined method, so Enzyme sees where a caller's arrays come
    # from, such as an untyped global; the work is in the function it calls.
    # It is the only keyword method, since Enzyme can get the gradient
    # wrong when an untyped global picks between keyword methods.
    return _checked_end_of_outbreak(law, gt, onsets, at)
end

function _checked_end_of_outbreak(law, gt, onsets::AbstractVector{<:Real}, at)
    _check_offspring_law(law; binary = (pgf,))
    _check_law(gt, "generation time"; binary = (cdf,))
    return _end_of_outbreak(law, gt, onsets, at)
end

# Times are numbers in the generation time's unit, such as days.
_checked_end_of_outbreak(law, gt, onsets, at) = _times_error("onsets", onsets)

function _end_of_outbreak(law, gt, onsets, at::Real)
    # No onsets, no case to wait for; a missing onset gives a missing answer.
    return prod(t -> pgf(law, _gt_cdf(gt, at - t)), onsets; init = one(at))
end

function _end_of_outbreak(law, gt, onsets, at::AbstractVector{<:Real})
    # A copy, and a broadcast rather than a closure: Enzyme's default mode
    # refuses a closure that holds a caller's constant onsets beside a law
    # being differentiated, and cannot tell whether onsets from an untyped
    # global are active.
    own = _own_numbers(onsets, "onsets")
    return _end_of_outbreak.(Ref(law), Ref(gt), Ref(own), at)
end

_end_of_outbreak(law, gt, onsets, at) = _times_error("`at`", at)

@noinline function _times_error(what, value)
    throw(
        ArgumentError(
            "$(what) must be times as numbers, in the generation time's " *
                "unit, such as days since the first case; got a " *
                "$(typeof(value)). Turn dates into days with " *
                "`Dates.value.(dates .- minimum(dates))`"
        )
    )
end

# The generation time has no mass before zero, and a discrete one may have
# mass at zero.
function _gt_cdf(gt, u)
    isnan(u) && return float(u)
    return ifelse(u >= 0, cdf_ad_safe(gt, max(u, zero(u))), zero(float(u)))
end
