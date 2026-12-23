# A share worked out again, with its derivatives, on each replay of a
# compiled ReverseDiff tape: see `_replayed_law`.
module ReproductionNumberReverseDiffExt

using ReproductionNumber: ReproductionNumber, _tracked_leaf
using EpiAwareADTools: map_params, track_rrule
using ChainRulesCore: ChainRulesCore, NoTangent
using ForwardDiff: ForwardDiff
using ReverseDiff: ReverseDiff, TrackedArray, TrackedReal

# A constant held as a tracked number, such as a law's fixed parameter
# promoted to the type of the others, is on no tape, so it is no leaf.
function ReproductionNumber._tracked_leaf(x::Union{TrackedReal, TrackedArray})
    return ReverseDiff.tape(x) === ReverseDiff.NULL_TAPE ? nothing : x
end

# `f(law, x)` with the law's parameters and `x` as the inputs of one node:
# the law is rebuilt by `map_params`, and the derivatives are worked out by
# ForwardDiff at the current values.
struct _OfLaw{F, L}
    f::F
    law::L
end
function (c::_OfLaw)(values...)
    k = Ref(0)
    law = map_params(_ -> values[k[] += 1], c.law)
    return c.f(law, last(values))
end

# The derivatives are worked out in the pullback, by a second pass through
# `f`: the share is cheap next to the replay it serves.
function ChainRulesCore.rrule(c::_OfLaw, values...)
    plain = c(map(ReverseDiff.value, values)...)
    function pullback(Δ)
        v = collect(promote(map(float ∘ ReverseDiff.value, values)...))
        ∂ = ForwardDiff.gradient(u -> c(u...), v)
        return (NoTangent(), map(d -> Δ * d, Tuple(∂))...)
    end
    return plain, pullback
end

# A law `map_params` cannot rebuild is its error: a compiled tape would
# otherwise replay a share whose sums keep their recorded length.
function ReproductionNumber._record_law(
        ::Union{TrackedReal, TrackedArray}, f::F, law, x::Real
    ) where {F}
    params = Any[]
    map_params(law) do p
        push!(params, p)
        return p
    end
    return track_rrule(_OfLaw(f, law), params..., x)
end

end # module ReproductionNumberReverseDiffExt
