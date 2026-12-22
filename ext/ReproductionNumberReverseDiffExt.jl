# A value held out of differentiation, worked out again on each replay of a
# compiled ReverseDiff tape: see `_replayed_plain`.
module ReproductionNumberReverseDiffExt

using ReproductionNumber: ReproductionNumber, _record_plain, _tracked_leaf
using EpiAwareADTools: nondifferentiable, track_rrule
using ChainRulesCore: ChainRulesCore, NoTangent, ZeroTangent
using ReverseDiff: ReverseDiff, TrackedArray, TrackedReal

ReproductionNumber._tracked_leaf(x::Union{TrackedReal, TrackedArray}) = x

# The plain value as the tape holds it: a number, or a vector for a tuple;
# a check that returns `nothing` holds a zero.
struct _Plain{F, A}
    f::F
    args::A
end
(p::_Plain)(_) = _as_tracked(nondifferentiable(p.f)(p.args...))

_as_tracked(x::Real) = float(x)
_as_tracked(x::Tuple{Vararg{Real}}) = collect(float.(x))
_as_tracked(::Nothing) = 0.0

_from_tracked(::Real, y) = y
_from_tracked(x::Tuple{Vararg{Real}}, y) = ntuple(i -> y[i], length(x))
_from_tracked(::Nothing, y) = nothing

# No derivative flows through the plain value.
function ChainRulesCore.rrule(p::_Plain, x)
    return p(x), _ -> (NoTangent(), ZeroTangent())
end

function ReproductionNumber._record_plain(
        leaf::Union{TrackedReal, TrackedArray}, f::F, args...
    ) where {F}
    plain = nondifferentiable(f)(args...)
    return _from_tracked(plain, track_rrule(_Plain(f, args), leaf))
end

end # module ReproductionNumberReverseDiffExt
