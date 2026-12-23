# A value held out of differentiation, worked out again on each replay of a
# compiled ReverseDiff tape: see `_replayed_plain`.
module ReproductionNumberReverseDiffExt

using ReproductionNumber: ReproductionNumber, _record_plain, _tracked_leaf
using EpiAwareADTools: nondifferentiable, track_rrule
using ChainRulesCore: ChainRulesCore, NoTangent, ZeroTangent
using ReverseDiff: ReverseDiff, TrackedArray, TrackedReal

# A constant held as a tracked number, such as a law's fixed parameter
# promoted to the type of the others, is on no tape, so it is no leaf.
function ReproductionNumber._tracked_leaf(x::Union{TrackedReal, TrackedArray})
    return ReverseDiff.tape(x) === ReverseDiff.NULL_TAPE ? nothing : x
end

# The plain value as the tape holds it: a number, or a vector for a tuple;
# a check that returns `nothing` holds a zero.
struct _Plain{F, A}
    f::F
    args::A
end
function (p::_Plain)(_)
    _pull!((p.f, p.args))
    return _as_tracked(nondifferentiable(p.f)(p.args...))
end

# A number taken from a tracked array by indexing gets its value from the
# array only when it is the input of a tape instruction, so the numbers the
# plain value reads are brought up to date first.
_pull!(x::TrackedReal) = ReverseDiff.pull_value!(x)
_pull!(::Union{TrackedArray, Number, AbstractArray{<:AbstractFloat}}) = nothing
_pull!(::Union{Symbol, AbstractString, Type, Module}) = nothing
function _pull!(x::Union{Tuple, NamedTuple, AbstractArray})
    foreach(_pull!, x)
    return nothing
end
function _pull!(x::T) where {T}
    isstructtype(T) || return nothing
    for i in 1:fieldcount(T)
        isdefined(x, i) && _pull!(getfield(x, i))
    end
    return nothing
end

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
    # Worked out once here for its shape, which the tape does not keep, and
    # again by the node as it is recorded; a replay works it out once.
    plain = nondifferentiable(f)(args...)
    return _from_tracked(plain, track_rrule(_Plain(f, args), leaf))
end

end # module ReproductionNumberReverseDiffExt
