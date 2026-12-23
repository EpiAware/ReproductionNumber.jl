# Values a compiled ReverseDiff tape works out again on each replay: see
# `_replayed_plain` and `_replayed_law`.
module ReproductionNumberReverseDiffExt

using ReproductionNumber: ReproductionNumber, _tracked_leaf
using EpiAwareADTools: nondifferentiable, track_rrule
using ChainRulesCore: ChainRulesCore, NoTangent, ZeroTangent
using ForwardDiff: ForwardDiff
using ReverseDiff: ReverseDiff, TrackedArray, TrackedReal

# A constant held as a tracked number, such as a law's fixed parameter
# promoted to the type of the others, is on no tape, so it is no leaf.
function ReproductionNumber._tracked_leaf(x::Union{TrackedReal, TrackedArray})
    return ReverseDiff.tape(x) === ReverseDiff.NULL_TAPE ? nothing : x
end

# The plain value as the tape holds it: a number as a number, and anything
# else, such as a tuple of numbers and arrays, as one vector; a check that
# returns `nothing` holds a zero.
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
_as_tracked(x) = _flat(x)
_flat(x::Real) = [float(x)]
_flat(x::AbstractArray{<:Real}) = vec(float.(x))
_flat(x::Tuple) = reduce(vcat, map(_flat, x))
_flat(::Nothing) = [0.0]

_from_tracked(::Real, y) = y
_from_tracked(::Nothing, y) = nothing
_from_tracked(x, y) = first(_unflat(x, y, 1))
_unflat(::Real, y, k) = y[k], k + 1
function _unflat(x::AbstractArray{<:Real}, y, k)
    n = length(x)
    return reshape(y[k:(k + n - 1)], size(x)), k + n
end
function _unflat(x::Tuple, y, k)
    parts = ()
    for el in x
        part, k = _unflat(el, y, k)
        parts = (parts..., part)
    end
    return parts, k
end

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

# `f(law, x)` with the law's number fields and `x` as the inputs of one
# node: the law is rebuilt from its type and fields, and the derivatives
# are worked out by ForwardDiff at the current values.
struct _OfLaw{F, L, I}
    f::F
    law::L
    numbers::I
end
function (c::_OfLaw)(values...)
    fields = Any[getfield(c.law, i) for i in 1:fieldcount(typeof(c.law))]
    for (i, v) in zip(c.numbers, values)
        fields[i] = v
    end
    law = typeof(c.law).name.wrapper(fields...)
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

function ReproductionNumber._record_law(
        ::Union{TrackedReal, TrackedArray}, f::F, law, x::Real
    ) where {F}
    T = typeof(law)
    # Float fields are the inputs; integer ones, such as a count, stay fixed.
    numbers = Tuple(
        i for i in 1:fieldcount(T)
            if getfield(law, i) isa Real && !(getfield(law, i) isa Integer)
    )
    _rebuilds(law, numbers) || throw(
        ArgumentError(
            "a ReverseDiff tape cannot replay this share for a law of type " *
                "$(nameof(T)): its numbers are not all float fields it can " *
                "be rebuilt from; use ForwardDiff, or a law whose " *
                "parameters are its float fields"
        )
    )
    inputs = (map(i -> getfield(law, i), numbers)..., x)
    return track_rrule(_OfLaw(f, law, numbers), inputs...)
end

# Whether the law is rebuilt as it is from its type and fields, with no
# tracked number held outside its float fields, such as in an array. A
# compiled tape would otherwise replay a share whose sums keep their recorded
# length, so such a law is an error on a tape.
function _rebuilds(law::T, numbers) where {T}
    for i in 1:fieldcount(T)
        i in numbers && continue
        _tracked_leaf(getfield(law, i)) === nothing || return false
    end
    fields = map(i -> getfield(law, i), 1:fieldcount(T))
    rebuilt = try
        T.name.wrapper(fields...)
    catch err
        err isa MethodError || rethrow()
        return false
    end
    return rebuilt isa T
end

end # module ReproductionNumberReverseDiffExt
