# A share's sums run to a boundary found from the law, so a compiled
# ReverseDiff tape that kept the recorded boundary would replay a wrong value.
# `_replayed_law` makes the whole share one node of the tape instead; the
# ReverseDiff extension records it.

# The first number or array tracked by ReverseDiff within `x`, or `nothing`.
# The extension adds the methods for tracked numbers and arrays.
_tracked_leaf(::Number) = nothing
_tracked_leaf(::AbstractArray{<:Union{AbstractFloat, Integer}}) = nothing
_tracked_leaf(::Union{Symbol, AbstractString, Type, Module}) = nothing
# One argument at a time, so no tuple holds the arguments together.
_first_leaf() = nothing
function _first_leaf(x, rest...)
    leaf = _tracked_leaf(x)
    return leaf === nothing ? _first_leaf(rest...) : leaf
end
_tracked_leaf(x::Union{Tuple, NamedTuple}) = _first_leaf(values(x)...)
function _tracked_leaf(x::AbstractArray)
    for el in x
        leaf = _tracked_leaf(el)
        leaf === nothing || return leaf
    end
    return nothing
end
function _tracked_leaf(x::T) where {T}
    isstructtype(T) || return nothing
    for i in 1:fieldcount(T)
        isdefined(x, i) || continue
        leaf = _tracked_leaf(getfield(x, i))
        leaf === nothing || return leaf
    end
    return nothing
end

# `f(law, x)`, worked out again with its derivatives on each replay of a
# compiled ReverseDiff tape. `f` must be differentiable by ForwardDiff. On a
# tape the law must be one `EpiAwareADTools.map_params` rebuilds, or it is an
# error; with nothing on a tape, `f(law, x)` is taken as it is.
function _replayed_law(f::F, law, x::Real) where {F}
    leaf = _first_leaf(law, x)
    leaf === nothing && return f(law, x)
    return _record_law(leaf, f, law, x)
end

_record_law(leaf, f::F, law, x) where {F} = f(law, x)
