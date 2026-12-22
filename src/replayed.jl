# A compiled ReverseDiff tape keeps every value held out of differentiation
# at what it was where the tape was recorded. `_replayed_plain(f, args...)`
# is `nondifferentiable(f)(args...)`, a value found on plain numbers with no
# derivative, but with ReverseDiff it is recorded as one node of the tape, so
# a replay works it out again from the values there. `f` may read tracked
# numbers it holds, such as the parameters of a generation time: they are
# found among its fields and the arguments. A root found here and refined by
# one differentiated Newton step, as in `growth_rate`, then gives the value
# and derivative of the replayed point. `f` may return a number, a tuple of
# numbers or `nothing`, as a check that throws does.
function _replayed_plain(f::F, args...) where {F}
    leaf = _first_leaf(f, args...)
    leaf === nothing && return nondifferentiable(f)(args...)
    return _record_plain(leaf, f, args...)
end

# The ReverseDiff extension records the node for a tracked leaf.
_record_plain(leaf, f::F, args...) where {F} = nondifferentiable(f)(args...)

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

# `f(law, x)` for an offspring law and a number, worked out again with its
# derivatives on each replay of a compiled ReverseDiff tape: for a function
# whose loops, such as the length of a sum, depend on the law's values.
# The extension records it when the law's number fields or `x` are tracked
# and the law can be rebuilt from its type and fields.
function _replayed_law(f::F, law, x::Real) where {F}
    leaf = _first_leaf(law, x)
    leaf === nothing && return f(law, x)
    return _record_law(leaf, f, law, x)
end

_record_law(leaf, f::F, law, x) where {F} = f(law, x)
