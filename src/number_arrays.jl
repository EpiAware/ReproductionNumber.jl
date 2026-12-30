# == Arrays of numbers of one concrete type ==

# A caller's array as an array of one concrete number type. An array whose
# elements may be a float or something else, such as a
# `Union{Missing, Float64}` column with no missing value in it or a
# `Union{Int, Float64}` vector, gives Enzyme wrong gradients when it is
# copied, so it is converted here, where it enters, and a missing value is
# refused with the argument's name.
function _as_numbers(x::AbstractArray{T}, name) where {T}
    return _as_numbers(x, name, Val(_one_number_type(T)))
end
_as_numbers(x, name, ::Val{true}) = x
_as_numbers(x, name, ::Val{false}) = _converted(x, name)

# As `_as_numbers`, always a copy, for an array a law keeps: Enzyme's default
# mode refuses a caller's constant array, such as an untyped global, held
# beside the parameters it differentiates.
function _own_numbers(x::AbstractArray{T}, name) where {T}
    return _own_numbers(x, name, Val(_one_number_type(T)))
end
_own_numbers(x, name, ::Val{true}) = copy(x)
_own_numbers(x, name, ::Val{false}) = _converted(x, name)

# Whether an element type is one concrete number type. The choices above
# dispatch on it, as a method with an early return of the caller's array or
# a converted one crashed Mooncake's reverse mode.
_one_number_type(::Type{T}) where {T} = isconcretetype(T) && T <: Real

function _converted(x, name)
    any(ismissing, x) && _missing_error(name)
    all(v -> v isa Real, x) || throw(
        ArgumentError("$(name) holds $(eltype(x)); give an array of numbers")
    )
    return convert(Array{_number_type(x)}, x)
end

# The concrete number type an array converts to. For a union of Base's own
# number types it is worked out from the type alone, so the converted array's
# type is known to the compiler: their promotion without `Missing`, as a float
# unless all are integers. Any other element type, such as `Real` or a union
# holding a backend's dual or tracked numbers, is read from the values, which
# keeps those numbers. Only Base's types are promoted inside the generated
# function, as methods defined later cannot be called there.
_number_type(x::AbstractArray{T}) where {T} = _number_type(x, _static_type(T))
_number_type(x, ::Type{S}) where {S} = S
function _number_type(x, ::Nothing)
    T = foldl((S, v) -> promote_type(S, typeof(v)), x; init = Union{})
    return T === Union{} ? Float64 : _as_float(T)
end
@generated function _static_type(::Type{T}) where {T}
    members = filter(!=(Missing), Base.uniontypes(T))
    concrete = !isempty(members) &&
        all(M -> M <: Union{Base.IEEEFloat, Base.BitInteger, Bool}, members)
    concrete || return :(nothing)
    S = _as_float(reduce(promote_type, members))
    return isconcretetype(S) ? :($S) : :(nothing)
end
_as_float(::Type{T}) where {T <: Integer} = T
_as_float(::Type{T}) where {T} = float(T)

@noinline function _missing_error(name)
    throw(
        ArgumentError(
            "$(name) has missing days; give a number for every day, and put " *
                "missing observations in the observation model"
        )
    )
end
