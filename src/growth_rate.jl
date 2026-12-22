@doc raw"""
R from an exponential growth rate and a generation time (GT).

The Euler–Lotka equation links the growth rate ``r`` and the reproduction
number ``R`` through the moment generating function ``M`` of the GT,

```math
R = \frac{1}{M(-r)}.
```

`GrowthRate(gt)` uses this closed form, so `gt` must have an `mgf`, as the
standard Distributions families and ConvolvedDistributions' composite laws
do.

`GrowthRate(gt; max_delay)` uses the GT discretised on daily lags up to
`max_delay` through ComposableRecurrences instead, so it matches a discrete
renewal model exactly.
A GT with no `mgf` is discretised even without `max_delay`.
`max_delay` and `cutoff` set the discretisation, and the GT law needs the
same methods, as for [`Incidence`](@ref ReproductionNumber.Incidence).
A continuous `gt` is discretised by ComposableRecurrences' CensoredDistributions
extension, so load `using CensoredDistributions` first.
`GrowthRate(masses)` takes the daily GT masses directly.
`GrowthRate(r)` uses a built ComposableRecurrences `Recurrence` `r` as it is.
The two routes differ by the discretisation: for `Gamma(2.5, 2.0)` at
``r = 0.1`` the closed form gives 1.577 and the discretised GT 1.606.

# Examples

```jldoctest
julia> using ReproductionNumber, Distributions

julia> using ReproductionNumber: GrowthRate

julia> gt = Gamma(2.5, 2.0);

julia> round(reproduction_number(GrowthRate(gt), 0.1); digits = 3)
1.577

julia> round(growth_rate(GrowthRate(gt), 1.5); digits = 3)
0.088
```
"""
struct GrowthRate{G} <: ReproductionMethod
    "The GT, or a `Recurrence` over the discretised GT."
    gt::G
    function GrowthRate(
            gt; max_delay = nothing, cutoff = 1.0e-3
        )
        engine = _growth_engine(gt, max_delay, cutoff)
        return new{typeof(engine)}(engine)
    end
end

# The closed form needs an `mgf` and no `max_delay`; otherwise the GT is
# discretised.
function _growth_engine(gt, ::Nothing, cutoff)
    _check_cutoff(cutoff)
    gt isa AbstractVector &&
        return _gt_recurrence(gt; max_delay = nothing, cutoff = cutoff)
    # A law with an `mgf` takes the closed form; any other is discretised,
    # which checks for the methods that needs.
    !(gt isa Number) && hasmethod(mgf, Tuple{typeof(gt), Float64}) &&
        return gt
    return _gt_recurrence(gt; max_delay = nothing, cutoff = cutoff)
end
function _growth_engine(gt, max_delay, cutoff)
    return _gt_recurrence(gt; max_delay = max_delay, cutoff = cutoff)
end

@doc raw"""
R from the growth rate `r`, as ``1 / M(-r)`` or through the discretised GT.

# Arguments

  - `method`: a [`GrowthRate`](@ref) method.
  - `r`: the growth rate per day.
"""
function reproduction_number(method::GrowthRate, r::Real)
    return inv(mgf(method.gt, -r))
end

function reproduction_number(method::GrowthRate{<:Recurrence}, r::Real)
    return CR.growth_gain(method.gt, r)
end

@doc raw"""
The growth rate at which a renewal process with reproduction number `R`
grows, the inverse of `reproduction_number(method, r)`.

The closed form solves ``M(-r) = 1 / R`` for ``r``.
The discretised route uses ComposableRecurrences' `growth`.
A scalar maps to a scalar, and an array keeps its shape.

# Arguments

  - `method`: a [`GrowthRate`](@ref) method.
  - `R`: the reproduction number.

# Examples

```jldoctest
julia> using ReproductionNumber, Distributions

julia> using ReproductionNumber: GrowthRate

julia> m = GrowthRate(Exponential(5.0));

julia> growth_rate(m, reproduction_number(m, 0.1)) ≈ 0.1
true
```
"""
function growth_rate(method::GrowthRate, R::Real)
    gt = method.gt
    # Start from the exponential GT with the same mean.
    r0 = (R - 1) / mean(gt)
    return find_zero(r -> log(mgf(gt, -r)) + log(R), r0)
end

function growth_rate(method::GrowthRate{<:Recurrence}, R::Real)
    return CR.growth(method.gt, R).rate
end

function growth_rate(method::GrowthRate, R::AbstractArray)
    return map(Ri -> growth_rate(method, Ri), R)
end
