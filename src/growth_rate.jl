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
`growth_rate` takes the slope of ``\log M`` with ForwardDiff, so the `mgf`
of a law of your own must accept a ForwardDiff `Dual` as its argument, not
only a `Float64`.

`GrowthRate(gt; max_delay)` uses the GT discretised on daily lags up to
`max_delay` through ComposableRecurrences instead, so it matches a discrete
renewal model exactly.
A GT with no `mgf` is discretised even without `max_delay`.
`max_delay` and `cutoff` set the discretisation, and the GT law needs the
same methods, as for [`Incidence`](@ref ReproductionNumber.Incidence).
A continuous `gt` is discretised by ComposableRecurrences' CensoredDistributions
extension, so load `using CensoredDistributions` first.
`GrowthRate(masses)` takes the daily GT masses on lags 1, 2, … directly,
with no same-day share.
ComposableRecurrences' `delay_masses` starts at lag 0, so pass the GT law
rather than its output.
`GrowthRate(r)` uses a built ComposableRecurrences `Recurrence` `r` as it is.
A recurrence whose kernel or coupling varies over time has a growth rate per
step, so it is refused; `ComposableRecurrences.growth(r, R; at = t)` gives
the rate at step `t`.
The two routes differ by the discretisation: for `Gamma(2.5, 2.0)` at
``r = 0.1`` the closed form gives 1.577 and the discretised GT 1.576.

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
        engine = _check_constant_gt(_growth_engine(gt, max_delay, cutoff))
        return new{typeof(engine)}(engine)
    end
end

# The closed form needs an `mgf` and no `max_delay`; otherwise the GT is
# discretised.
function _growth_engine(gt, ::Nothing, cutoff)
    _check_cutoff(cutoff)
    # A law with an `mgf` takes the closed form; any other is discretised,
    # which checks for the methods that needs.
    !(gt isa Number) && hasmethod(mgf, Tuple{typeof(gt), Float64}) &&
        return gt
    return _gt_recurrence(gt; max_delay = nothing, cutoff = cutoff)
end
# A recurrence whose kernel or coupling changes over time grows at a
# different rate at each step, so it has no single rate to report.
_check_constant_gt(gt) = gt
function _check_constant_gt(r::Recurrence)
    r.kernel isa CR.TimeVarying || r.coupling isa CR.TimeVarying ||
        return r
    throw(
        ArgumentError(
            "a time-varying recurrence has no single growth rate; use " *
                "`ComposableRecurrences.growth(r, R; at = t)` for the rate " *
                "at step `t`"
        )
    )
end

function _growth_engine(gt, max_delay, cutoff)
    return _gt_recurrence(gt; max_delay = max_delay, cutoff = cutoff)
end

@doc raw"""
R from the growth rate `r`, as ``1 / M(-r)`` or through the discretised GT.

The closed form needs ``M`` finite at ``-r``.
For a decline (``r < 0``) this bounds how fast the epidemic can shrink:
for `Exponential(5.0)`, ``M(-r)`` is infinite from ``r = -0.2``.
A `DomainError` reports an `r` past that bound.

# Arguments

  - `method`: a [`GrowthRate`](@ref) method.
  - `r`: the growth rate per day.

# Examples

```jldoctest
julia> using ReproductionNumber

julia> using ReproductionNumber: GrowthRate

julia> round(reproduction_number(GrowthRate([0.2, 0.5, 0.3]), 0.1); digits = 3)
1.231
```
"""
function reproduction_number(method::GrowthRate, r::Real)
    gt = method.gt
    nondifferentiable(r -> _check_mgf_domain(_plain_gt(gt), r))(r)
    # At r = 0 some mgf formulas, such as a Uniform's, are 0 / 0 and give no
    # derivative, so for those R is taken to first order there,
    # 1 / (1 - r mean), whose derivative in r is the mean. The test is held
    # out of differentiation, and other laws never take it.
    at_zero = nondifferentiable(
        r -> iszero(r) && !_smooth_at_zero(_plain_gt(gt))
    )
    at_zero(r) && return inv(one(r) - r * mean(gt))
    return inv(mgf(gt, -r))
end

# For r < 0 the closed form needs M(t) at t = -r > 0, which is finite only up
# to the pole of the mgf. Past the pole the formula still evaluates, to a
# wrong value. From t = 0, M rises from 1 and stays finite and positive up to
# the pole, so a grid of values that falls or is not finite marks t past it.
function _check_mgf_domain(gt, r)
    _within_mgf_domain(gt, -float(r)) || throw(
        DomainError(
            r,
            "the moment generating function of the generation time is " *
                "infinite at -r, so the epidemic cannot decline this fast; " *
                "R is 0 here"
        )
    )
    return nothing
end

function _within_mgf_domain(gt, t)
    t <= 0 && return true
    last = one(t)
    for s in range(zero(t), t; length = 65)[2:end]
        m = _mgf_or_nan(gt, s)
        isfinite(m) && m >= last || return false
        last = m
    end
    return true
end

# Some laws throw past the pole, such as a Gamma with a shape that is not a
# whole number, whose mgf there is a negative number to a fractional power.
function _mgf_or_nan(gt, t)
    return try
        float(mgf(gt, t))
    catch err
        err isa DomainError || rethrow()
        oftype(float(t), NaN)
    end
end

# A recurrence takes any number, such as one Reactant has traced; the `Real`
# method keeps it ahead of the closed form's. Inlined, as these pass on a
# recurrence: Enzyme's default mode refuses one holding constant masses
# beside a fitted coupling if the call is not inlined.
@inline function reproduction_number(
        method::GrowthRate{<:Recurrence}, r::Real
    )
    return CR.growth_gain(method.gt, r)
end
@inline function reproduction_number(
        method::GrowthRate{<:Recurrence}, r::Number
    )
    return CR.growth_gain(method.gt, r)
end

@doc raw"""
The growth rate at which a renewal process with reproduction number `R`
grows, the inverse of `reproduction_number(method, r)`.

The closed form solves ``M(-r) = 1 / R`` for ``r``.
The root is bracketed within the domain of ``M`` and found on plain values;
one Newton step then carries the derivative for automatic differentiation.
`R` must be positive, and `R = 1` gives 0.
A GT with mass ``p_0`` at zero gives ``R < 1 / p_0`` for every ``r``, so a
larger `R` is a `DomainError`.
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
    R > 0 || throw(DomainError(R, "R must be positive"))
    # The root on plain values, then one Newton step on the differentiated
    # ones: the step leaves the value unchanged, and by the implicit function
    # theorem its derivative is that of the root.
    r0, slope = nondifferentiable(
        R -> _euler_lotka_root(_plain_gt(gt), R)
    )(R)
    return r0 - (log(mgf(gt, -r0)) + log(R)) / slope
end

# The root of g(r) = log M(-r) + log R, which falls with r, bracketed inside
# the domain of the mgf, and the slope g'(r) there.
function _euler_lotka_root(gt, R)
    g(r) = log(mgf(gt, -r)) + log(R)
    R == 1 && return zero(float(R)), _euler_lotka_slope(gt, zero(float(R)))
    step = max(abs(R - 1) / mean(gt), eps(typeof(float(R))))
    lo, hi = R > 1 ? _bracket_above(g, step) : _bracket_below(gt, g, step)
    r = find_zero(g, (lo, hi), A42())
    return r, _euler_lotka_slope(gt, r)
end

# R > 1: g(0) > 0, and g falls as r grows, so double r until g < 0.
# Some mgfs give NaN far out, such as that of a Uniform; step back from there.
function _bracket_above(g, step)
    lo, hi = zero(step), step
    for _ in 1:200
        ghi = g(hi)
        if isnan(ghi)
            hi - lo > 4 * eps(hi) || break
            hi = (lo + hi) / 2
        elseif ghi < 0
            return lo, hi
        else
            lo, hi = hi, 2hi
        end
    end
    throw(
        DomainError(
            hi,
            "no growth rate gives this R: the generation time has too much " *
                "mass at zero"
        )
    )
end

# R < 1: g(0) < 0, and g rises as r falls, until the pole of the mgf; search
# down within the domain. The doubling reads g alone, and the domain check,
# which costs many mgf calls, is made once on a candidate end: it covers
# every t nearer zero, so the bracket it returns lies in the domain.
function _bracket_below(gt, g, step)
    # `inside` is the largest t = -r seen with g(-t) <= 0 and M rising to it.
    inside, t = zero(step), step
    for _ in 1:200
        gt_ = _g_or_nan(g, -t)
        if isfinite(gt_) && gt_ <= 0 && _rising(gt, inside, t)
            inside, t = t, 2t
        elseif isfinite(gt_) && _within_mgf_domain(gt, t)
            return -t, -inside
        elseif t - inside > eps(t) * 4
            # Past the pole: step back towards the last value inside it.
            t = (inside + t) / 2
        else
            break
        end
    end
    throw(
        DomainError(
            -inside,
            "no growth rate gives this R: it is below what the moment " *
                "generating function of the generation time reaches"
        )
    )
end

# M rises from a to b on a coarse grid. Past the pole, a mgf whose formula
# still evaluates falls from infinity, so a step that lands past it is caught
# before the doubling goes on from there.
function _rising(gt, a, b)
    last = _mgf_or_nan(gt, a)
    for s in range(a, b; length = 9)[2:end]
        m = _mgf_or_nan(gt, s)
        isfinite(m) && m >= last || return false
        last = m
    end
    return true
end

# g, or NaN where the mgf throws past its pole.
function _g_or_nan(g, r)
    return try
        float(g(r))
    catch err
        err isa DomainError || rethrow()
        oftype(float(r), NaN)
    end
end

# Whether the mgf has its derivative, the mean, at zero.
function _smooth_at_zero(gt)
    slope = derivative(t -> mgf(gt, t), 0.0)
    return isfinite(slope) && isapprox(slope, mean(gt); rtol = sqrt(eps()))
end

# g'(r) = -(log M)'(-r), exactly, on plain values: a difference step would
# depend on the time unit and cross the pole of a mgf close to it. At r = 0
# it is minus the mean, which some mgf formulas cannot give there.
function _euler_lotka_slope(gt, r)
    iszero(r) && return -float(mean(gt))
    return -derivative(t -> log(mgf(gt, t)), -float(r))
end

@inline function growth_rate(method::GrowthRate{<:Recurrence}, R::Real)
    return CR.growth(method.gt, R).rate
end
@inline function growth_rate(method::GrowthRate{<:Recurrence}, R::Number)
    return CR.growth(method.gt, R).rate
end

function growth_rate(method::GrowthRate, R::AbstractArray)
    return map(Ri -> growth_rate(method, Ri), R)
end
