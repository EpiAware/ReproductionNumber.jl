@doc raw"""
The renewal forward map from Rt to expected incidence.

Incidence at time ``t`` is

```math
I_t = R_t \sum_{l=1}^{L} w_l I_{t-l},
```

where ``w`` are the daily generation time (GT) masses on ``L`` lags.
ComposableRecurrences runs the recurrence, so
`Incidence(gt; max_delay, cutoff, kwargs...)` passes other keywords to its
`Recurrence`, such as `coupling` to mix strata.
A `gt` distribution is discretised on daily lags up to `max_delay`, the
largest delay the kernel includes.
Without `max_delay`, a GT with a finite upper bound, such as a truncated one,
runs to that bound, and any other GT to its `1 - cutoff` quantile, with
`cutoff = 1e-3` by default.
`max_delay` sets the number of days, whatever the GT, and one that leaves
out more than `cutoff` of the GT mass raises an error.
`cutoff` bounds the GT mass past `max_delay`.
The GT mass on day 0 is kept as same-day transmission, ComposableRecurrences'
`same_day`: the cases a case infects on its own day join that day's
incidence.
Nothing is rescaled, so flat incidence has R = 1 up to the mass past
`max_delay`.
Cases in `history` are taken as they are, their own same-day infections
already among them; from the first day on, each day's cases add their own.
Cases from outside, such as imports, are passed as `add`, ComposableRecurrences'
add input, and join their day's incidence; an imported case infects others on
its own day too, through the same-day weight.
`history` may have any number of days: a shorter one than the kernel is
padded with zeros before its first day, and a longer one uses its last days.
A compiled ReverseDiff tape keeps the number of days it was recorded with.
A replay where those days leave out more than `cutoff` of the GT mass raises
an error that asks for `max_delay`, so pass one to compile a tape.
Inside a fit, set `max_delay` generously, since a parameter value that moves
mass past it raises an error.
ComposableRecurrences' CensoredDistributions extension does the
discretisation, so load `using CensoredDistributions` first.
A GT law needs `cdf`, `minimum`, `maximum` and a ComposableRecurrences
`delay_masses` method, and under AD a law that is not a Distributions type
also needs an `EpiAwareADTools.primal_distribution` method; see
[Laws](@ref laws).
`Incidence(masses)` takes the daily GT masses on lags 1, 2, … directly,
with no same-day share.
Their elements may be any `Number`, such as masses Reactant has traced.
ComposableRecurrences' `delay_masses` starts at lag 0, so pass the GT law
rather than its output.
`Incidence(r)` uses a built ComposableRecurrences `Recurrence` `r` as it is,
such as a model's own renewal with its coupling and modifiers.

`population = N` adds susceptible depletion, so incidence is drawn from the
susceptibles ``S`` left of a population ``N``.
The default form, `depletion = ComposableRecurrences.Hazard()`, takes the
renewal's infection pressure as a hazard on the susceptibles,

```math
I_t = S_{t-1} \left(1 - e^{-R_t \Lambda_t / N}\right), \qquad
S_t = S_{t-1} - I_t, \qquad \Lambda_t = \sum_{l=1}^{L} w_l I_{t-l}.
```

EpiNow2 scales the renewal by the share of susceptibles left, with a floor,
which is `depletion = ComposableRecurrences.Floor()`:
``I_t = \max(S_{t-1} / N, 10^{-6}) R_t \Lambda_t``.
`susceptible` sets the susceptibles at the start, `N` by default.
`population` and `susceptible` are a number, or a vector with one per
stratum.
`depletion` and `susceptible` without `population` raise an error.
The depletion acts after any `modifiers` passed through.

This is the forward map.
[`Instantaneous`](@ref ReproductionNumber.Instantaneous) and
[`Case`](@ref ReproductionNumber.Case) estimate Rt from incidence.

# Examples

```jldoctest
julia> using ReproductionNumber

julia> using ReproductionNumber: Incidence

julia> m = Incidence([0.2, 0.5, 0.3]);

julia> reproduction_number(m, fill(1.0, 4); history = fill(10.0, 3))
4-element Vector{Float64}:
 10.0
 10.0
 10.0
 10.0
```
"""
struct Incidence{R <: Recurrence} <: ReproductionMethod
    "The renewal recurrence over the GT."
    recurrence::R
    function Incidence(
            gt; population = nothing, depletion = nothing,
            susceptible = nothing, max_delay = nothing, cutoff = 1.0e-3,
            kwargs...
        )
        modifiers = _depletion_modifiers(
            population, depletion, susceptible, kwargs
        )
        recurrence = _gt_recurrence(gt; max_delay, cutoff, modifiers...)
        return new{typeof(recurrence)}(recurrence)
    end
end

# The `Recurrence` keywords with susceptible depletion added after any
# modifiers passed through.
function _depletion_modifiers(population, depletion, susceptible, kwargs)
    if population === nothing
        depletion === nothing && susceptible === nothing && return kwargs
        throw(
            ArgumentError(
                "`depletion` and `susceptible` need a `population`"
            )
        )
    end
    pools = (S = _per_stratum(susceptible),)
    form = something(depletion, CR.Hazard())
    pool = CR.Depletion(_per_stratum(population), form; pools)
    modifiers = (get(kwargs, :modifiers, ())..., pool)
    return (; kwargs..., modifiers)
end

_per_stratum(x) = x
_per_stratum(x::AbstractVector) = CR.PerStratum(x)

@doc raw"""
Expected incidence from `Rt` through the renewal recurrence of `method`.

The output has the shape of `Rt`.

# Arguments

  - `method`: an [`Incidence`](@ref) method.
  - `Rt`: the reproduction number, a vector over time for one place, or a
    matrix with one row per place and one column per day.
    A vector always runs as one place, so give several places as a matrix:
    for 2 places over 28 days, `Rt` is 2 × 28, such as
    `permutedims(hcat(R1, R2))` for two vectors `R1` and `R2` of 28 days.
    The vector `vcat(R1, R2)` would run as 56 days of one place.

# Keyword Arguments

  - `history`: the seeding incidence, padded with zeros or cut to the GT lags,
    with one row per stratum for a matrix `Rt`. A number is the same count
    on every one of those days, in every stratum.
  - `seed`: in place of `history`, the incidence on the last seeding day, a
    number or one per stratum. The history before it grows at the rate the
    first `Rt` implies for the recurrence, as an epidemic already growing
    would.
  - `add`: the cases added from outside on each day, such as imports, or
    `nothing`: a number, a vector over time, a strata × time matrix or a
    `PerStratum` of one value per stratum, as ComposableRecurrences' `add`
    takes. They are part of the output and infect others from their own day.

The output starts on the first day of `Rt`, so a `seed` leaves out the days
before it.
Where those days are needed too, such as before a reporting delay, build the
same history with ComposableRecurrences and pass it as `history`:

```julia
import ComposableRecurrences as CR
r = method.recurrence
history = CR.exponential_history(
    seed, CR.growth(r, first(Rt)).rate, CR.nlags(r)
)
incidence = vcat(history, reproduction_number(method, Rt; history))
```

For a matrix `Rt`, take the rate at `CR.PerStratum(Rt[:, 1])` and join the
days with `hcat`.

# Examples

```jldoctest
julia> using ReproductionNumber

julia> using ReproductionNumber: Incidence

julia> reproduction_number(
           Incidence([0.2, 0.5, 0.3]), fill(1.0, 3); history = fill(10.0, 3)
       )
3-element Vector{Float64}:
 10.0
 10.0
 10.0
```
"""
@inline function reproduction_number(
        method::Incidence, Rt::AbstractVecOrMat; history = nothing,
        seed = nothing, add = nothing
    )
    # A thin inlined method, so Enzyme sees where a caller's arrays come
    # from, such as an untyped global; the work is in the function it calls.
    return _incidence(method, Rt, history, seed, add)
end

function _incidence(method, Rt, history, seed, add)
    h = _incidence_history(method.recurrence, Rt, history, seed)
    h = _full_history(method.recurrence, h, Rt)
    return method.recurrence(Rt; history = h, add = add)
end

# The history a call runs on: `history` as given, or from `seed` the
# geometric history ``h_l = I_0 e^{\rho (l - L)}`` over the ``L`` lags of the
# kernel, at the growth rate ``\rho`` of the first step.
function _incidence_history(r, Rt, history, seed)
    if seed === nothing
        history === nothing &&
            throw(ArgumentError("give the incidence `history` or a `seed`"))
        return history
    end
    history === nothing || throw(
        ArgumentError("give the incidence `history` or a `seed`, not both")
    )
    nondifferentiable(_check_first_gain)(Rt)
    (; rate) = CR.growth(r, _first_gain(Rt))
    I0 = _per_stratum(seed, Rt)
    return CR.exponential_history(I0, rate, CR.nlags(r))
end

# One seed for several strata seeds each of them.
_per_stratum(seed::Real, Rt::AbstractMatrix) = fill(seed, size(Rt, 1))
_per_stratum(seed, Rt) = seed

# The seeded history grows at the rate of the first Rt, which needs to be
# positive in every stratum.
function _check_first_gain(Rt)
    first_Rt = Rt isa AbstractVector ? first(Rt) : minimum(view(Rt, :, 1))
    first_Rt > 0 || throw(
        ArgumentError(
            "a `seed` grows the history at the rate of the first Rt, so " *
                "it needs a positive first Rt in every stratum, got " *
                "$(first_Rt); give the incidence `history` instead"
        )
    )
    return nothing
end

_first_gain(Rt::AbstractVector) = first(Rt)
_first_gain(Rt::AbstractMatrix) = CR.PerStratum(Rt[:, 1])
