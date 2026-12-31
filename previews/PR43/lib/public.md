# Public API — ReproductionNumber.jl

    ReproductionNumber

Turn growth rates, case counts, compartmental models and offspring data into
reproduction numbers.

# Examples

```julia
using ReproductionNumber
```

## `Case`

The case reproduction number, from daily incidence and a generation time
(GT).

With ``w`` the daily GT masses on lags ``1, \dots, L``, the infection
pressure at time ``t`` is ``\Lambda_t = \sum_{l} w_l I_{t-l}``, and a case at
time ``t`` was infected by a case at time ``s`` with probability
``w_{t-s} / \Lambda_t``.
Summing over the cases each one could have infected gives the case
reproduction number of a case at time ``s``,

```math
R_s = \sum_{l=1}^{L} w_l \frac{I_{s+l}}{\Lambda_{s+l}},
```

the same for every case at ``s``.
A time with cases but no possible infector (``\Lambda_t = 0``) adds nothing.
ComposableRecurrences computes both sums: ``\Lambda`` forward in time, and
``R`` as the same pressure run backward in time.
With strata mixed by a `coupling` matrix ``K``, a case in stratum ``i`` at
``t`` was infected from stratum ``j`` with weight ``K_{ij}``, so the backward
sum mixes by ``K^\top``:
``R_{s,j} = \sum_i K_{ij} \sum_l w_l I_{s+l,i} / \Lambda_{s+l,i}``.
The kernel must be shared by all strata and constant over time, the
coupling a constant matrix, and the recurrence must have no modifiers.
Cases near the end have few later cases to count, so their R is biased
down.

`Case(gt; max_delay, cutoff, kwargs...)` passes other keywords to its
`Recurrence`.
`max_delay` and `cutoff` set the GT discretisation, and a GT law needs the
same methods, as for [`Incidence`](@ref ReproductionNumber.Incidence).
A continuous `gt` needs `using CensoredDistributions` first.
`Case(masses)` takes the daily GT masses on lags 1, 2, … directly, with no
same-day share.
ComposableRecurrences' `delay_masses` starts at lag 0, so pass the GT law
rather than its output.
`Case(r)` uses a built ComposableRecurrences `Recurrence` `r` as it is.
The `recurrence` field holds the renewal recurrence.

A line list becomes daily incidence by counting the onsets on each day:

```julia
incidence = [count(==(t), onsets) for t in first_day:last_day]
```

# Examples

```jldoctest
julia> using ReproductionNumber

julia> using ReproductionNumber: Case

julia> m = Case([0.5, 0.5]);

julia> reproduction_number(m, [1.0, 1.0, 1.0]; history = [0.0, 0.0])
3-element Vector{Float64}:
 1.5
 0.5
 0.0
```

# References

Wallinga J, Teunis P (2004). Different epidemic curves for severe acute
respiratory syndrome reveal similar impacts of control measures.
*American Journal of Epidemiology* 160(6), 509–516.

## `Generations`

R by generation, from a transmission tree.

``R_g`` is the mean number of infectees of the cases in generation ``g``.
Open cases, whose contacts were cut off by a stopping rule, are left out,
and so is a generation with no other cases, such as the last, censored
generation.

# Examples

```jldoctest
julia> using ReproductionNumber

julia> using ReproductionNumber: Generations

julia> cases = (; id = 1:6, parent = [0, 1, 1, 2, 2, 3],
           generation = [0, 1, 1, 2, 2, 2], birth_time = [0.0, 4, 5, 8, 9, 10],
           open = [false, false, false, true, true, true]);

julia> reproduction_number(Generations(), (; individuals = cases, children = (;)))
2-element Vector{Float64}:
 2.0
 1.5
```

## `GrowthRate`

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

## `Incidence`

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

## `InfectionNoise`

The noise of a day's infections around their expected number, as Adrian
Lison's EpiSewer writes it.

`InfectionNoise(; dist, overdispersion, cv_cap, cv_sharpness)` is a callable
from the expected number ``\mu`` to the law of the day's infections, for the
`noise` of a [`RenewalSeries`](@ref).
The law has mean ``\mu`` and standard deviation ``\sigma``, from a
coefficient of variation that falls as ``\mu`` grows, as a negative binomial's
does:

```math
c = \sqrt{1 / \mu + \xi^2}, \qquad
c' = u - \frac{1}{k} \log\left(1 + e^{k (u - c)}\right), \qquad
\sigma = c' \mu,
```

with ``\xi`` the `overdispersion`, so the variance is
``\mu (1 + \mu \xi^2)`` before the cap, and ``\xi = 0`` leaves the Poisson
variance.
Inside a [`RenewalSeries`](@ref) the overdispersion may differ by day: one
per day, or places by days as `R`.
Such a noise has no law at ``\mu`` alone, as it needs the day.
The cap ``u``, `cv_cap`, keeps a small ``\mu`` from giving very wide draws,
and ``k``, `cv_sharpness`, sets how sharply it bends.
Where ``c' \le 0``, as for ``\xi = 0`` and ``\mu`` in the millions, the
uncapped ``c`` is used; `cv_cap = Inf` turns the cap off.
[`infection_sd`](@ref) gives ``\sigma`` on its own.

`dist` is the family matched to that mean and standard deviation:

  - `Normal`, the default, as EpiSewer uses it, truncated below at 0, with
    its own density, as a Distributions `Truncated` is slower to
    differentiate when many are scored.
    ``\mu`` is the mean before the truncation, so the mean of a day is a
    little above it: up to 2.8% at the cap, where ``\mu / \sigma = 2``.
  - `LogNormal` and `Gamma`, which are positive and have mean ``\mu``.

An expected number that is zero, negative or not finite gives no law, and a
[`RenewalSeries`](@ref) scores it `-Inf`.

A noise written by hand with `truncated(d, 0, Inf)` has NaN gradients, as
Distributions differentiates its cdf at `Inf`; write `truncated(d; lower = 0)`
or EpiAwareADTools' `truncated_ad_safe` instead.

# Examples

```jldoctest
julia> using ReproductionNumber, Distributions

julia> using ReproductionNumber: InfectionNoise, infection_sd

julia> noise = InfectionNoise(; overdispersion = 0.1, cv_cap = Inf);

julia> infection_sd(noise, 100.0) ≈ sqrt(100 * (1 + 100 * 0.1^2))
true

julia> mean(InfectionNoise(; dist = Gamma)(100.0)) ≈ 100
true
```

## `Instantaneous`

The instantaneous reproduction number Rt, with its conjugate Gamma posterior.

The total infectiousness at time ``t`` is

```math
\Lambda_t = \sum_{l=1}^{L} w_l I_{t-l},
```

where ``w`` are the daily generation time (GT) masses on ``L`` lags.
With a `Gamma(a, b)` prior (shape, scale) on Rt, the posterior from the
`window` days ending at ``t`` is

```math
R_t \mid I \sim \mathrm{Gamma}\left(
    a + \sum_{s} I_s,\;
    \left(\frac{1}{b} + \sum_{s} \Lambda_s\right)^{-1}
\right),
\qquad s = \max(1, t - \mathrm{window} + 1), \dots, t.
```

The default `window = 1` uses each day alone; a wider window pools days.
Early times use the days available.
With a window of 1 and few cases a day, the default prior `Gamma(1, 5)`
(mean 5) pulls a low Rt upwards; pass another, such as
`prior = Gamma(1.0, 1.0)`, or widen the window.
ComposableRecurrences computes ``\Lambda``, so
`Instantaneous(gt; window, prior, max_delay, cutoff, kwargs...)` passes other
keywords to its `Recurrence`.
`max_delay` and `cutoff` set the GT discretisation, and a GT law needs the
same methods, as for [`Incidence`](@ref ReproductionNumber.Incidence).
ComposableRecurrences' CensoredDistributions extension does the
discretisation, so load `using CensoredDistributions` first.
`Instantaneous(masses; window, prior)` takes the daily GT masses on lags 1,
2, … directly, with no same-day share.
ComposableRecurrences' `delay_masses` starts at lag 0, so pass the GT law
rather than its output.
`Instantaneous(r; window, prior)` uses a built ComposableRecurrences
`Recurrence` `r` as it is.
The `recurrence`, `window` and `prior` fields hold these choices.
The conjugate reproduction number tutorial in the ComposableRecurrences
docs builds the same posterior and checks its coverage.

# Examples

```jldoctest
julia> using ReproductionNumber, Distributions

julia> using ReproductionNumber: Instantaneous

julia> m = Instantaneous([0.2, 0.5, 0.3]; window = 3);

julia> post = reproduction_number(m, fill(10.0, 6); history = fill(10.0, 3));

julia> round.(mean.(post); digits = 3)
6-element Vector{Float64}:
 1.078
 1.04
 1.026
 1.026
 1.026
 1.026
```

# References

Cori A, Ferguson NM, Fraser C, Cauchemez S (2013). A new framework and
software to estimate time-varying reproduction numbers during epidemics.
*American Journal of Epidemiology* 178(9), 1505–1512.

## `NextGeneration`

R0 from the next-generation matrix of a compartmental model.

For a model with infected compartments, ``F`` holds the rates of new
infections into them and ``V`` the transitions between and out of them.
R0 is the spectral radius of the next-generation matrix,

```math
R_0 = \rho\left(F V^{-1}\right),
```

the dominant eigenvalue, which is real for a non-negative ``F V^{-1}``.
The `V` field holds ``V``.

The eigenvalue is found on plain values, then evaluated as
``u^\top F v / u^\top V v`` with the dominant eigenvectors ``u`` and ``v``
of ``F v = \lambda V v`` held fixed, as in
[`next_generation_eigen`](@ref ReproductionNumber.next_generation_eigen).
This gives its exact derivative on every AD backend without differentiating
an eigensolver.

`NextGeneration(m)` takes a LoweredDistributions lowering `m` of the
infectious period, such as `lower(Gamma(3.0, 4 / 3))`, whose stages are the
infected compartments, with ``V = -S^\top`` for its subgenerator ``S``,
since ``S_{ij}`` is the rate from stage ``i`` to stage ``j``.
A `PiecewiseCTMC`, whose rates change with the time since infection, has no
one ``V``; its ``V^{-1}`` is the transpose of the expected time in each
stage, ``\int_0^\infty P(t)\,dt`` over the transient stages.

# Examples

```jldoctest
julia> using ReproductionNumber

julia> using ReproductionNumber: NextGeneration

julia> β, σ, γ = 0.5, 0.2, 0.25;

julia> F = [0.0 β; 0.0 0.0];

julia> V = [σ 0.0; -σ γ];

julia> reproduction_number(NextGeneration(V), F) ≈ β / γ
true
```

## `Offspring`

R from an offspring law.

The reproduction number is the mean of the offspring law,

```math
R = \mathbb{E}[Z],
```

where ``Z`` is the number of secondary cases of one case.
The law can come from anywhere: fitted upstream, taken from the literature,
or built with another transform.

# Examples

```jldoctest
julia> using ReproductionNumber, Distributions

julia> using ReproductionNumber: Offspring

julia> R, k = 2.0, 0.5;

julia> reproduction_number(Offspring(), NegativeBinomial(k, k / (k + R)))
2.0
```

## `RenewalSeries`

The law of an infection series that varies at random around what the
renewal equation expects from the days before.

`RenewalSeries(generation, R; history, noise)` is a distribution over the
days of `R`, a vector for one place or a matrix with one row per place and
one column per day.
Each day's infections ``I_t`` are drawn as

```math
I_t \sim \mathrm{noise}(\mu_t), \qquad
\mu_t = R_t \left(w_0 I_t + \sum_{l=1}^{L} w_l I_{t-l}\right),
```

where ``w`` are the daily generation time (GT) masses, ``w_0`` the share on
the day of infection, and ``I_{t-l}`` before the first day come from
`history`.
The same-day term, ComposableRecurrences' `same_day`, is solved for, as its
`Recurrence` solves it, so ``\mu_t = R_t q_t / (1 - R_t w_0)``, with ``q_t``
the sum over the earlier days.
With a `coupling` that mixes places, ``q_t`` is mixed by it, and the
same-day term is solved as a linear system for each day.

`logpdf` scores a whole series at once: the expected values come from one
ComposableRecurrences `pressure` call on the series itself, through the law's
`recurrence` over the earlier days.
`rand` draws a day at a time.
`d(z)` gives the series whose standard normal scores are `z`, one per day
and place in the shape of `R`, as a model draws them with
`z ~ product_distribution(Fill(Normal(), n))`.
It needs a continuous noise, and takes a same-day share only without a
`coupling`.
It is the form to try when a fit of the infections mixes badly, or for tools
that want independent inputs; each step costs more, so it is not faster.

# Arguments

  - `generation`: the GT, as [`Incidence`](@ref) takes it: a distribution,
    the daily masses on lags 1, 2, …, or a built ComposableRecurrences
    `Recurrence` without modifiers.
  - `R`: the reproduction number, a vector over days or a matrix of places
    by days.

# Keyword Arguments

  - `history`: the infections before the first day, which are known and not
    drawn: at least the GT's number of lags, with one row per place, or one
    number for the same count on each of those days.
  - `noise`: any callable from the expected number ``\mu`` to a
    distribution, such as [`InfectionNoise`](@ref), EpiSewer's, or
    `μ -> Poisson(μ)`.
    A struct with a call method suits Enzyme better than a closure.
    A `NegativeBinomial` suits observed counts.
  - `max_delay` and `cutoff`: how a GT distribution is discretised, as for
    [`Incidence`](@ref).
  - `coupling`: how places mix, a matrix, as ComposableRecurrences'
    `Recurrence` takes it.
  - `same_day`: the share on the day of infection, for GT masses given on
    lags 1, 2, …; a GT distribution brings its own.
  - `add`: expected infections from outside, such as imports, added to each
    day's expected value before the noise, as ComposableRecurrences' `add`
    joins before its modifiers: one number, one per day, or places by days.
    With a same-day share they are solved with the rest, so
    ``\mu_t = (R_t q_t + a_t) / (1 - R_t w_0)``.

A day where ``R_t w_0 \ge 1``, or a mixed system that cannot be solved, has
no finite expected value, and `logpdf` is `-Inf` there.
A series with `missing` days is an error, as each day feeds every later
expectation.
For a forecast, pass the future `R` and the last fitted days as `history`.
Under Enzyme's reverse mode, `R` and `history` both read from untyped
globals, with the GT differentiated, raise Enzyme's runtime activity error;
pass either as an argument, or turn on runtime activity.

# Examples

```jldoctest
julia> using ReproductionNumber, Distributions

julia> using ReproductionNumber: RenewalSeries

julia> d = RenewalSeries([0.5, 0.5], [1.0, 1.0]; history = [10.0, 10.0],
           noise = Poisson);

julia> logpdf(d, [10, 10]) ≈ 2 * logpdf(Poisson(10.0), 10)
true
```

## `ReproductionMethod`

Supertype of every reproduction number method.

A concrete method holds only what its method needs, and selects the method
through dispatch on [`reproduction_number`](@ref).

## `controlled`

The offspring law under control, where each transmission survives an
intervention with probability `p`.

With a fixed `p`, each of the ``Z`` secondary cases of the offspring law
survives independently, so the controlled law is the compound

```math
Z_c = \sum_{i=1}^{Z} B_i, \qquad B_i \sim \mathrm{Bernoulli}(p),
```

with mean ``p R``.
ConvolvedDistributions builds it with `compound`, which gives its `pmf`,
`mean` and `pgf`.
A typical `p` is the share of transmission before isolation, from the
generation time and the time to isolation.

With a law for `p`, one ``p`` is drawn per case and shared by all of its
contacts, as for isolation at a per-case time.
The result is the ConvolvedDistributions mixture
`mixed(q -> compound(law, Bernoulli(q)), p)` of the fixed-`p` laws over `p`,
whose PGF is ``\mathbb{E}_p\left[G(1 - p + p s)\right]`` with ``G`` the
PGF of `law`.
A law for `p` with all its mass at one value, such as `Dirac`, gives the
fixed-`p` law.

# Arguments

  - `law`: the offspring law on the non-negative integers: any law with
    `mean`, `minimum`, `pdf` and an integer `eltype`; see [Laws](@ref laws).
  - `p`: the probability that a transmission survives the intervention, or
    a law for it on ``[0, 1]``; see [Laws](@ref laws).

# Examples

```jldoctest
julia> using ReproductionNumber, Distributions

julia> using ReproductionNumber: Offspring

julia> law = controlled(NegativeBinomial(0.5, 0.2), 0.3);

julia> reproduction_number(Offspring(), law) ≈ 0.3 * mean(NegativeBinomial(0.5, 0.2))
true

julia> mean(controlled(NegativeBinomial(0.5, 0.2), Beta(2.0, 4.0))) ≈ 2.0 / 6.0 * 2.0
true
```

## `end_of_outbreak`

The probability that an outbreak is over at time `at`: that no case after
`at` is infected by the cases so far.

With ``G`` the probability generating function (PGF) of the offspring law
and ``F`` the cumulative distribution function of the generation time,

```math
P(\text{over at } T) = \prod_{i} G\left(F(T - t_i)\right),
```

over the cases with onset times ``t_i``.
A case after ``T`` contributes ``G(0)``, the probability that it infects no
one, since none of its infectees can have been infected by ``T``.
For Poisson offspring with mean ``R`` this is
``\exp\left(-R \sum_i \left(1 - F(T - t_i)\right)\right)``.
The PGF comes from ConvolvedDistributions, and ``F`` from EpiAwareADTools'
`cdf_ad_safe`, so it is differentiable in the parameters of both laws.

# Arguments

  - `law`: the offspring law, with a `pgf`.
  - `gt`: the generation time.
  - `onsets`: the onset time of each case.

# Keyword Arguments

  - `at`: the time to evaluate at; a vector gives one probability per time.

# Examples

```jldoctest
julia> using ReproductionNumber, Distributions

julia> p = end_of_outbreak(Poisson(1.5), Gamma(2.5, 2.0), [0.0, 3.0, 5.0]; at = [10.0, 20.0]);

julia> round.(p; digits = 3)
2-element Vector{Float64}:
 0.344
 0.976
```

## `growth_rate`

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

## `infection_sd`

    infection_sd(noise, μ)

The standard deviation of a day's infections with expected number `μ`, under
`noise`, from the variance and cap of [`InfectionNoise`](@ref).

# Arguments

  - `noise`: an [`InfectionNoise`](@ref).
  - `μ`: the expected number of infections, above 0.

# Examples

```jldoctest
julia> using ReproductionNumber: InfectionNoise, infection_sd

julia> infection_sd(InfectionNoise(; cv_cap = Inf), 100.0) ≈ sqrt(200)
true
```

## `next_generation_eigen`

The dominant eigenvalue and eigenvectors of a next-generation matrix.

For new-infection rates ``F``, transitions ``V`` and a growth rate ``r``,
this is the dominant eigenvalue ``\lambda`` of ``K = F (rI + V)^{-1}`` with
its right eigenvector ``w`` and left eigenvector ``u``,
normalised so that ``\sum_i w_i = 1`` and ``u^\top w = 1``.
At ``r = 0``, ``\lambda`` is ``R_0``, ``w`` is the mix of new infections
across the infected stages, and ``u`` their reproductive values.

The derivatives of all three are exact on every AD backend.
The eigenproblem ``F x = \lambda (rI + V) x`` is solved on plain values.
The eigenvalue is then ``y^\top F x / y^\top (rI + V) x`` at the plain
left and right vectors ``y`` and ``x``, as for `reproduction_number`.
The eigenvectors take one Newton step on the eigen equations from the plain
solution, with the Jacobian held at its plain value.
The step leaves the values unchanged, and by the implicit function theorem
its derivative is that of the eigenvectors.
It needs only products of plain matrices with the inputs, not a solve
on differentiated matrices.

# Arguments

  - `F`: the new-infection rates into the infected stages.
  - `V`: the transitions between and out of the infected stages.

# Keyword Arguments

  - `r`: the growth rate, zero by default; it must be finite and above minus
    the slowest exit rate of the stages, the smallest real part of an
    eigenvalue of `V`, and may be negative for a declining epidemic.

# Examples

```jldoctest
julia> using ReproductionNumber

julia> β, σ, γ = 0.5, 0.2, 0.25;

julia> F = [0.0 β; 0.0 0.0]; V = [σ 0.0; -σ γ];

julia> λ, w, u = ReproductionNumber.next_generation_eigen(F, V);

julia> λ ≈ β / γ
true

julia> w ≈ [1.0, 0.0]
true
```

## `reproduction_number`

Reproduction number from `x` by `method`.

Every reproduction number in the package comes through this function.
Each method type adds its own methods.

The dimension rule matches ComposableRecurrences: a scalar maps to a scalar,
a vector is over time, and a matrix is strata (rows) by time (columns).
A method keeps the shape of `x` unless its docstring says otherwise.

An elementwise method implements only the scalar method.
The array method below lifts it to vectors and matrices, so no method writes
its own broadcasting.
A method that needs the whole series implements its vector and matrix
methods itself, and these take precedence over the lift.

# Arguments

  - `method`: the method, a subtype of [`ReproductionMethod`](@ref).
  - `x`: the data the method uses, as a scalar, a vector over time or a
    matrix of strata by time.

# Examples

```jldoctest
julia> using ReproductionNumber

julia> using ReproductionNumber: ReproductionMethod

julia> struct Double <: ReproductionMethod end

julia> ReproductionNumber.reproduction_number(::Double, x::Real) = 2x;

julia> reproduction_number(Double(), [1.0 2.0; 3.0 4.0])
2×2 Matrix{Float64}:
 2.0  4.0
 6.0  8.0
```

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

The Gamma posterior of Rt at each time, from `incidence`.

The output has the shape of `incidence`.
It does not compile under Reactant, as a Distributions `Gamma` cannot hold
traced numbers; the posterior is in closed form, so there is little to gain.

# Arguments

  - `method`: an [`Instantaneous`](@ref) method.
  - `incidence`: the incidence, a vector over time or a matrix of strata by
    time. It counts cases per unit of the GT's time, so a GT in days takes
    daily counts.

# Keyword Arguments

  - `history`: the incidence before the first time, padded with zeros or
    cut to the GT lags, with one row per stratum for a matrix `incidence`.
    A number is the same count on every one of those days, in every stratum.

# Examples

```jldoctest
julia> using ReproductionNumber, Distributions

julia> using ReproductionNumber: Instantaneous

julia> post = reproduction_number(
           Instantaneous([0.2, 0.5, 0.3]; window = 3), [10.0, 12, 14, 16];
           history = fill(10.0, 3)
       );

julia> round.(mean.(post); digits = 2)
4-element Vector{Float64}:
 1.08
 1.14
 1.21
 1.33
```

The case reproduction number at each time, from `incidence`.

The output has the shape of `incidence`.

# Arguments

  - `method`: a [`Case`](@ref) method.
  - `incidence`: the incidence, a vector over time or a matrix of strata by
    time.

# Keyword Arguments

  - `history`: the incidence before the first time, padded with zeros or
    cut to the GT lags, with one row per stratum for a matrix `incidence`.
    A number is the same count on every one of those days, in every stratum.
    These cases can be infectors but get no R of their own.

# Examples

```jldoctest
julia> using ReproductionNumber

julia> using ReproductionNumber: Case

julia> reproduction_number(
           Case([0.5, 0.5]), [10.0, 10.0, 10.0]; history = fill(10.0, 2)
       )
3-element Vector{Float64}:
 1.0
 0.5
 0.0
```

R0 as the dominant eigenvalue of ``F V^{-1}``.

A matrix `F` gives a scalar.
A vector of matrices, for transmission that varies over time, gives a
vector.

# Arguments

  - `method`: a [`NextGeneration`](@ref) method.
  - `F`: the new-infection rates into the infected compartments.

# Examples

```jldoctest
julia> using ReproductionNumber

julia> using ReproductionNumber: NextGeneration

julia> F = [1.0 0.5; 0.5 1.0];

julia> round(reproduction_number(NextGeneration([2.0 0.0; 0.0 1.0]), F); digits = 3)
1.183
```

R as the mean of the offspring law `law`.

# Arguments

  - `method`: an [`Offspring`](@ref) method.
  - `law`: the offspring law on the non-negative integers: any law with
    `mean`, `minimum` and an integer `eltype`; see [Laws](@ref laws).

# Examples

```jldoctest
julia> using ReproductionNumber, Distributions

julia> using ReproductionNumber: Offspring

julia> reproduction_number(Offspring(), NegativeBinomial(0.5, 0.25))
1.5
```

R by generation from the `individuals` table of `tree`, over the generations
that have closed cases.

# Arguments

  - `method`: a [`Generations`](@ref) method.
  - `tree`: a `(; individuals, children)` named tuple, or its `individuals`
    as rows or columns.

# Examples

```jldoctest
julia> using ReproductionNumber

julia> using ReproductionNumber: Generations

julia> cases = (; id = 1:3, parent = [0, 1, 1], generation = [0, 1, 1],
           birth_time = [0.0, 4, 5], open = [false, true, true]);

julia> reproduction_number(Generations(), (; individuals = cases, children = (;)))
1-element Vector{Float64}:
 2.0
```
