# Public API — ReproductionNumber.jl

    ReproductionNumber

Reproduction numbers from growth rates, incidence, compartmental models and
offspring data.

# Examples

```julia
using ReproductionNumber
```

## `Attribution`

How infections are attributed to strata: to the stratum that causes them,
[`ByCause`](@ref), or where they happen, [`ByPlace`](@ref).

A new attribution is a subtype with a [`transmission`](@ref) method.

## `ByCause`

Attribute infections to the stratum that causes them; see
[`transmission`](@ref).

## `ByPlace`

Attribute infections to the stratum where they happen; see
[`transmission`](@ref).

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
           generation = [0, 1, 1, 2, 2, 2], infection_time = [0.0, 4, 5, 8, 9, 10],
           open = [false, false, false, true, true, true]);

julia> reproduction_number(Generations(), (; cases, contacts = (;)))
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

## `Implied`

R worked out from the infections a fitted model returns.

A renewal model with several strata, or with depletion, has R as a
parameter, but the R its infections carry can differ from it.
`Implied` works R out from those infections and the model's own
`Recurrence`, never by rebuilding it from the parameters:

```math
R_j(t) = \frac{\sum_{s \in W} C_j(s)}{\sum_{s \in W} p_j(s)},
```

where ``C_j`` are the infections stratum ``j`` causes, ``p_j`` its
pressure and ``W`` the `window` days ending at ``t``; see
[`transmission`](@ref).
It is the effective R: depletion stays in.
Strata combined with `groups` sum both before dividing, which gives the R
that a renewal fitted to the group's summed infections gives.
A window with no pressure gives `NaN`.

`Implied(r; window, by)` takes the model's `Recurrence` `r`; a
generation-time law or daily masses also work, as for
[`Instantaneous`](@ref ReproductionNumber.Instantaneous), with the same
`max_delay` and `cutoff`.
`by = ByCause()`, the default, gives the infections each stratum causes,
and `by = ByPlace()` the infections in each stratum over the pressure
reaching it; with a raw contact matrix they differ when combined, as
[`transmission`](@ref) explains.
R combined over strata is an average over who is infectious now, not the
dominant eigenvalue of the next-generation matrix, which
[`NextGeneration`](@ref ReproductionNumber.NextGeneration) gives.
`Instantaneous` is for observed counts and adds the uncertainty of a count;
`Implied` is for infections a model has already drawn, so it adds none.
On posterior draws, work R out draw by draw, so strata stay correlated.
The `recurrence`, `window` and `by` fields hold these choices.

# Examples

```jldoctest
julia> using ReproductionNumber

julia> using ReproductionNumber: Implied, Incidence

julia> w = [0.2, 0.5, 0.3];

julia> I = reproduction_number(Incidence(w), fill(1.5, 10); history = ones(3));

julia> R = reproduction_number(Implied(w; window = 7), I; history = ones(3));

julia> round.(R[[1, 10]]; digits = 3)
2-element Vector{Float64}:
 1.5
 1.5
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
A GT law needs `cdf`, `maximum` and a ComposableRecurrences `delay_masses`
method, and under AD a law that is not a Distributions type also needs an
`EpiAwareADTools.primal_distribution` method; see [Laws](@ref laws).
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

## `ReproductionMethod`

Supertype of every reproduction number method.

A concrete method holds only what its method needs, and selects the method
through dispatch on [`reproduction_number`](@ref).

## `Transmission`

Infections and the infection pressure that led to them, over strata and
time.

R is always infections divided by the pressure that led to them, so the
methods that work R out of a series share three pieces:
[`transmission`](@ref) builds a `Transmission` from a model,
[`combine`](@ref) sums it over strata and days, and
`reproduction_number(t::Transmission)` divides.
A model that is not a ComposableRecurrences `Recurrence` can build a
`Transmission` from its own infections and pressure.

# Arguments

  - `infections`: the infections, a vector over time or a matrix of strata
    by time.
  - `pressure`: the pressure that led to them, of the same shape.

# Examples

```jldoctest
julia> using ReproductionNumber

julia> using ReproductionNumber: Transmission

julia> t = Transmission([2.0 3.0; 1.0 1.0], [1.0 2.0; 2.0 0.0]);

julia> reproduction_number(t)
2×2 Matrix{Float64}:
 2.0    1.5
 0.5  NaN
```

## `case_share`

The smallest share of cases that causes the `top` share of transmission.

This is the inverse of [`transmission_share`](@ref): one gives the share of
transmission from a share of cases, the other the share of cases behind a
share of transmission, so
`transmission_share(law; top = case_share(law; top = q)) ≈ q`.

# Arguments

  - `law`: the offspring law, any law with `mean` and `pdf`, or a
    `(; cases, contacts)` tree; see [Laws](@ref laws).

# Keyword Arguments

  - `top`: the share of transmission, between 0 and 1.

# Examples

```jldoctest
julia> using ReproductionNumber, Distributions

julia> law = NegativeBinomial(0.16, 0.16 / 2.66);

julia> case_share(law; top = transmission_share(law; top = 0.2)) ≈ 0.2
true
```

## `chain_summary`

The size, number of generations, duration and extinction of one transmission
chain.

`size` is the number of cases, `generations` the number of generations,
`duration` the time from the first to the last infection, and `extinct` is
true when no case is open, so the chain ended on its own.

# Arguments

  - `tree`: a `(; cases, contacts)` named tuple, its `cases` rows or columns.

# Examples

```jldoctest
julia> using ReproductionNumber

julia> cases = (; id = 1:3, parent = [0, 1, 1], generation = [0, 1, 1],
           infection_time = [0.0, 4.0, 6.5], open = [false, false, false]);

julia> chain_summary((; cases, contacts = (;)))
(size = 3, generations = 2, duration = 6.5, extinct = true)
```

## `cluster_share`

The share of clusters whose size exceeds `size`.

A cluster is a transmission chain: an index case, whose parent is not a
case in the tree, and all the cases descended from it.
One tree can hold several clusters, and a vector of trees pools the
clusters of all of them.
A cluster with open cases counts at its size so far, so for an outbreak
still growing the share is a lower bound.

# Arguments

  - `trees`: a `(; cases, contacts)` tree, or a vector of them.

# Keyword Arguments

  - `size`: the cluster size to exceed.

# Examples

```jldoctest
julia> using ReproductionNumber

julia> cases = (; id = 1:6, parent = [0, 1, 1, 0, 0, 5],
           generation = [0, 1, 1, 0, 0, 1], infection_time = [0.0, 3, 4, 1, 2, 6],
           open = falses(6));

julia> cluster_share((; cases, contacts = (;)); size = 1)
0.6666666666666666
```

## `combine`

Sum a [`Transmission`](@ref) over groups of strata and over days.

Infections and pressure are summed separately, so the R of a group is the
R that a renewal fitted to its summed infections gives, and the R over a
window is the pressure-weighted mean of the daily R.

# Arguments

  - `t`: a [`Transmission`](@ref).

# Keyword Arguments

  - `groups`: `nothing` to keep the strata, a label per stratum, or a
    groups × strata matrix of weights for groups that overlap or are
    weighted; see [`group_weights`](@ref).
    With labels, the rows follow the order in which they first appear.
  - `window`: the number of days, ending at each day, to sum over; `1` by
    default.

# Examples

```jldoctest
julia> using ReproductionNumber

julia> using ReproductionNumber: Transmission, combine

julia> t = Transmission([2.0 3.0; 1.0 1.0], [1.0 2.0; 2.0 2.0]);

julia> reproduction_number(combine(t; groups = [1, 1]))
1×2 Matrix{Float64}:
 1.0  1.0
```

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

## `extinction_probability`

The probability that a branching process with offspring law `law` has died
out by generation `generations`, from one initial case.

With ``G`` the probability generating function (PGF) of the offspring law,

```math
q_g = G(q_{g-1}), \qquad q_0 = 0,
```

and ``q_g`` tends to the extinction probability as ``g`` grows.
ComposableRecurrences iterates the PGF, with ConvolvedDistributions' `pgf`.
Any law with a `pgf` works, including a [`controlled`](@ref) law.

The map holds the law, so ComposableRecurrences differentiates the iteration
by plain AD rather than its own rule, and says so once per session.

# Arguments

  - `law`: the offspring law on the non-negative integers: any law with
    `pgf`, `minimum` and an integer `eltype`; see [Laws](@ref laws).

# Keyword Arguments

  - `generations`: the number of generations to iterate.

# Examples

```julia
using ReproductionNumber, Distributions
R, k = 2.0, 0.5
extinction_probability(NegativeBinomial(k, k / (k + R)); generations = 50)
# 0.640
```

## `extinction_share`

The share of outbreaks that went extinct: that ended with no open case.

# Arguments

  - `trees`: a vector of `(; cases, contacts)` named tuples.

# Examples

```jldoctest
julia> using ReproductionNumber

julia> tree(open) = (; cases = (; id = 1:2, parent = [0, 1], generation = [0, 1],
           infection_time = [0.0, 5.0], open = [false, open]), contacts = (;));

julia> extinction_share([tree(false), tree(true), tree(false)])
0.6666666666666666
```

## `group_weights`

The groups × strata matrix of weights that `groups` stands for.

A matrix is used as it is.
A vector holds a label per stratum, and gives a row of ones and zeros for
each label, in the order the labels first appear.
A type of your own can add a method.

# Arguments

  - `groups`: the groups.
  - `n`: the number of strata.

# Examples

```jldoctest
julia> using ReproductionNumber: group_weights

julia> group_weights(["b", "a", "b"], 3)
2×3 Matrix{Float64}:
 1.0  0.0  1.0
 0.0  1.0  0.0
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

Expected incidence from `Rt` through the renewal recurrence of `method`.

The output has the shape of `Rt`.

# Arguments

  - `method`: an [`Incidence`](@ref) method.
  - `Rt`: the reproduction number, a vector over time or a matrix of strata
    by time.

# Keyword Arguments

  - `history`: the seeding incidence, padded with zeros or cut to the GT lags,
    with one row per stratum for a matrix `Rt`.
  - `seed`: in place of `history`, the incidence on the last seeding day, a
    number or one per stratum. The history before it grows at the rate the
    first `Rt` implies for the recurrence, as an epidemic already growing
    would.
  - `add`: the cases added from outside on each day, such as imports, or
    `nothing`: a number, a vector over time, a strata × time matrix or a
    `PerStratum` of one value per stratum, as ComposableRecurrences' `add`
    takes. They are part of the output and infect others from their own day.

The Gamma posterior of Rt at each time, from `incidence`.

The output has the shape of `incidence`.

# Arguments

  - `method`: an [`Instantaneous`](@ref) method.
  - `incidence`: the incidence, a vector over time or a matrix of strata by
    time.

# Keyword Arguments

  - `history`: the incidence before the first time, padded with zeros or
    cut to the GT lags, with one row per stratum for a matrix `incidence`.
  - `groups`: strata to combine, as for [`combine`](@ref); the posterior of
    a group pools its strata's counts and pressure.
    The counts are set against the pressure reaching each stratum, so with a
    raw contact matrix a group's Rt is the multiplier on the matrix; see
    [`transmission`](@ref).
  - `add`: imported cases, taken off the counts but kept in the pressure, or
    `nothing`.

The case reproduction number at each time, from `incidence`.

The output has the shape of `incidence`.

# Arguments

  - `method`: a [`Case`](@ref) method.
  - `incidence`: the incidence, a vector over time or a matrix of strata by
    time.

# Keyword Arguments

  - `history`: the incidence before the first time, padded with zeros or
    cut to the GT lags, with one row per stratum for a matrix `incidence`.
    These cases can be infectors but get no R of their own.

R from a [`Transmission`](@ref): its infections over its pressure.

`NaN` where the pressure is at or below `min_pressure`, so a plot leaves a
gap.
A floor above zero is useful for a stratum with almost no infections, where
R jumps from day to day on very little pressure.

# Arguments

  - `t`: a [`Transmission`](@ref), often from [`combine`](@ref).

# Keyword Arguments

  - `min_pressure`: the pressure at or below which R is `NaN`; `0` by
    default.

R at each time from the `infections` a model returns.

The output has the shape of `infections`, or one row per group with
`groups`.
It is [`transmission`](@ref), then [`combine`](@ref), then the ratio.

# Arguments

  - `method`: an [`Implied`](@ref) method.
  - `infections`: the infections, a vector over time or a matrix of strata
    by time.

# Keyword Arguments

  - `history`: the infections before the first time, padded with zeros or
    cut to the generation-time lags, with one row per stratum for a matrix.
  - `groups`: strata to combine, as for [`combine`](@ref).
  - `min_pressure`: the pressure at or below which R is `NaN`; `0` by
    default.
  - `add`: the infections added from outside, as passed to the model, or
    `nothing`; they are taken off the infections, as no stratum caused them.

R0 as the dominant eigenvalue of ``F V^{-1}``.

A matrix `F` gives a scalar.
A vector of matrices, for transmission that varies over time, gives a
vector.

# Arguments

  - `method`: a [`NextGeneration`](@ref) method.
  - `F`: the new-infection rates into the infected compartments.

R as the mean of the offspring law `law`.

# Arguments

  - `method`: an [`Offspring`](@ref) method.
  - `law`: the offspring law on the non-negative integers: any law with
    `mean`, `minimum` and an integer `eltype`; see [Laws](@ref laws).

R by generation from the `cases` table of `tree`, over the generations that
have closed cases.

# Arguments

  - `method`: a [`Generations`](@ref) method.
  - `tree`: a `(; cases, contacts)` named tuple, its `cases` rows or columns.

## `transmission`

The infections `y` of a renewal `r` and the pressure that led to them.

For each stratum ``i``, ``p_i`` is its kernel convolution of its own
infections, and ``(K p)_i`` the pressure reaching it through the coupling
``K``.
With `by = ByCause()`, the default, each stratum is credited with the
infections it causes, in proportion to its share of the pressure on each
stratum, and set against its own pressure ``p_j``:

```math
C_j = p_j \sum_i K_{ij} \frac{y_i - a_i}{(K p)_i},
```

where ``a`` are the infections added from outside (`add`), which no
stratum caused.
With `by = ByPlace()` the infections in stratum ``i``, less those added from
outside, are set against ``(K p)_i``, the pressure reaching it.
Imported infections stay in the pressure, since they infect others.

Without a coupling the two agree.
Combined over all strata they agree when each column of ``K`` sums to one.
With a raw contact matrix they do not: `ByCause()` divides by ``\sum p``
and gives a reproduction number, while `ByPlace()` divides by
``\sum K p`` and gives the multiplier on the contact matrix.
R combined over strata is an average over who is infectious now, not the
dominant eigenvalue of the next-generation matrix; for that, see
[`NextGeneration`](@ref ReproductionNumber.NextGeneration).

Depletion stays in, so this is the effective R.
The [tutorial](@ref r-after-fitting) covers modifiers, imports and strata
with no pressure.

# Arguments

  - `r`: the renewal `Recurrence`.
  - `y`: its infections, a vector over time or a matrix of strata by time.

# Keyword Arguments

  - `history`: the infections before the first time, padded with zeros or
    cut to the kernel's lags, with one row per stratum for a matrix.
  - `by`: an [`Attribution`](@ref); `ByCause()` by default.
  - `add`: the infections added from outside, as passed to the model, or
    `nothing`.

# Examples

```jldoctest
julia> using ReproductionNumber

julia> using ReproductionNumber: transmission

julia> using ComposableRecurrences: Recurrence

julia> r = Recurrence([0.6, 0.4]; coupling = [0.9 0.1; 0.0 1.0]);

julia> t = transmission(r, [2.0 3.0; 4.0 6.0]; history = ones(2, 2));

julia> t.pressure
2×2 Matrix{Float64}:
 1.0  1.6
 1.0  2.8
```

## `transmission_share`

The share of transmission caused by the most infectious `top` share of
cases.

For an offspring law with mean ``R``, cases are ranked by their number of
secondary cases ``Z``, with the `top` share split within the boundary
value ``z^*``, the `1 - top` quantile:

```math
\frac{1}{R}\left(\sum_{z > z^*} z\, p(z) + z^* \left(\mathrm{top} - P(Z > z^*)\right)\right).
```

From a tree, the closed cases are ranked by their number of infectees, in
the same way, as in
[Lloyd-Smith et al. (2005)](https://doi.org/10.1038/nature04153).

# Arguments

  - `law`: the offspring law, any law with `mean` and `pdf`, or a
    `(; cases, contacts)` tree; see [Laws](@ref laws).

# Keyword Arguments

  - `top`: the share of cases, between 0 and 1.

# Examples

```jldoctest
julia> using ReproductionNumber, Distributions

julia> R, k = 2.5, 0.16;

julia> round(transmission_share(NegativeBinomial(k, k / (k + R)); top = 0.2); digits = 3)
0.903
```
