# R after fitting a model

A renewal model with several strata, such as age groups, regions or variants, has an R for each stratum as a parameter. The R its infections carry can differ from it: strata infect each other, and people run out. The R of all the strata together is not the average of the strata's R either, but the R their summed infections carry. [`Implied`](/lib/public#ReproductionNumber.Implied) works R out from the infections a model returns, for each stratum and for groups of strata. It is for infections a model has drawn; for observed counts, [`Instantaneous`](/lib/public#ReproductionNumber.Instantaneous) adds the uncertainty of a count.

## A model with three strata

One large stratum has R of 0.8 and two small ones have R of 1.4. A tenth of the pressure on the first small stratum comes from the large one. The second small stratum has a population of 3000, so it runs out of people. We simulate six weeks of daily cases from the model, and treat them as data.

```julia
using ReproductionNumber, CensoredDistributions, Distributions, Random
using ReproductionNumber: Implied
using ComposableRecurrences: Recurrence, Depletion, PerStratum
Random.seed!(1)

gt = Gamma(2.71, 5.65)
K = [1.0 0.0 0.0; 0.1 0.9 0.0; 0.0 0.0 1.0]
population = PerStratum([1.0e7, 1.0e7, 3000.0])
r = Recurrence(
    gt; lags = 60, coupling = K, modifiers = (Depletion(population),)
)
history = [fill(100.0, 1, 59); fill(1.0, 2, 59)]
days = 42
expected = r(repeat([0.8, 1.4, 1.4], 1, days); history = history)
cases = rand.(Poisson.(expected))
```

## Fit the model

The model has an R for each stratum, the renewal above and Poisson counts. Here it is fitted with the NUTS sampler from AdvancedHMC; any sampler that gives draws of R would do.

```julia
using AdvancedHMC, LogDensityProblems, LogDensityProblemsAD, ForwardDiff

struct RenewalModel end
function LogDensityProblems.logdensity(::RenewalModel, log_R)
    expected = r(repeat(exp.(log_R), 1, days); history = history)
    return sum(logpdf.(Normal(0, 0.5), log_R)) +
        sum(logpdf.(Poisson.(expected), cases))
end
LogDensityProblems.dimension(::RenewalModel) = 3
function LogDensityProblems.capabilities(::Type{RenewalModel})
    return LogDensityProblems.LogDensityOrder{0}()
end

model = ADgradient(:ForwardDiff, RenewalModel())
chain = sample(
    model, NUTS(0.8), 300; n_adapts = 200, initial_params = zeros(3),
    progress = false
)
R_draws = [exp.(step.z.θ) for step in chain[201:end]]
```

```ansi
[36m[1m[ [22m[39m[36m[1mInfo: [22m[39mFound initial step size 0.0125
```

## R for each draw

Each draw gives infections by stratum and time. `Implied` takes the model's own recurrence, so the generation time, the coupling and the depletion are the model's. Work R out for each draw and summarise afterwards, so the strata stay correlated within each draw.

```julia
infections = [r(repeat(R, 1, days); history = history) for R in R_draws]

m = Implied(r; window = 7)
by_stratum = [reproduction_number(m, y; history = history) for y in infections]
overall = [
    vec(reproduction_number(m, y; history = history, groups = fill(1, 3)))
    for y in infections
]
```

Each stratum is credited with the infections it causes. The large stratum causes a tenth of the first small stratum's infections, so its R is above 0.8, and the first small stratum's is below 1.4. `by = ByPlace()` would give instead the infections in each stratum over the pressure reaching it. The R of all strata together, from their summed infections, starts near the large stratum's and rises as the small strata grow.

```julia
using CairoMakie, AlgebraOfGraphics, DataFramesMeta
set_theme!(theme_latexfonts(); fontsize = 14)

function summarise(series, label)
    S = reduce(hcat, series)
    return DataFrame(
        day = 1:days, median = median.(eachrow(S)),
        lower = quantile.(eachrow(S), 0.05),
        upper = quantile.(eachrow(S), 0.95), series = label,
    )
end
labels = ["Large stratum", "Small stratum 1", "Small stratum 2"]
df = vcat(
    [summarise([R[i, :] for R in by_stratum], labels[i]) for i in 1:3]...,
    summarise(overall, "All strata"),
)
draw(
    data(df) * (
        mapping(:day => "Day", :lower => "R over 7 days", :upper,
            color = :series => "") * visual(Band, alpha = 0.25) +
        mapping(:day => "Day", :median => "R over 7 days",
            color = :series => "") * visual(Lines, linewidth = 2)
    )
)
```

![](qsuuomd.png){width=600px height=450px}

## Running out of people

Over a longer run, the second small stratum's R parameter stays at 1.4, but the R its infections carry falls as its pool empties. This is the effective R.

```julia
long = r(repeat([0.8, 1.4, 1.4], 1, 150); history = history)
carried = reproduction_number(m, long; history = history)
df = vcat(
    DataFrame(day = 1:150, R = fill(1.4, 150), series = "R parameter"),
    DataFrame(
        day = 1:150, R = carried[3, :], series = "R its infections carry"
    ),
)
draw(
    data(df) *
        mapping(:day => "Day", :R => "R", color = :series => "") *
        visual(Lines, linewidth = 2)
)
```

![](dlbrsxq.png){width=600px height=450px}

## Modifiers, imports and strata with no pressure

Each infection a stratum causes counts as drawn from the pool of the stratum it lands in, so depletion needs no undoing while each modifier acts on each stratum alone. `by = ByCause()` does not support a modifier that moves infections between strata, such as a `Redistribute`; use `by = ByPlace()` there. Infections added from outside, passed as `add`, cannot be used together with a modifier, since they pass through it. Pass a recurrence without modifiers, or infections that do not include the imports. With `ByCause()`, infections in a stratum with no pressure on it cannot be credited to any stratum, so they drop out of every stratum's count. Pass imports as `add` so they are not mistaken for local transmission.
