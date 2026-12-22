# [R after fitting a model](@id r-after-fitting)

A renewal model with several strata, such as age groups, regions or variants, has an R for each stratum as a parameter.
The R its infections carry can differ from it: strata infect each other, and people run out.
The R of all the strata together is not the average of the strata's R either, but the R their summed infections carry.
[`Implied`](@ref ReproductionNumber.Implied) works R out from the infections a model returns, for each stratum and for groups of strata.
It is for infections a model has drawn; for observed counts, [`Instantaneous`](@ref ReproductionNumber.Instantaneous) adds the uncertainty of a count.

## A model with three strata

One large stratum has R of 0.8 and two small ones have R of 1.4.
A tenth of the pressure on the first small stratum comes from the large one.
The second small stratum has a population of 3000, so it runs out of people.
The infections come from the model itself, as they would from one draw of a fitted model.

```@example implied
using ReproductionNumber, CensoredDistributions, Distributions
using ReproductionNumber: Implied
using ComposableRecurrences: Recurrence, Depletion, PerStratum

gt = Gamma(2.71, 5.65)
K = [1.0 0.0 0.0; 0.1 0.9 0.0; 0.0 0.0 1.0]
population = PerStratum([1.0e7, 1.0e7, 3000.0])
r = Recurrence(gt; lags = 60, coupling = K, modifiers = (Depletion(population),))
history = [fill(100.0, 1, 59); fill(1.0, 2, 59)]
R = [fill(0.8, 1, 120); fill(1.4, 2, 120)]
infections = r(R; history = history)
nothing # hide
```

## R by stratum and overall

`Implied` takes the model's own recurrence, so the generation time, the coupling and the depletion are the model's.
Each stratum is credited with the infections it causes.
The large stratum causes a tenth of the first small stratum's infections, so its R is 0.94, and the first small stratum's is 1.26.
`by = ByPlace()` would give instead the infections in each stratum over the pressure reaching it.
Combining all strata with `groups` gives the R of the summed infections.

```@example implied
m = Implied(r; window = 7)
by_stratum = reproduction_number(m, infections; history = history)
overall = reproduction_number(
    m, infections; history = history, groups = fill("All", 3)
)

using CairoMakie, AlgebraOfGraphics, DataFramesMeta
set_theme!(theme_latexfonts(); fontsize = 14)

labels = ["Large stratum", "Small stratum 1", "Small stratum 2"]
df = vcat(
    [DataFrame(day = 1:120, R = by_stratum[i, :], stratum = labels[i])
     for i in 1:3]...,
    DataFrame(day = 1:120, R = vec(overall), stratum = "All strata"),
)
draw(
    data(df) *
        mapping(:day => "Day", :R => "R over 7 days", color = :stratum => "") *
        visual(Lines, linewidth = 2)
)
```

The overall R starts near the large stratum's and rises above 1 as the small strata grow.

## Running out of people

The second small stratum's R parameter stays at 1.4, but the R its infections carry falls as its pool empties.
This is the effective R.

```@example implied
df = vcat(
    DataFrame(day = 1:120, R = R[3, :], series = "R parameter"),
    DataFrame(day = 1:120, R = by_stratum[3, :], series = "R its infections carry"),
)
draw(
    data(df) *
        mapping(:day => "Day", :R => "R", color = :series => "") *
        visual(Lines, linewidth = 2)
)
```

With posterior draws, work R out for each draw and summarise afterwards, so the strata stay correlated within each draw.
