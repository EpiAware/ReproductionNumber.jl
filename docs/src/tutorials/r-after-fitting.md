# [R after fitting a model](@id r-after-fitting)

A renewal model with several strata, such as age groups, regions or variants, has an R for each stratum as a parameter.
The R of all the strata together is not the average of these.
It is the R that their summed infections carry, which shifts towards the strata with the most infections.
[`Implied`](@ref ReproductionNumber.Implied) works R out from the infections a model returns, for each stratum and for groups of strata.

## A model with three strata

Here one large stratum has R of 0.8 and two small ones have R of 1.4.
The first small stratum also picks up a tenth of the pressure from the large one.
The infections come from the renewal model, as they would from a fitted model's draws.

```@example implied
using ReproductionNumber, CensoredDistributions, Distributions
using ReproductionNumber: Implied, Incidence
using ComposableRecurrences: Recurrence

gt = Gamma(2.71, 5.65)
K = [1.0 0.0 0.0; 0.1 0.9 0.0; 0.0 0.0 1.0]
r = Recurrence(gt; lags = 60, coupling = K)
history = [fill(100.0, 1, 59); fill(1.0, 2, 59)]
R = [fill(0.8, 1, 120); fill(1.4, 2, 120)]
infections = r(R; history = history)
nothing # hide
```

`Implied` takes the model's own recurrence, so the generation time and the coupling are the model's.
Each stratum is credited with the infections it causes, and all strata combined give the R of the summed infections.

```@example implied
m = Implied(r; window = 7)
by_stratum = reproduction_number(m, infections; history = history)
overall = reproduction_number(
    m, infections; history = history, groups = fill("All", 3)
)
nothing # hide
```

A tenth of the pressure on the first small stratum comes from the large one, so those infections count towards the large stratum: its R is 0.94, and the first small stratum's is 1.26.
The overall R starts near the large stratum's and rises above 1 as the small strata grow.

```@example implied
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

`by = :place` gives instead the infections in each stratum over the pressure reaching it.
On posterior draws, work R out draw by draw, so the strata stay correlated within each draw.
`Instantaneous` is for observed counts and adds the uncertainty of a count, which a model's drawn infections already carry.
`transmission`, `combine` and `reproduction_number` on a `Transmission` are the pieces `Implied` is built from, for a model that hands over its own infections and pressure.
