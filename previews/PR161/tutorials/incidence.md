# Renewal incidence

The renewal equation gives the expected incidence from a reproduction number over time and a generation time (GT). [`Incidence`](/lib/public#ReproductionNumber.Incidence) is this forward map, run by ComposableRecurrences. The example below also uses CensoredDistributions, Distributions, CairoMakie, AlgebraOfGraphics, DataFramesMeta, and Turing.

## Incidence from Rt

```julia
using ReproductionNumber, CensoredDistributions, Distributions
using ReproductionNumber: Incidence
using CairoMakie, AlgebraOfGraphics, DataFramesMeta
set_theme!(theme_latexfonts(); fontsize = 14)

gt = Gamma(2.5, 2.0)
Rt = [fill(1.5, 30); fill(0.8, 30)]
infections = reproduction_number(
    Incidence(gt), Rt; history = fill(10.0, 20)
)
draw(
    data(DataFrame(day = 1:60, infections = infections)) *
        mapping(:day => "Day", :infections => "Expected infections") *
        visual(Lines, linewidth = 2)
)
```

![](pgtyhhr.png){width=600px height=450px}

Incidence grows while Rt is above one and falls once it drops below one. The history seeds the recurrence, with one value per lag.

## Strata

A matrix of Rt has strata in rows and time in columns. Each stratum needs its own history row.

```julia
Rm = permutedims([Rt 0.9 .* Rt])
history = [fill(10.0, 1, 20); fill(4.0, 1, 20)]
y = reproduction_number(Incidence(gt), Rm; history = history)
df = DataFrame(
    day = repeat(1:size(y, 2); outer = 2),
    infections = vec(permutedims(y)),
    stratum = repeat(["1", "2"]; inner = size(y, 2)),
)
draw(
    data(df) *
        mapping(
        :day => "Day", :infections => "Expected infections",
        color = :stratum => "Stratum"
    ) *
        visual(Lines, linewidth = 2)
)
```

![](qveffcz.png){width=600px height=450px}

Pass a `coupling` matrix to `Incidence` to mix strata, as in ComposableRecurrences' `Recurrence`.

## Infections that vary around the renewal

Real infections vary at random around what the renewal expects. [`RenewalSeries`](/lib/public#ReproductionNumber.RenewalSeries) is the law of such a series: each day's infections are drawn around what the renewal expects from the days before. Its `noise` gives the law of a day's infections from their expected number. [`InfectionNoise`](/lib/public#ReproductionNumber.InfectionNoise) is EpiSewer's: a normal kept above zero, with a variance like a negative binomial's and a cap on its coefficient of variation. `history` holds the infections before the first day, which are known and not drawn.

```julia
using ReproductionNumber: RenewalSeries, InfectionNoise
using Random

law = RenewalSeries(gt, Rt; history = 10.0, noise = InfectionNoise())
expected = reproduction_number(Incidence(gt), Rt; history = 10.0)
draws = [rand(Xoshiro(i), law) for i in 1:20]
df = reduce(
    vcat,
    [
        DataFrame(day = 1:60, infections = x, series = i)
            for (i, x) in enumerate(draws)
    ]
)
draw(
    data(df) *
        mapping(
        :day => "Day", :infections => "Infections",
        group = :series => nonnumeric
    ) *
        visual(Lines, color = (:grey50, 0.5)) +
        data(DataFrame(day = 1:60, infections = expected)) *
        mapping(:day => "Day", :infections => "Infections") *
        visual(Lines, linewidth = 3, color = :black)
)
```

![](ecpokgl.png){width=600px height=450px}

The grey lines are 20 drawn series and the black line is the expected run from `Incidence`. Each day's draw feeds the days after it, so the series spread out over time.

`logpdf` scores a whole series at once, from one pass of the renewal over it.

```julia
logpdf(law, draws[1])
```

```ansi
-232.83680333747256
```

In a model, the infections are a series of parameters with this law, and the data are observed around them. With Turing, through the [Bijectors](/extensions/bijectors#extension-bijectors) extension, a model is

```julia
using Turing

@model function renewal(cases, gt)
    logR ~ Normal(0, 0.5)
    seed ~ LogNormal(log(10), 0.5)
    R = fill(exp(logR), length(cases))
    I ~ RenewalSeries(gt, R; history = seed, noise = InfectionNoise())
    cases ~ product_distribution(Poisson.(I))
end
```

A model that estimates its seeding days writes them as their own parameters and passes them as `history`. For a forecast, pass the future Rt and the last fitted days as `history`.

To estimate Rt from incidence, see [Rt from an outbreak](/tutorials/rt-from-an-outbreak#rt-from-an-outbreak). To fit Rt to reported counts with delays and noise, see [Rt with observation error](/how-to/observation-error#observation-error).
