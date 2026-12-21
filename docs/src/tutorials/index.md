# [Tutorials](@id tutorials)

ReproductionNumber turns the quantities an analysis already has into reproduction numbers.
It does no fitting: estimate inputs elsewhere, such as a generation time or an offspring law, and pass them in.
This page shows each method once, then points to the tutorial for it.

## Usage

Every method is a small type, and [`reproduction_number`](@ref) applies it.
A scalar maps to a scalar, a vector is over time, and a matrix is strata by time.
See [Methods and dimensions](@ref methods-and-dimensions).

```@example overview
using ReproductionNumber, Distributions
using ReproductionNumber: GrowthRate, Incidence, Instantaneous, Offspring

gt = Gamma(2.5, 2.0)
reproduction_number(GrowthRate(gt), [0.05, 0.1, 0.15])
```

## Which reproduction number?

The same call, `reproduction_number(method, ...)`, gives each estimand; the method picks it.

| Estimand | Method | From |
|---|---|---|
| R0 or a constant R | [`GrowthRate`](@ref ReproductionNumber.GrowthRate) | an epidemic growth rate |
| R0 | [`NextGeneration`](@ref ReproductionNumber.NextGeneration) | a compartmental model |
| R | [`Offspring`](@ref ReproductionNumber.Offspring) | an offspring law |
| Rt, instantaneous | [`Instantaneous`](@ref ReproductionNumber.Instantaneous) | daily incidence |
| Rt, case | [`Case`](@ref ReproductionNumber.Case) | daily incidence |
| R by generation | [`Generations`](@ref ReproductionNumber.Generations) | a transmission tree |
| Rc, under control | [`Offspring`](@ref ReproductionNumber.Offspring) of [`controlled`](@ref) | an offspring law and a control level |

## The methods

| Method | Input | Output | Tutorial |
|---|---|---|---|
| [`GrowthRate`](@ref ReproductionNumber.GrowthRate) | growth rate | R | [R from a growth rate](@ref growth-rate) |
| [`Incidence`](@ref ReproductionNumber.Incidence) | Rt | expected incidence | [Renewal incidence](@ref incidence) |
| [`Instantaneous`](@ref ReproductionNumber.Instantaneous) | incidence | Gamma posterior of Rt | [Rt from an outbreak](@ref rt-from-an-outbreak) |
| [`Case`](@ref ReproductionNumber.Case) | incidence | R per day of cases | [Rt from an outbreak](@ref rt-from-an-outbreak) |
| [`NextGeneration`](@ref ReproductionNumber.NextGeneration) | transmission matrix | R0 | [R0 from a compartmental model](@ref next-generation) |
| [`Offspring`](@ref ReproductionNumber.Offspring) | offspring law | R | [Offspring, control and extinction](@ref offspring) |
| [`Generations`](@ref ReproductionNumber.Generations) | transmission tree | R by generation | [Superspreading and transmission trees](@ref superspreading) |

A continuous generation time is discretised by ComposableRecurrences, which needs `using CensoredDistributions`.

```@example overview
using CensoredDistributions

incidence = reproduction_number(
    Incidence(gt), fill(1.2, 30); history = fill(10.0, 20)
)
post = reproduction_number(
    Instantaneous(gt), incidence; history = fill(10.0, 20)
)
round(mean(post[end]); digits = 2)
```

```@example overview
using CairoMakie, AlgebraOfGraphics, DataFramesMeta
set_theme!(theme_latexfonts(); fontsize = 14)

df = DataFrame(
    day = 1:length(post), mean = mean.(post),
    lower = quantile.(post, 0.025), upper = quantile.(post, 0.975),
)
draw(
    data(df) * mapping(:day => "Day", :lower => "Rt", :upper) *
        visual(Band, alpha = 0.3) +
        data(df) * mapping(:day => "Day", :mean => "Rt") *
        visual(Lines, linewidth = 2);
    axis = (ylabel = "Rt",)
)
```

## Offspring laws

From an offspring law, the package gives R, the extinction probability, the law under control and the concentration of transmission.

```@example overview
R, k = 2.0, 0.5
law = NegativeBinomial(k, k / (k + R))
(
    R = reproduction_number(Offspring(), law),
    extinction = extinction_probability(law; generations = 100),
    R_controlled = reproduction_number(Offspring(), controlled(law, 0.5)),
    top_20_percent = transmission_share(law; top = 0.2),
)
```

[`end_of_outbreak`](@ref) uses the same law with a generation time to say when an outbreak is likely over; see [End of an outbreak](@ref end-of-outbreak).

## Where to go next

- Full interface: [Public API](@ref public-api).
- Fitting an input first: [Fitting an offspring law](@ref fitting-offspring).
- Problems and questions: open an issue on the [GitHub repository](https://github.com/EpiAware/ReproductionNumber.jl).
