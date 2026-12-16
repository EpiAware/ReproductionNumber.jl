# Tutorials

ReproductionNumber turns the quantities an analysis already has into reproduction numbers. It does no fitting: estimate inputs elsewhere, such as a generation time or an offspring law, and pass them in. This page shows each method once, then points to the tutorial for it.

## One entry point

Every method is a small type, and [`reproduction_number`](/lib/public#ReproductionNumber.reproduction_number) applies it. A scalar maps to a scalar, a vector is over time, and a matrix is strata by time. See [Methods and dimensions](/explanation/methods-and-dimensions#methods-and-dimensions).

```julia
using ReproductionNumber, Distributions
using ReproductionNumber: GrowthRate, Incidence, Instantaneous, Offspring

gt = Gamma(2.5, 2.0)
reproduction_number(GrowthRate(gt), [0.05, 0.1, 0.15])
```

```ansi
3-element Vector{Float64}:
 1.2690587062858836
 1.5774409656148782
 1.9268964684175434
```

## The methods

|                                                            Method |               Input |                Output |                                                                          Tutorial |
| -----------------------------------------------------------------:| -------------------:| ---------------------:| ---------------------------------------------------------------------------------:|
|         [`GrowthRate`](/lib/public#ReproductionNumber.GrowthRate) |         growth rate |                     R |                        [R from a growth rate](/tutorials/growth-rate#growth-rate) |
|           [`Incidence`](/lib/public#ReproductionNumber.Incidence) |                  Rt |    expected incidence |                               [Renewal incidence](/tutorials/incidence#incidence) |
|   [`Instantaneous`](/lib/public#ReproductionNumber.Instantaneous) |           incidence | Gamma posterior of Rt |         [Rt from an outbreak](/tutorials/rt-from-an-outbreak#rt-from-an-outbreak) |
|                     [`Case`](/lib/public#ReproductionNumber.Case) |           incidence |    R per day of cases |         [Rt from an outbreak](/tutorials/rt-from-an-outbreak#rt-from-an-outbreak) |
| [`NextGeneration`](/lib/public#ReproductionNumber.NextGeneration) | transmission matrix |                    R0 |       [R0 from a compartmental model](/tutorials/next-generation#next-generation) |
|           [`Offspring`](/lib/public#ReproductionNumber.Offspring) |       offspring law |                     R |               [Offspring, control and extinction](/tutorials/offspring#offspring) |
|       [`Generations`](/lib/public#ReproductionNumber.Generations) |   transmission tree |       R by generation | [Superspreading and transmission trees](/tutorials/superspreading#superspreading) |

A continuous generation time is discretised by ComposableRecurrences, which needs `using CensoredDistributions`.

```julia
using CensoredDistributions

incidence = reproduction_number(
    Incidence(gt; lags = 20), fill(1.2, 30); history = fill(10.0, 20)
)
post = reproduction_number(
    Instantaneous(gt; lags = 20), incidence; history = fill(10.0, 20)
)
round(mean(post[end]); digits = 2)
```

```ansi
1.23
```

```julia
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

![](hrzkjmx.png){width=600px height=450px}

## Offspring laws

From an offspring law, the package gives R, the extinction probability, the law under control and the concentration of transmission.

```julia
R, k = 2.0, 0.5
law = NegativeBinomial(k, k / (k + R))
(
    R = reproduction_number(Offspring(), law),
    extinction = extinction_probability(law; generations = 100),
    R_controlled = reproduction_number(Offspring(), controlled(law, 0.5)),
    top_20_percent = transmission_share(law; top = 0.2),
)
```

```ansi
(R = 2.0, extinction = 0.6403882032022077, R_controlled = 1.0, top_20_percent = 0.7033714629099153)
```

[`end_of_outbreak`](/lib/public#ReproductionNumber.end_of_outbreak) uses the same law with a generation time to say when an outbreak is likely over; see [End of an outbreak](/tutorials/end-of-outbreak#end-of-outbreak).

## Where to go next
- Want the full interface? See the [Public API](/lib/public#public-api).

- Want to fit an input first? See [Fitting an offspring law](/tutorials/fitting-an-offspring-law#fitting-offspring).

- Want to report a problem or ask a question? Open an issue on the [GitHub repository](https://github.com/EpiAware/ReproductionNumber.jl).
