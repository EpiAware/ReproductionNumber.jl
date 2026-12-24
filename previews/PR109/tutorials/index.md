# Tutorials

ReproductionNumber turns the quantities an analysis already has into reproduction numbers. It does no fitting: estimate inputs elsewhere, such as a generation time or an offspring law, and pass them in. This page shows each method once, then points to the tutorial for it.

## Usage

Every method is a small type, and [`reproduction_number`](/lib/public#ReproductionNumber.reproduction_number) applies it. A scalar maps to a scalar, a vector is over time, and a matrix is strata by time. See [Methods and dimensions](/explanation/methods-and-dimensions#methods-and-dimensions).

```julia
using ReproductionNumber, Distributions, ReparameterisedDistributions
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

The same call, `reproduction_number(method, ...)`, gives each estimand; the method picks it.

|                    Estimand |                                                                                                               Method |                           Input |                              Output |                                                                          Tutorial |
| ---------------------------:| --------------------------------------------------------------------------------------------------------------------:| -------------------------------:| -----------------------------------:| ---------------------------------------------------------------------------------:|
|          R0 or a constant R |                                                            [`GrowthRate`](/lib/public#ReproductionNumber.GrowthRate) |                     growth rate |                                   R |                        [R from a growth rate](/tutorials/growth-rate#growth-rate) |
|                          R0 |                                                    [`NextGeneration`](/lib/public#ReproductionNumber.NextGeneration) |             transmission matrix |                                  R0 |       [R0 from a compartmental model](/tutorials/next-generation#next-generation) |
|                           R |                                                              [`Offspring`](/lib/public#ReproductionNumber.Offspring) |                   offspring law |                                   R |               [Offspring, control and extinction](/tutorials/offspring#offspring) |
|             R under control | [`Offspring`](/lib/public#ReproductionNumber.Offspring) of [`controlled`](/lib/public#ReproductionNumber.controlled) | offspring law and control level |                                   R |               [Offspring, control and extinction](/tutorials/offspring#offspring) |
|           Rt, instantaneous |                                                      [`Instantaneous`](/lib/public#ReproductionNumber.Instantaneous) |                       incidence |               Gamma posterior of Rt |         [Rt from an outbreak](/tutorials/rt-from-an-outbreak#rt-from-an-outbreak) |
|                    Rt, case |                                                                        [`Case`](/lib/public#ReproductionNumber.Case) |                       incidence |                  R per day of cases |         [Rt from an outbreak](/tutorials/rt-from-an-outbreak#rt-from-an-outbreak) |
|      Rt from a fitted model |                                                                  [`Implied`](/lib/public#ReproductionNumber.Implied) |            a model's infections | R by stratum and by group of strata |             [R after fitting a model](/tutorials/r-after-fitting#r-after-fitting) |
|             R by generation |                                                          [`Generations`](/lib/public#ReproductionNumber.Generations) |               transmission tree |                     R by generation | [Superspreading and transmission trees](/tutorials/superspreading#superspreading) |
| Expected incidence, from Rt |                                                              [`Incidence`](/lib/public#ReproductionNumber.Incidence) |                              Rt |                  expected incidence |                               [Renewal incidence](/tutorials/incidence#incidence) |

A continuous generation time is discretised by ComposableRecurrences, which needs `using CensoredDistributions`.

```julia
using CensoredDistributions

incidence = reproduction_number(
    Incidence(gt), fill(1.2, 30); history = fill(10.0, 20)
)
post = reproduction_number(
    Instantaneous(gt), incidence; history = fill(10.0, 20)
)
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

![](pbilzcc.png){width=600px height=450px}

## Offspring laws

From an offspring law, the package gives R, the extinction probability, the law under control and the concentration of transmission.

```julia
R, k = 2.0, 0.5
law = reparameterise(NegativeBinomial; mean = R, dispersion = k)
(
    R = reproduction_number(Offspring(), law),
    extinction = extinction_probability(law; generations = 100),
    R_controlled = reproduction_number(Offspring(), controlled(law, 0.5)),
    top_20_percent = transmission_share(law; top = 0.2),
)
```

```ansi
(R = 2.0, extinction = 0.6403882032022081, R_controlled = 1.0, top_20_percent = 0.7033714629099153)
```

[`end_of_outbreak`](/lib/public#ReproductionNumber.end_of_outbreak) uses the same law with a generation time to say when an outbreak is likely over; see [End of an outbreak](/tutorials/end-of-outbreak#end-of-outbreak).

## Where to go next
- Full interface: [Public API](/lib/public#public-api).

- Bringing your own law: [Laws](/explanation/methods-and-dimensions#laws).

- Reported counts with delays and noise: [Rt with observation error](/how-to/observation-error#observation-error).

- Fitting an input first: [Fitting an offspring law](/tutorials/fitting-an-offspring-law#fitting-offspring).

- Problems and questions: open an issue on the [GitHub repository](https://github.com/EpiAware/ReproductionNumber.jl).
