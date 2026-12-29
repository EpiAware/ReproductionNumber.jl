# [Tutorials](@id tutorials)

ReproductionNumber turns the quantities an analysis already has into reproduction numbers.
It does no fitting: estimate inputs elsewhere, such as a generation time or an offspring law, and pass them in.
This page shows each method once, then points to the tutorial for it.

## [Set up](@id tutorials-setup)

The tutorials load packages beyond ReproductionNumber, such as Distributions, ReparameterisedDistributions, ConvolvedDistributions, the plotting packages and the fitting packages.
The repository's docs environment has them all, at the versions the documentation is built with.
To run a tutorial, clone the repository and instantiate that environment, with Julia 1.12 or later:

```sh
git clone https://github.com/EpiAware/ReproductionNumber.jl
cd ReproductionNumber.jl
julia --project=docs -e 'using Pkg; Pkg.instantiate()'
```

Then start Julia from the repository with `julia --project=docs`, and run a page's code blocks in order.

## Usage

Every method is a small type, and [`reproduction_number`](@ref) applies it.
A scalar maps to a scalar, a vector is over time, and a matrix is strata by time.
See [Methods and dimensions](@ref methods-and-dimensions).

```@example overview
using ReproductionNumber, Distributions, ReparameterisedDistributions
using ReproductionNumber: GrowthRate, Incidence, Instantaneous, Offspring
using ConvolvedDistributions: extinction_probability, top_share

gt = Gamma(2.5, 2.0)
reproduction_number(GrowthRate(gt), [0.05, 0.1, 0.15])
```

Faster growth gives a larger R.

## [The methods](@id which-reproduction-number)

The same call, `reproduction_number(method, ...)`, gives each estimand; the method picks it.

| Estimand | Method | Input | Output | Tutorial |
|---|---|---|---|---|
| R0 or a constant R | [`GrowthRate`](@ref ReproductionNumber.GrowthRate) | growth rate | R | [R from a growth rate](@ref growth-rate) |
| R0 | [`NextGeneration`](@ref ReproductionNumber.NextGeneration) | transmission matrix | R0 | [R0 from a compartmental model](@ref next-generation) |
| R | [`Offspring`](@ref ReproductionNumber.Offspring) | offspring law | R | [Offspring, control and extinction](@ref offspring) |
| R under control | [`Offspring`](@ref ReproductionNumber.Offspring) of [`controlled`](@ref ReproductionNumber.controlled) | offspring law and control level | R | [Offspring, control and extinction](@ref offspring) |
| Rt, instantaneous | [`Instantaneous`](@ref ReproductionNumber.Instantaneous) | incidence | Gamma posterior of Rt | [Rt from an outbreak](@ref rt-from-an-outbreak) |
| Rt, case | [`Case`](@ref ReproductionNumber.Case) | incidence | R per day of cases | [Rt from an outbreak](@ref rt-from-an-outbreak) |
| R by generation | [`Generations`](@ref ReproductionNumber.Generations) | transmission tree | R by generation | [Superspreading and transmission trees](@ref superspreading) |
| Expected incidence, from Rt | [`Incidence`](@ref ReproductionNumber.Incidence) | Rt | expected incidence | [Renewal incidence](@ref incidence) |

A continuous generation time is discretised by ComposableRecurrences, which needs `using CensoredDistributions`.

```@example overview
using CensoredDistributions

incidence = reproduction_number(
    Incidence(gt), fill(1.2, 30); history = fill(10.0, 20)
)
post = reproduction_number(
    Instantaneous(gt), incidence; history = fill(10.0, 20)
)
nothing # hide
```

`post` holds a Gamma posterior for Rt on each day.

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

The posterior mean is a little above the Rt of 1.2 that made the incidence, and moves towards it as cases accumulate.

## Offspring laws

From an offspring law, the package gives R, the law under control and the concentration of transmission; ConvolvedDistributions gives the extinction probability.

```@example overview
R, k = 2.0, 0.5
law = reparameterise(NegativeBinomial; mean = R, dispersion = k)
(
    R = reproduction_number(Offspring(), law),
    extinction = extinction_probability(law; generations = 100),
    R_controlled = reproduction_number(Offspring(), controlled(law, 0.5)),
    top_20_percent = top_share(law; top = 0.2),
)
```

[`end_of_outbreak`](@ref) uses the same law with a generation time to say when an outbreak is likely over; see [End of an outbreak](@ref end-of-outbreak).

## Where to go next

- Full interface: [Public API](@ref public-api).
- Bringing your own law: [Laws](@ref laws).
- Reported counts with delays and noise: [Rt with observation error](@ref observation-error).
- Fitting an input first: [Fitting an offspring law](@ref fitting-offspring).
- Problems and questions: open an issue on the [GitHub repository](https://github.com/EpiAware/ReproductionNumber.jl).
