# Rt with observation error

Reported cases are a noisy, delayed and incomplete record of infections. This page builds the likelihood of reported counts given Rt from three existing pieces, with no new method:
- [`Incidence`](/lib/public#ReproductionNumber.Incidence) maps Rt to expected infections through the renewal equation;

- ComposableRecurrences' `Convolution` applies a reporting delay and the share of infections reported;

- a count law from Distributions turns the expected counts into a distribution over reported counts.

The example below also uses CensoredDistributions, ComposableRecurrences, Distributions, ReparameterisedDistributions, CairoMakie, AlgebraOfGraphics, and DataFramesMeta.

This is a forward model, not an estimate of R, so it is not a `ReproductionMethod`.

## From Rt to reported counts

```julia
using ReproductionNumber, CensoredDistributions, ComposableRecurrences
using Distributions, Random, ReparameterisedDistributions
using ReproductionNumber: Case, Incidence

Random.seed!(1)
gt = Gamma(2.5, 2.0)
Rt = [fill(1.4, 30); fill(0.8, 30)]
history = fill(20.0, 20)
infections = reproduction_number(Incidence(gt), Rt; history = history)
round.(infections[[1, 30, 60]]; digits = 1)
```

```ansi
3-element Vector{Float64}:
  28.1
 213.2
  42.6
```

`delay_masses` discretises the delay from infection to report on lags 0, 1, …, which suits `Convolution`. `Incidence` reads the GT from lag 1 and keeps its lag-0 mass as same-day transmission, so the two kernels are built differently. `gain` is the share of infections that are reported.

```julia
delay = ComposableRecurrences.delay_masses(LogNormal(1.5, 0.5), 15)
expected = Convolution(delay)(infections; history = fill(20.0, 14), gain = 0.3)
round.(expected[[1, 30, 60]]; digits = 1)
```

```ansi
3-element Vector{Float64}:
  5.9
 45.0
 15.7
```

The count law is any function from an expected count to a distribution, such as `Poisson` or a negative binomial with mean `μ` and dispersion `k`. `product_distribution` gives the joint law of the counts, whose `logpdf` is the log-likelihood of Rt.

```julia
k = 10.0
d = product_distribution([reparameterise(NegativeBinomial; mean = μ, dispersion = k)
    for μ in expected])
counts = rand(d)
logpdf(d, counts)
```

```ansi
-213.82271978564887
```

A matrix of Rt, strata by time, gives a matrix of expected counts and a matrix-variate product law. `gain` follows the shape of the infections, so a vector is ascertainment over time and a strata-by-time matrix gives each stratum its own. A ComposableRecurrences `PerStratum` kernel gives each stratum its own delay.

```julia
Rt2 = permutedims([Rt 0.9 .* Rt])
infections2 = reproduction_number(
    Incidence(gt), Rt2; history = fill(20.0, 2, 20)
)
expected2 = Convolution(delay)(
    infections2; history = fill(20.0, 2, 14),
    gain = repeat([0.3, 0.5], 1, length(Rt))
)
d2 = product_distribution([reparameterise(NegativeBinomial; mean = μ, dispersion = k)
    for μ in expected2])
size(expected2), size(d2)
```

```ansi
((2, 60), (2, 60))
```

Both the expected reports and their law have one row per place and one column per day.

```julia
using CairoMakie, AlgebraOfGraphics, DataFramesMeta
set_theme!(theme_latexfonts(); fontsize = 14)

days = 1:length(Rt)
df = vcat(
    DataFrame(day = days, value = infections, series = "Infections"),
    DataFrame(day = days, value = expected, series = "Expected reports"),
    DataFrame(day = days, value = Float64.(counts), series = "Reported counts"),
)
draw(
    data(df) *
        mapping(:day => "Day", :value => "Count", color = :series => "") *
        visual(Lines, linewidth = 2)
)
```

![](pwsdgqx.png){width=600px height=450px}

The reported counts scatter around the expected reports.

## From a fit to the reproduction numbers

Fitting Rt to the counts gives draws of Rt and of the latent infections. The Rt draws are already the instantaneous reproduction number, so do not run [`Instantaneous`](/lib/public#ReproductionNumber.Instantaneous) on the latent infections. The case reproduction number comes from each infections draw through [`Case`](/lib/public#ReproductionNumber.Case). Here the true infections stand in for one draw.

```julia
R_case = reproduction_number(Case(gt), infections; history = history)
[days[[10, 30, 50]] Rt[[10, 30, 50]] round.(R_case[[10, 30, 50]]; digits = 2)]
```

```ansi
3×3 Matrix{Float64}:
 10.0  1.4  1.4
 30.0  1.4  0.81
 50.0  0.8  0.75
```

The case reproduction number looks forward: on day 30, the last day at 1.4, it is already near 0.8, as the cases it counts are infected after the drop.

## Fitting

The fit itself belongs to an inference package, such as DistributionsInference, with the log-likelihood above as its `loglik`. A negative binomial count law needs only Distributions. Its mean comes from the model, so fitting its dispersion `k` as well adds one scalar parameter to the log-likelihood.
