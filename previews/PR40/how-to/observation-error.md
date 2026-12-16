# Rt with observation error

Reported cases are a noisy, delayed and incomplete record of infections. This page builds the likelihood of reported counts given Rt from three existing pieces, with no new method:
- [`Incidence`](/lib/public#ReproductionNumber.Incidence) maps Rt to expected infections through the renewal equation;

- ComposableRecurrences' `Convolution` applies a reporting delay and the share of infections reported;

- a count law from Distributions turns the expected counts into a distribution over reported counts.

This is a forward model, not an estimate of R, so it is not a `ReproductionMethod`.

## From Rt to reported counts

```julia
using ReproductionNumber, CensoredDistributions, ComposableRecurrences
using Distributions, Random
using ReproductionNumber: Case, Incidence

Random.seed!(1)
gt = Gamma(2.5, 2.0)
Rt = [fill(1.4, 30); fill(0.8, 30)]
history = fill(20.0, 20)
infections = reproduction_number(Incidence(gt; lags = 20), Rt; history = history)
round.(infections[[1, 30, 60]]; digits = 1)
```

```ansi
3-element Vector{Float64}:
  27.6
 188.4
  35.6
```

`delay_masses` discretises the delay from infection to report on lags 0, 1, …, which suits `Convolution`. A `Recurrence` drops lag 0 instead, so the two kernels differ. `gain` is the share of infections that are reported.

```julia
delay = ComposableRecurrences.delay_masses(LogNormal(1.5, 0.5), 15)
expected = Convolution(delay)(infections; history = fill(20.0, 14), gain = 0.3)
round.(expected[[1, 30, 60]]; digits = 1)
```

```ansi
3-element Vector{Float64}:
  5.9
 40.4
 13.3
```

The count law is any function from an expected count to a distribution, such as `Poisson` or a negative binomial with mean `μ` and dispersion `k`. `product_distribution` gives the joint law of the counts, whose `logpdf` is the log-likelihood of Rt.

```julia
k = 10.0
d = product_distribution([NegativeBinomial(k, k / (k + μ)) for μ in expected])
counts = rand(d)
logpdf(d, counts)
```

```ansi
-215.80214157751627
```

A matrix of Rt, strata by time, gives a matrix of expected counts and a matrix-variate product law. `gain` follows the shape of the infections, so a vector is ascertainment over time and a strata-by-time matrix gives each stratum its own. A ComposableRecurrences `PerStratum` kernel gives each stratum its own delay.

```julia
Rt2 = permutedims([Rt 0.9 .* Rt])
infections2 = reproduction_number(
    Incidence(gt; lags = 20), Rt2; history = fill(20.0, 2, 20)
)
expected2 = Convolution(delay)(
    infections2; history = fill(20.0, 2, 14),
    gain = repeat([0.3, 0.5], 1, length(Rt))
)
d2 = product_distribution([NegativeBinomial(k, k / (k + μ)) for μ in expected2])
size(expected2), size(d2)
```

```ansi
((2, 60), (2, 60))
```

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

![](gznpvur.png){width=600px height=450px}

## From a fit to the reproduction numbers

Fitting Rt to the counts gives draws of Rt and of the latent infections. The Rt draws are already the instantaneous reproduction number, so do not run [`Instantaneous`](/lib/public#ReproductionNumber.Instantaneous) on the latent infections. The case reproduction number comes from each infections draw through [`Case`](/lib/public#ReproductionNumber.Case). Here the true infections stand in for one draw.

```julia
R_case = reproduction_number(Case(gt; lags = 20), infections; history = history)
[days[[10, 30, 50]] Rt[[10, 30, 50]] round.(R_case[[10, 30, 50]]; digits = 2)]
```

```ansi
3×3 Matrix{Float64}:
 10.0  1.4  1.38
 30.0  1.4  0.79
 50.0  0.8  0.74
```

## Fitting

The fit itself belongs to an inference package, such as DistributionsInference, with the log-likelihood above as its `loglik`. A worked fit is pending three DistributionsInference issues:
- [DistributionsInference.jl#198](https://github.com/EpiAware/DistributionsInference.jl/issues/198): vector-valued parameter rows, for an Rt series;

- [DistributionsInference.jl#199](https://github.com/EpiAware/DistributionsInference.jl/issues/199): `reconstruct` on a row vector returns a `Vector{Any}`, which blocks AD;

- [DistributionsInference.jl#200](https://github.com/EpiAware/DistributionsInference.jl/issues/200): an example of a random-walk prior through `extra_logprior`.

A negative binomial count law needs only Distributions. Its mean comes from the model, so fitting its dispersion `k` as well adds one scalar parameter to the log-likelihood.
