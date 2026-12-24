# Fitting an offspring law

ReproductionNumber does no fitting. This demo fits an offspring law with DistributionsInference, then passes the fitted law to [`Offspring`](/lib/public#ReproductionNumber.Offspring). DistributionsInference is a docs dependency only.

## Offspring counts

We simulate the number of secondary cases of 200 index cases.

```julia
using ReproductionNumber, Distributions, Random, ReparameterisedDistributions
using ReproductionNumber: Offspring

Random.seed!(1)
R, k = 1.6, 0.3
counts = rand(reparameterise(NegativeBinomial; mean = R, dispersion = k), 200)
first(counts, 10)
```

```ansi
10-element Vector{Int64}:
 0
 0
 0
 0
 1
 0
 0
 0
 4
 1
```

## Fit a negative binomial

`NegBin(R, k)` is a negative binomial in its mean and dispersion that DistributionsInference can fit. `distribution_to_logdensity` builds the log-density of a starting law and the data, and `logdensity_to_objective` turns it into a plain objective for any optimiser. `objective_to_distribution` turns the optimiser's minimiser back into a law.

```julia
using DistributionsInference, Bijectors, Optim

prob = distribution_to_logdensity(NegBin(1.0, 0.5), counts)
objective = logdensity_to_objective(prob)
start = DistributionsInference.to_unconstrained(prob)
fit = optimize(objective, start, LBFGS())
law = objective_to_distribution(prob, Optim.minimizer(fit))
```

```ansi
NegBin distribution
Parameters:
  R = 1.4057806706085019
  k = 0.34975016361715855
```

## Pass the fitted law in

```julia
reproduction_number(Offspring(), law)
```

```ansi
1.4057806706085019
```

```julia
extinction_probability(law; generations = 100)
```

```ansi
0.8420294759049483
```

The same law works with any other function that takes an offspring law. Swapping the optimiser for a sampler changes the fit, not this call.

The fitted law matches the observed frequencies.

```julia
using CairoMakie, AlgebraOfGraphics, DataFramesMeta
set_theme!(theme_latexfonts(); fontsize = 14)

zs = 0:15
df = vcat(
    DataFrame(z = zs, p = [count(==(z), counts) / length(counts) for z in zs],
        source = "Observed"),
    DataFrame(z = zs, p = pdf.(law, zs), source = "Fitted"),
)
draw(
    data(df) *
        mapping(
        :z => "Secondary cases", :p => "Probability",
        color = :source => "", dodge = :source
    ) *
        visual(BarPlot)
)
```

![](huynjfe.png){width=600px height=450px}
