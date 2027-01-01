# Fitting an offspring law

ReproductionNumber does no fitting. This demo fits an offspring law with DistributionsInference, then passes the fitted law to [`Offspring`](/lib/public#ReproductionNumber.Offspring). The example below also uses Distributions, ReparameterisedDistributions, ConvolvedDistributions, DistributionsInference, Bijectors, Optim, CairoMakie, AlgebraOfGraphics, and DataFramesMeta.

## Offspring counts

We simulate the number of secondary cases of 200 index cases.

```julia
using ReproductionNumber, Distributions, Random, ReparameterisedDistributions
using ReproductionNumber: Offspring
using ConvolvedDistributions: extinction_probability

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

Most cases infect no one, and a few infect several.

## Fit a negative binomial

`reparameterise(NegativeBinomial; mean, dispersion)` is a negative binomial in its mean and dispersion, which DistributionsInference fits in those parameters. `to_logdensity` builds the log-density of a starting law and the data, on the unconstrained scale, so any optimiser can minimise its negative. `from_inference` turns the optimiser's minimiser back into a law of the same kind.

```julia
using DistributionsInference, Bijectors, Optim
using DistributionsInference: from_inference, to_logdensity

template = reparameterise(NegativeBinomial; mean = 1.0, dispersion = 0.5)
prob = to_logdensity(template, counts; unconstrained = true)
fit = optimize(
    z -> -DistributionsInference.logdensity(prob, z),
    DistributionsInference.to_unconstrained(prob), LBFGS()
)
law = from_inference(prob, Optim.minimizer(fit))
```

```ansi
reparameterise(NegativeBinomial; dispersion = 0.3497501630409989, mean = 1.4057806705767262)
  native: NegativeBinomial(0.3497501630409989, 0.1992275819617752)
```

The fitted law has a mean of 1.41 and a dispersion of 0.35, against the true 1.6 and 0.3.

## Pass the fitted law in

```julia
reproduction_number(Offspring(), law)
```

```ansi
1.4057806705767262
```

R is the mean of the fitted law.

```julia
extinction_probability(law; generations = 100)
```

```ansi
0.8420294760958082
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

![](dcrxgnw.png){width=600px height=450px}

The fitted probabilities follow the observed share of cases with each number of secondary cases.
