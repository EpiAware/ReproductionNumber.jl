# [Bijectors](@id extension-bijectors)

Loading Bijectors, for example through Turing, lets Turing sample a [`RenewalSeries`](@ref ReproductionNumber.RenewalSeries) of positive infections.
The series is mapped to the real line by the log of each day's infections, and back by the exponential, through `Bijectors.VectorBijectors`.
It applies to a series with continuous noise, such as [`InfectionNoise`](@ref ReproductionNumber.InfectionNoise), for one place or several.

```julia
using Turing, ReproductionNumber
using ReproductionNumber: RenewalSeries, InfectionNoise

@model function renewal(cases, generation)
    logR ~ Normal(0, 0.5)
    seed ~ LogNormal(log(10), 0.5)
    R = fill(exp(logR), length(cases))
    I ~ RenewalSeries(generation, R; history = seed, noise = InfectionNoise())
    cases ~ product_distribution(Poisson.(I))
end
```

Turing samples `I` on the log scale through this extension, with no other code.
