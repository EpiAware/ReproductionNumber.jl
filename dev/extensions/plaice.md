# Plaice

Loading Plaice, for example through Wren, lets Wren sample a [`RenewalSeries`](/lib/public#ReproductionNumber.RenewalSeries) of positive infections. The series is mapped to the real line by the log of each day's infections, and back by the exponential, as the [Bijectors](/extensions/bijectors#extension-bijectors) extension does for Turing. It applies to a series with continuous noise, such as [`InfectionNoise`](/lib/public#ReproductionNumber.InfectionNoise), for one place or several.

```julia
using Wren, ReproductionNumber
using ReproductionNumber: RenewalSeries, InfectionNoise

@wren function renewal(cases, generation)
    logR ~ Normal(0, 0.5)
    seed ~ LogNormal(log(10), 0.5)
    R = fill(exp(logR), length(cases))
    I ~ RenewalSeries(generation, R; history = seed, noise = InfectionNoise())
    for t in eachindex(cases)
        @observe cases[t] ~ Poisson(I[t])
    end
end
```

Wren samples `I` on the log scale through this extension, with no other code.
