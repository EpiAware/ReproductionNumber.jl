# [Offspring, control and extinction](@id offspring)

An offspring law gives the number of secondary cases of one case.
Its mean is the reproduction number.
This page starts from a law and computes R and the extinction probability
from it.

## R from an offspring law

A negative binomial law with mean `R` and dispersion `k` is a common choice.
[`Offspring`](@ref) takes the law however it was obtained.

```@example offspring
using ReproductionNumber, Distributions

R, k = 2.0, 0.5
law = NegativeBinomial(k, k / (k + R))
reproduction_number(Offspring(), law)
```

Any discrete law on the non-negative integers works the same way.

```@example offspring
reproduction_number(Offspring(), Poisson(1.3))
```

## Extinction

A branching process with this law dies out with a probability set by the
law's probability generating function (PGF).
[`extinction_probability`](@ref) iterates the PGF over generations, through
ComposableRecurrences.

```@example offspring
extinction_probability(law; generations = 50)
```

More generations move closer to the limit.

```@example offspring
[extinction_probability(law; generations = g) for g in (1, 5, 20, 100)]
```

Heavier overdispersion, a smaller `k` at the same `R`, makes extinction more
likely.

```@example offspring
[extinction_probability(NegativeBinomial(k, k / (k + R)); generations = 100)
    for k in (0.1, 0.5, 2.0, 10.0)]
```

To estimate a law from data first, see
[Fitting an offspring law](@ref fitting-offspring).
