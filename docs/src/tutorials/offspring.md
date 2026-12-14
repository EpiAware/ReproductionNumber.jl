# [Offspring, control and extinction](@id offspring)

An offspring law gives the number of secondary cases of one case.
Its mean is the reproduction number.
This page starts from a law and computes R from it.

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

To estimate a law from data first, see
[Fitting an offspring law](@ref fitting-offspring).
