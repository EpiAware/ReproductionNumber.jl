# [Offspring, control and extinction](@id offspring)

An offspring law gives the number of secondary cases of one case.
Its mean is the reproduction number.
This page starts from a law and computes R, the extinction probability and R under control from it.
The example below also uses Distributions, ReparameterisedDistributions, ConvolvedDistributions, CairoMakie, AlgebraOfGraphics, DataFramesMeta, and ComposedDistributions.

## R from an offspring law

A negative binomial law with mean `R` and dispersion `k` is a common choice.
[`Offspring`](@ref ReproductionNumber.Offspring) takes the law however it was obtained.

```@example offspring
using ReproductionNumber, Distributions, ReparameterisedDistributions
using ReproductionNumber: Offspring
using ConvolvedDistributions: extinction_probability

R, k = 2.0, 0.5
law = reparameterise(NegativeBinomial; mean = R, dispersion = k)
reproduction_number(Offspring(), law)
```

Any discrete law on the non-negative integers works the same way.

```@example offspring
reproduction_number(Offspring(), Poisson(1.3))
```

R is 1.3, the mean of the Poisson law.

## Extinction

A branching process with this law dies out with a probability set by the law's probability generating function (PGF).
ConvolvedDistributions' `extinction_probability` iterates the PGF over generations.

```@example offspring
extinction_probability(law; generations = 50)
```

More generations move closer to the limit.

```@example offspring
round.(
    [extinction_probability(law; generations = g) for g in (1, 5, 20, 100)];
    digits = 3
)
```

Heavier overdispersion, a smaller `k` at the same `R`, makes extinction more likely.

```@example offspring
[extinction_probability(reparameterise(NegativeBinomial; mean = R, dispersion = k);
    generations = 100)
    for k in (0.1, 0.5, 2.0, 10.0)]
```

Across R, extinction is certain up to R = 1 and then falls, more slowly for small `k`.

```@example offspring
using CairoMakie, AlgebraOfGraphics, DataFramesMeta
set_theme!(theme_latexfonts(); fontsize = 14)

Rs = collect(range(0.5, 4.0; length = 36))
df = reduce(vcat, [
    DataFrame(
        R = Rs, k = string(kk),
        extinction = [
            extinction_probability(
                    reparameterise(NegativeBinomial; mean = r, dispersion = kk);
                    generations = 200
                ) for r in Rs
        ],
    ) for kk in (0.1, 0.5, 2.0, 10.0)
])
draw(
    data(df) *
        mapping(:R, :extinction => "Extinction probability", color = :k) *
        visual(Lines, linewidth = 2)
)
```

Extinction is certain up to R = 1, and above it a larger `k` makes extinction less likely.

## Control

An intervention that stops each transmission with some probability thins the offspring law.
The probability that a transmission happens before isolation comes from a race between the generation time and the time to isolation.
ComposedDistributions gives it.

```@example offspring
using ComposedDistributions

gt = Gamma(2.5, 2.0)
isolation = Gamma(3.0, 1.0)
p = probs(compete(:transmit => gt, :isolate => isolation)).transmit
```

[`controlled`](@ref) gives the offspring law under control, with mean ``p R``.

```@example offspring
law_c = controlled(law, p)
reproduction_number(Offspring(), law_c)
```

Control makes extinction more likely.

```@example offspring
extinction_probability(law_c; generations = 100)
```

Isolation is often shared by all of a case's contacts, so `p` varies between cases rather than between contacts.
A law for `p` gives that, with the same mean but more variance.

```@example offspring
law_s = controlled(law, Beta(2.0, 4.0))
reproduction_number(Offspring(), law_s), var(law_s), var(controlled(law, mean(Beta(2.0, 4.0))))
```

To estimate a law from data first, see [Fitting an offspring law](@ref fitting-offspring).
