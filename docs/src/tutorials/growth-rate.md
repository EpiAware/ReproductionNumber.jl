# [R from a growth rate](@id growth-rate)

An epidemic that grows at rate ``r`` per day has a reproduction number set by the generation time (GT).
[`GrowthRate`](@ref ReproductionNumber.GrowthRate) maps between the two.

## The closed form

For a GT with moment generating function ``M``, the Euler–Lotka equation gives ``R = 1 / M(-r)``.

```@example growth
using ReproductionNumber, Distributions
using ReproductionNumber: GrowthRate

gt = Gamma(2.5, 2.0)
reproduction_number(GrowthRate(gt), 0.1)
```

A vector of growth rates gives a vector of R, and a matrix of strata by time gives a matrix.

```@example growth
reproduction_number(GrowthRate(gt), [0.05, 0.1, 0.15])
```

```@example growth
reproduction_number(GrowthRate(gt), [0.10 0.12 0.08; 0.05 0.06 0.04])
```

[`growth_rate`](@ref) is the inverse.

```@example growth
growth_rate(GrowthRate(gt), 1.5)
```

## The discretised GT

A renewal model on days uses the GT discretised to daily masses.
`GrowthRate(gt; lags)` uses that discretised GT, through ComposableRecurrences, so it matches such a model exactly.
ComposableRecurrences discretises a continuous GT with CensoredDistributions, so load it first.

```@example growth
using CensoredDistributions

reproduction_number(GrowthRate(gt; lags = 40), 0.1)
```

The two routes differ by the discretisation.
Use the closed form for a continuous-time model, and the discretised GT to match a discrete renewal model.

A GT given as daily masses needs nothing extra.

```@example growth
reproduction_number(GrowthRate([0.2, 0.5, 0.3]), 0.1)
```

A GT with no moment generating function, such as a censored one, needs `lags`.
