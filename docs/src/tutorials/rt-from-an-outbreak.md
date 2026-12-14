# [Rt from an outbreak](@id rt-from-an-outbreak)

This page estimates Rt from the incidence of one outbreak with the method of
Cori et al. [@placeholder].

## The data

We simulate incidence with the renewal forward map, so the true Rt is known.

```@example outbreak
using ReproductionNumber, CensoredDistributions, Distributions

gt = Gamma(2.5, 2.0)
Rt = [fill(1.5, 25); fill(0.8, 25)]
history = fill(10.0, 20)
incidence = reproduction_number(Incidence(gt; lags = 20), Rt; history = history)
round.(incidence[[1, 25, 50]]; digits = 1)
```

## Cori et al.

[`Cori`](@ref) returns the Gamma posterior of Rt at each time, from a
sliding window over the incidence.

```@example outbreak
post = reproduction_number(
    Cori(gt; window = 7, lags = 20), incidence; history = history
)
times = [10, 20, 30, 40, 50]
[times round.(mean.(post[times]); digits = 2) round.(
    quantile.(post[times], 0.025); digits = 2
) round.(quantile.(post[times], 0.975); digits = 2)]
```

The columns are the time, the posterior mean and the 95% interval.
The estimate lags the drop in Rt by about half a window.
The posteriors are distributions, so take `mean`, `quantile` or `rand` as
needed.
