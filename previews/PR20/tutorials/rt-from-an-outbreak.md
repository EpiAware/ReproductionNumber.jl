# Rt from an outbreak

This page estimates Rt from the incidence of one outbreak with the method of Cori et al. [@placeholder].

## The data

We simulate incidence with the renewal forward map, so the true Rt is known.

```julia
using ReproductionNumber, CensoredDistributions, Distributions

gt = Gamma(2.5, 2.0)
Rt = [fill(1.5, 25); fill(0.8, 25)]
history = fill(10.0, 20)
incidence = reproduction_number(Incidence(gt; lags = 20), Rt; history = history)
round.(incidence[[1, 25, 50]]; digits = 1)
```

```ansi
3-element Vector{Float64}:
  14.8
 103.3
  23.6
```

## Cori et al.

[`Cori`](/lib/public#ReproductionNumber.Cori) returns the Gamma posterior of Rt at each time, from a sliding window over the incidence.

```julia
post = reproduction_number(
    Cori(gt; window = 7, lags = 20), incidence; history = history
)
times = [10, 20, 30, 40, 50]
[times round.(mean.(post[times]); digits = 2) round.(
    quantile.(post[times], 0.025); digits = 2
) round.(quantile.(post[times], 0.975); digits = 2)]
```

```ansi
5×4 Matrix{Float64}:
 10.0  1.51  1.28  1.75
 20.0  1.5   1.35  1.66
 30.0  0.98  0.9   1.07
 40.0  0.8   0.71  0.9
 50.0  0.8   0.69  0.92
```

The columns are the time, the posterior mean and the 95% interval. The estimate lags the drop in Rt by about half a window. The posteriors are distributions, so take `mean`, `quantile` or `rand` as needed.

## Wallinga–Teunis

[`WallingaTeunis`](/lib/public#ReproductionNumber.WallingaTeunis) works from case onset days. We turn the incidence into a line list with one onset day per case.

```julia
counts = round.(Int, incidence)
onsets = reduce(vcat, [fill(t, n) for (t, n) in enumerate(counts)])
R = reproduction_number(WallingaTeunis(gt; lags = 20), onsets)
length(R) == length(onsets)
```

```ansi
true
```

Each case gets its own R. The daily Rt is the mean over the cases with onset on each day.

```julia
using Statistics

Rt_wt = [mean(R[onsets .== t]) for t in times]
[times round.(Rt_wt; digits = 2)]
```

```ansi
5×2 Matrix{Float64}:
 10.0  1.61
 20.0  1.22
 30.0  0.75
 40.0  0.69
 50.0  0.0
```

Wallinga–Teunis looks forward: a case's R counts the cases it later infected. So it leads the change in Rt, where Cori et al. lags it. Cases near the end have few later cases to count, so their R is biased down.
