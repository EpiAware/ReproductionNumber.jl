# Rt from an outbreak

This page estimates the reproduction number from the incidence of one outbreak in two ways. The instantaneous reproduction number uses the method of [Cori et al. (2013)](https://doi.org/10.1093/aje/kwt133). The case reproduction number uses the method of [Wallinga and Teunis (2004)](https://doi.org/10.1093/aje/kwh255). The example below also uses CensoredDistributions, Distributions, CairoMakie, AlgebraOfGraphics, and DataFramesMeta.

## The data

We simulate incidence with the renewal forward map, so the true Rt is known.

```julia
using ReproductionNumber, CensoredDistributions, Distributions
using ReproductionNumber: Case, Incidence, Instantaneous

gt = Gamma(2.5, 2.0)
Rt = [fill(1.5, 25); fill(0.8, 25)]
history = fill(10.0, 20)
incidence = reproduction_number(Incidence(gt), Rt; history = history)
round.(incidence[[1, 25, 50]]; digits = 1)
```

```ansi
3-element Vector{Float64}:
  15.1
 115.9
  27.6
```

Incidence grows while Rt is 1.5 and falls once it drops to 0.8.

## Instantaneous reproduction number

[`Instantaneous`](/lib/public#ReproductionNumber.Instantaneous) returns the Gamma posterior of Rt at each time. By default it uses each day alone; here we pool a sliding window of 7 days.

```julia
post = reproduction_number(
    Instantaneous(gt; window = 7), incidence; history = history
)
times = [10, 20, 30, 40, 50]
[times round.(mean.(post[times]); digits = 2) round.(
    quantile.(post[times], 0.025); digits = 2
) round.(quantile.(post[times], 0.975); digits = 2)]
```

```ansi
5×4 Matrix{Float64}:
 10.0  1.51  1.29  1.74
 20.0  1.5   1.36  1.65
 30.0  0.98  0.9   1.07
 40.0  0.8   0.72  0.89
 50.0  0.8   0.7   0.91
```

The columns are the time, the posterior mean and the 95% interval. The estimate lags the drop in Rt by about half a window. The posteriors are distributions, so take `mean`, `quantile` or `rand` as needed.

The default prior is `Gamma(1, 5)`, with mean 5. With a window of 1 and only a few cases a day, it pulls a low Rt upwards. Pass another prior with the `prior` keyword, or widen the window.

```julia
reproduction_number(
    Instantaneous(gt; prior = Gamma(1.0, 1.0)), incidence; history = history
)
```

`Gamma(1, 1)` has mean 1, so it pulls a low Rt upwards less than the default.

## Case reproduction number

[`Case`](/lib/public#ReproductionNumber.Case) takes the same daily incidence. It gives the case reproduction number for each day: the mean number of cases infected by a case with onset that day.

The instantaneous estimate lags the true Rt, and the case estimate leads it.

```julia
R_case = reproduction_number(Case(gt), incidence; history = history)

using CairoMakie, AlgebraOfGraphics, DataFramesMeta
set_theme!(theme_latexfonts(); fontsize = 14)

days = 1:length(Rt)
bands = DataFrame(
    day = days, mean = mean.(post),
    lower = quantile.(post, 0.025), upper = quantile.(post, 0.975),
    method = "Instantaneous",
)
lines_df = vcat(
    DataFrame(day = days, R = mean.(post), method = "Instantaneous"),
    DataFrame(day = days, R = R_case, method = "Case"),
    DataFrame(day = days, R = Rt, method = "True"),
)
plt = data(bands) *
    mapping(
        :day => "Day", :lower => "Rt", :upper, color = :method => "Method"
    ) *
    visual(Band, alpha = 0.3) +
    data(lines_df) *
    mapping(:day => "Day", :R => "Rt", color = :method => "Method") *
    visual(Lines, linewidth = 2)
draw(plt; axis = (ylabel = "Rt",))
```

![](wahhdvc.png){width=600px height=450px}

The case reproduction number leads because it looks forward: a case's R counts the cases it later infected. Cases near the end have few later cases to count, so their R is biased down.

## From a line list

A line list has one onset day per case. Count the onsets on each day to get the daily incidence both methods take.

```julia
onsets = [1, 3, 3, 4, 6, 6, 6, 8]
[count(==(t), onsets) for t in 1:8]
```

```ansi
8-element Vector{Int64}:
 1
 0
 2
 1
 0
 3
 0
 1
```

Onsets recorded as dates become days since the first onset with `Dates`.

```julia
using Dates
dates = Date(2026, 3, 1) .+ Day.([0, 2, 2, 3, 5, 5, 5, 7])
days = Dates.value.(dates .- minimum(dates)) .+ 1
[count(==(t), days) for t in 1:maximum(days)]
```

```ansi
8-element Vector{Int64}:
 1
 0
 2
 1
 0
 3
 0
 1
```

Each count is the number of onsets on a day, from the day of the first onset.
