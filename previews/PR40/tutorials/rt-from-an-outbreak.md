# Rt from an outbreak

This page estimates the reproduction number from the incidence of one outbreak in two ways. The instantaneous reproduction number uses the method of Cori et al. [@placeholder]. The case reproduction number uses the method of Wallinga and Teunis [@placeholder].

## The data

We simulate incidence with the renewal forward map, so the true Rt is known.

```julia
using ReproductionNumber, CensoredDistributions, Distributions
using ReproductionNumber: Case, Incidence, Instantaneous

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

## Instantaneous reproduction number

[`Instantaneous`](/lib/public#ReproductionNumber.Instantaneous) returns the Gamma posterior of Rt at each time. By default it uses each day alone; here we pool a sliding window of 7 days.

```julia
post = reproduction_number(
    Instantaneous(gt; window = 7, lags = 20), incidence; history = history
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

The default prior is `Gamma(1, 5)`, with mean 5. With a window of 1 and only a few cases a day, it pulls a low Rt upwards. Pass another prior with the `prior` keyword, or widen the window.

```julia
post_1 = reproduction_number(
    Instantaneous(gt; prior = Gamma(1.0, 1.0), lags = 20), incidence;
    history = history
)
round.(mean.(post_1[times]); digits = 2)
```

```ansi
5-element Vector{Float64}:
 1.48
 1.49
 0.8
 0.8
 0.81
```

## Case reproduction number

[`Case`](/lib/public#ReproductionNumber.Case) takes the same daily incidence. It gives the case reproduction number for each day: the mean number of cases infected by a case with onset that day.

```julia
R_case = reproduction_number(Case(gt; lags = 20), incidence; history = history)
[times round.(R_case[times]; digits = 2)]
```

```ansi
5×2 Matrix{Float64}:
 10.0  1.48
 20.0  1.23
 30.0  0.79
 40.0  0.74
 50.0  0.0
```

The instantaneous estimate lags the true Rt, and the case estimate leads it.

```julia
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

![](dcrxgnw.png){width=600px height=450px}

The case reproduction number looks forward: a case's R counts the cases it later infected. So it leads the change in Rt, where the instantaneous reproduction number lags it. Cases near the end have few later cases to count, so their R is biased down.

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
