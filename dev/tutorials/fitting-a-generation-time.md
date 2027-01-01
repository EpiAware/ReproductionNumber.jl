# From a fitted generation time to R

ReproductionNumber does no fitting. This demo fits a generation time to serial intervals with GenerationTime and DistributionsInference, then passes the fitted generation time to [`GrowthRate`](/lib/public#ReproductionNumber.GrowthRate). The example below also uses GenerationTime, Distributions, DistributionsInference, Bijectors, Optim, CairoMakie, AlgebraOfGraphics, DataFramesMeta, and CensoredDistributions.

## Serial intervals

Contact tracing records the gap between the symptom onsets of linked cases, the serial interval. `serial_interval` from GenerationTime turns a generation time and an incubation period into the serial interval. We simulate 300 onset gaps.

```julia
using ReproductionNumber, GenerationTime, Distributions, Random
using ReproductionNumber: Case, GrowthRate, Incidence, Instantaneous

Random.seed!(1)
gt_true = Gamma(2.5, 2.0)
incubation = LogNormal(1.6, 0.5)
gaps = rand(serial_interval(gt_true, incubation), 300)
round.(first(gaps, 5); digits = 1)
```

```ansi
5-element Vector{Float64}:
 -9.5
 17.4
 -3.1
  9.6
  4.1
```

Some gaps are negative, as a case can show symptoms before the person who infected them.

## Fit the generation time

The template is a Gamma generation time. The log-likelihood scores the gaps under the serial interval it implies, with the incubation period known.

```julia
using DistributionsInference, Bijectors, Optim
using DistributionsInference: from_inference, to_logdensity

si_loglik(gt, gaps) = loglikelihood(serial_interval(gt, incubation), gaps)

prob = to_logdensity(
    Gamma(2.0, 2.0), gaps; loglik = si_loglik, unconstrained = true
)
fit = optimize(
    z -> -DistributionsInference.logdensity(prob, z),
    DistributionsInference.to_unconstrained(prob), LBFGS()
)
gt_fit = from_inference(prob, Optim.minimizer(fit))
```

```ansi
Gamma distribution
Parameters:
  α = 2.1160715931342553
  θ = 2.5395143468692742
```

The fitted generation time has a mean of about 5.4 days, against 5 days for the true one.

## Pass the fitted generation time in

At a growth rate of 0.1 a day, the fitted generation time gives R close to the true one.

```julia
r = 0.1
(
    truth = reproduction_number(GrowthRate(gt_true), r),
    fitted = reproduction_number(GrowthRate(gt_fit), r),
)
```

```ansi
(truth = 1.5774409656148782, fitted = 1.6142434493666469)
```

Using the serial interval in place of the generation time is a common shortcut. The serial interval has the same mean but is wider, so it gives a lower R. Here a Gamma with the mean and variance of the observed gaps stands in for it.

```julia
m, v = mean(gaps), var(gaps)
si_as_gt = Gamma(m^2 / v, v / m)
reproduction_number(GrowthRate(si_as_gt), r)
```

```ansi
1.5159378151342846
```

The fitted generation time is close to the true one, and much narrower than the serial interval.

```julia
using CairoMakie, AlgebraOfGraphics, DataFramesMeta
set_theme!(theme_latexfonts(); fontsize = 14)

ts = collect(range(0.0, 20.0; length = 201))
df = reduce(vcat, [
    DataFrame(t = ts, density = pdf.(d, ts), law = name) for (name, d) in (
        "True GT" => gt_true, "Fitted GT" => gt_fit,
        "Serial interval as GT" => si_as_gt,
    )
])
draw(
    data(df) *
        mapping(:t => "Days", :density => "Density", color = :law => "") *
        visual(Lines, linewidth = 2)
)
```

![](jyvnjwo.png){width=600px height=450px}

The serial interval used as the generation time is the widest of the three laws.

## Rt from incidence with the fitted generation time

The fitted generation time also goes into the methods that work from incidence. We simulate incidence with the true generation time and an Rt that falls from 1.5 to 0.8, then estimate Rt with the fitted one. ComposableRecurrences discretises a continuous generation time with CensoredDistributions, so load it first.

```julia
using CensoredDistributions

Rt = [fill(1.5, 25); fill(0.8, 25)]
history = fill(10.0, 20)
incidence = reproduction_number(
    Incidence(gt_true), Rt; history = history
)
post = reproduction_number(
    Instantaneous(gt_fit; window = 7), incidence; history = history
)
R_case = reproduction_number(
    Case(gt_fit), incidence; history = history
)
days = [10, 20, 30, 40]
estimates = [mean.(post[days]) R_case[days]]
[days Rt[days] round.(estimates; digits = 2)]
```

```ansi
4×4 Matrix{Float64}:
 10.0  1.5  1.53  1.52
 20.0  1.5  1.54  1.25
 30.0  0.8  1.01  0.79
 40.0  0.8  0.79  0.71
```

The columns are the day, the true Rt, the instantaneous estimate and the case estimate. Both recover the drop in Rt; the case estimate leads it and the instantaneous estimate lags it.
