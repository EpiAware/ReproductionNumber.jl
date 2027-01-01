# R from a growth rate

An epidemic that grows at rate $r$ per day has a reproduction number set by the generation time (GT). [`GrowthRate`](/lib/public#ReproductionNumber.GrowthRate) maps between the two. The example below also uses Distributions, CairoMakie, AlgebraOfGraphics, DataFramesMeta, and CensoredDistributions.

## The closed form

For a GT with moment generating function $M$, the Euler–Lotka equation gives $R = 1 / M(-r)$.

```julia
using ReproductionNumber, Distributions
using ReproductionNumber: GrowthRate

gt = Gamma(2.5, 2.0)
reproduction_number(GrowthRate(gt), 0.1)
```

```ansi
1.5774409656148782
```

A vector of growth rates gives a vector of R, and a matrix of strata by time gives a matrix.

```julia
reproduction_number(GrowthRate(gt), [0.05, 0.1, 0.15])
```

```ansi
3-element Vector{Float64}:
 1.2690587062858836
 1.5774409656148782
 1.9268964684175434
```

R rises with the growth rate, to about 1.27, 1.58 and 1.93 at 0.05, 0.1 and 0.15 per day.

```julia
reproduction_number(GrowthRate(gt), [0.10 0.12 0.08; 0.05 0.06 0.04])
```

```ansi
2×3 Matrix{Float64}:
 1.57744  1.7122   1.44926
 1.26906  1.32753  1.21216
```

[`growth_rate`](/lib/public#ReproductionNumber.growth_rate) is the inverse.

```julia
growth_rate(GrowthRate(gt), 1.5)
```

```ansi
0.08803951126233683
```

A longer generation time gives a larger R at the same growth rate.

```julia
using CairoMakie, AlgebraOfGraphics, DataFramesMeta
set_theme!(theme_latexfonts(); fontsize = 14)

rs = collect(range(-0.05, 0.2; length = 51))
gts = [
    "mean 3 days" => Gamma(2.5, 1.2),
    "mean 5 days" => Gamma(2.5, 2.0),
    "mean 7 days" => Gamma(2.5, 2.8),
]
df = reduce(vcat, [
    DataFrame(r = rs, R = reproduction_number(GrowthRate(g), rs), gt = name)
        for (name, g) in gts
])
draw(
    data(df) *
        mapping(
        :r => "Growth rate per day", :R => "R",
        color = :gt => "Generation time"
    ) *
        visual(Lines, linewidth = 2)
)
```

![](awdafch.png){width=600px height=450px}

Every curve passes through R = 1 at r = 0, and at the same positive growth rate a longer generation time gives a larger R.

## The discretised GT

A renewal model on days uses the GT discretised to daily masses. `GrowthRate(gt; max_delay)` uses that discretised GT, through ComposableRecurrences, so it matches such a model exactly. `max_delay` sets the number of days. A `max_delay` that leaves out more than `cutoff` of the GT mass, `1e-3` by default, is an error. ComposableRecurrences discretises a continuous GT with CensoredDistributions, so load it first.

```julia
using CensoredDistributions

reproduction_number(GrowthRate(gt; max_delay = 40), 0.1)
```

```ansi
1.5761250608223516
```

The two routes differ by the discretisation. Use the closed form for a continuous-time model, and the discretised GT to match a discrete renewal model.

A GT given as daily masses needs nothing extra.

```julia
reproduction_number(GrowthRate([0.2, 0.5, 0.3]), 0.1)
```

```ansi
1.230650594006138
```

A GT with no moment generating function, such as a censored one, is always discretised, even without `max_delay`. It then runs to its `1 - cutoff` quantile, or to its upper bound if truncated.
