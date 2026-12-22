# Renewal incidence

The renewal equation gives the expected incidence from a reproduction number over time and a generation time (GT). [`Incidence`](/lib/public#ReproductionNumber.Incidence) is this forward map, run by ComposableRecurrences.

## Incidence from Rt

```julia
using ReproductionNumber, CensoredDistributions, Distributions
using ReproductionNumber: Incidence

gt = Gamma(2.5, 2.0)
Rt = [fill(1.5, 30); fill(0.8, 30)]
infections = reproduction_number(
    Incidence(gt), Rt; history = fill(10.0, 20)
)
round.(infections[[1, 15, 30, 45, 60]]; digits = 1)
```

```ansi
5-element Vector{Float64}:
  14.8
  44.7
 157.8
  56.6
  29.0
```

Incidence grows while Rt is above one and falls once it drops below one. The history seeds the recurrence, with one value per lag.

## Strata

A matrix of Rt has strata in rows and time in columns. Each stratum needs its own history row.

```julia
Rm = permutedims([Rt 0.9 .* Rt])
history = [fill(10.0, 1, 20); fill(4.0, 1, 20)]
y = reproduction_number(Incidence(gt), Rm; history = history)
size(y)
```

```ansi
(2, 60)
```

```julia
using CairoMakie, AlgebraOfGraphics, DataFramesMeta
set_theme!(theme_latexfonts(); fontsize = 14)

df = DataFrame(
    day = repeat(1:size(y, 2); outer = 2),
    infections = vec(permutedims(y)),
    stratum = repeat(["1", "2"]; inner = size(y, 2)),
)
draw(
    data(df) *
        mapping(
        :day => "Day", :infections => "Expected infections",
        color = :stratum => "Stratum"
    ) *
        visual(Lines, linewidth = 2)
)
```

![](pgtyhhr.png){width=600px height=450px}

Pass a `coupling` matrix to `Incidence` to mix strata, as in ComposableRecurrences' `Recurrence`.

To estimate Rt from incidence, see [Rt from an outbreak](/tutorials/rt-from-an-outbreak#rt-from-an-outbreak). To fit Rt to reported counts with delays and noise, see [Rt with observation error](/how-to/observation-error#observation-error).
