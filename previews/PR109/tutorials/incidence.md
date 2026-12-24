# Renewal incidence

The renewal equation gives the expected incidence from a reproduction number over time and a generation time (GT). [`Incidence`](/lib/public#ReproductionNumber.Incidence) is this forward map, run by ComposableRecurrences.

## Incidence from Rt

```julia
using ReproductionNumber, CensoredDistributions, Distributions
using ReproductionNumber: Incidence
using CairoMakie, AlgebraOfGraphics, DataFramesMeta
set_theme!(theme_latexfonts(); fontsize = 14)

gt = Gamma(2.5, 2.0)
Rt = [fill(1.5, 30); fill(0.8, 30)]
infections = reproduction_number(
    Incidence(gt), Rt; history = fill(10.0, 20)
)
draw(
    data(DataFrame(day = 1:60, infections = infections)) *
        mapping(:day => "Day", :infections => "Expected infections") *
        visual(Lines, linewidth = 2)
)
```

![](zggsjyq.png){width=600px height=450px}

Incidence grows while Rt is above one and falls once it drops below one. The history seeds the recurrence, with one value per lag.

## Strata

A matrix of Rt has strata in rows and time in columns. Each stratum needs its own history row.

```julia
Rm = permutedims([Rt 0.9 .* Rt])
history = [fill(10.0, 1, 20); fill(4.0, 1, 20)]
y = reproduction_number(Incidence(gt), Rm; history = history)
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

![](ditlbmy.png){width=600px height=450px}

Pass a `coupling` matrix to `Incidence` to mix strata, as in ComposableRecurrences' `Recurrence`.

To estimate Rt from incidence, see [Rt from an outbreak](/tutorials/rt-from-an-outbreak#rt-from-an-outbreak). To fit Rt to reported counts with delays and noise, see [Rt with observation error](/how-to/observation-error#observation-error).
