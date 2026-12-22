# [R after fitting a model](@id r-after-fitting)

A renewal model with several places has an R for each place as a parameter.
The R of a province or a country is not the average of these.
It is the R its summed infections carry, which shifts towards the places with the most infections.
[`Implied`](@ref ReproductionNumber.Implied) works R out from the infections a fitted model returns, for each place and for groups of places.

## Places and the country

Here one large province has R of 0.8 and two small ones have R of 1.4.
The infections come from the renewal model, as they would from a fitted model's draws.

```@example implied
using ReproductionNumber, CensoredDistributions, Distributions
using ReproductionNumber: Implied, Incidence

gt = Gamma(2.71, 5.65)
Rm = [fill(0.8, 1, 120); fill(1.4, 2, 120)]
history = [fill(100.0, 1, 60); fill(1.0, 2, 60)]
infections = reproduction_number(Incidence(gt), Rm; history = history)

m = Implied(gt; window = 7)
provinces = reproduction_number(m, infections; history = history)
country = reproduction_number(
    m, infections; history = history, groups = fill("Country", 3)
)
nothing # hide
```

The country's R starts near the large province's 0.8 and rises above 1 as the small provinces grow.
The average of the provinces' R would stay at 1.2 throughout.

```@example implied
using CairoMakie, AlgebraOfGraphics, DataFramesMeta
set_theme!(theme_latexfonts(); fontsize = 14)

places = ["Large province", "Small province 1", "Small province 2"]
df = vcat(
    [DataFrame(day = 1:120, R = provinces[i, :], place = p)
     for (i, p) in enumerate(places)]...,
    DataFrame(day = 1:120, R = vec(country), place = "Country"),
)
draw(
    data(df) *
        mapping(:day => "Day", :R => "R over 7 days", color = :place => "") *
        visual(Lines, linewidth = 2)
)
```

On posterior draws, work R out draw by draw, so the places stay correlated within each draw.
`Instantaneous` is for observed counts and adds the uncertainty of a count, which a model's drawn infections already carry.
