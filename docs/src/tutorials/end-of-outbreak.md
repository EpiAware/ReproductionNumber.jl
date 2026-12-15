# [End of an outbreak](@id end-of-outbreak)

After the last case, an outbreak can be declared over once further cases are unlikely.
[`end_of_outbreak`](@ref) gives the probability that no case after a time is infected by the cases so far, from an offspring law and a generation time.

```@example eoo
using ReproductionNumber, Distributions

R, k = 1.5, 0.5
law = NegativeBinomial(k, k / (k + R))
gt = Gamma(2.5, 2.0)
onsets = [0.0, 3.0, 5.0, 5.5, 9.0]
days = 10.0:5.0:40.0
[collect(days) round.(end_of_outbreak(law, gt, onsets; at = collect(days)); digits = 3)]
```

The probability rises as time passes with no new cases.
A common rule declares the outbreak over once it passes 0.95.

Overdispersion matters: at the same R, a smaller `k` means more cases infect no one, so the outbreak is more likely to be over.

```@example eoo
[end_of_outbreak(NegativeBinomial(k, k / (k + R)), gt, onsets; at = 20.0)
    for k in (0.1, 0.5, 10.0)]
```

The probability rises with the days since the last case, and is higher for smaller `k`, because more cases infect no one.

```@example eoo
using CairoMakie, AlgebraOfGraphics, DataFramesMeta
set_theme!(theme_latexfonts(); fontsize = 14)

at = collect(9.0:0.5:40.0)
df = reduce(vcat, [
    DataFrame(
        days = at .- 9.0, k = string(kk),
        p = end_of_outbreak(
            NegativeBinomial(kk, kk / (kk + R)), gt, onsets; at = at
        ),
    ) for kk in (0.1, 0.5, 10.0)
])
draw(
    data(df) *
        mapping(
        :days => "Days since the last case",
        :p => "Probability the outbreak is over", color = :k
    ) *
        visual(Lines, linewidth = 2)
)
```
