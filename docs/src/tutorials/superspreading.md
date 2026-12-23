# [Superspreading and transmission trees](@id superspreading)

Overdispersed offspring laws concentrate transmission in a few cases.
This page measures that from an offspring law, and summarises observed or simulated transmission trees.

## Concentration from an offspring law

[`transmission_share`](@ref) gives the share of transmission caused by the most infectious share of cases.
[`case_share`](@ref) is its inverse: the share of cases behind a share of transmission.

```@example spread
using ReproductionNumber, Distributions, ReparameterisedDistributions
using ReproductionNumber: Generations

R = 2.5
laws = [reparameterise(NegativeBinomial; mean = R, dispersion = k)
    for k in (0.16, 1.0, 10.0)]
[transmission_share(law; top = 0.2) for law in laws]
```

```@example spread
[case_share(law; top = 0.8) for law in laws]
```

With ``k = 0.16`` the top 20% of cases cause about 90% of transmission.

The curve shows the share of transmission from each share of the most infectious cases.

```@example spread
using CairoMakie, AlgebraOfGraphics, DataFramesMeta
set_theme!(theme_latexfonts(); fontsize = 14)

tops = collect(range(0.01, 1.0; length = 100))
df = reduce(vcat, [
    DataFrame(
        top = tops, k = string(kk),
        share = [
            transmission_share(
                reparameterise(NegativeBinomial; mean = R, dispersion = kk); top = t
            )
                for t in tops
        ],
    ) for kk in (0.16, 1.0, 10.0)
])
draw(
    data(df) *
        mapping(
        :top => "Share of cases, most infectious first",
        :share => "Share of transmission", color = :k
    ) *
        visual(Lines, linewidth = 2)
)
```

## Transmission trees

A tree is a named tuple `(; individuals, children)` of column tables, as from the ComposedDistributions branching composer.
The summaries read the `individuals` columns `id`, `parent`, `generation`, `birth_time` and `open`, where each individual is a case and `open` marks cases whose children were cut off by a stopping rule.

```@example spread
cases = (;
    id = 1:6, parent = [0, 1, 1, 2, 2, 3],
    generation = [0, 1, 1, 2, 2, 2],
    birth_time = [0.0, 4.0, 5.0, 8.0, 9.0, 10.0],
    open = [false, false, false, true, true, true],
)
tree = (; individuals = cases, children = (;))
reproduction_number(Generations(), tree)
```

[`Generations`](@ref ReproductionNumber.Generations) leaves out the open last generation, whose offspring are unknown.

```@example spread
chain_summary(tree)
```

The chain is not extinct, because its last generation is open.
Over many trees, [`extinction_share`](@ref) gives the share that ended on their own, and [`cluster_share`](@ref) the share of clusters larger than a given size.
