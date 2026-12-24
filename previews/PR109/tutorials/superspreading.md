# Superspreading and transmission trees

Overdispersed offspring laws concentrate transmission in a few cases. This page measures that from an offspring law, and summarises observed or simulated transmission trees.

## Concentration from an offspring law

[`transmission_share`](/lib/public#ReproductionNumber.transmission_share) gives the share of transmission caused by the most infectious share of cases. [`case_share`](/lib/public#ReproductionNumber.case_share) is its inverse: the share of cases behind a share of transmission.

```julia
using ReproductionNumber, Distributions, ReparameterisedDistributions
using ReproductionNumber: Generations

R = 2.5
laws = [reparameterise(NegativeBinomial; mean = R, dispersion = k)
    for k in (0.16, 1.0, 10.0)]
[transmission_share(law; top = 0.2) for law in laws]
```

```ansi
3-element Vector{Float64}:
 0.9029878002316061
 0.5803082049146189
 0.41406671503360043
```

```julia
[case_share(law; top = 0.8) for law in laws]
```

```ansi
3-element Vector{Float64}:
 0.13470943084990855
 0.36297376093294464
 0.5352516352
```

With $k = 0.16$ the top 20% of cases cause about 90% of transmission.

The curve shows the share of transmission from each share of the most infectious cases.

```julia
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

![](tndpefr.png){width=600px height=450px}

## Transmission trees

A tree is a named tuple `(; cases, contacts)` of column tables, as from the ComposedDistributions branching composer. The summaries read the `cases` columns `id`, `parent`, `generation`, `infection_time` and `open`, where `open` marks cases whose contacts were cut off by a stopping rule.

```julia
cases = (;
    id = 1:6, parent = [0, 1, 1, 2, 2, 3],
    generation = [0, 1, 1, 2, 2, 2],
    infection_time = [0.0, 4.0, 5.0, 8.0, 9.0, 10.0],
    open = [false, false, false, true, true, true],
)
tree = (; cases, contacts = (;))
reproduction_number(Generations(), tree)
```

```ansi
2-element Vector{Float64}:
 2.0
 1.5
```

[`Generations`](/lib/public#ReproductionNumber.Generations) leaves out the open last generation, whose offspring are unknown.

```julia
chain_summary(tree)
```

```ansi
(size = 6, generations = 3, duration = 10.0, extinct = false)
```

The chain is not extinct, because its last generation is open. Over many trees, [`extinction_share`](/lib/public#ReproductionNumber.extinction_share) gives the share that ended on their own, and [`cluster_share`](/lib/public#ReproductionNumber.cluster_share) the share of clusters larger than a given size.
