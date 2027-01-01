# Superspreading and transmission trees

Overdispersed offspring laws concentrate transmission in a few cases. This page measures that from an offspring law, and summarises observed or simulated transmission trees. ConvolvedDistributions gives the shares of a law, ComposedDistributions the summaries of a tree, and ReproductionNumber R by generation. The example below also uses Distributions, ReparameterisedDistributions, ConvolvedDistributions, CairoMakie, AlgebraOfGraphics, DataFramesMeta, and ComposedDistributions.

## Concentration from an offspring law

ConvolvedDistributions' `top_share` gives the share of transmission caused by the most infectious share of cases. Its `top_fraction` is the inverse: the share of cases behind a share of transmission.

```julia
using ReproductionNumber, Distributions, ReparameterisedDistributions
using ReproductionNumber: Generations
using ConvolvedDistributions: top_share, top_fraction

R = 2.5
laws = [reparameterise(NegativeBinomial; mean = R, dispersion = k)
    for k in (0.16, 1.0, 10.0)]
[top_share(law; top = 0.2) for law in laws]
```

```ansi
3-element Vector{Float64}:
 0.9029878002316062
 0.5803082049146188
 0.41406671503359965
```

With `k = 0.16`, the most infectious 20% of cases cause about 90% of transmission, and with `k = 10` about 41%.

```julia
[top_fraction(law; share = 0.8) for law in laws]
```

```ansi
3-element Vector{Float64}:
 0.13470943084990852
 0.3629737609329447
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
            top_share(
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

![](txumswv.png){width=600px height=450px}

The smaller `k`, the faster the share of transmission rises with the share of cases.

## Transmission trees

A tree is a named tuple `(; individuals, children)` of column tables, as from the ComposedDistributions branching composer. The summaries read the `individuals` columns `id`, `parent`, `generation`, `birth_time` and `open`, where each individual is a case and `open` marks cases whose children were cut off by a stopping rule. A table traced by hand works the same way.

```julia
cases = (;
    id = 1:6, parent = [0, 1, 1, 2, 2, 3],
    generation = [0, 1, 1, 2, 2, 2],
    birth_time = [0.0, 4.0, 5.0, 8.0, 9.0, 10.0],
    open = [false, false, false, true, true, true],
)
tree = (; individuals = cases, children = (;))
reproduction_number(Generations(), tree)
```

```ansi
2-element Vector{Float64}:
 2.0
 1.5
```

[`Generations`](/lib/public#ReproductionNumber.Generations) leaves out the open last generation, whose offspring are unknown.

ComposedDistributions' `chain_summary` gives the size, number of generations, duration and fate of the tree.

```julia
using ComposedDistributions: chain_summary, cluster_share, offspring_counts
chain_summary(tree)
```

```ansi
(size = 6, generations = 3, duration = 10.0, extinct = false)
```

The chain is not extinct, because its last generation is open. Over many trees, the mean of `chain_summary(t).extinct` gives the share that ended on their own, and `cluster_share` the share of clusters larger than a given size.

The number of secondary cases of each closed case is a law of its own, so the shares of an offspring law apply to an observed tree too.

```julia
observed = fit(DiscreteNonParametric, offspring_counts(tree; open = false))
top_share(observed; top = 1 / 3)
```

```ansi
0.4
```

In this tree, the most infectious third of cases caused 40% of the transmission.
