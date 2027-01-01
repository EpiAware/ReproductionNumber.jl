# R0 from a compartmental model

For a compartmental model, R0 is the spectral radius of the next-generation matrix $F V^{-1}$ ([Diekmann, Heesterbeek and Roberts, 2010](https://doi.org/10.1098/rsif.2009.0386)). $F$ holds the rates of new infections into the infected compartments, and $V$ the transitions between and out of them. [`NextGeneration`](/lib/public#ReproductionNumber.NextGeneration) takes $V$ and is applied to $F$. The example below also uses CairoMakie, AlgebraOfGraphics, and DataFramesMeta.

## SEIR

The infected compartments are E and I. New infections enter E at rate $\beta$ per infectious person, E moves to I at rate $\sigma$, and I recovers at rate $\gamma$.

```julia
using ReproductionNumber
using ReproductionNumber: NextGeneration

β, σ, γ = 0.5, 0.2, 0.25
F = [0.0 β; 0.0 0.0]
V = [σ 0.0; -σ γ]
reproduction_number(NextGeneration(V), F)
```

```ansi
2.0
```

This is $\beta / \gamma$, since everyone in E reaches I.

## A staged infectious period

A LoweredDistributions lowering of the infectious period gives $V$ directly, with one infected compartment per stage. See [LoweredDistributions](/extensions/lowered-distributions#extension-lowered-distributions).

## Two groups

With two groups mixing through a transmission matrix, R0 combines the within-group and between-group rates.

```julia
B = [0.4 0.1; 0.2 0.3]
reproduction_number(NextGeneration([γ 0.0; 0.0 γ]), B)
```

```ansi
2.0
```

Here R0 is 2: the largest eigenvalue of `B` is 0.5, and each infection lasts $1 / \gamma = 4$ days on average.

## Transmission over time

A vector of $F$ matrices, one per time, gives R0 over time.

```julia
Fs = [[0.0 b; 0.0 0.0] for b in (0.25, 0.5, 0.75)]
reproduction_number(NextGeneration(V), Fs)
```

```ansi
3-element Vector{Float64}:
 1.0
 2.0
 3.0
```

The result is differentiable in $F$ and $V$ on every AD backend the package tests.

R0 grows linearly with the transmission rate.

```julia
using CairoMakie, AlgebraOfGraphics, DataFramesMeta
set_theme!(theme_latexfonts(); fontsize = 14)

βs = collect(range(0.1, 1.0; length = 50))
R0 = reproduction_number(NextGeneration(V), [[0.0 b; 0.0 0.0] for b in βs])
df = DataFrame(beta = βs, R0 = R0)
draw(
    data(df) * mapping(:beta => "Transmission rate β", :R0 => "R0") *
        visual(Lines, linewidth = 2)
)
```

![](qzuzick.png){width=600px height=450px}

R0 is one where the transmission rate equals the recovery rate γ, 0.25.
