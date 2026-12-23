# [LoweredDistributions](@id extension-lowered-distributions)

Loading LoweredDistributions lets [`NextGeneration`](@ref ReproductionNumber.NextGeneration) take a lowering of the infectious period in place of the transition matrix ``V``.
The stages of the lowering are the infected compartments, and ``V = -S^\top`` for its subgenerator ``S``, since ``S_{ij}`` is the rate from stage ``i`` to stage ``j``.

```@example lowered
using ReproductionNumber, LoweredDistributions, Distributions
using ReproductionNumber: NextGeneration

chain = lower(Gamma(3.0, 4.0 / 3.0))
β = 0.3
F = zeros(3, 3)
F[1, :] .= β
reproduction_number(NextGeneration(chain), F)
```

Each stage transmits at rate ``\beta``, so R0 is ``\beta`` times the mean infectious period of 4 days.

A `PiecewiseCTMC` scales its rates by a multiplier that changes with the time since infection, so it has no one ``V``.
Only ``V^{-1}`` enters R0, and it is the transpose of the expected time in each stage, ``\int_0^\infty P(t)\,dt`` over the transient stages.
`NextGeneration` sums that integral over the intervals.

```@example lowered
using LoweredDistributions: ctmc

base = ctmc(:e => (:i => 0.5,), :i => (:r => 0.5,))
faster = PiecewiseCTMC(base, [4.0], [1.0, 3.0])
reproduction_number(NextGeneration(faster), [0.0 1.0; 0.0 0.0])
```

From day 4 cases leave three times as fast, so R0 falls from 2 to about 1.46.
