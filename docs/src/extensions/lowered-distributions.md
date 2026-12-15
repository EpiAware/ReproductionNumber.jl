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
