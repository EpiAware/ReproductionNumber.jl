# [ReverseDiff](@id extension-reverse-diff)

A compiled ReverseDiff tape is recorded at one point and replayed at others.
The shares of [`transmission_share`](@ref) and [`case_share`](@ref) sum up to a boundary found from the offspring law, so a tape that kept the recorded boundary would replay a wrong value.
Loading ReverseDiff, which loads ChainRulesCore, makes each share one node of the tape, worked out again with its derivatives on each replay.
The law must be one that `EpiAwareADTools.map_params` can rebuild; another raises an error on a tape.

```@example reversediff
using ReproductionNumber, Distributions
using ReverseDiff, ForwardDiff

function share(θ)
    R, k = exp.(θ)
    return transmission_share(NegativeBinomial(k, k / (k + R)); top = 0.2)
end

recorded_at = log.([2.5, 0.16])
tape = ReverseDiff.compile(ReverseDiff.GradientTape(share, recorded_at))
θ = log.([4.0, 0.1])
ReverseDiff.gradient!(similar(θ), tape, θ) ≈ ForwardDiff.gradient(share, θ)
```
