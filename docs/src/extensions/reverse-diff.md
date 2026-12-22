# [ReverseDiff](@id extension-reverse-diff)

A compiled ReverseDiff tape is recorded at one point and replayed at others, and a value held out of differentiation keeps the value it had where the tape was recorded.
Loading ReverseDiff, which loads ChainRulesCore, makes such values in ReproductionNumber nodes of the tape that are worked out again on each replay.

The number of days a generation time is discretised on is one of them.
A tape keeps the number it was recorded with, so pass `max_delay` to set it.
Without one, a replay at parameters whose generation time needs more days than were recorded, beyond `cutoff`, raises an error that asks for `max_delay`.

```@example reversediff
using ReproductionNumber, Distributions, CensoredDistributions
using ReverseDiff, ForwardDiff
using ReproductionNumber: Instantaneous

incidence = 10.0 .* exp.(0.05 .* (1:20))
function mean_R(θ)
    gt = Gamma(exp(θ[1]), exp(θ[2]))
    m = Instantaneous(gt; window = 7, max_delay = 25)
    R = reproduction_number(m, incidence; history = fill(8.0, 25))
    return sum(mean.(R))
end

recorded_at = [log(2.5), log(2.0)]
tape = ReverseDiff.compile(ReverseDiff.GradientTape(mean_R, recorded_at))
θ = [log(3.0), log(1.8)]
replayed = ReverseDiff.gradient!(similar(θ), tape, θ)
replayed ≈ ForwardDiff.gradient(mean_R, θ)
```
