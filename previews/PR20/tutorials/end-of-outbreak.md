# End of an outbreak

After the last case, an outbreak can be declared over once further cases are unlikely. [`end_of_outbreak`](/lib/public#ReproductionNumber.end_of_outbreak) gives the probability that no case after a time is infected by the cases so far, from an offspring law and a generation time.

```julia
using ReproductionNumber, Distributions

R, k = 1.5, 0.5
law = NegativeBinomial(k, k / (k + R))
gt = Gamma(2.5, 2.0)
onsets = [0.0, 3.0, 5.0, 5.5, 9.0]
days = 10.0:5.0:40.0
[collect(days) round.(end_of_outbreak(law, gt, onsets; at = collect(days)); digits = 3)]
```

```ansi
7×2 Matrix{Float64}:
 10.0  0.152
 15.0  0.542
 20.0  0.892
 25.0  0.985
 30.0  0.998
 35.0  1.0
 40.0  1.0
```

The probability rises as time passes with no new cases. A common rule declares the outbreak over once it passes 0.95.

Overdispersion matters: at the same R, a smaller `k` means more cases infect no one, so the outbreak is more likely to be over.

```julia
[end_of_outbreak(NegativeBinomial(k, k / (k + R)), gt, onsets; at = 20.0)
    for k in (0.1, 0.5, 10.0)]
```

```ansi
3-element Vector{Float64}:
 0.9071522015666804
 0.8919949863327049
 0.8869207819105109
```
