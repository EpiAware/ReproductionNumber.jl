# User-journey scripts

Scripts from testing ReproductionNumber as a front end to ComposableRecurrences.
They are the raw material for the #91 docs page, not part of the package.

- `part1.jl`: generation-time forms (Distributions, masses, GenerationTime, ComposedDistributions, ModifiedDistributions, a built `Recurrence`) through `Incidence`, `Instantaneous`, `Case` and `GrowthRate`.
- `part2.jl`: `Incidence` with depletion, mixing, seeding and a time-varying generation time, against the same model written in ComposableRecurrences, with timings.
- `part3.jl`: `Offspring`, `extinction_probability` and `controlled` with a ComposedDistributions branching process, and its trees in the summaries.
- `part4.jl`: the same epidemic at both levels, simulated with `rand` and aggregated to daily counts, comparing the individual-level and renewal reproduction numbers.
- `lag0_table.jl`: the share of the generation time on lag 0 and the R recovered with lag 0 dropped, rescaled, or kept as a same-day term.

They ran in an environment with ReproductionNumber developed from this repository and the dev heads of ComposedDistributions, ModifiedDistributions, ComposableRecurrences, ConvolvedDistributions, CensoredDistributions, EpiAwareADTools and LoweredDistributions, and GenerationTime main.
