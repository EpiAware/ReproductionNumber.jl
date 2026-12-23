# ReproductionNumber

Reproduction numbers from growth rates, incidence, compartmental models and offspring data.

## Why ReproductionNumber?
- Track how transmission changes over time from daily case counts, with its uncertainty.

- Get R from an epidemic growth rate, R0 from a compartmental model, or R from the number of secondary cases per case.

- Ask whether an outbreak will die out, how much control it needs, and when it is likely over.

- Measure superspreading: the share of transmission caused by the most infectious cases.

- Pass in distributions fitted with any tool.

- Results are plain numbers or distributions.

## Getting started

Install ReproductionNumber from GitHub:

```julia
using Pkg
Pkg.add(url = "https://github.com/EpiAware/ReproductionNumber.jl")
```

See the [documentation](https://reproductionnumber.epiaware.org/dev/). The [methods table](https://reproductionnumber.epiaware.org/dev/tutorials/#which-reproduction-number) shows which method gives R0, Rt or R under control.

Here we simulate an outbreak whose reproduction number drops from 1.5 to 0.8. We then estimate the time-varying reproduction number back from the cases, with its uncertainty. `history` holds the daily cases before the first day, one per day of the generation time, because the first estimates depend on them. It has no default, since a silent guess at past cases would bias R.

```julia
using ReproductionNumber, Distributions
using ReproductionNumber: Incidence, Instantaneous

gt = [0.1, 0.3, 0.3, 0.2, 0.1]  # daily generation-time distribution
Rt = [fill(1.5, 20); fill(0.8, 20)]
cases = reproduction_number(Incidence(gt), Rt; history = fill(10.0, 5))

Rt_post = reproduction_number(
    Instantaneous(gt; window = 7), cases; history = fill(10.0, 5)
)
day = [10, 20, 30, 40]
lower = quantile.(Rt_post[day], 0.025)
upper = quantile.(Rt_post[day], 0.975)
round.([day mean.(Rt_post[day]) lower upper]; digits = 2)
```

```ansi
4×4 Matrix{Float64}:
 10.0  1.5  1.32  1.7
 20.0  1.5  1.41  1.6
 30.0  0.8  0.74  0.86
 40.0  0.8  0.72  0.89
```

```
4×4 Matrix{Float64}:
 10.0  1.5  1.32  1.7
 20.0  1.5  1.41  1.6
 30.0  0.8  0.74  0.86
 40.0  0.8  0.72  0.89
```

Each row gives the day, the posterior mean and the 95% interval. The estimate tracks the drop in transmission.

## Related packages
- [ComposableRecurrences.jl](https://composablerecurrences.epiaware.org/) runs the renewal equation and other recursive quantities.

- [ConvolvedDistributions.jl](https://convolveddistributions.epiaware.org/stable/) gives the probability generating functions and compound laws behind the offspring methods.

- [LoweredDistributions.jl](https://lowereddistributions.epiaware.org/stable/) turns a delay into a chain of compartments, from which `NextGeneration` gives R0.

- [GenerationTime.jl](https://epiaware.org/GenerationTime.jl/stable/) gives the generation and serial intervals these methods take.

- [DistributionsInference.jl](https://distributionsinference.epiaware.org/stable/) fits those inputs; the documentation shows how.

## Where to learn more
- [GitHub Discussions](https://github.com/EpiAware/ReproductionNumber.jl/discussions)

- [GitHub Repository](https://github.com/EpiAware/ReproductionNumber.jl)

## Contributing

We welcome contributions and new contributors! Please open an issue or pull request on [GitHub](https://github.com/EpiAware/ReproductionNumber.jl). This package follows [ColPrac](https://github.com/SciML/ColPrac) and is formatted with [Runic](https://github.com/fredrikekre/Runic.jl).

## How to cite

If you use ReproductionNumber in your work, please cite it. Citation metadata lives in `CITATION.cff` in the repository root, which GitHub renders as a "Cite this repository" button on the [repository page](https://github.com/EpiAware/ReproductionNumber.jl).

## Code of conduct

Please note that the ReproductionNumber project is released with a [Contributor Code of Conduct](https://github.com/EpiAware/.github/blob/main/CODE_OF_CONDUCT.md). By contributing, you agree to abide by its terms.
