# ReproductionNumber

Reproduction numbers from growth rates, incidence, compartmental models and offspring data.

## Why ReproductionNumber?
- Track how transmission changes over time from daily case counts, with its uncertainty.

- Get R from an epidemic growth rate, R0 from a compartmental model, or R from the number of secondary cases per case.

- Ask how much control an outbreak needs, and when it is likely over.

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
using ReproductionNumber, Distributions, CairoMakie
using ReproductionNumber: Incidence, Instantaneous

gt = [0.1, 0.3, 0.3, 0.2, 0.1]  # daily generation-time distribution
Rt = [fill(1.5, 20); fill(0.8, 20)]
cases = reproduction_number(Incidence(gt), Rt; history = fill(10.0, 5))

Rt_post = reproduction_number(
    Instantaneous(gt; window = 7), cases; history = fill(10.0, 5)
)
day = eachindex(Rt)
fig = Figure(size = (600, 300))
ax = Axis(fig[1, 1]; xlabel = "Day", ylabel = "Reproduction number")
band!(
    ax, day, quantile.(Rt_post, 0.025), quantile.(Rt_post, 0.975);
    color = (:steelblue, 0.3)
)
lines!(ax, day, mean.(Rt_post); color = :steelblue, label = "Estimate")
lines!(ax, day, Rt; color = :black, linestyle = :dash, label = "True")
axislegend(ax)
fig
```

![](qzuzick.png){width=600px height=300px}

The line is the posterior mean and the band its 95% interval. The estimate follows the drop in transmission about a week late, because each estimate pools the 7 days up to it. The band is wide on the first days, when few cases have been seen.

## Related packages
- [ComposableRecurrences.jl](https://composablerecurrences.epiaware.org/) runs the renewal equation and other recursive quantities.

- [ConvolvedDistributions.jl](https://convolveddistributions.epiaware.org/stable/) gives the probability generating functions and compound laws behind the offspring methods. Whether an outbreak dies out is its `extinction_probability`, and the share of transmission from the most infectious cases is its `top_share`.

- [LoweredDistributions.jl](https://lowereddistributions.epiaware.org/stable/) turns a delay into a chain of compartments, from which `NextGeneration` gives R0.

- [GenerationTime.jl](https://epiaware.org/GenerationTime.jl/stable/) gives generation times, which every method here takes. A serial interval can be negative, so `Incidence`, `Instantaneous` and `Case` refuse one. `GrowthRate` takes one where its moment generating function exists, such as with a gamma incubation period, but not with a log-normal one.

- [DistributionsInference.jl](https://distributionsinference.epiaware.org/stable/) fits those inputs; the documentation shows how.

## Where to learn more
- [GitHub Repository](https://github.com/EpiAware/ReproductionNumber.jl)

## Contributing

We welcome contributions and new contributors! Please open an issue or pull request on [GitHub](https://github.com/EpiAware/ReproductionNumber.jl). This package follows [ColPrac](https://github.com/SciML/ColPrac) and is formatted with [Runic](https://github.com/fredrikekre/Runic.jl).

## How to cite

If you use ReproductionNumber in your work, please cite it. Citation metadata lives in `CITATION.cff` in the repository root, which GitHub renders as a "Cite this repository" button on the [repository page](https://github.com/EpiAware/ReproductionNumber.jl).

## Code of conduct

Please note that the ReproductionNumber project is released with a [Contributor Code of Conduct](https://github.com/EpiAware/.github/blob/main/CODE_OF_CONDUCT.md). By contributing, you agree to abide by its terms.
