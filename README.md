# ReproductionNumber <picture><source media="(prefers-color-scheme: dark)" srcset="docs/src/assets/logo-dark.svg"><img src="docs/src/assets/logo.svg" width="150" alt="ReproductionNumber logo" align="right"></picture>

<!-- badges:start -->
| **Documentation** | **Build Status** | **Code Quality** | **License & DOI** | **Downloads** |
|:-----------------:|:----------------:|:----------------:|:-----------------:|:-------------:|
| [![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://reproductionnumber.epiaware.org/stable/) [![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://reproductionnumber.epiaware.org/dev/) | [![Test](https://github.com/EpiAware/ReproductionNumber.jl/actions/workflows/test.yaml/badge.svg?branch=main)](https://github.com/EpiAware/ReproductionNumber.jl/actions/workflows/test.yaml) [![codecov](https://codecov.io/gh/EpiAware/ReproductionNumber.jl/graph/badge.svg)](https://codecov.io/gh/EpiAware/ReproductionNumber.jl) [![AD](https://github.com/EpiAware/ReproductionNumber.jl/actions/workflows/ad.yaml/badge.svg?branch=main)](https://github.com/EpiAware/ReproductionNumber.jl/actions/workflows/ad.yaml) | [![code style: runic](https://img.shields.io/badge/code_style-%E1%9A%B1%E1%9A%A2%E1%9A%BE%E1%9B%81%E1%9A%B2-black)](https://github.com/fredrikekre/Runic.jl) [![Aqua QA](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl) [![JET](https://img.shields.io/badge/%E2%9C%88%EF%B8%8F%20tested%20with%20-%20JET.jl%20-%20red)](https://github.com/aviatesk/JET.jl) | [![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT) | [![Downloads](https://img.shields.io/badge/dynamic/json?url=http%3A%2F%2Fjuliapkgstats.com%2Fapi%2Fv1%2Ftotal_downloads%2FReproductionNumber&query=total_requests&label=Downloads)](https://juliapkgstats.com/pkg/ReproductionNumber) [![Downloads](https://img.shields.io/badge/dynamic/json?url=http%3A%2F%2Fjuliapkgstats.com%2Fapi%2Fv1%2Fmonthly_downloads%2FReproductionNumber&query=total_requests&suffix=%2Fmonth&label=Downloads)](https://juliapkgstats.com/pkg/ReproductionNumber) |

| ForwardDiff | ReverseDiff (tape) | ReverseDiff (compiled) | Enzyme forward | Enzyme reverse | Mooncake reverse | Mooncake forward |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| [![cov ForwardDiff](https://codecov.io/gh/EpiAware/ReproductionNumber.jl/graph/badge.svg?flag=ad-forwarddiff)](https://app.codecov.io/gh/EpiAware/ReproductionNumber.jl?flags%5B0%5D=ad-forwarddiff) | [![cov ReverseDiff](https://codecov.io/gh/EpiAware/ReproductionNumber.jl/graph/badge.svg?flag=ad-reversediff)](https://app.codecov.io/gh/EpiAware/ReproductionNumber.jl?flags%5B0%5D=ad-reversediff) | [![cov ReverseDiff compiled](https://codecov.io/gh/EpiAware/ReproductionNumber.jl/graph/badge.svg?flag=ad-reversediff-compiled)](https://app.codecov.io/gh/EpiAware/ReproductionNumber.jl?flags%5B0%5D=ad-reversediff-compiled) | [![cov Enzyme forward](https://codecov.io/gh/EpiAware/ReproductionNumber.jl/graph/badge.svg?flag=ad-enzyme-forward)](https://app.codecov.io/gh/EpiAware/ReproductionNumber.jl?flags%5B0%5D=ad-enzyme-forward) | [![cov Enzyme reverse](https://codecov.io/gh/EpiAware/ReproductionNumber.jl/graph/badge.svg?flag=ad-enzyme-reverse)](https://app.codecov.io/gh/EpiAware/ReproductionNumber.jl?flags%5B0%5D=ad-enzyme-reverse) | [![cov Mooncake reverse](https://codecov.io/gh/EpiAware/ReproductionNumber.jl/graph/badge.svg?flag=ad-mooncake-reverse)](https://app.codecov.io/gh/EpiAware/ReproductionNumber.jl?flags%5B0%5D=ad-mooncake-reverse) | [![cov Mooncake forward](https://codecov.io/gh/EpiAware/ReproductionNumber.jl/graph/badge.svg?flag=ad-mooncake-forward)](https://app.codecov.io/gh/EpiAware/ReproductionNumber.jl?flags%5B0%5D=ad-mooncake-forward) |
<!-- badges:end -->

Turn growth rates, case counts, compartmental models and offspring data into reproduction numbers.

## Why ReproductionNumber?

- Track how transmission changes over time from daily case counts, with its uncertainty.
- Get R from an epidemic growth rate, R0 from a compartmental model, or R from the number of secondary cases per case.
- Ask how much control an outbreak needs, and when it is likely over.
- Pass in distributions fitted with any tool.
- Results are plain numbers or distributions.

## Getting started

Install ReproductionNumber from GitHub on Julia 1.13 or later:

```julia
using Pkg
Pkg.add(url = "https://github.com/EpiAware/ReproductionNumber.jl")
```

On Julia 1.12, `Pkg.add` cannot read the GitHub versions of the packages ReproductionNumber depends on, so use `Pkg.develop` instead:

```julia
using Pkg
Pkg.develop(url = "https://github.com/EpiAware/ReproductionNumber.jl")
```

The example below also uses Distributions and CairoMakie:

```julia
Pkg.add(["Distributions", "CairoMakie"])
```

See the [documentation](https://reproductionnumber.epiaware.org/dev/).
The [methods table](https://reproductionnumber.epiaware.org/dev/tutorials/#which-reproduction-number) shows which method gives R0, Rt or R under control.

Here we simulate an outbreak whose reproduction number drops from 1.5 to 0.8.
We then estimate the time-varying reproduction number back from the cases, with its uncertainty.
`history` holds the daily cases before the first day, because the first estimates depend on them.
It is one count per day of the generation time, or a single number for the same count every day.
It has no default, since a silent guess at past cases would bias R.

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

![Estimated reproduction number](docs/src/assets/readme-rt.png)

The line is the posterior mean and the band its 95% interval.
The estimate follows the drop in transmission about a week late, because each estimate pools the 7 days up to it.
The band is wide on the first days, when few cases have been seen.

## Related packages

- [ComposableRecurrences.jl](https://composablerecurrences.epiaware.org/) runs the renewal equation and other recursive quantities.
- [ConvolvedDistributions.jl](https://convolveddistributions.epiaware.org/stable/) gives the probability generating functions and compound laws behind the offspring methods.
  Whether an outbreak dies out is its `extinction_probability`, and the share of transmission from the most infectious cases is its `top_share`.
- [LoweredDistributions.jl](https://lowereddistributions.epiaware.org/stable/) turns a delay into a chain of compartments, from which `NextGeneration` gives R0.
- [GenerationTime.jl](https://epiaware.org/GenerationTime.jl/stable/) gives the generation times that `GrowthRate`, `Incidence`, `Instantaneous`, `Case` and `end_of_outbreak` take.
- [DistributionsInference.jl](https://distributionsinference.epiaware.org/stable/) fits those inputs; the documentation shows how.

## Where to learn more

- [GitHub Repository](https://github.com/EpiAware/ReproductionNumber.jl)

## Contributors

Thanks to everyone who has contributed.

<!-- ALL-CONTRIBUTORS-LIST:START - Do not remove or modify this section -->
<!-- prettier-ignore-start -->
<!-- markdownlint-disable -->
<table>
  <tbody>
    <tr>
      <td align="center" valign="top" width="14.28%"><a href="https://github.com/seabbs"><img src="https://avatars.githubusercontent.com/u/20317649?v=4" width="100px;" alt="Sam Abbott"/><br /><sub><b>Sam Abbott</b></sub></a><br /><a href="https://github.com/EpiAware/ReproductionNumber.jl/commits?author=seabbs" title="code">💻</a></td>
    </tr>
  </tbody>
</table>
<!-- markdownlint-restore -->
<!-- prettier-ignore-end -->

<!-- ALL-CONTRIBUTORS-LIST:END -->

<!-- standard-sections:start -->
<!-- MANAGED by EpiAwarePackageTools.scaffold — do not edit between the
     markers. These standard sections are re-rendered on every update;
     edit the package-owned sections outside them, or CITATION.cff. -->

## Contributing

We welcome contributions and new contributors!
Please open an issue or pull request on [GitHub](https://github.com/EpiAware/ReproductionNumber.jl).
This package follows [ColPrac](https://github.com/SciML/ColPrac) and is formatted with [Runic](https://github.com/fredrikekre/Runic.jl).

## How to cite

If you use ReproductionNumber in your work, please cite it.
Citation metadata lives in `CITATION.cff` in the repository root, which GitHub renders as a "Cite this repository" button on the [repository page](https://github.com/EpiAware/ReproductionNumber.jl).

## Code of conduct

Please note that the ReproductionNumber project is released with a [Contributor Code of Conduct](https://github.com/EpiAware/.github/blob/main/CODE_OF_CONDUCT.md).
By contributing, you agree to abide by its terms.
<!-- standard-sections:end -->
