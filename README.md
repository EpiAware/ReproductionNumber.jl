# ReproductionNumber <img src="docs/src/assets/logo.svg" width="150" alt="ReproductionNumber logo" align="right">

<!-- badges:start -->
| **Documentation** | **Build Status** | **Code Quality** | **License & DOI** | **Downloads** |
|:-----------------:|:----------------:|:----------------:|:-----------------:|:-------------:|
| [![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://epiaware.org/ReproductionNumber.jl/stable/) [![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://epiaware.org/ReproductionNumber.jl/dev/) | [![Test](https://github.com/EpiAware/ReproductionNumber.jl/actions/workflows/test.yaml/badge.svg?branch=main)](https://github.com/EpiAware/ReproductionNumber.jl/actions/workflows/test.yaml) [![codecov](https://codecov.io/gh/EpiAware/ReproductionNumber.jl/graph/badge.svg)](https://codecov.io/gh/EpiAware/ReproductionNumber.jl) [![AD](https://github.com/EpiAware/ReproductionNumber.jl/actions/workflows/ad.yaml/badge.svg?branch=main)](https://github.com/EpiAware/ReproductionNumber.jl/actions/workflows/ad.yaml) | [![code style: runic](https://img.shields.io/badge/code_style-%E1%9A%B1%E1%9A%A2%E1%9A%BE%E1%9B%81%E1%9A%B2-black)](https://github.com/fredrikekre/Runic.jl) [![Aqua QA](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl) [![JET](https://img.shields.io/badge/%E2%9C%88%EF%B8%8F%20tested%20with%20-%20JET.jl%20-%20red)](https://github.com/aviatesk/JET.jl) | [![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT) | [![Downloads](https://img.shields.io/badge/dynamic/json?url=http%3A%2F%2Fjuliapkgstats.com%2Fapi%2Fv1%2Ftotal_downloads%2FReproductionNumber&query=total_requests&label=Downloads)](https://juliapkgstats.com/pkg/ReproductionNumber) [![Downloads](https://img.shields.io/badge/dynamic/json?url=http%3A%2F%2Fjuliapkgstats.com%2Fapi%2Fv1%2Fmonthly_downloads%2FReproductionNumber&query=total_requests&suffix=%2Fmonth&label=Downloads)](https://juliapkgstats.com/pkg/ReproductionNumber) |

| ForwardDiff | ReverseDiff (tape) | ReverseDiff (compiled) | Enzyme forward | Enzyme reverse | Mooncake reverse | Mooncake forward |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| [![cov ForwardDiff](https://codecov.io/gh/EpiAware/ReproductionNumber.jl/graph/badge.svg?flag=ad-forwarddiff)](https://app.codecov.io/gh/EpiAware/ReproductionNumber.jl?flags%5B0%5D=ad-forwarddiff) | [![cov ReverseDiff](https://codecov.io/gh/EpiAware/ReproductionNumber.jl/graph/badge.svg?flag=ad-reversediff)](https://app.codecov.io/gh/EpiAware/ReproductionNumber.jl?flags%5B0%5D=ad-reversediff) | [![cov ReverseDiff compiled](https://codecov.io/gh/EpiAware/ReproductionNumber.jl/graph/badge.svg?flag=ad-reversediff-compiled)](https://app.codecov.io/gh/EpiAware/ReproductionNumber.jl?flags%5B0%5D=ad-reversediff-compiled) | [![cov Enzyme forward](https://codecov.io/gh/EpiAware/ReproductionNumber.jl/graph/badge.svg?flag=ad-enzyme-forward)](https://app.codecov.io/gh/EpiAware/ReproductionNumber.jl?flags%5B0%5D=ad-enzyme-forward) | [![cov Enzyme reverse](https://codecov.io/gh/EpiAware/ReproductionNumber.jl/graph/badge.svg?flag=ad-enzyme-reverse)](https://app.codecov.io/gh/EpiAware/ReproductionNumber.jl?flags%5B0%5D=ad-enzyme-reverse) | [![cov Mooncake reverse](https://codecov.io/gh/EpiAware/ReproductionNumber.jl/graph/badge.svg?flag=ad-mooncake-reverse)](https://app.codecov.io/gh/EpiAware/ReproductionNumber.jl?flags%5B0%5D=ad-mooncake-reverse) | [![cov Mooncake forward](https://codecov.io/gh/EpiAware/ReproductionNumber.jl/graph/badge.svg?flag=ad-mooncake-forward)](https://app.codecov.io/gh/EpiAware/ReproductionNumber.jl?flags%5B0%5D=ad-mooncake-forward) |
<!-- badges:end -->

Reproduction numbers from growth rates, incidence and offspring data, through one function.

## Why ReproductionNumber?

- One entry point, `reproduction_number(method, x)`, with each method selected by its type through multiple dispatch.
- Methods are transforms built on existing distribution and recurrence packages, with no new machinery.
- Clear dimensions: a scalar maps to a scalar, a vector is over time, and a matrix is strata by time.
- No fitting and no dependence on a probabilistic programming language: estimate inputs elsewhere and pass them in.

## Getting started

See [documentation](https://epiaware.org/ReproductionNumber.jl/stable/) for a full walkthrough.

```julia
using ReproductionNumber, Distributions

gt = Gamma(2.5, 2.0)
reproduction_number(GrowthRate(gt), 0.1)    # R from a growth rate

R, k = 2.0, 0.5
law = NegativeBinomial(k, k / (k + R))
extinction_probability(law; generations = 100)
```

## Related packages

- [ComposableRecurrences.jl](https://composablerecurrences.epiaware.org/) is the engine for the renewal equation and other recursive quantities.
- [ConvolvedDistributions.jl](https://convolveddistributions.epiaware.org/stable/) gives the probability generating functions and compound laws behind the offspring methods.
- [LoweredDistributions.jl](https://lowereddistributions.epiaware.org/stable/) turns a delay into a chain of compartments, from which `NextGeneration` gives R0.
- [GenerationTime.jl](https://epiaware.org/GenerationTime.jl/stable/) gives the generation and serial intervals these methods take.
- [DistributionsInference.jl](https://distributionsinference.epiaware.org/stable/) fits those inputs; the documentation shows how.

## Where to learn more

- [GitHub Discussions](https://github.com/EpiAware/ReproductionNumber.jl/discussions)
- [GitHub Repository](https://github.com/EpiAware/ReproductionNumber.jl)

<!-- standard-sections:start -->
<!-- MANAGED by EpiAwarePackageTools.scaffold — do not edit between the
     markers. These standard sections are re-rendered on every update;
     edit the package-owned sections outside them, or CITATION.cff. -->

## Contributing

We welcome contributions and new contributors! Please open an issue or pull request on [GitHub](https://github.com/EpiAware/ReproductionNumber.jl). This package follows [ColPrac](https://github.com/SciML/ColPrac) and is formatted with [Runic](https://github.com/fredrikekre/Runic.jl).

## How to cite

If you use ReproductionNumber in your work, please cite it. Citation metadata lives in [`CITATION.cff`](https://github.com/EpiAware/ReproductionNumber.jl/blob/main/CITATION.cff), which GitHub renders as a "Cite this repository" button on the repository page.

## Code of conduct

Please note that the ReproductionNumber project is released with a [Contributor Code of Conduct](https://github.com/EpiAware/.github/blob/main/CODE_OF_CONDUCT.md). By contributing, you agree to abide by its terms.
<!-- standard-sections:end -->
