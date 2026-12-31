# ReproductionNumber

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

```ansi
0.6403882032022077
```

## Related packages
- [ComposableRecurrences.jl](https://github.com/EpiAware/ComposableRecurrences.jl) is the engine for the renewal equation and other recursive quantities.

- [DistributionsInference.jl](https://github.com/EpiAware/DistributionsInference.jl) can fit the inputs these transforms take; the documentation shows how.

## Where to learn more
- [GitHub Discussions](https://github.com/EpiAware/ReproductionNumber.jl/discussions)

- [GitHub Repository](https://github.com/EpiAware/ReproductionNumber.jl)

## Contributing

We welcome contributions and new contributors! Please open an issue or pull request on [GitHub](https://github.com/EpiAware/ReproductionNumber.jl). This package follows [ColPrac](https://github.com/SciML/ColPrac) and is formatted with [Runic](https://github.com/fredrikekre/Runic.jl).

## How to cite

If you use ReproductionNumber in your work, please cite it. Citation metadata lives in [`CITATION.cff`](https://github.com/EpiAware/ReproductionNumber.jl/blob/main/CITATION.cff), which GitHub renders as a "Cite this repository" button on the repository page.

## Code of conduct

Please note that the ReproductionNumber project is released with a [Contributor Code of Conduct](https://github.com/EpiAware/.github/blob/main/CODE_OF_CONDUCT.md). By contributing, you agree to abide by its terms.
