@doc raw"""
    ReproductionNumber

Reproduction numbers from growth rates, incidence, compartmental models and
offspring data.

# Examples

```julia
using ReproductionNumber
```
"""
module ReproductionNumber

# All genuine module-scope `using`/`import` statements live here, in
# the main module file, rather than scattered across included files.
using DocStringExtensions: @template, DOCSTRING, EXPORTS, IMPORTS,
    TYPEDEF, TYPEDFIELDS, TYPEDSIGNATURES
using ComposableRecurrences: ComposableRecurrences, Recurrence
using ConvolvedDistributions: ConvolvedDistributions, compound, mixed, pgf
using Distributions: Distributions, Bernoulli, DiscreteUnivariateDistribution,
    Gamma, MixtureModel, cdf, mean, mgf, params, pdf, probs, support
using EpiAwareADTools: cdf_ad_safe, nondifferentiable, primal_distribution,
    safe_partype
using ForwardDiff: derivative
using LinearAlgebra: I, UniformScaling, dot, eigen, eigvals
using PrecompileTools: @compile_workload, @setup_workload
using Roots: A42, find_zero

const CR = ComposableRecurrences

# Register the standard EpiAware docstring conventions before any
# docstrings are defined (see src/docstrings.jl).
include("docstrings.jl")

export reproduction_number, growth_rate
export extinction_probability, controlled, end_of_outbreak
export chain_summary, extinction_share, transmission_share, case_share,
    cluster_share

# The method types are public but not exported, so they are written
# `ReproductionNumber.Instantaneous` or imported by name.
public ReproductionMethod, GrowthRate, Incidence, Instantaneous, Case, Implied,
    NextGeneration, Offspring, Generations

# The pieces the series methods share: infections and pressure, combined
# over strata and days, then divided.
public Transmission, transmission, combine, group_weights, Attribution, ByCause,
    ByPlace

# The next-generation eigen-decomposition, for packages that build on it.
public next_generation_eigen

include("reproduction_number.jl")
include("max_delay.jl")
include("growth_rate.jl")
include("incidence.jl")
include("instantaneous.jl")
include("case.jl")
include("transmission.jl")
include("implied.jl")
include("next_generation.jl")
include("offspring.jl")
include("extinction.jl")
include("controlled.jl")
include("end_of_outbreak.jl")
include("summaries.jl")
include("precompile.jl")

end # module ReproductionNumber
