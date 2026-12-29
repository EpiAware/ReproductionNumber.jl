@doc raw"""
    ReproductionNumber

Turn growth rates, case counts, compartmental models and offspring data into
reproduction numbers.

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
using Distributions: Distributions, ArrayLikeVariate, Bernoulli, Continuous,
    ContinuousUnivariateDistribution, Discrete, DiscreteUnivariateDistribution,
    Distribution, Gamma, LogNormal, MixtureModel, Normal, ValueSupport, cdf,
    cquantile, scale, shape,
    invlogccdf, invlogcdf, logccdf, logcdf, logpdf, mean, mgf, params, probs,
    support, truncated
using EpiAwareADTools: cdf_ad_safe, has_own_method, logccdf_ad_safe,
    logcdf_ad_safe, logpdf_ad_safe, nondifferentiable, primal,
    primal_distribution, safe_partype
using ForwardDiff: derivative
using LinearAlgebra: Diagonal, I, UniformScaling, dot, eigen, eigvals
using PrecompileTools: @compile_workload, @setup_workload
using Random: AbstractRNG
using Roots: A42, find_zero

const CR = ComposableRecurrences

# Register the standard EpiAware docstring conventions before any
# docstrings are defined (see src/docstrings.jl).
include("docstrings.jl")

export reproduction_number, growth_rate
export controlled, end_of_outbreak

# The method types are public but not exported, so they are written
# `ReproductionNumber.Instantaneous` or imported by name.
public ReproductionMethod, GrowthRate, Incidence, Instantaneous, Case,
    NextGeneration, Offspring, Generations

# The next-generation eigen-decomposition, for packages that build on it.
public next_generation_eigen

# The law of an infection series around the renewal equation, and its noise.
public RenewalSeries, InfectionNoise, infection_sd

include("number_arrays.jl")
include("reproduction_number.jl")
include("max_delay.jl")
include("growth_rate.jl")
include("incidence.jl")
include("instantaneous.jl")
include("case.jl")
include("next_generation.jl")
include("offspring.jl")
include("controlled.jl")
include("end_of_outbreak.jl")
include("generations.jl")
include("infection_noise.jl")
include("renewal_series.jl")
include("precompile.jl")

end # module ReproductionNumber
