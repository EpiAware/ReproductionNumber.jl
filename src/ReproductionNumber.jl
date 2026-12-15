@doc raw"""
    ReproductionNumber

Reproduction numbers from growth rates, incidence and offspring data,
through one entry point with methods selected by dispatch.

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
using ConvolvedDistributions: ConvolvedDistributions, compound, gl_integrate,
    pgf
using Distributions: Distributions, Bernoulli, ContinuousUnivariateDistribution,
    Dirac, DiscreteUnivariateDistribution, Gamma,
    UnivariateDistribution, insupport, mean, mgf, params, partype, pdf,
    quantile, var
using EpiAwareADTools: cdf_ad_safe, nondifferentiable
using LinearAlgebra: dot, eigen
using Random: AbstractRNG
using Roots: find_zero

const CR = ComposableRecurrences

# Register the standard EpiAware docstring conventions before any
# docstrings are defined (see src/docstrings.jl).
include("docstrings.jl")

export ReproductionMethod, reproduction_number
export GrowthRate, growth_rate
export Incidence
export Cori
export WallingaTeunis
export NextGeneration
export Offspring
export extinction_probability
export controlled
public Controlled
export end_of_outbreak
export Generations, chain_summary, extinction_share, transmission_share,
    case_share, cluster_share

include("reproduction_number.jl")
include("growth_rate.jl")
include("incidence.jl")
include("cori.jl")
include("wallinga_teunis.jl")
include("next_generation.jl")
include("offspring.jl")
include("extinction.jl")
include("controlled.jl")
include("end_of_outbreak.jl")
include("summaries.jl")

end # module ReproductionNumber
