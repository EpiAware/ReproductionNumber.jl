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
using Distributions: DiscreteUnivariateDistribution, mean

# Register the standard EpiAware docstring conventions before any
# docstrings are defined (see src/docstrings.jl).
include("docstrings.jl")

export ReproductionMethod, reproduction_number
export Offspring

include("reproduction_number.jl")
include("offspring.jl")

end # module ReproductionNumber
