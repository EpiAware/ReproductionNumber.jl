"""
    ReproductionNumber

A fresh EpiAware package. Replace this skeleton with the package's API.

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

# Register the standard EpiAware docstring conventions before any
# docstrings are defined (see src/docstrings.jl).
include("docstrings.jl")

end # module ReproductionNumber
