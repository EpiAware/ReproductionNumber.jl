# R by generation from a transmission tree. ComposedDistributions has the
# other tree summaries, and ConvolvedDistributions the shares of an
# offspring law.
#
# A tree is a named tuple `(; individuals, children)`, as from `rand` of a
# ComposedDistributions branching process. Its `individuals`, the cases, are
# a vector of rows or a column table, read for `id`, `parent`, `generation`,
# `birth_time` and `open`, where `open` is true for a case whose children
# were cut off by a stopping rule, so its offspring are unknown. An index
# case's `parent` is `missing`, or any value that is not a case's `id`.

@doc raw"""
R by generation, from a transmission tree.

``R_g`` is the mean number of infectees of the cases in generation ``g``.
Open cases, whose contacts were cut off by a stopping rule, are left out,
and so is a generation with no other cases, such as the last, censored
generation.

# Examples

```jldoctest
julia> using ReproductionNumber

julia> using ReproductionNumber: Generations

julia> cases = (; id = 1:6, parent = [0, 1, 1, 2, 2, 3],
           generation = [0, 1, 1, 2, 2, 2], birth_time = [0.0, 4, 5, 8, 9, 10],
           open = [false, false, false, true, true, true]);

julia> reproduction_number(Generations(), (; individuals = cases, children = (;)))
2-element Vector{Float64}:
 2.0
 1.5
```
"""
struct Generations <: ReproductionMethod end

@doc raw"""
R by generation from the `individuals` table of `tree`, over the generations
that have closed cases.

# Arguments

  - `method`: a [`Generations`](@ref) method.
  - `tree`: a `(; individuals, children)` named tuple, or its `individuals`
    as rows or columns.

# Examples

```jldoctest
julia> using ReproductionNumber

julia> using ReproductionNumber: Generations

julia> cases = (; id = 1:3, parent = [0, 1, 1], generation = [0, 1, 1],
           birth_time = [0.0, 4, 5], open = [false, true, true]);

julia> reproduction_number(Generations(), (; individuals = cases, children = (;)))
1-element Vector{Float64}:
 2.0
```
"""
function reproduction_number(::Generations, tree::NamedTuple)
    cases = _cases(tree)
    infectees = _infectees(cases)
    closed = .!cases.open
    gens = sort(unique(cases.generation[closed]))
    return map(gens) do g
        in_g = closed .& (cases.generation .== g)
        sum(infectees[in_g]) / count(in_g)
    end
end

# The number of infectees of each case, from the `parent` column.
function _infectees(cases)
    counts = Dict{eltype(cases.id), Int}()
    for parent in cases.parent
        ismissing(parent) || (counts[parent] = get(counts, parent, 0) + 1)
    end
    return [get(counts, id, 0) for id in cases.id]
end

# The individuals of a tree as columns, from a vector of rows or a column table.
_cases(tree) = _columns(tree.individuals)
_columns(cases) = cases
function _columns(rows::AbstractVector{<:NamedTuple{K}}) where {K}
    return NamedTuple{K}(map(k -> getfield.(rows, k), K))
end
