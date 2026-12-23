# Summaries of transmission trees, and the analytical share of transmission
# from an offspring law.
#
# A tree is a named tuple `(; cases, contacts)`, as from `rand` of a
# ComposedDistributions branching process. Its `cases` are a vector of rows or
# a column table, read for `id`, `parent`, `generation`, `infection_time` and
# `open`, where `open` is true for a case whose contacts were cut off by a
# stopping rule, so its offspring are unknown. An index case's `parent` is
# `missing`, or any value that is not a case's `id`.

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
           generation = [0, 1, 1, 2, 2, 2], infection_time = [0.0, 4, 5, 8, 9, 10],
           open = [false, false, false, true, true, true]);

julia> reproduction_number(Generations(), (; cases, contacts = (;)))
2-element Vector{Float64}:
 2.0
 1.5
```
"""
struct Generations <: ReproductionMethod end

@doc raw"""
R by generation from the `cases` table of `tree`, over the generations that
have closed cases.

# Arguments

  - `method`: a [`Generations`](@ref) method.
  - `tree`: a `(; cases, contacts)` named tuple, its `cases` rows or columns.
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

@doc raw"""
The size, number of generations, duration and extinction of one transmission
chain.

`size` is the number of cases, `generations` the number of generations,
`duration` the time from the first to the last infection, and `extinct` is
true when no case is open, so the chain ended on its own.

# Arguments

  - `tree`: a `(; cases, contacts)` named tuple, its `cases` rows or columns.

# Examples

```jldoctest
julia> using ReproductionNumber

julia> cases = (; id = 1:3, parent = [0, 1, 1], generation = [0, 1, 1],
           infection_time = [0.0, 4.0, 6.5], open = [false, false, false]);

julia> chain_summary((; cases, contacts = (;)))
(size = 3, generations = 2, duration = 6.5, extinct = true)
```
"""
function chain_summary(tree::NamedTuple)
    cases = _cases(tree)
    gens = cases.generation
    times = cases.infection_time
    return (;
        size = length(cases.id),
        generations = maximum(gens) - minimum(gens) + 1,
        duration = maximum(times) - minimum(times),
        extinct = !any(cases.open),
    )
end

@doc raw"""
The share of outbreaks that went extinct: that ended with no open case.

# Arguments

  - `trees`: a vector of `(; cases, contacts)` named tuples.

# Examples

```jldoctest
julia> using ReproductionNumber

julia> tree(open) = (; cases = (; id = 1:2, parent = [0, 1], generation = [0, 1],
           infection_time = [0.0, 5.0], open = [false, open]), contacts = (;));

julia> extinction_share([tree(false), tree(true), tree(false)])
0.6666666666666666
```
"""
function extinction_share(trees::AbstractVector{<:NamedTuple})
    return count(tree -> chain_summary(tree).extinct, trees) / length(trees)
end

@doc raw"""
The share of transmission caused by the most infectious `top` share of
cases.

For an offspring law with mean ``R``, cases are ranked by their number of
secondary cases ``Z``, with the `top` share split within the boundary
value ``z^*``, the `1 - top` quantile:

```math
\frac{1}{R}\left(\sum_{z > z^*} z\, p(z) + z^* \left(\mathrm{top} - P(Z > z^*)\right)\right).
```

From a tree, the closed cases are ranked by their number of infectees, in
the same way, as in
[Lloyd-Smith et al. (2005)](https://doi.org/10.1038/nature04153).

# Arguments

  - `law`: the offspring law, any law with `mean` and `pdf`, or a
    `(; cases, contacts)` tree; see [Laws](@ref laws).

# Keyword Arguments

  - `top`: the share of cases, between 0 and 1.

# Examples

```jldoctest
julia> using ReproductionNumber, Distributions

julia> R, k = 2.5, 0.16;

julia> round(transmission_share(NegativeBinomial(k, k / (k + R)); top = 0.2); digits = 3)
0.903
```
"""
function transmission_share(law; top::Real)
    _check_offspring_law(law; unary = (mean,), binary = (pdf,))
    _check_top(top)
    _check_transmission(mean(law))
    # The boundary sets the length of a sum, so the whole share is worked out
    # again on each replay of a compiled ReverseDiff tape.
    return _replayed_law(_transmission_share, law, top)
end

function _transmission_share(law, top)
    R = float(mean(law))
    z = _upper_quantile(law, top)
    mass, transmission = _up_to(law, z)
    share = (R - transmission + z * (top - (1 - mass))) / R
    return clamp(share, zero(share), one(share))
end

function transmission_share(tree::NamedTuple; top::Real)
    _check_top(top)
    Z = _closed_infectees(tree)
    _check_tree_transmission(Z)
    return _ranked_share(Z, top)
end

@doc raw"""
The smallest share of cases that causes the `top` share of transmission.

This is the inverse of [`transmission_share`](@ref): one gives the share of
transmission from a share of cases, the other the share of cases behind a
share of transmission, so
`transmission_share(law; top = case_share(law; top = q)) ≈ q`.

# Arguments

  - `law`: the offspring law, any law with `mean` and `pdf`, or a
    `(; cases, contacts)` tree; see [Laws](@ref laws).

# Keyword Arguments

  - `top`: the share of transmission, between 0 and 1.

# Examples

```jldoctest
julia> using ReproductionNumber, Distributions

julia> law = NegativeBinomial(0.16, 0.16 / 2.66);

julia> case_share(law; top = transmission_share(law; top = 0.2)) ≈ 0.2
true
```
"""
function case_share(law; top::Real)
    _check_offspring_law(law; unary = (mean,), binary = (pdf,))
    _check_top(top)
    _check_transmission(mean(law))
    # As for `transmission_share`, the whole share is replayed.
    return _replayed_law(_case_share, law, top)
end

function _case_share(law, top)
    R = float(mean(law))
    z = _transmission_quantile(law, top)
    mass, transmission = _up_to(law, z)
    # Cases with more than z secondary cases, then a share of those with z.
    share = (1 - mass) + (top * R - (R - transmission)) / z
    return clamp(share, zero(share), one(share))
end

function case_share(tree::NamedTuple; top::Real)
    _check_top(top)
    Z = sort(_closed_infectees(tree); rev = true)
    _check_tree_transmission(Z)
    target = top * sum(Z)
    acc = zero(target)
    for (i, z) in enumerate(Z)
        acc + z >= target && return (i - 1 + (target - acc) / z) / length(Z)
        acc += z
    end
    return one(target)
end

@doc raw"""
The share of clusters whose size exceeds `size`.

A cluster is a transmission chain: an index case, whose parent is not a
case in the tree, and all the cases descended from it.
One tree can hold several clusters, and a vector of trees pools the
clusters of all of them.
A cluster with open cases counts at its size so far, so for an outbreak
still growing the share is a lower bound.

# Arguments

  - `trees`: a `(; cases, contacts)` tree, or a vector of them.

# Keyword Arguments

  - `size`: the cluster size to exceed.

# Examples

```jldoctest
julia> using ReproductionNumber

julia> cases = (; id = 1:6, parent = [0, 1, 1, 0, 0, 5],
           generation = [0, 1, 1, 0, 0, 1], infection_time = [0.0, 3, 4, 1, 2, 6],
           open = falses(6));

julia> cluster_share((; cases, contacts = (;)); size = 1)
0.6666666666666666
```
"""
function cluster_share(tree::NamedTuple; size::Integer)
    return cluster_share([tree]; size = size)
end

function cluster_share(trees::AbstractVector{<:NamedTuple}; size::Integer)
    sizes = reduce(vcat, (_cluster_sizes(_cases(tree)) for tree in trees))
    return count(>(size), sizes) / length(sizes)
end

# The size of each cluster, following each case's parents to its index case.
function _cluster_sizes(cases)
    parent_of = Dict(zip(cases.id, cases.parent))
    root(id) = haskey(parent_of, parent_of[id]) ? root(parent_of[id]) : id
    counts = Dict{eltype(cases.id), Int}()
    for id in cases.id
        r = root(id)
        counts[r] = get(counts, r, 0) + 1
    end
    return collect(values(counts))
end

# The number of infectees of each closed case.
function _closed_infectees(tree)
    cases = _cases(tree)
    return _infectees(cases)[.!cases.open]
end

# The cases of a tree as columns, from a vector of rows or a column table.
_cases(tree) = _columns(tree.cases)
_columns(cases) = cases
function _columns(rows::AbstractVector{<:NamedTuple{K}}) where {K}
    return NamedTuple{K}(map(k -> getfield.(rows, k), K))
end

# The share of the total from the largest `top` share of `Z`.
function _ranked_share(Z, top)
    sorted = sort(Z; rev = true)
    n = top * length(sorted)
    whole = floor(Int, n)
    part = whole < length(sorted) ? (n - whole) * sorted[whole + 1] : 0
    return (sum(sorted[1:whole]) + part) / sum(sorted)
end

# The probability mass and the transmission, `z p(z)`, summed over 0:z.
function _up_to(law, z)
    mass = sum(j -> pdf(law, j), 0:z)
    transmission = sum(j -> j * pdf(law, j), 0:z)
    return mass, transmission
end

# A law with no transmission has no share of it to rank.
function _check_transmission(R)
    R > 0 || throw(
        ArgumentError("the offspring law has mean 0, so no transmission")
    )
    return nothing
end

# As for a law with mean 0, a tree whose closed cases infect no one has no
# transmission to share out.
function _check_tree_transmission(Z)
    sum(Z) > 0 || throw(
        ArgumentError(
            "the closed cases of the tree infect no one, so no transmission"
        )
    )
    return nothing
end

function _check_top(top)
    0 < top <= 1 || throw(ArgumentError("top must be in (0, 1], got $top"))
    return nothing
end

# The boundary value of the top `top` share of cases: the smallest z with
# P(Z > z) <= top. It reads only `pdf`, so any offspring law works.
function _upper_quantile(law, top)
    z, above = 0, 1 - pdf(law, 0)
    # Stop where the mass left is round-off, whose size does not shrink
    # with `top`, or where the tail has run out.
    while above > top && above > 4 * eps(one(above)) &&
            !_tail_done(law, z, above, one(above))
        z += 1
        above -= pdf(law, z)
    end
    return z
end

# The largest z whose cases and those above cause at least the `top` share
# of transmission.
function _transmission_quantile(law, top)
    R = float(mean(law))
    remaining, z = R, 0
    while remaining - z * pdf(law, z) >= top * R && remaining > 4 * eps(R) &&
            !_tail_done(law, z, remaining, R)
        remaining -= z * pdf(law, z)
        z += 1
    end
    return z
end

# A law with a largest value ends there, whatever gaps its support has. For
# one without, a zero probability past the mean ends the tail only once the
# share left, `left` of `whole`, is small: a mixture can have a gap whose
# probabilities are below the smallest float with more mass beyond it. Past
# `_far(law)` the mass left is below that size, whatever the sums say.
function _tail_done(law, z, left, whole)
    top = _largest(law)
    isfinite(top) && return z >= top
    (z > mean(law) && iszero(pdf(law, z))) || return false
    return left <= _TAIL_LEFT * whole || z > _far(law)
end

# The share of the total left past a gap that the sums may drop.
const _TAIL_LEFT = sqrt(eps())

# A value past which less than `_TAIL_LEFT` of the mass lies, from Markov's
# bound.
_far(law) = float(mean(law)) / _TAIL_LEFT

_largest(law) = applicable(maximum, law) ? maximum(law) : Inf
