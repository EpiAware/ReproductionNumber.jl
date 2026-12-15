@doc raw"""
The case reproduction number, from case onset times and a generation time
(GT).

With ``w`` the daily GT masses on lags ``1, \dots, L`` (zero elsewhere), the
probability that case ``j`` infected case ``i`` is

```math
p_{ij} = \frac{w(t_i - t_j)}{\sum_{k \ne i} w(t_i - t_k)},
```

and the reproduction number of case ``j`` is ``R_j = \sum_i p_{ij}``.
A case with no possible infector, such as the index case, infects no row.
The `masses` field holds ``w``.

`Case(gt; lags)` discretises `gt` with ComposableRecurrences'
`delay_masses`; a continuous `gt` needs `using CensoredDistributions` first.
`Case(masses)` takes the daily GT masses directly.

The daily Rt is the mean of ``R_j`` over the cases with onset on each day:

```julia
days = unique(onsets)
Rt = [mean(R[onsets .== d]) for d in days]
```

# Examples

```jldoctest
julia> using ReproductionNumber

julia> m = Case([0.5, 0.5]);

julia> reproduction_number(m, [0, 1, 2])
3-element Vector{Float64}:
 1.5
 0.5
 0.0
```

# References

Wallinga J, Teunis P (2004). Different epidemic curves for severe acute
respiratory syndrome reveal similar impacts of control measures.
*American Journal of Epidemiology* 160(6), 509–516.
"""
struct Case{W <: AbstractVector{<:Real}} <: ReproductionMethod
    "The daily GT masses on lags 1, 2, …"
    masses::W
    function Case(gt; lags::Integer)
        masses = CR.delay_masses(gt, lags)
        return new{typeof(masses)}(masses)
    end
    function Case(masses::AbstractVector{<:Real})
        return new{typeof(masses)}(masses)
    end
end

@doc raw"""
R for each case, from the onset days of the cases.

The output has one value per case, in the order of `onsets`.

# Arguments

  - `method`: a [`Case`](@ref) method.
  - `onsets`: the onset day of each case.
"""
function reproduction_number(
        method::Case, onsets::AbstractVector{<:Integer}
    )
    w = method.masses
    # W[i, j]: the GT mass at the lag from case j to case i.
    W = [_mass_at(w, ti - tj) for ti in onsets, tj in onsets]
    # A case with no possible infector keeps a zero row. This comes from
    # the onsets, not the masses, so it is constant under AD.
    L = length(w)
    no_infector = [!any(tj -> 1 <= ti - tj <= L, onsets) for ti in onsets]
    P = W ./ (sum(W; dims = 2) .+ no_infector)
    return vec(sum(P; dims = 1))
end

# The GT mass at `lag`, zero outside 1:length(w).
_mass_at(w, lag) = 1 <= lag <= length(w) ? w[lag] : zero(eltype(w))
