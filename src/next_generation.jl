@doc raw"""
R0 from the next-generation matrix of a compartmental model.

For a model with infected compartments, ``F`` holds the rates of new
infections into them and ``V`` the transitions between and out of them.
R0 is the spectral radius of the next-generation matrix,

```math
R_0 = \rho\left(F V^{-1}\right),
```

the dominant eigenvalue, which is real for a non-negative ``F V^{-1}``.
The `V` field holds ``V``.

The eigenvalue is found on plain values, then evaluated as
``u^\top F v / u^\top V v`` with the dominant eigenvectors ``u`` and ``v``
of ``F v = \lambda V v`` held fixed.
This gives its exact derivative on every AD backend without differentiating
an eigensolver.

`NextGeneration(m)` takes a LoweredDistributions lowering `m` of the
infectious period, such as `lower(Gamma(3.0, 4 / 3))`, whose stages are the
infected compartments, with ``V = -S^\top`` for its subgenerator ``S``,
since ``S_{ij}`` is the rate from stage ``i`` to stage ``j``.

# Examples

```jldoctest
julia> using ReproductionNumber

julia> using ReproductionNumber: NextGeneration

julia> β, σ, γ = 0.5, 0.2, 0.25;

julia> F = [0.0 β; 0.0 0.0];

julia> V = [σ 0.0; -σ γ];

julia> reproduction_number(NextGeneration(V), F) ≈ β / γ
true
```
"""
struct NextGeneration{M <: AbstractMatrix{<:Real}} <: ReproductionMethod
    "The transition matrix of the infected compartments."
    V::M
end

@doc raw"""
R0 as the dominant eigenvalue of ``F V^{-1}``.

A matrix `F` gives a scalar.
A vector of matrices, for transmission that varies over time, gives a
vector.

# Arguments

  - `method`: a [`NextGeneration`](@ref) method.
  - `F`: the new-infection rates into the infected compartments.
"""
function reproduction_number(method::NextGeneration, F::AbstractMatrix{<:Real})
    V = method.V
    u, v = _dominant_vectors(F, V)
    return dot(u, F * v) / dot(u, V * v)
end

function reproduction_number(
        method::NextGeneration, F::AbstractVector{<:AbstractMatrix{<:Real}}
    )
    return map(Ft -> reproduction_number(method, Ft), F)
end

# The eigenvector of the eigenvalue with the largest real part, which for a
# non-negative matrix is the spectral radius, also when others tie with it
# in modulus.
function _dominant_vector(K)
    e = eigen(K)
    return real.(e.vectors[:, argmax(real.(e.values))])
end

# The left and right dominant vectors of F v = λ V v. With K = F V⁻¹, a
# left eigenvector u of K already has u'F = λ u'V, and a right eigenvector
# w of K gives v = V⁻¹ w.
function _perron_vectors(F, V)
    K = F / V
    u = _dominant_vector(permutedims(K))
    v = V \ _dominant_vector(K)
    return u, v
end

# The same on plain values, held out of differentiation.
const _dominant_vectors = nondifferentiable(_perron_vectors)
