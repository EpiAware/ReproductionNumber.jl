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

@doc raw"""
The dominant eigenvalue and eigenvectors of a next-generation matrix.

For new-infection rates ``F``, transitions ``V`` and a growth rate ``r``,
this is the dominant eigenvalue ``\lambda`` of ``K = F (rI + V)^{-1}`` with
its right eigenvector ``w`` and left eigenvector ``u``,
normalised so that ``\sum_i w_i = 1`` and ``u^\top w = 1``.
At ``r = 0``, ``\lambda`` is ``R_0``, ``w`` is the mix of new infections
across the infected stages, and ``u`` their reproductive values.

The derivatives of all three are exact on every AD backend.
The eigenproblem ``F x = \lambda (rI + V) x`` is solved on plain values,
then one Newton step on its equations is taken from that solution with the
Jacobian held at its plain value.
The step leaves the values unchanged, and by the implicit function theorem
its derivative is that of the eigenvalue and eigenvectors.
It needs only products of plain matrices with the inputs, not a solve
on differentiated matrices.

# Arguments

  - `F`: the new-infection rates into the infected stages.
  - `V`: the transitions between and out of the infected stages.

# Keyword Arguments

  - `r`: the growth rate, zero by default.

# Examples

```jldoctest
julia> using ReproductionNumber

julia> β, σ, γ = 0.5, 0.2, 0.25;

julia> F = [0.0 β; 0.0 0.0]; V = [σ 0.0; -σ γ];

julia> λ, w, u = ReproductionNumber.next_generation_eigen(F, V);

julia> λ ≈ β / γ
true

julia> w ≈ [1.0, 0.0]
true
```
"""
function next_generation_eigen(
        F::AbstractMatrix{<:Real}, V::AbstractMatrix{<:Real}; r::Real = 0
    )
    B = V .+ r .* _identity(V)
    x0, λ0, y0, Jx, Jy = _eigen_solution(F, B)

    # Right vector and eigenvalue: (F - λB) x = 0 with 1'Bx = 1.
    Gx = vcat((F - λ0 .* B) * x0, sum(B * x0) - 1)
    step = Jx * Gx
    x = x0 .- step[1:(end - 1)]
    λ = λ0 - step[end]
    w = B * x

    # Left vector: (F - λB)'y = 0 with y'w = 1.
    Gy = vcat(permutedims(F - λ0 .* B) * y0, dot(y0, w) - 1)
    u = y0 .- (Jy * Gy)[1:(end - 1)]
    return λ, w, u
end

# A plain identity matrix the size of V.
_identity(V) = [i == j ? 1.0 : 0.0 for i in axes(V, 1), j in axes(V, 2)]

# The plain dominant solution of F x = λ B x and its left counterpart, with
# the inverse Jacobians of the Newton steps in `next_generation_eigen`.
function _eigen_pair(F, B)
    K = F / B
    eK = eigen(K)
    i = argmax(real.(eK.values))
    λ = real(eK.values[i])
    w = real.(eK.vectors[:, i])
    w = w ./ sum(w)
    eL = eigen(permutedims(K))
    u = real.(eL.vectors[:, argmax(real.(eL.values))])
    u = u ./ dot(u, w)
    x = B \ w
    A = F - λ .* B
    Jx = inv([A -(B * x); permutedims(permutedims(B) * ones(size(B, 1))) 0])
    Jy = inv([permutedims(A) -(permutedims(B) * u); permutedims(w) 0])
    return x, λ, u, Jx, Jy
end

const _eigen_solution = nondifferentiable(_eigen_pair)
