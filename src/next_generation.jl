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
of ``F v = \lambda V v`` held fixed, as in
[`next_generation_eigen`](@ref ReproductionNumber.next_generation_eigen).
This gives its exact derivative on every AD backend without differentiating
an eigensolver.

`NextGeneration(m)` takes a LoweredDistributions lowering `m` of the
infectious period, such as `lower(Gamma(3.0, 4 / 3))`, whose stages are the
infected compartments, with ``V = -S^\top`` for its subgenerator ``S``,
since ``S_{ij}`` is the rate from stage ``i`` to stage ``j``.
A `PiecewiseCTMC`, whose rates change with the time since infection, has no
one ``V``; its ``V^{-1}`` is the transpose of the expected time in each
stage, ``\int_0^\infty P(t)\,dt`` over the transient stages.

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
    # A copy of its own, of one concrete number type (`_own_numbers`), so
    # Enzyme does not mistake a caller's untyped global `V` for an array that
    # may be differentiated, and the eigen step gets one number type.
    function NextGeneration(V::AbstractMatrix{<:Real})
        _check_exit_rates(V)
        own = _own_numbers(V, "V")
        return new{typeof(own)}(own)
    end
end

@doc raw"""
R0 as the dominant eigenvalue of ``F V^{-1}``.

A matrix `F` gives a scalar.
A vector of matrices, for transmission that varies over time, gives a
vector.

# Arguments

  - `method`: a [`NextGeneration`](@ref) method.
  - `F`: the new-infection rates into the infected compartments.

# Examples

```jldoctest
julia> using ReproductionNumber

julia> using ReproductionNumber: NextGeneration

julia> F = [1.0 0.5; 0.5 1.0];

julia> round(reproduction_number(NextGeneration([2.0 0.0; 0.0 1.0]), F); digits = 3)
1.183
```
"""
function reproduction_number(method::NextGeneration, F::AbstractMatrix{<:Real})
    F = _as_numbers(F, "F")
    x, _, y, _ = _plain_eigen(F, method.V)
    return _eigenvalue(F, method.V, x, y)
end

function reproduction_number(
        method::NextGeneration, F::AbstractVector{<:AbstractMatrix{<:Real}}
    )
    return map(Ft -> reproduction_number(method, Ft), F)
end

@doc raw"""
The dominant eigenvalue and eigenvectors of a next-generation matrix.

For new-infection rates ``F``, transitions ``V`` and a growth rate ``r``,
this is the dominant eigenvalue ``\lambda`` of ``K = F (rI + V)^{-1}`` with
its right eigenvector ``w`` and left eigenvector ``u``,
normalised so that ``\sum_i w_i = 1`` and ``u^\top w = 1``.
At ``r = 0``, ``\lambda`` is ``R_0``, ``w`` is the mix of new infections
across the infected stages, and ``u`` their reproductive values.

The derivatives of all three are exact on every AD backend.
The eigenproblem ``F x = \lambda (rI + V) x`` is solved on plain values.
The eigenvalue is then ``y^\top F x / y^\top (rI + V) x`` at the plain
left and right vectors ``y`` and ``x``, as for `reproduction_number`.
The eigenvectors take one Newton step on the eigen equations from the plain
solution, with the Jacobian held at its plain value.
The step leaves the values unchanged, and by the implicit function theorem
its derivative is that of the eigenvectors.
It needs only products of plain matrices with the inputs, not a solve
on differentiated matrices.

# Arguments

  - `F`: the new-infection rates into the infected stages.
  - `V`: the transitions between and out of the infected stages.

# Keyword Arguments

  - `r`: the growth rate, zero by default; it must be finite and above minus
    the slowest exit rate of the stages, the smallest real part of an
    eigenvalue of `V`, and may be negative for a declining epidemic.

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
@inline function next_generation_eigen(
        F::AbstractMatrix{<:Real}, V::AbstractMatrix{<:Real}; r::Real = 0
    )
    # A thin inlined method, so Enzyme sees where a caller's arrays come
    # from, such as an untyped global; the work is in the function it calls.
    return _next_generation_eigen(F, V, r)
end

function _next_generation_eigen(F, V, r)
    _check_growth_rate(V, r)
    B = V + r * I
    x0, λ0, y0, gap = _plain_eigen(F, B)
    λ = _eigenvalue(F, B, x0, y0)
    _check_simple(λ0, gap)
    Jx, Jy = _newton_jacobians(F, B, x0, λ0, y0)

    # Right vector: (F - λB) x = 0 with 1'Bx = 1.
    Gx = vcat((F - λ0 .* B) * x0, sum(B * x0) - 1)
    x = x0 .- (Jx * Gx)[1:(end - 1)]
    w = B * x

    # Left vector: (F - λB)'y = 0 with y'w = 1.
    Gy = vcat(permutedims(F - λ0 .* B) * y0, dot(y0, w) - 1)
    u = y0 .- (Jy * Gy)[1:(end - 1)]
    return λ, w, u
end

# r must be finite and above minus the slowest exit rate of the stages, so
# that (rI + V)⁻¹ exists. The rate is found on plain values.
function _check_growth_rate(V, r)
    isfinite(r) || throw(ArgumentError("r must be finite; got r = $r"))
    _check_exit_rates(V)
    bound = -_slowest_exit_rate(V)
    r > bound || throw(
        ArgumentError(
            "r must be above $(bound), minus the slowest exit rate of the " *
                "infected stages; got r = $r"
        )
    )
    return nothing
end

const _slowest_exit_rate = nondifferentiable(V -> minimum(real, eigvals(V)))

# V holds the rates out of the infected stages on its diagonal, the
# negative of the generator.
function _check_exit_rates(V)
    exits = view(V, CartesianIndex.(axes(V, 1), axes(V, 2)))
    all(>(0), exits) && return nothing
    throw(
        ArgumentError(
            "V needs the rates out of each infected stage on its diagonal, " *
                "positive, as in V = [σ 0; -σ γ]; a generator, with " *
                "negative rates on its diagonal, is -V, and a V with zeros " *
                "there may be F, so check the two are not swapped"
        )
    )
end

# F (rI + V)⁻¹ counts new infections, so it has no negative entry. V holds
# the rates out of the infected stages on its diagonal, the negative of the
# generator, so a diagonal that is not positive is the usual cause.
function _check_signs(K, B)
    tol = sqrt(eps(float(eltype(K)))) * max(maximum(abs, K), 1)
    all(>=(-tol), K) && return nothing
    _check_exit_rates(B)
    throw(
        ArgumentError(
            "F V⁻¹ has a negative entry, so it does not count new " *
                "infections; F needs non-negative rates"
        )
    )
end

# The dominant eigenvalue of F x = λ B x at fixed plain vectors x and y.
_eigenvalue(F, B, x, y) = dot(y, F * x) / dot(y, B * x)

# The plain dominant solution of F x = λ B x: the right vector x with
# B x = w, the eigenvector of K = F B⁻¹ with entries summing to one, and the
# left vector y of K with y'w = 1. The largest real part picks the spectral
# radius of a non-negative K, also when others tie with it in modulus.
# One eigendecomposition gives λ and w, and one linear solve the left vector.
function _eigen_pair(F, B)
    K = F / B
    _check_signs(K, B)
    eK = eigen(K)
    values = real.(eK.values)
    i = argmax(values)
    λ = values[i]
    # The gap to the next eigenvalue, zero when the dominant one is repeated.
    others = values[setdiff(eachindex(values), i)]
    gap = isempty(others) ? λ : λ - maximum(others)
    w = real.(eK.vectors[:, i])
    w = w ./ sum(w)
    # For a simple λ the left vector with y'w = 1 solves
    # (K' - λI + w w') y = w, whatever the other eigenvalues. A repeated
    # dominant eigenvalue may have a left vector orthogonal to w; any y with
    # y'w = 1 then gives λ = y'Fx / y'Bx, since F x = λ B x.
    simple = _is_simple(λ, gap)
    y = simple ? (permutedims(K) - λ * I + w * permutedims(w)) \ w : w
    y = y ./ dot(y, w)
    return B \ w, λ, y, gap
end

const _plain_eigen = nondifferentiable(_eigen_pair)

# Whether the dominant eigenvalue λ is simple: its gap to the next is more
# than round-off relative to λ, so it does not change when K is scaled.
# `_eigen_pair` and `_check_simple` share it, so they agree on every K.
_is_simple(λ, gap) = gap > sqrt(eps(one(float(λ)))) * λ

# The eigenvectors are determined only for a positive, simple dominant
# eigenvalue; otherwise the Newton Jacobians are singular. λ and the gap to
# the next eigenvalue are plain values, so the check is not traced by AD.
function _check_simple(λ, gap)
    λ > 0 || throw(
        ArgumentError(
            "F has no transmission, so the mix of new infections is not " *
                "determined"
        )
    )
    _is_simple(λ, gap) || throw(
        ArgumentError(
            "the dominant eigenvalue of F (rI + V)⁻¹ is repeated, so the mix " *
                "of new infections is not determined; the infected groups " *
                "do not mix"
        )
    )
    return nothing
end

# The inverse Jacobians of the Newton steps for the right and left vectors
# in `next_generation_eigen`, at the plain solution.
function _jacobians(F, B, x, λ, y)
    A = F - λ .* B
    w = B * x
    Jx = inv([A -(B * x); permutedims(permutedims(B) * ones(size(B, 1))) 0])
    Jy = inv([permutedims(A) -(permutedims(B) * y); permutedims(w) 0])
    return Jx, Jy
end

const _newton_jacobians = nondifferentiable(_jacobians)
