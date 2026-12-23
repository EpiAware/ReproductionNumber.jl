# NextGeneration from a LoweredDistributions lowering: the infected
# compartments are the stages of the lowering. Its subgenerator S is a CTMC
# generator, with S[i, j] the rate from stage i to stage j, while V acts on a
# column of compartments, so V = -S'.
module ReproductionNumberLoweredDistributionsExt

using ReproductionNumber: ReproductionNumber, NextGeneration
using EpiAwareADTools: matrix_exp
using LinearAlgebra: I
using LoweredDistributions: AbstractLowering, PiecewiseCTMC, subgenerator

function ReproductionNumber.NextGeneration(m::AbstractLowering)
    return NextGeneration(-permutedims(subgenerator(m)))
end

# A piecewise chain has no one V, as its rates change with the time since
# infection. Only V^{-1} enters R0, and V^{-1} = M', with M[i, j] the
# expected time in stage j from a start in stage i, the integral of
# exp(S t). For a piecewise chain that integral is a sum over the intervals,
# each taken from where the chain is at the start of the interval.
function ReproductionNumber.NextGeneration(m::PiecewiseCTMC)
    c = m.multipliers
    last(c) > 0 || throw(
        ArgumentError(
            "the last multiplier of the piecewise chain is zero, so its " *
                "cases stay infected for ever"
        )
    )
    S = float.(subgenerator(m.chain))
    T = promote_type(eltype(S), float(eltype(c)), float(eltype(m.breaks)))
    n = size(S, 1)
    at = Matrix{T}(I, n, n)
    M = zeros(T, n, n)
    lower = zero(T)
    for k in eachindex(m.breaks)
        E, integral = _exp_and_integral(S .* c[k], m.breaks[k] - lower)
        M += at * integral
        at = at * E
        lower = m.breaks[k]
    end
    M -= at * inv(last(c) .* S)
    return NextGeneration(permutedims(inv(M)))
end

# exp(A w) and its integral over [0, w], from the blocks of the exponential
# of [A w  I w; 0 0]. This holds as A goes to zero, where A \ (exp(A w) - I)
# loses its digits.
function _exp_and_integral(A, width)
    n = size(A, 1)
    Z = zero(A)
    block = [A .* width Matrix{eltype(A)}(I, n, n) .* width; Z Z]
    E = matrix_exp(block)
    return E[1:n, 1:n], E[1:n, (n + 1):(2n)]
end

end
