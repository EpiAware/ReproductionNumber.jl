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
    at = Matrix{T}(I, size(S))
    M = zeros(T, size(S))
    lower = zero(T)
    for k in eachindex(m.breaks)
        width = m.breaks[k] - lower
        E = matrix_exp(S .* (c[k] * width))
        M += iszero(c[k]) ? at .* width : at * ((c[k] .* S) \ (E - I))
        at = at * E
        lower = m.breaks[k]
    end
    M -= at * inv(last(c) .* S)
    return NextGeneration(permutedims(inv(M)))
end

end
