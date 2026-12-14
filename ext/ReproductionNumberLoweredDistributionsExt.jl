# NextGeneration from a LoweredDistributions lowering: the infected
# compartments are the stages of the lowering. Its subgenerator S is a CTMC
# generator, with S[i, j] the rate from stage i to stage j, while V acts on a
# column of compartments, so V = -S'.
module ReproductionNumberLoweredDistributionsExt

using ReproductionNumber: ReproductionNumber, NextGeneration
using LoweredDistributions: LoweredDistributions, subgenerator

function ReproductionNumber.NextGeneration(m::LoweredDistributions.AbstractLowering)
    return NextGeneration(-permutedims(subgenerator(m)))
end

end
