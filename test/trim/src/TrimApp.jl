module TrimApp

using Distributions: Gamma
using ReproductionNumber: GrowthRate, growth_rate, reproduction_number

function (@main)(args::Vector{String})
    method = GrowthRate(Gamma(2.5, 2.0))
    println(Core.stdout, round(reproduction_number(method, 0.1); digits = 6))
    println(Core.stdout, round(growth_rate(method, 1.5); digits = 6))
    return 0
end

end
