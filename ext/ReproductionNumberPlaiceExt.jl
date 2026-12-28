# The log transform Wren samples a continuous RenewalSeries through: a
# series of positive infections, of any shape, to a vector on the real line
# and back. A product of InfectionNoise's normal laws, such as seeding days,
# takes the same transform.
module ReproductionNumberPlaiceExt

using ReproductionNumber: PositiveNormal, RenewalSeries
using Plaice: optic_vec
import Plaice: from_unconstrained_vec, to_unconstrained_vec,
    unconstrained_optic_vec, unconstrained_vec_length
using Distributions: Continuous, Product
import Plaice: inverse, with_logabsdet_jacobian

# Infections to their logs, as a vector.
struct LogVec{S}
    size::S
end
(::LogVec)(x) = vec(map(log, x))
function with_logabsdet_jacobian(t::LogVec, x)
    y = t(x)
    return (y, -sum(y))
end
inverse(t::LogVec) = ExpArray(t.size)

# Logs back to infections, in the shape of the series.
struct ExpArray{S}
    size::S
end
(t::ExpArray)(y) = reshape(map(exp, y), t.size)
with_logabsdet_jacobian(t::ExpArray, y) = (t(y), sum(y))
inverse(t::ExpArray) = LogVec(t.size)

# A product of the normal laws kept above 0 that InfectionNoise returns. The
# generic transform, element by element, is several times slower.
const PositiveSeries = Union{
    RenewalSeries{N, Continuous} where {N},
    Product{Continuous, <:PositiveNormal},
}

to_unconstrained_vec(d::PositiveSeries) = LogVec(size(d))
from_unconstrained_vec(d::PositiveSeries) = ExpArray(size(d))
unconstrained_vec_length(d::PositiveSeries) = length(d)
unconstrained_optic_vec(d::PositiveSeries) = optic_vec(d)

end
