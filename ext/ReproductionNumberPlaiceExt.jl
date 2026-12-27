# The log transform Wren samples a continuous RenewalSeries through: a
# series of positive infections, of any shape, to a vector on the real line
# and back.
module ReproductionNumberPlaiceExt

using ReproductionNumber: RenewalSeries
using Plaice: optic_vec
import Plaice: from_unconstrained_vec, to_unconstrained_vec,
    unconstrained_optic_vec, unconstrained_vec_length
using Distributions: Continuous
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

const PositiveSeries = RenewalSeries{N, Continuous} where {N}

to_unconstrained_vec(d::PositiveSeries) = LogVec(size(d))
from_unconstrained_vec(d::PositiveSeries) = ExpArray(size(d))
unconstrained_vec_length(d::PositiveSeries) = length(d)
unconstrained_optic_vec(d::PositiveSeries) = optic_vec(d)

end
