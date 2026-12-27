# The log transform Turing samples a continuous RenewalSeries through: a
# series of positive infections, of any shape, to a vector on the real line
# and back.
module ReproductionNumberBijectorsExt

using ReproductionNumber: RenewalSeries
using Bijectors.VectorBijectors: optic_vec
import Bijectors.VectorBijectors: from_linked_vec, linked_optic_vec,
    linked_vec_length, to_linked_vec
using Distributions: Continuous
import Bijectors.VectorBijectors: inverse, with_logabsdet_jacobian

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

to_linked_vec(d::PositiveSeries) = LogVec(size(d))
from_linked_vec(d::PositiveSeries) = ExpArray(size(d))
linked_vec_length(d::PositiveSeries) = length(d)
linked_optic_vec(d::PositiveSeries) = optic_vec(d)

end
