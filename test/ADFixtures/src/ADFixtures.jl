# PACKAGE-OWNED — scaffold writes this once and never overwrites it.
#
# Minimal AD-fixture registry implementing the EpiAwarePackageTools
# `ADRegistry` contract: scenarios (each with a ForwardDiff reference), a
# backend list, and broken/skip bookkeeping, consumed by the shared harness
# (`test/ad/setup.jl`). Replace the placeholder scenario with the package's
# own differentiable log densities and add the backends it supports.
#
# If the package's log densities use EpiAwareADTools' AD-safe hooks
# (`cdf_ad_safe`, `primal`, ...), add scenarios here that exercise those
# paths so the per-backend matrix covers them. See
# https://github.com/EpiAware/EpiAwareADTools.jl.
module ADFixtures

using ADTypes: AutoForwardDiff, AutoReverseDiff, AutoEnzyme, AutoMooncake,
    AutoMooncakeForward
using DifferentiationInterface: DifferentiationInterface, Constant
import DifferentiationInterfaceTest as DIT
import ForwardDiff, ReverseDiff, Enzyme, Mooncake
using ReproductionNumber
using ReproductionNumber: Case, Generations, GrowthRate, Incidence,
    InfectionNoise, Instantaneous, NextGeneration, Offspring,
    RenewalSeries, ReproductionMethod, next_generation_eigen
using CensoredDistributions: CensoredDistributions
import ComposableRecurrences, ConvolvedDistributions, EpiAwareADTools
using Distributions: Distributions, Beta, Gamma, LogNormal, NegativeBinomial,
    Uniform, logpdf, mean, quantile, truncated

export scenarios, backends, broken_scenario_names,
    backend_broken_scenarios, backend_skip_scenarios

# ForwardDiff reference gradient for a scenario function.
function _reference(f, θ, contexts)
    return DifferentiationInterface.gradient(
        f, AutoForwardDiff(), θ, contexts...
    )
end

# A fixture-only elementwise method, so the skeleton's lift is tested
# under AD before any real method exists.
struct Double <: ReproductionMethod end
ReproductionNumber.reproduction_number(::Double, x::Real) = 2x

# Build a gradient scenario with an optional ForwardDiff reference.
function _scenario(f, θ, name, with_reference, contexts...)
    return DIT.Scenario{:gradient, :out}(
        f, θ, contexts...; name = name,
        res1 = with_reference ? _reference(f, θ, contexts) : nothing
    )
end

# The skeleton's lift from a scalar method to vectors and matrices.
function _skeleton_scenarios(with_reference)
    lifted_vector = θ -> sum(abs2, reproduction_number(Double(), θ))
    lifted_matrix = θ -> sum(
        abs2, reproduction_number(Double(), reshape(θ, 2, 2))
    )
    return [
        _scenario(
            lifted_vector, [0.5, 1.0, 1.5], "skeleton: lifted vector",
            with_reference
        ),
        _scenario(
            lifted_matrix, [0.5, 1.0, 1.5, 2.0], "skeleton: lifted matrix",
            with_reference
        ),
    ]
end

# The growth rate and the log shape and log scale of a Gamma GT.
const GROWTH0 = [0.1, log(2.5), log(2.0)]

# R from a growth rate. Positive parameters are on the log scale, so every
# input, including the zero vector the harness prepares with, is valid.
function _growth_rate_scenarios(with_reference)
    # (r, log shape, log scale) of a Gamma GT.
    closed = θ -> reproduction_number(
        GrowthRate(Gamma(exp(θ[2]), exp(θ[3]))), θ[1]
    )
    # The same GT discretised through ComposableRecurrences. The parameters
    # are offsets from `GROWTH0`, so the scenario is evaluated at zero:
    # compiled ReverseDiff tapes keep the branches taken where they are
    # recorded, which the harness does at zero parameters.
    discretised = function (θ)
        x = GROWTH0 .+ θ
        return reproduction_number(
            GrowthRate(Gamma(exp(x[2]), exp(x[3])); max_delay = 30), x[1]
        )
    end
    # A LogNormal GT has no `mgf`, so it is discretised on its default
    # length, the 0.999 quantile, held out of AD. The one scenario left on
    # the default: a compiled tape keeps the recorded length, and a replay
    # that needs more days raises an error that asks for `max_delay`.
    default_length = function (θ)
        x = GROWTH0 .+ θ
        gt = LogNormal(x[2], exp(x[3] - 1))
        return reproduction_number(GrowthRate(gt), x[1])
    end
    # A truncated GT runs to its upper bound.
    truncated_gt = function (θ)
        x = GROWTH0 .+ θ
        gt = truncated(LogNormal(x[2], exp(x[3] - 1)); upper = 12.0)
        return reproduction_number(GrowthRate(gt), x[1])
    end
    # Daily GT masses from a softmax, then a vector of growth rates.
    masses = function (θ)
        w = exp.(θ[2:4])
        m = GrowthRate(w ./ sum(w))
        return sum(reproduction_number(m, [θ[1], 2θ[1]]))
    end
    # The growth rate from (log R, log shape, log scale), as offsets from
    # R = 1.5 and the Gamma GT above. The root is found on plain values and
    # one Newton step carries the derivative.
    inverse = function (θ)
        x = [log(1.5), GROWTH0[2], GROWTH0[3]] .+ θ
        return growth_rate(GrowthRate(Gamma(exp(x[2]), exp(x[3]))), exp(x[1]))
    end
    # The same below R = 1, where the root is bracketed within the domain of
    # the mgf.
    inverse_below = function (θ)
        x = [log(0.8), GROWTH0[2], GROWTH0[3]] .+ θ
        return growth_rate(GrowthRate(Gamma(exp(x[2]), exp(x[3]))), exp(x[1]))
    end
    inverse_discretised = function (θ)
        x = [log(1.5), GROWTH0[2], GROWTH0[3]] .+ θ
        m = GrowthRate(Gamma(exp(x[2]), exp(x[3])); max_delay = 30)
        return growth_rate(m, exp(x[1]))
    end
    # The same Gamma GT in seconds, converted back to a rate per day: the
    # derivative may not depend on the time unit.
    inverse_seconds = function (θ)
        x = [log(1.5), GROWTH0[2], GROWTH0[3]] .+ θ
        gt = Gamma(exp(x[2]), 86400.0 * exp(x[3]))
        return 86400.0 * growth_rate(GrowthRate(gt), exp(x[1]))
    end
    # A recurrence with only its coupling fitted and the GT masses held in a
    # constant array, as a fit with a fixed generation time has them: the
    # growth rate at R = 1.2 and R at r = 0.1.
    coupling_only = function (θ)
        K = CASE_COUPLING .* exp.(reshape(θ, 2, 2))
        r = ComposableRecurrences.Recurrence(CASE_MASSES; coupling = K)
        m = GrowthRate(r)
        return growth_rate(m, 1.2) + reproduction_number(m, 0.1)
    end
    # R at a growth rate of zero, where a Uniform's mgf formula is 0 / 0.
    uniform_at_zero = function (θ)
        gt = Uniform(exp(θ[2]), exp(θ[2]) + exp(θ[3]))
        return reproduction_number(GrowthRate(gt), θ[1])
    end
    return [
        _scenario(
            inverse_seconds, zeros(3), "GrowthRate: growth_rate in seconds",
            with_reference
        ),
        _scenario(
            coupling_only, zeros(4),
            "GrowthRate: coupling only, constant masses", with_reference
        ),
        _scenario(
            uniform_at_zero, [0.0, 0.0, log(2.0)],
            "GrowthRate: Uniform GT at r = 0", with_reference
        ),
        _scenario(
            closed, [0.1, log(2.5), log(2.0)], "GrowthRate: closed form",
            with_reference
        ),
        _scenario(
            inverse, zeros(3), "GrowthRate: growth_rate closed form",
            with_reference
        ),
        _scenario(
            inverse_below, zeros(3), "GrowthRate: growth_rate below R = 1",
            with_reference
        ),
        _scenario(
            inverse_discretised, zeros(3),
            "GrowthRate: growth_rate discretised GT", with_reference
        ),
        _scenario(
            discretised, zeros(3),
            "GrowthRate: discretised GT", with_reference
        ),
        _scenario(
            default_length, zeros(3),
            "GrowthRate: default max_delay", with_reference
        ),
        _scenario(
            truncated_gt, zeros(3),
            "GrowthRate: truncated GT", with_reference
        ),
        _scenario(
            masses, [0.1, 0.0, 0.5, -0.2], "GrowthRate: GT masses",
            with_reference
        ),
    ]
end

# Rt over 10 days, then the log shape and log scale of a Gamma GT.
const INCIDENCE0 = [fill(1.2, 5); fill(0.9, 5); log(2.5); log(2.0)]

# Expected incidence from Rt. The parameters are offsets from `INCIDENCE0`,
# so the scenario is evaluated at zero, where compiled ReverseDiff tapes are
# recorded.
function _incidence_scenarios(with_reference)
    incidence = function (θ)
        x = INCIDENCE0 .+ θ
        # A given max_delay sets the number of days, so a compiled tape
        # replays at moved GT parameters.
        m = Incidence(Gamma(exp(x[11]), exp(x[12])); max_delay = 30)
        return sum(reproduction_number(m, x[1:10]; history = fill(10.0, 21)))
    end
    # The same through a GT law that is not a Distributions type.
    duck = function (θ)
        x = INCIDENCE0 .+ θ
        m = Incidence(DuckGT(Gamma(exp(x[11]), exp(x[12]))); max_delay = 30)
        return sum(reproduction_number(m, x[1:10]; history = fill(10.0, 21)))
    end
    # Susceptible depletion, in Rt and the log population.
    depletion = function (θ)
        x = INCIDENCE0[1:10] .+ θ[1:10]
        m = Incidence([0.2, 0.5, 0.3]; population = exp(log(200.0) + θ[11]))
        return sum(reproduction_number(m, x; history = fill(10.0, 3)))
    end
    # Seeded at the growth rate of the first Rt, in Rt and the log seed.
    seeded = function (θ)
        x = INCIDENCE0[1:10] .+ θ[1:10]
        m = Incidence([0.2, 0.5, 0.3])
        return sum(reproduction_number(m, x; seed = exp(log(10.0) + θ[11])))
    end
    # Imports on each of five days, in their logs, with the day-0 GT mass.
    imports = function (θ)
        m = Incidence(Gamma(2.5, 2.0); max_delay = 30)
        add = [exp.(log(5.0) .+ θ); zeros(5)]
        return sum(
            reproduction_number(
                m, fill(1.1, 10); history = fill(10.0, 31), add = add
            )
        )
    end
    # The gradient a user writes first: R over the GT's log shape and log
    # scale alone, with constant Rt and history beside them and the default
    # number of days.
    gt_only = function (θ, Rt, history)
        x = log.([2.5, 2.0]) .+ θ
        m = Incidence(Gamma(exp(x[1]), exp(x[2])))
        return sum(reproduction_number(m, Rt; history))
    end
    return [
        _scenario(
            incidence, zeros(12), "Incidence: Rt and GT", with_reference
        ),
        _scenario(
            gt_only, zeros(2), "Incidence: GT only", with_reference,
            Constant(fill(1.1, 20)), Constant(fill(10.0, 30))
        ),
        _scenario(imports, zeros(5), "Incidence: imports", with_reference),
        _scenario(
            duck, zeros(12), "Incidence: duck-typed GT", with_reference
        ),
        _scenario(
            depletion, zeros(11), "Incidence: depletion", with_reference
        ),
        _scenario(seeded, zeros(11), "Incidence: seeded", with_reference),
    ]
end

# A GT law that is not a Distributions type. It has the methods the
# discretised GT needs, and rebuilds itself on plain numbers so the GT length
# can be chosen under AD.
struct DuckGT{D}
    law::D
end
Distributions.cdf(d::DuckGT, x::Real) = Distributions.cdf(d.law, x)
Base.maximum(d::DuckGT) = maximum(d.law)
Base.minimum(d::DuckGT) = minimum(d.law)
function ComposableRecurrences.delay_masses(d::DuckGT, lags; width = 1)
    return ComposableRecurrences.delay_masses(d.law, lags; width)
end
function EpiAwareADTools.primal_distribution(d::DuckGT)
    return DuckGT(EpiAwareADTools.primal_distribution(d.law))
end

# Incidence for the instantaneous Rt scenario, and the log shape and log
# scale of its Gamma GT.
const INSTANTANEOUS_INCIDENCE = 10.0 .* exp.(0.05 .* (1:12))
const INSTANTANEOUS0 = [log(2.5), log(2.0)]

# Instantaneous Rt posterior means in the GT parameters, as offsets from
# `INSTANTANEOUS0` so the scenario is evaluated at zero, where compiled
# ReverseDiff tapes are recorded.
function _instantaneous_scenarios(with_reference)
    instantaneous = function (θ)
        x = INSTANTANEOUS0 .+ θ
        gt = Gamma(exp(x[1]), exp(x[2]))
        m = Instantaneous(gt; window = 4, max_delay = 15, cutoff = 0.02)
        post = reproduction_number(
            m, INSTANTANEOUS_INCIDENCE; history = fill(8.0, 15)
        )
        return sum(mean.(post))
    end
    # A max_delay past the default length, the 0.999 GT quantile, sets the
    # number of days, so a compiled tape replays at moved GT parameters.
    default_length = function (θ)
        x = INSTANTANEOUS0 .+ θ
        m = Instantaneous(
            Gamma(exp(x[1]), exp(x[2])); window = 4, max_delay = 30
        )
        post = reproduction_number(
            m, INSTANTANEOUS_INCIDENCE; history = fill(8.0, 21)
        )
        return sum(mean.(post))
    end
    # Posterior means in log-scale multipliers of `INSTANTANEOUS_INCIDENCE`,
    # for incidence that is itself modelled.
    from_incidence = function (θ)
        incidence = INSTANTANEOUS_INCIDENCE .* exp.(θ)
        m = Instantaneous([0.2, 0.5, 0.3]; window = 4)
        post = reproduction_number(m, incidence; history = fill(8.0, 3))
        return sum(mean.(post))
    end
    return [
        _scenario(instantaneous, zeros(2), "Instantaneous: GT", with_reference),
        _scenario(
            default_length, zeros(2),
            "Instantaneous: max_delay past the default", with_reference
        ),
        _scenario(
            from_incidence, zeros(12), "Instantaneous: incidence",
            with_reference
        ),
    ]
end

# Daily incidence for the case Rt scenario, and the log shape and log
# scale of its Gamma GT.
const CASE_INCIDENCE = [1.0, 0, 1, 2, 0, 1, 2, 1, 1, 1]
const CASE0 = [log(2.5), log(2.0)]
const CASE_COUPLED_INCIDENCE = [10.0 12 9 7 5 3; 4 6 8 9 6 2]
const CASE_COUPLING = [0.9 0.1; 0.5 0.5]
const CASE_MASSES = [0.6, 0.4]

# Case R in the GT parameters, as offsets from `CASE0` so the scenario is
# evaluated at zero, where compiled ReverseDiff tapes are recorded. The
# weights make the summary depend on the parameters.
function _case_scenarios(with_reference)
    case = function (θ)
        x = CASE0 .+ θ
        m = Case(Gamma(exp(x[1]), exp(x[2])); max_delay = 15, cutoff = 0.02)
        R = reproduction_number(m, CASE_INCIDENCE; history = zeros(14))
        return sum((1:10) .* R)
    end
    # A max_delay past the default length, the 0.999 GT quantile, sets the
    # number of days, so a compiled tape replays at moved GT parameters.
    default_length = function (θ)
        x = CASE0 .+ θ
        m = Case(Gamma(exp(x[1]), exp(x[2])); max_delay = 30)
        R = reproduction_number(m, CASE_INCIDENCE; history = zeros(21))
        return sum((1:10) .* R)
    end
    # Case R in log-scale multipliers of a growing incidence, for incidence
    # that is itself modelled.
    from_incidence = function (θ)
        incidence = INSTANTANEOUS_INCIDENCE .* exp.(θ)
        m = Case([0.2, 0.5, 0.3])
        R = reproduction_number(m, incidence; history = fill(8.0, 3))
        return sum((1:12) .* R)
    end
    # Case R for two strata with a non-symmetric coupling, through the
    # transposed backward pass, in log-scale multipliers of the incidence
    # and of the coupling entries.
    coupled = function (θ)
        incidence = CASE_COUPLED_INCIDENCE .* exp.(reshape(θ[1:12], 2, 6))
        K = CASE_COUPLING .* exp.(reshape(θ[13:16], 2, 2))
        m = Case([0.6, 0.4]; coupling = K)
        R = reproduction_number(m, incidence; history = fill(5.0, 2, 2))
        return sum((1:12) .* vec(R))
    end
    # Only the coupling fitted, with the incidence and masses held in
    # constant arrays, as a fit with a fixed generation time has them.
    coupling_only = function (θ)
        K = CASE_COUPLING .* exp.(reshape(θ, 2, 2))
        m = Case(CASE_MASSES; coupling = K)
        R = reproduction_number(
            m, CASE_COUPLED_INCIDENCE; history = fill(5.0, 2, 2)
        )
        return sum((1:12) .* vec(R))
    end
    return [
        _scenario(case, zeros(2), "Case: GT", with_reference),
        _scenario(coupled, zeros(16), "Case: coupling", with_reference),
        _scenario(
            coupling_only, zeros(4), "Case: coupling only, constant masses",
            with_reference
        ),
        _scenario(
            default_length, zeros(2), "Case: max_delay past the default",
            with_reference
        ),
        _scenario(from_incidence, zeros(12), "Case: incidence", with_reference),
    ]
end

# Log rates of the SEIR and two-group next-generation scenarios.
const SEIR0 = log.([0.5, 0.2, 0.25])
const GROUPS0 = log.([0.4, 0.1, 0.2, 0.3, 0.25])

# R0 from next-generation matrices, in log rates as offsets from `SEIR0` and
# `GROUPS0`, so each scenario is evaluated at zero, where compiled
# ReverseDiff tapes are recorded.
function _next_generation_scenarios(with_reference)
    seir = function (θ)
        β, σ, γ = exp.(SEIR0 .+ θ)
        F = [zero(β) β; zero(β) zero(β)]
        V = [σ zero(σ); -σ γ]
        return reproduction_number(NextGeneration(V), F)
    end
    groups = function (θ)
        x = exp.(GROUPS0 .+ θ)
        B = [x[1] x[2]; x[3] x[4]]
        γ = x[5]
        V = [γ zero(γ); zero(γ) γ]
        return reproduction_number(NextGeneration(V), B)
    end
    # The eigenvalue and both eigenvectors of the two-group matrix at a
    # positive growth rate, weighted so each enters the gradient.
    eigen_groups = function (θ)
        x = exp.(GROUPS0 .+ θ)
        F = [x[1] x[2]; x[3] x[4]]
        γ = x[5]
        V = [γ zero(γ); -0.05 γ + 0.1]
        λ, w, u = next_generation_eigen(F, V; r = 0.1)
        return λ + w[1] - 2 * w[2] + u[1] + 3 * u[2]
    end
    # The eigenvectors alone, with λ discarded, as a caller that needs only
    # the mix of new infections and the reproductive values does.
    eigen_vectors = function (θ)
        x = exp.(GROUPS0 .+ θ)
        F = [x[1] x[2]; x[3] x[4]]
        γ = x[5]
        V = [γ zero(γ); -0.05 γ + 0.1]
        _, w, u = next_generation_eigen(F, V; r = 0.05)
        return w[1] + u[2]
    end
    return [
        _scenario(seir, zeros(3), "NextGeneration: SEIR", with_reference),
        _scenario(
            groups, zeros(5), "NextGeneration: two groups", with_reference
        ),
        _scenario(
            eigen_groups, zeros(5), "next_generation_eigen: two groups",
            with_reference
        ),
        _scenario(
            eigen_vectors, zeros(5), "next_generation_eigen: vectors only",
            with_reference
        ),
    ]
end

# Log R, log k and the logit survival probability of the control scenario.
const CONTROL0 = [log(2.0), log(0.5), log(0.3 / 0.7)]

# Log a and log b of the Beta law for p in the shared-control scenario.
const CONTROL_BETA0 = log.([4.0, 2.0])

# The log pmf of a controlled negative binomial at 0 to 3 cases, as offsets
# from `CONTROL0`, so the scenario is evaluated at zero, where compiled
# ReverseDiff tapes are recorded.
function _controlled_scenarios(with_reference)
    control = function (θ)
        x = CONTROL0 .+ θ
        R, k = exp(x[1]), exp(x[2])
        p = 1 / (1 + exp(-x[3]))
        law = controlled(NegativeBinomial(k, k / (k + R)), p)
        return sum(n -> logpdf(law, n), 0:3)
    end
    # Extinction under a per-case p ~ Beta(a, b), in (log a, log b) as
    # offsets from `CONTROL_BETA0`.
    shared = function (θ)
        a, b = exp.(CONTROL_BETA0 .+ θ)
        law = controlled(NegativeBinomial(0.5, 0.5 / 4.5), Beta(a, b))
        return ConvolvedDistributions.extinction_probability(
            law; generations = 20
        )
    end
    # The log pmf at 0 to 3 cases with the offspring law and p ~ Beta(a, b)
    # both fitted, in (log R, log k, log a, log b) as offsets.
    fitted = function (θ)
        R, k = exp.(CONTROL0[1:2] .+ θ[1:2])
        a, b = exp.(CONTROL_BETA0 .+ θ[3:4])
        law = controlled(NegativeBinomial(k, k / (k + R)), Beta(a, b))
        return sum(n -> logpdf(law, n), 0:3)
    end
    return [
        _scenario(
            control, zeros(3), "controlled: NegBin logpdf", with_reference
        ),
        _scenario(
            shared, zeros(2), "controlled: extinction with Beta p",
            with_reference
        ),
        _scenario(
            fitted, zeros(4), "controlled: logpdf with law and Beta p fitted",
            with_reference
        ),
    ]
end

# Onsets for the end-of-outbreak scenario, and the log R, log k, log shape
# and log scale of its offspring law and generation time.
const EOO_ONSETS = [0.0, 3.0, 5.0, 5.5, 9.0]
const EOO0 = log.([1.5, 0.5, 2.5, 2.0])

# The end-of-outbreak probability, as offsets from `EOO0` so the scenario is
# evaluated at zero, where compiled ReverseDiff tapes are recorded.
function _end_of_outbreak_scenarios(with_reference)
    eoo = function (θ)
        R, k, a, b = exp.(EOO0 .+ θ)
        law = NegativeBinomial(k, k / (k + R))
        return end_of_outbreak(law, Gamma(a, b), EOO_ONSETS; at = 14.0)
    end
    # Several times `at`, built here, with the onsets held in a constant.
    eoo_times = function (θ)
        R, k, a, b = exp.(EOO0 .+ θ)
        law = NegativeBinomial(k, k / (k + R))
        at = [12.0, 14.0, 20.0] .* exp(θ[1])
        return sum(end_of_outbreak(law, Gamma(a, b), EOO_ONSETS; at = at))
    end
    return [
        _scenario(
            eoo, zeros(4), "end_of_outbreak: NegBin and Gamma GT",
            with_reference
        ),
        _scenario(
            eoo_times, zeros(4), "end_of_outbreak: several times",
            with_reference
        ),
    ]
end

# R from a negative binomial offspring law in (log R, log k).
function _offspring_scenarios(with_reference)
    offspring = function (θ)
        R, k = exp(θ[1]), exp(θ[2])
        law = NegativeBinomial(k, k / (k + R))
        return reproduction_number(Offspring(), law)
    end
    return [
        _scenario(
            offspring, log.([2.0, 0.5]), "Offspring: NegBin (log R, log k)",
            with_reference
        ),
    ]
end

# Infections and Rt over 8 days, 30 days of history, then the log shape and
# log scale of a Gamma GT and the log overdispersion.
const SERIES_DAYS = 8
const SERIES0 = [
    log.(10.0 .* exp.(0.05 .* (1:SERIES_DAYS)));
    fill(log(1.1), SERIES_DAYS); fill(log(8.0), 30);
    log(2.5); log(1.0); log(0.1)
]

# The law of an infection series, with the series, Rt, the history, the GT
# and the noise all fitted at once, as offsets from `SERIES0` so the scenario
# is evaluated at zero, where compiled ReverseDiff tapes are recorded.
function _series_parts(θ)
    x = SERIES0 .+ θ
    T = SERIES_DAYS
    I, R = exp.(x[1:T]), exp.(x[(T + 1):(2T)])
    h = exp.(x[(2T + 1):(2T + 30)])
    gt = Gamma(exp(x[2T + 31]), exp(x[2T + 32]))
    noise = InfectionNoise(; overdispersion = exp(x[2T + 33]))
    return I, R, h, gt, noise
end
function _renewal_series_scenarios(with_reference)
    one_place = function (θ)
        I, R, h, gt, noise = _series_parts(θ)
        d = RenewalSeries(gt, R; history = h, noise, max_delay = 30)
        return logpdf(d, I)
    end
    # Two places mixed by a coupling, the second at 0.9 times the first,
    # with the coupling's off-diagonal share fitted too.
    two_places = function (θ)
        I, R, h, gt, noise = _series_parts(θ[1:(end - 1)])
        c = 0.1 * exp(θ[end])
        K = [1 - c c; c 1 - c]
        d = RenewalSeries(
            gt, permutedims(hcat(R, 0.9 .* R)); history = permutedims(
                hcat(h, 0.9 .* h)
            ), noise, max_delay = 30, coupling = K
        )
        return logpdf(d, permutedims(hcat(I, 0.9 .* I)))
    end
    return [
        _scenario(
            one_place, zeros(length(SERIES0)),
            "RenewalSeries: all fitted", with_reference
        ),
        _scenario(
            two_places, zeros(length(SERIES0) + 1),
            "RenewalSeries: two coupled places", with_reference
        ),
    ]
end

# The series drawn from standard normal scores, with the scores fitted along
# with the rest: a GT with a same-day share for one place, and masses on lags
# 1 to 3 for two coupled places.
const SCORES0 = [-0.8, 0.3, 1.1, -0.2, 0.6, -1.4, 0.9, 0.1]
const SCORES2 = permutedims(hcat(SCORES0, reverse(SCORES0)))
function _score_draw_scenarios(with_reference)
    T = SERIES_DAYS
    one_place = function (θ)
        _, R, h, gt, noise = _series_parts(θ[(T + 1):end])
        d = RenewalSeries(gt, R; history = h, noise, max_delay = 30)
        return sum(log1p.(d(SCORES0 .+ θ[1:T])))
    end
    two_places = function (θ)
        z = SCORES2 .+ reshape(θ[1:(2T)], 2, T)
        a = exp.(θ[(2T + 1):(2T + 3)] .+ [0.0, 0.5, 0.2])
        c = 0.1 * exp(θ[2T + 4])
        R = fill(1.1 * exp(θ[2T + 5]), 2, T)
        d = RenewalSeries(
            a ./ sum(a), R; history = fill(8.0, 2, 3),
            noise = InfectionNoise(), coupling = [1 - c c; c 1 - c]
        )
        return sum(log1p.(d(z)))
    end
    # The gamma family, whose shape follows the expected value.
    gamma = function (θ)
        R = fill(1.1 * exp(θ[T + 1]), T)
        noise = InfectionNoise(; dist = Gamma, overdispersion = exp(θ[T + 2]))
        d = RenewalSeries([0.2, 0.5, 0.3], R; history = fill(8.0, 3), noise)
        return sum(log1p.(d(SCORES0 .+ θ[1:T])))
    end
    # Imports and an overdispersion by day, fitted with the scores, in the
    # draw and in the density of what it draws.
    by_day = function (θ)
        a = exp.(θ[(T + 1):(2T)])
        ξ = 0.1 .* exp.(θ[(2T + 1):(3T)])
        d = RenewalSeries(
            [0.2, 0.5, 0.3], fill(1.1, T); history = fill(8.0, 3), add = a,
            noise = InfectionNoise(; overdispersion = ξ)
        )
        x = d(SCORES0 .+ θ[1:T])
        return sum(log1p.(x)) + logpdf(d, x)
    end
    return [
        _scenario(
            one_place, zeros(T + length(SERIES0)),
            "RenewalSeries from scores: all fitted", with_reference
        ),
        _scenario(
            by_day, zeros(3T),
            "RenewalSeries: imports and overdispersion by day", with_reference
        ),
        _scenario(
            gamma, [zeros(T); 0.0; log(0.1)],
            "RenewalSeries from scores: gamma noise", with_reference
        ),
        _scenario(
            two_places, zeros(2T + 5),
            "RenewalSeries from scores: two coupled places", with_reference
        ),
    ]
end

# The quantile of InfectionNoise's normal law kept above 0, in its mean, log
# scale and the logit of p, for a mean above 0 and one far below.
function _positive_normal_scenarios(with_reference)
    q = function (θ)
        x = [10.0, log(3.0), 0.0] .+ θ
        p = 1 / (1 + exp(-x[3]))
        return quantile(ReproductionNumber.PositiveNormal(x[1], exp(x[2])), p)
    end
    below = function (θ)
        x = [-20.0, 0.0, 0.0] .+ θ
        p = 1 / (1 + exp(-x[3]))
        return quantile(ReproductionNumber.PositiveNormal(x[1], exp(x[2])), p)
    end
    return [
        _scenario(q, zeros(3), "PositiveNormal: quantile", with_reference),
        _scenario(
            below, zeros(3), "PositiveNormal: quantile far below 0",
            with_reference
        ),
    ]
end

# Arrays whose element type allows a float beside something that is not
# one, at a length read at run time so the compiler cannot see it: a column
# that could hold `missing` and holds none, given as data beside fitted
# values and with the fitted values inside it. Enzyme refuses arrays of
# `Real` and of `Union{Int, Float64}`, which `test/ad/number_types.jl`
# checks on its own.
const UNION_DAYS = parse(Int, "37")
_union(x) = convert(Vector{Union{Missing, Float64}}, x)
const UNION_SERIES = _union(round.(10.0 .* exp.(0.02 .* (1:UNION_DAYS))))
const UNION_SCORES = _union(0.7 .* sin.(1:UNION_DAYS))
const UNION_XI = _union(0.05 .+ 0.2 .* abs.(sin.(1:UNION_DAYS)))
const UNION_ADD = _union(round.(2 .* abs.(cos.(1:UNION_DAYS))))
const UNION_HISTORY = _union(fill(8.0, 30))
# Fitted values in an array that allows `missing`, as a caller filling a
# table column would build it.
function _in_union(x)
    v = Vector{Union{Missing, eltype(x)}}(undef, length(x))
    v .= x
    return v
end
const UNION_W = [0.2, 0.5, 0.3]
function _union_scenarios(with_reference)
    T = UNION_DAYS
    # Union data beside a fitted R and history scale.
    beside = function (θ)
        d = RenewalSeries(
            UNION_W, fill(1.1 * exp(θ[1]), T);
            history = fill(8.0 * exp(θ[2]), 3), add = UNION_ADD,
            noise = InfectionNoise(; overdispersion = UNION_XI)
        )
        return logpdf(d, UNION_SERIES) + sum(log1p.(d(UNION_SCORES)))
    end
    # The fitted values inside union arrays.
    inside = function (θ)
        R = _in_union(fill(1.1 * exp(θ[1]), T))
        ξ = _in_union(0.1 .* exp.(θ[2] .* sin.(1:T)))
        a = _in_union(exp.(θ[2] .+ zeros(T)))
        d = RenewalSeries(
            UNION_W, R; history = fill(8.0, 3), add = a,
            noise = InfectionNoise(; overdispersion = ξ)
        )
        z = _in_union(θ[1] .+ Float64.(UNION_SCORES))
        return logpdf(d, Float64.(UNION_SERIES)) + sum(log1p.(d(z)))
    end
    # Instantaneous and Case read union incidence and history.
    methods = function (θ)
        gt = Gamma(2.5 * exp(θ[1]), 2.0)
        inst = Instantaneous(gt; window = 4, max_delay = 30)
        a = sum(
            mean.(
                reproduction_number(inst, UNION_SERIES; history = UNION_HISTORY)
            )
        )
        case = Case(gt; max_delay = 30)
        b = reproduction_number(case, UNION_SERIES; history = UNION_HISTORY)
        return a + sum(b)
    end
    return [
        _scenario(
            beside, [0.05, 0.1], "Union data beside fitted values",
            with_reference
        ),
        _scenario(
            inside, [0.05, 0.1], "Fitted values inside union arrays",
            with_reference
        ),
        _scenario(
            methods, [0.05], "Instantaneous and Case: union incidence",
            with_reference
        ),
    ]
end

@doc raw"""
    scenarios(; with_reference = false, category = :marginal)

The AD gradient scenarios, each a `DIT.Scenario{:gradient, :out}` whose
`res1` carries a ForwardDiff reference when `with_reference = true`.
"""
function scenarios(; with_reference::Bool = false, category::Symbol = :marginal)
    return vcat(
        _skeleton_scenarios(with_reference),
        _growth_rate_scenarios(with_reference),
        _incidence_scenarios(with_reference),
        _instantaneous_scenarios(with_reference),
        _case_scenarios(with_reference),
        _next_generation_scenarios(with_reference),
        _offspring_scenarios(with_reference),
        _controlled_scenarios(with_reference),
        _end_of_outbreak_scenarios(with_reference),
        _renewal_series_scenarios(with_reference),
        _positive_normal_scenarios(with_reference),
        _score_draw_scenarios(with_reference),
        _union_scenarios(with_reference),
    )
end

@doc raw"""
    replay_points()

The points at which the compiled ReverseDiff replay check replays a tape, for
the scenarios whose default points would cross a choice the tape fixes when
it is recorded.
Each such choice refuses a replay that crosses it with an error, by design.

  - "GrowthRate: Uniform GT at r = 0" is recorded at ``r = 0``, so its points
    keep ``r = 0`` and move the Uniform's bounds.
  - "GrowthRate: default max_delay" and "Incidence: GT only" keep the number
    of GT lags they were recorded with, 26 and 22, so their points move the
    parameters only as far as keeps that number.
"""
function replay_points()
    width = log(2.0)
    return Dict(
        "GrowthRate: Uniform GT at r = 0" => [
            [0.0, 0.3, width], [0.0, -0.3, width],
            [0.0, 0.0, width + 0.5], [0.0, 0.0, width - 0.5],
        ],
        "GrowthRate: default max_delay" => [
            [0.05, 0.0, 0.0], [-0.05, 0.0, 0.0], [0.1, 0.0, 0.0],
            [0.0, 0.01, 0.0], [0.0, -0.01, 0.0], [0.0, 0.0, 0.01],
        ],
        "Incidence: GT only" => [
            [0.01, 0.0], [-0.01, 0.0], [0.0, 0.01], [0.0, -0.01],
            [0.02, -0.02], [-0.02, 0.02],
        ],
    )
end

@doc raw"""
    backends()

The AD backends to test, as `(; name, backend)` named tuples. Seeded to match
every backend `test/ad/scenarios.jl` emits a testitem for, so a fresh package
passes its AD suite out of the box; trim to the subset the package actually
supports.
"""
function backends()
    return [
        (name = "ForwardDiff", backend = AutoForwardDiff()),
        (name = "ReverseDiff (tape)", backend = AutoReverseDiff()),
        (
            name = "ReverseDiff (compiled)",
            backend = AutoReverseDiff(compile = true),
        ),
        (name = "Enzyme forward", backend = AutoEnzyme(mode = Enzyme.Forward)),
        (name = "Enzyme reverse", backend = AutoEnzyme(mode = Enzyme.Reverse)),
        (name = "Mooncake reverse", backend = AutoMooncake(config = nothing)),
        (name = "Mooncake forward", backend = AutoMooncakeForward()),
    ]
end

"Scenario names broken on every backend."
broken_scenario_names() = String[]

"Per-backend broken scenario names (`Dict{String, Set{String}}`)."
backend_broken_scenarios() = Dict{String, Set{String}}()

"Per-backend scenario names too unstable to run at all."
backend_skip_scenarios() = Dict{String, Set{String}}()

end # module ADFixtures
