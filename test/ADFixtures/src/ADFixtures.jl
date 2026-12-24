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
using ReproductionNumber: Case, Generations, GrowthRate, Implied, Incidence,
    Instantaneous, Transmission, NextGeneration, Offspring, ReproductionMethod,
    next_generation_eigen
using CensoredDistributions: CensoredDistributions
import ComposableRecurrences, EpiAwareADTools
using Distributions: Distributions, Beta, Gamma, LogNormal, NegativeBinomial,
    Uniform, logpdf, mean, truncated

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
function _scenario(f, θ, name, with_reference)
    return DIT.Scenario{:gradient, :out}(
        f, θ; name = name,
        res1 = with_reference ? _reference(f, θ, ()) : nothing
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
    return [
        _scenario(
            incidence, zeros(12), "Incidence: Rt and GT", with_reference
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

# Infections of three strata over 12 days, from a model.
const IMPLIED_INFECTIONS = [
    10.0 .* exp.(0.05 .* (1:12))'
    4.0 .* exp.(0.1 .* (1:12))'
    20.0 .* exp.(-0.03 .* (1:12))'
]

# R worked out from a model's infections, in log-scale multipliers of the
# infections and offsets of the log shape and log scale of a Gamma GT, so
# the scenarios are evaluated at zero, where compiled ReverseDiff tapes are
# recorded. The weights make the summary depend on every time.
function _implied_scenarios(with_reference)
    strata = function (θ)
        x = CASE0 .+ θ[1:2]
        I = IMPLIED_INFECTIONS .* exp.(reshape(θ[3:38], 3, 12))
        m = Implied(
            Gamma(exp(x[1]), exp(x[2])); window = 3, max_delay = 15,
            cutoff = 0.02
        )
        R = reproduction_number(m, I; history = fill(5.0, 3, 15))
        return sum((1:36) .* vec(R))
    end
    # The coupling is built inside the function, as a fitted model would
    # build it.
    grouped = function (θ)
        I = IMPLIED_INFECTIONS .* exp.(reshape(θ, 3, 12))
        K = [0.9 0.1 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0]
        m = Implied([0.2, 0.5, 0.3]; coupling = K)
        R = reproduction_number(
            m, I; history = fill(5.0, 3, 3), groups = [1, 1, 2]
        )
        return sum((1:24) .* vec(R))
    end
    # A stratum with no pressure on its first day: the `NaN` there is left
    # out, and the gradient of what is kept must stay finite.
    no_pressure = function (θ)
        t = Transmission(exp.(θ), [0.0, 2.0, 4.0] .* exp(θ[1]))
        return sum(reproduction_number(t)[2:3])
    end
    return [
        _scenario(strata, zeros(38), "Implied: strata", with_reference),
        _scenario(
            no_pressure, zeros(3), "Transmission: no pressure", with_reference
        ),
        _scenario(grouped, zeros(36), "Implied: groups", with_reference),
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

# Log R and log k of the extinction scenario.
const EXTINCTION0 = log.([2.0, 0.5])

# Extinction probability of a negative binomial offspring law, in log R and
# log k as offsets from `EXTINCTION0`, so the scenario is evaluated at zero,
# where compiled ReverseDiff tapes are recorded.
function _extinction_scenarios(with_reference)
    extinction = function (θ)
        R, k = exp.(EXTINCTION0 .+ θ)
        law = NegativeBinomial(k, k / (k + R))
        return extinction_probability(law; generations = 30)
    end
    return [
        _scenario(
            extinction, zeros(2), "extinction: NegBin (log R, log k)",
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
        return extinction_probability(law; generations = 20)
    end
    return [
        _scenario(
            control, zeros(3), "controlled: NegBin logpdf", with_reference
        ),
        _scenario(
            shared, zeros(2), "controlled: extinction with Beta p",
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

# Log R and log k of the transmission-share scenario.
const SHARE0 = log.([2.5, 0.16])

# The share of transmission from the top 20% of cases, in log R and log k
# as offsets from `SHARE0`, so the scenario is evaluated at zero, where
# compiled ReverseDiff tapes are recorded.
function _summaries_scenarios(with_reference)
    share = function (θ)
        R, k = exp.(SHARE0 .+ θ)
        return transmission_share(NegativeBinomial(k, k / (k + R)); top = 0.2)
    end
    return [
        _scenario(
            share, zeros(2), "transmission_share: NegBin", with_reference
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
        _implied_scenarios(with_reference),
        _next_generation_scenarios(with_reference),
        _offspring_scenarios(with_reference),
        _extinction_scenarios(with_reference),
        _controlled_scenarios(with_reference),
        _end_of_outbreak_scenarios(with_reference),
        _summaries_scenarios(with_reference),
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
