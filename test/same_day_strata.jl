# Same-day transmission with strata that mix, and with depletion, against
# small hand-written recursions. Each is first checked against strata that
# do not mix or a population too large to deplete. The tolerance is 1e-6,
# as the same-day step solves each day to about 1e-8.

@testsnippet SameDayHand begin
    using ComposableRecurrences, CensoredDistributions, Distributions
    using LinearAlgebra
    const gt = Gamma(2.0, 1.0)
    # The 0.99 quantile is 6.6 days, so the GT runs to lag 7: eight masses
    # from day 0.
    const lagged = (; cutoff = 0.01)
    const w = ComposableRecurrences.delay_masses(gt, 8)

    # Each day's pressure from earlier days, Σ_{s ≥ 1} w_s I_{t-s}, over a
    # history `H` (strata × days) and the run so far `Y`.
    function earlier(H, Y, t)
        past = hcat(H, Y[:, 1:(t - 1)])
        n = size(past, 2)
        return sum(
            w[s + 1] .* past[:, n - s + 1] for s in 1:min(length(w) - 1, n)
        )
    end

    # I_t = R_t ⊙ C (Λ_t + w₀ I_t) + a_t, solved for I_t each day, with
    # `A` the cases added from outside (strata × days).
    function mixing(R, C, H, A = zero(R))
        S, T = size(R)
        Y = zeros(S, T)
        for t in 1:T
            gain = Diagonal(R[:, t])
            rhs = gain * C * earlier(H, Y, t) .+ A[:, t]
            Y[:, t] = (I - w[1] .* gain * C) \ rhs
        end
        return Y
    end

    # One stratum drawn from a pool of `N` with a hazard: the day's cases x
    # solve x = s (1 - exp(-R (Λ + w₀ x) / N)), as their own day's cases
    # add to the demand before the draw.
    function depleted(R, N, H)
        T = length(R)
        Y = zeros(1, T)
        s = N
        for t in 1:T
            Λ = earlier(reshape(H, 1, :), Y, t)[1]
            f(x) = x + s * expm1(-R[t] * (Λ + w[1] * x) / N)
            lo, hi = 0.0, s
            for _ in 1:200
                mid = (lo + hi) / 2
                f(mid) > 0 ? (hi = mid) : (lo = mid)
            end
            Y[t] = (lo + hi) / 2
            s -= Y[t]
        end
        return vec(Y)
    end

    # Λ_t = C Σ_{s ≥ 0} w_s I_{t-s}, the pressure with the day's own cases.
    function pressure(C, I_, H)
        return reduce(
            hcat,
            [C * (earlier(H, I_, t) .+ w[1] .* I_[:, t]) for t in 1:size(I_, 2)]
        )
    end
end

@testitem "Same day with mixing strata: Incidence" setup = [SameDayHand] begin
    using ReproductionNumber: Incidence
    R = [1.4 1.2 1.1 0.9 0.8; 0.7 0.9 1.3 1.5 1.0]
    H = fill(10.0, 2, 11)
    # Strata that do not mix: the hand recursion is the supported case.
    m = Incidence(gt; lagged...)
    pointwise = reproduction_number(m, R; history = H)
    @test pointwise ≈ mixing(R, Matrix(1.0I, 2, 2), H) rtol = 1.0e-6
    C = [0.8 0.2; 0.3 0.7]
    expected = mixing(R, C, H)
    mixed = Incidence(gt; lagged..., coupling = C)
    @test reproduction_number(mixed, R; history = H) ≈ expected rtol = 1.0e-6
    # Seeded at the growth rate of a constant R, the run stays on it: each
    # day is the last times one factor, the same in every stratum.
    y = reproduction_number(mixed, fill(1.3, 2, 12); seed = 1.0)
    ratios = y[:, 2:end] ./ y[:, 1:(end - 1)]
    @test all(≈(ratios[1, 1]; rtol = 1.0e-6), ratios)
    @test ratios[1, 1] > 1
end

@testitem "Same day with imports: Incidence" setup = [SameDayHand] begin
    using ReproductionNumber: Incidence
    R = [1.4 1.2 1.1 0.9 0.8; 0.7 0.9 1.3 1.5 1.0]
    H = fill(10.0, 2, 11)
    A = [5.0 0 0 2 0; 0 0 3 0 0]
    # One series: imports on a day infect others that day too.
    one = Incidence(gt; lagged...)
    y = reproduction_number(one, R[1, :]; history = H[1, :], add = A[1, :])
    @test y ≈ vec(mixing(R[1:1, :], ones(1, 1), H[1:1, :], A[1:1, :])) rtol =
        1.0e-6
    # Day 1 by hand: (R Λ + a) / (1 - R w₀).
    Λ = earlier(H[1:1, :], zeros(1, 5), 1)[1]
    @test y[1] ≈ (R[1, 1] * Λ + A[1, 1]) / (1 - R[1, 1] * w[1]) rtol = 1.0e-6
    # Strata that mix, imports as a strata × time matrix.
    C = [0.8 0.2; 0.3 0.7]
    mixed = Incidence(gt; lagged..., coupling = C)
    @test reproduction_number(mixed, R; history = H, add = A) ≈
        mixing(R, C, H, A) rtol = 1.0e-6
    # More imports, more cases on every day after.
    more = reproduction_number(mixed, R; history = H, add = 2 .* A)
    base = reproduction_number(mixed, R; history = H, add = A)
    @test all(more[:, 3:end] .> base[:, 3:end])
end

@testitem "Same day with depletion: Incidence" setup = [SameDayHand] begin
    using ReproductionNumber: Incidence
    R = [1.8, 1.8, 1.6, 1.5, 1.4, 1.2]
    H = fill(20.0, 11)
    # A population too large to deplete gives the supported case.
    m = Incidence(gt; lagged...)
    plain = reproduction_number(m, R; history = H)
    @test plain ≈ depleted(R, 1.0e15, H) rtol = 1.0e-6
    expected = depleted(R, 2000.0, H)
    @test all(expected .< plain)
    pool = Incidence(gt; lagged..., population = 2000.0)
    @test reproduction_number(pool, R; history = H) ≈ expected rtol = 1.0e-6
end

@testitem "Same day with mixing strata: Instantaneous and Case" setup = [
    SameDayHand,
] begin
    using ReproductionNumber: Instantaneous, Case
    H = fill(10.0, 2, 11)
    I_ = [12.0 14.0 15.0 13.0 11.0; 8.0 9.0 11.0 12.0 12.0]
    # Strata that do not mix: Case shares each case among its infectors.
    one = Matrix(1.0I, 2, 2)
    Λ = pressure(one, I_, H)
    case = reproduction_number(Case(gt; lagged...), I_; history = H)
    T = size(I_, 2)
    hand = [
        sum(
            w[s + 1] * I_[i, t + s] / Λ[i, t + s] for s in 0:(T - t)
        ) for i in 1:2, t in 1:T
    ]
    @test case ≈ hand rtol = 1.0e-6
    C = [0.8 0.2; 0.3 0.7]
    # With mixing, each case's infectors are spread over the strata by C.
    Λmix = pressure(C, I_, H)
    expected_case = [
        sum(
            w[s + 1] * C[i, j] * I_[i, t + s] / Λmix[i, t + s] for
                i in 1:2, s in 0:(T - t)
        ) for j in 1:2, t in 1:T
    ]
    mixed = Case(gt; lagged..., coupling = C)
    @test reproduction_number(mixed, I_; history = H) ≈ expected_case rtol =
        1.0e-6
    # Instantaneous over one day: the Gamma(1, 5) prior updated by the day's
    # cases and its pressure, the day's own cases included.
    post = reproduction_number(
        Instantaneous(gt; lagged..., coupling = C), I_; history = H
    )
    @test mean.(post) ≈ (1 .+ I_) ./ (0.2 .+ Λmix) rtol = 1.0e-6
end
