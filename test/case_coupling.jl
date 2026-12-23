@testitem "Case with a coupling matches its definition" begin
    using ReproductionNumber: Case
    w = [0.6, 0.4]
    K = [0.9 0.1; 0.5 0.5]
    inc = [10.0 12 9 7 5 3; 4 6 8 9 6 2]
    history = zeros(2, 2)
    R = reproduction_number(Case(w; coupling = K), inc; history)
    # The definition: R[j, s] = Σ_i K[i, j] Σ_l w_l I[i, s+l] / Λ[i, s+l].
    S, T = size(inc)
    Λ = [
        sum(
            K[i, j] * w[l] * inc[j, t - l] for j in 1:S, l in 1:2
                if t - l >= 1; init = 0.0
        ) for i in 1:S, t in 1:T
    ]
    direct = [
        sum(
            K[i, j] * w[l] * inc[i, s + l] / Λ[i, s + l]
                for i in 1:S, l in 1:2 if s + l <= T; init = 0.0
        ) for j in 1:S, s in 1:T
    ]
    @test R ≈ direct
    # Every case after the first day has a possible infector.
    @test sum(R .* inc) ≈ sum(inc[:, 2:end])
end

@testitem "Case refuses recurrences it cannot run backward" begin
    using ReproductionNumber: Case
    using ComposableRecurrences: Recurrence, PerStratum, TimeVarying
    import ComposableRecurrences as CR
    inc = fill(5.0, 2, 6)
    history = zeros(2, 2)
    depleted = Recurrence(
        [0.6, 0.4]; modifiers = (CR.Depletion(100.0, CR.Hazard()),)
    )
    @test_throws "takes no modifiers" reproduction_number(
        Case(depleted), fill(5.0, 6); history = zeros(2)
    )
    per = Recurrence(PerStratum([0.6 0.4; 0.5 0.5]))
    @test_throws "one kernel shared by all strata" reproduction_number(
        Case(per), inc; history
    )
    varying = Recurrence(TimeVarying([1 => [0.6, 0.4], 3 => [0.5, 0.5]]))
    @test_throws "constant over time" reproduction_number(
        Case(varying), fill(5.0, 6); history = zeros(2)
    )
    # Run backwards, a same-day weight that varies over time would be read
    # at the wrong days.
    day0 = Recurrence(
        [0.6, 0.4]; same_day = TimeVarying([0.1, 0.1, 0.2, 0.2, 0.2, 0.2])
    )
    @test_throws "a same-day weight constant over time" reproduction_number(
        Case(day0), fill(5.0, 6); history = zeros(2)
    )
    # A weight on day 0 for each pair of strata is not one same-day weight.
    using Distributions: Gamma
    using CensoredDistributions
    d = Gamma(2.0, 1.0)
    pairs = Recurrence(CR.Pairwise([d d; d d]); lags = 3)
    @test_throws "not one for each pair of strata" reproduction_number(
        Case(pairs), inc; history = zeros(2, 3)
    )
    # One per stratum is constant over time, so it runs.
    strata = Recurrence([0.6, 0.4]; same_day = PerStratum([0.1, 0.2]))
    @test size(reproduction_number(Case(strata), inc; history)) == (2, 6)
end
