@testitem "Implied gets back a known R" begin
    using ReproductionNumber: Implied, Incidence
    w = [0.2, 0.5, 0.3]
    Rt = [fill(1.5, 10); fill(0.8, 10)]
    I = reproduction_number(Incidence(w), Rt; history = ones(3))
    @test reproduction_number(Implied(w), I; history = ones(3)) ≈ Rt
    # A window is the pressure-weighted mean of the daily R.
    R7 = reproduction_number(Implied(w; window = 7), I; history = ones(3))
    @test R7[1:10] ≈ fill(1.5, 10)
    @test 0.8 < R7[14] < 1.5
    @test R7[20] ≈ 0.8
end

@testitem "Implied gives the effective R under depletion" begin
    using ReproductionNumber: Implied
    using ComposableRecurrences: Recurrence, Depletion, Hazard
    w = [0.2, 0.5, 0.3]
    N = 500.0
    r = Recurrence(w; modifiers = (Depletion(N, Hazard()),))
    I = r(fill(2.0, 30); history = ones(3))
    R = reproduction_number(Implied(r), I; history = ones(3))
    # The pool left before each day, and the effective R the hazard form
    # gives for the asked value 2Λ.
    S = N .- cumsum([0.0; I[1:(end - 1)]])
    Λ = [sum(w[l] * (t - l >= 1 ? I[t - l] : 1.0) for l in 1:3) for t in 1:30]
    @test R ≈ S .* (1 .- exp.(-2 .* Λ ./ N)) ./ Λ
    @test R[end] < 1
end

@testitem "Implied combines strata by summing infections and pressure" begin
    using ReproductionNumber: Implied, Incidence
    w = [0.2, 0.5, 0.3]
    # One large stratum at 0.8 and two small ones at 1.4.
    Rm = [fill(0.8, 1, 120); fill(1.4, 2, 120)]
    h = [fill(100.0, 1, 3); fill(1.0, 2, 3)]
    I = reproduction_number(Incidence(w), Rm; history = h)
    m = Implied(w)
    @test reproduction_number(m, I; history = h) ≈ Rm
    national = reproduction_number(m, I; history = h, groups = [1, 1, 1])
    @test size(national) == (1, 120)
    # Early the large stratum dominates, later the growing small ones.
    @test national[10] < 1
    @test national[120] > 1.2
    # The R of the summed infections, as a renewal fitted to them.
    total = vec(sum(I; dims = 1))
    @test vec(national) ≈
        reproduction_number(m, total; history = vec(sum(h; dims = 1)))
    # Rows follow the labels in the order they first appear.
    two = reproduction_number(m, I; history = h, groups = ["b", "a", "a"])
    @test two[1, :] ≈ Rm[1, :]
    @test_throws "one label per stratum" reproduction_number(
        m, I; history = h, groups = [1, 2]
    )
end

@testitem "Implied under a coupling: what each stratum causes" begin
    using ReproductionNumber: Implied, Incidence
    using ComposableRecurrences: Recurrence, Redistribute
    w = [0.2, 0.5, 0.3]
    # Stratum 1 at 0.8 receives 10% of the pressure of stratum 2 at 1.3.
    K = [0.9 0.1; 0.0 1.0]
    γ = [0.8, 1.3]
    h = ones(2, 3)
    I = reproduction_number(
        Incidence(w; coupling = K), repeat(γ, 1, 30); history = h
    )
    r = Recurrence(w; coupling = K)
    # The gain is what happens in each stratum per unit of pressure reaching
    # it; what each causes is the coupling's columns weighted by the gains.
    place = reproduction_number(Implied(r; by = :place), I; history = h)
    @test place ≈ repeat(γ, 1, 30)
    cause = reproduction_number(Implied(r), I; history = h)
    @test cause ≈ repeat(K' * γ, 1, 30)
    # Summed over strata, caused and happening agree.
    all_cause = reproduction_number(Implied(r), I; history = h, groups = [1, 1])
    total = vec(sum(I; dims = 1))
    @test vec(all_cause) ≈
        reproduction_number(Implied(w), total; history = vec(sum(h; dims = 1)))
    # Infections moved by a modifier need it undone for `by = :cause`.
    moved = Recurrence(w; modifiers = (; importation = Redistribute(K, 0.5)))
    @test_throws "undone" reproduction_number(Implied(moved), I; history = h)
    place_moved = Implied(moved; by = :place)
    @test size(reproduction_number(place_moved, I; history = h)) == (2, 30)
end

@testitem "The pieces work for a model that is not a Recurrence" begin
    using ReproductionNumber: Transmission, combine, group_weights
    # Infections and pressure handed over by any model.
    I = [4.0 6.0 9.0; 2.0 2.0 2.0; 0.0 1.0 1.0]
    P = [2.0 3.0 4.0; 2.0 2.0 2.0; 0.0 0.0 1.0]
    t = Transmission(I, P)
    @test reproduction_number(t) ≈
        [2.0 2.0 2.25; 1 1 1; NaN NaN 1] nans = true
    @test reproduction_number(t; min_pressure = 1) ≈
        [2.0 2.0 2.25; 1 1 1; NaN NaN NaN] nans = true
    # Overlapping and weighted groups.
    W = [1.0 1.0 0.0; 0.0 1.0 1.0; 0.5 0.5 0.5]
    @test group_weights(W, 3) === W
    g = combine(t; groups = W)
    @test g.infections ≈ W * I
    @test reproduction_number(g)[1, :] ≈
        (I[1, :] .+ I[2, :]) ./ (P[1, :] .+ P[2, :])
    # A window sums over days.
    @test combine(t; window = 2).infections[:, 3] ≈ I[:, 2] .+ I[:, 3]
    @test_throws DimensionMismatch Transmission(I, P[:, 1:2])
    @test_throws "one label per stratum" combine(t; groups = [1, 2])
end

@testitem "Instantaneous combines strata with the same pieces" begin
    using ReproductionNumber: Instantaneous
    using Distributions: Gamma, scale, shape
    w = [0.6, 0.4]
    inc = [10.0 12 9 7 5 3; 4 6 8 9 6 2]
    h = fill(5.0, 2, 2)
    m = Instantaneous(w; window = 2, prior = Gamma(1.0, 2.0))
    pooled = reproduction_number(m, inc; history = h, groups = [1, 1])
    @test size(pooled) == (1, 6)
    total = reproduction_number(
        m, vec(sum(inc; dims = 1)); history = vec(sum(h; dims = 1))
    )
    @test shape.(vec(pooled)) ≈ shape.(total)
    @test scale.(vec(pooled)) ≈ scale.(total)
end

@testitem "Implied is NaN without pressure" begin
    using ReproductionNumber: Implied
    R = reproduction_number(
        Implied([0.5, 0.5]), [3.0, 2.0, 0.0, 0.0, 0.0, 1.0]; history = zeros(2)
    )
    @test isnan(R[1])
    @test R[2] ≈ 2 / 1.5
    @test isnan(R[6])
end

@testitem "Implied matches the Ebola models' definitions" begin
    using ReproductionNumber: Implied
    # BVDOutbreakSize's `implied_national_Rt`: the summed infections over
    # their force, with zero where the force is zero.
    function implied_national_Rt(total, g)
        L = length(g)
        force = [
            sum(g[s] * total[t - s] for s in 1:min(t - 1, L); init = 0.0)
                for t in eachindex(total)
        ]
        return [f > 0 ? i / f : 0.0 for (i, f) in zip(total, force)]
    end
    g = [0.1, 0.3, 0.3, 0.2, 0.1]
    I = [
        5.0 8 13 19 25 30 34 36 35 33 30 26 22 19
        1 1 2 2 3 4 6 8 11 14 17 21 26 30
    ]
    total = vec(sum(I; dims = 1))
    bvd = implied_national_Rt(total, g)
    h = zeros(2, 5)
    R = reproduction_number(Implied(g), I; history = h, groups = [1, 1])
    @test vec(R)[2:end] ≈ bvd[2:end]
    @test isnan(R[1])
    # The Hub's weekly Rt of a place: the daily effective Rt weighted by
    # that day's pressure, here over days 8 to 14.
    Λ = [
        sum(g[s] * I[1, t - s] for s in 1:min(t - 1, 5); init = 0.0)
            for t in 1:14
    ]
    hub = sum(Λ[8:14] .* (I[1, 8:14] ./ Λ[8:14])) / sum(Λ[8:14])
    week = reproduction_number(Implied(g; window = 7), I; history = h)
    @test week[1, 14] ≈ hub
end
