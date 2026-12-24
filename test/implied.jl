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

@testitem "Implied under a coupling and depletion" begin
    using ReproductionNumber: Implied, ByPlace
    using ComposableRecurrences: Recurrence, Depletion, Hazard, PerStratum
    w = [0.2, 0.5, 0.3]
    K = [0.9 0.1; 0.2 0.8]
    N = [400.0, 900.0]
    γ = [1.6, 1.2]
    h = ones(2, 3)
    r = Recurrence(
        w; coupling = K, modifiers = (Depletion(PerStratum(N), Hazard()),)
    )
    I = r(repeat(γ, 1, 30); history = h)
    # The pressure reaching each stratum, the pool left in it and the gain
    # the hazard form gives there, by hand.
    full = [h I]
    Λ = [sum(w[l] * full[i, t + 3 - l] for l in 1:3) for i in 1:2, t in 1:30]
    KΛ = K * Λ
    S = N .- cumsum([zeros(2) I[:, 1:(end - 1)]]; dims = 2)
    gain = S .* (1 .- exp.(-γ .* KΛ ./ N)) ./ KΛ
    place = reproduction_number(Implied(r; by = ByPlace()), I; history = h)
    @test place ≈ gain
    # Each stratum causes its column of the coupling, weighted by the gain
    # where its infections land.
    cause = reproduction_number(Implied(r), I; history = h)
    @test cause ≈ K' * gain
    @test cause[:, end] < K' * γ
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
    using ReproductionNumber: Implied, Incidence, ByPlace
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
    place = reproduction_number(Implied(r; by = ByPlace()), I; history = h)
    @test place ≈ repeat(γ, 1, 30)
    cause = reproduction_number(Implied(r), I; history = h)
    @test cause ≈ repeat(K' * γ, 1, 30)
    # Summed over strata, caused and happening agree.
    all_cause = reproduction_number(Implied(r), I; history = h, groups = [1, 1])
    total = vec(sum(I; dims = 1))
    @test vec(all_cause) ≈
        reproduction_number(Implied(w), total; history = vec(sum(h; dims = 1)))
    # `ByCause()` does not support infections moved by a modifier.
    moved = Recurrence(w; modifiers = (; importation = Redistribute(K, 0.5)))
    @test_throws "does not support" reproduction_number(
        Implied(moved), I; history = h
    )
    place_moved = Implied(moved; by = ByPlace())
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

@testitem "Implied is NaN without pressure" begin
    using ReproductionNumber: Implied
    R = reproduction_number(
        Implied([0.5, 0.5]), [3.0, 2.0, 0.0, 0.0, 0.0, 1.0]; history = zeros(2)
    )
    @test isnan(R[1])
    @test R[2] ≈ 2 / 1.5
    @test isnan(R[6])
    # A floor on the pressure, passed through to the ratio.
    floored = reproduction_number(
        Implied([0.5, 0.5]), [3.0, 2.0, 0.0, 0.0, 0.0, 1.0];
        history = zeros(2), min_pressure = 1
    )
    @test floored[2] ≈ 2 / 1.5
    @test floored[3] == 0
    # Day 4 has a pressure of exactly 1, so is `NaN` with the floor only.
    @test isnan(floored[4])
    @test R[4] == 0
end

@testitem "Implied matches hand-written definitions" begin
    using ReproductionNumber: Implied
    # The summed infections over their force, with zero where the force is
    # zero.
    function summed_Rt(total, g)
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
    by_hand = summed_Rt(total, g)
    h = zeros(2, 5)
    R = reproduction_number(Implied(g), I; history = h, groups = [1, 1])
    @test vec(R)[2:end] ≈ by_hand[2:end]
    @test isnan(R[1])
    # A week is the daily R weighted by that day's pressure, here over days
    # 8 to 14.
    Λ = [
        sum(g[s] * I[1, t - s] for s in 1:min(t - 1, 5); init = 0.0)
            for t in 1:14
    ]
    daily = reproduction_number(Implied(g), I; history = h)
    weekly = sum(Λ[8:14] .* daily[1, 8:14]) / sum(Λ[8:14])
    week = reproduction_number(Implied(g; window = 7), I; history = h)
    @test week[1, 14] ≈ weekly
end

@testitem "Implied with a raw contact matrix" begin
    using ReproductionNumber: Implied, Incidence, ByPlace
    using ComposableRecurrences: Recurrence
    w = [0.2, 0.5, 0.3]
    h = ones(2, 3)
    γ = [0.5, 0.4]
    # Columns of a raw contact matrix do not sum to one.
    C = [2.0 1.0; 0.5 1.5]
    I = reproduction_number(
        Incidence(w; coupling = C), repeat(γ, 1, 30); history = h
    )
    r = Recurrence(w; coupling = C)
    all = [1, 1]
    cause = reproduction_number(Implied(r), I; history = h, groups = all)
    place = reproduction_number(
        Implied(r; by = ByPlace()), I; history = h, groups = all
    )
    # Caused infections over own pressure is a reproduction number: the R of
    # the summed infections.
    p = reproduction_number(
        Implied(w), vec(sum(I; dims = 1));
        history = vec(sum(h; dims = 1))
    )
    @test vec(cause) ≈ p
    @test !(vec(place) ≈ p)
    # With columns that sum to one, the two agree combined.
    K = C ./ sum(C; dims = 1)
    J = reproduction_number(
        Incidence(w; coupling = K), repeat(γ, 1, 30); history = h
    )
    rk = Recurrence(w; coupling = K)
    @test reproduction_number(Implied(rk), J; history = h, groups = all) ≈
        reproduction_number(
        Implied(rk; by = ByPlace()), J; history = h, groups = all
    )
end

@testitem "Implied takes infections added from outside off" begin
    using ReproductionNumber: Implied, Instantaneous, ByPlace
    using Distributions: mean
    using ComposableRecurrences: Recurrence
    w = [0.2, 0.5, 0.3]
    h = ones(2, 3)
    K = [0.9 0.1; 0.2 0.8]
    γ = [0.7, 1.2]
    a = [fill(3.0, 1, 20); fill(0.5, 1, 20)]
    r = Recurrence(w; coupling = K)
    I = r(repeat(γ, 1, 20); history = h, add = a)
    place = reproduction_number(
        Implied(r; by = ByPlace()), I; history = h, add = a
    )
    @test place ≈ repeat(γ, 1, 20)
    cause = reproduction_number(Implied(r), I; history = h, add = a)
    @test cause ≈ repeat(K' * γ, 1, 20)
    # Instantaneous takes imported cases off its counts in the same way.
    post = reproduction_number(
        Instantaneous(r; window = 20), I; history = h, add = a
    )
    @test mean.(post[:, end]) ≈ γ rtol = 0.05
    # Imports with a modifier pass through it, which is not supported.
    using ComposableRecurrences: Depletion, Hazard
    rd = Recurrence(w; modifiers = (Depletion(1000.0, Hazard()),))
    @test_throws "not supported" reproduction_number(
        Implied(rd), I; history = h, add = a
    )
end

@testitem "A user's own attribution" begin
    using ReproductionNumber: Implied, Attribution, Transmission
    using ComposableRecurrences: Recurrence
    import ReproductionNumber: transmission
    # Credit every infection to the first stratum.
    struct ToFirst <: Attribution end
    function transmission(::ToFirst, r::Recurrence, y, x; history)
        t = transmission(r, y; history = history)
        return Transmission(
            [sum(x; dims = 1); zero(x[2:end, :])],
            [sum(t.pressure; dims = 1); t.pressure[2:end, :]]
        )
    end
    w = [0.5, 0.5]
    I = [4.0 4.0 4.0; 2.0 2.0 2.0]
    R = reproduction_number(Implied(w; by = ToFirst()), I; history = ones(2, 2))
    @test R[1, end] ≈ 6 / 6
    @test R[2, end] == 0
end

@testitem "add is read as the recurrence reads it" begin
    using ReproductionNumber: Implied, Instantaneous
    using ComposableRecurrences: Recurrence, PerStratum
    using LinearAlgebra: I
    using Distributions: mean
    r = Recurrence([0.5, 0.5]; coupling = Matrix(1.0I, 3, 3))
    R = ones(3, 3)
    h = fill(4.0, 3, 2)
    # A vector is one value per time, for every stratum.
    a = [30.0, 0, 0]
    y = r(R; history = h, add = a)
    @test reproduction_number(Implied(r), y; history = h, add = a) ≈ R
    # One value per stratum is a PerStratum, as for the recurrence.
    b = PerStratum([5.0, 0.0, 1.0])
    z = r(R; history = h, add = b)
    @test reproduction_number(Implied(r), z; history = h, add = b) ≈ R
    # A strata × time matrix is taken as it is.
    c = [30.0 0 0; 0 2 0; 1 1 1]
    v = r(R; history = h, add = c)
    @test reproduction_number(Implied(r), v; history = h, add = c) ≈ R
    # Imports larger than the infections would give a negative R.
    @test_throws "stratum 1, day 2" reproduction_number(
        Implied(r), y; history = h, add = [30.0, 500.0, 0.0]
    )
    # Other shapes are refused, in Instantaneous too.
    @test_throws "`add` takes" reproduction_number(
        Implied(r), y; history = h, add = [1.0, 2.0]
    )
    @test_throws "`add` takes" reproduction_number(
        Implied(r), y; history = h, add = [30.0 0 0]
    )
    @test_throws "`add` takes" reproduction_number(
        Instantaneous(r), y; history = h, add = [1.0, 2.0]
    )
    # A PerStratum of a strata × time matrix is refused by the recurrence
    # too, and so is anything that is not an array or a number.
    @test_throws "`add` takes" reproduction_number(
        Implied(r), y; history = h, add = PerStratum(c)
    )
    @test_throws "`add` takes" reproduction_number(
        Implied(r), y; history = h, add = (1.0, 2.0)
    )
    # One series takes a number or a vector over time.
    one = Recurrence([0.5, 0.5])
    for d in (3.0, [3.0, 0.0, 1.0, 0.0])
        x = one(ones(4); history = fill(4.0, 2), add = d)
        @test reproduction_number(
            Implied(one), x; history = fill(4.0, 2), add = d
        ) ≈ ones(4)
    end
end

@testitem "Implied refuses what it cannot attribute" begin
    using ReproductionNumber: Implied, Transmission, combine
    using ComposableRecurrences: Recurrence, TimeVarying
    # A coupling that changes over time has no one matrix to share by.
    K = repeat([0.9 0.1; 0.2 0.8], 1, 1, 3)
    r = Recurrence([0.5, 0.5]; coupling = TimeVarying(K))
    @test_throws "needs a constant coupling matrix" reproduction_number(
        Implied(r), ones(2, 3); history = fill(4.0, 2, 2)
    )
    # Groups combine strata, so one series has none to combine.
    t = Transmission([1.0, 2.0], [1.0, 1.0])
    @test_throws "needs a matrix of strata by time" combine(t; groups = [1])
end
