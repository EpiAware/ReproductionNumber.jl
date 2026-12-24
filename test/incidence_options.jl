@testitem "Incidence with susceptible depletion" begin
    using ReproductionNumber: Incidence
    using ComposableRecurrences: Recurrence
    import ComposableRecurrences as CR
    gt = [0.2, 0.5, 0.3]
    Rt = fill(2.0, 40)
    history = fill(10.0, 3)
    for form in (CR.Hazard(), CR.Floor())
        m = Incidence(gt; population = 1000.0, depletion = form)
        r = Recurrence(gt; modifiers = (CR.Depletion(1000.0, form),))
        @test reproduction_number(m, Rt; history) ≈ r(Rt; history)
    end
    # The default form is the hazard, and the epidemic stops short of N.
    y = reproduction_number(Incidence(gt; population = 1000.0), Rt; history)
    r = Recurrence(gt; modifiers = (CR.Depletion(1000.0, CR.Hazard()),))
    @test y ≈ r(Rt; history)
    @test sum(y) < 1000
    @test last(y) < 1
end

@testitem "Incidence depletion with strata, susceptibles and modifiers" begin
    using ReproductionNumber: Incidence
    using ComposableRecurrences: Recurrence, PerStratum
    import ComposableRecurrences as CR
    gt = [0.2, 0.5, 0.3]
    coupling = [0.9 0.1; 0.2 0.8]
    N, S0 = [1000.0, 500.0], [900.0, 500.0]
    Rt = fill(1.8, 2, 20)
    history = fill(5.0, 2, 3)
    m = Incidence(gt; population = N, susceptible = S0, coupling)
    pools = (S = PerStratum(S0),)
    pool = CR.Depletion(PerStratum(N), CR.Hazard(); pools)
    r = Recurrence(gt; coupling, modifiers = (pool,))
    @test reproduction_number(m, Rt; history) ≈ r(Rt; history)
    # Depletion acts after the modifiers passed through.
    cap = CR.Transform(x -> min(x, 50.0))
    m2 = Incidence(gt; population = N, coupling, modifiers = (cap,))
    hazard = CR.Depletion(PerStratum(N), CR.Hazard())
    r2 = Recurrence(gt; coupling, modifiers = (cap, hazard))
    @test reproduction_number(m2, Rt; history) ≈ r2(Rt; history)
end

@testitem "Incidence seeded at the growth rate of the first Rt" begin
    using ReproductionNumber: Incidence
    using ComposableRecurrences: Recurrence, PerStratum
    import ComposableRecurrences as CR
    gt = [0.2, 0.5, 0.3]
    r = Recurrence(gt)
    Rt = fill(1.5, 10)
    h = CR.exponential_history(10.0, CR.growth(r, 1.5).rate, 3)
    @test reproduction_number(Incidence(gt), Rt; seed = 10.0) ≈
        r(Rt; history = h)
    # A constant Rt then grows at that rate from the start.
    y = reproduction_number(Incidence(gt), Rt; seed = 10.0)
    @test y[2] / y[1] ≈ exp(CR.growth(r, 1.5).rate)
    coupling = [0.9 0.1; 0.2 0.8]
    rc = Recurrence(gt; coupling)
    R2 = fill(1.5, 2, 8)
    (; rate) = CR.growth(rc, PerStratum(R2[:, 1]))
    I0 = [10.0, 2.0]
    hc = CR.exponential_history(I0, rate, 3)
    seeded = reproduction_number(Incidence(gt; coupling), R2; seed = I0)
    @test seeded ≈ rc(R2; history = hc)
    # One seed seeds every stratum.
    for kw in ((;), (; coupling))
        m = Incidence(gt; kw...)
        @test reproduction_number(m, R2; seed = 10.0) ==
            reproduction_number(m, R2; seed = [10.0, 10.0])
    end
end

@testitem "Incidence option errors" begin
    using ReproductionNumber: Incidence
    import ComposableRecurrences as CR
    gt = [0.2, 0.5, 0.3]
    msg = "`depletion` and `susceptible` need a `population`"
    @test_throws msg Incidence(gt; depletion = CR.Floor())
    @test_throws msg Incidence(gt; susceptible = 10.0)
    m = Incidence(gt)
    @test_throws "give the incidence `history` or a `seed`" reproduction_number(
        m, fill(1.0, 3)
    )
    @test_throws "not both" reproduction_number(
        m, fill(1.0, 3); history = ones(3), seed = 1.0
    )
    msg = "needs a positive first Rt"
    @test_throws msg reproduction_number(m, [0.0, 1.2, 1.2]; seed = 10.0)
    @test_throws msg reproduction_number(
        m, [1.2 1.2; 0.0 1.2]; seed = 10.0
    )
end

@testitem "The seeded days, built as the docstring shows, match a seed" begin
    using ReproductionNumber: Incidence
    using CensoredDistributions, Distributions
    import ComposableRecurrences as CR
    method = Incidence(Gamma(2.5, 2.0))
    r = method.recurrence
    Rt = [1.4, 1.3, 1.2, 1.1, 1.0]
    history = CR.exponential_history(
        10.0, CR.growth(r, first(Rt)).rate, CR.nlags(r)
    )
    @test reproduction_number(method, Rt; history) ==
        reproduction_number(method, Rt; seed = 10.0)
    incidence = vcat(history, reproduction_number(method, Rt; history))
    @test length(incidence) == CR.nlags(r) + length(Rt)
    # The days before the first grow at the rate the first Rt implies.
    @test incidence[end - length(Rt)] / incidence[end - length(Rt) - 1] ≈
        exp(CR.growth(r, first(Rt)).rate)
    # One history per stratum for a matrix.
    R2 = [1.4 1.3 1.2; 1.1 1.0 0.9]
    rate = CR.growth(r, CR.PerStratum(R2[:, 1])).rate
    h2 = CR.exponential_history([10.0, 5.0], rate, CR.nlags(r))
    @test reproduction_number(method, R2; history = h2) ==
        reproduction_number(method, R2; seed = [10.0, 5.0])
    @test size(hcat(h2, reproduction_number(method, R2; history = h2))) ==
        (2, CR.nlags(r) + 3)
end
