@testitem "A GT law keeps its day-0 mass" begin
    using ReproductionNumber: Instantaneous, Case, Incidence, GrowthRate
    using CensoredDistributions, Distributions
    gt = Gamma(2.0, 1.0)
    # A small cutoff leaves out no GT mass worth counting, so the masses
    # from day 0 sum to one.
    cutoff = 1.0e-10
    flat = fill(1000.0, 40)
    # Flat incidence has R = 1, up to the Gamma prior of Instantaneous.
    R = reproduction_number(
        Instantaneous(gt; window = 7, cutoff, prior = Gamma(1.0e-6, 1.0e6)),
        flat; history = flat
    )
    @test mean(R[end]) ≈ 1 rtol = 1.0e-6
    @test reproduction_number(Case(gt; cutoff), flat; history = flat)[1:10] ≈
        ones(10) rtol = 1.0e-6
    # R = 1 keeps incidence flat, and grows at rate 0.
    y = reproduction_number(
        Incidence(gt; cutoff), ones(100); history = fill(100.0, 30)
    )
    @test y[end] ≈ 100 rtol = 1.0e-6
    r = growth_rate(GrowthRate(gt; max_delay = 40, cutoff), 1.0)
    @test r ≈ 0 atol = 1.0e-6
    # The discretised GT agrees with the closed form to the discretisation,
    # where dropping day 0 made R 1.8% higher.
    slow = Gamma(2.5, 2.0)
    discretised = reproduction_number(GrowthRate(slow; max_delay = 40), 0.1)
    @test discretised ≈ reproduction_number(GrowthRate(slow), 0.1) rtol =
        2.0e-3
end

@testitem "History holds its same-day infections already" begin
    using ReproductionNumber: Incidence
    using CensoredDistributions, Distributions
    m = Incidence(Gamma(2.0, 1.0); max_delay = 10)
    w0 = m.recurrence.kernel.weight
    k = m.recurrence.kernel.kernel
    h = collect(1.0:11.0)
    R = fill(1.3, 2)
    y = reproduction_number(m, R; history = h)
    # The history infects through lags 1 to 10 as given; only day 1's own
    # cases add their same-day infections.
    Λ = sum(k[l] * h[end - l + 1] for l in eachindex(k))
    @test y[1] ≈ R[1] * Λ / (1 - R[1] * w0)
end

@testitem "Daily masses start at day 1" begin
    using ReproductionNumber: Incidence
    # A vector of masses is read from lag 1, with no same-day weight.
    m = Incidence([0.2, 0.5, 0.3])
    @test reproduction_number(m, ones(5); history = fill(10.0, 3)) ≈
        fill(10.0, 5)
end

@testitem "Same-day cases at R w₀ of one or more have no end" begin
    using ReproductionNumber: Incidence
    using CensoredDistributions, Distributions
    m = Incidence(Gamma(2.0, 1.0))
    w0 = m.recurrence.kernel.weight
    # Each case leads to at least one more on its own day, without end, so
    # the day's incidence is ComposableRecurrences' stand-in for no end.
    y = reproduction_number(m, [1.5 / w0]; history = fill(1.0, 30))
    @test y[1] > 1.0e150
end
