@testitem "Methods take a built Recurrence" begin
    using ReproductionNumber: Case, GrowthRate, Incidence, Instantaneous
    using ComposableRecurrences: Recurrence
    using Distributions: mean
    gt = [0.1, 0.3, 0.3, 0.2, 0.1]
    r = Recurrence(gt)
    history = fill(10.0, 5)
    Rt = [fill(1.5, 10); fill(0.8, 10)]
    @test Incidence(r).recurrence === r
    cases = reproduction_number(Incidence(r), Rt; history)
    @test cases ≈ reproduction_number(Incidence(gt), Rt; history)
    @test reproduction_number(Case(r), cases; history) ≈
        reproduction_number(Case(gt), cases; history)
    @test mean.(reproduction_number(Instantaneous(r), cases; history)) ≈
        mean.(reproduction_number(Instantaneous(gt), cases; history))
    @test reproduction_number(GrowthRate(r), 0.1) ≈
        reproduction_number(GrowthRate(gt), 0.1)
end

@testitem "A built Recurrence keeps its coupling" begin
    using ReproductionNumber: Incidence
    using ComposableRecurrences: Recurrence
    gt = [0.2, 0.5, 0.3]
    coupling = [0.9 0.1; 0.2 0.8]
    r = Recurrence(gt; coupling)
    Rt = fill(1.2, 2, 8)
    history = fill(5.0, 2, 3)
    @test reproduction_number(Incidence(r), Rt; history) ≈
        reproduction_number(Incidence(gt; coupling), Rt; history)
end

@testitem "A built Recurrence takes no discretisation keywords" begin
    using ReproductionNumber: Case, GrowthRate, Incidence, Instantaneous
    using ComposableRecurrences: Recurrence
    r = Recurrence([0.2, 0.5, 0.3])
    msg = "a built `Recurrence` is used as it is"
    @test_throws msg Incidence(r; max_delay = 10)
    @test_throws msg Case(r; max_delay = 10)
    @test_throws msg Instantaneous(r; max_delay = 10)
    @test_throws msg GrowthRate(r; max_delay = 10)
    @test_throws msg Incidence(r; coupling = [1.0;;])
end
