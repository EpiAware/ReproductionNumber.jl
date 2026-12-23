@testsnippet SameGTMethods begin
    using ReproductionNumber: Case, GrowthRate, Incidence, Instantaneous
    using Distributions: mean
    # Every GT method gives the same answer from `gt` as from `ref`.
    function test_same_gt_methods(gt, ref; Rt, history)
        y = reproduction_number(Incidence(ref), Rt; history)
        @test reproduction_number(Incidence(gt), Rt; history) ≈ y
        @test reproduction_number(Case(gt), y; history) ≈
            reproduction_number(Case(ref), y; history)
        @test mean.(reproduction_number(Instantaneous(gt), y; history)) ≈
            mean.(reproduction_number(Instantaneous(ref), y; history))
        @test reproduction_number(GrowthRate(gt), 0.1) ≈
            reproduction_number(GrowthRate(ref), 0.1)
        return nothing
    end
end

@testitem "Methods take a built Recurrence" setup = [SameGTMethods] begin
    using ComposableRecurrences: Recurrence
    gt = [0.1, 0.3, 0.3, 0.2, 0.1]
    r = Recurrence(gt)
    @test Incidence(r).recurrence === r
    Rt = [fill(1.5, 10); fill(0.8, 10)]
    test_same_gt_methods(r, gt; Rt, history = fill(10.0, 5))
    # A built Recurrence keeps its coupling.
    coupling = [0.9 0.1; 0.2 0.8]
    r2, R2, h2 = Recurrence(gt; coupling), fill(1.2, 2, 8), fill(5.0, 2, 5)
    @test reproduction_number(Incidence(r2), R2; history = h2) ≈
        reproduction_number(Incidence(gt; coupling), R2; history = h2)
end

@testitem "A built Recurrence takes no discretisation keywords" begin
    using ReproductionNumber: Case, GrowthRate, Incidence, Instantaneous
    using ComposableRecurrences: Recurrence
    r = Recurrence([0.2, 0.5, 0.3])
    msg = "a built `Recurrence` is used as it is"
    for method in (Incidence, Case, Instantaneous, GrowthRate)
        @test_throws msg method(r; max_delay = 10)
    end
    @test_throws msg Incidence(r; coupling = [1.0;;])
    @test_throws msg Incidence(r; population = 10.0)
end
