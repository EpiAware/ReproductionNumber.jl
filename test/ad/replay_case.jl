# PACKAGE-OWNED.
#
# A compiled ReverseDiff tape is recorded at one point and replayed at
# others, so a test for zero pressure must be made again on each replay.
# Each `Case` tape is recorded with no pressure on some cases and replayed
# with pressure on all, and the other way round, and checked against a
# fresh value and ForwardDiff.

@testitem "Case replays across zero pressure" tags = [
    :ad, :reversediff_compiled,
] begin
    using ReproductionNumber, ComposableRecurrences, ReverseDiff, ForwardDiff
    using DiffResults: GradientResult, value, gradient
    using ReproductionNumber: Case

    K = [0.9 0.3; 0.0 1.2]
    full = vcat(fill(5.0, 8), fill(3.0, 6))
    # One series: a single case on day 1 and nothing before it.
    single = copy(full)
    single[1:4] .= (5.0, 0.0, 0.0, 0.0)
    single[9:11] .= 0
    # Two strata: stratum 2 empty throughout.
    coupled = copy(full)
    coupled[2:2:8] .= 0
    coupled[10:2:14] .= 0
    one_series(m) = function (θ)
        return sum(reproduction_number(m, θ[1:4]; history = θ[9:11]))
    end
    strata(m) = function (θ)
        y = reshape(θ[1:8], 2, 4)
        return sum(reproduction_number(m, y; history = reshape(θ[9:14], 2, 3)))
    end
    cases = (
        ("one series", one_series(Case([0.2, 0.5, 0.3])), single),
        (
            "coupled strata",
            strata(Case(Recurrence([0.2, 0.5, 0.3]; coupling = K))),
            coupled,
        ),
    )
    label(at, e) = at === e ? "empty" : "full"
    @testset "$name, from $(label(at, empty))" for (name, f, empty) in cases,
            (at, run) in ((empty, full), (full, empty))

        tape = ReverseDiff.compile(ReverseDiff.GradientTape(f, at))
        res = ReverseDiff.gradient!(GradientResult(run), tape, run)
        @test value(res) ≈ f(run)
        @test gradient(res) ≈ ForwardDiff.gradient(f, run)
        @test all(isfinite, gradient(res))
    end
end
