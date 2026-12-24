# PACKAGE-OWNED.
#
# A compiled ReverseDiff tape is recorded at one point and replayed at
# others, so a test for zero pressure must be made again on each replay.
# Each tape is recorded with stratum 2 empty and replayed with it full, and
# the other way round, and checked against a fresh value and ForwardDiff.

@testitem "Implied replays across zero pressure" tags = [
    :ad, :reversediff_compiled,
] begin
    using ReproductionNumber, ComposableRecurrences, ReverseDiff, ForwardDiff
    using DiffResults: GradientResult, value, gradient
    using ReproductionNumber: Implied, ByPlace

    K = [0.9 0.3; 0.0 1.2]
    loss(m, groups) = function (θ)
        y = reshape(θ[1:8], 2, 4)
        h = reshape(θ[9:14], 2, 3)
        R = reproduction_number(m, y; history = h, groups = groups)
        # Stratum 1 alone by stratum, as stratum 2 is `NaN` when empty.
        return groups === nothing ? sum(view(R, 1, :)) : sum(R)
    end
    full = vcat(fill(5.0, 8), fill(3.0, 6))
    empty = copy(full)
    empty[2:2:8] .= 0
    empty[10:2:14] .= 0

    implied(; kw...) = Implied(Recurrence([0.2, 0.5, 0.3]; coupling = K); kw...)
    cases = (
        ("by stratum", implied(), nothing),
        ("by group", implied(), [1, 1]),
        ("windowed", implied(window = 2), nothing),
        ("windowed by group", implied(window = 2), [1, 1]),
        ("by place", implied(by = ByPlace()), nothing),
    )
    recorded(at) = at === empty ? "empty" : "full"
    @testset "$name, recorded $(recorded(at))" for (name, m, groups) in cases,
            (at, run) in ((empty, full), (full, empty))

        f = loss(m, groups)
        tape = ReverseDiff.compile(ReverseDiff.GradientTape(f, at))
        res = ReverseDiff.gradient!(GradientResult(run), tape, run)
        @test value(res) ≈ f(run)
        @test gradient(res) ≈ ForwardDiff.gradient(f, run)
        @test all(isfinite, gradient(res))
    end
end
