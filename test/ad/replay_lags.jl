# PACKAGE-OWNED.
#
# A compiled ReverseDiff tape keeps the number of generation time days it was
# recorded with. A given `max_delay` sets that number, so a replay at moved
# GT parameters matches a fresh run. Without one, a replay matches a fresh
# run with the recorded number of days, and a replay that needs more days
# than `cutoff` allows is an error that asks for a `max_delay`.

@testitem "Generation time days replay" tags = [
    :ad, :reversediff_compiled,
] begin
    using ReproductionNumber, ReverseDiff, ForwardDiff, Distributions
    # Loads CensoredDistributions, which discretises a continuous GT.
    import ADFixtures
    using DiffResults: GradientResult, value, gradient
    using ReproductionNumber: Instantaneous, Case, Incidence, GrowthRate

    incidence = 10.0 .* exp.(0.05 .* (1:12))
    x0 = [log(2.5), log(2.0)]
    moves = ([0.05, -0.05], [-0.1, 0.08], [0.2, -0.15])
    gamma(θ) = Gamma(exp(θ[1]), exp(θ[2]))
    methods = (
        "Instantaneous" => (gt; kw...) -> Instantaneous(gt; window = 4, kw...),
        "Case" => (gt; kw...) -> Case(gt; kw...),
    )
    loss(method, kw) = function (θ)
        m = method(gamma(θ); kw...)
        R = reproduction_number(m, incidence; history = fill(8.0, 30))
        return sum(x -> x isa Real ? x : mean(x), R)
    end
    function replay(f, at, run)
        tape = ReverseDiff.compile(ReverseDiff.GradientTape(f, at))
        return ReverseDiff.gradient!(GradientResult(run), tape, run)
    end

    @testset "$name with max_delay" for (name, method) in methods,
            move in moves

        f = loss(method, (; max_delay = 25))
        res = replay(f, x0, x0 .+ move)
        @test value(res) ≈ f(x0 .+ move)
        @test gradient(res) ≈ ForwardDiff.gradient(f, x0 .+ move)
    end

    @testset "$name, no max_delay, fewer days" for (name, method) in methods
        # A shorter GT needs fewer days than were recorded: the replay keeps
        # the recorded number, as a fresh run with that `max_delay` does.
        days = ReproductionNumber._gt_lags(gamma(x0), nothing, 1.0e-3) - 1
        run = x0 .+ [-0.05, -0.05]
        res = replay(loss(method, (;)), x0, run)
        fixed = loss(method, (; max_delay = days))
        @test value(res) ≈ fixed(run)
        @test gradient(res) ≈ ForwardDiff.gradient(fixed, run)
    end

    @testset "$name, no max_delay, more days" for (name, method) in methods
        f = loss(method, (;))
        tape = ReverseDiff.compile(ReverseDiff.GradientTape(f, x0))
        run = x0 .+ [0.3, 0.3]
        err = try
            ReverseDiff.gradient!(similar(run), tape, run)
            nothing
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin("it needs max_delay >=", sprint(showerror, err))
    end

    @testset "$name, no max_delay, more days" for (name, f) in (
            # A GT with no `mgf` is discretised by `GrowthRate` too.
            "GrowthRate" => θ -> reproduction_number(
                GrowthRate(LogNormal(θ[1], exp(θ[2]))), 0.1
            ),
            "Incidence" => θ -> sum(
                reproduction_number(
                    Incidence(gamma(θ)), fill(1.1, 6); history = fill(8.0, 30)
                )
            ),
        )
        at = name == "GrowthRate" ? [log(5.0), log(0.4)] : x0
        tape = ReverseDiff.compile(ReverseDiff.GradientTape(f, at))
        run = at .+ [0.3, 0.3]
        @test_throws "it needs max_delay >=" ReverseDiff.gradient!(
            similar(run), tape, run
        )
    end

    @testset "GT with a fixed shape, more days" begin
        # The fixed shape is promoted to a tracked number on no tape.
        f = function (θ)
            m = Instantaneous(Gamma(2.5, exp(θ[1])); window = 4)
            R = reproduction_number(m, incidence; history = fill(8.0, 30))
            return sum(mean.(R))
        end
        tape = ReverseDiff.compile(ReverseDiff.GradientTape(f, [log(2.0)]))
        run = [log(4.0)]
        @test_throws "it needs max_delay >=" ReverseDiff.gradient!(
            similar(run), tape, run
        )
    end

    @testset "GT from indexed parameters, more days" begin
        # Numbers indexed from a tracked array take their values lazily; the
        # check brings them up to date before it reads them.
        f = function (θ)
            m = Instantaneous(Gamma(θ[1], θ[2]); window = 4)
            R = reproduction_number(m, incidence; history = fill(8.0, 30))
            return sum(mean.(R))
        end
        tape = ReverseDiff.compile(ReverseDiff.GradientTape(f, [2.5, 2.0]))
        # Only the scale moves.
        run = [2.5, 4.0]
        @test_throws "it needs max_delay >=" ReverseDiff.gradient!(
            similar(run), tape, run
        )
    end

    @testset "A duck-typed GT, recorded short and replayed long" begin
        # A GT that is not a Distributions type is counted on its rebuilt
        # values by `delay_lags`, and counted again on a replay.
        duck(θ) = ADFixtures.DuckGT(gamma(θ))
        f = function (θ)
            m = Incidence(duck(θ))
            return sum(
                reproduction_number(m, fill(1.1, 6); history = fill(8.0, 40))
            )
        end
        tape = ReverseDiff.compile(ReverseDiff.GradientTape(f, x0))
        run = x0 .+ [0.3, 0.3]
        @test_throws "it needs max_delay >=" ReverseDiff.gradient!(
            similar(run), tape, run
        )
        # A shorter GT keeps the recorded days, as a fresh run with that
        # `max_delay` does.
        days = ReproductionNumber._gt_lags(duck(x0), nothing, 1.0e-3) - 1
        short = x0 .+ [-0.05, -0.05]
        fixed = function (θ)
            m = Incidence(duck(θ); max_delay = days)
            return sum(
                reproduction_number(m, fill(1.1, 6); history = fill(8.0, 40))
            )
        end
        res = ReverseDiff.gradient!(GradientResult(short), tape, short)
        @test value(res) ≈ fixed(short)
        @test gradient(res) ≈ ForwardDiff.gradient(fixed, short)
    end

    @testset "Incidence with max_delay" for move in moves
        f = function (θ)
            m = Incidence(gamma(θ[1:2]); max_delay = 25)
            Rt = exp.(θ[3:end])
            return sum(reproduction_number(m, Rt; history = fill(8.0, 30)))
        end
        at = vcat(x0, zeros(6))
        run = vcat(x0 .+ move, fill(0.1, 6))
        res = replay(f, at, run)
        @test value(res) ≈ f(run)
        @test gradient(res) ≈ ForwardDiff.gradient(f, run)
    end
end
