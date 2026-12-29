# PACKAGE-OWNED.
#
# A user's first gradient often reads its data from untyped globals, as at a
# REPL. Enzyme cannot infer whether such an array is active, so each Enzyme
# mode is checked in a fresh process whose data are ordinary globals, on
# every public route that takes data, against ForwardDiff.

@testsnippet UntypedGlobals begin
    const UNTYPED_GLOBALS_ROUTES = raw"""
    using ReproductionNumber, Distributions, Test
    import ADFixtures  # loads CensoredDistributions
    import DifferentiationInterface as DI
    import Enzyme, ForwardDiff
    using ReproductionNumber: Incidence, Instantaneous, Case, GrowthRate,
        NextGeneration, next_generation_eigen, RenewalSeries, InfectionNoise
    Rt = fill(1.1, 20)
    hist = fill(10.0, 30)
    y = 10.0 .* exp.(0.05 .* (1:20))
    imports = [fill(2.0, 5); zeros(15)]
    one_import = 2.0
    seed = 10.0
    R2 = fill(1.1, 2, 20)
    seeds = [10.0, 5.0]
    onsets = [0.0, 3.0, 5.0]
    at = 10.0
    ats = [10.0, 20.0]
    r = 0.1
    R = 1.5
    V = [1.0 0.0; -0.5 1.0]
    p = 0.4
    series = 10.0 .* exp.(0.05 .* (1:20))
    series_history = fill(8.0, 40)
    places = permutedims(hcat(series, 0.9 .* series))
    places_history = permutedims(hcat(series_history, series_history))
    scores = sin.(1:20)
    day_overdispersion = fill(0.1, 20)
    gt(θ) = Gamma(exp(θ[1]), exp(θ[2]))
    function nb(θ)
        k, m = exp(θ[2]), exp(θ[1])
        return NegativeBinomial(k, k / (k + m))
    end
    F(θ) = [exp(θ[1]) 0.3; 0.2 exp(θ[2])]
    m(θ) = Incidence(gt(θ))
    routes = [
        "Incidence, history" =>
            θ -> sum(reproduction_number(m(θ), Rt; history = hist)),
        "Incidence, seed" => θ -> sum(reproduction_number(m(θ), Rt; seed)),
        "Incidence, add" => θ -> sum(
            reproduction_number(m(θ), Rt; history = hist, add = imports)
        ),
        "Incidence, one add" => θ -> sum(
            reproduction_number(m(θ), Rt; history = hist, add = one_import)
        ),
        "Incidence, strata seeds" =>
            θ -> sum(reproduction_number(Incidence(gt(θ)), R2; seed = seeds)),
        "Incidence, strata seed" =>
            θ -> sum(reproduction_number(Incidence(gt(θ)), R2; seed = seed)),
        "Instantaneous" => θ -> sum(
            mean.(
                reproduction_number(
                    Instantaneous(gt(θ); window = 4), y; history = hist
                )
            )
        ),
        "Case" =>
            θ -> sum(reproduction_number(Case(gt(θ)), y; history = hist)),
        "GrowthRate" => θ -> reproduction_number(GrowthRate(gt(θ)), r),
        "growth_rate" => θ -> growth_rate(GrowthRate(gt(θ)), R),
        "end_of_outbreak" => θ -> end_of_outbreak(nb(θ), gt(θ), onsets; at),
        "end_of_outbreak, times" =>
            θ -> sum(end_of_outbreak(nb(θ), gt(θ), onsets; at = ats)),
        "controlled" => θ -> mean(controlled(nb(θ), p)),
        "NextGeneration" => θ -> reproduction_number(NextGeneration(V), F(θ)),
        "next_generation_eigen" =>
            θ -> first(next_generation_eigen(F(θ), V; r = 0.05)),
        "RenewalSeries" => θ -> logpdf(
            RenewalSeries(
                gt(θ), fill(exp(θ[1]) / 2.3, 20); history = series_history,
                noise = InfectionNoise(; overdispersion = exp(θ[1]) / 25)
            ),
            series
        ),
        "RenewalSeries, coupled places" => θ -> logpdf(
            RenewalSeries(
                gt(θ), fill(exp(θ[1]) / 2.3, 2, 20); history = places_history,
                noise = InfectionNoise(), coupling = [0.9 0.1; 0.1 0.9]
            ),
            places
        ),
        "RenewalSeries, add and overdispersion by day" => θ -> logpdf(
            RenewalSeries(
                gt(θ), fill(exp(θ[1]) / 2.3, 20); history = series_history,
                add = imports,
                noise = InfectionNoise(; overdispersion = day_overdispersion)
            ),
            series
        ),
        "RenewalSeries from scores" => θ -> sum(
            RenewalSeries(
                gt(θ), fill(exp(θ[1]) / 2.3, 20); history = series_history,
                noise = InfectionNoise()
            )(scores)
        ),
    ]
    θ = log.([2.5, 2.0])
    """

    function run_untyped_globals(mode)
        script = UNTYPED_GLOBALS_ROUTES * """
            backend = DI.AutoEnzyme(mode = Enzyme.$(mode))
            @testset "untyped globals, Enzyme $(mode)" begin
                @testset "\$name" for (name, f) in routes
                    g = DI.gradient(f, backend, θ)
                    @test g ≈ ForwardDiff.gradient(f, θ)
                end
            end
            """
        file = tempname() * ".jl"
        write(file, script)
        project = Base.active_project()
        cmd = `$(Base.julia_cmd()) --project=$(project) $(file)`
        return success(pipeline(cmd; stdout = stdout, stderr = stderr))
    end
end

@testitem "Enzyme forward with untyped globals" tags = [
    :ad, :enzyme, :enzyme_forward,
] setup = [UntypedGlobals] begin
    @test run_untyped_globals("Forward")
end

@testitem "Enzyme reverse with untyped globals" tags = [
    :ad, :enzyme, :enzyme_reverse,
] setup = [UntypedGlobals] begin
    @test run_untyped_globals("Reverse")
end
