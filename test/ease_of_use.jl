@testitem "Methods print on one line" begin
    using ReproductionNumber: Instantaneous, Case, Incidence
    using Distributions
    w = [0.2, 0.5, 0.3]
    m = Instantaneous(w; window = 7, prior = Gamma(1.0, 5.0))
    s = repr("text/plain", m)
    @test !occursin('\n', s)
    @test startswith(s, "Instantaneous(")
    @test occursin("window = 7", s)
    @test occursin("prior = Gamma(1.0, 5.0)", s)
    for (name, m) in ("Case(" => Case(w), "Incidence(" => Incidence(w))
        s = repr("text/plain", m)
        @test !occursin('\n', s)
        @test startswith(s, name)
    end
end

@testitem "A number history is the same count every day" begin
    using ReproductionNumber: Instantaneous, Case, Incidence
    using Distributions
    w = [0.2, 0.5, 0.3]
    cases = [3.0, 5, 4, 8, 9, 12, 15]
    strata = permutedims(hcat(cases, 2 .* cases))
    # Instantaneous returns Gamma posteriors and Case returns numbers.
    summaries = d -> [mean(d), var(d)]
    for (M, f) in ((Instantaneous, summaries), (Case, d -> [d]))
        m = M(w)
        a = reproduction_number(m, cases; history = 3.0)
        b = reproduction_number(m, cases; history = fill(3.0, 3))
        @test reduce(vcat, f.(a)) ≈ reduce(vcat, f.(b))
        a = reproduction_number(m, strata; history = 3)
        b = reproduction_number(m, strata; history = fill(3.0, 2, 3))
        @test reduce(vcat, f.(a)) ≈ reduce(vcat, f.(b))
    end
    m = Incidence(w)
    Rt = fill(1.1, 6)
    @test reproduction_number(m, Rt; history = 3.0) ≈
        reproduction_number(m, Rt; history = fill(3.0, 3))
    Rt = fill(1.1, 2, 6)
    @test reproduction_number(m, Rt; history = 3.0) ≈
        reproduction_number(m, Rt; history = fill(3.0, 2, 3))
end

@testitem "Incidence must be case counts" begin
    using ReproductionNumber: Instantaneous, Case
    using Dates
    w = [0.2, 0.5, 0.3]
    days = Date(2026, 1, 1) .+ Day.([0, 2, 2, 3])
    for M in (Instantaneous, Case)
        @test_throws "cannot be negative" reproduction_number(
            M(w), [3.0, -1.0, 4.0]; history = 1.0
        )
        @test_throws "Count a line list" reproduction_number(
            M(w), days; history = 1.0
        )
        @test_throws "missing days" reproduction_number(
            M(w), [3.0, missing, 4.0]; history = 1.0
        )
    end
end

@testitem "end_of_outbreak checks its laws and times" begin
    using Distributions, Dates
    gt = Gamma(2.5, 2.0)
    law = NegativeBinomial(0.5, 0.25)
    onsets = [0.0, 3.0, 5.0]
    @test_throws ArgumentError end_of_outbreak(
        Gamma(1.0, 1.5), gt, onsets; at = 10.0
    )
    days = Date(2026, 1, 1) .+ Day.([0, 3, 5])
    @test_throws "minimum(dates)" end_of_outbreak(
        law, gt, days; at = Date(2026, 1, 20)
    )
    @test_throws "Dates.value" end_of_outbreak(
        law, gt, onsets; at = Date(2026, 1, 20)
    )
end
