@testitem "Case matches a hand calculation" begin
    using ReproductionNumber: Case
    using CensoredDistributions, Distributions
    # Lags 1 and 2 with mass 1/2 each, one case a day and none before:
    # the pressure is 0, 1/2, 1, so the day-1 case infected both later
    # cases with probabilities 1 and 1/2, and the day-2 case the other 1/2.
    m = Case([0.5, 0.5])
    @test (@inferred reproduction_number(m, ones(3); history = zeros(2))) ≈
        [1.5, 0.5, 0.0]
    cases = (
        # The day-6 case has no case within two days before it, so it adds
        # nothing to the R of days 4 and 5, which would otherwise be 1/2.
        (m, [1.0, 0, 0, 0, 0, 1], zeros(2), zeros(6)),
        # A GT of exactly 2 days puts all its mass on lag 2, so only the
        # day-1 case can infect the day-3 case.
        (Case(Dirac(2.0); max_delay = 5), [1.0, 0, 1], zeros(5), [1.0, 0, 0]),
    )
    for (method, incidence, history, R) in cases
        @test reproduction_number(method, incidence; history) ≈ R
    end
end

@testitem "Case matches the pairwise formula on a line list" begin
    using ReproductionNumber: Case
    w = [0.1, 0.4, 0.3, 0.2]
    onsets = [0, 1, 1, 3, 4, 9, 9, 10]
    n, L = length(onsets), length(w)
    mass(d) = 1 <= d <= L ? w[d] : 0.0
    p = zeros(n, n)
    for i in 1:n
        total = sum(mass(onsets[i] - onsets[k]) for k in 1:n if k != i)
        total > 0 || continue
        for j in 1:n
            j == i && continue
            p[i, j] = mass(onsets[i] - onsets[j]) / total
        end
    end
    pairwise = vec(sum(p; dims = 1))
    incidence = [Float64(count(==(t), onsets)) for t in 0:10]
    R = reproduction_number(Case(w), incidence; history = zeros(4))
    @test R[onsets .+ 1] ≈ pairwise
end

@testitem "Case over strata matches each stratum alone" begin
    using ReproductionNumber: Case
    m = Case([0.2, 0.5, 0.3])
    I = [1.0 4 2 0 3; 2 0 0 5 1]
    H = [1.0 1 1; 0 0 0]
    R = reproduction_number(m, I; history = H)
    @test size(R) == size(I)
    for i in 1:2
        @test R[i, :] ≈ reproduction_number(m, I[i, :]; history = H[i, :])
    end
end

@testitem "Case index-case R from a Gamma GT" begin
    using ReproductionNumber: Case
    using CensoredDistributions, Distributions
    # The GT masses from day 0, with the day-0 mass taken as same-day
    # transmission. A loop over the masses by hand gives the same value.
    onsets = [0, 2, 3, 3, 5, 6, 6, 7, 8, 9]
    incidence = [Float64(count(==(t), onsets)) for t in 0:9]
    m = Case(Gamma(2.5, 2.0); max_delay = 20, cutoff = 2.0e-3)
    R = reproduction_number(m, incidence; history = zeros(19))
    @test R[1] ≈ 3.8418 atol = 1.0e-4
end
