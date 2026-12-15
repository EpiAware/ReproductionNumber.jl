@testitem "WallingaTeunis infector probabilities" begin
    w = [0.1, 0.4, 0.3, 0.2]
    onsets = [0, 2, 3, 3, 5, 6, 6, 7, 8, 9]
    R = reproduction_number(WallingaTeunis(w), onsets)
    @test length(R) == length(onsets)
    # Every case but the index case has a possible infector, so each of
    # their rows sums to one and R sums to their number.
    @test sum(R) ≈ length(onsets) - 1
    @inferred reproduction_number(WallingaTeunis(w), onsets)
end

@testitem "WallingaTeunis matches the pairwise formula" begin
    w = [0.1, 0.4, 0.3, 0.2]
    onsets = [0, 1, 1, 3, 4, 9]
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
    @test reproduction_number(WallingaTeunis(w), onsets) ≈ vec(sum(p; dims = 1))
    # The last case has no infector within the GT lags.
    @test sum(p[end, :]) == 0
end

@testitem "WallingaTeunis from a continuous GT" begin
    using ComposableRecurrences, CensoredDistributions, Distributions
    gt = Gamma(2.5, 2.0)
    onsets = [0, 2, 3, 3, 5, 6, 6, 7, 8, 9]
    m = WallingaTeunis(gt; lags = 20)
    @test m.masses == ComposableRecurrences.delay_masses(gt, 20)
    @test sum(reproduction_number(m, onsets)) ≈ length(onsets) - 1
end
