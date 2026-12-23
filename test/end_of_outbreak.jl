@testitem "end_of_outbreak for Poisson offspring" begin
    using Distributions
    R, gt = 1.5, Gamma(2.5, 2.0)
    onsets = [0.0, 3.0, 5.0, 5.5, 9.0]
    for T in (10.0, 15.0, 25.0)
        @test (@inferred end_of_outbreak(Poisson(R), gt, onsets; at = T)) ≈
            exp(-R * sum(1 .- cdf.(gt, T .- onsets)))
    end
end

@testitem "end_of_outbreak grows to one with time" begin
    using Distributions
    law = NegativeBinomial(0.5, 0.5 / (0.5 + 1.5))
    gt = Gamma(2.5, 2.0)
    onsets = [0.0, 3.0, 5.0, 5.5, 9.0]
    p = end_of_outbreak(law, gt, onsets; at = collect(9.0:2.0:101.0))
    @test length(p) == 47
    @test issorted(p)
    @test p[end] ≈ 1 atol = 1.0e-8
    # A case after the evaluation time contributes G(0), the chance that it
    # infects no one.
    @test end_of_outbreak(law, gt, [0.0, 12.0]; at = 10.0) ≈
        end_of_outbreak(law, gt, [0.0]; at = 10.0) * pdf(law, 0)
end

@testitem "end_of_outbreak with no onsets, a missing one or a GT at 0" begin
    using Distributions
    law, gt = Poisson(1.5), Gamma(2.0, 1.0)
    # No cases, nothing to wait for.
    @test end_of_outbreak(law, gt, Float64[]; at = 10.0) == 1
    # A missing onset gives a missing answer, not a future case.
    @test isnan(end_of_outbreak(law, gt, [0.0, NaN]; at = 10.0))
    # A discrete GT's mass at 0 counts: one case at 0 infects no case at or
    # after 0 with probability exp(-R P(G > 0)).
    p = end_of_outbreak(law, Poisson(2.0), [0.0]; at = 0.0)
    @test p ≈ exp(-1.5 * (1 - pdf(Poisson(2.0), 0)))
end
