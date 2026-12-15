@testitem "Observation error composes Incidence, Convolution and a count law" begin
    using ComposableRecurrences, CensoredDistributions, Distributions
    using ReproductionNumber: Incidence
    # Constant Rt = R with the GT all on lag 1 gives infections c R^t, from
    # c infections on day 0. A delay of exactly 2 days and ascertainment q
    # then give expected counts q c R^(t - 2), and Poisson counts.
    R, c, q, T = 1.2, 10.0, 0.4, 8
    infections = reproduction_number(
        Incidence([1.0]), fill(R, T); history = [c]
    )
    @test infections ≈ c .* R .^ (1:T)
    delay = ComposableRecurrences.delay_masses(Dirac(2.0), 3)
    @test delay == [0.0, 0.0, 1.0]
    expected = Convolution(delay)(infections; history = [c / R, c], gain = q)
    @test expected ≈ [q * c * R^(t - 2) for t in 1:T]
    d = product_distribution(Poisson.(expected))
    counts = [3, 4, 5, 6, 7, 8, 10, 12]
    @test logpdf(d, counts) ≈
        sum(logpdf(Poisson(q * c * R^(t - 2)), counts[t]) for t in 1:T)
end
