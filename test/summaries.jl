@testsnippet HandTrees begin
    # Index case 1 infects 2 and 3; 2 infects 4 and 5; 3 infects 6. The
    # stopping rule cut off generation 2, so its cases are open.
    stopped = (;
        individuals = (;
            id = 1:6, parent = [0, 1, 1, 2, 2, 3],
            generation = [0, 1, 1, 2, 2, 2],
            birth_time = [0.0, 4.0, 5.0, 8.0, 9.0, 10.0],
            open = [false, false, false, true, true, true],
        ),
        children = (;),
    )
    # A chain that ended on its own: 1 infects 2 and 3, and neither infects
    # anyone.
    ended = (;
        individuals = (;
            id = 1:3, parent = [0, 1, 1], generation = [0, 1, 1],
            birth_time = [0.0, 4.0, 6.5], open = [false, false, false],
        ),
        children = (;),
    )
end

@testitem "Generations R by generation" setup = [HandTrees] begin
    using ReproductionNumber: Generations
    @test reproduction_number(Generations(), stopped) == [2.0, 1.5]
    # The last generation of a chain that ended has R zero.
    @test reproduction_number(Generations(), ended) == [2.0, 0.0]
    @test reproduction_number(Generations(), [stopped, ended]) ==
        [[2.0, 1.5], [2.0, 0.0]]
end

@testitem "chain_summary and extinction_share" setup = [HandTrees] begin
    @test chain_summary(stopped) ==
        (; size = 6, generations = 3, duration = 10.0, extinct = false)
    @test chain_summary(ended) ==
        (; size = 3, generations = 2, duration = 6.5, extinct = true)
    @test extinction_share([stopped, ended, ended, stopped]) == 0.5
    # An open last generation decides extinction.
    open_last = [false, true, true]
    opened = (;
        ended..., individuals = (; ended.individuals..., open = open_last),
    )
    @test !chain_summary(opened).extinct
end

@testitem "Empirical transmission, case and cluster shares" setup = [
    HandTrees,
] begin
    # Closed cases infect 2, 2 and 1 cases.
    @test transmission_share(stopped; top = 1 / 3) ≈ 2 / 5
    @test transmission_share(stopped; top = 0.5) ≈ (2 + 0.5 * 2) / 5
    @test case_share(stopped; top = 2 / 5) ≈ 1 / 3
    @test case_share(stopped; top = 3 / 5) ≈ 0.5
    # Clusters of sizes 3, 1 and 2, rooted at cases 1, 4 and 5.
    individuals = (;
        id = 1:6, parent = [0, 1, 1, 0, 0, 5],
        generation = [0, 1, 1, 0, 0, 1],
        birth_time = [0.0, 3, 4, 1, 2, 6], open = falses(6),
    )
    tree = (; individuals, children = (;))
    shares = ((0, 1, ==), (1, 2 / 3, ≈), (2, 1 / 3, ≈), (3, 0, ==))
    for (n, share, same) in shares
        @test same(cluster_share(tree; size = n), share)
    end
    # A vector of trees pools their clusters: sizes 3, 1, 2 and 3.
    @test cluster_share([tree, ended]; size = 2) ≈ 2 / 4
end

@testitem "Negative binomial share by gamma-Poisson quadrature" begin
    using Distributions, QuadGK
    R, k = 2.5, 0.16
    law = NegativeBinomial(k, k / (k + R))
    # The pmf of the gamma-Poisson mixture, by quadrature over ν.
    ν = Gamma(k, R / k)
    pmf(z) = quadgk(v -> pdf(Poisson(v), z) * pdf(ν, v), 0, Inf)[1]
    zmax = 2000
    p = [pmf(z) for z in 0:zmax]
    for top in (0.1, 0.2, 0.5)
        # Rank cases from the highest offspring count down.
        share, mass = 0.0, 0.0
        for z in zmax:-1:0
            mass >= top && break
            take = min(p[z + 1], top - mass)
            share += z * take
            mass += take
        end
        @test transmission_share(law; top = top) ≈ share / R rtol = 1.0e-6
    end
    for top in (0.5, 0.8, 0.95)
        @test transmission_share(law; top = case_share(law; top = top)) ≈ top
    end
end

@testitem "transmission_share and case_share check top" setup = [
    HandTrees,
] begin
    using Distributions
    law = NegativeBinomial(0.5, 0.2)
    for top in (0, -0.1, 1.5), x in (law, ended)
        @test_throws ArgumentError transmission_share(x; top = top)
        @test_throws ArgumentError case_share(x; top = top)
    end
    @test transmission_share(law; top = 1) ≈ 1
end

@testitem "transmission_share on a controlled law" begin
    using Distributions
    R, k = 2.0, 0.5
    law = NegativeBinomial(k, k / (k + R))
    # Thinning a negative binomial keeps it negative binomial, with mean pR.
    thinned = NegativeBinomial(k, k / (k + 0.5 * R))
    @test transmission_share(controlled(law, 0.5); top = 0.2) ≈
        transmission_share(thinned; top = 0.2) rtol = 1.0e-6
    @test case_share(controlled(law, 0.5); top = 0.8) ≈
        case_share(thinned; top = 0.8) rtol = 1.0e-6
    share = transmission_share(controlled(law, Beta(2.0, 2.0)); top = 0.2)
    @test 0.2 < share < 1
end

@testitem "Shares with no transmission are an error" begin
    using Distributions: Poisson
    individuals = (;
        id = 1:3, parent = [0, 0, 0], generation = [0, 0, 0],
        birth_time = [0.0, 1.0, 2.0], open = falses(3),
    )
    tree = (; individuals, children = (;))
    msgs = ("infect no one", "the offspring law has mean 0")
    for (x, msg, top) in ((tree, msgs[1], 0.2), (Poisson(0.0), msgs[2], 0.5))
        @test_throws msg transmission_share(x; top)
        @test_throws msg case_share(x; top)
    end
end

@testitem "Shares of a law with gaps in its support" begin
    using Distributions
    # A tenth of cases infect 10 people and the rest infect no one, so the
    # top 5% of cases cause half of transmission.
    law = DiscreteNonParametric([0, 10], [0.9, 0.1])
    @test transmission_share(law; top = 0.05) ≈ 0.5
    @test case_share(law; top = 0.5) ≈ 0.05
    # The gap need not start at the mean.
    law = DiscreteNonParametric([0, 1, 20], [0.5, 0.45, 0.05])
    @test transmission_share(law; top = 0.05) ≈ 20 * 0.05 / mean(law)
end

@testitem "Shares of an unbounded law with a gap below the smallest float" begin
    using Distributions
    # Between the two components every probability is zero as a float, with
    # a twentieth of the mass beyond the gap.
    law = MixtureModel([Poisson(0.1), Poisson(2000)], [0.95, 0.05])
    @test iszero(pdf(law, 500))
    # The top 2% of cases all come from the second component, so the share
    # is a sum over its upper tail.
    zs = 1000:3000
    p = pdf.(law, zs)
    above = cumsum(reverse(p))
    i = findfirst(>=(0.02), above)
    upper = reverse(zs)
    tail = sum(upper[1:(i - 1)] .* reverse(p)[1:(i - 1)])
    edge = upper[i] * (0.02 - above[i - 1])
    expected = (tail + edge) / mean(law)
    @test transmission_share(law; top = 0.02) ≈ expected rtol = 1.0e-8
    @test transmission_share(law; top = 0.02) > 0.4
    @test case_share(law; top = expected) ≈ 0.02 rtol = 1.0e-8
end

@testitem "Shares of a point mass and at tiny top" begin
    using Distributions
    # A law with a whole-number mean.
    @test case_share(Dirac(3); top = 0.5) ≈ 0.5
    @test transmission_share(Dirac(3); top = 0.5) ≈ 0.5
    # The round-off in the mass left does not shrink with `top`, so each
    # law ends at any `top`, however small.
    laws = (
        Poisson(1.5), Poisson(2.0), Poisson(7.3),
        NegativeBinomial(0.5, 0.5 / (0.5 + 2.5)),
    )
    for law in laws, top in (1.0e-17, 1.0e-30, 1.0e-300)
        @test 0 <= transmission_share(law; top) <= 1.0e-12
        @test 0 <= case_share(law; top) <= 1.0e-12
    end
end
