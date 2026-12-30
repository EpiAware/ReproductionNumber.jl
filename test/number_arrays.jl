@testitem "Arrays of mixed number types convert to one float type" begin
    const RN = ReproductionNumber
    for (x, T) in (
            (Union{Missing, Float64}[1.0, 2.5], Float64),
            (Union{Int, Float64}[1, 2.5], Float64),
            (Union{Missing, Int}[1, 2], Int),
            (Union{Missing, Float32}[1.0f0], Float32),
            (Real[1, 2.5f0], Float32),
            (Any[1, 2.0], Float64),
        )
        y = RN._as_numbers(x, "x")
        @test y isa Vector{T}
        @test y == x
    end
    # An abstract element type keeps a backend's own numbers.
    using ForwardDiff: Dual
    @test RN._as_numbers(Real[Dual(1.0, 1.0), 2.0], "x") isa
        Vector{<:Dual}
    duals = Vector{Union{Missing, Dual{Nothing, Float64, 1}}}(undef, 2)
    duals .= [Dual(1.0, 1.0), Dual(2.0, 0.0)]
    @test RN._as_numbers(duals, "x") isa Vector{Dual{Nothing, Float64, 1}}
    # One concrete number type is used as it is, and kept as a copy.
    x = [1.0, 2.0]
    @test RN._as_numbers(x, "x") === x
    @test RN._own_numbers(x, "x") == x
    @test RN._own_numbers(x, "x") !== x
    @test_throws "x has missing days" RN._as_numbers(
        Union{Missing, Float64}[1.0, missing], "x"
    )
    @test_throws "give an array of numbers" RN._as_numbers(Any[1.0, "a"], "x")
end

@testitem "RenewalSeries reads columns that could hold missing" begin
    using ReproductionNumber: RenewalSeries, InfectionNoise
    using Distributions
    col(x) = convert(Vector{Union{Missing, Float64}}, x)
    T = 20
    w = [0.2, 0.5, 0.3]
    R = fill(1.05, T)
    h = fill(8.0, 3)
    a = 0.5 .* abs.(cos.(1:T))
    ξ = 0.05 .+ 0.2 .* abs.(sin.(1:T))
    I = round.(10.0 .* exp.(0.02 .* (1:T)))
    z = 0.7 .* sin.(1:T)
    law(R, h, a, ξ) = RenewalSeries(
        w, R; history = h, add = a,
        noise = InfectionNoise(; overdispersion = ξ)
    )
    d = law(R, h, a, ξ)
    u = law(col(R), col(h), col(a), col(ξ))
    @test logpdf(u, col(I)) ≈ logpdf(d, I)
    @test u(col(z)) ≈ d(z)
    @test eltype(u.R) == Float64
    gap = col([1.0; fill(2.0, T - 1)])
    gap[2] = missing
    @test_throws "R has missing days" law(gap, h, a, ξ)
    @test_throws "history has missing days" law(R, gap[1:3], a, ξ)
    @test_throws "add has missing days" law(R, h, gap, ξ)
    @test_throws "overdispersion has missing days" law(R, h, a, gap)
    @test_throws "z has missing days" d(gap)
    @test_throws "the series has missing days" logpdf(d, gap)
end

@testitem "Instantaneous and Case read columns that could hold missing" begin
    using ReproductionNumber: Instantaneous, Case
    using Distributions
    col(x) = convert(Vector{Union{Missing, Float64}}, x)
    y = round.(10.0 .* exp.(0.02 .* (1:20)))
    h = fill(8.0, 3)
    w = [0.2, 0.5, 0.3]
    inst = Instantaneous(w; window = 4)
    @test mean.(reproduction_number(inst, col(y); history = col(h))) ≈
        mean.(reproduction_number(inst, y; history = h))
    @test reproduction_number(Case(w), col(y); history = col(h)) ≈
        reproduction_number(Case(w), y; history = h)
    gap = col(y)
    gap[4] = missing
    @test_throws "missing days" reproduction_number(inst, gap; history = h)
end
