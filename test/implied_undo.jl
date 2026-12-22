@testitem "ByCause undoes infections moved between strata" begin
    using ReproductionNumber: Implied
    using ComposableRecurrences: Recurrence, Redistribute
    w = [0.2, 0.5, 0.3]
    h = ones(2, 3)
    γ = [0.65, 1.3]
    # A tenth of each stratum's infections move to the other.
    move = Redistribute([0.0 1.0; 1.0 0.0], 0.1)
    r = Recurrence(w; modifiers = (; move))
    y = r(repeat(γ, 1, 30); history = h)
    # What each stratum causes is its own R, wherever the infections land.
    @test reproduction_number(Implied(r), y; history = h) ≈ repeat(γ, 1, 30)
end

@testitem "ByCause with moved infections and depletion" begin
    using ReproductionNumber: Implied
    using ComposableRecurrences: Recurrence, Redistribute, Depletion,
        PerStratum, pressure
    w = [0.2, 0.5, 0.3]
    h = ones(2, 3)
    γ = [0.9, 1.6]
    M = [0.9 0.2; 0.1 0.8]
    r = Recurrence(
        w; modifiers = (;
            move = Redistribute(M),
            pool = Depletion(PerStratum([1.0e6, 300.0])),
        )
    )
    y = r(repeat(γ, 1, 40); history = h)
    # Fully susceptible: the gain comes back.
    full = reproduction_number(Implied(r; effective = false), y; history = h)
    @test full ≈ repeat(γ, 1, 40)
    # Effective: each infection a stratum causes counts as drawn from the pool
    # of the stratum it lands in.
    p = pressure(Recurrence(w), y; history = h)
    asked = M * (γ .* p)
    drawn = y ./ asked
    @test reproduction_number(Implied(r), y; history = h) ≈ γ .* (M' * drawn)
end

@testitem "Imports with depletion" begin
    using ReproductionNumber: Implied, ByPlace
    using ComposableRecurrences: Recurrence, Depletion, pressure
    w = [0.2, 0.5, 0.3]
    h = ones(3)
    a = fill(2.0, 40)
    r = Recurrence(w; modifiers = (Depletion(500.0),))
    y = r(fill(1.5, 40); history = h, add = a)
    full = reproduction_number(
        Implied(r; effective = false), y; history = h, add = a
    )
    @test full ≈ fill(1.5, 40)
    p = pressure(r, y; history = h)
    drawn = y ./ (1.5 .* p .+ a)
    @test reproduction_number(Implied(r), y; history = h, add = a) ≈
        1.5 .* drawn
    @test reproduction_number(
        Implied(r; by = ByPlace()), y; history = h, add = a
    ) ≈ 1.5 .* drawn
end

@testitem "The R for a fully susceptible population" begin
    using ReproductionNumber: Implied
    using ComposableRecurrences: Recurrence, Depletion
    w = [0.2, 0.5, 0.3]
    r = Recurrence(w; modifiers = (Depletion(400.0),))
    y = r(fill(2.0, 40); history = ones(3))
    effective = reproduction_number(Implied(r), y; history = ones(3))
    full = reproduction_number(
        Implied(r; effective = false), y; history = ones(3)
    )
    @test full ≈ fill(2.0, 40)
    @test effective[end] < 1
end

@testitem "A modifier that cannot be undone" begin
    using ReproductionNumber: Implied, ByPlace
    using ComposableRecurrences: Recurrence, Allocate
    w = [0.2, 0.5, 0.3]
    h = ones(2, 3)
    r = Recurrence(w; modifiers = (; split = Allocate([1:2], fill(5.0, 1, 30))))
    y = r(fill(1.2, 2, 30); history = h)
    @test_throws "Allocate" reproduction_number(Implied(r), y; history = h)
    # Where infections happen still works.
    place = Implied(r; by = ByPlace())
    @test size(reproduction_number(place, y; history = h)) == (2, 30)
end
