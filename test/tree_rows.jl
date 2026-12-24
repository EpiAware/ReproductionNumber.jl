@testitem "Generations reads rows with missing index parents" setup = [
    HandTrees,
] begin
    using ReproductionNumber: Generations
    # Rows as from `rand` of a ComposedDistributions branching process: one
    # named tuple per case, extra fields included, and `missing` for an index
    # case's parent.
    row(id, parent, generation, time, open) = (;
        id, parent, generation, birth_time = time, n_children = 0,
        open, course = nothing,
    )
    rows = [
        row(1, missing, 0, 0.0, false), row(2, 1, 1, 4.0, false),
        row(3, 1, 1, 5.0, false), row(4, 2, 2, 8.0, true),
        row(5, 2, 2, 9.0, true), row(6, 3, 2, 10.0, true),
        row(7, missing, 0, 1.0, false),
    ]
    # The same cases as columns: the stopped tree and a second index case.
    seventh = (;
        id = 7, parent = 0, generation = 0, birth_time = 1.0, open = false,
    )
    cols = map((c, x) -> [c; x], stopped.individuals, seventh)
    t_rows = (; individuals = rows, children = [])
    t_cols = (; individuals = cols, children = (;))
    @test reproduction_number(Generations(), t_rows) ==
        reproduction_number(Generations(), t_cols)
    @test reproduction_number(Generations(), t_rows) == [1.0, 1.5]
end
