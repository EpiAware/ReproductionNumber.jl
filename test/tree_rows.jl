@testitem "Tree summaries read rows with missing index parents" begin
    using ReproductionNumber: Generations
    # Rows as from `rand` of a ComposedDistributions branching process: one
    # named tuple per case, extra fields included, and `missing` for an index
    # case's parent.
    row(id, parent, generation, time, open) = (;
        id, parent, generation, infection_time = time, n_contacts = 0,
        open, course = nothing,
    )
    rows = [
        row(1, missing, 0, 0.0, false), row(2, 1, 1, 4.0, false),
        row(3, 1, 1, 5.0, false), row(4, 2, 2, 8.0, true),
        row(5, 2, 2, 9.0, true), row(6, 3, 2, 10.0, true),
        row(7, missing, 0, 1.0, false),
    ]
    cols = (;
        id = 1:7, parent = [0, 1, 1, 2, 2, 3, 0],
        generation = [0, 1, 1, 2, 2, 2, 0],
        infection_time = [0.0, 4, 5, 8, 9, 10, 1], open = [
            false, false, false, true, true, true, false,
        ],
    )
    t_rows = (; cases = rows, contacts = [])
    t_cols = (; cases = cols, contacts = (;))
    @test reproduction_number(Generations(), t_rows) ==
        reproduction_number(Generations(), t_cols)
    @test chain_summary(t_rows) == chain_summary(t_cols)
    @test transmission_share(t_rows; top = 0.25) ==
        transmission_share(t_cols; top = 0.25)
    @test case_share(t_rows; top = 0.5) == case_share(t_cols; top = 0.5)
    @test cluster_share(t_rows; size = 1) == cluster_share(t_cols; size = 1)
    @test extinction_share([t_rows, t_rows]) ==
        extinction_share([t_cols, t_cols])
    @test reproduction_number(Generations(), t_rows) == [1.0, 1.5]
end
