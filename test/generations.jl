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
