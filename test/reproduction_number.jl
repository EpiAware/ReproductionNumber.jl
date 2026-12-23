@testsnippet DoubleMethod begin
    using ReproductionNumber
    using ReproductionNumber: ReproductionMethod
    struct Double <: ReproductionMethod end
    ReproductionNumber.reproduction_number(::Double, x::Real) = 2x
    struct Unknown <: ReproductionMethod end
end

@testitem "reproduction_number lifts a scalar method" setup = [DoubleMethod] begin
    @test reproduction_number(Double(), 1.0) == 2.0
    @test reproduction_number(Double(), [1.0, 2.0]) == [2.0, 4.0]
    x = [1.0 2.0 3.0; 4.0 5.0 6.0]
    y = reproduction_number(Double(), x)
    @test size(y) == size(x)
    @test y == 2 .* x
end

@testitem "reproduction_number is type stable" setup = [DoubleMethod] begin
    @inferred reproduction_number(Double(), 1.0)
    @inferred reproduction_number(Double(), [1.0, 2.0])
    @inferred reproduction_number(Double(), [1.0 2.0; 3.0 4.0])
    @test eltype(reproduction_number(Double(), [1.0f0, 2.0f0])) === Float32
end

@testitem "An unknown method raises a MethodError" setup = [DoubleMethod] begin
    for x in (1.0, [1.0, 2.0], [1.0 2.0; 3.0 4.0])
        err = try
            reproduction_number(Unknown(), x)
        catch e
            e
        end
        @test err isa MethodError
        @test err.f === reproduction_number
    end
end

@testitem "No dependency on a PPL or on fitting packages" begin
    using TOML
    using ReproductionNumber
    project = TOML.parsefile(
        joinpath(pkgdir(ReproductionNumber), "Project.toml")
    )
    forbidden = (
        "Turing", "DynamicPPL", "Wren", "DistributionsInference",
        "ComposableTuringIDModels",
    )
    for section in ("deps", "weakdeps")
        names = keys(get(project, section, Dict{String, Any}()))
        for name in forbidden
            @test !(name in names)
        end
    end
end

@testitem "Loading the package invalidates nothing" begin
    # A fresh process, so the package is not already loaded. Its dependencies
    # load first, so only invalidations from this package are counted.
    using TOML, ReproductionNumber
    deps = TOML.parsefile(
        joinpath(pkgdir(ReproductionNumber), "Project.toml")
    )["deps"]
    load_deps = join(
        (
            "Base.require(Base.PkgId(Base.UUID(\"$uuid\"), \"$name\"))"
                for (name, uuid) in deps
        ),
        "\n"
    )
    code = """
    $load_deps
    using SnoopCompileCore
    invalidations = @snoop_invalidations using ReproductionNumber
    using SnoopCompile
    print(length(invalidation_trees(invalidations)))
    """
    # Without coverage: a test run with coverage passes it on, and the
    # instrumented code reports methods superseded that nothing invalidated.
    cmd = `$(Base.julia_cmd()) --code-coverage=none --startup-file=no
        --project=$(Base.active_project()) -e $code`
    @test parse(Int, readchomp(cmd)) == 0
end
