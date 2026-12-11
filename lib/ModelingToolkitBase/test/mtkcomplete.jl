using ModelingToolkitBase
using ModelingToolkitBase: t_nounits as t, D_nounits as D, iscomplete
using SymbolicIndexingInterface: variable_index

@testset "@mtkcomplete creates a named, complete system" begin
    @variables x(t)
    @mtkcomplete sys = System([D(x) ~ 2x], t)
    @test nameof(sys) == :sys
    @test iscomplete(sys)
end

@testset "@mtkcomplete with kwargs" begin
    @variables x(t) y(t) z(t)
    @mtkcomplete sys = System([D(x) ~ 2x, z ~ y + x], t; observed = [y ~ 2x + 3])
    @test nameof(sys) == :sys
    @test iscomplete(sys)
    @test isequal(observed(sys), [y ~ 2x + 3])
end

@testset "@mtkcomplete for time-independent system" begin
    @variables x(t)
    @mtkcomplete sys = System([x ~ 1])
    @test nameof(sys) == :sys
    @test iscomplete(sys)
end

@testset "Completed systems are detached from constructor vectors" begin
    @variables x(t) child₊x(t) added₊x(t)
    eq = D(x) ~ -2x
    child = System([eq], t; name = :child)
    added = System([eq], t; name = :added)

    @testset "$description" for (description, children, eqs, expected_eq, state) in (
            ("empty typed vector", System[], [eq], eq, x),
            ("populated typed vector", System[child], Equation[], D(child₊x) ~ -2child₊x, child₊x),
            ("untyped vector", Any[], [eq], eq, x),
        )
        sys = System(eqs, t; systems = children, name = :model)
        results = (
            complete(sys),
            complete(sys; flatten = false),
            mtkcompile(sys),
        )
        push!(children, added)

        @testset "$operation" for (operation, result) in zip(
                ("flattened completion", "hierarchical completion", "compilation"), results
            )
            @test isequal(equations(result), [expected_eq])
            @test isequal(unknowns(result), [state])
            @test variable_index(result, state) == 1
            @test variable_index(result, added₊x) === nothing
        end
    end
end
