using ModelingToolkit, Symbolics, Test
using ModelingToolkit: t_nounits as t, D_nounits as D
using SymbolicIndexingInterface: variable_index, parameter_index
import BipartiteGraphs
using BipartiteGraphs: BipartiteGraph
using Graphs
using ConstructionBase

@variables x(t) a(t) b(t) c(t)
@parameters p q
@named sys = System(
    [
        D(x) ~ -x + c,
        0 ~ a + 2b - p,
        0 ~ a - b + x,
        0 ~ c^3 + c - q * a,
    ], t
)
@test_throws ArgumentError ModelingToolkit.scc_decomposition(complete(sys))

sys = mtkcompile(sys)
dec = ModelingToolkit.scc_decomposition(sys)
dvs = unknowns(sys)
eqs = equations(sys)
eqvars(i) = Set(Symbolics.get_variables(eqs[only(dec.eq_sccs[i])]))

# The differential equation is excluded; the linear block in `a` precedes the
# nonlinear block in `c`, which depends on it.
@test length(dec.var_sccs) == length(dec.eq_sccs) == 2
@test isequal(dvs[only(dec.var_sccs[1])], a)
@test isequal(dvs[only(dec.var_sccs[2])], c)
@test a in eqvars(1) && !(c in eqvars(1))
@test c in eqvars(2) && a in eqvars(2)
@test dec.islinear == [true, false]

@testset "Merged block indices" begin
    @variables x(t) a(t) [irreducible = true] b(t) [irreducible = true]
    @parameters p q
    @named model = System([D(x) ~ -x, 0 ~ a + x - p, 0 ~ b + 2x - q], t)
    for split in (true, false)
        sys = mtkcompile(model; split)
        for merge_linear in (true, false)
            dec = ModelingToolkit.scc_decomposition(sys; merge_linear)
            @test length(dec.subsystems) == (merge_linear ? 1 : 2)
            for block in dec.subsystems
                @test variable_index.(Ref(block), unknowns(block)) ==
                    collect(eachindex(unknowns(block)))
                @test parameter_index.(Ref(block), parameters(sys)) ==
                    parameter_index.(Ref(sys), parameters(sys))
            end
        end
        @test variable_index.(Ref(sys), unknowns(sys)) == collect(eachindex(unknowns(sys)))
    end
end

@testset "Supported schedules" begin
    @variables a b
    for eqs in ([0 ~ a^3 + a - 1, 0 ~ a^3 + 2a - 3], [0 ~ a^3 + b^3 - 1])
        @named model = System(eqs)
        sys = mtkcompile(model; fully_determined = false)
        @test ModelingToolkit.get_schedule(sys) !== nothing
        @test_throws ["block schedule", "does not cover its equations"] ModelingToolkit.scc_decomposition(sys)
    end
    @variables x(t)
    @named model = System([D(x) ~ -x], t)
    @test_throws ArgumentError ModelingToolkit.scc_decomposition(model)
    sys = mtkcompile(model)
    @test isempty(ModelingToolkit.scc_decomposition(sys).subsystems)
    @test_throws ArgumentError ModelingToolkit.scc_decomposition(
        ConstructionBase.setproperties(sys; schedule = nothing)
    )
end

@testset "Repeated and mixed collapses invalidate caches" begin
    @variables u[1:3] [irreducible = true]
    @mtkcompile sys = System(collect(u) .~ [1, 2, 3])
    dec = ModelingToolkit.scc_decomposition(sys; merge_linear = false)
    @test length(dec.subsystems) == 3
    for j in 2:3
        ModelingToolkit._collapse_into!(dec, 1, [j])
        block = dec.subsystems[1]
        @test variable_index.(Ref(block), unknowns(block)) == collect(1:j)
        A, b = ModelingToolkit.calculate_A_b(block)
        @test size(A) == (j, j)
        @test length(b) == j
    end

    @variables a [irreducible = true] b
    @mtkcompile sys = System([0 ~ a - 1, 0 ~ b^3 + b - 2])
    dec = ModelingToolkit.scc_decomposition(sys; merge_linear = false)
    linear = findfirst(dec.islinear)
    nonlinear = findfirst(!, dec.islinear)
    ModelingToolkit._collapse_into!(dec, linear, [nonlinear])
    block = dec.subsystems[linear]
    @test !dec.islinear[linear]
    @test ModelingToolkit.calculate_A_b(block; throw = false) === nothing
    @test variable_index.(Ref(block), unknowns(block)) == [1, 2]
end

@testset "Condensation graph partition" begin
    # Include excluded destinations before, between and after the solve variables.
    # Also exercise a graph constructed without stored backward adjacency.
    for complete_graph in (true, false)
        graph = BipartiteGraph([[1, 2, 3], [3, 4, 5]], 5)
        complete_graph && (graph = BipartiteGraphs.complete(graph))
        blocks = [[2], [4]]
        icg = ModelingToolkit.scc_condensation_graph(graph, blocks)
        @test blocks == [[2], [4]]
        @test nv(icg) == 5
        for v in vertices(icg), neighbors in (inneighbors, outneighbors)
            @test all(n -> n in vertices(icg), neighbors(icg, v))
        end
        @test isempty(collect(inneighbors(icg, 1)))
        @test all(n -> n > 2, outneighbors(icg, 1))
        for blocks in ([[0]], [[6]], [[2], [2]], [[2, 2]], [Int[]])
            @test_throws ArgumentError ModelingToolkit.scc_condensation_graph(graph, blocks)
        end
        @test nv(ModelingToolkit.scc_condensation_graph(graph, Vector{Int}[])) == 5
    end

    @variables x(t) a(t) [irreducible = true] b(t) [irreducible = true]
    @parameters p q
    @mtkcompile sys = System([D(x) ~ -x, 0 ~ a + x - p, 0 ~ b + 2x - q], t)
    values = Dict(x => 1, p => 3, q => 10, a => 2, b => 8)
    for merge_linear in (true, false)
        dec = ModelingToolkit.scc_decomposition(sys; merge_linear)
        @test length(dec.subsystems) == (merge_linear ? 1 : 2)
        @test issetequal(unknowns(sys)[reduce(vcat, dec.var_sccs)], [a, b])
        for block in dec.subsystems, eq in equations(block)
            @test Symbolics.value(substitute(eq.rhs - eq.lhs, values)) == 0
        end
    end
    @test_throws ArgumentError ModelingToolkit.SCCDecomposition(sys, [[1]], Vector{Int}[])
    @test_throws ["SCC block 1", "equation indices [0]", "outside 1:$(length(equations(sys)))"] ModelingToolkit.SCCDecomposition(sys, [[1]], [[0]])
    @test_throws ["SCC block 1", "unknown indices [0]", "outside 1:$(length(unknowns(sys)))"] ModelingToolkit.SCCDecomposition(sys, [[0]], [[1]])
end
