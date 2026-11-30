using ModelingToolkitBase
using ModelingToolkitBase: t_nounits as t, D_nounits as D, SymbolicContinuousCallback, SymbolicDiscreteCallback
using OrdinaryDiffEqTsit5: Tsit5
using Symbolics: SConst
using Test

@testset "Simple metadata bindings" begin
    @variables x(t) = 1 y(t) = x
    @parameters p = 1 q = p
    @named sys = System([D(x) ~ p * x, D(y) ~ q * y], t)
    @test isequal(bindings(sys), Dict(y => x, q => p))
    @test isequal(initial_conditions(sys), Dict(x => SConst(1), p => SConst(1)))
end

@testset "Array bindings" begin
    @variables x(t)[1:2] = [1.0, 2.0] y(t)[1:2] = [x[1], 2.0]
    @parameters p[1:2] = [2.0, 3.0] q[1:2] = [p[1], 4.0]
    @named sys = System(Equation[], t, [x, y], [p, q])
    @test isequal(bindings(sys), Dict(y => SConst([x[1], 2.0]), q => SConst([p[1], 4.0])))
    @test isequal(initial_conditions(sys), Dict(x => SConst([1.0, 2.0]), p => SConst([2.0, 3.0])))
end

@testset "Prefer keyword over metadata" begin
    @variables x(t) = 1 y(t) = x
    @parameters p = 1 q = p
    @named sys = System(
        [D(x) ~ p * x, D(y) ~ q * y], t;
        bindings = [x => y, p => q, y => nothing, q => nothing],
        initial_conditions = [y => 2, q => 2, x => nothing, p => nothing]
    )
    @test isequal(bindings(sys), Dict(x => y, p => q))
    @test isequal(initial_conditions(sys), Dict(y => SConst(2), q => SConst(2)))
end

@testset "Arrays are atomic" begin
    @variables x(t)[1:2]
    @test_throws ModelingToolkitBase.IndexedArrayKeyError System(D(x) ~ x, t; bindings = [x[1] => x[2]], name = :a)
    @test_throws ModelingToolkitBase.IndexedArrayKeyError System(D(x) ~ x, t; initial_conditions = [x[1] => 1], name = :a)
    @test_throws ModelingToolkitBase.IndexedArrayKeyError System(D(x) ~ x, t; guesses = [x[1] => 1], name = :a)
end

@testset "Parameter bindings cannot involve variables" begin
    @variables x(t)
    @parameters p = 2x + 1
    @test_throws ["parameter p", "encountered binding", "non-parameter"] System(D(x) ~ x, t, [x], [p]; name = :a)
end

@testset "Discrete unknowns eventually become parameters" begin
    @variables x(t)
    @discretes d1(t) = x d2(t) = d1
    cev = SymbolicContinuousCallback([x ~ 1.0], [d1 ~ Pre(x)]; discrete_parameters = [d1])
    dev = SymbolicDiscreteCallback(1.0, [d2 ~ Pre(x)]; discrete_parameters = [d2])
    @named sys = System([D(x) ~ x], t, [x, d1, d2], []; continuous_events = [cev], discrete_events = [dev])
    @test d1 in Set(unknowns(sys))
    @test d2 in Set(unknowns(sys))
    csys = ModelingToolkitBase.discrete_unknowns_to_parameters(sys)
    @test d1 in Set(parameters(csys))
    @test d2 in Set(parameters(csys))
    if @isdefined(ModelingToolkit)
        ts = TearingState(sys)
        ssys = ts.sys
        @test d1 in Set(parameters(ssys))
        @test d2 in Set(parameters(ssys))
    end
end

@testset "`missing` bindings are bindings and not initial conditions" begin
    @variables x(t)
    @parameters p = missing
    @named sys = System(D(x) ~ x * p, t)
    @test bindings(sys)[p] === ModelingToolkitBase.COMMON_MISSING
end

function SubComp(; k, name)
    @parameters k = k
    return System(Equation[], t, [], [k]; name)
end

function Comp(; name)
    @parameters k
    @variables x(t)
    @named sub = SubComp(; k)
    return System([D(x) ~ sub.k * x + k], t; systems = [sub], name)
end

function BadComp(; name)
    @parameters k
    @variables x(t)
    @named sub = SubComp(; k = x)
    return System([D(x) ~ sub.k * x + k], t; systems = [sub], name)
end


@testset "Parameter can be bound to parameter in parent system" begin
    @named sys = Comp()
    nnsys = toggle_namespacing(sys, false)
    @test issetequal(ModelingToolkitBase.get_ps(sys), [nnsys.k, nnsys.sub.k])
    @test isempty(ModelingToolkitBase.get_bindings(sys))
    @test isequal(bindings(sys)[nnsys.sub.k], nnsys.k)
    csys = complete(sys)
    @test issetequal(parameters(csys), [nnsys.k])
    @test issetequal(bound_parameters(csys), [nnsys.sub.k])

    @named sys = BadComp()
    nnsys = toggle_namespacing(sys, false)
    @test issetequal(ModelingToolkitBase.get_ps(sys), [nnsys.k, nnsys.sub.k])
    @test_throws ["Bindings", "functions of other parameters"] complete(sys)
end

@testset "Cannot have `missing` bindings for non-floating-point parameters" begin
    @parameters p::Int q::String
    @test_throws "only valid for solvable" System(Equation[], t, [], [p]; bindings = [p => missing], name = :a)
    @parameters p::Int q::String
    @test_throws "only valid for solvable" System(Equation[], t, [], [q]; bindings = [q => missing], name = :a)
end

@testset "Binding shape must match array parameter (#5259)" begin
    @parameters B[1:2, 1:1] L = 2.0
    @variables x(t)[1:2]
    eqs = [D(x[i]) ~ B[i, 1] - x[i] for i in 1:2]
    # Vector bound to 2×1 parameter
    @test_throws ["binding for", "size (2,)", "size (2, 1)"] System(
        eqs, t, [x], [B, L]; name = :col, bindings = Dict(B => [0.0, 0.5])
    )
    # Symbolic vector (column literal without ;;)
    @test_throws ["binding for", "size (2,)", "size (2, 1)"] System(
        eqs, t, [x], [B, L]; name = :col, bindings = Dict(B => [0.0; 1 / L])
    )
    # Transposed matrix
    @test_throws ["binding for", "size (1, 2)", "size (2, 1)"] System(
        eqs, t, [x], [B, L]; name = :col, bindings = Dict(B => [0.0 1 / L])
    )
    # Matching 2×1 shape is accepted
    sys = System(eqs, t, [x], [B, L]; name = :col, bindings = Dict(B => [0.0; 1 / L;;]))
    @test size(bindings(sys)[B]) == (2, 1)
    # Same element count, different per-dimension sizes
    @parameters C[1:2, 1:3]
    @test_throws ["binding for", "size (3, 2)", "size (2, 3)"] System(
        Equation[], t, [], [C]; name = :mat, bindings = Dict(C => [1 2; 3 4; 5 6])
    )
end

@testset "Callable parameter bound to a function via `bindings` (#5259)" begin
    array_parameter(x) = [x, 2x]
    @parameters foo(::Real)[1:2]
    @variables z(t)
    sys = System(
        [D(z) ~ foo(z)[2]], t, [z], [foo];
        name = :c, bindings = Dict(foo => array_parameter)
    )
    @test haskey(bindings(sys), foo)
    # `build_initializeprob = false` skips the initialization system, where the
    # substituted call `(array_parameter(z))[2]` has symtype `Any` and tearing
    # cannot form `0 ~ rhs - lhs` from it:
    # https://github.com/SciML/ModelingToolkit.jl/issues/5282
    prob = ODEProblem(
        mtkcompile(sys), [z => 1.0], (0.0, 1.0); build_initializeprob = false
    )
    sol = solve(prob, Tsit5())
    @test sol[z][end] ≈ exp(2) rtol = 1.0e-5
end

@testset "Symbol keys in initial_conditions, guesses, and bindings" begin
    @variables x(t)
    @parameters p d
    eqs = [D(x) ~ p - d * x]

    sys = System(
        eqs, t; initial_conditions = [:x => 1.0, :p => 2.0],
        guesses = [:x => 0.5], bindings = [:d => 2p], name = :a
    )
    @test isequal(initial_conditions(sys), Dict(x => SConst(1.0), p => SConst(2.0)))
    @test isequal(guesses(sys), Dict(x => SConst(0.5)))
    @test isequal(bindings(sys), Dict(d => 2p))
end

@testset "System keyword name resolution" begin
    @variables x(t) solo(t) y(t) measured(t)
    @parameters p gain
    left = System(
        [D(x) ~ -gain * x, D(solo) ~ 0], t, [x, solo], [gain];
        name = :left, observed = [measured ~ solo]
    )
    right = System([D(x) ~ -x], t; name = :right)
    branch = System(Equation[], t; name = :branch, systems = [left, right])
    parent_system(; kwargs...) = System(
        [D(x) ~ -p * x], t, [x], [p];
        name = :parent, systems = [branch], observed = [y ~ x], kwargs...
    )
    left_x = Symbol("branch₊left₊x")
    right_x = Symbol("branch₊right₊x")
    left_gain = Symbol("branch₊left₊gain")
    left_measured = Symbol("branch₊left₊measured")

    for (keyword, read_map) in ((:initial_conditions, initial_conditions), (:guesses, guesses), (:bindings, bindings))
        @testset "$keyword" begin
            with_keyword(entries) = parent_system(; keyword => entries)
            nested_only(entries) = System(Equation[], t; name = :parent, systems = [branch], keyword => entries)

            @testset "Local and qualified names" begin
                @test isequal(read_map(with_keyword([:p => 2.0])), Dict(p => SConst(2.0)))
                entries = [left_x => 3.0, right_x => 4.0, left_gain => 5.0]
                expected = Dict(branch.left.x => SConst(3.0), branch.right.x => SConst(4.0), branch.left.gain => SConst(5.0))
                @test isequal(read_map(with_keyword(entries)), expected)
                @test isequal(read_map(with_keyword([:x => 6.0])), Dict(x => SConst(6.0)))
            end

            @testset "Child-only and unknown names" begin
                @test_throws ArgumentError with_keyword([:solo => 1.0])
                @test_throws ["solo", "branch₊left₊solo"] with_keyword([:solo => 1.0])
                @test_throws ArgumentError nested_only([:x => 1.0])
                @test_throws ["branch₊left₊x", "branch₊right₊x"] nested_only([:x => 1.0])
                @test_throws ArgumentError with_keyword([:unknown_name => 1.0])
                @test_throws ArgumentError with_keyword([Symbol("branch₊left₊unknown_name") => 1.0])
            end

            @testset "Observable names" begin
                by_name = read_map(with_keyword([:y => 3.0]))
                @test isequal(by_name, Dict(y => SConst(3.0)))
                @test isequal(by_name, read_map(with_keyword([y => 3.0])))
                @test isequal(read_map(with_keyword([left_measured => 4.0])), Dict(branch.left.measured => SConst(4.0)))
            end

            @testset "Pair vectors and canonical maps" begin
                @test isempty(read_map(with_keyword(Any[])))
                @test isequal(read_map(with_keyword(Any[branch.left.x => 7.0])), Dict(branch.left.x => SConst(7.0)))
                @test isequal(read_map(with_keyword(Any[left_x => 8.0])), Dict(branch.left.x => SConst(8.0)))

                canonical = ModelingToolkitBase.SymmapT()
                variable = ModelingToolkitBase.unwrap(x)
                canonical[variable] = SConst(9.0)
                sys = with_keyword(canonical)
                @test isequal(read_map(sys)[x], SConst(9.0))
                canonical[variable] = SConst(11.0)
                @test isequal(read_map(sys)[x], SConst(11.0))
            end
        end
    end
end

@testset "Qualified keyword names reach a compiled ODEProblem" begin
    @variables x(t)
    @parameters p
    leaf = System([D(x) ~ -p * x], t; name = :leaf)
    branch = System(Equation[], t; name = :branch, systems = [leaf])
    sys = System(
        Equation[], t; name = :parent, systems = [branch],
        initial_conditions = [Symbol("branch₊leaf₊x") => 3.0],
        bindings = [Symbol("branch₊leaf₊p") => 2.0]
    )
    prob = ODEProblem(mtkcompile(sys), [], (0.0, 1.0))
    @test only(prob.u0) ≈ 3.0
    sol = solve(prob, Tsit5(); abstol = 1.0e-9, reltol = 1.0e-9)
    @test only(sol.u[end]) ≈ 3exp(-2) rtol = 1.0e-7
end

@testset "Qualified keyword names respect variable scope" begin
    @variables x(t)
    @parameters p
    for (scope, expected_name) in ((ParentScope, Symbol("branch₊middle₊p")), (GlobalScope, :p))
        @testset "$scope" begin
            rate = scope(p)
            leaf = System([D(x) ~ -rate * x], t, [x], [rate]; name = :leaf)
            middle = System(Equation[], t, [], []; name = :middle, systems = [leaf])
            branch = System(Equation[], t, [], []; name = :branch, systems = [middle])
            root_with_binding(key) = System(
                Equation[], t, [], []; name = :root, systems = [branch],
                initial_conditions = [Symbol("branch₊middle₊leaf₊x") => 3.0],
                bindings = [key => 2.0]
            )
            root = root_with_binding(Symbol("branch₊middle₊leaf₊p"))
            parameter = only(parameters(root))
            @test ModelingToolkitBase.getname(parameter) === expected_name
            @test any(isequal(only(keys(bindings(root)))), parameters(root))
            @test isequal(bindings(root_with_binding(Symbol("branch.middle.leaf.p"))), Dict(parameter => SConst(2.0)))
            for system in (root_with_binding(parameter), root)
                prob = ODEProblem(mtkcompile(system), [], (0.0, 1.0))
                sol = solve(prob, Tsit5(); abstol = 1.0e-9, reltol = 1.0e-9)
                @test only(sol.u[end]) ≈ 3exp(-2) rtol = 1.0e-7
            end
        end
    end
end

@testset "Flattened subsystem keyword names accept both separators" begin
    @variables x(t)
    @parameters p
    leaf = System([D(x) ~ -p * x], t; name = :leaf)
    branch = ModelingToolkitBase.flatten(System(Equation[], t; name = :branch, systems = [leaf]))
    @test isempty(ModelingToolkitBase.get_systems(branch))
    parameter = only(parameters(branch))
    @test ModelingToolkitBase.getname(parameter) === :leaf₊p
    for (keyword, read_map) in ((:initial_conditions, initial_conditions), (:guesses, guesses), (:bindings, bindings))
        @testset "$keyword" begin
            root(entries) = System(Equation[], t; name = :root, systems = [branch], keyword => entries)
            expected = Dict(only(parameters(root(Any[]))) => SConst(2.0))
            for key in (:branch₊leaf₊p, Symbol("branch.leaf.p"), Symbol("branch₊leaf.p"))
                @test isequal(read_map(root([key => 2.0])), expected)
            end
        end
    end
end

@testset "Qualified keyword paths through literal subsystem names" begin
    @parameters p
    leaf(name) = System(Equation[], t, [], [p]; name)
    literal = leaf(:outer₊leaf)
    scoped_literal = System(Equation[], t, [], [GlobalScope(p)]; name = :outer₊leaf)
    nested = System(Equation[], t; name = :outer, systems = [leaf(:leaf)])
    empty_literal = System(Equation[], t; name = :outer₊leaf)
    for key in (:outer₊leaf₊p, Symbol("outer.leaf.p"))
        root(systems) = System(Equation[], t; name = :root, systems, guesses = [key => 2])
        @test isequal(guesses(root([literal])), Dict(literal.p => SConst(2)))
        @test isequal(guesses(root([empty_literal, nested])), Dict(nested.leaf.p => SConst(2)))
        @test isequal(guesses(root([nested, literal])), Dict(literal.p => SConst(2)))
        @test_throws ["Ambiguous", "(:outer₊leaf, :p) => p", "(:outer, :leaf, :p) => outer₊leaf₊p"] root([nested, scoped_literal])
    end
end

@testset "Qualified array names collect all scoped candidates" begin
    @parameters xx[1:2]
    scoped_parameters = [ParentScope(xx[1]), xx[2]]
    diagnostic = ArgumentError("Ambiguous System keyword name arr0₊xx. It matches (:arr0, :xx) => arr0₊xx and (:arr0, :xx) => xx.")
    for ps in (scoped_parameters, reverse(scoped_parameters))
        child = System(Equation[], t, [], ps; name = :arr0)
        @test_throws diagnostic System(Equation[], t; name = :root, systems = [child], guesses = [:arr0₊xx => [2.0, 3.0]])
    end

    # Different projections of an ordinary array resolve to one namespaced key.
    child = System(Equation[], t, [], [xx[1], xx[2]]; name = :arr0)
    sys = System(Equation[], t; name = :root, systems = [child], guesses = [:arr0₊xx => [2.0, 3.0]])
    @test isequal(guesses(sys), Dict(child.xx => SConst([2.0, 3.0])))
end

@testset "Qualified keyword names preserve literal dots in child names" begin
    @parameters p
    dotted = System(Equation[], t, [], [p]; name = Symbol("a.b"))
    namespaced = System(Equation[], t, [], [p]; name = :a₊b)
    key = Symbol("a.b₊p")
    root(systems) = System(Equation[], t; name = :root, systems, guesses = [key => 2])
    @test isequal(guesses(root([dotted])), Dict(dotted.p => SConst(2)))
    @test isequal(guesses(root([namespaced])), Dict(namespaced.p => SConst(2)))
    for children in ([dotted, namespaced], [namespaced, dotted])
        @test_throws ArgumentError root(children)
        @test_throws ["Ambiguous", "Symbol(\"a.b\"), :p)", "=> a₊b₊p"] root(children)
    end
end

@testset "Repeated keyword entries preserve symbolic discovery" begin
    @variables x(t) z
    @parameters p q = 7 r s
    equations = [D(x) ~ -p * x]
    for entries in ([:p => 2], Pair[:p => q, :p => 2], Any[(:p, q), (key = :p, value = 2)])
        sys = System(equations, t; name = :sys, bindings = entries, initial_conditions = [x => 3.0])
        @test isequal(parameters(sys), [ModelingToolkitBase.unwrap(p)])
        prob = ODEProblem(mtkcompile(sys), [], (0.0, 1.0))
        sol = solve(prob, Tsit5(); abstol = 1.0e-9, reltol = 1.0e-9)
        @test only(sol.u[end]) ≈ 3exp(-2) rtol = 1.0e-7
    end
    for entries in ([p => q, p => 2], Any[p => q, p => 2])
        sys = System(equations, t; name = :sys, bindings = entries, initial_conditions = [x => 3.0])
        @test isequal(parameters(sys), ModelingToolkitBase.unwrap.([p, q]))
        prob = ODEProblem(mtkcompile(sys), [], (0.0, 1.0))
        @test prob.ps[q] == 7.0
        sol = solve(prob, Tsit5(); abstol = 1.0e-9, reltol = 1.0e-9)
        @test only(sol.u[end]) ≈ 3exp(-2) rtol = 1.0e-7
    end

    sys = System(z ~ p; name = :sys, bindings = Pair[:p => r, s => q, s => 3, :p => 2])
    @test Set(parameters(sys)) == Set(ModelingToolkitBase.unwrap.([p, s, q]))
end

@testset "Time-independent child unknown bindings fail at construction" begin
    @variables z
    leaf = System(z ~ 1; name = :leaf)
    root(key) = System(Equation[]; name = :root, systems = [leaf], bindings = [key => 2])
    @test_throws ArgumentError root(leaf.z)
    @test_throws ArgumentError root(:leaf₊z)
end

@testset "Time-independent child unknowns allow omitted bindings" begin
    @variables z
    leaf = System(z ~ 1; name = :leaf)
    root(key, value) = System(Equation[], nothing, [], []; name = :root, systems = [leaf], bindings = [key => value])
    for key in (leaf.z, :leaf₊z)
        for value in (nothing, ModelingToolkitBase.COMMON_NOTHING)
            sys = root(key, value)
            @test isempty(bindings(sys))
            @test isempty(bindings(ModelingToolkitBase.flatten(sys)))
        end
        @test_throws ArgumentError root(key, 2.0)
    end
end

@testset "Explicit symbolic identity keys keep their overwrite order" begin
    @variables x(t)
    @parameters p
    raw = ModelingToolkitBase.unwrap(x)
    entries = IdDict{Any, Any}(x => 1.0, raw => 2.0)
    @test length(entries) == 2
    # The constructor visits the identity dictionary in its iteration order.
    expected = SConst(last(collect(values(entries))))
    for (keyword, read_map) in ((:initial_conditions, initial_conditions), (:guesses, guesses), (:bindings, bindings))
        @testset "$keyword" begin
            with_keyword(entries) = System([D(x) ~ -p * x], t; name = :sys, keyword => entries)
            @test isequal(read_map(with_keyword(entries)), Dict(x => expected))
            mixed = copy(entries)
            mixed[:p] = 3.0
            expected_mixed = SConst(last([v for (k, v) in mixed if k !== :p]))
            @test isequal(read_map(with_keyword(mixed)), Dict(x => expected_mixed, p => SConst(3.0)))
            mixed[:x] = 2.0
            @test_throws ArgumentError with_keyword(mixed)
        end
    end
end

@testset "System keyword aliases must agree" begin
    @variables x(t)
    @parameters p
    for (keyword, read_map) in ((:initial_conditions, initial_conditions), (:guesses, guesses), (:bindings, bindings))
        @testset "$keyword" begin
            with_keyword(entries) = System([D(x) ~ -p * x], t; name = :sys, keyword => entries)
            for entries in ((:p => 1.0, p => 2.0), (p => 2.0, :p => 1.0))
                for container in (Pair[entries...], Any[entries...], Dict(entries))
                    @test_throws ArgumentError with_keyword(container)
                end
            end
            for entries in ((:p => 1.0, p => 1.0), (p => 1.0, :p => 1.0))
                for container in (Pair[entries...], Any[entries...], Dict(entries))
                    @test isequal(read_map(with_keyword(container)), Dict(p => SConst(1.0)))
                end
            end
            @testset "Repeated original keys" begin
                for entries in (
                        [p => 1, p => 2], Any[p => 1, p => 2], Any[:p => 1, :p => 2],
                        Pair[:p => 1, p => 2, :p => 2], Any[p => 1, :p => 2, p => 2],
                    )
                    @test isequal(read_map(with_keyword(entries)), Dict(p => SConst(2)))
                end
                @test_throws ArgumentError with_keyword(Pair[p => 1, :p => 1, p => 2])
            end

            @testset "Vector{Any} entries follow Dict" begin
                three_tuple_value = VERSION < v"1.11" ? 2 : nothing
                for (probe, value) in (
                        (Any[(p, 2)], 2), (Any[Any[p, 2]], 2),
                        (Any[(key = p, value = 2)], 2), (Any[(p, 2, 3)], three_tuple_value),
                    )
                    if value === nothing
                        @test_throws ArgumentError Dict(probe)
                        @test_throws ArgumentError with_keyword(probe)
                    else
                        @test isequal(Dict(probe), Dict(p => value))
                        @test isequal(read_map(with_keyword(probe)), Dict(p => SConst(value)))
                    end
                end
                @test isequal(read_map(with_keyword(Any[(:p, 2)])), Dict(p => SConst(2)))
            end
        end
    end
end

@testset "Independent variables are ineligible keyword names" begin
    @variables x(t) y(t)
    leaf = System([D(x) ~ x], t; name = :leaf, observed = [y ~ x + t])
    for keyword in (:initial_conditions, :guesses, :bindings)
        @testset "$keyword" begin
            @test_throws ArgumentError System([D(x) ~ x], t; name = :root, keyword => [:t => 2.0])
            @test_throws ArgumentError System(Equation[], t; name = :root, systems = [leaf], keyword => [:leaf₊t => 2.0])
            @test_throws ArgumentError System(Equation[], t; name = :root, systems = [leaf], keyword => [Symbol("leaf.t") => 2.0])
        end
    end
end
