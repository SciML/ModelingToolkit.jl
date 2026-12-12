using ModelingToolkitBase
using ModelingToolkitBase: t_nounits as t, D_nounits as D, SymbolicContinuousCallback, SymbolicDiscreteCallback
using OrdinaryDiffEqTsit5: Tsit5
using Symbolics: SConst, unwrap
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

@testset "`Vector{Any}` and canonical maps in initial_conditions, guesses, and bindings" begin
    @variables x(t)
    @parameters p d
    eqs = [D(x) ~ p - d * x]
    for kw in (:initial_conditions, :guesses, :bindings)
        getter = getproperty(ModelingToolkitBase, kw)
        @test isempty(getter(System(eqs, t; name = :a, kw => Any[])))
        sys = System(eqs, t; name = :a, kw => Any[d => 2.0])
        @test isequal(getter(sys)[d], SConst(2.0))
        sys = System(eqs, t; name = :a, kw => Any[:d => 2.0])
        @test isequal(getter(sys)[d], SConst(2.0))
    end
end

@testset "`defsdict` without a system context" begin
    @variables x(t)
    @parameters p
    res = ModelingToolkitBase.defsdict(Dict{Any, Any}(x => 1.0, p => 2))
    @test res isa ModelingToolkitBase.SymmapT
    @test isequal(res[unwrap(x)], SConst(1.0))
    @test isequal(res[unwrap(p)], SConst(2))
    @test isempty(ModelingToolkitBase.defsdict(Any[]))
    @test_throws ArgumentError ModelingToolkitBase.defsdict(Dict{Any, Any}(:x => 1.0))
end

@testset "A canonical initial conditions map is stored without copying" begin
    @variables x(t)
    @parameters p d
    eqs = [D(x) ~ p - d * x]
    ics = ModelingToolkitBase.SymmapT()
    ics[x] = SConst(1.0)
    sys = System(eqs, t; initial_conditions = ics, name = :a)
    ics[p] = SConst(3.0)
    @test isequal(ModelingToolkitBase.get_initial_conditions(sys)[p], SConst(3.0))
end

@testset "Symbol keys for observed variables" begin
    @variables x(t) y(t)
    @parameters p
    eqs = [D(x) ~ -p * x]
    sys1 = System(eqs, t; observed = [y ~ x], initial_conditions = [y => 3.0], name = :a)
    sys2 = System(eqs, t; observed = [y ~ x], initial_conditions = [:y => 3.0], name = :a)
    @test isequal(initial_conditions(sys2)[y], SConst(3.0))
    @test isequal(initial_conditions(sys1), initial_conditions(sys2))
end

@testset "Symbol keys for subsystem variables" begin
    @variables x(t)
    @parameters k
    @named inner = System([D(x) ~ -k * x], t)
    @named sub = System([D(x) ~ -k * x], t; systems = [inner])
    @parameters p
    for kw in (:initial_conditions, :guesses, :bindings)
        getter = getproperty(ModelingToolkitBase, kw)
        for (var, name) in ((sub.k, Symbol("sub₊k")), (sub.inner.k, Symbol("sub₊inner₊k")))
            explicit = System(Equation[], t, [], [p]; systems = [sub], name = :a, kw => [var => 2p])
            symbolic = System(Equation[], t, [], [p]; systems = [sub], name = :a, kw => [name => 2p])
            @test isequal(getter(symbolic), getter(explicit))
            @test haskey(getter(symbolic), unwrap(var))
        end
        # Names match exactly: `:k` names neither `sub.k` nor `sub.inner.k`.
        @test_throws ["`:k`", "does not name a variable"] System(
            Equation[], t, [], [p]; systems = [sub], name = :a, kw => [:k => 2p]
        )
        @test_throws ArgumentError System(
            Equation[], t, [], [p]; systems = [sub], name = :a, kw => [Symbol("sub₊nope") => 2p]
        )
        @test_throws ["`:nope`", "does not name a variable"] System(
            Equation[], t, [], [p]; systems = [sub], name = :a, kw => [:nope => 2p]
        )
    end

    @variables x(t)
    sys = System([D(x) ~ -x], t; systems = [sub], initial_conditions = [:x => 1.0, Symbol("sub₊x") => 2.0], name = :a)
    @test isequal(initial_conditions(sys)[x], SConst(1.0))
    @test isequal(initial_conditions(sys)[unwrap(sub.x)], SConst(2.0))
end
