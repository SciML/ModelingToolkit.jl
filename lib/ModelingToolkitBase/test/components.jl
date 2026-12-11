using Test
import SciMLLogging
using ModelingToolkitBase, OrdinaryDiffEq
using OrdinaryDiffEqRosenbrock, OrdinaryDiffEqBDF
using ModelingToolkitBase: get_component_type, complete
using ModelingToolkitBase: t_nounits as t, D_nounits as D, value
using ModelingToolkitStandardLibrary.Electrical
using ModelingToolkitStandardLibrary.Blocks
using LinearAlgebra
using ModelingToolkitStandardLibrary.Thermal
using SymbolicUtils: getmetadata
using BipartiteGraphs
import SymbolicUtils as SU
include("common/rc_model.jl")

module ComponentConstructorFixtures

    using ModelingToolkitBase: AbstractSystem, System, @component, @variables, t_nounits as t

    mutable struct CustomSystem <: AbstractSystem end

    @component function MetadataComponent(; name)
        @variables x(t)
        return System([x ~ 1], t, [x], []; name)
    end

    const res = MetadataComponent(; name = :instance)
    @component read_module_result(; name) = res

    function component end
    function connector end

end

@component ComponentConstructorFixtures.component(system; name) = system
@connector ComponentConstructorFixtures.connector(system; name) = system

@testset "Component constructor results" begin
    @component custom_component(system; name) = system
    tagged = ComponentConstructorFixtures.res
    @test get_component_type(tagged) == GlobalRef(ComponentConstructorFixtures, :MetadataComponent)

    original = ComponentConstructorFixtures.CustomSystem()
    @test custom_component(original; name = :custom) === original

    @testset "Qualified constructors" begin
        @test ComponentConstructorFixtures.component(original; name = :custom) === original
        @test ComponentConstructorFixtures.connector(original; name = :custom) === original
        @test ComponentConstructorFixtures.component(tagged; name = :tagged) === tagged
        @test ComponentConstructorFixtures.connector(tagged; name = :tagged) === tagged
    end

    @testset "Module-level result" begin
        @test ComponentConstructorFixtures.read_module_result(; name = :scope) === tagged
    end
end

missing_guess_value = if @isdefined(ModelingToolkit)
    MissingGuessValue.Error()
else
    MissingGuessValue.Constant(1.0)
end

@testset "Basics" begin
    @unpack resistor, capacitor, source = rc_model
    function check_contract(sys)
        state = ModelingToolkitBase.get_tearing_state(sys)
        graph = state.structure.graph
        fullvars = state.fullvars
        sys = tearing_substitution(sys)

        eqs = equations(sys)
        for (i, eq) in enumerate(eqs)
            actual = union(SU.search_variables(eq.lhs), SU.search_variables(eq.rhs))
            actual = filter(!ModelingToolkitBase.isparameter, collect(actual))
            current = Set(fullvars[𝑠neighbors(graph, i)])
            @test isempty(setdiff(actual, current))
        end
    end

    function check_rc_sol(sol)
        rpi = sol[rc_model.resistor.p.i]
        rpifun = sol.prob.f.observed(rc_model.resistor.p.i)
        @test rpifun.(sol.u, (sol.prob.p,), sol.t) == rpi
        @test any(!isequal(rpi[1]), rpi) # test that we don't have a constant system
        if @isdefined(ModelingToolkit)
            @test sol[rc_model.resistor.p.i] == sol[resistor.p.i] == sol[capacitor.p.i]
            @test sol[rc_model.resistor.n.i] == sol[resistor.n.i] == -sol[capacitor.p.i]
            @test sol[rc_model.capacitor.n.i] == sol[capacitor.n.i] == -sol[capacitor.p.i]
            @test iszero(sol[rc_model.ground.g.i])
            @test iszero(sol[rc_model.ground.g.v])
            @test sol[rc_model.resistor.v] == sol[resistor.v] ==
                sol[source.p.v] - sol[capacitor.p.v]
        else
            @test sol[rc_model.resistor.p.i] ≈ sol[resistor.p.i] atol = 1.0e-6
            @test sol[rc_model.resistor.p.i] ≈ sol[capacitor.p.i] atol = 1.0e-6
            @test sol[rc_model.resistor.n.i] ≈ sol[resistor.n.i] atol = 1.0e-6
            @test sol[rc_model.resistor.n.i] ≈ -sol[capacitor.p.i] atol = 1.0e-6
            @test sol[rc_model.capacitor.n.i] ≈ sol[capacitor.n.i] atol = 1.0e-6
            @test sol[rc_model.capacitor.n.i] ≈ -sol[capacitor.p.i] atol = 1.0e-6
            @test sol[rc_model.ground.g.i] ≈ zeros(length(sol.t)) atol = 1.0e-6
            @test sol[rc_model.ground.g.v] ≈ zeros(length(sol.t)) atol = 1.0e-6
            @test sol[rc_model.resistor.v] == sol[resistor.v]
            @test sol[rc_model.resistor.v] ≈ sol[source.p.v] - sol[capacitor.p.v]
        end
    end

    @named pin = Pin()
    @test get_component_type(pin).name == :Pin
    @test get_component_type(rc_model.resistor).name == :Resistor

    @mtkcompile rc_model_compile = RCModel()
    @test get_component_type(rc_model).name == :RCModel
    @test get_component_type(rc_model_compile).name == :RCModel

    completed_rc_model = complete(rc_model)
    @test isequal(completed_rc_model.resistor.n.i, resistor.n.i)
    @test ModelingToolkitBase.n_expanded_connection_equations(capacitor) == 2
    if @isdefined(ModelingToolkit)
        reassemble_alg = StructuralTransformations.DefaultReassembleAlgorithm(; inline_linear_sccs = false)
        kws = (; reassemble_alg)
        @test length(equations(mtkcompile(rc_model; allow_parameter = false, reassemble_alg))) == 2
    else
        kws = (;)
    end
    sys = mtkcompile(rc_model; kws...)
    @test_throws ModelingToolkitBase.RepeatedStructuralSimplificationError mtkcompile(sys)
    if @isdefined(ModelingToolkit)
        @test length(equations(sys)) == 1
        check_contract(sys)
    end
    @test !isempty(ModelingToolkitBase.bindings(sys))
    u0 = [capacitor.v => 0.0]
    prob = ODEProblem(sys, u0, (0, 10.0); missing_guess_value)
    sol = solve(prob, Rodas4(); abstol = 1.0e-8, reltol = 1.0e-8)
    check_rc_sol(sol)
end

@testset "Outer/inner connections" begin
    sys = mtkcompile(rc_model)

    prob = ODEProblem(sys, [sys.capacitor.v => 0.0], (0.0, 10.0); missing_guess_value)
    sol = solve(prob, Rodas4())
    @test SciMLBase.successful_retcode(sol)
    function rc_component(; name, R = 1, C = 1)
        local sys
        @parameters R = R C = C
        @named p = Pin()
        @named n = Pin()
        @named resistor = Resistor(R = R) # test parent scope default of @named
        @named capacitor = Capacitor(C = C)
        eqs = [
            connect(p, resistor.p);
            connect(resistor.n, capacitor.p);
            connect(capacitor.n, n)
        ]
        @named sys = System(eqs, t, [], [R, C])
        compose(sys, [p, n, resistor, capacitor]; name = name)
    end

    @named ground = Ground()
    @named shape = Constant(k = 1)
    @named source = Voltage()
    @named rc_comp = rc_component()
    eqs = [
        connect(shape.output, source.V)
        connect(source.p, rc_comp.p)
        connect(source.n, rc_comp.n)
        connect(source.n, ground.g)
    ]
    @named sys′ = System(eqs, t)
    @named sys_inner_outer = compose(sys′, [ground, shape, source, rc_comp])
    @test_nowarn show(IOBuffer(), MIME"text/plain"(), sys_inner_outer)
    expand_connections(sys_inner_outer)
    sys_inner_outer = mtkcompile(sys_inner_outer)
    @test !isempty(ModelingToolkitBase.bindings(sys_inner_outer))
    u0 = [rc_comp.capacitor.v => 0.0]
    prob = ODEProblem(sys_inner_outer, u0, (0, 10.0); sparse = true, missing_guess_value)
    sol_inner_outer = solve(prob, Rodas4(); saveat = sol.t)
    @test SciMLBase.successful_retcode(sol_inner_outer)
    if @isdefined(ModelingToolkit)
        @test sol[sys.capacitor.v] ≈ sol_inner_outer[rc_comp.capacitor.v] atol = 1.0e-6

        prob = ODEProblem(sys, [sys.capacitor.v => 0.0], (0, 10.0))
        sol = solve(prob, Tsit5())

        @test sol[sys.resistor.p.i] == sol[sys.capacitor.p.i]
        @test sol[sys.resistor.n.i] == -sol[sys.capacitor.p.i]
        @test sol[sys.capacitor.n.i] == -sol[sys.capacitor.p.i]
        @test iszero(sol[sys.ground.g.i])
        @test iszero(sol[sys.ground.g.v])
        @test sol[sys.resistor.v] == sol[sys.source.p.v] - sol[sys.capacitor.p.v]
    end
end
#using Plots
#plot(sol)

include("common/serial_inductor.jl")
if @isdefined(ModelingToolkit)
    @testset "Serial inductor" begin
        reassemble_alg = StructuralTransformations.DefaultReassembleAlgorithm(; inline_linear_sccs = false)
        sys = mtkcompile(ll_model; reassemble_alg)
        @test length(equations(sys)) == 2
        u0 = unknowns(sys) .=> 0
        @test_nowarn ODEProblem(
            sys, [], (0, 10.0), guesses = u0,
            verbose = MTKVerbosity(initialization = SciMLLogging.Silent)
        )
        prob = DAEProblem(sys, D.(unknowns(sys)) .=> 0, (0, 0.5), guesses = u0)
        sol = solve(prob, DFBDF())
        @test sol.retcode == SciMLBase.ReturnCode.Success

        sys2 = mtkcompile(ll2_model; reassemble_alg)
        @test length(equations(sys2)) == 3
        u0 = [sys2.inductor2.i => 0]
        prob = ODEProblem(sys2, u0, (0, 10.0))
        sol = solve(prob, FBDF())
        @test SciMLBase.successful_retcode(sol)
    end
end

@testset "Compose/extend" begin
    @variables x1(t) x2(t) x3(t) x4(t)
    @named sys1_inner = System([D(x1) ~ x1], t)
    @named sys1_partial = compose(System([D(x2) ~ x2], t; name = :foo), sys1_inner)
    @named sys1 = extend(System([D(x3) ~ x3], t; name = :foo), sys1_partial)
    @named sys2 = compose(System([D(x4) ~ x4], t; name = :foo), sys1)
    @test_nowarn sys2.sys1.sys1_inner.x1 # test the correct nesting

    # compose tests
    function record_fun(; name)
        pars = @parameters a = 10 b = 100
        System(Equation[], t, [], pars; name)
    end

    function first_model(; name)
        @named foo = record_fun()

        defs = Dict()
        defs[foo.a] = 3
        defs[foo.b] = 300
        pars = @parameters x = 2 y = 20
        compose(System(Equation[], t, [], pars; name, initial_conditions = defs), foo)
    end
    @named goo = first_model()
    @unpack foo = goo
    @test value(ModelingToolkitBase.initial_conditions(goo)[foo.a]) == 3
    @test value(ModelingToolkitBase.initial_conditions(goo)[foo.b]) == 300
end

function Load(; name)
    R = 1
    @named p = Pin()
    @named n = Pin()
    @named resistor = Resistor(R = R)
    eqs = [
        connect(p, resistor.p);
        connect(resistor.n, n)
    ]
    @named sys = System(eqs, t)
    return compose(sys, [p, n, resistor]; name = name)
end

function Circuit(; name)
    R = 1
    @named ground = Ground()
    @named load = Load()
    @named resistor = Resistor(R = R)
    eqs = [
        connect(load.p, ground.g);
        connect(resistor.p, ground.g)
    ]
    @named sys = System(eqs, t)
    return compose(sys, [ground, resistor, load]; name = name)
end

@named foo = Circuit()
@test mtkcompile(foo) isa ModelingToolkitBase.AbstractSystem

# BLT tests
if @isdefined(ModelingToolkit)
    @testset "BLT ordering" begin
        function parallel_rc_model(i; name, shape, source, ground, R, C)
            resistor = Resistor(name = Symbol(:resistor, i), R = R, T_dep = true)
            capacitor = Capacitor(name = Symbol(:capacitor, i), C = C)
            heat_capacitor = HeatCapacitor(name = Symbol(:heat_capacitor, i))

            rc_eqs = [
                connect(shape.output, source.V)
                connect(source.p, resistor.p)
                connect(resistor.n, capacitor.p)
                connect(capacitor.n, source.n, ground.g)
                connect(resistor.heat_port, heat_capacitor.port)
            ]

            compose(
                System(rc_eqs, t, name = Symbol(name, i)),
                [resistor, capacitor, source, ground, shape, heat_capacitor]
            )
        end
        V = 2.0
        @named shape = Constant(k = V)
        @named source = Voltage()
        @named ground = Ground()
        N = 50
        Rs = 10 .^ range(0, stop = -4, length = N)
        Cs = 10 .^ range(-3, stop = 0, length = N)
        rc_systems = map(1:N) do i
            parallel_rc_model(i; name = :rc, source, ground, shape, R = Rs[i], C = Cs[i])
        end
        @variables E(t) = 0.0
        eqs = [
            D(E) ~ sum(
                ((i, sys),) -> getproperty(sys, Symbol(:resistor, i)).heat_port.Q_flow,
                enumerate(rc_systems)
            ),
        ]
        @named _big_rc = System(eqs, t, [E], [])
        @named big_rc = compose(_big_rc, rc_systems)
        ts = TearingState(expand_connections(big_rc))
        # this is block upper triangular, so `istriu` needs a little leeway
        @test istriu(but_ordered_incidence(ts)[1], -2)
    end
end

# Test using constants inside subsystems
@testset "Constants inside subsystems" begin
    function FixedResistor(; name, R = 1.0)
        @named oneport = OnePort()
        @unpack v, i = oneport
        @constants R = R
        eqs = [
            v ~ i * R,
        ]
        extend(System(eqs, t, [], [R]; name = name), oneport)
    end
    capacitor = Capacitor(; name = :c1, C = 1.0)
    resistor = FixedResistor(; name = :r1)
    ground = Ground(; name = :ground)
    rc_eqs = [
        connect(capacitor.n, resistor.p)
        connect(resistor.n, capacitor.p)
        connect(capacitor.n, ground.g)
    ]

    @named _rc_model = System(rc_eqs, t)
    @named rc_model = compose(
        _rc_model,
        [resistor, capacitor, ground]
    )
    sys = mtkcompile(rc_model)
    prob = ODEProblem(sys, [sys.c1.v => 0.0], (0, 10.0); missing_guess_value)
    sol = solve(prob, @isdefined(ModelingToolkit) ? Tsit5() : Rodas5P())
end

@testset "docstrings (#1155)" begin
    """
    Hey there, Pin1!
    """
    @connector function Pin1(; name)
        @independent_variables t
        sts = @variables v(t) = 1.0 i(t) = 1.0
        System(Equation[], t, sts, []; name = name)
    end
    @test string(Base.doc(Pin1)) == "Hey there, Pin1!\n"

    """
    Hey there, Pin2!
    """
    @component function Pin2(; name)
        @independent_variables t
        sts = @variables v(t) = 1.0 i(t) = 1.0
        System(Equation[], t, sts, []; name = name)
    end
    @test string(Base.doc(Pin2)) == "Hey there, Pin2!\n"
end

@testset "Issue#3016 Hierarchical indexing" begin
    @component function Inner(; name, p = nothing)
        pars = @parameters begin
            p = p
        end

        systems = @named begin
        end

        vars = @variables begin
        end

        equations = Equation[]

        return System(equations, t, vars, pars; name, systems)
    end

    @component function Outer(; name)
        pars = @parameters begin
        end

        systems = @named begin
            inner = Inner()
        end

        vars = @variables begin
            x(t)
        end

        equations = Equation[
            x ~ inner.p,
        ]

        return System(equations, t, vars, pars; name, systems)
    end

    @named outer = Outer()
    simp = mtkcompile(outer)

    @test sort(propertynames(outer)) == [:inner, :t, :x]
    @test propertynames(simp) == propertynames(outer)
    @test sort(propertynames(outer.inner)) == [:p, :t]
    @test propertynames(simp.inner) == propertynames(outer.inner)

    for sym in (:t, :x)
        @test_nowarn getproperty(simp, sym)
        @test_nowarn getproperty(outer, sym)
    end
    @test_nowarn simp.inner.p
    @test_nowarn outer.inner.p
    @test_throws ArgumentError simp.inner₊p
    @test_throws ArgumentError outer.inner₊p
end

@testset "`getproperty` on `mtkcompile(complete(sys))`" begin
    @component function Foo(; name)
        pars = @parameters begin
        end

        systems = @named begin
        end

        vars = @variables begin
            x(t)
        end

        equations = Equation[]

        return System(equations, t, vars, pars; name, systems)
    end

    @component function Bar(; name)
        pars = @parameters begin
        end

        systems = @named begin
            foo = Foo()
        end

        vars = @variables begin
        end

        equations = Equation[
            D(foo.x) ~ foo.x,
        ]

        return System(equations, t, vars, pars; name, systems)
    end
    @named bar = Bar()
    cbar = complete(bar)
    ss = mtkcompile(cbar)
    @test isequal(cbar.foo.x, ss.foo.x)
end

@testset "Issue#3275: Metadata retained on `complete`" begin
    @variables x(t) y(t)
    @named inner = System(D(x) ~ x, t)
    @named outer = System(D(y) ~ y, t; systems = [inner], metadata = [Int => "test"])
    @test getmetadata(outer, Int, nothing) == "test"
    sys = complete(outer)
    @test getmetadata(sys, Int, nothing) == "test"
end

@testset "Causal connections generate causal equations" begin
    function input_output_components()
        @named input = RealInput()
        @named comp1 = System(Equation[], t; systems = [input])
        @named output = RealOutput()
        @named comp2 = System(Equation[], t; systems = [output])
        return comp1, comp2
    end

    # `Equality` csets between whole ports are interpreted as causal connections,
    # and causal variable csets keep their causal ordering: both emit
    # `destination ~ source` (`input.u ~ output.u`), as opposed to
    # `output.u ~ input.u`, regardless of the `connect` argument order.
    for (port_connection, var_connection) in [
            (
                (comp1, comp2) -> connect(comp2.output, comp1.input),
                (comp1, comp2) -> connect(comp2.output.u, comp1.input.u),
            ),
            (
                (comp1, comp2) -> connect(comp1.input, comp2.output),
                (comp1, comp2) -> connect(comp1.input.u, comp2.output.u),
            ),
        ]
        for connection in (port_connection, var_connection)
            comp1, comp2 = input_output_components()
            @named sys = System([connection(comp1, comp2)], t; systems = [comp1, comp2])
            eq = only(equations(expand_connections(sys)))
            @test isequal(eq, comp1.input.u ~ comp2.output.u)
        end
    end

    # every destination in the connection set gets a `destination ~ source` equation
    comp1, comp2 = input_output_components()
    @named input2 = RealInput()
    @named comp3 = System(Equation[], t; systems = [input2])
    for connection in [
            connect(comp2.output, comp1.input, comp3.input2),
            connect(comp2.output.u, comp1.input.u, comp3.input2.u),
        ]
        @named sys = System([connection], t; systems = [comp1, comp2, comp3])
        eqs = equations(expand_connections(sys))
        @test length(eqs) == 2 &&
            isequal(eqs[1], comp1.input.u ~ comp2.output.u) &&
            isequal(eqs[2], comp3.input2.u ~ comp2.output.u)
    end
end

@testset "Causal `Equality` cset with an outer connector, in any argument order" begin
    # the inner output is the only source; every other member is equated to it
    orders = [
        (:outer, :src, :dst), (:outer, :dst, :src), (:src, :outer, :dst),
        (:src, :dst, :outer), (:dst, :outer, :src), (:dst, :src, :outer),
    ]
    @testset "$order" for order in orders
        @named src = System(Equation[], t; systems = [RealOutput(; name = :output)])
        @named dst = System(Equation[], t; systems = [RealInput(; name = :input)])
        @named output = RealOutput()
        connectors = Dict(:outer => output, :src => src.output, :dst => dst.input)
        @named sys = System(
            [connect((connectors[k] for k in order)...)], t; systems = [src, dst, output]
        )
        eqs = equations(expand_connections(sys))
        @test length(eqs) == 2
        @test all(eq -> isequal(eq.rhs, src.output.u), eqs)
    end
end

@testset "Source information propagation through `expand_connections`" begin
    @named rc_model = RCModel()
    sys, source_info = expand_connections(rc_model, Val(true))
    @test source_info.eqs_source == [
        [:rc_model, :resistor],
        [:rc_model, :resistor],
        [:rc_model, :resistor],
        [:rc_model, :resistor],
        [:rc_model, :capacitor],
        [:rc_model, :capacitor],
        [:rc_model, :capacitor],
        [:rc_model, :capacitor],
        [:rc_model, :shape],
        [:rc_model, :source],
        [:rc_model, :source],
        [:rc_model, :source],
        [:rc_model, :source],
        [:rc_model, :ground],
        Symbol[],
        Symbol[],
        Symbol[],
        Symbol[],
        Symbol[],
        Symbol[],
        Symbol[],
        Symbol[],
    ]
    is_connect_truth = falses(22)
    is_connect_truth[(end - 7):end] .= true
    @test source_info.is_connection_equation == is_connect_truth
    # `RCModel` has no initialization equations
    @test isempty(source_info.init_eqs_source)
end

@testset "Initialization equation source information through `expand_connections`" begin
    @variables x(t) y(t)
    @named leaf = System([D(x) ~ -x], t, [x], []; initialization_eqs = [x ~ 1.0])
    @named mid = System(
        [D(y) ~ -y], t, [y], []; systems = [leaf],
        initialization_eqs = [y ~ 2.0, D(y) ~ -2.0]
    )
    @named other = System([D(x) ~ x], t, [x], []; initialization_eqs = [x ~ 3.0])
    @named root = System(
        Equation[], t; systems = [mid, other], initialization_eqs = [mid.y ~ other.x - 1]
    )
    sys, source_info = expand_connections(root, Val(true))
    @test source_info.init_eqs_source == [
        [:root],
        [:root, :mid],
        [:root, :mid],
        [:root, :mid, :leaf],
        [:root, :other],
    ]
    @test length(initialization_equations(sys)) == length(source_info.init_eqs_source)
    @test isequal(initialization_equations(sys), initialization_equations(root))
    @test isequal(initialization_equations(sys)[4], mid.leaf.x ~ 1.0)
    # The two-argument constructor does not track initialization equation sources
    @test isempty(ModelingToolkitBase.EquationSourceInformation(Vector{Symbol}[], falses(0)).init_eqs_source)
end

@testset "Issue #4195: Indexed IO variables" begin
    function ImBrokenPleaseFixMe(; name)
        systems = @named begin
            k = Blocks.Constant(k = 1)
            R = Blocks.StateSpace(; A = [-1;;], B = [1;;], C = [1;2;;], D = [0;0;;])
            P1 = Blocks.FirstOrder(T = 1)
            P2 = Blocks.FirstOrder(T = 1)
        end

        eqs = [
            connect(k.output, R.input)
            connect(R.output.u[1], P1.input.u)
            connect(R.output.u[2], P2.input.u)
        ]

        System(eqs, t, [], []; systems, name)
    end

    @named sys = ImBrokenPleaseFixMe()
    sys = expand_connections(sys)
    ss = toggle_namespacing(sys, false)
    @test (ss.P1.input.u ~ ss.R.output.u[1]) in equations(sys)
    @test (ss.P2.input.u ~ ss.R.output.u[2]) in equations(sys)
end

if !@isdefined(ModelingToolkit)
    @connector function Input(; name)
        @variables u(t) [input = true]
        return System(Equation[], t, [u], []; name)
    end
    @connector function Output(; name)
        @variables u(t) [output = true]
        return System(Equation[], t, [u], []; name)
    end

    @component function Bad(; name)
        @named begin
            in = Input()
            out = Input()
        end
        return System([connect(in.u, out.u)], t, [], []; name, systems = [in, out])
    end
    @component function MWE(; name)
        @named begin
            bad = Bad()
            src = Output()
            dst = Input()
        end
        return System([connect(src.u, bad.in.u), connect(bad.out.u, dst.u)], t; name, systems = [bad, src, dst])
    end
    @testset "Bad causal connection set throws appropriate error" begin
        @named sys = MWE()
        @test_throws ModelingToolkitBase.CausalConnectionSetNoSourceError expand_connections(sys)
    end
end
