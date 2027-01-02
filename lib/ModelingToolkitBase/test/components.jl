using Test
using Accessors: @set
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
@testset "Nested connector equation order" begin
    @connector function OrderedOuterPort(; name)
        @named a = Pin()
        @named b = Pin()
        vars = @variables w(t) j(t) [connect = Flow]
        System(Equation[], t, vars, []; name, systems = [a, b])
    end
    @component function OrderedPortBox(; name)
        @named o = OrderedOuterPort()
        @named q = Pin()
        @named r1 = Resistor()
        @named r2 = Resistor()
        System(
            [connect(o.a, r1.p), connect(o.b, r2.p), connect(r1.n, r2.n, q), o.w ~ o.j],
            t; name, systems = [o, q, r1, r2]
        )
    end
    @named o2 = OrderedOuterPort()
    @named pin = Pin()
    @named box = OrderedPortBox()
    @named model = System(
        [
            connect(o2.a, box.o.a), connect(o2.b, box.o.b), connect(pin, box.q),
            o2.a.v ~ 1, o2.b.v ~ 2, o2.w ~ box.o.w,
        ],
        t; systems = [o2, pin, box]
    )
    eqs = equations(expand_connections(model))
    boundary_zeros = [0 ~ o2.j, 0 ~ o2.a.i, 0 ~ o2.b.i, 0 ~ pin.i]
    @test isequal(filter(eq -> any(isequal(eq), boundary_zeros), eqs), boundary_zeros)

    # Non-connector descendants also contribute their declared flow variables.
    @variables f(t) [connect = Flow]
    @named child = System(Equation[], t, [f], [])
    @connector function OrdinaryChildPort(; name, child)
        System(Equation[], t; name, systems = [child])
    end
    @named outer = OrdinaryChildPort(; child)
    @named with_child = System(Equation[], t; systems = [outer])
    @test any(isequal(0 ~ outer.child.f), equations(expand_connections(with_child)))
end

@testset "Flow variables at connector boundaries" begin
    @named port_1 = Pin()
    @named port_10 = Pin()
    @named boundary = System(
        [port_1.v ~ 2 * port_1.i, port_10.v ~ 0], t; systems = [port_1, port_10]
    )
    boundary = complete(boundary; flatten = false)
    prepared, _, _ = ModelingToolkitBase._open_boundary_connectors(
        boundary, ModelingToolkitBase.unwrap_vars([boundary.port_1.i]), []
    )
    eqs = equations(expand_connections(prepared))
    @test !any(eq -> isequal(eq, 0 ~ boundary.port_1.i), eqs)
    @test any(eq -> isequal(eq, 0 ~ boundary.port_10.i), eqs)
    automatic = mtkcompile(
        boundary; inputs = [boundary.port_1.i], outputs = [boundary.port_1.v]
    )
    expected = mtkcompile(
        prepared; inputs = [boundary.port_1.i], outputs = [boundary.port_1.v]
    )
    @test isequal(equations(automatic), equations(expected))
    @test isequal(observed(automatic), observed(expected))
    @test isequal(parameters(automatic), parameters(expected))

    # A potential input and a flow output reverse the boundary causality.
    flow_output = mtkcompile(
        boundary; inputs = [boundary.port_1.v], outputs = [boundary.port_1.i]
    )
    port_values = Dict(
        value(boundary.port_1.v) => 6.0, value(boundary.port_1.i) => 3.0,
        value(boundary.port_10.v) => 0.0, value(boundary.port_10.i) => 0.0
    )
    @test all([equations(flow_output); observed(flow_output)]) do eq
        residual = SU.substitute(eq.rhs - eq.lhs, port_values; fold = Val(true))
        iszero(SU.unwrap_const(residual)) === true
    end
    # A potential output alone must preserve the connector's zero-flow equation.
    potential_boundary, _, _ = ModelingToolkitBase._open_boundary_connectors(
        boundary, [], ModelingToolkitBase.unwrap_vars([boundary.port_1.v])
    )
    @test potential_boundary === boundary
    @test mtkcompile(boundary; outputs = [boundary.port_1.v]) isa System

    # Omitting a connector's zero-flow equation must preserve its child's zero-flow equation.
    @connector function OuterBoundaryPort(; name)
        @named pin = Pin()
        vars = @variables p(t) f(t) [connect = Flow]
        System(Equation[], t, vars, []; name, systems = [pin])
    end
    @named o = OuterBoundaryPort()
    @named outer_boundary = System(
        [o.p ~ o.f, o.pin.v ~ 0], t; systems = [o]
    )
    outer_prepared, _, _ = ModelingToolkitBase._open_boundary_connectors(
        outer_boundary, ModelingToolkitBase.unwrap_vars([o.f]), []
    )
    @test any(
        eq -> isequal(eq, 0 ~ o.pin.i),
        equations(expand_connections(outer_prepared))
    )

    @connector function NestedBoundaryPort(; name)
        @named pin = Pin()
        @named pin2 = Pin()
        System(Equation[], t; name, systems = [pin, pin2])
    end
    @named nested = NestedBoundaryPort()
    @named nested_boundary = System(
        [nested.pin.v ~ 2 * nested.pin.i, nested.pin2.v ~ 0], t; systems = [nested]
    )
    nested_prepared, _, _ = ModelingToolkitBase._open_boundary_connectors(
        nested_boundary, ModelingToolkitBase.unwrap_vars([nested.pin.i]), []
    )
    nested_eqs = equations(expand_connections(nested_prepared))
    @test any(eq -> isequal(eq, 0 ~ nested.pin2.i), nested_eqs)
    @test !any(eq -> isequal(eq, 0 ~ nested.pin.i), nested_eqs)
    nested_automatic = mtkcompile(
        nested_boundary; inputs = [nested.pin.i], outputs = [nested.pin.v]
    )
    nested_expected = mtkcompile(
        nested_prepared; inputs = [nested.pin.i], outputs = [nested.pin.v]
    )
    @test isequal(equations(nested_automatic), equations(nested_expected))
    @test isequal(observed(nested_automatic), observed(nested_expected))
    disturbance = mtkcompile(
        nested_boundary; disturbance_inputs = [nested.pin.i], outputs = [nested.pin.v]
    )
    disturbance_expected = mtkcompile(
        nested_prepared; disturbance_inputs = [nested.pin.i], outputs = [nested.pin.v]
    )
    @test isequal(equations(disturbance), equations(disturbance_expected))
    @test isequal(observed(disturbance), observed(disturbance_expected))
    @test isequal(parameters(disturbance), parameters(disturbance_expected))

    struct BoundaryMetadata end
    @named homotopy_boundary = System(
        [port_1.v ~ ModelingToolkitBase.homotopy(2 * port_1.i, 3 * port_1.i)],
        t; systems = [port_1], metadata = [BoundaryMetadata => :before]
    )
    completed_boundary = SU.setmetadata(complete(homotopy_boundary), BoundaryMetadata, :after)
    flattened = mtkcompile(
        completed_boundary; inputs = [port_1.i], outputs = [port_1.v], homotopy = false
    )
    unflattened = mtkcompile(
        homotopy_boundary; inputs = [port_1.i], outputs = [port_1.v], homotopy = false
    )
    @test getmetadata(flattened, BoundaryMetadata, nothing) === :after
    @test getmetadata(homotopy_boundary, BoundaryMetadata, nothing) === :before
    @test !ModelingToolkitBase.has_homotopy_in_equations(equations(flattened))
    @test !ModelingToolkitBase.has_homotopy_in_equations(observed(flattened))
    @test isequal(equations(flattened), equations(unflattened))
    @test isequal(observed(flattened), observed(unflattened))

    @connector function ArrayBoundaryPort(; name)
        vars = @variables v(t)[1:2] i(t)[1:2] [connect = Flow]
        System(Equation[], t, vars, []; name)
    end
    @named array_port = ArrayBoundaryPort()
    @named array_boundary = System(
        [array_port.v ~ 2 .* array_port.i], t; systems = [array_port]
    )
    @test mtkcompile(
        array_boundary; inputs = [array_port.i], outputs = [array_port.v]
    ) isa System
    @test mtkcompile(
        array_boundary; inputs = collect(array_port.i), outputs = [array_port.v]
    ) isa System
    @test mtkcompile(
        array_boundary; inputs = [array_port.v], outputs = [array_port.i[1]]
    ) isa System
    @named ports[1:2] = Pin()
    @named ports_boundary = System(
        [ports[1].v ~ 2 * ports[1].i, ports[2].v ~ 0], t; systems = ports
    )
    ports_compiled = mtkcompile(
        ports_boundary; inputs = [ports[1].i], outputs = [ports[1].v]
    )
    ports_eqs = [equations(ports_compiled); observed(ports_compiled)]
    for (i, is_zero) in ((1, false), (2, true))
        found = any(ports_eqs) do eq
            isequal(eq, ports[i].i ~ 0) || isequal(eq, 0 ~ ports[i].i)
        end
        @test found == is_zero
    end

    @connector function StreamBoundaryPort(; name)
        vars = @variables p(t) f(t) [connect = Flow] h(t) [connect = Stream]
        System(Equation[], t, vars, []; name)
    end
    @named stream_port = StreamBoundaryPort()
    @named stream_boundary = System(Equation[], t; systems = [stream_port])
    @test_throws "flow input on a stream connector" mtkcompile(
        stream_boundary; inputs = [stream_port.f]
    )
    @test_throws "flow input on a stream connector" mtkcompile(
        stream_boundary; disturbance_inputs = [stream_port.f]
    )
    @test_throws "flow output on a stream connector" mtkcompile(
        stream_boundary; outputs = [stream_port.f]
    )
    # Keep the original structural error and report boundary context separately.
    balance_error = if @isdefined(ModelingToolkit)
        ModelingToolkit.StateSelection.ExtraVariablesSystemException
    else
        ModelingToolkitBase.ExtraVariablesSystemException
    end
    @test_logs (:info, r"The default zero-flow equations of connector `port_1` were omitted because its flow is listed as an output") begin
        @test_throws balance_error mtkcompile(boundary; outputs = [port_1.i])
    end
    @test_logs begin
        @test_throws balance_error mtkcompile(boundary; outputs = [port_1.i], verbose = false)
    end
    @named unbalanced_boundary = System(Equation[], t; systems = [port_1])
    for fully_determined in (true, false, nothing)
        @test_logs (:info, r"The default zero-flow equations of connector `port_1` were omitted because its flow is listed as an output") begin
            @test_throws ModelingToolkitBase.ExtraVariablesSystemException mtkcompile(
                unbalanced_boundary; inputs = [port_1.v], outputs = [port_1.i], fully_determined
            )
        end
    end
    @named c0 = System(
        [port_1.v ~ 2 * port_1.i], t; systems = [port_1]
    )
    if @isdefined(ModelingToolkit)
        @test_logs begin
            @test_throws ModelingToolkit.IONotFoundError mtkcompile(
                c0; outputs = [c0.port_1.i]
            )
        end
    else
        @test_logs begin
            @test isequal(equations(mtkcompile(c0; outputs = [c0.port_1.i])), equations(mtkcompile(c0)))
        end
    end

end

@testset "Boundary connector system preservation" begin
    @named port = Pin()
    @named resistor = Resistor(R = 2.0)
    @named ground = Ground()
    @named circuit = System(
        [port.v ~ 2 * port.i, connect(port, resistor.p), connect(resistor.n, ground.g)],
        t; systems = [port, resistor, ground]
    )
    expanded = expand_connections(circuit)
    hierarchical_completion = complete(expanded; flatten = false)
    prepared, _, _ = ModelingToolkitBase._open_boundary_connectors(
        hierarchical_completion, ModelingToolkitBase.unwrap_vars([port.i]), []
    )
    @test isequal(equations(prepared), equations(hierarchical_completion))
    for sys in (expanded, complete(expanded))
        @testset "Expanded connections" begin
            prepared, _, _ = ModelingToolkitBase._open_boundary_connectors(
                sys, ModelingToolkitBase.unwrap_vars([port.i]), []
            )
            @test isequal(equations(prepared), equations(sys))
            compiled = mtkcompile(
                sys; inputs = [port.i], outputs = [port.v], fully_determined = false
            )
            values = Dict(
                value(k) => v for (k, v) in [
                        port.i => 2.0, port.v => 4.0, resistor.R => 2.0,
                        resistor.i => 2.0, resistor.v => 4.0,
                        resistor.p.i => 2.0, resistor.p.v => 4.0,
                        resistor.n.i => -2.0, resistor.n.v => 0.0,
                        ground.g.i => 2.0, ground.g.v => 0.0,
                    ]
            )
            @test all(observed(compiled)) do eq
                residual = SU.substitute(eq.rhs - eq.lhs, values; fold = Val(true))
                iszero(SU.unwrap_const(residual)) === true
            end
        end
    end

    @named boundary = System([port.v ~ 2 * port.i], t; systems = [port])
    completed = complete(boundary)
    @variables x(t)
    @parameters k
    modified = @set completed.eqs = [port.v ~ 3 * port.i, 0 ~ port.i, D(x) ~ -k * x]
    modified = @set modified.unknowns = [ModelingToolkitBase.get_unknowns(modified); value(x)]
    modified = @set modified.ps = [ModelingToolkitBase.get_ps(modified); value(k)]
    prepared, _, _ = ModelingToolkitBase._open_boundary_connectors(
        modified, ModelingToolkitBase.unwrap_vars([port.i]), []
    )
    @test any(eq -> isequal(eq, port.v ~ 3 * port.i), equations(prepared))
    @test any(isequal(value(x)), unknowns(prepared))
    @test any(isequal(value(k)), parameters(prepared))
    compiled = mtkcompile(modified; inputs = [port.i], outputs = [port.v])
    @test any(eq -> isequal(eq, port.v ~ 3 * port.i), observed(compiled))
    @test any(eq -> isequal(eq, D(x) ~ -k * x), equations(compiled))
    @test any(isequal(value(k)), parameters(compiled))
    parent = ModelingToolkitBase.get_parent(mtkcompile(boundary; inputs = [port.i]))
    @test getmetadata(parent, ModelingToolkitBase.BoundaryConnectors, nothing) === nothing
end

@testset "Boundary connector names" begin
    @named other = Pin()
    for name in (Symbol("sub_a₊b"), Symbol("a.b"))
        @testset "$name" begin
            port = Pin(; name)
            @named boundary = System(
                [port.v ~ 2 * port.i, other.v ~ 0], t; systems = [port, other]
            )
            prepared, _, _ = ModelingToolkitBase._open_boundary_connectors(
                boundary, ModelingToolkitBase.unwrap_vars([port.i]), []
            )
            eqs = equations(expand_connections(prepared))
            @test !any(eq -> isequal(eq, 0 ~ port.i), eqs)
            @test any(eq -> isequal(eq, 0 ~ other.i), eqs)
            @test mtkcompile(boundary; inputs = [port.i], outputs = [port.v]) isa System
        end
    end
    @connector function NamedBoundaryPort(; name)
        pin = Pin(; name = Symbol("p₊1"))
        System(Equation[], t; name, systems = [pin])
    end
    @named outer = NamedBoundaryPort()
    pin = getproperty(outer, Symbol("p₊1"))
    @named boundary = System([pin.v ~ 2 * pin.i, other.v ~ 0], t; systems = [outer, other])
    prepared, _, _ = ModelingToolkitBase._open_boundary_connectors(
        boundary, ModelingToolkitBase.unwrap_vars([pin.i]), []
    )
    eqs = equations(expand_connections(prepared))
    @test !any(eq -> isequal(eq, 0 ~ pin.i), eqs)
    @test any(eq -> isequal(eq, 0 ~ other.i), eqs)
    @test mtkcompile(boundary; inputs = [pin.i], outputs = [pin.v]) isa System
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
