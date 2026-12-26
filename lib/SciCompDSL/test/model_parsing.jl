using ModelingToolkitBase, Symbolics, Test
using ModelingToolkitBase: get_connector_type, get_initial_conditions, get_gui_metadata,
    get_systems, get_ps, getdefault, getname, readable_code,
    scalarize, symtype, VariableDescription, RegularConnector,
    get_unit, value
using SymbolicIndexingInterface
using URIs: URI
using Distributions
using DynamicQuantities, OrdinaryDiffEqDefault, OrdinaryDiffEqTsit5
using SciCompDSL
using ModelingToolkitBase: t, D

missing_guess_value = if @isdefined(ModelingToolkit)
    MissingGuessValue.Error()
else
    MissingGuessValue.Constant(1.0)
end

ENV["MTK_ICONS_DIR"] = "$(@__DIR__)/icons"

# Mock module used to test if the `@mtkmodel` macro works with fully-qualified names as well.
module MyMockModule
    using ModelingToolkitBase, DynamicQuantities, SciCompDSL
    using ModelingToolkitBase: t, D

    export Pin
    @connector Pin begin
        v(t), [unit = u"V"]                    # Potential at the pin [V]
        i(t), [connect = Flow, unit = u"A"]    # Current flowing into the pin [A]
        @icon "pin.png"
    end

    ground_logo = read(abspath(ENV["MTK_ICONS_DIR"], "ground.svg"), String)
    @mtkmodel Ground begin
        @components begin
            g = Pin()
        end
        @icon ground_logo
        @equations begin
            g.v ~ 0
        end
    end
end

using .MyMockModule

@connector RealInput begin
    u(t), [input = true, unit = u"V"]
end
@connector RealOutput begin
    u(t), [output = true, unit = u"V"]
end
@mtkmodel Constant begin
    @components begin
        output = RealOutput()
    end
    @parameters begin
        k, [description = "Constant output value of block", unit = u"V"]
    end
    @equations begin
        output.u ~ k
    end
end

@named p = Pin(; v = π * u"V")

@test getdefault(p.v) ≈ π
@test Pin.isconnector == true

@mtkmodel OnePort begin
    @components begin
        p = Pin()
        n = Pin()
    end
    @variables begin
        v(t), [unit = u"V"]
        i(t), [unit = u"A"]
    end
    @icon "oneport.png"
    @equations begin
        v ~ p.v - n.v
        0 ~ p.i + n.i
        i ~ p.i
    end
end

@test OnePort.isconnector == false

@mtkmodel Resistor begin
    @extend v, i = oneport = OnePort()
    @parameters begin
        R, [unit = u"Ω"]
    end
    @icon """<?xml version="1.0" encoding="UTF-8"?>
    <svg xmlns="http://www.w3.org/2000/svg" width="80" height="30">
    <path d="M10 15
    l15 0
    l2.5 -5
    l5 10
    l5 -10
    l5 10
    l5 -10
    l5 10
    l2.5 -5
    l15 0" stroke="black" stroke-width="1" stroke-linejoin="bevel" fill="none"></path>
    </svg>
    """
    @equations begin
        v ~ i * R
    end
end

@mtkmodel Capacitor begin
    @parameters begin
        C, [unit = u"F"]
    end
    @extend OnePort(; v = 0.0u"V")
    @icon "https://upload.wikimedia.org/wikipedia/commons/7/78/Capacitor_symbol.svg"
    @equations begin
        D(v) ~ i / C
    end
end

@named capacitor = Capacitor(C = 10u"F", v = 10.0u"V")
@test getdefault(capacitor.v) == 10.0

@mtkmodel Voltage begin
    @extend v, i = oneport = OnePort()
    @components begin
        V = RealInput()
    end
    @equations begin
        v ~ V.u
    end
end

@mtkmodel RC begin
    @description "An RC circuit."
    @structural_parameters begin
        R_val = 10u"Ω"
        C_val = 10u"F"
        k_val = 10u"V"
    end
    @components begin
        resistor = Resistor(; R = R_val)
        capacitor = Capacitor(; C = C_val)
        source = Voltage()
        constant = Constant(; k = k_val)
        ground = MyMockModule.Ground()
    end
    @equations begin
        connect(constant.output, source.V)
        connect(source.p, resistor.p)
        connect(resistor.n, capacitor.p)
        connect(capacitor.n, source.n, ground.g)
    end
end

C_val = 20u"F"
R_val = 20u"Ω"
res__R = 100u"Ω"
@mtkcompile rc = RC(; C_val, R_val, resistor.R = res__R)
prob = ODEProblem(rc, [], (0, 1.0e9); missing_guess_value)
sol = solve(prob)
defs = ModelingToolkitBase.initial_conditions(rc)
@test sol[rc.capacitor.v][end] ≈ value(defs[rc.constant.k])
resistor = getproperty(rc, :resistor; namespace = false)
@test ModelingToolkitBase.description(rc) == "An RC circuit."
@test getname(rc.resistor) === getname(resistor)
@test getname(rc.resistor.R) === getname(resistor.R)
@test getname(rc.resistor.v) === getname(resistor.v)
# Test that `resistor.R` overrides `R_val` in the argument.
@test getdefault(rc.resistor.R) * get_unit(rc.resistor.R) == res__R != R_val
# Test that `C_val` passed via argument is set as default of C.
@test getdefault(rc.capacitor.C) * get_unit(rc.capacitor.C) == C_val
# Test that `k`'s default value is unchanged.
@test getdefault(rc.constant.k) * get_unit(rc.constant.k) ==
    eval(RC.structure[:kwargs][:k_val][:value])
@test getdefault(rc.capacitor.v) == 0.0

@test get_gui_metadata(rc.resistor).layout == Resistor.structure[:icon] ==
    read(joinpath(ENV["MTK_ICONS_DIR"], "resistor.svg"), String)
@test get_gui_metadata(rc.ground).layout ==
    read(abspath(ENV["MTK_ICONS_DIR"], "ground.svg"), String)
@test get_gui_metadata(rc.capacitor).layout ==
    URI("https://upload.wikimedia.org/wikipedia/commons/7/78/Capacitor_symbol.svg")
@test OnePort.structure[:icon] ==
    URI("file:///" * abspath(ENV["MTK_ICONS_DIR"], "oneport.png"))
@test ModelingToolkitBase.get_gui_metadata(rc.resistor.p).layout == Pin.structure[:icon] ==
    URI("file:///" * abspath(ENV["MTK_ICONS_DIR"], "pin.png"))

@test length(equations(rc)) == 1 broken = !@isdefined(ModelingToolkit)

@testset "Constants" begin
    @mtkmodel PiModel begin
        @constants begin
            _p = π, [description = "Value of Pi.", unit = u"V"]
        end
        @parameters begin
            p = _p, [description = "Assign constant `_p` value."]
            e, [unit = u"V"]
        end
        @equations begin
            # This validates units; indirectly verifies that metadata was correctly passed.
            e ~ _p
        end
    end

    @named pi_model = PiModel()

    @test symtype(ModelingToolkitBase.getdefault(pi_model.p)) <: Real
    @test getdefault(getdefault(pi_model.p)) == π
end

@testset "Parameters and Structural parameters in various modes" begin
    @mtkmodel MockModel begin
        @parameters begin
            a
            a2[1:2]
            b(t)
            b2(t)[1:2]
            cval
            jval
            kval
            c(t) = cval + jval
            d = 2
            d2[1:2] = 2ones(2)
            e, [description = "e"]
            e2[1:2], [description = "e2"]
            f = 3, [description = "f"]
            h(t), [description = "h(t)"]
            h2(t)[1:2], [description = "h2(t)"]
            i(t) = 4, [description = "i(t)"]
            j(t) = jval, [description = "j(t)"]
            k = kval, [description = "k"]
            l(t)[1:2, 1:3] = 2ones(2, 3), [description = "l is more than 1D"]
            n # test defaults with Number input
            n2 # test defaults with Function input
        end
        @structural_parameters begin
            m = 1
            func
        end
        begin
            g() = 5
        end
        @defaults begin
            n => 1.0
            n2 => g()
        end
    end

    kval = 5
    @named model = MockModel(; b2 = [1, 3], kval, cval = 1, func = identity)

    @test lastindex(parameters(model)) == 31

    @test all(getdescription.([model.e2...]) .== "e2")
    @test all(getdescription.([model.h2...]) .== "h2(t)")

    @test hasmetadata(model.e, VariableDescription)
    @test hasmetadata(model.f, VariableDescription)
    @test hasmetadata(model.h, VariableDescription)
    @test hasmetadata(model.i, VariableDescription)
    @test hasmetadata(model.j, VariableDescription)
    @test hasmetadata(model.k, VariableDescription)
    @test hasmetadata(model.l, ModelingToolkitBase.VariableDescription)

    @test all(lastindex.([model.a2, model.b2, model.d2, model.e2, model.h2]) .== 2)
    @test size(model.l) == (2, 3)
    @test MockModel.structure[:parameters][:l][:size] == (2, 3)

    model = complete(model)
    @test getdefault(model.cval) == 1
    @test isequal(getdefault(model.c), model.cval + model.jval)
    @test getdefault(model.d) == 2
    @test_throws ErrorException getdefault(model.e)
    @test getdefault(model.f) == 3
    @test getdefault(model.i) == 4
    @test all(getdefault.(scalarize(model.b2)) .== [1, 3])
    @test all(getdefault.(scalarize(model.l)) .== 2)
    @test isequal(getdefault(model.j), model.jval)
    @test isequal(getdefault(model.k), model.kval)
    @test value(get_initial_conditions(model)[model.n]) == 1.0
    @test value(get_initial_conditions(model)[model.n2]) == 5

    @test MockModel.structure[:defaults] == Dict(:n => 1.0, :n2 => "g()")
end

@testset "Arrays using vanilla-@variable syntax" begin
    @mtkmodel TupleInArrayDef begin
        @structural_parameters begin
            N
            M
        end
        @parameters begin
            (l(t)[1:2, 1:3] = ones(2, 3)), [description = "l is more than 1D"]
            (l2(t)[1:N, 1:M] = 2ones(N, M)),
                [description = "l is more than 1D, with arbitrary length"]
            (l3(t)[1:3] = 3ones(3)), [description = "l2 is 1D"]
            (l4(t)[1:N] = 4ones(N)), [description = "l2 is 1D, with arbitrary length"]
            (l5(t)[1:3]::Int = 5ones(Int, 3)), [description = "l3 is 1D and has a type"]
            (l6(t)[1:N]::Int = 6ones(Int, N)),
                [description = "l3 is 1D and has a type, with arbitrary length"]
        end
    end

    N, M = 4, 5
    @named arr = TupleInArrayDef(; N, M)
    @test getdefault(arr.l) == ones(2, 3)
    @test getdefault(arr.l2) == 2ones(N, M)
    @test getdefault(arr.l3) == 3ones(3)
    @test getdefault(arr.l4) == 4ones(N)
    @test getdefault(arr.l5) == 5ones(Int, 3)
    @test getdefault(arr.l6) == 6ones(Int, N)

    @test size(arr.l2) == (N, M)
    @test size(arr.l4) == (N,)
    @test size(arr.l6) == (N,)
end

@testset "Type annotation" begin
    @mtkmodel TypeModel begin
        @structural_parameters begin
            flag::Bool = true
        end
        @parameters begin
            par0::Bool = true
            par1::Int = 1
            par2(t)::Int,
                [description = "Enforced `par4` to be an Int by setting the type to the keyword-arg."]
            par3(t)::BigFloat = 1.0
            par4(t)::Float64 = 1 # converts 1 to 1.0 of Float64 type
            par5[1:3]::BigFloat
            par6(t)[1:3]::BigFloat
            par7(t)[1:3, 1:3]::BigFloat = ones(BigFloat, 3, 3), [description = "with description"]
        end
    end

    @named type_model = TypeModel()

    @test symtype(type_model.par1) == Int
    @test symtype(type_model.par2) == Int
    @test symtype(type_model.par3) == BigFloat
    @test symtype(type_model.par4) == Float64
    @test symtype(type_model.par5[1]) == BigFloat
    @test symtype(type_model.par6[1]) == BigFloat
    @test symtype(type_model.par7[1, 1]) == BigFloat

    @test_throws TypeError TypeModel(; name = :throws, flag = 1)
    @test_throws TypeError TypeModel(; name = :throws, par0 = 1)
    @test_throws TypeError TypeModel(; name = :throws, par1 = 1.5)
    @test_throws TypeError TypeModel(; name = :throws, par2 = 1.5)
    @test_throws TypeError TypeModel(; name = :throws, par3 = true)
    @test_throws TypeError TypeModel(; name = :throws, par4 = true)
    # par7 should be an AbstractArray of BigFloat.
    @test_throws MethodError TypeModel(; name = :throws, par7 = rand(Int, 3, 3))

    # Test that array types are correctly added.
    @named type_model2 = TypeModel(; par5 = rand(BigFloat, 3))
    @test symtype(type_model2.par5[1]) == BigFloat

    @named type_model3 = TypeModel(; par7 = rand(BigFloat, 3, 3))
    @test symtype(type_model3.par7[1, 1]) == BigFloat

    # Ensure that instances of models with conditional arrays with types can be created.
    @mtkmodel TypeCondition begin
        @structural_parameters begin
            flag
        end
        if flag
            @parameters begin
                k_if(t)[1:3, 1:3]::Float64, [description = "when true"]
            end
        else
            @parameters begin
                k_else[1:3]::Float64, [description = "when false"]
            end
        end
    end

    @named type_condition1 = TypeCondition(; flag = true, k_if = rand(Float64, 3, 3))
    @test symtype(type_condition1.k_if[1, 2]) == Float64

    @named type_condition2 = TypeCondition(; flag = false, k_else = rand(Float64, 3))
    @test symtype(type_condition2.k_else[1]) == Float64
end

@testset "Defaults of subcomponents MTKModel" begin
    @mtkmodel A begin
        @parameters begin
            p
        end
        @components begin
            b = B(i = p, j = 1 / p, k = 1)
        end
    end

    @mtkmodel B begin
        @parameters begin
            i
            j
            k
        end
    end

    @named a = A(p = 10)
    params = get_ps(a)
    @test isequal(getdefault(a.b.i), params[1])
    @test isequal(getdefault(a.b.j), 1 / params[1])
    @test getdefault(a.b.k) == 1

    @named a = A(p = 10, b.i = 20, b.j = 30, b.k = 40)
    @test getdefault(a.b.i) == 20
    @test getdefault(a.b.j) == 30
    @test getdefault(a.b.k) == 40
end

@testset "Component keyword default evaluation order" begin
    function C(; name, a, b)
        @parameters received_a = a received_b = b
        return System(Equation[], t, [], [received_a, received_b]; name)
    end

    @mtkmodel OrderParent begin
        @structural_parameters begin
            queue
            semicolon_queue
            comma_queue
        end
        @components begin
            mixed = C(a = popfirst!(queue); b = popfirst!(queue))
            semicolon = C(; a = popfirst!(semicolon_queue), b = popfirst!(semicolon_queue))
            comma = C(a = popfirst!(comma_queue), b = popfirst!(comma_queue))
        end
    end
    @named parent = OrderParent(queue = [1, 2], semicolon_queue = [1, 2], comma_queue = [1, 2])
    received(child) = (getdefault(child.received_a), getdefault(child.received_b))
    @test received(parent.mixed) == (2, 1)
    @test received(parent.semicolon) == (1, 2)
    @test received(parent.comma) == (1, 2)
end

@testset "Positional and keyword subcomponent arguments" begin
    function Collision(positional; name, x)
        @parameters positional_value = positional keyword_value = x
        return System(Equation[], t, [], [positional_value, keyword_value]; name)
    end

    @testset "Independent overrides for arguments with the same name" begin
        @mtkmodel CollisionParent begin
            @structural_parameters begin
                x = 2
            end
            @components begin
                child = Collision(x; x = 3)
                comma = Collision(x, x = 3)
            end
        end

        constructor_values(sys) = (getdefault(sys.positional_value), getdefault(sys.keyword_value))
        direct = Collision(2; name = :child, x = 3)
        @named parent = CollisionParent()
        @test constructor_values(direct) == (2, 3)
        @test constructor_values.(get_systems(parent)) == [(2, 3), (2, 3)]

        @named parent = CollisionParent(child.x__positional = 11, comma.x__positional = 11)
        @test constructor_values.(get_systems(parent)) == [(11, 3), (11, 3)]

        @named parent = CollisionParent(child.x = 17, comma.x = 17)
        @test constructor_values.(get_systems(parent)) == [(2, 17), (2, 17)]
    end

    @testset "Occupied positional override name" begin
        function Occupied(positional; name, x, x__positional)
            @parameters p = positional k = x other = x__positional
            return System(Equation[], t, [], [p, k, other]; name)
        end
        @mtkmodel OccupiedParent begin
            @structural_parameters begin
                x = 2
            end
            @components begin
                child = Occupied(x; x = 3, x__positional = 4)
            end
        end

        received(child) = (getdefault(child.p), getdefault(child.k), getdefault(child.other))
        @named parent = OccupiedParent(child.x__positional_ = 11)
        @test received(parent.child) == (11, 3, 4)
        @named parent = OccupiedParent(child.x = 17)
        @test received(parent.child) == (2, 17, 4)
        @named parent = OccupiedParent(child.x__positional = 19)
        @test received(parent.child) == (2, 3, 19)
    end

    @testset "Comma and semicolon keyword scope" begin
        Child(; name, x, gain) = Collision(x; name, x = gain)

        @mtkmodel ScopeParent begin
            @structural_parameters begin
                x = 2
            end
            @parameters begin
                g
            end
            @components begin
                comma = Child(x, gain = g)
                semicolon = Child(x; gain = g)
                mixed_comma = Collision(x, x = g)
                mixed_semicolon = Collision(x; x = g)
            end
        end

        @named parent = ScopeParent()
        for child in get_systems(parent)
            @test getdefault(child.positional_value) == 2
            gain = getdefault(child.keyword_value)
            @test isequal(gain, only(get_ps(parent)))
            @test getmetadata(gain, SymScope) == ParentScope(LocalScope())
        end

        @named parent = ScopeParent(
            comma.x = 11, semicolon.x = 11, comma.gain = 17, semicolon.gain = 17,
            mixed_comma.x__positional = 11, mixed_semicolon.x__positional = 11,
            mixed_comma.x = 17, mixed_semicolon.x = 17
        )
        for child in get_systems(parent)
            @test getdefault(child.positional_value) == 11
            @test getdefault(child.keyword_value) == 17
        end
    end

    @testset "Overloaded keyword shorthand" begin
        Tagged(; name, x) = Collision(0; name, x)
        Tagged(x; name, mode) = Collision(mode; name, x)

        @mtkmodel TaggedParent begin
            @structural_parameters begin
                x = 2
            end
            @components begin
                child = Tagged(x)
            end
        end
        @named parent = TaggedParent()
        @test getdefault(parent.child.keyword_value) == 2
    end

    @testset "Overloaded shorthand preserves parent scope" begin
        Scoped(; name, x) = Collision(0; name, x)
        Scoped(x; name) = Collision(1; name, x)
        @mtkmodel ScopedParent begin
            @parameters begin
                x
            end
            @components begin
                child = Scoped(x)
            end
        end
        @named parent = ScopedParent()
        @test getdefault(parent.child.positional_value) == 0
        binding = getdefault(parent.child.keyword_value)
        @test isequal(binding, only(get_ps(parent)))
        @test getmetadata(binding, SymScope) == ParentScope(LocalScope())
    end

    @testset "Component array keyword overrides" begin
        function VectorChild(; name, x::Vector)
            @parameters received[1:length(x)] = x
            return System(Equation[], t, [], [received]; name)
        end
        function ScalarChild(; name, x::Int)
            @parameters received = x
            return System(Equation[], t, [], [received]; name)
        end

        @mtkmodel ArrayParent begin
            @components begin
                child = [VectorChild(; x = [i, i + 1]) for i in 1:2]
                loop = for i in 1:2
                    VectorChild(; x = [i, i + 1])
                end
                shared = [ScalarChild(; x = i) for i in 1:2]
                indexed = for i in 1:2
                    ScalarChild(x = i)
                end
                vectors = [VectorChild(x = [i, i + 1]) for i in 1:2]
            end
        end

        values(parent) = [getdefault(sys.received) for sys in get_systems(parent)]
        @named parent = ArrayParent()
        @test values(parent) == [[1, 2], [2, 3], [1, 2], [2, 3], 1, 2, 1, 2, [1, 2], [2, 3]]

        @named parent = ArrayParent(
            child.x = [11, 12], loop.x = [21, 22], shared.x = 7,
            indexed.x = [8, 9], vectors.x = [[31, 32], [41, 42]]
        )
        @test values(parent) == [[11, 12], [11, 12], [21, 22], [21, 22], 7, 7, 8, 9, [31, 32], [41, 42]]
    end

    @testset "Legacy keyword shorthand" begin
        function Shorthand(; name, x)
            @parameters forwarded = x
            return System(Equation[], t, [], [forwarded]; name)
        end

        @mtkmodel ShorthandModel begin
            @parameters begin
                x
            end
        end

        @mtkmodel ShorthandParent begin
            @structural_parameters begin
                x = 2
            end
            @components begin
                child = Shorthand(x)
                model = ShorthandModel(x)
            end
        end

        @named parent = ShorthandParent()
        @test getdefault(parent.child.forwarded) == 2
        @test getdefault(parent.model.x) == 2

        @named parent = ShorthandParent(child.x = 11, model.x = 11)
        @test getdefault(parent.child.forwarded) == 11
        @test getdefault(parent.model.x) == 11
    end
end

@testset "Metadata in variables" begin
    metadata = Dict(
        :description => "Variable to test metadata in the Model.structure",
        :input => true, :bounds => :((-1, 1)), :connection_type => :Flow,
        :tunable => false, :disturbance => true, :dist => :(Normal(1, 1))
    )

    @connector MockMeta begin
        m(t),
            [
                description = "Variable to test metadata in the Model.structure",
                input = true, bounds = (-1, 1), connect = Flow,
                tunable = false, disturbance = true, dist = Normal(1, 1),
            ]
    end

    for (k, v) in metadata
        @test MockMeta.structure[:variables][:m][k] == v
    end
end

@testset "Connector with parameters, equations..." begin
    @connector A begin
        @extend (e,) = extended_e = E()
        @icon "pin.png"
        @parameters begin
            p
        end
        @variables begin
            v(t)
        end
        @components begin
            cc = C()
        end
        @equations begin
            e ~ 0
        end
    end

    @connector C begin
        c(t)
    end

    @connector E begin
        e(t)
    end

    @named aa = A()
    @test get_connector_type(aa) == RegularConnector()

    @test A.isconnector == true

    @test A.structure[:parameters] == Dict(:p => Dict(:type => Real))
    @test A.structure[:extend] == [[:e], :extended_e, :E]
    @test A.structure[:equations] == ["e ~ 0"]
    @test A.structure[:kwargs] == Dict{Symbol, Dict}(
        :p => Dict{Symbol, Union{Nothing, DataType}}(:value => nothing, :type => Real),
        :v => Dict{Symbol, Union{Nothing, DataType}}(:value => nothing, :type => Real)
    )
    @test A.structure[:components] == [[:cc, :C]]
end

using ModelingToolkitBase: D_nounits
@testset "Event handling in MTKModel" begin

    cond = true
    @mtkmodel A begin
        @variables begin
            x(t) = 0
        end
    end
    @mtkmodel M begin
        @components begin
            a = [A() for i in 1:3]
            b = [A() for i in 1:3]
        end
        @variables begin
            c(t)
            d(t)
            x(t)
            y(t)
            z(t)
        end
        @equations begin
            D_nounits(x) ~ -x
            D_nounits(y) ~ 0
            D_nounits(z) ~ 0
            [D_nounits(a[i].x) ~ 0 for i in 1:3]...
            [D_nounits(b[i].x) ~ 0 for i in 1:3]...
            D_nounits(c) ~ 0
            D_nounits(d) ~ 0
        end
        @continuous_events begin
            [x ~ 1.5] => [x ~ 5, y ~ 1]
            if cond
                [t ~ 1.5] => [c ~ Pre(c) + 1]
            end
            if !cond
                [t ~ 2.5] => [c ~ Pre(c) + 1]
            end
            [[t ~ 1.5 + i] => [a[i].x ~ i] for i in 1:3]...
        end
        @discrete_events begin
            (t == 1.5) => [x ~ Pre(x) + 5, z ~ 2]
            if cond
                (t == 1.5) => [d ~ Pre(d) + 1]
            end
            if !cond
                (t == 2.5) => [d ~ Pre(d) + 1]
            end
            [(t == 1.5) => [b[i].x ~ i] for i in 1:3]...
        end
    end

    @mtkcompile model = M()

    u0 = [
        model.x => 10,
        model.y => 0,
        model.z => 0,
        model.c => 0,
        model.d => 0,
    ]

    prob = ODEProblem(model, u0, (0, 5.0))
    sol = solve(prob, Tsit5(), tstops = [1.5, 2.5])


    @test isequal(sol[model.y][end], 1.0)
    @test isequal(sol[model.z][end], 2.0)
    @test isequal(sol[model.a_1.x][end], 1.0)
    @test isequal(sol[model.a_2.x][end], 2.0)
    @test isequal(sol[model.a_3.x][end], 3.0)
    @test isequal(sol[model.b_1.x][end], 1.0)
    @test isequal(sol[model.b_2.x][end], 2.0)
    @test isequal(sol[model.b_3.x][end], 3.0)
    @test isequal(sol[model.c][end], 1.0)
    @test isequal(sol[model.d][end], 1.0)
end

# Ensure that modules consisting MTKModels with component arrays and icons of
# `Expr` type and `unit` metadata can be precompiled.
module PrecompilationTest
    push!(LOAD_PATH, joinpath(@__DIR__, "precompile_test"))
    using DynamicQuantities, Test, ModelParsingPrecompile, ModelingToolkitBase
    using ModelingToolkitBase: getdefault, scalarize
    @testset "Precompile packages with MTKModels" begin
        using ModelParsingPrecompile: ModelWithComponentArray

        @named model_with_component_array = ModelWithComponentArray()

        @test eval(ModelWithComponentArray.structure[:parameters][:r][:unit]) ==
            eval(u"Ω")
        @test lastindex(parameters(model_with_component_array)) == 4

        # Test the constant `k`. Manually k's value should be kept in sync here
        # and the ModelParsingPrecompile.
        @test all(getdefault.(getdefault.(scalarize(model_with_component_array.r))) .== 1)

        pop!(LOAD_PATH)
    end
end

@testset "Conditional statements inside the blocks" begin
    @mtkmodel C begin end

    # Conditional statements inside @components, @equations
    # Conditional default value of parameters and variables
    @mtkmodel InsideTheBlock begin
        @structural_parameters begin
            flag = 1
        end
        @parameters begin
            eq = flag == 1 ? 1 : 0
            if flag == 1
                if_parameter = 100
            elseif flag == 2
                elseif_parameter = 101
            else
                else_parameter = 102
            end
        end
        @components begin
            default_sys = C()
            if flag == 1
                if_sys = C()
            elseif flag == 2
                elseif_sys = C()
            else
                else_sys = C()
            end
        end
        @equations begin
            eq ~ 0
            if flag == 1
                eq ~ 1
            elseif flag == 2
                eq ~ 2
            else
                eq ~ 3
            end
            flag == 1 ? eq ~ 4 : eq ~ 5
        end
    end

    @named if_in_sys = InsideTheBlock()
    if_in_sys = complete(if_in_sys; flatten = false)
    @named elseif_in_sys = InsideTheBlock(flag = 2)
    elseif_in_sys = complete(elseif_in_sys; flatten = false)
    @named else_in_sys = InsideTheBlock(flag = 3)
    else_in_sys = complete(else_in_sys; flatten = false)

    @test sort(getname.(parameters(if_in_sys))) == [:eq, :if_parameter]
    @test sort(getname.(parameters(elseif_in_sys))) == [:elseif_parameter, :eq]
    @test sort(getname.(parameters(else_in_sys))) == [:else_parameter, :eq]

    @test getdefault(if_in_sys.if_parameter) == 100
    @test getdefault(elseif_in_sys.elseif_parameter) == 101
    @test getdefault(else_in_sys.else_parameter) == 102

    @test nameof.(get_systems(if_in_sys)) == [:if_sys, :default_sys]
    @test nameof.(get_systems(elseif_in_sys)) == [:elseif_sys, :default_sys]
    @test nameof.(get_systems(else_in_sys)) == [:else_sys, :default_sys]

    @test all(
        [
            if_in_sys.eq ~ 0,
            if_in_sys.eq ~ 1,
            if_in_sys.eq ~ 4,
        ] .∈ [equations(if_in_sys)]
    )
    @test all(
        [
            elseif_in_sys.eq ~ 0,
            elseif_in_sys.eq ~ 2,
            elseif_in_sys.eq ~ 5,
        ] .∈ [equations(elseif_in_sys)]
    )
    @test all(
        [
            else_in_sys.eq ~ 0,
            else_in_sys.eq ~ 3,
            else_in_sys.eq ~ 5,
        ] .∈ [equations(else_in_sys)]
    )

    @test getdefault(if_in_sys.eq) == 1
    @test getdefault(elseif_in_sys.eq) == 0
end

@testset "Conditional statements outside the blocks" begin
    @mtkmodel C begin end

    # Branching statement outside the begin blocks
    @mtkmodel OutsideTheBlock begin
        @structural_parameters begin
            condition = 0
        end

        @parameters begin
            default_parameter
        end
        @components begin
            default_sys = C()
        end
        @equations begin
            default_parameter ~ 0
        end

        if condition == 1
            @parameters begin
                if_parameter = 100
            end
            @equations begin
                if_parameter ~ 0
            end
            @components begin
                if_sys = C()
            end
        elseif condition == 2
            @parameters begin
                elseif_parameter = 101
            end
            @equations begin
                elseif_parameter ~ 0
            end
            @components begin
                elseif_sys = C()
            end
        else
            @parameters begin
                else_parameter = 102
            end
            @equations begin
                else_parameter ~ 0
            end
            @components begin
                else_sys = C()
            end
        end
    end

    @named if_out_sys = OutsideTheBlock(condition = 1)
    if_out_sys = complete(if_out_sys; flatten = false)
    @named elseif_out_sys = OutsideTheBlock(condition = 2)
    elseif_out_sys = complete(elseif_out_sys; flatten = false)
    @named else_out_sys = OutsideTheBlock(condition = 10)
    else_out_sys = complete(else_out_sys; flatten = false)
    @named ternary_out_sys = OutsideTheBlock(condition = 4)
    else_out_sys = complete(else_out_sys; flatten = false)

    @test getname.(parameters(if_out_sys)) == [:if_parameter, :default_parameter]
    @test getname.(parameters(elseif_out_sys)) == [:elseif_parameter, :default_parameter]
    @test getname.(parameters(else_out_sys)) == [:else_parameter, :default_parameter]

    @test getdefault(if_out_sys.if_parameter) == 100
    @test getdefault(elseif_out_sys.elseif_parameter) == 101
    @test getdefault(else_out_sys.else_parameter) == 102

    @test nameof.(get_systems(if_out_sys)) == [:if_sys, :default_sys]
    @test nameof.(get_systems(elseif_out_sys)) == [:elseif_sys, :default_sys]
    @test nameof.(get_systems(else_out_sys)) == [:else_sys, :default_sys]

    @test Equation[
        if_out_sys.if_parameter ~ 0
        if_out_sys.default_parameter ~ 0
    ] == equations(if_out_sys)
    @test Equation[
        elseif_out_sys.elseif_parameter ~ 0
        elseif_out_sys.default_parameter ~ 0
    ] == equations(elseif_out_sys)
    @test Equation[
        else_out_sys.else_parameter ~ 0
        else_out_sys.default_parameter ~ 0
    ] == equations(else_out_sys)

    @mtkmodel TernaryBranchingOutsideTheBlock begin
        @structural_parameters begin
            condition = true
        end
        condition ? begin
                @parameters begin
                    ternary_parameter_true
                end
                @equations begin
                    ternary_parameter_true ~ 0
                end
                @components begin
                    ternary_sys_true = C()
                end
            end : begin
                @parameters begin
                    ternary_parameter_false
                end
                @equations begin
                    ternary_parameter_false ~ 0
                end
                @components begin
                    ternary_sys_false = C()
                end
            end
    end

    @named ternary_true = TernaryBranchingOutsideTheBlock()
    ternary_true = complete(ternary_true; flatten = false)

    @named ternary_false = TernaryBranchingOutsideTheBlock(condition = false)
    ternary_false = complete(ternary_false; flatten = false)

    @test getname.(parameters(ternary_true)) == [:ternary_parameter_true]
    @test getname.(parameters(ternary_false)) == [:ternary_parameter_false]

    @test nameof.(get_systems(ternary_true)) == [:ternary_sys_true]
    @test nameof.(get_systems(ternary_false)) == [:ternary_sys_false]

    @test Equation[ternary_true.ternary_parameter_true ~ 0] == equations(ternary_true)
    @test Equation[ternary_false.ternary_parameter_false ~ 0] == equations(ternary_false)
end

_b = Ref{Any}()
@mtkmodel MyModel begin
    @variables begin
        x___(t) = 0
    end
    begin
        _b[] = x___
    end
end
@named m = MyModel()
@variables x___(t)
@test isequal(x___, _b[])

@testset "Component array" begin
    @mtkmodel SubComponent begin
        @parameters begin
            sc
        end
    end

    @mtkmodel Component begin
        @structural_parameters begin
            N = 2
        end
        @components begin
            comprehension = [SubComponent(sc = i) for i in 1:N]
            written_out_for = for i in 1:N
                sc = i + 1
                SubComponent(; sc)
            end
            single_sub_component = SubComponent()
        end
    end

    @named component = Component()
    component = complete(component; flatten = false)

    @test nameof.(ModelingToolkitBase.get_systems(component)) == [
        :comprehension_1,
        :comprehension_2,
        :written_out_for_1,
        :written_out_for_2,
        :single_sub_component,
    ]

    @test getdefault(component.comprehension_1.sc) == 1
    @test getdefault(component.comprehension_2.sc) == 2
    @test getdefault(component.written_out_for_1.sc) == 2
    @test getdefault(component.written_out_for_2.sc) == 3

    @mtkmodel ConditionalComponent begin
        @structural_parameters begin
            N = 2
        end
        @components begin
            if N == 2
                if_comprehension = [SubComponent(sc = i) for i in 1:N]
            elseif N == 3
                elseif_comprehension = [SubComponent(sc = i) for i in 1:N]
            else
                else_comprehension = [SubComponent(sc = i) for i in 1:N]
            end
        end
    end

    @named if_component = ConditionalComponent()
    @test nameof.(get_systems(if_component)) == [:if_comprehension_1, :if_comprehension_2]

    @named elseif_component = ConditionalComponent(; N = 3)
    @test nameof.(get_systems(elseif_component)) ==
        [:elseif_comprehension_1, :elseif_comprehension_2, :elseif_comprehension_3]

    @named else_component = ConditionalComponent(; N = 4)
    @test nameof.(get_systems(else_component)) ==
        [
        :else_comprehension_1, :else_comprehension_2,
        :else_comprehension_3, :else_comprehension_4,
    ]
end

@testset "Parent module of Models" begin
    @test parentmodule(MyMockModule.Ground) == MyMockModule
end

@testset "Guesses with expression" begin
    @mtkmodel GuessModel begin
        @variables begin
            k(t)
            l(t) = 10, [guess = k, unit = u"A"]
            i(t), [guess = k, unit = u"A"]
            j(t), [guess = k + l / i]
        end
    end

    @named guess_model = GuessModel()

    j_guess = getguess(guess_model.j)
    @test symbolic_type(j_guess) == ScalarSymbolic()
    @test readable_code(j_guess) in ["k(t) + l(t) / i(t)", "l(t) / i(t) + k(t)"]

    i_guess = getguess(guess_model.i)
    @test symbolic_type(i_guess) == ScalarSymbolic()
    @test readable_code(i_guess) == "k(t)"

    l_guess = getguess(guess_model.l)
    @test symbolic_type(l_guess) == ScalarSymbolic()
    @test readable_code(l_guess) == "k(t)"
end

@testset "Argument order" begin
    @mtkmodel OrderModel begin
        @structural_parameters begin
            b = 1 # reverse alphabetical order to test that the order is preserved
            a = b
        end
        @parameters begin
            c = a
            d = b
        end
    end
    @named ordermodel = OrderModel()
    ordermodel = complete(ordermodel)
    defs = ModelingToolkitBase.initial_conditions(ordermodel)
    @test value(defs[ordermodel.c]) == 1
    @test value(defs[ordermodel.d]) == 1

    @test_nowarn @named ordermodel = OrderModel(a = 2)
    ordermodel = complete(ordermodel)
    defs = ModelingToolkitBase.initial_conditions(ordermodel)
    @test value(defs[ordermodel.c]) == 2
    @test value(defs[ordermodel.d]) == 1
end

@testset "Vector defaults" begin
    @mtkmodel VectorDefaultWithMetadata begin
        @parameters begin
            n[1:3] = [1, 2, 3], [description = "Vector defaults"]
        end
    end

    @named vec = VectorDefaultWithMetadata()
    for i in 1:3
        @test getdefault(vec.n[i]) == i
    end

    @mtkmodel VectorConditionalDefault begin
        @structural_parameters begin
            flag = true
        end
        @parameters begin
            n[1:3] = if flag
                [2, 2, 2]
            else
                [1, 1, 1]
            end
        end
    end

    @named vec_true = VectorConditionalDefault()
    for i in 1:3
        @test getdefault(vec_true.n[i]) == 2
    end
    @named vec_false = VectorConditionalDefault(flag = false)
    for i in 1:3
        @test getdefault(vec_false.n[i]) == 1
    end
end

@testset "Duplicate names" begin
    mod = @__MODULE__
    @test_throws ErrorException SciCompDSL._model_macro(
        mod, :ATest,
        :(
            begin
                @variables begin
                    a(t)
                    a(t)
                end
            end
        ),
        false
    )
    @test_throws ErrorException SciCompDSL._model_macro(
        mod, :ATest,
        :(
            begin
                @variables begin
                    a(t)
                end
                @parameters begin
                    a
                end
            end
        ),
        false
    )
end

@mtkmodel BaseSys begin
    @parameters begin
        p1
        p2
    end
    @variables begin
        v1(t)
    end
end

@testset "Arguments of base system" begin
    @mtkmodel MainSys begin
        @extend BaseSys(p1 = 1)
    end

    @test names(MainSys) == [:p2, :p1, :v1]
    @named main_sys = MainSys(p1 = 11, p2 = 12, v1 = 13)
    @test getdefault(main_sys.p1) == 11
    @test getdefault(main_sys.p2) == 12
    @test getdefault(main_sys.v1) == 13
end

@mtkmodel InnerModel begin
    @parameters begin
        p
    end
end

@mtkmodel MidModel begin
    @components begin
        inmodel = InnerModel()
    end
end

@mtkmodel MidModelB begin
    @parameters begin
        b
    end
    @components begin
        inmodel_b = InnerModel()
    end
end

@mtkmodel OuterModel begin
    @extend MidModel()
    @equations begin
        inmodel.p ~ 0
    end
end

# The base system is fetched from the module while extending implicitly. This
# way of defining fails when defined inside the `@testset`. So, it is moved out.
@testset "Test unpacking of components in implicit extend" begin
    @named out = OuterModel()
    @test OuterModel.structure[:extend][1] == [:inmodel]
end

@mtkmodel MultipleExtend begin
    @extend MidModel()
    @extend MidModelB()
end

@testset "Multiple extend statements" begin
    @named multiple_extend = MultipleExtend()
    @test collect(nameof.(get_systems(multiple_extend))) == [:inmodel_b, :inmodel]
    @test MultipleExtend.structure[:extend][1] == [:inmodel, :b, :inmodel_b]
    @test tosymbol.(parameters(multiple_extend)) == [:b, :inmodel_b₊p, :inmodel₊p]
end

struct CustomStruct end
@testset "Nonnumeric parameters" begin
    @mtkmodel MyModel begin
        @parameters begin
            p::CustomStruct
        end
    end
    @named sys = MyModel(p = CustomStruct())
    @test value(ModelingToolkitBase.initial_conditions(sys)[@nonamespace sys.p]) == CustomStruct()
end

@testset "Variables are not callable symbolics" begin
    @mtkmodel Example begin
        @variables begin
            x(t)
            y(t)
        end
        @equations begin
            x ~ y
        end
    end
    @named ex = Example()
    vars = Symbolics.get_variables(only(equations(ex)))
    @test length(vars) == 2
    for u in Symbolics.unwrap.(unknowns(ex))
        @test !SymbolicUtils.is_function_symbolic(u)
        @test any(isequal(u), vars)
    end
end

@testset "Constraints, costs, consolidate" begin
    @mtkmodel Example begin
        @variables begin
            x(t)
            y(t)
        end
        @equations begin
            x ~ y
        end
        @constraints begin
            EvalAt(0.3)(x) ~ 3
            y ≲ 4
        end
        @costs begin
            x + y
            EvalAt(1)(y)^2
        end
        @consolidate f(u, sub) = u[1]^2 + log(u[2]) + sum(sub; init = 0)
    end

    @named ex = Example()
    ex = complete(ex)

    costs = ModelingToolkitBase.get_costs(ex)
    constrs = ModelingToolkitBase.get_constraints(ex)
    @test isequal(costs[1], ex.x + ex.y)
    @test isequal(costs[2], EvalAt(1)(ex.y)^2)
    @test isequal(constrs[1], EvalAt(0.3)(ex.x) ~ 3)
    @test isequal(constrs[2], ex.y ≲ 4)
    @test ModelingToolkitBase.get_consolidate(ex)([1, 2], [3, 4]) ≈ 8 + log(2)
    @test Example.structure[:constraints] == ["(EvalAt(0.3))(x) ~ 3", "y ≲ 4"]
    @test Example.structure[:costs] == ["x + y", "(EvalAt(1))(y) ^ 2"]
end

@testset "Model Level Metadata" begin
    t = ModelingToolkitBase.t_nounits
    D = ModelingToolkitBase.D_nounits
    @show getmetadata(t.val, ModelingToolkitBase.VariableUnit, nothing)
    struct Author end
    struct MyVersion end
    struct License end
    struct Category end
    struct Tags end
    struct MyBool end
    struct NewInt end

    @mtkmodel TestMetadataModel begin
        @metadata begin
            Author = "Test Author"
            MyVersion = "1.0.0"
            License = "MIT"
            Category => "example"
            Tags = ["test", "demo", "metadata"]
            MyBool => false
            NewInt => 1
        end

        @parameters begin
            k = 1.0
        end

        @variables begin
            x(t)
            y(t)
        end

        @equations begin
            D(x) ~ -k * x
            y ~ x
        end
    end
    @named test_model = TestMetadataModel()

    struct UnknownMetaKey end
    @test ModelingToolkitBase.getmetadata(test_model, Author, nothing) == "Test Author"
    @test ModelingToolkitBase.getmetadata(test_model, MyVersion, nothing) == "1.0.0"
    @test ModelingToolkitBase.getmetadata(test_model, UnknownMetaKey, nothing) === nothing
    @test ModelingToolkitBase.getmetadata(test_model, MyBool, nothing) === false
    @test ModelingToolkitBase.getmetadata(test_model, NewInt, nothing) === 1
end

@testset "Pass parameters of higher level models as structural parameters" begin
    let D = ModelingToolkitBase.D_nounits, t = ModelingToolkitBase.t_nounits
        """
            ╭─────────╮
        in  │    K    │ out
        ╶─>─┤ ------- ├──>─╴
            │ 1 + s T │
            ╰─────────╯
        """
        @mtkmodel SimpleLag begin
            @structural_parameters begin
                K # Gain
                T # Time constant
            end
            @variables begin
                in(t), [description = "Input signal", input = true]
                out(t), [description = "Output signal", output = true]
            end
            @equations begin
                T * D(out) ~ K * in - out
            end
        end

        """
            ┏━━━━━━━━━━━━━━━━━━━━━━━━━━┓
            ┃ DoubleLag                ┃
            ┃ ╭─────────╮  ╭─────────╮ ┃
        in  ┃ │    K1   │  │    K2   │ ┃  out
        ─>──╂─┤ ------- ├──┤ ------- ├─╂──>──╴
            ┃ │ 1 + sT1 │  │ 1 + sT2 │ ┃
            ┃ ╰─────────╯  ╰─────────╯ ┃
            ┗━━━━━━━━━━━━━━━━━━━━━━━━━━┛
        """
        @mtkmodel DoubleLag begin
            @parameters begin
                K1, [description = "Proportional gain 1"]
                T1, [description = "Time constant 1"]
                K2, [description = "Proportional gain 2"]
                T2, [description = "Time constant 2"]
            end
            @components begin
                lag1 = SimpleLag(K = K1, T = T1)
                lag2 = SimpleLag(K = K2, T = T2)
            end
            @variables begin
                in(t), [description = "Input signal", input = true]
                out(t), [description = "Output signal", output = true]
            end
            @equations begin
                in ~ lag1.in
                lag1.out ~ lag2.in
                out ~ lag2.out
            end
        end

        @mtkmodel ClosedSystem begin
            @components begin
                double_lag = DoubleLag(; K1 = 1, K2 = 2, T1 = 0.1, T2 = 0.2)
            end
            @equations begin
                double_lag.in ~ 1.0
            end
        end

        @named sys = ClosedSystem()
        @test length(parameters(sys)) == 4

        if @isdefined(ModelingToolkit)
            @mtkbuild sys = ClosedSystem()
            @test length(parameters(sys)) == 4
            @test length(unknowns(sys)) == 2

            p = MTKParameters(sys, merge(initial_conditions(sys), bindings(sys)))
            u = [0.5 for i in 1:2]
            du = zeros(2)
            # update du for given u and p
            ODEFunction(sys).f.f_iip(du, u, p, 0.0)

            # find indices of lag1 and lag2 states (might be reordered due to simplification details)
            symnames = string.(ModelingToolkitBase.getname.(variable_symbols(sys)))
            lag1idx = findall(contains("1"), symnames) |> only
            lag2idx = findall(contains("2"), symnames) |> only

            # check du values
            K1, K2, T1, T2 = 1, 2, 0.1, 0.2
            @test du[lag1idx] ≈ (K1 * 1.0 - u[lag1idx]) / T1
            @test du[lag2idx] ≈ (K2 * u[lag1idx] - u[lag2idx]) / T2
        end
    end
end

@testset "Scope of defaults in the systems generated by @named" begin
    @mtkmodel MoreThanOneArg begin
        @variables begin
            x(t)
            y(t)
            z(t)
        end
    end

    @parameters begin
        l
        m
        n
    end

    @named model = MoreThanOneArg(x = l, y = m, z = n)

    @test getmetadata(getdefault(model.x), SymScope) == ParentScope(LocalScope())
    @test getmetadata(getdefault(model.y), SymScope) == ParentScope(LocalScope())
    @test getmetadata(getdefault(model.z), SymScope) == ParentScope(LocalScope())
end
