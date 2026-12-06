using Test

module DownstreamConstructors
    using ModelingToolkitBase
    using ModelingToolkitBase: t_nounits as t

    """Build a typed port."""
    @connector :despecialize function TypedPort(value::Float64 = 1.0; name::Symbol)
        @variables v(t) = value
        return System(Equation[], t, [v], []; name)
    end

    """Build a component containing a typed port."""
    @component :despecialize function TypedComponent(value::Float64 = 1.0; name::Symbol)
        @named port = TypedPort(value)
        return System(Equation[], t, [], []; name, systems = [port])
    end

    @component DefaultComponent(; name) = System(Equation[], t, [], []; name)
    @connector DefaultPort(; name) = System(Equation[], t, [], []; name)

    typed_port(value::Float64) = TypedPort(value; name = :port)
    typed_component(value::Float64) = TypedComponent(value; name = :component)
    unrelated(value::Float64) = value + 1.0
end

using ModelingToolkitBase: get_component_type, get_connector_type, get_initial_conditions, get_unknowns, value

function constructor_closure(expr)
    expr isa Expr || return nothing
    expr.head === :(->) && return expr
    for arg in expr.args
        closure = constructor_closure(arg)
        closure === nothing || return closure
    end
    return nothing
end

@testset "Typed downstream constructors" begin
    port = @inferred DownstreamConstructors.typed_port(2.0)
    component = @inferred DownstreamConstructors.typed_component(2.0)
    @test get_component_type(port).name === :TypedPort
    @test get_component_type(component).name === :TypedComponent
    @test get_component_type(component.port).name === :TypedPort
    @test get_connector_type(port) !== nothing
    for typed_port in (port, component.port)
        variable = only(get_unknowns(typed_port))
        @test value(get_initial_conditions(typed_port)[variable]) == 2.0
    end
    @test string(Base.doc(DownstreamConstructors.TypedPort)) == "Build a typed port.\n"
    @test string(Base.doc(DownstreamConstructors.TypedComponent)) == "Build a component containing a typed port.\n"

    @test get_component_type(DownstreamConstructors.DefaultComponent(; name = :component)).name === :DefaultComponent
    @test get_component_type(DownstreamConstructors.DefaultPort(; name = :port)).name === :DefaultPort

    if hasfield(Method, :compile)
        keywords = (name = :fixture,)
        for constructor in (DownstreamConstructors.TypedPort, DownstreamConstructors.TypedComponent)
            @test which(Core.kwcall, (typeof(keywords), typeof(constructor), Float64)).compile == 3
            @test which(Core.kwcall, (typeof(keywords), typeof(constructor))).compile == 3
        end
        for constructor in (DownstreamConstructors.DefaultPort, DownstreamConstructors.DefaultComponent)
            @test which(Core.kwcall, (typeof(keywords), typeof(constructor))).compile == 0xff
        end
        for (definition, compile) in (
                (:(@component :despecialize probe() = nothing), 0x03),
                (:(@connector :despecialize probe() = nothing), 0x03),
                (:(@component probe() = nothing), 0xff),
                (:(@connector probe() = nothing), 0xff),
            )
            expansion = macroexpand(DownstreamConstructors, definition; recursive = false)
            closure = Core.eval(DownstreamConstructors, constructor_closure(expansion))
            @test only(methods(closure)).compile == compile
        end
        @test which(DownstreamConstructors.unrelated, (Float64,)).compile == 0xff
    end
end
