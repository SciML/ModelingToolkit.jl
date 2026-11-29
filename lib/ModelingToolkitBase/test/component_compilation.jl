using Test

module DownstreamConstructors
    using ModelingToolkitBase
    using ModelingToolkitBase: t_nounits as t

    """Build a typed port."""
    @connector function TypedPort(value::Float64 = 1.0; name::Symbol)
        @variables v(t) = value
        return System(Equation[], t, [v], []; name)
    end

    """Build a component containing a typed port."""
    @component function TypedComponent(value::Float64 = 1.0; name::Symbol)
        @named port = TypedPort(value)
        return System(Equation[], t, [], []; name, systems = [port])
    end

    typed_port(value::Float64) = TypedPort(value; name = :port)
    typed_component(value::Float64) = TypedComponent(value; name = :component)
    unrelated(value::Float64) = value + 1.0
end

using ModelingToolkitBase: get_component_type, get_connector_type

@testset "Typed downstream constructors" begin
    port = @inferred DownstreamConstructors.typed_port(2.0)
    component = @inferred DownstreamConstructors.typed_component(2.0)
    @test get_component_type(port).name === :TypedPort
    @test get_component_type(component).name === :TypedComponent
    @test get_component_type(component.port).name === :TypedPort
    @test get_connector_type(port) !== nothing
    @test string(Base.doc(DownstreamConstructors.TypedPort)) == "Build a typed port.\n"
    @test string(Base.doc(DownstreamConstructors.TypedComponent)) == "Build a component containing a typed port.\n"

    if hasfield(Method, :compile)
        for constructor in (DownstreamConstructors.TypedPort, DownstreamConstructors.TypedComponent)
            keywords = (name = :fixture,)
            @test which(Core.kwcall, (typeof(keywords), typeof(constructor), Float64)).compile == 3
            @test which(Core.kwcall, (typeof(keywords), typeof(constructor))).compile == 3
        end
        @test which(DownstreamConstructors.unrelated, (Float64,)).compile == 0xff
    end
end
