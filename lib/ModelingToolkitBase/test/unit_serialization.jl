using ModelingToolkitBase, Test
using ModelingToolkitBase: get_iv, getunit, value
import DynamicQuantities as Units

Units.@register_unit MTKSerializationTestMetre (2.0 * Units.u"m")
Units.@register_unit MTKSerializationHalfMetre (0.5 * Units.u"m")
Units.@register_unit MTKSerializationScaledMetre (2.0 * Units.u"m")

function eval_unit_source(source)
    fresh = Module(gensym(:UnitRoundTrip))
    Core.eval(fresh, :(using ModelingToolkitBase; import DynamicQuantities))
    return source isa Expr ? Core.eval(fresh, source) :
        Base.include_string(fresh, source, "written_system.jl")
end

@testset "Unit metadata in system source" begin
    @independent_variables t [unit = Units.u"s"]
    @parameters (σ = 28.0) [unit = Units.u"kHz"]
    @parameters DynamicQuantities = 10 DQ = 8 / 3
    @variables (x(t) = 0) [unit = Units.u"m/s"]
    @variables (y(t) = 0) [unit = Units.u"m/s"]
    @variables (z(t) = 0) [unit = Units.us"cm/s"]
    @variables root_x(t) [unit = Units.u"m^(1//2)"]
    D = Differential(t)
    eqs = [D(x) ~ σ * (y - x), D(y) ~ x * (DynamicQuantities - z) - y, D(z) ~ x * y - DQ * z]
    obs = [root_x ~ sqrt(x)]
    # The Lorenz fixture is dimensionally inconsistent. The units here exercise source I/O.
    sys = System(
        eqs, t, [x, y, z], [σ, DynamicQuantities, DQ];
        observed = obs, name = :unit_roundtrip, checks = false
    )

    for (entry, source) in ((:toexpr, toexpr(sys)), (:write, sprint(write, sys)))
        @testset "$entry" begin
            rebuilt = eval_unit_source(source)

            rt = get_iv(rebuilt)
            rstates = unknowns(rebuilt)
            rparams = parameters(rebuilt)
            @test isequal(getunit(rt), Units.u"s")
            @test isequal(getunit(rstates[1]), Units.u"m/s")
            @test isequal(getunit(rstates[2]), Units.u"m/s")
            @test isequal(getunit(rstates[3]), Units.us"cm/s")
            @test isequal(getunit(rparams[1]), Units.u"kHz")
            @test isequal(getunit(only(observed(rebuilt)).lhs), Units.u"m^(1//2)")
            @test isequal(rt, get_iv(sys))
            @test isequal(rstates, unknowns(sys))
            @test isequal(rparams, parameters(sys))
            @test isequal(equations(rebuilt), equations(sys))
            @test isequal(observed(rebuilt), obs)
            @test [value(initial_conditions(rebuilt)[v]) for v in rstates] == [0, 0, 0]
            @test [value(initial_conditions(rebuilt)[v]) for v in rparams] == [28.0, 10, 8 / 3]
        end
    end
end

@testset "Custom unit normalization in system source" begin
    @independent_variables t [unit = Units.u"s"]
    D = Differential(t)

    @testset "Integer-backed custom unit" begin
        @parameters k = 1.0
        half_unit = Units.Quantity(
            1, Units.SymbolicDimensions(MTKSerializationHalfMetre = 1)
        )
        @variables x(t) [unit = half_unit]
        sys = System(
            [D(x) ~ -k * x], t, [x], [k]; name = :integer_custom_unit, checks = false
        )

        for (entry, source) in ((:toexpr, toexpr(sys)), (:write, sprint(write, sys)))
            @testset "$entry" begin
                rebuilt = eval_unit_source(source)
                @test isequal(getunit(only(unknowns(rebuilt))), 0.5 * Units.u"m")
            end
        end
    end

    @testset "Scaled custom unit validation" begin
        scaled_unit = Units.sym_uparse("3*MTKSerializationScaledMetre")
        velocity_unit = (2.0 * Units.u"m") / Units.u"s"
        @parameters v [unit = velocity_unit]
        @variables x(t) [unit = scaled_unit]
        sys = System(
            [D(x) ~ v], t, [x], [v]; name = :scaled_custom_unit, checks = true
        )
        @test ModelingToolkitBase.validate(equations(sys))

        for (entry, source) in ((:toexpr, toexpr(sys)), (:write, sprint(write, sys)))
            @testset "$entry" begin
                rebuilt = eval_unit_source(source)
                @test isequal(getunit(only(unknowns(rebuilt))), 2.0 * Units.u"m")
                @test ModelingToolkitBase.validate(equations(rebuilt))
            end
        end
    end
end

function check_unit_source_in_subprocess(sys, code)
    return mktempdir() do directory
        path = joinpath(directory, "written_system.jl")
        open(io -> write(io, sys), path, "w")
        project = dirname(Base.active_project())
        cmd = `$(Base.julia_cmd()) --startup-file=no --project=$project -e $code $path`
        return success(run(ignorestatus(cmd)))
    end
end

@testset "Unit metadata in a fresh Julia process" begin
    @independent_variables t [unit = Units.u"s"]
    @parameters k = 1.0
    D = Differential(t)

    @testset "No DynamicQuantities import" begin
        @variables (x(t) = 3) [unit = Units.u"m"]
        sys = System([D(x) ~ -k * x], t, [x], [k]; name = :unimported_units, checks = false)
        code = raw"""
        using ModelingToolkitBase, Test
        using ModelingToolkitBase: get_iv, getunit, value

        @test !isdefined(Main, :DynamicQuantities)
        sys = include(only(ARGS))
        unit = getunit(get_iv(sys))
        units = parentmodule(typeof(unit))
        @test units.ustrip(unit) == 1.0
        @test units.dimension(unit) == units.Dimensions(time = 1)
        x = only(unknowns(sys))
        @test units.dimension(getunit(x)) == units.Dimensions(length = 1)
        @test value(initial_conditions(sys)[x]) == 3
        """
        @test check_unit_source_in_subprocess(sys, code)
    end

    @testset "Custom symbolic unit" begin
        # Resolve the literal after registration, which must happen before macro expansion.
        custom_unit = Units.sym_uparse("MTKSerializationTestMetre/s")
        @variables x(t) [unit = custom_unit]
        sys = System([D(x) ~ -k * x], t, [x], [k]; name = :custom_unit, checks = false)
        code = raw"""
        using ModelingToolkitBase, Test
        using ModelingToolkitBase: getunit
            import DynamicQuantities
            const Units = DynamicQuantities

        @testset "No registration or conflicting registration" begin
            @testset "Unregistered" begin
                sys = include(only(ARGS))
                @test isequal(getunit(only(unknowns(sys))), 2.0 * Units.u"m/s")
            end
            @testset "Redefined" begin
                Core.eval(@__MODULE__, :(Units.@register_unit MTKSerializationTestMetre (5.0 * Units.u"m")))
                sys = include(only(ARGS))
                    unit = getunit(only(unknowns(sys)))
                    if Units.dimension(unit) isa Units.SymbolicDimensions
                        unit = Units.uexpand(unit)
                    end
                    @test isequal(unit, 2.0 * Units.u"m/s")
            end
        end
        """
        @test check_unit_source_in_subprocess(sys, code)
    end
end
