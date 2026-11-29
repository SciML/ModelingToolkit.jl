using ModelingToolkitBase, Test
using ModelingToolkitBase: get_iv, getunit, value
import DynamicQuantities

@testset "Unit metadata in system source" begin
    @independent_variables t [unit = DynamicQuantities.u"s"]
    @parameters (σ = 28.0) [unit = DynamicQuantities.u"kHz"]
    @parameters ρ = 10 β = 8 / 3
    @variables (x(t) = 0) [unit = DynamicQuantities.u"m/s"]
    @variables (y(t) = 0) [unit = DynamicQuantities.u"m/s"]
    @variables (z(t) = 0) [unit = DynamicQuantities.us"cm/s"]
    D = Differential(t)
    eqs = [D(x) ~ σ * (y - x), D(y) ~ x * (ρ - z) - y, D(z) ~ x * y - β * z]
    # The Lorenz fixture is dimensionally inconsistent. The units here exercise source I/O.
    sys = System(eqs, t, [x, y, z], [σ, ρ, β]; name = :unit_roundtrip, checks = false)

    for (entry, source) in ((:toexpr, toexpr(sys)), (:write, sprint(write, sys)))
        @testset "$entry" begin
            fresh = Module(gensym(:UnitRoundTrip))
            Core.eval(fresh, :(using ModelingToolkitBase; import DynamicQuantities))
            rebuilt = source isa Expr ? Core.eval(fresh, source) :
                Base.include_string(fresh, source, "written_system.jl")

            rt = get_iv(rebuilt)
            rstates = unknowns(rebuilt)
            rparams = parameters(rebuilt)
            @test isequal(getunit(rt), DynamicQuantities.u"s")
            @test isequal(getunit(rstates[1]), DynamicQuantities.u"m/s")
            @test isequal(getunit(rstates[2]), DynamicQuantities.u"m/s")
            @test isequal(getunit(rstates[3]), DynamicQuantities.us"cm/s")
            @test isequal(getunit(rparams[1]), DynamicQuantities.u"kHz")
            @test isequal(rt, get_iv(sys))
            @test isequal(rstates, unknowns(sys))
            @test isequal(rparams, parameters(sys))
            @test isequal(equations(rebuilt), equations(sys))
            @test [value(initial_conditions(rebuilt)[v]) for v in rstates] == [0, 0, 0]
            @test [value(initial_conditions(rebuilt)[v]) for v in rparams] == [28.0, 10, 8 / 3]
        end
    end
end
