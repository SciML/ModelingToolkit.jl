using ModelingToolkitBase, OrdinaryDiffEq, JumpProcesses, DynamicQuantities
using Symbolics
import SymbolicUtils as SU
using Test
using DataStructures: OrderedSet
MT = ModelingToolkitBase
using ModelingToolkitBase: t, D
@parameters τ [unit = u"s"] γ
@variables E(t) [unit = u"J"] P(t) [unit = u"W"]

const unitless = MT.get_unit(0.5)

# Basic access
@test MT.get_unit(t) == u"s"
@test MT.get_unit(E) == u"J"
@test MT.get_unit(τ) == u"s"
@test MT.get_unit(γ) == unitless
@test MT.get_unit(MT.SciMLBase.NullParameters()) == unitless

eqs = [
    D(E) ~ P - E / τ
    0 ~ P
]
@test MT.validate(eqs)
@named sys = System(eqs, t)

@test !MT.validate(D(D(E)) ~ P)
@test !MT.validate(0 ~ P + E * τ)

# Disabling unit validation/checks selectively
@test_throws MT.ArgumentError System(eqs, t, [E, P, t], [τ], name = :sys)
@test_nowarn System(eqs, t, [E, P, t], [τ], name = :sys, checks = MT.CheckUnits)
eqs = [
    D(E) ~ P - E / τ
    0 ~ P + E * τ
]
@test_throws MT.ValidationError System(eqs, t, name = :sys, checks = MT.CheckAll)
@test_throws MT.ValidationError System(eqs, t, name = :sys, checks = true)
System(eqs, t, name = :sys, checks = MT.CheckNone)
System(eqs, t, name = :sys, checks = false)
@test_throws MT.ValidationError System(
    eqs, t, name = :sys,
    checks = MT.CheckComponents | MT.CheckUnits
)
@named sys = System(eqs, t, checks = MT.CheckComponents)
@test_throws MT.ValidationError System(
    eqs, t, [E, P], [τ], name = :sys,
    checks = MT.CheckUnits
)

# connection validation
@connector function Pin(; name)
    sts = @variables(
        v(t) = 1.0, [unit = u"V"],
        i(t) = 1.0, [unit = u"A", connect = Flow]
    )
    System(Equation[], t, sts, []; name = name)
end
@connector function OtherPin(; name)
    sts = @variables(
        v(t) = 1.0, [unit = u"mV"],
        i(t) = 1.0, [unit = u"mA", connect = Flow]
    )
    System(Equation[], t, sts, []; name = name)
end
@connector function LongPin(; name)
    sts = @variables(
        v(t) = 1.0, [unit = u"V"],
        i(t) = 1.0, [unit = u"A", connect = Flow],
        x(t) = 1.0
    )
    System(Equation[], t, sts, []; name = name)
end
@named p1 = Pin()
@named p2 = Pin()
@named lp = LongPin()
good_eqs = [connect(p1, p2)]
@test MT.validate(good_eqs)
@named sys = System(good_eqs, t, [], [])
@named op = OtherPin()
bad_eqs = [connect(p1, op)]
@test !MT.validate(bad_eqs)
@test_throws MT.ValidationError @named sys = System(bad_eqs, t, [], [])
@named op2 = OtherPin()
good_eqs = [connect(op, op2)]
@test MT.validate(good_eqs)
@named sys = System(good_eqs, t, [], [])

# Causal variable connect with matching units
function voltage_blk(; name)
    @parameters k = 1.0 [unit = u"1"]
    vars = @variables begin
        u(t), [input = true, unit = u"V"]
        y(t), [output = true, unit = u"V"]
    end
    return System([y ~ k * u], t, vars, [k]; name)
end
function ampere_blk(; name)
    @parameters k = 1.0 [unit = u"1"]
    vars = @variables begin
        u(t), [input = true, unit = u"A"]
        y(t), [output = true, unit = u"A"]
    end
    return System([y ~ k * u], t, vars, [k]; name)
end
b1 = voltage_blk(name = :b1)
b2 = voltage_blk(name = :b2)
var_eqs = [connect(b1.y, b2.u)]
@test MT.validate(var_eqs)
@named varsys = System(var_eqs, t; systems = [b1, b2])
bA = ampere_blk(name = :bA)
bad_var_eqs = [connect(b1.y, bA.u)]
@test !MT.validate(bad_var_eqs)
@test_throws MT.ValidationError @named badsys = System(bad_var_eqs, t; systems = [b1, bA])

# Array variables
@variables x(t)[1:3] [unit = u"m"]
@parameters v[1:3] = [1, 2, 3] [unit = u"m/s"]
eqs = [D(x) ~ v]
System(eqs, t, name = :sys)

# Nonlinear system
@parameters a [unit = u"kg"^-1]
@variables x [unit = u"kg"]
eqs = [
    0 ~ a * x,
]
@named nls = System(eqs, [x], [a])

# SDE test w/ noise vector
@parameters τ [unit = u"s"] Q [unit = u"W"]
@variables E(t) [unit = u"J"] P(t) [unit = u"W"]
eqs = [
    D(E) ~ P - E / τ
    P ~ Q
]

noiseeqs = [
    0.1us"W",
    0.1us"W",
]
@named sys = SDESystem(eqs, noiseeqs, t, [P, E], [τ, Q])

noiseeqs = [
    0.1u"W",
    0.1u"W",
]
@test_throws MT.ValidationError @named sys = SDESystem(eqs, noiseeqs, t, [P, E], [τ, Q])

# With noise matrix
noiseeqs = [
    0.1us"W" 0.1us"W"
    0.1us"W" 0.1us"W"
]
@named sys = SDESystem(eqs, noiseeqs, t, [P, E], [τ, Q])

# Invalid noise matrix
noiseeqs = [
    0.1us"W" 0.1us"W"
    0.1us"W" 0.1us"s"
]
@test !MT.validate(eqs, noiseeqs)

@testset "Units of scalar diffusion rows for array drift" begin
    @variables power(t)[1:2] [unit = u"W"]
    @parameters ramp[1:2] [unit = u"W/s"]
    eqs = [D(power) ~ ramp]
    @test System(eqs, t, [power], [ramp]; name = :sde, noise_eqs = [ramp[1], ramp[2]]) isa System
    @test_throws MT.ValidationError System(
        eqs, t, [power], [ramp, τ]; name = :sde, noise_eqs = [ramp[1], τ]
    )
end

# Non-trivial simplifications
@variables V(t) [unit = u"m"^3] L(t) [unit = u"m"]
@parameters v [unit = u"m/s"] r [unit = u"m"^3 / u"s"]
eqs = [
    D(L) ~ v,
    V ~ L^3,
]
@named sys = System(eqs, t)
sys_simple = mtkcompile(sys)

eqs = [
    D(V) ~ r,
    V ~ L^3,
]
@named sys = System(eqs, t)
sys_simple = mtkcompile(sys)

@variables V [unit = u"m"^3] L [unit = u"m"]
@parameters v [unit = u"m/s"] r [unit = u"m"^3 / u"s"]
eqs = [
    V ~ r * t,
    V ~ L^3,
]
@named sys = System(eqs, [V, L], [t, r])
sys_simple = mtkcompile(sys)

eqs = [
    L ~ v * t,
    V ~ L^3,
]
@named sys = System(eqs, [V, L], [t, r, v])
sys_simple = mtkcompile(sys)

#Jump System
@parameters β [unit = u"(mol^2*s)^-1"] γ [unit = u"(mol*s)^-1"] jumpmol [
    unit = u"mol",
]
@variables S(t) [unit = u"mol"] I(t) [unit = u"mol"] R(t) [unit = u"mol"]
rate₁ = β * S * I
affect₁ = [S ~ S - 1 * jumpmol, I ~ I + 1 * jumpmol]
rate₂ = γ * I
affect₂ = [I ~ I - 1 * jumpmol, R ~ R + 1 * jumpmol]
j₁ = ConstantRateJump(rate₁, affect₁)
j₂ = VariableRateJump(rate₂, affect₂)
js = JumpSystem([j₁, j₂], t, [S, I, R], [β, γ], name = :sys)

affect_wrong = [S ~ S - jumpmol, I ~ I + 1]
j_wrong = ConstantRateJump(rate₁, affect_wrong)
@test_throws MT.ValidationError JumpSystem([j_wrong, j₂], t, [S, I, R], [β, γ], name = :sys)

rate_wrong = γ^2 * I
j_wrong = ConstantRateJump(rate_wrong, affect₂)
@test_throws MT.ValidationError JumpSystem([j₁, j_wrong], t, [S, I, R], [β, γ], name = :sys)

# mass action jump tests for SIR model
maj1 = SymbolicMassActionJump(2 * β / 2, [S => 1, I => 1], [S => -1, I => 1])
maj2 = SymbolicMassActionJump(γ, [I => 1], [I => -1, R => 1])
@named js3 = JumpSystem([maj1, maj2], t, [S, I, R], [β, γ])

#Test unusual jump system
@parameters β γ
@variables S(t) I(t) R(t)

maj1 = SymbolicMassActionJump(2.0, [0 => 1], [S => 1])
maj2 = SymbolicMassActionJump(γ, [S => 1], [S => -1])
@named js4 = JumpSystem([maj1, maj2], ModelingToolkitBase.t_nounits, [S], [β, γ])

@testset "Initialization checks" begin
    @component function PendulumUnits(; name, g = nothing, L = nothing)
        pars = @parameters begin
            g = g, [unit = u"m/s^2"]
            L = L, [unit = u"m"]
        end

        systems = @named begin
        end

        vars = @variables begin
            x(t), [unit = u"m"]
            y(t), [state_priority = 10, unit = u"m"]
            λ(t), [unit = u"s^-2"]
        end

        equations = Equation[
            D(D(x)) ~ λ * x
            D(D(y)) ~ λ * y - g
            x^2 + y^2 ~ L^2
        ]

        return System(equations, t, vars, pars; name, systems)
    end
    @mtkcompile pend = PendulumUnits()
    u0 = [pend.x => 1.0, pend.y => 0.0]
    if !@isdefined(ModelingToolkit)
        u0 = [u0; D(pend.x) => 0.0; D(pend.y) => 0.0]
    end
    p = [pend.g => 1.0, pend.L => 1.0]
    guess = [pend.λ => 0.0]
    @test prob = ODEProblem(
        pend, [u0; p], (0.0, 1.0); guesses = guess, check_units = false
    ) isa Any
end

@parameters p [unit = u"L/s"] d [unit = u"s^(-1)"]
@parameters tt [unit = u"s"]
@variables X(tt) [unit = u"L"]
DD = Differential(tt)
eqs = [DD(X) ~ p - d * X + d * X]
@test ModelingToolkitBase.validate(eqs)

@constants begin
    to_m = 1, [unit = u"m"]
end
@variables begin
    L(t), [unit = u"m"]
    L_out(t), [unit = u"1"]
end
@test to_m in SU.search_variables(Symbolics.unwrap(L_out * -to_m))

# test units for registered functions
let
    mm(X, v, K) = v * X / (X + K)
    mm2(X, v, K) = v * X / (X + K)
    Symbolics.@register_symbolic mm2(X, v, K)
    @parameters t [unit = u"s"] K [unit = u"mol/m^3"] v [unit = u"(m^6)/(s*mol^2)"]
    @variables X(t) [unit = u"mol/m^3"]
    mmunits = MT.get_unit(mm(X, v, K))
    mm2units = MT.get_unit(mm2(X, v, K))
    @test mmunits == MT.oneunit(mmunits)
    @test mm2units == MT.oneunit(mm2units)
    @test mmunits == mm2units
end

# test for array variable units https://github.com/SciML/ModelingToolkit.jl/issues/3009
let
    @variables x_vec(t)[1:3] [unit = u"1"] x_mat(t)[1:3, 1:3] [unit = u"1"]
    @test MT.get_unit(x_vec) == u"1"
    @test MT.get_unit(x_mat) == u"1"
end

struct CollectorInvalidationString
    value::String
end

struct CollectorInvalidationExpression
    parameter::Symbolics.SymbolicT
end

struct CollectorSameWorldExpression
    parameter::Symbolics.SymbolicT
end

function collect_default_parameters(var)
    unknowns = OrderedSet{Symbolics.SymbolicT}()
    parameters = OrderedSet{Symbolics.SymbolicT}()
    MT.collect_vars!(
        unknowns, parameters, Symbolics.unwrap(var), Symbolics.unwrap(t),
        Symbolics.Operator; depth = 0
    )
    return parameters
end

@testset "collect_vars! survives late method invalidation" begin
    @parameters x0_test y0_test scale_test
    @variables x_test(t) = x0_test y_test(t) = scale_test * y0_test

    @test Symbolics.unwrap(x0_test) in collect_default_parameters(x_test)

    # This late definition exercises the Julia 1.10 invalidation that caused
    # parameters in defaults to disappear after loading unrelated packages.
    @eval Base.convert(::Type{Symbol}, value::CollectorInvalidationString) =
        Symbol(value.value)

    x_parameters = collect_default_parameters(x_test)
    y_parameters = collect_default_parameters(y_test)

    @test Symbolics.unwrap(x0_test) in x_parameters
    @test Symbolics.unwrap(y0_test) in y_parameters
    @test Symbolics.unwrap(scale_test) in y_parameters

    custom_default = MT.setdefault(
        x_test, CollectorInvalidationExpression(Symbolics.unwrap(scale_test))
    )
    @eval function MT.collect_vars!(
            unknowns::OrderedSet{Symbolics.SymbolicT},
            parameters::OrderedSet{Symbolics.SymbolicT},
            expr::CollectorInvalidationExpression,
            ::Union{Symbolics.SymbolicT, Nothing};
            depth = 0
        )
        push!(parameters, expr.parameter)
        return nothing
    end

    @test Symbolics.unwrap(scale_test) in collect_default_parameters(custom_default)
    @test Symbolics.unwrap(x0_test) in collect_default_parameters(x_test)
end

# Defines the downstream method from inside a running call, so the enclosing frame
# keeps its old world age while collecting.
function define_then_collect(var)
    @eval function MT.collect_vars!(
            unknowns::OrderedSet{Symbolics.SymbolicT},
            parameters::OrderedSet{Symbolics.SymbolicT},
            expr::CollectorSameWorldExpression,
            ::Union{Symbolics.SymbolicT, Nothing};
            depth = 0
        )
        push!(parameters, expr.parameter)
        return nothing
    end
    return collect_default_parameters(var)
end

@testset "collect_vars! dispatches to same-world-age downstream methods" begin
    @parameters same_world_test
    @variables same_world_var(t)

    target = MT.setdefault(
        same_world_var, CollectorSameWorldExpression(Symbolics.unwrap(same_world_test))
    )

    # The four-argument fallback returns `nothing`, so failing to see the method here
    # would drop the parameter silently instead of raising a `MethodError`.
    @test Symbolics.unwrap(same_world_test) in define_then_collect(target)
    @test Symbolics.unwrap(same_world_test) in collect_default_parameters(target)
end
