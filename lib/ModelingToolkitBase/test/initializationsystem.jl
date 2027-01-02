using ModelingToolkitBase, OrdinaryDiffEq, NonlinearSolve, Test
using OrdinaryDiffEqBDF
using StochasticDiffEq, DelayDiffEq, JumpProcesses
using ForwardDiff, StaticArrays, Random
using RuntimeGeneratedFunctions: RuntimeGeneratedFunction
using SymbolicIndexingInterface, SciMLStructures
using SciMLStructures: Tunable
using ModelingToolkitBase: t_nounits as t, D_nounits as D, observed
using DynamicQuantities
using DiffEqBase: BrownFullBasicInit
import DiffEqNoiseProcess
using Accessors: @reset
import SymbolicUtils as SU

struct FwdDiffTag end
const DualT{T} = ForwardDiff.Dual{ForwardDiff.Tag{FwdDiffTag, T}, T, 1}
const ERRMOD = @isdefined(ModelingToolkit) ? ModelingToolkit.StateSelection : ModelingToolkitBase
missing_guess_value = if @isdefined(ModelingToolkit)
    MissingGuessValue.Error()
else
    MissingGuessValue.Constant(1.0)
end

@parameters g
@variables x(t) y(t) [state_priority = 10] λ(t) yˍt(t) xˍt(t) xˍtt(t)
# Manually do index reduction to allow testing with MTKBase
function index_reduced_pend(; name, inline_linear_sccs = true, initialization_eqs = Equation[], kwargs...)
    @parameters g
    @variables x(t) y(t) [state_priority = 10] λ(t) yˍt(t) xˍt(t) xˍtt(t)
    return if @isdefined(ModelingToolkit)
        eqs = [
            D(D(x)) ~ λ * x
            D(D(y)) ~ λ * y - g
            x^2 + y^2 ~ 1
        ]
        mtkcompile(
            System(eqs, t; name, initialization_eqs);
            reassemble_alg = StructuralTransformations.DefaultReassembleAlgorithm(;
                inline_linear_sccs
            ), kwargs...
        )
    else
        eqs = [
            0 ~ 1 - y^2 - x^2
            D(y) ~ yˍt
            # The `2` multiplier here affects the very tight tolerances in the
            # tests after this
            0 ~ -2yˍt * y - 2xˍt * x
            D(yˍt) ~ -g + y * λ
            0 ~ -2yˍt^2 - 2xˍt^2 - 2x * xˍtt - 2y * (-g + y * λ)
        ]
        System(
            eqs, t, [xˍt, y, x, yˍt, λ], [g];
            observed = [xˍtt ~ λ * x], name, initialization_eqs
        )
    end
end
@named pend = index_reduced_pend()
pend = complete(pend)

# Without MTK, guesses fall back to 1.0
# With MTK, we have dummy derivative information
# Guesses for D(x) and D(y) should not be required
initprob = ModelingToolkitBase.InitializationProblem(
    pend, 0.0, [g => 1];
    guesses = [x => 1, y => 0.2, λ => 0.0], missing_guess_value
)
conditions = getfield.(equations(initprob.f.sys), :rhs)

@test initprob isa NonlinearLeastSquaresProblem
sol = solve(initprob)
@test SciMLBase.successful_retcode(sol)
@test maximum(abs.(sol[conditions])) < 5.0e-14

@test_throws ERRMOD.ExtraVariablesSystemException ModelingToolkitBase.InitializationProblem(
    pend, 0.0, [g => 1];
    guesses = [x => 1, y => 0.2, λ => 0.0],
    fully_determined = true
)

initprob = ModelingToolkitBase.InitializationProblem(
    pend, 0.0, [g => 1]; guesses = [x => 0, y => 0.0, λ => 0.0, D(x) => 0.0, D(y) => 0.0]
)
@test initprob isa NonlinearLeastSquaresProblem
@test_nowarn solve(initprob)
# @test !SciMLBase.successful_retcode(sol) ||
#     sol.retcode == SciMLBase.ReturnCode.StalledSuccess

@test_throws ERRMOD.ExtraVariablesSystemException ModelingToolkitBase.InitializationProblem(
    pend, 0.0, [g => 1]; guesses = [x => 1, y => 0.2, λ => 0.0],
    fully_determined = true
)

prob = ODEProblem(
    pend, [x => 1, y => 0, g => 1], (0.0, 1.5);
    guesses = [x => 1, y => 0.2, λ => 0.0], missing_guess_value
)
prob.f.initializeprob isa NonlinearProblem
sol = solve(prob.f.initializeprob)
@test maximum(abs.(sol[conditions])) < 1.0e-13
sol = solve(prob, Rodas5P(); abstol = 1.0e-14)
if @isdefined(ModelingToolkit)
    @test maximum(abs.(sol[conditions][1])) < 1.0e-14
else
    @test maximum(abs.(sol[conditions][1])) < 1.0e-6
end

prob = ODEProblem(
    pend, [x => 1, g => 1], (0.0, 1.5);
    guesses = [x => 1, y => 0.2, λ => 0.0], missing_guess_value
)
prob.f.initializeprob isa NonlinearLeastSquaresProblem
sol = solve(prob.f.initializeprob)
@test maximum(abs.(sol[conditions])) < 2.0e-13
sol = solve(prob, Rodas5P())
@test maximum(abs.(sol[conditions][1])) < 1.0e-6

@test_throws ERRMOD.ExtraVariablesSystemException ODEProblem(
    pend, [x => 1, g => 1], (0.0, 1.5),
    guesses = [x => 1, y => 0.2, λ => 0.0],
    fully_determined = true
)

@testset "residual-form DAE initialization with array slices" begin
    @independent_variables t_residual
    @variables sx(t_residual) sy(t_residual)[1:3]
    D = Differential(t_residual)

    function check_residual_initialization(eqs, unks, op, expected_du; guesses = [])
        sys = complete(System(eqs, t_residual, unks, []; name = :residual))
        prob = DAEProblem(
            sys, op, (0.0, 1.0); build_initializeprob = true, guesses
        )
        @test SciMLBase.successful_retcode(solve(prob.f.initializeprob))

        integ = init(prob, DFBDF())
        @test integ.du ≈ expected_du
        residual = similar(integ.u)
        prob.f(residual, integ.du, integ.u, integ.p, 0.0)
        @test residual ≈ zeros(length(residual))
    end

    cases = [
        (
            "scalar", [0 ~ D(sx) + sx], [sx],
            [sx => 1.0, D(sx) => -1.0], [-1.0],
        ),
        (
            "array scalar equations", [0 ~ D(sy[i]) + sy[i] for i in 1:3],
            [sy], [sy => [1.0, 2.0, 3.0], D(sy) => -[1.0, 2.0, 3.0]],
            -[1.0, 2.0, 3.0],
        ),
        (
            "scalarized slice equations", [zeros(3) ~ D(sy[1:3]) + sy[1:3]],
            collect(sy),
            [el => v for (el, v) in zip(vcat(collect(sy), D.(collect(sy))), [1.0, 2.0, 3.0, -1.0, -2.0, -3.0])],
            -[1.0, 2.0, 3.0],
        ),
        (
            "array slice equations", [zeros(3) ~ D(sy[1:3]) + sy[1:3]],
            [sy], [sy => [1.0, 2.0, 3.0], D(sy) => -[1.0, 2.0, 3.0]],
            -[1.0, 2.0, 3.0],
        ),
    ]
    for (label, eqs, unks, op, expected_du) in cases
        @testset "$label" begin
            check_residual_initialization(eqs, unks, op, expected_du)
        end
    end

    @testset "inconsistent fixed derivative operating point fails" begin
        sys = complete(System([0 ~ D(sx) + sx], t_residual, [sx], []; name = :residual))
        prob = DAEProblem(
            sys, [sx => 1.0, D(sx) => 0.0], (0.0, 1.0);
            build_initializeprob = true
        )
        @test !SciMLBase.successful_retcode(solve(prob.f.initializeprob))
        @test !SciMLBase.successful_retcode(solve(prob, DFBDF()))
    end
end

@testset "Unbalanced initialization error names the initialization system" begin
    err = try
        ODEProblem(
            pend, [x => 1, g => 1], (0.0, 1.5),
            guesses = [x => 1, y => 0.2, λ => 0.0],
            fully_determined = true
        )
        nothing
    catch e
        e
    end
    @test err isa ERRMOD.ExtraVariablesSystemException
    msg = sprint(showerror, err)
    @test occursin("Initialization system is underdetermined", msg)
    @test occursin("initialization_eqs", msg)
    # The message from structural analysis is retained
    @test occursin("The system is unbalanced.", msg)
end

@testset "Initialization error messages" begin
    unbalanced = "The system is unbalanced."
    msg = ModelingToolkitBase.initialization_structure_error_message(
        :ExtraVariablesSystemException, unbalanced, (1, 3)
    )
    @test occursin("Initialization system is underdetermined", msg)
    @test occursin(unbalanced, msg)
    @test occursin("2 more equations are needed", msg)

    msg = ModelingToolkitBase.initialization_structure_error_message(
        :ExtraEquationsSystemException, unbalanced, (3, 2)
    )
    @test occursin("Initialization system is overdetermined", msg)
    @test occursin("There is 1 equation too many", msg)

    msg = ModelingToolkitBase.initialization_structure_error_message(
        :InvalidSystemException, "structurally singular", nothing
    )
    @test occursin("Initialization system is structurally singular", msg)

    old = ModelingToolkitBase.show_api_guidance!(false)
    try
        msg = ModelingToolkitBase.initialization_structure_error_message(
            :ExtraVariablesSystemException, unbalanced, (1, 3)
        )
        # What went wrong is still described in full
        @test occursin("Initialization system is underdetermined", msg)
        @test occursin(unbalanced, msg)
        @test occursin("2 more equations are needed", msg)
        # Only the guidance naming ModelingToolkit functions is left out
        @test !occursin("ODEProblem", msg)
        @test !occursin("initialization_eqs", msg)
        @test !occursin("fully_determined", msg)
    finally
        ModelingToolkitBase.show_api_guidance!(old)
    end
    @test ModelingToolkitBase.show_api_guidance()
    # Counts of a system whose imbalance is unknown, or does not corroborate the reported
    # one, are left out rather than guessed at.
    @test ModelingToolkitBase.initialization_deficit_message(
        :ExtraVariablesSystemException, nothing
    ) === nothing
    @test ModelingToolkitBase.initialization_deficit_message(
        :ExtraVariablesSystemException, (3, 3)
    ) === nothing
end

@testset "Underdetermined init message names parameters with missing value" begin
    @parameters pm
    msg = ModelingToolkitBase.initialization_structure_error_message(
        :ExtraVariablesSystemException, "The system is unbalanced.", (1, 2), ["pm"]
    )
    @test occursin("`pm` has a value of `missing`", msg)
    # The example value is a placeholder, so it is valid for array parameters too
    @test occursin("pm => value", msg)
    @test !occursin("pm => 1.0", msg)

    msg = ModelingToolkitBase.initialization_structure_error_message(
        :ExtraVariablesSystemException, "The system is unbalanced.", (1, 2)
    )
    @test !occursin("`missing`", msg)

    old = ModelingToolkitBase.show_api_guidance!(false)
    try
        msg = ModelingToolkitBase.initialization_structure_error_message(
            :ExtraVariablesSystemException, "The system is unbalanced.", (1, 2), ["pm"]
        )
        # The name stays; only the guidance naming ModelingToolkit API is left out
        @test occursin("`pm` has a value of `missing`", msg)
        @test !occursin("ODEProblem", msg)
        @test !occursin("initialization_eqs", msg)
    finally
        ModelingToolkitBase.show_api_guidance!(old)
    end
end

@testset "Issue #5405" begin
    @variables x(t) = 0
    @parameters p = missing [guess = 0.0]
    @named sys = System([D(x) ~ ifelse(p > 0.5, 1.0, 0.0)], t)
    ssys = mtkcompile(sys)
    err = try
        ODEProblem(ssys, [], (0.0, 1.0); fully_determined = true)
        nothing
    catch e
        e
    end
    @test err isa ERRMOD.ExtraVariablesSystemException
    @test occursin("`p` has a value of `missing`", sprint(showerror, err))
end

@testset "Hint does not single out a parameter already set by initialization_eqs" begin
    @variables x(t) = 0
    @parameters p = missing [guess = 0.0] q = missing [guess = 0.0]
    @named sys = System([D(x) ~ p + q], t)
    ssys = mtkcompile(sys)
    err = try
        ODEProblem(
            ssys, [], (0.0, 1.0);
            initialization_eqs = [p ~ 4.0], fully_determined = true
        )
        nothing
    catch e
        e
    end
    @test err isa ERRMOD.ExtraVariablesSystemException
    msg = sprint(showerror, err)
    # Both bindings are listed, but the example doesn't name one of them
    @test occursin("`p`", msg)
    @test occursin("`q`", msg)
    @test occursin("name => value", msg)
    @test !occursin("p => value", msg)
    # Supplying only the undetermined one is enough
    prob = ODEProblem(
        ssys, [q => 2.0], (0.0, 1.0);
        initialization_eqs = [p ~ 4.0], fully_determined = true
    )
    @test prob.ps[p] == 4.0
    @test prob.ps[q] == 2.0
end

@connector function Port(; name, p = nothing, dm = 0)
    vars = @variables begin
        p(t) = p
        dm(t) = dm, [connect = Flow]
    end
    System(Equation[], t, vars, []; name)
end

@connector function Flange(; name, dx = 0, f = nothing)
    vars = @variables begin
        dx(t) = dx
        f(t) = f, [connect = Flow]
    end
    System(Equation[], t, vars, []; name)
end

# Components ----
@component function Orifice(; name, Cₒ = 2.7, Aₒ = 0.00094, ρ₀ = 1000, p′ = 0)
    pars = @parameters begin
        Cₒ = Cₒ
        Aₒ = Aₒ
        ρ₀ = ρ₀
        p′ = p′
    end

    systems = @named begin
        port₁ = Port(p = p′)
        port₂ = Port(p = p′)
    end

    vars = @variables begin
        dm(t) = 0
        p₁(t) = p′
        p₂(t) = p′
    end

    u = dm / (ρ₀ * Aₒ)

    equations = Equation[
        dm ~ +port₁.dm
        dm ~ -port₂.dm
        p₁ ~ port₁.p
        p₂ ~ port₂.p
        p₁ - p₂ ~ (1 / 2) * ρ₀ * u^2 * Cₒ
    ]

    return System(equations, t, vars, pars; name, systems)
end

@component function Volume(; name, A = 0.1, ρ₀ = 1000, β = 2.0e9, direction = +1, p′ = nothing, x′ = nothing)
    pars = @parameters begin
        A = A
        ρ₀ = ρ₀
        β = β
        direction = direction
        p′ = p′
        x′ = x′
    end

    systems = @named begin
        port = Port(p = p′)
        flange = Flange(f = -p′ * A * direction)
    end

    vars = @variables begin
        p(t)
        x(t) = x′
        dm(t) = 0
        f(t) = p′ * A
        dx(t) = 0
        r(t), [guess = 1000]
        dr(t), [guess = 1000]
    end

    equations = Equation[
        D(x) ~ dx
        D(r) ~ dr
        p ~ +port.p
        dm ~ +port.dm # mass is entering
        f ~ -flange.f * direction # force is leaving
        dx ~ flange.dx * direction
        r ~ ρ₀ * (1 + p / β)
        dm ~ (r * dx * A) + (dr * x * A)
        f ~ p * A
    ]

    return System(equations, t, vars, pars; name, systems)
end

@component function Mass(; name, m = 100, f′ = nothing, f = f′, x = 0, dx = 0, ẍ = f′ / m)
    pars = @parameters begin
        m = m
        f′ = f′
    end
    vars = @variables begin
        f(t) = f
        x(t) = x
        dx(t) = dx
        ẍ(t) = ẍ
    end
    systems = @named begin
        flange = Flange(f = f′)
    end
    eqs = [
        D(x) ~ dx
        D(dx) ~ ẍ

        f ~ flange.f
        dx ~ flange.dx

        m * ẍ ~ f
    ]
    System(eqs, t, vars, pars; name, systems)
end

@component function Actuator(; name, p₁′ = nothing, p₂′ = nothing)
    pars = @parameters begin
        p₁′ = p₁′
        p₂′ = p₂′
    end

    begin #constants
        x′ = 0.5
        A = 0.1
    end

    systems = @named begin
        port₁ = Port(p = p₁′)
        port₂ = Port(p = p₂′)
        vol₁ = Volume(p′ = p₁′, x′ = x′, direction = -1)
        vol₂ = Volume(p′ = p₂′, x′ = x′, direction = +1)
        mass = Mass(f′ = (p₂′ - p₁′) * A)
        flange = Flange(f = 0)
    end

    vars = @variables begin
    end

    equations = Equation[
        connect(port₁, vol₁.port)
        connect(port₂, vol₂.port)
        connect(vol₁.flange, vol₂.flange, mass.flange, flange)
    ]

    return System(equations, t, vars, pars; name, systems)
end

@component function Source(; name, p′ = nothing)
    pars = @parameters begin
        p′ = p′
    end

    systems = @named begin
        port = Port(p = p′)
    end

    vars = @variables begin
    end

    equations = Equation[
        port.p ~ p′,
    ]

    return System(equations, t, vars, pars; name, systems)
end

@component function Damper(; name, c = 1000)
    pars = @parameters begin
        c = c
    end

    systems = @named begin
        flange = Flange(f = 0)
    end

    vars = @variables begin
    end

    equations = Equation[
        flange.f ~ c * flange.dx,
    ]

    return System(equations, t, vars, pars; name, systems)
end

@component function HydraulicSystem(; name)
    pars = @parameters begin
    end

    systems = @named begin
        res₁ = Orifice(p′ = 300.0e5)
        res₂ = Orifice(p′ = 0)
        act = Actuator(p₁′ = 300.0e5, p₂′ = 0)
        src = Source(p′ = 300.0e5)
        snk = Source(p′ = 0)
        dmp = Damper()
    end

    vars = @variables begin
    end

    equations = Equation[
        connect(src.port, res₁.port₁)
        connect(res₁.port₂, act.port₁)
        connect(act.port₂, res₂.port₁)
        connect(res₂.port₂, snk.port)
        connect(dmp.flange, act.flange)
    ]

    return System(equations, t, vars, pars; name, systems)
end

@mtkcompile sys = HydraulicSystem()
initprob = ModelingToolkitBase.InitializationProblem(sys, 0.0; missing_guess_value)
conditions = getfield.(equations(initprob.f.sys), :rhs)

# The init system as-is is linear. Since it is so severely overdetermined, MTK can sometimes
# choose a bad simplification that results in a nonlinear system.
# TODO: Support retaining `observed` equations in proper `mtkcompile` and generate
# `x ~ Initial(x)` as such `observed` equations. This makes `mtkcompile`'s job easier
# on initialization systems, but can lead to parameter-only equations.
if !@isdefined(ModelingToolkit)
    @test initprob isa Union{SCCNonlinearProblem, NonlinearLeastSquaresProblem}
    if initprob isa SCCNonlinearProblem
        @test initprob.probs isa Tuple{<:LinearProblem}
    end
end
if @isdefined(ModelingToolkit)
    initsol = solve(initprob, reltol = 1.0e-12, abstol = 1.0e-12)
    @test SciMLBase.successful_retcode(initsol)
    @test maximum(abs.(initsol[conditions])) < 2.0e-8
end

@test_throws ERRMOD.ExtraEquationsSystemException ModelingToolkitBase.InitializationProblem(
    sys, 0.0, fully_determined = true
)

if @isdefined(ModelingToolkit)
    allinit = unknowns(sys) .=> initsol[unknowns(sys)]
    prob = ODEProblem(sys, allinit, (0, 0.1); build_initializeprob = false)
    sol = solve(prob, Rodas5P(), initializealg = BrownFullBasicInit())
    # If initialized incorrectly, then it would be InitialFailure
    @test sol.retcode == SciMLBase.ReturnCode.Unstable
    @test maximum(abs.(initsol[conditions][1])) < 1.0e-14
end

@test_throws ERRMOD.ExtraEquationsSystemException ODEProblem(
    sys, [], (0, 0.1), fully_determined = true
)

@testset "Overdetermined initialization error names the initialization system" begin
    err = try
        ODEProblem(sys, [], (0, 0.1), fully_determined = true)
        nothing
    catch e
        e
    end
    @test err isa ERRMOD.ExtraEquationsSystemException
    msg = sprint(showerror, err)
    @test occursin("Initialization system is overdetermined", msg)
    @test occursin("fully_determined = false", msg)
end

if @isdefined(ModelingToolkit)
    prob = ODEProblem(sys, [], (0, 0.1), check = false)
    sol = solve(prob, Rodas5P())
    # If initialized incorrectly, then it would be InitialFailure
    @test sol.retcode == SciMLBase.ReturnCode.Unstable
    @test maximum(abs.(initsol[conditions][1])) < 1.0e-14
end

@connector function Flange(; name, dx = nothing, f = nothing)
    vars = @variables begin
        dx(t) = dx, [guess = 0]
        f(t) = f, [guess = 0, connect = Flow]
    end
    System(Equation[], t, vars, []; name)
end

@component function Mass(; name, m = 100, dx = nothing, f = nothing)
    pars = @parameters begin
        m = m
    end

    systems = @named begin
        flange = Flange()
    end

    vars = @variables begin
        dx(t) = dx
        f(t) = f, [guess = 0]
    end

    equations = Equation[
        # connectors
        flange.dx ~ dx
        flange.f ~ -f

        # physics
        f ~ m * D(dx)
    ]

    return System(equations, t, vars, pars; name, systems)
end

@component function Damper(; name, d = 1, dx = nothing, f = nothing)
    pars = @parameters begin
        d = d
    end

    systems = @named begin
        flange = Flange()
    end

    vars = @variables begin
        dx(t) = dx, [guess = 0]
        f(t) = f, [guess = 0]
    end

    equations = Equation[
        # connectors
        flange.dx ~ dx
        flange.f ~ -f

        # physics
        f ~ d * dx
    ]

    return System(equations, t, vars, pars; name, systems)
end

@component function MassDamperSystem(; name)
    pars = @parameters begin
    end

    systems = @named begin
        mass = Mass(; dx = 100, m = 10)
        damper = Damper(; d = 1)
    end

    vars = @variables begin
    end

    equations = Equation[
        connect(mass.flange, damper.flange),
    ]

    return System(equations, t, vars, pars; name, systems)
end

if @isdefined(ModelingToolkit)
    @mtkcompile sys = MassDamperSystem()
    initprob = ModelingToolkit.InitializationProblem(sys, 0.0)
    @test initprob isa NonlinearProblem
    initsol = solve(initprob, reltol = 1.0e-12, abstol = 1.0e-12)
    @test SciMLBase.successful_retcode(initsol)

    allinit = unknowns(sys) .=> initsol[unknowns(sys)]
    prob = ODEProblem(sys, allinit, (0, 0.1))
    sol = solve(prob, Rodas5P())
    # If initialized incorrectly, then it would be InitialFailure
    @test sol.retcode == SciMLBase.ReturnCode.Success

    prob = ODEProblem(sys, [], (0, 0.1))
    sol = solve(prob, Rodas5P())
    @test sol.retcode == SciMLBase.ReturnCode.Success
end

@testset "Ensure non-DAEs throw for missing variables without initsys" begin
    @parameters σ ρ β
    @variables x(t) y(t) z(t)

    eqs = [
        D(D(x)) ~ σ * (y - x),
        D(y) ~ x * (ρ - z) - y,
        D(z) ~ x * y - β * z,
    ]

    @mtkcompile sys = System(eqs, t)

    u0 = [
        y => 0.0,
        z => 0.0,
    ]
    p = [
        σ => 28.0,
        ρ => 10.0,
        β => 8 / 3,
    ]

    tspan = (0.0, 100.0)
    @test_throws "Differential(t, 1)(x(t))" prob = ODEProblem(
        sys, [u0; p], tspan, jac = true
    )
end

# DAE Initialization on ODE with nonlinear system for initial conditions
# https://github.com/SciML/ModelingToolkit.jl/issues/2508
@testset "DAE Initialization on ODE" begin
    function System2(; name)
        vars = @variables begin
            dx(t), [guess = 0]
            ddx(t), [guess = 0]
        end
        eqs = [D(dx) ~ ddx]
        return System(eqs, t, [dx], []; name, observed = [ddx ~ -1 - dx])
    end

    @named sys = System2()
    sys = complete(sys)
    prob = ODEProblem(sys, [sys.dx => 1], (0, 1)) # OK
    prob = ODEProblem(sys, [sys.ddx => -2], (0, 1), guesses = [sys.dx => 1])
    sol = solve(prob, Tsit5())
    @test SciMLBase.successful_retcode(sol)
    @test sol.u[1] == [1.0]
end

@testset "Late binding initialization_eqs" begin
    function System3(; name)
        vars = @variables begin
            dx(t), [guess = 0]
            ddx(t), [guess = 0]
        end
        eqs = [D(dx) ~ ddx]
        initialization_eqs = [
            ddx ~ -2,
        ]
        return System(eqs, t, [dx], []; name, initialization_eqs, observed = [ddx ~ -1 - dx])
    end

    @named sys = System3()
    sys = complete(sys)
    prob = ODEProblem(sys, [], (0, 1), guesses = [sys.dx => 1])
    sol = solve(prob, Tsit5())
    @test SciMLBase.successful_retcode(sol)
    @test sol.u[1] == [1.0]
end

# Steady state initialization
@testset "Steady state initialization" begin
    @parameters σ ρ β
    @variables x(t) y(t) z(t)

    eqs = [
        D(D(x)) ~ σ * (y - x),
        D(y) ~ x * (ρ - z) - y,
        D(z) ~ x * y - β * z,
    ]

    @named sys = System(eqs, t)
    sys = mtkcompile(sys)

    u0 = [
        D(x) => 2.0,
        x => 1.0,
        D(y) => 0.0,
        z => 0.0,
    ]

    p = [
        σ => 28.0,
        ρ => 10.0,
        β => 8 / 3,
    ]

    tspan = (0.0, 0.2)
    prob_mtk = ODEProblem(sys, [u0; p], tspan; missing_guess_value)
    sol = solve(prob_mtk, Tsit5())
    @test sol[x * (ρ - z) - y][1] ≈ 0.0 atol = 1.0e-10

    prob_mtk.ps[Initial(D(y))] = 1.0
    sol = solve(prob_mtk, Tsit5())
    @test sol[x * (ρ - z) - y][1] ≈ 1.0
end

@variables x(t) y(t) z(t)
@parameters α = 1.5 β = 1.0 γ = 3.0 δ = 1.0

eqs = [
    D(x) ~ α * x - β * x * y
    D(y) ~ -γ * y + δ * x * y
]

@named simpsys = System(eqs, t, [x, y], [α, β, γ, δ]; observed = [z ~ x + y])
simpsys = complete(simpsys)
tspan = (0.0, 10.0)

prob = ODEProblem(simpsys, [D(x) => 0.0, y => 0.0], tspan, guesses = [x => 0.0])
sol = solve(prob, Tsit5())
@test sol.u[1] == [0.0, 0.0]

# Initialize with an observed variable
prob = ODEProblem(simpsys, [z => 0.0], tspan, guesses = [x => 2.0, y => 4.0])
sol = solve(prob, Tsit5())
@test sol[z, 1] == 0.0

prob = ODEProblem(simpsys, [z => 1.0, y => 1.0], tspan, guesses = [x => 2.0])
sol = solve(prob, Tsit5())
@test sol[[x, y], 1] ≈ [0.0, 1.0]

@test_warn "underdetermined" prob = ODEProblem(
    simpsys, [], tspan, guesses = [x => 2.0, y => 1.0]
)

@testset "Late Binding initialization_eqs" begin
    # https://github.com/SciML/ModelingToolkit.jl/issues/2787

    @named pend = index_reduced_pend()
    pend = complete(pend)

    prob = ODEProblem(
        pend, [x => 1, g => 1], (0.0, 1.5);
        guesses = [λ => 0, y => 1], initialization_eqs = [y ~ 1], missing_guess_value
    )

    unsimp = generate_initializesystem(pend; op = [x => 1], initialization_eqs = [y ~ 1])
    sys = mtkcompile(unsimp; fully_determined = false)
    @test length(equations(sys)) in (2, 3, 4, 5) # depending on tearing
end

@testset "Extend two systems with initialization equations and guesses" begin
    # https://github.com/SciML/ModelingToolkit.jl/issues/2845
    @variables x(t) y(t)
    @named sysx = System([D(x) ~ 0], t; initialization_eqs = [x ~ 1])
    @named sysy = System([D(y) ~ 0], t; initialization_eqs = [y^2 ~ 2], guesses = [y => 1])
    sys = complete(extend(sysx, sysy))
    @test length(equations(generate_initializesystem(sys))) == 4
    @test length(ModelingToolkitBase.guesses(sys)) == 1
end

if @isdefined(ModelingToolkit)
    # https://github.com/SciML/ModelingToolkit.jl/issues/2873
    @testset "Error on missing guesses" begin
        @variables x(t) y(t)
        @named sys = System([x^2 + y^2 ~ 25, D(x) ~ 1], t)
        ssys = mtkcompile(sys)
        @test_throws ModelingToolkitBase.MissingGuessError ODEProblem(
            ssys, [x => 3], (0, 1),
            missing_guess_value = MissingGuessValue.Error()
        ) # y should have a guess
    end
end

# https://github.com/SciML/ModelingToolkit.jl/issues/3025
@testset "Override initial conditions when setting initial conditions with unknowns(sys) or similar" begin
    @variables x(t) y(t)

    # system 1 should solve to x = 1
    ics1 = [x => 1]
    sys1 = System([D(x) ~ 0], t; initial_conditions = ics1, name = :sys1) |> mtkcompile
    prob1 = ODEProblem(sys1, [], (0.0, 1.0))
    sol1 = solve(prob1, Tsit5())
    @test all(sol1[x] .== 1)

    # system 2 should solve to x = y = 2
    sys2 = extend(
        sys1,
        System([D(y) ~ 0], t; initialization_eqs = [y ~ 2], name = :sys2)
    ) |> mtkcompile
    ics2 = [x => 2]
    prob2 = ODEProblem(sys2, ics2, (0.0, 1.0); fully_determined = true)
    sol2 = solve(prob2, Tsit5(); abstol = 1.0e-6, reltol = 1.0e-6)
    @test SciMLBase.successful_retcode(sol2)
    @test sol2[x] ≈ 2ones(length(sol2.t)) atol = 1.0e-6 rtol = 1.0e-6
    @test sol2[y] ≈ 2ones(length(sol2.t)) atol = 1.0e-6 rtol = 1.0e-6
end

# https://github.com/SciML/ModelingToolkit.jl/issues/3029
@testset "Derivatives in initialization equations" begin
    @variables x(t)
    sys = System(
        [D(D(x)) ~ 0], t; initialization_eqs = [x ~ 0, D(x) ~ 1], name = :sys
    ) |>
        mtkcompile
    @test_nowarn ODEProblem(sys, [], (0.0, 1.0))

    sys = System(
        [D(D(x)) ~ 0], t; initialization_eqs = [x ~ 0], name = :sys
    ) |>
        mtkcompile
    @test_nowarn ODEProblem(sys, [D(x) => 1.0], (0.0, 1.0))
end

@testset "Composite derivative in pendulum initialization" begin
    @named pend = index_reduced_pend(; initialization_eqs = [D((1 + y)^2) ~ 2])
    pend = complete(pend)
    prob = ODEProblem(
        pend, [y => 0.0, g => 1.0], (0.0, 1.0);
        guesses = [x => 0.9, λ => 0.0], missing_guess_value
    )
    initsys = prob.f.initialization_data.initializeprob.f.sys
    @test !any(
        eq -> ModelingToolkitBase.recursive_hasoperator(Differential, eq.lhs) ||
            ModelingToolkitBase.recursive_hasoperator(Differential, eq.rhs),
        Iterators.flatten((equations(initsys), observed(initsys)))
    )
    integ = init(prob, Rodas5P(); abstol = 1.0e-12, reltol = 1.0e-12)
    @test SciMLBase.successful_retcode(SciMLBase.check_error(integ))

    # At y = 0 the unit circle gives x = ±1.
    # The chain rule gives 2(1 + y)y′ = 2, so y′ = 1.
    # Differentiating the circle once gives x′ = 0. Differentiating again
    # gives 0 = x′^2 + y′^2 + x*x″ + y*y″ = 1 + λ on either branch.
    x0, y0 = integ[x], integ[y]
    @test abs(x0) ≈ 1.0
    @test y0 ≈ 0.0 atol = 1.0e-10
    @test 2 * (1 + y0) * integ[D(y)] ≈ 2.0
    @test integ[λ] ≈ -1.0
    @test x0^2 + y0^2 ≈ 1.0
end

@testset "Whole-array derivative in initialization equations" begin
    @variables u(t)[1:2]
    eqs = [0 ~ D(u[i]) + u[i] for i in 1:2]
    sys = complete(System(eqs, t, [u], []; name = :sys, initialization_eqs = [D(u) ~ [1.0, 2.0]]))
    prob = DAEProblem(sys, [], (0.0, 1.0); build_initializeprob = true, guesses = [u => zeros(2)])
    integ = init(prob, DFBDF())
    @test SciMLBase.successful_retcode(SciMLBase.check_error(integ))
    @test integ.du ≈ [1.0, 2.0]
    @test integ[u] ≈ [-1.0, -2.0]
end

# https://github.com/SciML/ModelingToolkit.jl/issues/3049
@testset "Derivatives in initialization guesses" begin
    for sign in [-1.0, +1.0]
        @variables x(t)
        sys = System(
            [D(D(x)) ~ 0], t;
            initialization_eqs = [D(x)^2 ~ 1, x ~ 0], guesses = [D(x) => sign], name = :sys
        ) |> mtkcompile
        prob = ODEProblem(sys, [], (0.0, 1.0))
        sol = solve(prob, Tsit5())
        @test sol(1.0, idxs = sys.x) ≈ sign atol = 1.0e-6 # system with D(x(0)) = ±1 should solve to x(1) = ±1
    end
end

# https://github.com/SciML/ModelingToolkit.jl/issues/2619
@parameters k1 k2 ω
@variables X(t) Y(t)
eqs_1st_order = [
    D(Y) ~ ω - Y,
    Y ~ X + k1 - k2,
]
eqs_2nd_order = [
    D(D(Y)) ~ -2ω * D(Y) - (ω^2) * Y,
    Y ~ X + k1 - k2,
]
@mtkcompile sys_1st_order = System(eqs_1st_order, t)
@mtkcompile sys_2nd_order = System(eqs_2nd_order, t)

u0_1st_order_1 = [X => 1.0, Y => 2.0]
u0_1st_order_2 = [Y => 2.0]
u0_2nd_order_1 = [X => 1.0, Y => 2.0, D(Y) => 0.5]
u0_2nd_order_2 = [Y => 2.0, D(Y) => 0.5]
tspan = (0.0, 10.0)
ps = [ω => 0.5, k1 => 2.0, k2 => 3.0]

oprob_1st_order_1 = ODEProblem(sys_1st_order, [u0_1st_order_1; ps], tspan)
oprob_1st_order_2 = ODEProblem(sys_1st_order, [u0_1st_order_2; ps], tspan; missing_guess_value)
oprob_2nd_order_1 = ODEProblem(sys_2nd_order, [u0_2nd_order_1; ps], tspan) # gives sys_2nd_order
oprob_2nd_order_2 = ODEProblem(sys_2nd_order, [u0_2nd_order_2; ps], tspan; missing_guess_value)

@test solve(oprob_1st_order_1, Rosenbrock23()).retcode ==
    SciMLBase.ReturnCode.InitialFailure
@test solve(oprob_1st_order_2, Rosenbrock23())[Y][1] ≈ 2.0
@test solve(oprob_2nd_order_1, Rosenbrock23()).retcode ==
    SciMLBase.ReturnCode.InitialFailure
sol = solve(oprob_2nd_order_2, Rosenbrock23()) # retcode: Success
@test sol[Y][1] ≈ 2.0
@test sol[D(Y)][1] ≈ 0.5

@testset "Vector in initial conditions" begin
    @variables x(t)[1:5] y(t)[1:5]
    @named sys = System([D(x) ~ x, D(y) ~ y], t; initialization_eqs = [y ~ -x])
    sys = mtkcompile(sys)
    prob = ODEProblem(sys, [sys.x => ones(5)], (0.0, 1.0))
    sol = solve(prob, Tsit5(); abstol = 1.0e-8, reltol = 1.0e-8)
    @test sol(1.0; idxs = sys.x) ≈ fill(exp(1), 5) atol = 1.0e-6
    @test sol(1.0; idxs = sys.y) ≈ fill(-exp(1), 5) atol = 1.0e-6
end

@testset "Initialization of parameters" begin
    @variables _x(..) y(t)
    @parameters p q
    @brownians a b
    x = _x(t)
    sarray_ctor = splat(SVector)
    # `System` constructor creates appropriate type with mtkcompile
    # `Problem` and `alg` create the problem to test and allow calling `init` with
    # the correct solver.
    # `rhss` allows adding terms to the end of equations (only 2 equations allowed) to influence
    # the system type (brownian vars to turn it into an SDE).
    @testset "$Problem with $(SciMLBase.parameterless_type(alg)) and $ctor ctor" for (
            (Problem, alg, rhss), (ctor, expectedT),
        ) in Iterators.product(
            [
                (ODEProblem, Tsit5(), zeros(2)),
                (SDEProblem, ImplicitEM(), [a, b]),
                (DDEProblem, MethodOfSteps(Tsit5()), [_x(t - 0.1), 0.0]),
                # FIXME: Disabled due to failing precompilation
                # (SDDEProblem, ImplicitEM(), [_x(t - 0.1) + a, b]),
            ],
            [(identity, Any), (sarray_ctor, SVector)]
        )
        u0_constructor = p_constructor = ctor
        if ctor !== identity
            Problem = Problem{false}
        end
        browns = alg === ImplicitEM() ? [a, b] : []
        # Simple case
        @named sys = System([D(x) ~ p * x + rhss[1]], t, [x], [p, q], browns; bindings = [p => missing, q => 2p], guesses = [q => 10.0], observed = [y ~ q * x])
        if alg === ImplicitEM()
            tmp = mtkcompile(sys)
            neqs = ModelingToolkitBase.get_noise_eqs(tmp)
            @reset sys.noise_eqs = neqs
            @reset sys.brownians = typeof(x)[]
            @reset sys.eqs = [D(x) ~ p * x + rhss[1] - neqs[1, 1] * a]
        end
        sys = complete(sys)
        prob = Problem(
            sys, [x => 1.0, y => 1.0], (0.0, 1.0);
            u0_constructor, p_constructor, missing_guess_value
        )
        integ = init(prob, alg; abstol = 1.0e-6, reltol = 1.0e-6)
        @test integ.ps[p] ≈ 0.5 atol = 1.0e-6
        @test integ.ps[q] ≈ 1.0 atol = 1.0e-6
        @test state_values(integ) isa expectedT
        @test parameter_values(integ).tunable isa expectedT

        # Specify `p`, solve for `y`
        prob = Problem(
            sys, [x => 1.0, p => 1.0], (0.0, 1.0);
            u0_constructor, p_constructor, missing_guess_value
        )
        integ = init(prob, alg; abstol = 1.0e-6, reltol = 1.0e-6)
        @test integ.ps[p] ≈ 1.0
        @test integ.ps[q] ≈ 2.0
        @test integ[y] ≈ 2.0
        @test state_values(integ) isa expectedT
        @test parameter_values(integ).tunable isa expectedT

        # Solve for either
        @mtkcompile sys = System(
            [D(x) ~ p * x + rhss[1], D(y) ~ q * y + rhss[2]], t;
            bindings = [p => missing, q => missing],
            initialization_eqs = [p ~ 3 * q^2], guesses = [q => 10.0, p => 1.0]
        )
        # Specify `p`
        prob = Problem(
            sys, [x => 1.0, y => 1.0, p => 12.0], (0.0, 1.0);
            u0_constructor, p_constructor, missing_guess_value
        )
        if !@isdefined(ModelingToolkit)
            @test prob.f.initialization_data.initializeprob[q] ≈ 10.0 atol = 1.0e-10
        end
        integ = init(prob, alg; abstol = 1.0e-6, reltol = 1.0e-6)
        @test integ.ps[p] ≈ 12.0 atol = 1.0e-6
        @test integ.ps[q] ≈ 2.0 atol = 1.0e-6
        @test state_values(integ) isa expectedT
        @test parameter_values(integ).tunable isa expectedT

        # Specify `q`
        prob = Problem(
            sys, [x => 1.0, y => 1.0, q => 3.0], (0.0, 1.0);
            u0_constructor, p_constructor
        )
        # Specify `initializealg` because the default for OOP form is SimpleTrustRegion which
        # doesn't converge with the un-torn system in MTKBase.
        integ = init(
            prob, alg; abstol = 1.0e-6, reltol = 1.0e-6,
            initializealg = SciMLBase.OverrideInit(; nlsolve = NewtonRaphson())
        )
        @test integ.ps[p] ≈ 27.0 atol = 1.0e-6
        @test integ.ps[q] ≈ 3.0
        @test state_values(integ) isa expectedT
        @test parameter_values(integ).tunable isa expectedT

        if !(expectedT === SVector)
            # Mutation
            prob.ps[Initial(q)] = 2.0
            integ = init(prob, alg; abstol = 1.0e-6, reltol = 1.0e-6)
            @test integ.ps[p] ≈ 12.0 atol = 1.0e-6
            @test integ.ps[q] ≈ 2.0
            @test state_values(integ) isa expectedT
            @test parameter_values(integ).tunable isa expectedT
        end

        # Make parameter solvable in `ODEProblem` ctor
        @named sys = System(
            [D(x) ~ p * x + rhss[1]], t, [x], [p, q], browns;
            guesses = [y => 1.0, p => 1.0, q => 1.0], observed = [y ~ q * x + p]
        )
        if alg === ImplicitEM()
            tmp = mtkcompile(sys)
            neqs = ModelingToolkitBase.get_noise_eqs(tmp)
            @reset sys.noise_eqs = neqs
            @reset sys.brownians = typeof(x)[]
            @reset sys.eqs = [D(x) ~ p * x + rhss[1] - neqs[1, 1] * a]
        end
        sys = complete(sys)
        prob = Problem(
            sys, [x => 2.0, y => 4.0, p => 1.0, q => missing], (0.0, 1.0);
            u0_constructor, p_constructor, missing_guess_value
        )
        integ = init(prob, alg; abstol = 1.0e-6, reltol = 1.0e-6)
        @test integ.ps[p] ≈ 1.0
        @test integ.ps[q] ≈ 1.5
        @test state_values(integ) isa expectedT
        @test parameter_values(integ).tunable isa expectedT
    end

    if @isdefined(ModelingToolkit)
        @testset "Null system" begin
            @variables x(t) y(t) s(t)
            @parameters x0 y0
            @mtkcompile sys = System([x ~ x0, y ~ y0, s ~ x + y], t; guesses = [y0 => 0.0])
            prob = ODEProblem(sys, [s => 1.0, x0 => 0.3, y0 => missing], (0.0, 1.0))
            # trivial initialization run immediately
            @test prob.ps[y0] ≈ 0.7
            @test init(prob, Tsit5()).ps[y0] ≈ 0.7
            @test solve(prob, Tsit5()).ps[y0] ≈ 0.7
        end

        using ModelingToolkitStandardLibrary.Mechanical.TranslationalModelica: Fixed, Mass,
            Spring, Force,
            Damper
        using ModelingToolkitStandardLibrary.Mechanical: TranslationalModelica as TM
        using ModelingToolkitStandardLibrary.Blocks: Constant

        @named mass = TM.Mass(; m = 1.0, s = 1.0, v = 0.0, a = 0.0)
        @named fixed = Fixed(; s0 = 0.0)
        @named spring = Spring(; c = 2.0, s_rel0 = nothing)
        @named gravity = Force()
        @named constant = Constant(; k = 9.81)
        @named damper = TM.Damper(; d = 0.1)
        @mtkcompile sys = System(
            [
                connect(fixed.flange, spring.flange_a), connect(spring.flange_b, mass.flange_a),
                connect(mass.flange_a, gravity.flange), connect(constant.output, gravity.f),
                connect(fixed.flange, damper.flange_a), connect(damper.flange_b, mass.flange_a),
            ],
            t;
            systems = [fixed, spring, mass, gravity, constant, damper],
            guesses = [spring.s_rel0 => 1.0]
        )
        prob = ODEProblem(sys, [spring.s_rel0 => missing], (0.0, 1.0))
        # trivial initialization run immediately
        @test prob.ps[spring.s_rel0] ≈ -3.905
        @test init(prob, Tsit5()).ps[spring.s_rel0] ≈ -3.905
        @test solve(prob, Tsit5()).ps[spring.s_rel0] ≈ -3.905
    end
end

@testset "NonlinearSystem initialization" begin
    nl_algs = [
        FastShortcutNonlinearPolyalg(), NewtonRaphson(),
        Klement(), SimpleNewtonRaphson(), DFSane(),
    ]
    nlls_algs = [FastShortcutNLLSPolyalg(), LevenbergMarquardt(), SimpleGaussNewton()]

    @testset "No initialization for variables" begin
        @variables x = 1.0
        @parameters p = 10.0

        eqs = [
            0 ~ x^2 + 2p * x + 3p,
        ]
        @mtkcompile ns = System(eqs, [x], [p])

        prob = NonlinearProblem(ns, [])
        @test prob.f.initialization_data.update_initializeprob! === nothing
        @test prob.f.initialization_data.initializeprobmap === nothing
        @test prob.f.initialization_data.initializeprobpmap === nothing
        @testset "$alg" for alg in nl_algs
            if !@isdefined(ModelingToolkit) && (alg == Klement() || alg == DFSane())
                continue
            end
            @test SciMLBase.successful_retcode(solve(prob, alg))
        end

        prob = NonlinearLeastSquaresProblem(ns, [])
        @test prob.f.initialization_data.update_initializeprob! === nothing
        @test prob.f.initialization_data.initializeprobmap === nothing
        @test prob.f.initialization_data.initializeprobpmap === nothing
        @testset "$alg" for alg in nlls_algs
            @test SciMLBase.successful_retcode(solve(prob, alg))
        end
    end

    prob_alg_combinations = zip(
        [NonlinearProblem, NonlinearLeastSquaresProblem], [nl_algs, nlls_algs]
    )
    sarray_ctor = splat(SVector)
    @testset "Parameter initialization with ctor $ctor" for (ctor, expectedT) in [
            (identity, Any),
            (sarray_ctor, SVector),
        ]
        u0_constructor = p_constructor = ctor
        function test_parameter(prob, alg, param, val)
            if prob.u0 !== nothing
                @test prob.u0 isa expectedT
            end
            @test prob.p.tunable isa expectedT
            integ = init(prob, alg)
            @test integ.ps[param] ≈ val rtol = 1.0e-5
            # some algorithms are a little temperamental
            sol = solve(prob, alg)
            @test sol.ps[param] ≈ val rtol = 1.0e-5 broken = (alg === SimpleNewtonRaphson())
            @test SciMLBase.successful_retcode(sol)
        end

        @parameters p = 2.0 q = missing [guess = 1.0] c = 1.0
        @variables x = 1.0 z = 3.0

        # eqs = [0 ~ p * (y - x),
        #     0 ~ x * (q - z) - y,
        #     0 ~ x * y - c * z]
        # specifically written this way due to
        # https://github.com/SciML/NonlinearSolve.jl/issues/586
        eqs = [
            0 ~ -c * z + (q - z) * (x^2)
            0 ~ p * (-x + (q - z) * x)
        ]
        @named sys = System(eqs, [z, x], [c, p, q]; initialization_eqs = [p^2 + q^2 + 2p * q ~ 0])
        sys = complete(sys)
        # @mtkcompile sys = NonlinearSystem(
        #     [p * x^2 + q * y^3 ~ 0, x - q ~ 0]; defaults = [q => missing],
        #     guesses = [q => 1.0], initialization_eqs = [p^2 + q^2 + 2p * q ~ 0])

        for (probT, algs) in prob_alg_combinations
            if ctor != identity
                probT = probT{false}
            end
            prob = probT(sys, []; u0_constructor, p_constructor)
            @test prob.f.initialization_data !== nothing
            @test prob.f.initialization_data.initializeprobmap === nothing
            for alg in algs
                test_parameter(prob, alg, q, -2.0)
            end

            # `update_initializeprob!` works
            prob = remake(prob; p = setp_oop(prob, p)(prob, -2.0))
            for alg in algs
                test_parameter(prob, alg, q, 2.0)
            end
            prob = remake(prob; p = setp_oop(prob, p)(prob, 2.0))

            # `remake` works
            prob2 = remake(prob; p = [p => -2.0])
            @test prob2.f.initialization_data !== nothing
            @test prob2.f.initialization_data.initializeprobmap === nothing
            for alg in algs
                test_parameter(prob2, alg, q, 2.0)
            end

            # changing types works
            ps = parameter_values(prob)
            newps = SciMLStructures.replace(Tunable(), ps, DualT{Float64}.(ps.tunable))
            prob3 = remake(prob; p = newps)
            @test prob3.f.initialization_data !== nothing
            @test eltype(state_values(prob3.f.initialization_data.initializeprob)) <:
            ForwardDiff.Dual
            @test eltype(prob3.f.initialization_data.initializeprob.p.tunable) <:
            ForwardDiff.Dual
        end
    end
end

@testset "Update initializeprob parameters" begin
    @variables _x(..) y(t)
    @parameters p q
    @brownians a b
    x = _x(t)

    @testset "$Problem with $(SciMLBase.parameterless_type(typeof(alg)))" for (
            Problem, alg, rhss,
        ) in [
            (ODEProblem, Tsit5(), zeros(2)),
            (SDEProblem, ImplicitEM(), [a, b]),
            (DDEProblem, MethodOfSteps(Tsit5()), [_x(t - 0.1), 0.0]),
            # FIXME: Disabled due to failing precompilation
            # (SDDEProblem, ImplicitEM(), [_x(t - 0.1) + a, b]),
        ]
        browns = alg === ImplicitEM() ? [a, b] : []
        @named sys = System(
            [D(x) ~ x + rhss[1]], t, [x], [p], browns; guesses = [x => 0.0, p => 0.0], observed = [y ~ p - x]
        )
        if alg === ImplicitEM()
            tmp = mtkcompile(sys)
            neqs = ModelingToolkitBase.get_noise_eqs(tmp)
            @reset sys.noise_eqs = neqs
            @reset sys.brownians = typeof(x)[]
            @reset sys.eqs = [D(x) ~ p * x + rhss[1] - neqs[1, 1] * a]
        end
        sys = complete(sys)
        prob = Problem(sys, [y => 1.0, p => 3.0], (0.0, 1.0))
        @test prob.f.initialization_data.initializeprob.ps[p] ≈ 3.0
        @test init(prob, alg; abstol = 1.0e-6, reltol = 1.0e-6)[x] ≈ 2.0 atol = 1.0e-6
        prob.ps[p] = 2.0
        @test prob.f.initialization_data.initializeprob.ps[p] ≈ 3.0
        @test init(prob, alg; abstol = 1.0e-6, reltol = 1.0e-6)[x] ≈ 1.0 atol = 1.0e-6
    end
end

@testset "Re-creating initialization problem on remake" begin
    @variables _x(..) y(t)
    @parameters p q
    @brownians a b
    x = _x(t)

    @testset "$Problem with $(SciMLBase.parameterless_type(typeof(alg)))" for (
            Problem, alg, rhss,
        ) in [
            (ODEProblem, Tsit5(), zeros(2)),
            (SDEProblem, ImplicitEM(), [a, b]),
            (DDEProblem, MethodOfSteps(Tsit5()), [_x(t - 0.1), 0.0]),
            # FIXME: Disabled due to failing precompilation
            # (SDDEProblem, ImplicitEM(), [_x(t - 0.1) + a, b]),
        ]
        browns = alg === ImplicitEM() ? [a, b] : []
        @named sys = System(
            [D(x) ~ x + rhss[1]], t, [x], [p], browns; bindings = [p => missing], guesses = [
                x => 0.0, p => 0.0,
            ], observed = [y ~ p - x]
        )
        if alg === ImplicitEM()
            tmp = mtkcompile(sys)
            neqs = ModelingToolkitBase.get_noise_eqs(tmp)
            @reset sys.noise_eqs = neqs
            @reset sys.brownians = typeof(x)[]
            @reset sys.eqs = [D(x) ~ p * x + rhss[1] - neqs[1, 1] * a]
        end
        sys = complete(sys)
        prob = Problem(sys, [x => 1.0, y => 1.0], (0.0, 1.0))
        @test init(prob, alg; abstol = 1.0e-6, reltol = 1.0e-6).ps[p] ≈ 2.0 atol = 1.0e-4
        # nonsensical value for y just to test that equations work
        prob2 = remake(prob; u0 = [x => 1.0, y => 2x + exp(x)])
        @test init(prob2, alg; abstol = 1.0e-6, reltol = 1.0e-6).ps[p] ≈ 3 + exp(1) atol = 1.0e-4
        # solve for `x` given `p` and `y`
        prob3 = remake(prob; u0 = [x => nothing, y => 1.0], p = [p => 2x + exp(y)])
        # Allow platform-level variation at the requested 1e-6 solver tolerance.
        @test init(prob3, alg; abstol = 1.0e-6, reltol = 1.0e-6)[x] ≈ 1 - exp(1) atol = 2.0e-6
        @test_logs (:warn, r"overdetermined") remake(
            prob; u0 = [x => 1.0, y => 2.0], p = [p => 4.0]
        )
        prob4 = remake(prob; u0 = [x => 1.0, y => 2.0], p = [p => 4.0])
        @test solve(prob4, alg).retcode == ReturnCode.InitialFailure
        prob5 = remake(prob)
        @test init(prob, alg; abstol = 1.0e-6, reltol = 1.0e-6).ps[p] ≈ 2.0 atol = 1.0e-4
    end
end

@testset "`remake` changes initialization problem types" begin
    @variables _x(..) y(t) z(t)
    @parameters p q
    @brownians a
    x = _x(t)

    @testset "$Problem with $(SciMLBase.parameterless_type(typeof(alg)))" for (
            Problem, alg, rhss,
        ) in [
            (ODEProblem, Tsit5(), 0),
            (SDEProblem, ImplicitEM(), a),
            (DDEProblem, MethodOfSteps(Tsit5()), _x(t - 0.1)),
            # FIXME: Disabled due to failing precompilation
            # (SDDEProblem, ImplicitEM(), _x(t - 0.1) + a),
        ]
        alge_eqs = [y^2 * q + q^2 * x ~ 0, z * p - p^2 * x * z ~ 0]

        @mtkcompile sys = System(
            [D(x) ~ x * p + y^2 * q + rhss; alge_eqs],
            t; guesses = [x => 0.0, y => 0.0, z => 0.0, p => 0.0, q => 0.0]
        )
        prob = Problem(sys, [x => 1.0, p => 1.0, q => missing], (0.0, 1.0))
        # This `remake` is necessary because as of https://github.com/SciML/ModelingToolkit.jl/pull/4305/
        # we don't call `remake_initialization_data` in the problem constructor. The only
        # difference this makes is that `remake_initialization_data` would have taken
        # some dummy derivative guesses from the `ODEProblem`, but this is not crucial behavior.
        # This `remake` only serves to make the test labeled with a `remake_fixes` comment
        # pass. This test group really only cares about the types being correct. This is only
        # required for MTKBase since MTK eliminates the derivative as an observed.
        if !@isdefined(ModelingToolkit)
            prob = remake(prob; p = prob.p)
        end
        @test is_variable(prob.f.initialization_data.initializeprob, q)
        ps = prob.p
        newps = SciMLStructures.replace(Tunable(), ps, DualT{Float64}.(ps.tunable))
        prob2 = remake(prob; p = newps)
        @test eltype(state_values(prob2.f.initialization_data.initializeprob)) <:
        ForwardDiff.Dual
        @test eltype(prob2.f.initialization_data.initializeprob.p.tunable) <:
        ForwardDiff.Dual
        # remake_fixes:
        @test state_values(prob2.f.initialization_data.initializeprob) ≈
            state_values(prob.f.initialization_data.initializeprob)

        prob2 = remake(prob; u0 = DualT{Float64}.(prob.u0))
        @test eltype(state_values(prob2.f.initialization_data.initializeprob)) <:
        ForwardDiff.Dual
        @test eltype(prob2.f.initialization_data.initializeprob.p.tunable) <:
        ForwardDiff.Dual
        @test state_values(prob2.f.initialization_data.initializeprob) ≈
            state_values(prob.f.initialization_data.initializeprob)

        prob2 = remake(prob; u0 = DualT{Float64}.(prob.u0), p = newps)
        @test eltype(state_values(prob2.f.initialization_data.initializeprob)) <:
        ForwardDiff.Dual
        @test eltype(prob2.f.initialization_data.initializeprob.p.tunable) <:
        ForwardDiff.Dual
        @test state_values(prob2.f.initialization_data.initializeprob) ≈
            state_values(prob.f.initialization_data.initializeprob)

        prob2 = remake(
            prob; u0 = [x => DualT{Float64}(1.0)],
            p = [p => DualT{Float64}(1.0), q => missing]
        )
        @test eltype(state_values(prob2.f.initialization_data.initializeprob)) <:
        ForwardDiff.Dual
        @test eltype(prob2.f.initialization_data.initializeprob.p.tunable) <:
        ForwardDiff.Dual
        @test state_values(prob2.f.initialization_data.initializeprob) ≈
            state_values(prob.f.initialization_data.initializeprob)
        @test eltype(prob2.p.initials) <: ForwardDiff.Dual
    end
end

@testset "`remake` preserves old u0map and pmap" begin
    @variables _x(..) y(t)
    @parameters p
    @brownians a
    x = _x(t)

    @testset "$Problem with $(SciMLBase.parameterless_type(typeof(alg)))" for (
            Problem, alg, rhss,
        ) in [
            (ODEProblem, Tsit5(), 0),
            (SDEProblem, ImplicitEM(), a),
            (DDEProblem, MethodOfSteps(Tsit5()), _x(t - 0.1)),
            # FIXME: Disabled due to failing precompilation
            # (SDDEProblem, ImplicitEM(), _x(t - 0.1) + a),
        ]
        alge_eqs = [y^2 + 4y * p^2 ~ x^3]
        @mtkcompile sys = System(
            [D(x) ~ x + p * y^2 + rhss; alge_eqs], t; guesses = [
                y => 1.0, p => 1.0,
            ]
        )
        prob = Problem(sys, [x => 1.0, p => 1.0], (0.0, 1.0))
        @test is_variable(prob.f.initialization_data.initializeprob, y)
        prob2 = @test_nowarn remake(prob; p = [p => 3.0]) # ensure no over/under-determined warning
        @test is_variable(prob.f.initialization_data.initializeprob, y)

        prob = Problem(sys, [y => 1.0, x => 2.0, p => missing], (0.0, 1.0))
        @test is_variable(prob.f.initialization_data.initializeprob, p)
        prob2 = @test_nowarn remake(prob; u0 = [y => 0.5])
        @test is_variable(prob.f.initialization_data.initializeprob, p)
    end
end

struct Multiplier{T}
    a::T
    b::T
end

function (m::Multiplier)(x, y)
    return m.a * x + m.b * y
end

@register_symbolic Multiplier(x::Real, y::Real)::SU.FnType{Tuple{Real, Real}, Real, Nothing}

@testset "Nonnumeric bound parameters are retained" begin
    @variables x(t) y(t)
    @parameters foo(::Real, ::Real) p
    @mtkcompile sys = System(
        [D(x) ~ t + p, 0 ~ foo(x, y)], t; bindings = [foo => Multiplier(p, 2p)],
        guesses = [y => -1.0]
    )
    prob = ODEProblem(sys, [x => 1.0, p => 1.0], (0.0, 1.0))
    integ = init(prob, Rosenbrock23())
    @test integ[y] ≈ -0.5
end

@testset "Create initializeprob when unknown has dependent value" begin
    @variables x(t) y(t)
    @mtkcompile sys = System([D(x) ~ x, D(y) ~ t * y], t; bindings = [x => 2y])
    prob = ODEProblem(sys, [y => 1.0], (0.0, 1.0))
    @test prob.f.initializeprob !== nothing
    integ = init(prob)
    @test integ[x] ≈ 2.0

    @variables x(t)[1:2] y(t)
    @mtkcompile sys = System([D(x) ~ x, D(y) ~ t], t; bindings = [x => [y, 3.0]])
    prob = ODEProblem(sys, [y => 1.0], (0.0, 1.0))
    @test prob.f.initializeprob !== nothing
    integ = init(prob)
    @test integ[x] ≈ [1.0, 3.0]
end

@testset "units" begin
    t = ModelingToolkitBase.t
    D = ModelingToolkitBase.D
    @parameters g [unit = u"m/s^2"] L = 1 [unit = u"m^2"]
    @variables x(t) [unit = u"m"] y(t) [unit = u"m" state_priority = 10] λ(t) [unit = u"s^-2"]
    @variables xˍt(t) [unit = u"m/s"] yˍt(t) [unit = u"m/s"]
    eqs = [
        L ~ y^2 + x^2
        D(y) ~ yˍt
        yˍt * y ~ xˍt * x
        D(yˍt) ~ -g + y * λ
        yˍt^2 ~ -xˍt^2 - x * λ * x - y * (-g + y * λ)
    ]
    @named sys = System(eqs, t, [xˍt, y, x, yˍt, λ], [g, L])
    sys = mtkcompile(sys)

    prob = ODEProblem(
        pend, [x => 1, y => 0, g => 1], (0.0, 1.5);
        guesses = [x => 1.0, y => 1.0, λ => 1.0], missing_guess_value
    )
    sol = solve(prob, FBDF())
    @test SciMLBase.successful_retcode(sol)

    prob2 = remake(prob, u0 = [x => 0.5, y => sqrt(3) / 2])
    sol2 = solve(prob2, FBDF())
    @test SciMLBase.successful_retcode(sol2)
end

if @isdefined(ModelingToolkit)
    @testset "Issue#3205" begin
        using ModelingToolkitStandardLibrary.Electrical
        import ModelingToolkitStandardLibrary.Mechanical.Rotational as MR
        using ModelingToolkitStandardLibrary.Blocks
        using SciMLBase

        function dc_motor(R1 = 0.5)
            R = R1 # [Ohm] armature resistance
            L = 4.5e-3 # [H] armature inductance
            k = 0.5 # [N.m/A] motor constant
            J = 0.02 # [kg.m²] inertia
            f = 0.01 # [N.m.s/rad] friction factor
            tau_L_step = -0.3 # [N.m] amplitude of the load torque step

            @named ground = Ground()
            @named source = Voltage()
            @named ref = Blocks.Step(height = 0.2, start_time = 0)
            @named pi_controller = Blocks.LimPI(k = 1.1, T = 0.035, u_max = 10, Ta = 0.035)
            @named feedback = Blocks.Feedback()
            @named R1 = Resistor(R = R)
            @named L1 = Inductor(L = L)
            @named emf = EMF(k = k)
            @named fixed = MR.Fixed()
            @named load = MR.Torque()
            @named load_step = Blocks.Step(height = tau_L_step, start_time = 3)
            @named inertia = MR.Inertia(J = J)
            @named friction = MR.Damper(d = f)
            @named speed_sensor = MR.SpeedSensor()

            connections = [
                connect(fixed.flange, emf.support, friction.flange_b)
                connect(emf.flange, friction.flange_a, inertia.flange_a)
                connect(inertia.flange_b, load.flange)
                connect(inertia.flange_b, speed_sensor.flange)
                connect(load_step.output, load.tau)
                connect(ref.output, feedback.input1)
                connect(speed_sensor.w, :y, feedback.input2)
                connect(feedback.output, pi_controller.err_input)
                connect(pi_controller.ctr_output, :u, source.V)
                connect(source.p, R1.p)
                connect(R1.n, L1.p)
                connect(L1.n, emf.p)
                connect(emf.n, source.n, ground.g)
            ]

            @named model = System(
                connections, t,
                systems = [
                    ground,
                    ref,
                    pi_controller,
                    feedback,
                    source,
                    R1,
                    L1,
                    emf,
                    fixed,
                    load,
                    load_step,
                    inertia,
                    friction,
                    speed_sensor,
                ]
            )
        end

        model = dc_motor()
        sys = mtkcompile(model)

        prob = ODEProblem(sys, [sys.L1.i => 0.0, sys.emf.flange.phi => 0.0], (0, 6.0))

        @test_nowarn remake(prob, p = prob.p)
    end
end

if @isdefined(ModelingToolkit)
    @testset "Singular initialization prints a warning" begin
        @parameters g
        @variables x(t) y(t) [state_priority = 10] λ(t)
        eqs = [
            D(D(x)) ~ λ * x
            D(D(y)) ~ λ * y - g
            x^2 + y^2 ~ 1
        ]
        @mtkcompile pend = System(eqs, t)
        @test_warn ["structurally singular", "initialization", "Guess", "heuristic"] ODEProblem(
            pend, [x => 1, y => 0, g => 1], (0.0, 1.5), guesses = [λ => 1]
        )
    end
end

@testset "DAEProblem initialization" begin
    @variables x(t) [guess = 1.0] y(t) [guess = 1.0]
    @parameters p = missing [guess = 1.0] q = missing [guess = 1.0]
    @mtkcompile sys = System(
        [D(x) ~ p * y + q, x^3 + y^3 ~ 5], t; initialization_eqs = [p^2 + q^3 ~ 3]
    )

    # FIXME: solve for du0
    prob = DAEProblem(
        sys, [D(x) => cbrt(4) + cbrt(2), D(y) => -1 / cbrt(4), x => 1.0, p => 1.0], (
            0.0, 1.0,
        )
    )

    integ = init(prob, DImplicitEuler())
    @test integ[x] ≈ 1.0
    @test integ[y] ≈ cbrt(4) rtol = 1.0e-6
    @test integ.ps[p] ≈ 1.0
    @test integ.ps[q] ≈ cbrt(2) rtol = 1.0e-6
end

@testset "Guesses provided to `ODEProblem` are used in `remake`" begin
    @variables x(t) y(t)
    @parameters p q = missing
    @mtkcompile sys = System([D(x) ~ x * p + q, x^3 + y^3 ~ 3], t; initial_conditions = [y => 2x], initialization_eqs = [q ~ 3x])
    prob = ODEProblem(
        sys, [p => 1.0], (0.0, 1.0); guesses = [x => 1.0, y => 2.0, q => 1.0]
    )
    @test prob[x] == 1.0
    @test prob[y] == 2.0
    @test prob.ps[p] == 1.0
    @test prob.ps[q] == (@isdefined(ModelingToolkit) ? 3.0 : 1.0)
    integ = init(prob)
    @test integ[x] ≈ 1 / cbrt(3) atol = 1.0e-6
    @test integ[y] ≈ 2 / cbrt(3) atol = 1.0e-6
    @test integ.ps[p] == 1.0
    @test integ.ps[q] ≈ 3 / cbrt(3) atol = 1.0e-5
    prob2 = remake(prob; u0 = [y => 3x])
    integ2 = init(prob2)
    @test integ2[x] ≈ cbrt(3 / 28) atol = 1.0e-5
    @test integ2[y] ≈ 3cbrt(3 / 28) atol = 1.0e-5
    @test integ2.ps[p] == 1.0
    @test integ2.ps[q] ≈ 3cbrt(3 / 28) atol = 1.0e-5
end

function test_dummy_initialization_equation(prob, var)
    initsys = prob.f.initialization_data.initializeprob.f.sys
    @test isempty(equations(initsys))
    idx = findfirst(eq -> isequal(var, eq.lhs), observed(initsys))
    return @test idx !== nothing && is_parameter(initsys, observed(initsys)[idx].rhs)
end

if @isdefined(ModelingToolkit)
    @testset "Remake problem with no initializeprob" begin
        @variables x(t) [guess = 1.0] y(t) [guess = 1.0]
        @parameters p [guess = 1.0] q [guess = 1.0]
        @mtkcompile sys = System(
            [D(x) ~ p * x + q * y, y ~ 2x], t; bindings = [q => 2p]
        )
        prob = ODEProblem(sys, [x => 1.0, p => 1.0], (0.0, 1.0))
        test_dummy_initialization_equation(prob, x)
        prob2 = remake(prob; u0 = [x => 2.0])
        @test prob2[x] == 2.0
        test_dummy_initialization_equation(prob2, x)
        # otherwise we have `x ~ 2, y ~ 2` which is unsatisfiable
        prob3 = remake(prob; u0 = [x => nothing, y => 2.0])
        @test prob3.f.initialization_data !== nothing
        @test init(prob3)[x] ≈ 1.0
        prob4 = remake(prob; p = [p => 1.0])
        test_dummy_initialization_equation(prob4, x)
    end

    @testset "Variables provided as symbols" begin
        @variables x(t) [guess = 1.0] y(t) [guess = 1.0]
        @parameters p [guess = 1.0] q [guess = 1.0]
        @mtkcompile sys = System(
            [D(x) ~ p * x + q * y, y ~ 2x], t; bindings = [q => 2p]
        )
        prob = ODEProblem(sys, [:x => 1.0, p => 1.0], (0.0, 1.0))
        test_dummy_initialization_equation(prob, x)
        prob2 = remake(prob; u0 = [:x => 2.0])
        test_dummy_initialization_equation(prob2, x)
        prob3 = remake(prob; u0 = [:y => 1.0, :x => nothing])
        @test init(prob3)[x] ≈ 0.5
        @test SciMLBase.successful_retcode(solve(prob3))
    end
end

@testset "Issue#3246: type promotion with parameter dependent initialization_eqs" begin
    @variables x(t) = 1 y(t)
    @parameters a = 1
    @named sys = System([D(x) ~ 0, D(y) ~ x + a], t; initialization_eqs = [y ~ a])

    ssys = mtkcompile(sys)
    prob = ODEProblem(ssys, [], (0, 1))

    @test SciMLBase.successful_retcode(solve(prob))

    seta = setsym_oop(prob, [a])
    (newu0, newp) = seta(prob, ForwardDiff.Dual{ForwardDiff.Tag{:tag, Float64}}.([1.0], 0))
    newprob = remake(prob, u0 = newu0, p = newp)

    @test SciMLBase.successful_retcode(solve(newprob))
end

@testset "Remake with a parameter vector preserves structured parameters" begin
    @variables remake_x(t) = 1.0
    @parameters remake_a = 1.0
    @named remake_sys = System([D(remake_x) ~ remake_a * remake_x], t)
    remake_sys = complete(remake_sys)

    prob = ODEProblem(remake_sys, [], (0.0, 1.0))
    remade = remake(prob; p = [2.0])

    @test remade.ps[remake_a] == 2.0
    @test remade.ps[Initial(remake_x)] == 1.0
end

@testset "Issue#3295: Incomplete initialization of pure-ODE systems" begin
    @variables X(t) Y(t)
    @parameters p d
    eqs = [
        D(X) ~ p - d * X,
        D(Y) ~ p - d * Y,
    ]
    @mtkcompile osys = System(eqs, t)

    # Make problem.
    u0_vals = [X => 4, Y => 5.0]
    tspan = (0.0, 10.0)
    p_vals = [p => 1.0, d => 0.1]
    oprob = ODEProblem(osys, [u0_vals; p_vals], tspan)
    integ = init(oprob)
    @test integ[X] ≈ 4.0
    @test integ[Y] ≈ 5.0
    # Attempt to `remake`.
    rp = remake(oprob; u0 = [Y => 7])
    integ = init(rp)
    @test integ[X] ≈ 4.0
    @test integ[Y] ≈ 7.0
end

@testset "Issue#3297: `generate_initializesystem(::JumpSystem)`" begin
    @parameters β γ S0
    @variables S(t) = S0 I(t) R(t)
    rate₁ = β * S * I
    affect₁ = [S ~ Pre(S) - 1, I ~ Pre(I) + 1]
    rate₂ = γ * I
    affect₂ = [I ~ Pre(I) - 1, R ~ Pre(R) + 1]
    j₁ = ConstantRateJump(rate₁, affect₁)
    j₂ = ConstantRateJump(rate₂, affect₂)
    j₃ = SymbolicMassActionJump(2 * β + γ, [R => 1], [S => 1, R => -1])
    @mtkcompile js = JumpSystem([j₁, j₂, j₃], t, [S, I, R], [β, γ, S0])

    u0s = [I => 1, R => 0]
    ps = [S0 => 999, β => 0.01, γ => 0.001]

    jprob = JumpProblem(js, [u0s; ps], (0.0, 10.0))
    sol = solve(jprob, SSAStepper())
    @test sol[S, 1] ≈ 999
    @test SciMLBase.successful_retcode(sol)
end

@testset "Issue#3318: Mutating `Initial` parameters works" begin
    @variables x(t) y(t)[1:2] [guess = ones(2)]
    @parameters p[1:2, 1:2]
    @mtkcompile sys = System(
        [D(x) ~ x, D(y) ~ p * y], t; initialization_eqs = [x^2 + y[1]^2 + y[2]^2 ~ 4]
    )
    prob = ODEProblem(
        sys, [x => 1.0, y[1] => 1, p => 2ones(2, 2)], (0.0, 1.0);
        guesses = [y[2] => 2.0], missing_guess_value
    )
    integ = init(prob, Tsit5(); abstol = 1.0e-6, reltol = 1.0e-6)
    @test integ[x] ≈ 1.0 atol = 1.0e-6
    @test abs.(integ[y]) ≈ [1.0, sqrt(2.0)] atol = 1.0e-6
    prob.ps[Initial(x)] = 0.5
    integ = init(prob, Tsit5(); abstol = 1.0e-6, reltol = 1.0e-6)
    @test integ[x] ≈ 0.5
    @test abs.(integ[y]) ≈ [1.0, sqrt(2.75)] atol = 1.0e-6
    prob.ps[Initial(y[1])] = 0.5
    integ = init(prob, Tsit5(); abstol = 1.0e-6, reltol = 1.0e-6)
    @test integ[x] ≈ 0.5
    @test abs.(integ[y]) ≈ [0.5, sqrt(3.5)] atol = 1.0e-6
end

@testset "Issue#3342" begin
    @variables x(t) y(t)
    stop!(mod, obs, ctx, integrator) = (terminate!(integrator); return (;))
    @named sys = System(
        [
            D(x) ~ 1.0
            D(y) ~ 1.0
        ], t; initialization_eqs = [
            y ~ 0.0,
        ],
        continuous_events = [
            [y ~ 0.5] => (; f = stop!),
        ]
    )
    sys = mtkcompile(sys)
    prob0 = ODEProblem(sys, [x => NaN], (0.0, 1.0))

    # final_x(x0) is equivalent to x0 + 0.5
    function final_x(x0)
        prob = remake(prob0; u0 = [x => x0])
        sol = solve(prob)
        return sol[x][end]
    end
    @test final_x(0.3) ≈ 0.8 # should be 0.8
    @test ForwardDiff.derivative(final_x, 0.3) ≈ 1.0
end

@testset "Issue#3330: Initialization for unsimplified systems" begin
    @variables x(t) [guess = 1.0]
    @mtkcompile sys = System(D(x) ~ x, t; initialization_eqs = [x^2 ~ 4])
    prob = ODEProblem(sys, [], (0.0, 1.0))
    @test prob.f.initialization_data !== nothing
end

@testset "`ReconstructInitializeprob` with `nothing` state" begin
    @parameters p
    @variables x(t)
    @mtkcompile sys = System(x ~ p * t, t)
    prob = @test_nowarn ODEProblem(sys, [p => 1.0], (0.0, 1.0))
    @test_nowarn remake(prob, p = [p => 1.0])
    @test_nowarn remake(prob, p = [p => DualT{Float64}(1.0)])
end

@testset "`late_binding_update_u0_p` copies `newp`" begin
    @parameters k1 k2
    @variables X1(t) X2(t)
    @parameters Γ[1:1] = missing [guess = [1.0]]
    eqs = [
        D(X1) ~ k1 * (Γ[1] - X1) - k2 * X1,
    ]
    obs = [X2 ~ Γ[1] - X1]
    @named osys = System(eqs, t, [X1], [k1, k2, Γ]; observed = obs)
    osys = complete(osys)
    u0 = [X1 => 1.0, X2 => 2.0]
    ps = [k1 => 0.1, k2 => 0.2]

    oprob1 = ODEProblem(osys, [u0; ps], 1.0)
    oprob2 = remake(oprob1, u0 = [X1 => 10.0])
    integ1 = init(oprob1)
    @test integ1[X1] ≈ 1.0
end

if @isdefined(ModelingToolkit)
    @testset "Trivial initialization is run on problem construction" begin
        @variables _x(..) y(t)
        @brownians a
        @parameters tot
        x = _x(t)
        @testset "$Problem" for (Problem, rhs) in [
                (ODEProblem, 0.0),
                (SDEProblem, a),
                (DDEProblem, _x(t - 0.1)),
                # FIXME: Disabled due to failing precompilation
                # (SDDEProblem, _x(t - 0.1) + a),
            ]
            @mtkcompile sys = ModelingToolkitBase.System(
                [D(x) ~ x + rhs, x + y ~ tot], t;
                guesses = [tot => 1.0], bindings = [tot => missing]
            )
            prob = Problem(sys, [x => 1.0, y => 1.0], (0.0, 1.0))
            @test prob.ps[tot] ≈ 2.0
        end
        @testset "$Problem" for Problem in [NonlinearProblem, NonlinearLeastSquaresProblem]
            @parameters p1 p2
            @mtkcompile sys = System(
                [x^2 + y^2 ~ p1, (x - 1)^2 + (y - 1)^2 ~ p2];
                guesses = [p1 => 0.0], bindings = [p1 => missing], initialization_eqs = [p2 ~ 2p1]
            )
            prob = Problem(sys, [x => 1.0, y => 1.0, p2 => 6.0])
            @test prob.ps[p1] ≈ 3.0
        end
    end
end

@testset "`Initial(X)` in time-independent systems: $Problem" for Problem in [
        NonlinearProblem, NonlinearLeastSquaresProblem,
    ]
    @parameters k1 k2
    @variables X1(t) X2(t)
    @parameters Γ[1:1] = missing [guess = [1.0]]
    eqs = [
        0 ~ k1 * (Γ[1] - X1) - k2 * X1,
    ]
    initialization_eqs = [
        X2 ~ Γ[1] - X1,
    ]
    @mtkcompile nlsys = System(eqs, [X1, X2], [k1, k2, Γ]; initialization_eqs)

    @testset "throws if initialization_eqs contain unknowns" begin
        u0 = [X1 => 1.0, X2 => 2.0]
        ps = [k1 => 0.1, k2 => 0.2]
        @test_throws ArgumentError Problem(nlsys, [u0; ps])
    end

    eqs = [
        0 ~ k1 * (Γ[1] - X1) - k2 * X1
        X2 ~ Γ[1] - X1
    ]
    initialization_eqs = [
        Initial(X2) ~ Γ[1] - Initial(X1),
    ]
    @mtkcompile nlsys = System(eqs, [X1, X2], [k1, k2, Γ]; initialization_eqs)

    @testset "solves initialization" begin
        u0 = [X1 => 1.0, X2 => 2.0]
        ps = [k1 => 0.1, k2 => 0.2]
        prob = Problem(nlsys, [u0; ps])
        if @isdefined(ModelingToolkit)
            @test state_values(prob.f.initialization_data.initializeprob) === nothing
            @test prob.ps[Γ[1]] ≈ 3.0
        else
            integ = init(prob)
            @test integ.ps[Γ[1]] ≈ 3.0
        end
    end

    if @isdefined(ModelingToolkit)
        @testset "respects explicitly provided value" begin
            ps = [k1 => 0.1, k2 => 0.2, Γ => [5.0]]
            prob = Problem(nlsys, ps)
            @test prob.ps[Γ[1]] ≈ 5.0
        end
    end

    @testset "fails initialization if inconsistent explicit value" begin
        u0 = [X1 => 1.0, X2 => 2.0]
        ps = [k1 => 0.1, k2 => 0.2, Γ => [5.0]]
        prob = Problem(nlsys, [u0; ps])
        sol = solve(prob)
        @test sol.retcode == SciMLBase.ReturnCode.InitialFailure
    end

    if @isdefined(ModelingToolkit)
        @testset "Ignores initial equation if given insufficient u0" begin
            u0 = [X2 => 2.0]
            ps = [k1 => 0.1, k2 => 0.2, Γ => [5.0]]
            prob = Problem(nlsys, [u0; ps])
            sol = solve(prob)
            @test SciMLBase.successful_retcode(sol)
            @test sol.ps[Γ[1]] ≈ 5.0
        end
    end
end

@testset "Issue#3504: Update initials when `remake` called with non-symbolic `u0`" begin
    @variables x(t) y(t)
    @parameters c1 c2
    @mtkcompile sys = System([D(x) ~ -c1 * x + c2 * y, D(y) ~ c1 * x - c2 * y], t)
    prob1 = ODEProblem(sys, [x => 1.0, y => 2.0, c1 => 1.0, c2 => 2.0], (0.0, 1.0))
    prob2 = remake(prob1, u0 = [2.0, 3.0])
    prob3 = remake(prob1, u0 = [2.0, 3.0], p = [c1 => 2.0])
    integ1 = init(prob1, Tsit5())
    integ2 = init(prob2, Tsit5())
    integ3 = init(prob3, Tsit5())
    @test integ2.u ≈ [2.0, 3.0]
    @test integ3.u ≈ [2.0, 3.0]
    @test integ3.ps[c1] ≈ 2.0
end

# https://github.com/SciML/SciMLBase.jl/issues/985
@testset "Type-stability of `remake`" begin
    @parameters α = 1 β = 1 γ = 1 δ = 1
    @variables x(t) = 1 y(t) = 1
    eqs = [D(x) ~ α * x - β * x * y, D(y) ~ -δ * y + γ * x * y]
    @named sys = System(eqs, t)
    # AutoSpecialize uses Union types for compilation sharing, so @inferred
    # is only expected to pass with FullSpecialize.
    prob = ODEProblem{true, SciMLBase.FullSpecialize}(complete(sys), [], (0.0, 1))
    if VERSION < v"1.13-" || VERSION >= v"1.13.0"
        @inferred remake(prob; u0 = 2 .* prob.u0, p = prob.p)
        @inferred solve(prob)
    end
end

@testset "FullSpecialize initialization maps are generated functions" begin
    @variables map_x(t) map_y(t)
    @parameters map_rate = 1.0 map_scale::Int = 2 [tunable = false]
    @mtkcompile map_sys = System(
        [D(map_x) ~ -map_rate * map_x, D(map_y) ~ -map_scale * map_y], t;
        initialization_eqs = [map_x^3 + map_x ~ 2, map_y ~ 2map_x + 1]
    )
    guesses = [map_x => 1.0, map_y => 1.0]
    auto_prob = ODEProblem{true, SciMLBase.AutoSpecialize}(
        map_sys, [], (0.0, 1.0); guesses
    )
    full_prob = ODEProblem{true, SciMLBase.FullSpecialize}(
        map_sys, [], (0.0, 1.0); guesses
    )
    auto_data = auto_prob.f.initialization_data
    full_data = full_prob.f.initialization_data

    @test auto_data.initializeprobmap isa ModelingToolkitBase.InitializationMap
    @test full_data.initializeprobmap isa RuntimeGeneratedFunction
    @test full_data.initializeprobpmap isa RuntimeGeneratedFunction
    @test isbitstype(typeof(full_data.initializeprobmap))
    @test isbitstype(typeof(full_data.initializeprobpmap))

    auto_u = auto_data.initializeprobmap(auto_data.initializeprob)
    full_u = full_data.initializeprobmap(full_data.initializeprob)
    # Static `u0` is opt-in via `u0_constructor` (see the `static_constructor` cases
    # below); without it the map returns the problem's own buffer type.
    @test typeof(full_u) === typeof(full_prob.u0)
    @test full_u == auto_u

    auto_p = auto_data.initializeprobpmap(auto_prob, auto_data.initializeprob)
    full_p = full_data.initializeprobpmap(full_prob, full_data.initializeprob)
    # The map rebuilds `p`, and solve-time initialization assigns the result straight
    # back into the integrator, so each buffer must come back as the exact type the
    # problem's own `p` carries. Static storage appears where the problem uses it — see
    # the `static_constructor` cases below.
    @test typeof(full_p.tunable) === typeof(full_prob.p.tunable)
    @test typeof(full_p.initials) === typeof(full_prob.p.initials)
    @test full_p.tunable == auto_p.tunable
    @test full_p.initials == auto_p.initials
    @test full_p.discrete == auto_p.discrete
    @test full_p.constant == auto_p.constant
    @test full_p.nonnumeric == auto_p.nonnumeric
    cached_p = ModelingToolkitBase.MTKParameters(
        full_p.tunable, full_p.initials, full_p.discrete, full_p.constant,
        full_p.nonnumeric, ([1.0, 2.0],)
    )
    mapped_p = full_data.initializeprobpmap(
        ProblemState(; u = full_prob.u0, p = cached_p, t = 0.0), full_data.initializeprob
    )
    @test mapped_p.caches == cached_p.caches
    @test only(mapped_p.caches) !== only(cached_p.caches)
    for portion in (Tunable(), SciMLStructures.Constants())
        values = SciMLStructures.canonicalize(portion, full_p)[1]
        @test !isempty(values)
        replacement = fill(3, length(values))
        SciMLStructures.replace!(portion, full_p, replacement)
        @test SciMLStructures.canonicalize(portion, full_p)[1] == replacement
    end
    # Only isbits buffers become static. A `StaticArray` over heap elements is not
    # GPU-resident anyway (the elements are pointers), `MArray` cannot `setindex!` a
    # non-isbits eltype, and a `SizedVector` sends `remake`'s `similar_type`
    # reconstruction into infinite recursion.
    nonbits = ModelingToolkitBase._static_initialization_buffer(Any[Ref(1)], (Ref(2),))
    @test !(nonbits isa StaticArray)
    nonbits[1] = Ref(3)
    @test only(nonbits)[] == 3

    array_parameter(x) = SVector(x, 2x)
    @parameters (array_fn::typeof(array_parameter))(..)[1:2] = array_parameter [tunable = false]
    @variables array_input(t) array_output(t) array_x(t) = 1.0
    array_block = System(
        [array_output ~ array_fn(array_input)[1]], t,
        [array_input, array_output], [array_fn]; name = :array_block
    )
    @mtkcompile array_sys = System(
        [D(array_x) ~ array_block.array_output, array_block.array_input ~ array_x], t;
        systems = [array_block]
    )
    array_prob = ODEProblem{true, SciMLBase.FullSpecialize}(
        array_sys, [], (0.0, 1.0)
    )
    array_data = array_prob.f.initialization_data
    array_p = array_data.initializeprobpmap(array_prob, array_data.initializeprob)
    @test array_data.initializeprobpmap isa RuntimeGeneratedFunction
    @test only(only(array_p.nonnumeric)) === array_parameter

    static_constructor(values) = SVector{length(values)}(values)
    for split in (true, false)
        sys = mtkcompile(
            System(
                [D(map_x) ~ -map_rate * map_x, D(map_y) ~ -map_scale * map_y], t; name = :static_map,
                initialization_eqs = [map_x^3 + map_x ~ 2, map_y ~ 2map_x + 1]
            ); split
        )
        auto = ODEProblem{false, SciMLBase.AutoSpecialize}(
            sys, [], (0.0, 1.0); guesses,
            u0_constructor = static_constructor, p_constructor = static_constructor
        )
        full = ODEProblem{false, SciMLBase.FullSpecialize}(
            sys, [], (0.0, 1.0); guesses,
            u0_constructor = static_constructor, p_constructor = static_constructor
        )
        adata, fdata = auto.f.initialization_data, full.f.initialization_data
        u = fdata.initializeprobmap(fdata.initializeprob)
        p = fdata.initializeprobpmap(full, fdata.initializeprob)
        @test isbits(u)
        @test isbits(p)
        @test u == adata.initializeprobmap(adata.initializeprob)
        @test p == adata.initializeprobpmap(auto, adata.initializeprob)
    end

    # The generated maps name their locals with fixed sentinels, so lowering the same
    # system twice has to produce the same `Expr` and hence the same `RuntimeGeneratedFunction`
    # type. A `gensym`ed local makes each lowering a fresh type, defeating the RGF cache.
    second_prob = ODEProblem{true, SciMLBase.FullSpecialize}(
        mtkcompile(
            System(
                [D(map_x) ~ -map_rate * map_x, D(map_y) ~ -map_scale * map_y], t;
                name = nameof(map_sys),
                initialization_eqs = [map_x^3 + map_x ~ 2, map_y ~ 2map_x + 1]
            )
        ), [], (0.0, 1.0); guesses
    )
    second_data = second_prob.f.initialization_data
    @test typeof(second_data.initializeprobmap) === typeof(full_data.initializeprobmap)
    @test typeof(second_data.initializeprobpmap) === typeof(full_data.initializeprobpmap)
    @test second_data.initializeprobmap(second_data.initializeprob) == full_u

    # A callable parameter closing over an array is nonnumeric and not isbits. Its buffer
    # must stay on the heap while the isbits buffers still go static.
    nonbits_fn = let d = [2.0]
        x -> d[1] * x
    end
    @test !isbitstype(typeof(nonbits_fn))
    @variables nonbits_x(t)
    @parameters nonbits_rate = 1.0
    @parameters (nonbits_scale::typeof(nonbits_fn))(..) = nonbits_fn [tunable = false]
    @mtkcompile nonbits_sys = System(
        [D(nonbits_x) ~ -nonbits_rate * nonbits_scale(nonbits_x)], t;
        initialization_eqs = [nonbits_x^3 + nonbits_x ~ 2]
    )
    nonbits_prob = ODEProblem{true, SciMLBase.FullSpecialize}(
        nonbits_sys, [], (0.0, 1.0); guesses = [nonbits_x => 1.0]
    )
    nonbits_init = nonbits_prob.f.initialization_data
    nonbits_p = nonbits_init.initializeprobpmap(nonbits_prob, nonbits_init.initializeprob)
    @test typeof(nonbits_p.tunable) === typeof(nonbits_prob.p.tunable)
    @test typeof(nonbits_p.initials) === typeof(nonbits_prob.p.initials)
    @test !any(buf -> buf isa StaticArray, nonbits_p.nonnumeric)
    @test remake(nonbits_prob, p = [nonbits_rate => 3.0]).p.tunable == [3.0]
end

@testset "FullSpecialize initialization survives a solve-time initialization" begin
    # A nonlinear `initialization_eqs` is solved at `solve` time, and the result of
    # `initializeprobpmap` is assigned straight into the integrator, which cannot convert
    # between buffer types. So the map has to rebuild `p` with the problem's own buffer
    # types rather than promoting them to `StaticArray`s.
    @variables def_x(t) def_y(t)
    @parameters def_rate = 1.0
    @mtkcompile def_sys = System(
        [D(def_x) ~ -def_rate * def_x, D(def_y) ~ -def_y], t;
        initialization_eqs = [def_x^3 + def_x ~ 2, def_y ~ 2def_x + 1]
    )
    def_guesses = [def_x => 1.0, def_y => 1.0]

    def_prob = ODEProblem{true, SciMLBase.FullSpecialize}(
        def_sys, [], (0.0, 0.1); guesses = def_guesses
    )
    def_data = def_prob.f.initialization_data
    @test def_data.initializeprobpmap isa RuntimeGeneratedFunction
    @test typeof(def_data.initializeprobpmap(def_prob, def_data.initializeprob)) ===
        typeof(def_prob.p)

    def_sol = solve(def_prob, Tsit5())
    @test SciMLBase.successful_retcode(def_sol)
    auto_sol = solve(
        ODEProblem{true, SciMLBase.AutoDespecialize}(
            def_sys, [], (0.0, 0.1); guesses = def_guesses
        ), Tsit5()
    )
    @test def_sol.u[1] == auto_sol.u[1]
end

@testset "FullSpecialize initialization keeps discrete and Bool buffer types" begin
    @variables dbx(t)
    @parameters db_rate = 1.0 db_flag::Bool = true [tunable = false]
    @discretes db_d(t) = 1.0
    db_ev = ModelingToolkitBase.SymbolicDiscreteCallback(1.0, [db_d ~ Pre(db_d) + 1]; discrete_parameters = [db_d])
    @mtkcompile db_sys = System(
        [D(dbx) ~ ifelse(db_flag, -db_rate * db_d * dbx, 0.0)], t;
        initialization_eqs = [dbx^3 + dbx ~ 2], discrete_events = [db_ev]
    )
    for spec in (SciMLBase.AutoSpecialize, SciMLBase.FullSpecialize)
        prob = ODEProblem{true, spec}(db_sys, [], (0.0, 1.5); guesses = [dbx => 0.5])
        @test prob.p.constant isa Tuple{BitVector}
        data = prob.f.initialization_data
        @test typeof(data.initializeprobpmap(prob, data.initializeprob)) === typeof(prob.p)
        sol = solve(prob, Tsit5(); abstol = 1.0e-10, reltol = 1.0e-10)
        @test SciMLBase.successful_retcode(sol)
        # x^3 + x = 2 has the single real root x = 1; the rate is 1 until t = 1, then 2.
        @test sol[dbx][1] ≈ 1.0 atol = 1.0e-8
        @test sol(0.5; idxs = dbx) ≈ exp(-0.5) rtol = 1.0e-6
        @test sol[dbx][end] ≈ exp(-2.0) rtol = 1.0e-6
    end

    @variables dqx(t)
    @discretes dq(t)::Bool = true
    dq_ev = ModelingToolkitBase.SymbolicDiscreteCallback(0.5, [dq ~ !Pre(dq)]; discrete_parameters = [dq])
    @mtkcompile dq_sys = System(
        [D(dqx) ~ ifelse(dq, -dqx, 0.0)], t;
        initialization_eqs = [dqx^3 + dqx ~ 2], discrete_events = [dq_ev]
    )
    for spec in (SciMLBase.AutoSpecialize, SciMLBase.FullSpecialize)
        prob = ODEProblem{true, spec}(dq_sys, [], (0.0, 0.75); guesses = [dqx => 0.5])
        data = prob.f.initialization_data
        @test typeof(data.initializeprobpmap(prob, data.initializeprob)) === typeof(prob.p)
        sol = solve(prob, Tsit5(); abstol = 1.0e-10, reltol = 1.0e-10)
        @test SciMLBase.successful_retcode(sol)
        # x(0) = 1 decays at rate 1 until the flag flips off at t = 0.5, then stays put.
        @test sol(0.75; idxs = dqx) ≈ exp(-0.5) rtol = 1.0e-6
    end
end

@testset "Issue#3570, #3552: `Initial`s/guesses are copied to `u0` during `solve`/`init`" begin
    @parameters g
    @variables x(t) [state_priority = 10] y(t) λ(t)
    @named pend = index_reduced_pend()
    pend = complete(pend)

    prob = ODEProblem(
        pend, [y => -(√2 / 2), D(y) => 0.0, g => 1], (0.0, 1.5);
        guesses = [λ => 1, x => √2 / 2], missing_guess_value
    )
    sol = solve(prob, FBDF())

    @testset "Guesses of initialization problem copied to algebraic variables" begin
        prob.f.initialization_data.initializeprob[x] = 1.0
        prob2 = DiffEqBase.get_updated_symbolic_problem(
            pend, prob; u0 = prob.u0, p = prob.p
        )
        @test prob2[x] ≈ 1.0
    end

    @testset "Initial values for algebraic variables are retained" begin
        prob2 = ODEProblem(
            pend, [x => (√2 / 2), D(y) => 0.0, g => 1], (0.0, 1.5);
            guesses = [λ => 1, y => √2 / 2], missing_guess_value
        )
        sol = solve(prob, FBDF())
        @test SciMLBase.successful_retcode(sol)
        prob3 = DiffEqBase.get_updated_symbolic_problem(
            pend, prob2; u0 = prob2.u0, p = prob2.p
        )
        @test prob3[D(y)] ≈ 0.0
    end

    @testset "`setsym_oop`" begin
        setter = setsym_oop(prob, [Initial(y)])
        (u0, p) = setter(prob, [0.8])
        new_prob = remake(prob; u0, p, initializealg = BrownFullBasicInit())
        new_sol = solve(new_prob)
        @test new_sol[y, 1] ≈ 0.8
        integ = init(new_prob)
        @test integ[y] ≈ 0.8
    end

    @testset "`setsym`" begin
        @test prob.ps[Initial(y)] ≈ -√2 / 2
        prob.ps[Initial(y)] = 0.8
        sol = solve(prob; initializealg = BrownFullBasicInit())
        @test sol[y, 1] ≈ 0.8
        integ = init(prob; initializealg = BrownFullBasicInit())
        @test integ[y] ≈ 0.8
    end
end

@testset "Issue#5310: `NoInit` starts at the given `u0`" begin
    @variables x(t) y(t)
    @parameters k = 1.0 x_init = 1.0
    @mtkcompile sys = System(
        [D(x) ~ -k * x + y, 0 ~ y^3 + y - x], t, [x, y], [k, x_init];
        initialization_eqs = [x ~ x_init], guesses = [y => 0.5]
    )
    prob = ODEProblem(sys, [], (0.0, 1.0))
    # A consistent state other than the one the initialization equations give
    new_u0 = similar(prob.u0)
    new_u0[variable_index(sys, x)] = 2.0
    new_u0[variable_index(sys, y)] = 1.0
    noinit = SciMLBase.NoInit()

    prob2 = remake(prob; u0 = new_u0)
    @test init(prob2, Rodas5P(); initializealg = noinit).u == new_u0
    sol = solve(prob2, Rodas5P(); initializealg = noinit)
    @test SciMLBase.successful_retcode(sol)
    @test sol.u[1] == new_u0

    prob3 = ODEProblem(prob.f, copy(new_u0), prob.tspan, prob.p)
    @test init(prob3, Rodas5P(); initializealg = noinit).u == new_u0

    prob4 = remake(prob; u0 = new_u0, initializealg = noinit)
    @test init(prob4, Rodas5P()).u == new_u0

    # Initialization still runs by default and gives `x ~ x_init`
    integ = init(prob2, Rodas5P())
    @test integ[x] ≈ 1.0
    @test integ[y]^3 + integ[y] ≈ integ[x] atol = 1.0e-6
end

@testset "Initialization copies solved `u0` to `p`" begin
    @parameters σ ρ β A[1:3]
    @variables x(t) y(t) z(t) w(t) w2(t)
    eqs = [
        D(D(x)) ~ σ * (y - x),
        D(y) ~ x * (ρ - z) - y,
        D(z) ~ x * y - β * z,
        w ~ x + y + z + 2 * β,
        0 ~ x^2 + y^2 - w2^2,
    ]

    @mtkcompile sys = System(eqs, t)

    u0 = [
        D(x) => 2.0,
        x => 1.0,
        y => 0.0,
        z => 0.0,
    ]

    p = [
        σ => 28.0,
        ρ => 10.0,
        β => 8 / 3,
    ]

    tspan = (0.0, 100.0)
    getter = getsym(sys, Initial.(unknowns(sys)))
    prob = ODEProblem(sys, [u0; p], tspan; guesses = [w2 => 3.0])
    new_u0, new_p,
        _ = SciMLBase.get_initial_values(
        prob, prob, prob.f, SciMLBase.OverrideInit(), Val(true);
        nlsolve_alg = NewtonRaphson(), abstol = 1.0e-6, reltol = 1.0e-3
    )
    @test getter(prob) != getter(new_p)
    @test getter(new_p) == new_u0
    _prob = remake(prob, u0 = new_u0, p = new_p)
    sol = solve(_prob; initializealg = CheckInit())
    @test SciMLBase.successful_retcode(sol)
    @test sol.u[1] ≈ new_u0
end

@testset "Initialization system retains `split` kwarg of parent" begin
    @parameters g
    @variables x(t) y(t) [state_priority = 10] λ(t)
    @named pend = index_reduced_pend(; inline_linear_sccs = false)
    pend = complete(pend; split = false)
    prob = ODEProblem(
        pend, [x => 1.0, D(x) => 0.0, g => 1.0], (0.0, 1.0); guesses = [y => 1.0, λ => 1.0]
    )
    @test !ModelingToolkitBase.is_split(prob.f.initialization_data.initializeprob.f.sys)
end

@testset "`InitializationProblem` retains `iip` of parent" begin
    @parameters g
    @variables x(t) y(t) [state_priority = 10] λ(t)
    eqs = [
        D(D(x)) ~ λ * x
        D(D(y)) ~ λ * y - g
        x^2 + y^2 ~ 1
    ]
    @named pend = index_reduced_pend()
    pend = complete(pend)
    prob = ODEProblem(
        pend, SA[x => 1.0, D(x) => 0.0, g => 1.0],
        (0.0, 1.0); guesses = [y => 1.0, λ => 1.0]
    )
    @test !SciMLBase.isinplace(prob)
    @test !SciMLBase.isinplace(prob.f.initialization_data.initializeprob)
end

@testset "Array unknowns occurring unscalarized in initializeprobpmap" begin
    @variables begin
        u(t)[1:2] = 0.9ones(2)
        x(t)[1:2], [guess = 0.01ones(2)]
        o(t)[1:2]
    end
    @parameters p[1:4] = [2.0, 1.875, 2.0, 1.875]

    eqs = [
        D(u[1]) ~ p[1] * u[1] - p[2] * u[1] * u[2] + x[1] + 0.1
        D(u[2]) ~ p[4] * u[1] * u[2] - p[3] * u[2] - x[2]
        o[1] ~ sum(p) * sum(u)
        o[2] ~ sum(p) * sum(x)
        x[1] ~ 0.01exp(-1)
        x[2] ~ 0.01cos(t)
    ]

    @mtkcompile sys = System(eqs, t)
    prob = ODEProblem(sys, [], (0.0, 1.0))
    sol = solve(prob, Tsit5())
    @test SciMLBase.successful_retcode(sol)
end

@testset "Scalarized array initial conditions" begin
    @independent_variables indexed_t
    @variables indexed_y(indexed_t)[1:10]
    indexed_D = Differential(indexed_t)

    @mtkcompile indexed_system = System(
        [indexed_D(indexed_y[1]) ~ -indexed_y[1]], indexed_t
    )
    indexed_state = only(unknowns(indexed_system))
    indexed_problem = ODEProblem(
        indexed_system, [indexed_state => 1.0], (0.0, 1.0)
    )

    @test indexed_problem.u0 == [1.0]
end

@testset "Initial conditions removed with ` => nothing` aren't retained" begin
    @variables x(t)[1:2]
    @mtkcompile sys = System([D(x[1]) ~ -x[1], x[1] + x[2] ~ 3], t; initial_conditions = [x => ones(2)])
    prob = ODEProblem(sys, [x[1] => nothing, x[2] => 1], (0.0, 1.0); missing_guess_value)
    @test SciMLBase.initialization_status(prob) == SciMLBase.FULLY_DETERMINED
end

@testset "Nonnumerics aren't narrowed" begin
    @component function Foo(; name, x = 1.0, p = nothing, r = 1.0)
        vars = @variables begin
            x(t) = x
        end
        pars = @parameters begin
            p::AbstractString = p
            r = r
        end
        eqs = [
            D(x) ~ r * x,
        ]
        return System(eqs, t, vars, pars; name)
    end
    @mtkcompile sys = Foo(p = "a")
    prob = ODEProblem(sys, [], (0.0, 1.0))
    @test prob.p.nonnumeric[1] isa Vector{AbstractString}
    integ = init(prob)
    @test integ.p.nonnumeric[1] isa Vector{AbstractString}
end

@testset "`initsys_mtkcompile_kwargs` keyword to problem ctor" begin
    @variables x(t) y(t)
    @mtkcompile sys = System([D(x) ~ 2x + y, x * y ~ 3], t)
    # `fully_determined` is also an `ODEProblem` kwarg but that's not what we're testing.
    err = if @isdefined(ModelingToolkit)
        ModelingToolkit.StateSelection.ExtraVariablesSystemException
    else
        ModelingToolkitBase.ExtraVariablesSystemException
    end
    @test_throws err ODEProblem(sys, [], (0.0, 1.0); initsys_mtkcompile_kwargs = (; fully_determined = true))
end

@testset "Issue#4098: `remake` supports passing StaticArrays as `p`" begin
    @parameters p d
    @variables X(t)
    eqs = [D(X) ~ p - d * X]
    @mtkbuild sys = System(eqs, t)

    sim_cond = SA[:X => 1.0, :p => 2.0, :d => 0.1]
    oprob = ODEProblem(sys, sim_cond, (0.0, 1.0))
    @test_nowarn remake(oprob; p = SA[:p => 2.0, :d => 0.1])
    @test_nowarn remake(oprob; p = (:p => 2.0, :d => 0.1))
end

@testset "Issue#4151: Partially symbolic initial conditions for array variable" begin
    @variables x(t)[1:3] y(t)[1:1]
    eqs = [
        D(x)[1:2] ~ sin.(x[1:2]),
        D(x)[3] ~ 0,
        y[1] ~ x[1],
    ]
    x0 = [1.3, 4.5]
    ics = [x => [x0; y]]
    @mtkcompile sys = System(eqs, t, [x, y], [], initial_conditions = ics)
    prob = ODEProblem(sys, nothing, (0.0, 1.0))
    @test prob.ps[Initial(x)][1:2] == x0
    sol = solve(prob, Tsit5())
    @test sol[x[1:2]][1] == x0
end

@testset "Issue #4258" begin
    if @isdefined(ModelingToolkit)
        @parameters g
        @variables x(t) y(t) [state_priority = 10] λ(t)
        eqs = [
            D(D(x)) ~ λ * x
            D(D(y)) ~ λ * y - g
            x^2 + y^2 ~ 1
        ]
        @mtkcompile pend = System(eqs, t)

        iprob = ModelingToolkit.InitializationProblem(
            pend, 0.0,
            [x => 1.0, D(y) => 0.0, g => 1],
            guesses = [λ => 1, y => 0.0]
        )
        isol = solve(iprob)

        # previous behavior was `==` for these
        @test isol.retcode != ReturnCode.Stalled
        @test isol[isol.prob.f.sys.x] != 0.0
        @test iprob.ps[Initial(x)] != 0.0

        # current behavior
        @test isol.retcode == ReturnCode.Success
        @test isol[isol.prob.f.sys.x] == 1.0
        @test iprob.ps[Initial(x)] == 1.0
    end
end

@testset "LinearProblem for linear initialization system" begin
    # When initialization equations are linear in the unknowns, InitializationProblem
    # should produce a LinearProblem instead of a NonlinearProblem.
    @variables u(t)
    # initialization_eqs = [2u ~ 1] is linear in u, so x(0) = 0.5
    @named linsys = System(
        [D(u) ~ -u], t;
        initialization_eqs = [2u ~ 1], guesses = [u => 0.5]
    )
    linsys = mtkcompile(linsys)

    if @isdefined(ModelingToolkit)
        initprob = ModelingToolkitBase.InitializationProblem(
            linsys, 0.0; initsys_mtkcompile_kwargs = (; conservative = true)
        )
    else
        initprob = ModelingToolkitBase.InitializationProblem(linsys, 0.0)
    end
    @test initprob isa SCCNonlinearProblem
    @test initprob.probs isa Tuple{<:LinearProblem}

    if @isdefined(ModelingToolkit)
        prob = ODEProblem(linsys, [], (0.0, 1.0); initsys_mtkcompile_kwargs = (; conservative = true))
    else
        prob = ODEProblem(linsys, [], (0.0, 1.0))
    end
    @test prob.f.initializeprob isa SCCNonlinearProblem
    @test prob.f.initializeprob.probs isa Tuple{<:LinearProblem}
    sol = solve(prob, Tsit5())
    @test SciMLBase.successful_retcode(sol)
    @test sol[u][1] ≈ 0.5 atol = 1.0e-10

    @testset "Is not used for underdetermined system" begin
        @mtkcompile linsys = System([D(u) ~ -u], t; guesses = [u => 0.5])
        if @isdefined(ModelingToolkit)
            prob = ODEProblem(linsys, [], (0.0, 1.0); initsys_mtkcompile_kwargs = (; conservative = true))
        else
            prob = ODEProblem(linsys, [], (0.0, 1.0))
        end
        @test !(prob.f.initialization_data.initializeprob isa SCCNonlinearProblem)
    end
end

if @isdefined(ModelingToolkit)
    # `SCCNonlinearProblem` uses the cache buffers
    @testset "Cache buffers are correctly promoted during initialization" begin
        @parameters g
        @variables x(t) y(t) [state_priority = 10] λ(t) yˍt(t) xˍt(t) xˍtt(t)
        @mtkcomplete pend = index_reduced_pend(;
            reassemble_alg = StructuralTransformations.DefaultReassembleAlgorithm(; inline_linear_sccs = false)
        )
        g_true = 9.81
        prob = ODEProblem(
            pend, [x => 1, D(y) => 0, g => g_true], (0.0, 0.5);
            guesses = [λ => 0, y => 1, x => 1], missing_guess_value
        )
        @test !isempty(prob.f.initialization_data.initializeprob.p.caches)
        saveat = range(prob.tspan..., length = 30)
        sol = solve(prob, Rodas5P(); saveat)
        @test SciMLBase.successful_retcode(sol)
        setter = setp_oop(prob, [g])

        function costfn(theta)
            p = setter(prob, theta)
            newprob = SciMLBase.remake(prob; p)
            sol = solve(newprob, Rodas5P(); saveat = 0.1)
            sum(abs2, sol[x])
        end
        @test_nowarn ForwardDiff.gradient(costfn, [1.2])
    end
end

@testset "Output arrays from constant RHS under ForwardDiff" begin
    # Issue #4457
    @parameters m = 1.5 d = 9.0
    @variables s(t) v(t)

    eqs = [
        D(s) ~ v
        D(v) ~ (1 - d * v) / m
    ]

    sys = mtkcompile(
        System(
            eqs, t;
            name = :model,
            initialization_eqs = [s ~ 0, v ~ 0],
        )
    )

    prob = ODEProblem(sys, [], (0.0, 200.0))
    sol = solve(prob, Tsit5(); saveat = 0.1)
    @test SciMLBase.successful_retcode(sol)

    setter = setp_oop(prob, [sys.m, sys.d])

    function loss1(x)
        p = setter(prob, x)
        newprob = remake(prob; p)
        newsol = solve(newprob, Tsit5(); saveat = 0.1)
        sum(abs2, newsol[sys.s])
    end

    @test_nowarn ForwardDiff.gradient(loss1, [3.0, 20.0])

    # Issue 3924
    function create_sys()
        @parameters p1 = 0.5 [tunable = true] (p23[1:2] = [1, 3.0]) [tunable = true] p4 = 3 * p1 [tunable = false] y0 = 1.2 [tunable = true]
        @variables x(t) = 2p1 y(t) = y0 z(t) = x + y

        eqs = [
            D(x) ~ p1 * x - p23[1] * x * y
            D(y) ~ -p23[2] * y + p4 * x * y
            z ~ x + y
        ]

        mtkcompile(System(eqs, t, name = :sys))
    end

    sys = create_sys()

    sub_sys = subset_tunables(sys, [sys.p23])

    prob = ODEProblem(sub_sys, [], (0, 1.0))

    setter = setsym_oop(prob, Symbolics.scalarize(sys.p23))

    function loss2(x, ps)
        setter, prob = ps
        u0, p = setter(prob, x)
        new_prob = remake(prob; u0, p)
        sol = solve(new_prob, Tsit5())
        sum(sol)
    end

    @test_nowarn loss2([1.0, 2], (setter, prob))

    @test_nowarn ForwardDiff.gradient(Base.Fix2(loss2, (setter, prob)), [1, 2.0])
end

@testset "Parameters with values determined by a bound parameter" begin
    # To ensure that the initialization system handles this dependency correctly
    @parameters p1 p2 p3
    @variables x(t)
    @mtkcompile sys = System(
        [D(x) ~ p1 * x + p2 * t + p3], t;
        bindings = [p2 => p1], initial_conditions = [p3 => p2]
    )
    @test_nowarn prob = ODEProblem(sys, [x => 1.0, p1 => 1.0], (0.0, 1.0))
end

@testset "`full_equations` initialization correctly handles non-mtkcompile systems" begin
    @parameters T = missing
    @variables X(t)[1:2]
    @mtkcomplete sys = System([D(X[1]) ~ X[1] + X[2]], t, [X[1]], [T]; observed = [X[2] ~ T - X[1]])

    # Prior to the fix which runs `ScalarizedArrayObserved` if it isn't already run, the init system
    # would contain the equation `X ~ [1.0, 2.0]` despite `X[2]` being eliminated as an observed. This
    # is underdetermined, and would result in essentially random values for `X[2]` and `T`.
    prob = ODEProblem(sys, [X => [1.0, 2.0]], (0.0, 1.0))
    integ = init(prob, Tsit5())
    @test integ[X] ≈ [1.0, 2.0]
    @test integ.ps[T] ≈ 3.0
end

function chain_dae_problem(n, c; use_scc, jac = false)
    @variables x(t)[1:n] y(t)[1:n]
    @parameters a[1:n]
    eqs = Equation[]
    for i in 1:n
        prev = i == 1 ? 0 : y[i - 1]
        push!(eqs, D(x[i]) ~ -a[i] * x[i] + y[i])
        push!(eqs, 0 ~ y[i]^3 + c * y[i] - x[i] - prev)
    end
    sys = mtkcompile(System(eqs, t; name = :sys))
    op = [[sys.x[i] => 1.0 / i for i in 1:n]; [sys.a[i] => 0.5 + i for i in 1:n]]
    return ODEProblem(
        sys, op, (0.0, 1.0); guesses = [sys.y[i] => 0.5 for i in 1:n], use_scc, jac
    )
end

@testset "Initialization problem type is shared across models, use_scc = $use_scc" for use_scc in (false, true)
    # An `SCCNonlinearProblem` holds one block per SCC in a tuple, so its type is only
    # shared between models with the same number of blocks.
    specs = use_scc ? ((4, 1.0), (4, 2.0)) : ((3, 1.0), (4, 2.0))
    probs = [chain_dae_problem(n, c; use_scc) for (n, c) in specs]
    initprobs = [prob.f.initialization_data.initializeprob for prob in probs]
    @test typeof(initprobs[1]) === typeof(initprobs[2])
    for (prob, (n, c)) in zip(probs, specs)
        sys = prob.f.sys
        integ = init(prob, Rodas5P(); abstol = 1.0e-10, reltol = 1.0e-10)
        for i in 1:n
            prev = i == 1 ? 0.0 : integ[sys.y[i - 1]]
            @test integ[sys.y[i]]^3 + c * integ[sys.y[i]] - integ[sys.x[i]] - prev ≈ 0 atol = 1.0e-8
        end
        @test SciMLBase.successful_retcode(solve(prob, Rodas5P()))
    end

    # `remake` with Dual tunables promotes the (pre-wrapped) initialization problem
    prob = probs[1]
    setter = setp_oop(prob, [prob.f.sys.a[1]])
    function loss(theta)
        newprob = remake(prob; p = setter(prob, theta))
        sol = solve(newprob, Rodas5P(); abstol = 1.0e-10, reltol = 1.0e-10)
        return sum(sol.u[end])
    end
    fd = (loss([1.5 + 1.0e-5]) - loss([1.5 - 1.0e-5])) / 2.0e-5
    @test ForwardDiff.gradient(loss, [1.5])[1] ≈ fd rtol = 1.0e-4
end

@testset "Concretized initialization callbacks keep the generated arity" begin
    # `remake` of the stored initialization problem re-derives `isinplace` for every
    # callback from `SciMLBase.numargs`. The wrappers must report the generated function's
    # arity so that check never falls back to method-table introspection (which reverse-mode
    # AD through `remake` cannot handle).
    initf = chain_dae_problem(3, 1.0; use_scc = false, jac = true).f.initialization_data.initializeprob.f
    @test 3 in SciMLBase.numargs(initf.f)
    @test 3 in SciMLBase.numargs(initf.jac)
end

cube_plus(v) = v^3 + v
@register_symbolic cube_plus(v)
if @isdefined(ModelingToolkit)
    @testset "When no required guesses for `SCCNonlinearProblem` are present" begin
        # `SCCNonlinearProblem` created an interim `u0` of type `Vector{SymbolicT}`,
        # which coerced all HashRandom guesses to `Const` symbolics.
        @variables xv(t)[1:5] y(t) = 0.0
        @parameters pa = 1.2 pb = 0.8
        eqs = [
            xv[1] ~ pa
            xv[5] ~ pb
            [0 ~ cube_plus(xv[i]) - (1.0 + i) for i in 2:4]
            D(y) ~ xv[1] + xv[2] + xv[3] + xv[4] + xv[5]
        ]
        @mtkcompile sys = System(
            eqs, t, [xv, y], [pa, pb]
        )
        @test_nowarn ODEProblem(sys, [], (0.0, 1.0))
    end
end

@testset "InitializationMetadata is inactive for Enzyme" begin
    # `EnzymeVJP` differentiates the whole `ODEFunction` as `Duplicated`; the
    # rebuild-only initialization metadata must not get a shadow that is
    # re-zeroed on every adjoint RHS evaluation.
    @variables x(t) = 1.0
    @parameters k = 2.0
    @mtkcompile sys = System([D(x) ~ -k * x], t)
    prob = ODEProblem(sys, [], (0.0, 1.0))
    meta = prob.f.initialization_data.metadata
    @test meta isa ModelingToolkitBase.InitializationMetadata
    @test ModelingToolkitBase.EnzymeCore.EnzymeRules.inactive_type(typeof(meta))
    @test ModelingToolkitBase.EnzymeCore.EnzymeRules.inactive_type(typeof(sys))
end

@testset "A buffer holding a single Bool discrete is copied from the initialization problem" begin
    # The only Bool in the parameter object: its buffer is copied element by element from the
    # initialization problem, through a template with a single entry
    for n in (1, 2)
        @discretes b(t)[1:n]::Bool
        @variables x(t) = 0.0
        ev = ModelingToolkitBase.SymbolicDiscreteCallback(0.1 => [b ~ .!Pre(b)]; discrete_parameters = [b])
        @named sys = System([D(x) ~ ifelse(b[1], 1.0, -1.0)], t, [x], [b]; discrete_events = [ev])
        prob = ODEProblem(mtkcompile(sys), [b => fill(true, n)], (0.0, 1.0))
        @test prob.ps[b] == fill(true, n)
        sol = solve(prob, Tsit5())
        @test SciMLBase.successful_retcode(sol)
    end
end

@testset "Inputs represented by time-independent parameters" begin
    @variables x(t) = 1.0
    @parameters u = 2.0
    @named sys = System([D(x) ~ -x + u], t; inputs = [u])
    sys = complete(sys)
    @test isequal(only(ModelingToolkitBase.inputs(sys)), ModelingToolkitBase.unwrap(u))
    prob = ODEProblem(sys, [], (0.0, 1.0))
    @test prob[x] == 1.0
    @test prob.ps[u] == 2.0
    sol = solve(prob, Tsit5())
    @test SciMLBase.successful_retcode(sol)
    # With an initialization equation that involves the input
    @variables z(t)
    @named sys2 = System([D(z) ~ -z + u], t; inputs = [u], initialization_eqs = [z ~ 2u])
    sys2 = complete(sys2)
    prob2 = ODEProblem(sys2, [], (0.0, 1.0))
    @test prob2[z] ≈ 4.0
end

@testset "`generate_initializesystem` pins each value of the operating point once" begin
    # Each pin inserts an `Initial` key into the operating point. With 128 values, these
    # insertions rehash its `Dict` while `generate_initializesystem` iterates over it.
    n = 128
    pinned(isys) = [eq.lhs for eq in equations(isys) if isequal(eq.rhs, Initial(eq.lhs))]

    xs = [only(@variables $(Symbol(:x, i))(t)) for i in 1:n]
    @mtkcompile sys = System([D(x) ~ -x for x in xs], t)
    isys = generate_initializesystem(sys; op = [x => Float64(i) for (i, x) in enumerate(xs)])
    pins = pinned(isys)
    @test length(pins) == n
    @test issetequal(pins, ModelingToolkitBase.unwrap.(xs))

    ps = [only(@parameters $(Symbol(:p, i))) for i in 1:n]
    @variables y
    @mtkcompile sys = System(
        [0 ~ y - sum(ps)], [y], ps;
        bindings = [p => missing for p in ps], guesses = [p => 1.0 for p in ps]
    )
    isys = generate_initializesystem(
        sys; time_dependent_init = false, op = [p => Float64(i) for (i, p) in enumerate(ps)]
    )
    pins = pinned(isys)
    @test length(pins) == n
    @test issetequal(pins, ModelingToolkitBase.unwrap.(ps))
end

@testset "`skip_trivial_initialization`" begin
    is_skipped(prob) = prob.f.initialization_data.metadata isa
        ModelingToolkitBase.TrivialInitializationMetadata
    skip = (; skip_trivial_initialization = true)
    @variables x(t) y(t)
    @parameters k = 2.0
    @named sys = System([D(x) ~ -k * x + y, D(y) ~ -x], t)
    sys = mtkcompile(sys)

    @testset "Default is unchanged" begin
        prob = ODEProblem(sys, [x => 1.0, y => 0.5], (0.0, 1.0))
        @test !is_skipped(prob)
        @test prob.f.initialization_data.initializeprob isa NonlinearProblem
    end

    @testset "Initial values given by the operating point" begin
        ref = ODEProblem(sys, [x => 1.0, y => 0.5], (0.0, 1.0))
        prob = ODEProblem(sys, [x => 1.0, y => 0.5], (0.0, 1.0); skip...)
        @test is_skipped(prob)
        @test prob.u0 == ref.u0
        @test prob.ps[Initial(x)] == ref.ps[Initial(x)] == 1.0
        @test prob.ps[Initial(y)] == ref.ps[Initial(y)] == 0.5
        sol = solve(prob, Tsit5(); reltol = 1.0e-10, abstol = 1.0e-10)
        sol_ref = solve(ref, Tsit5(); reltol = 1.0e-10, abstol = 1.0e-10)
        @test sol.u[end] ≈ sol_ref.u[end]

        # remake which keeps the semantics is allowed
        @test is_skipped(remake(prob; p = [k => 5.0]))
        @test remake(prob; p = [k => 5.0]).ps[k] == 5.0
        @test is_skipped(remake(prob; tspan = (0.0, 2.0)))
        prob2 = remake(prob; u0 = [x => 3.0])
        @test prob2[x] == 3.0
        @test prob2[y] == 0.5
        @test prob2.ps[Initial(x)] == 3.0
        prob3 = remake(
            prob; u0 = [isequal(v, x) ? 3.0 : 0.5 for v in unknowns(sys)]
        )
        @test prob3[x] == 3.0
        @test prob3.ps[Initial(x)] == 3.0
        @test SciMLBase.successful_retcode(solve(prob3, Tsit5()))
        # remake which could differ from the default throws
        @test_throws "skip_trivial_initialization" remake(prob; u0 = [x => nothing])
        @test_throws "skip_trivial_initialization" remake(prob; u0 = [x => k])
        @test_throws "skip_trivial_initialization" remake(prob; p = [k => nothing])
        @test_throws "skip_trivial_initialization" remake(prob; p = [x => 2.0])

        # keys outside the system are validated as in the default
        @variables z(t)
        @test_throws Exception ODEProblem(sys, [x => 1.0, y => 0.5, z => 3.0], (0.0, 1.0))
        @test_throws Exception ODEProblem(sys, [x => 1.0, y => 0.5, z => 3.0], (0.0, 1.0); skip...)

        # an `Initial` parameter modified before the solve is detected
        newp = setp_oop(prob, Initial(x))(prob, 7.0)
        @test_throws "skip_trivial_initialization" remake(prob; p = newp)
        @test_throws "skip_trivial_initialization" begin
            setp(prob, Initial(y))(prob, 9.0)
            solve(prob, Tsit5())
        end
    end

    @testset "Initial values given by initialization equations" begin
        @named sys_ie = System(
            [D(x) ~ -k * x + y, D(y) ~ -x], t; initialization_eqs = [x ~ 1.0, y ~ 0.5]
        )
        sys_ie = mtkcompile(sys_ie)
        ref = ODEProblem(sys_ie, [], (0.0, 1.0))
        prob = ODEProblem(sys_ie, [], (0.0, 1.0); skip...)
        @test !is_skipped(ref)
        @test is_skipped(prob)
        @test prob.u0 == ref.u0
        sol = solve(prob, Tsit5(); reltol = 1.0e-10, abstol = 1.0e-10)
        sol_ref = solve(ref, Tsit5(); reltol = 1.0e-10, abstol = 1.0e-10)
        @test sol.u[end] ≈ sol_ref.u[end]
        # unchanged values, as in promotion for automatic differentiation, are fine
        @test is_skipped(remake(prob; u0 = copy(prob.u0)))
        @test is_skipped(remake(prob; p = [k => 5.0]))
        # changed values, which the default silently overrides or rejects, throw
        @test_throws "skip_trivial_initialization" remake(
            prob; u0 = [isequal(v, x) ? 3.0 : 0.5 for v in unknowns(sys_ie)]
        )
        @test_throws "skip_trivial_initialization" remake(prob; u0 = [x => 3.0])
        @test solve(remake(ref; u0 = [x => 3.0]), Tsit5()).retcode ==
            SciMLBase.ReturnCode.InitialFailure
    end

    @testset "Systems which need the initialization problem" begin
        @named sys_nl = System(
            [D(x) ~ -k * x + y, D(y) ~ -x], t; initialization_eqs = [x^3 + x ~ 2, y ~ 2x]
        )
        sys_nl = mtkcompile(sys_nl)
        @test !is_skipped(ODEProblem(sys_nl, [x => 1.0], (0.0, 1.0); skip...))
        @test !is_skipped(ODEProblem(sys, [x => 1.0, y => 2k], (0.0, 1.0); skip...))
        @variables xi(t)
        @named isys = System([D(xi) ~ -xi / Initial(xi)], t)
        isys = complete(isys)
        @test !is_skipped(ODEProblem(isys, [xi => 1.0], (0.0, 1.0); skip...))
    end

    @testset "Array unknowns" begin
        @variables xa(t)[1:2]
        @named asys = System([D(xa) ~ -xa], t)
        asys = mtkcompile(asys)
        aprob = ODEProblem(asys, [xa => [1.0, 2.0]], (0.0, 1.0); skip...)
        @test is_skipped(aprob)
        @test aprob.ps[Initial(xa)] == [1.0, 2.0]
    end

    @testset "Array-valued observed with initial values" begin
        @variables xo(t)[1:2] yo(t)[1:2]
        @named osys = System([D(xo) ~ -xo, yo ~ 2xo], t)
        osys = mtkcompile(osys)
        op = [xo => [1.0, 2.0], yo => [6.0, 8.0]]
        prob = ODEProblem(osys, op, (0.0, 1.0); skip...)
        ref = ODEProblem(osys, op, (0.0, 1.0))
        @test !is_skipped(prob)
        @test solve(prob, Tsit5()).retcode == solve(ref, Tsit5()).retcode
        @test !SciMLBase.successful_retcode(solve(prob, Tsit5()))
        consistent = ODEProblem(osys, [xo => [1.0, 2.0]], (0.0, 1.0); skip...)
        @test is_skipped(consistent)
        @test_throws "skip_trivial_initialization" remake(consistent; p = [yo => [6.0, 8.0]])
    end

    @testset "Symbolic values in `remake` are rejected" begin
        @variables xs(t)
        @parameters ks = 1.0
        @named ssys = System([D(xs) ~ -ks * xs], t)
        ssys = mtkcompile(ssys)
        sprob = ODEProblem(ssys, [xs => 1.0], (0.0, 1.0); skip...)
        @test is_skipped(sprob)
        @test_throws "skip_trivial_initialization" remake(sprob; u0 = [xs => ks])
        @test_throws "skip_trivial_initialization" remake(sprob; u0 = [xs => 2ks])
        @test remake(sprob; u0 = [xs => 2]).u0 == [2.0]
    end

    @testset "Unknowns fixed by initialization equations are checked at solve" begin
        @variables xf(t)
        @named fsys = System([D(xf) ~ -xf], t; initialization_eqs = [xf ~ 1.0])
        fsys = mtkcompile(fsys)
        fprob = ODEProblem(fsys, [], (0.0, 1.0); skip...)
        fref = ODEProblem(fsys, [], (0.0, 1.0))
        @test is_skipped(fprob)
        @test SciMLBase.successful_retcode(solve(fprob, Tsit5()))
        fprob.u0[1] = 3.0
        fref.u0[1] = 3.0
        @test solve(fref, Tsit5()).u[1] == [1.0]
        @test_throws "skip_trivial_initialization" solve(fprob, Tsit5())
    end

    @testset "Options which change the initialization" begin
        @variables xp(t)
        @named psys = System([D(xp) ~ -xp], t; initialization_eqs = [xp ~ 1.0])
        psys = mtkcompile(psys)
        # An unknown given both by the operating point and an initialization equation
        @test !is_skipped(ODEProblem(psys, [xp => 1.0], (0.0, 1.0); skip...))
        # `algebraic_only` disables the initialization equations
        @test_throws Exception ODEProblem(
            psys, [], (0.0, 1.0); algebraic_only = true, fully_determined = true
        )
        @test_throws Exception ODEProblem(
            psys, [], (0.0, 1.0); algebraic_only = true, fully_determined = true, skip...
        )
        # Options which change how initialization is validated or built take the normal path
        for kw in (
                (; algebraic_only = true), (; fully_determined = false),
                (; fully_determined = true), (; check_initialization_units = true),
                (; use_scc = false), (; initsys_mtkcompile_kwargs = (; simplify = true)),
            )
            skipped = try
                is_skipped(ODEProblem(psys, [], (0.0, 1.0); skip..., kw...))
            catch
                false
            end
            @test !skipped
        end
        # Options which only change how `u0` and `p` are built agree with the default
        for kw in (
                (; warn_initialize_determined = false), (; tofloat = false),
                (; time_dependent_init = true),
                (; guesses = [xp => 5.0]),
            )
            prob = ODEProblem(psys, [], (0.0, 1.0); skip..., kw...)
            ref = ODEProblem(psys, [], (0.0, 1.0); kw...)
            @test prob.u0 == ref.u0
            @test typeof(prob.u0) == typeof(ref.u0)
            @test solve(prob, Tsit5()).u[end] ≈ solve(ref, Tsit5()).u[end]
        end
        fprob = ODEProblem{true, SciMLBase.FullSpecialize}(psys, [], (0.0, 1.0); skip...)
        @test is_skipped(fprob)
        @test SciMLBase.successful_retcode(solve(fprob, Tsit5()))
    end
end

@testset "Elements of an array parameter given as `missing` raise an informative error" begin
    @variables x(t)
    @parameters u[1:2]
    @mtkcompile sys = System(
        [D(x) ~ -x + u[1] + u[2]], t, [x], [u];
        initialization_eqs = [u[1] ~ 1.0, u[2] ~ 2.0]
    )
    prob = ODEProblem(
        sys, [x => 1.0, u => missing], (0.0, 1.0); guesses = [u => [0.0, 0.0]]
    )
    @test prob.ps[u] ≈ [1.0, 2.0]

    for op in (
            [x => 1.0, u[1] => missing, u[2] => missing],
            [x => 1.0, u[1] => 1.0, u[2] => missing],
        )
        @test_throws ModelingToolkitBase.ElementwiseMissingArrayParameterError ODEProblem(
            sys, op, (0.0, 1.0); guesses = [u => [0.0, 0.0]]
        )
        @test_throws "`u => missing`" ODEProblem(
            sys, op, (0.0, 1.0); guesses = [u => [0.0, 0.0]]
        )
    end
end

@testset "Missing values for variables of integer type are integers of that type" begin
    @variables x(t)
    @parameters b::Bool n::Int
    # `b` and `n` only appear in conditions, so the initialization system cannot solve for
    # them through an equation and they remain unknowns that need a value or guess
    @mtkcompile sys = System([D(x) ~ ifelse(b, -x, x) + ifelse(n > 0, 1, 0)], t)
    op = [x => 0.0, b => missing, n => missing]

    prob = ODEProblem(sys, op, (0.0, 1.0); missing_guess_value = MissingGuessValue.Constant(1.0))
    @test prob.ps[b] === true
    @test prob.ps[n] === 1
    @test_throws "in the `missing_guess_value` cannot be converted to its declared type" ODEProblem(
        sys, op, (0.0, 1.0); missing_guess_value = MissingGuessValue.Constant(0.5)
    )

    for missing_guess_value in (
            MissingGuessValue.HashedRandom(), MissingGuessValue.Random(Random.Xoshiro(1)),
        )
        prob = ODEProblem(sys, op, (0.0, 1.0); missing_guess_value)
        @test prob.ps[b] isa Bool
        @test prob.ps[n] isa Int
    end

    @test_throws ModelingToolkitBase.MissingGuessError ODEProblem(
        sys, op, (0.0, 1.0); missing_guess_value = MissingGuessValue.Error()
    )

    # a guess takes precedence
    prob = ODEProblem(
        sys, op, (0.0, 1.0); guesses = [b => true, n => 2],
        missing_guess_value = MissingGuessValue.Constant(0.0)
    )
    @test prob.ps[b] === true
    @test prob.ps[n] === 2
end
