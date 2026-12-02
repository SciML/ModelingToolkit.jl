using ModelingToolkit, ADTypes, Test
import SciMLLogging
using NonlinearSolve
using Symbolics: value
using CommonSolve: solve
using SymbolicIndexingInterface

# Test reorder_unknowns
# sys = ssrand(1,1,4);
mats = let
    A = [
        -1.617708540405859 0.14199864151523162 1.8120551022076838 -1.246419696614408;
        0.6704209450894298 -2.4251566699889575 0.6782529705706082 -1.3731519847672025;
        -0.09336677360807291 -0.11211714788917712 -3.6877851408229523 -0.7073967284605489;
        -1.1743200892334098 1.1808779444006103 1.5721685015907167 -0.10858833182921268
    ]
    B = [-0.3286766047686936; -1.8473436385672866; -2.4092567234250954; -0.06371974677173559;;]
    C = [-0.7144567541084362 0.18898849455229796 0.023473101245754475 1.0369097263843963]
    D = [0.6397583934617636;;]
    (; A, B, C, D)
end
@variables x1 x2 x3 x4
new = [x4, x1, x3, x2]
old = [x1, x2, x3, x4]
lsys = ModelingToolkit.reorder_unknowns(mats, old, new)
P = [0 1 0 0; 0 0 0 1; 0 0 1 0; 1 0 0 0]
@test isequal(P * new, old)
@test lsys.A == ModelingToolkit.similarity_transform(mats, P).A

# r is an input, and y is an output.
@independent_variables t
@variables x(t) = 0 y(t) = 0 u(t) = 0 r(t) = 0
@variables x(t) = 0 y(t) = 0 u(t) = 0 r(t) = 0 [input = true]
@parameters kp = 1
D = Differential(t)

eqs = [
    u ~ kp * (r - y)
    D(x) ~ -x + u
    y ~ x
]

@named sys = System(eqs, t)

lsys, ssys, extras = linearize(sys, [r], [y])
lsysbig, ssysbig, extrasbig = linearize(sys, [r], [y], t = big(0.0))
@test lsys.A[] == Float64.(lsysbig.A[])
lprob = LinearizationProblem(sys, [r], [y])
lsys2, extras2 = solve(lprob)
lsys3, _ = linearize(sys, [r], [y]; autodiff = AutoFiniteDiff())

@test lsys.A[] == lsys2.A[] == lsys3.A[] == -2
@test lsys.B[] == lsys2.B[] == lsys3.B[] == 1
@test lsys.C[] == lsys2.C[] == lsys3.C[] == 1
@test lsys.D[] == lsys2.D[] == lsys3.D[] == 0
@test extras == extras2

lsys, ssys = linearize(sys, [r], [r])

@test lsys.A[] == -2
@test lsys.B[] == 1
@test lsys.C[] == 0
@test lsys.D[] == 1

lsys, ssys = linearize(sys, r, r) # Test allow scalars

@test lsys.A[] == -2
@test lsys.B[] == 1
@test lsys.C[] == 0
@test lsys.D[] == 1

##
```

  r ┌─────┐       ┌─────┐     ┌─────┐
───►│     ├──────►│     │  u  │     │
    │  F  │       │  C  ├────►│  P  │ y
    └─────┘     ┌►│     │     │     ├─┬─►
                │ └─────┘     └─────┘ │
                │                     │
                └─────────────────────┘
```

function plant(; name)
    @variables x(t)
    @variables u(t) y(t)
    D = Differential(t)
    eqs = [
        D(x) ~ -x + u
        y ~ x
    ]
    return System(eqs, t; name = name)
end

function filt_(; name)
    @variables x(t) y(t)
    @variables u(t) = 0 [input = true]
    D = Differential(t)
    eqs = [
        D(x) ~ -2 * x + u
        y ~ x
    ]
    return System(eqs, t, name = name)
end

function controller(kp; name)
    @variables y(t) = 0 r(t) = 0 u(t)
    @parameters kp = kp
    eqs = [
        u ~ kp * (r - y),
    ]
    return System(eqs, t; name = name)
end

@named f = filt_()
@named c = controller(1)
@named p = plant()

connections = [
    f.y ~ c.r # filtered reference to controller reference
    c.u ~ p.u # controller output to plant input
    p.y ~ c.y
]

@named cl = System(connections, t, systems = [f, c, p])

function compare_matrices(reference, value)
    @assert size(reference.A) == (2, 2) "This testing function is only valid for `2x2` systems"
    @test isapprox(reference.C, value.C) || isapprox(reverse(reference.C), value.C)
    colorder = isapprox(reference.C, value.C) ? [1, 2] : [2, 1]
    @test isapprox(reference.B, value.B) || isapprox(reference.B[[2, 1], :], value.B)
    roworder = isapprox(reference.B, value.B) ? [1, 2] : [2, 1]
    @test isapprox(reference.D, value.D)
    return @test isapprox(reference.A[roworder, colorder], value.A)
end
lsys, ssys = linearize(cl, [f.u], [p.x])
lsys2, ssys = linearize(cl, [f.u], [p.x]; autodiff = AutoFiniteDiff())

compare_matrices(lsys, lsys2)
compare_matrices(lsys, (; A = [-2 0; 1 -2], B = reshape([1, 0], 2, 1), C = [0 1], D = [0;;]))

## Symbolic linearization
lsyss_ns, ssys_ns = ModelingToolkit.linearize_symbolic(cl, [f.u], [p.x], split = false)
lsyss, ssys = ModelingToolkit.linearize_symbolic(cl, [f.u], [p.x])
@test isequal(lsyss.A, lsyss_ns.A)

_substituter(M, sys) = value.(ModelingToolkit.fixpoint_sub(M, ModelingToolkit.initial_conditions_and_guesses(sys); fold = Val(true)))
lsys_m = (;
    A = _substituter(lsyss.A, cl), B = _substituter(lsyss.B, cl),
    C = _substituter(lsyss.C, cl), D = _substituter(lsyss.D, cl),
)
compare_matrices(lsys, lsys_m)
##
using ModelingToolkitStandardLibrary.Blocks: LimPID
k = 400
Ti = 0.5
Td = 1
Nd = 10
@named pid = LimPID(; k, Ti, Td, Nd)

@unpack reference, measurement, ctr_output = pid
lsys,
    ssys = linearize(
    pid, [reference.u, measurement.u], [ctr_output.u];
    op = Dict(reference.u => 0.0, measurement.u => 0.0)
)
@unpack int, der = pid

refmats = (; A = [0 0; 0 -10], B = [2 -2; 10 -10], C = [400 -4000], D = [4400 -4400])
compare_matrices(refmats, lsys)

lsyss0,
    ssys2 = ModelingToolkit.linearize_symbolic(
    pid, [reference.u, measurement.u],
    [ctr_output.u]
)
lsyss = (;
    A = _substituter(lsyss0.A, pid), B = _substituter(lsyss0.B, pid),
    C = _substituter(lsyss0.C, pid), D = _substituter(lsyss0.D, pid),
)
compare_matrices(lsys, lsyss)

# Test with the reverse desired unknown order as well to verify that similarity transform and reoreder_unknowns really works
lsys = ModelingToolkit.reorder_unknowns(lsys, unknowns(ssys), reverse(unknowns(ssys)))

compare_matrices(refmats, lsys)

## Test that there is a warning when input is misspecified
@test_throws ["inputs provided to `mtkcompile`", "not found"] linearize(
    pid,
    [
        pid.reference.u,
        pid.measurement.u,
    ], [ctr_output.u]
)
@test_throws ["outputs provided to `mtkcompile`", "not found"] linearize(
    pid,
    [
        reference.u,
        measurement.u,
    ],
    [pid.ctr_output.u]
)

## Test operating points

# The saturation has no dynamics
function saturation(; y_max, y_min = y_max > 0 ? -y_max : -Inf, name)
    @variables u(t) = 0 y(t) = 0
    @parameters y_max = y_max y_min = y_min
    ie = ifelse
    eqs = [
        # The equation below is equivalent to y ~ clamp(u, y_min, y_max)
        y ~ ie(u > y_max, y_max, ie((y_min < u) & (u < y_max), u, y_min)),
    ]
    return System(eqs, t, name = name)
end
@named sat = saturation(; y_max = 1)
# inside the linear region, the function is identity
@unpack u, y = sat
lsys, ssys = linearize(sat, [u], [y])
@test isempty(lsys.A) # there are no differential variables in this system
@test isempty(lsys.B)
@test isempty(lsys.C)
@test lsys.D[] == 1

@test_skip lsyss, _ = ModelingToolkit.linearize_symbolic(sat, [u], [y]) # Code gen replaces ifelse with if statements causing symbolic evaluation to fail
# @test substitute(lsyss.A, ModelingToolkit.defaults(sat)) == lsys.A
# @test substitute(lsyss.B, ModelingToolkit.defaults(sat)) == lsys.B
# @test substitute(lsyss.C, ModelingToolkit.defaults(sat)) == lsys.C
# @test substitute(lsyss.D, ModelingToolkit.defaults(sat)) == lsys.D

# outside the linear region the derivative is 0
lsys, ssys = linearize(sat, [u], [y]; op = Dict(u => 2))
@test isempty(lsys.A) # there are no differential variables in this system
@test isempty(lsys.B)
@test isempty(lsys.C)
@test lsys.D[] == 0

# Test case when unknowns in system do not have equations in initialization system
using ModelingToolkit, LinearAlgebra
using ModelingToolkitStandardLibrary.Mechanical.Rotational
using ModelingToolkitStandardLibrary.Blocks: Add, Sine, PID, SecondOrder, Step, RealOutput
using ModelingToolkit: connect

# Parameters
m1 = 1
m2 = 1
k = 1000 # Spring stiffness
c = 10   # Damping coefficient
@named inertia1 = Inertia(; J = m1)
@named inertia2 = Inertia(; J = m2)
@named spring = Spring(; c = k)
@named damper = Damper(; d = c)
@named torque = Torque()

function SystemModel(u = nothing; name = :model)
    eqs = [
        connect(torque.flange, inertia1.flange_a)
        connect(inertia1.flange_b, spring.flange_a, damper.flange_a)
        connect(inertia2.flange_a, spring.flange_b, damper.flange_b)
    ]
    if u !== nothing
        push!(eqs, connect(torque.tau, u.output))
        return System(
            eqs, t;
            systems = [
                torque,
                inertia1,
                inertia2,
                spring,
                damper,
                u,
            ],
            name
        )
    end
    return System(eqs, t; systems = [torque, inertia1, inertia2, spring, damper], name)
end

@named r = Step(start_time = 0)
model = SystemModel()
@named pid = PID(k = 100, Ti = 0.5, Td = 1)
@named filt = SecondOrder(d = 0.9, w = 10)
@named sensor = AngleSensor()
@named er = Add(k2 = -1)

connections = [
    connect(r.output, :r, filt.input)
    connect(filt.output, er.input1)
    connect(pid.ctr_output, :u, model.torque.tau)
    connect(model.inertia2.flange_b, sensor.flange)
    connect(sensor.phi, :y, er.input2)
    connect(er.output, :e, pid.err_input)
]

closed_loop = System(
    connections, t, systems = [model, pid, filt, sensor, r, er],
    name = :closed_loop, initial_conditions = [
        model.inertia1.phi => 0.0,
        model.inertia2.phi => 0.0,
        model.inertia1.w => 0.0,
        model.inertia2.w => 0.0,
        filt.x => 0.0,
        filt.xd => 0.0,
    ]
)

@test_nowarn linearize(
    closed_loop, :r, :y;
    verbose = MTKVerbosity(empty_operating_point = SciMLLogging.Silent)
)

# https://discourse.julialang.org/t/mtk-change-in-linearize/115760/3
@component function Tank_noi(; name, ρ = 1, A = 5, K = 5, h_ς = 3)
    # Model parameters
    pars = @parameters begin
        ρ = ρ, [description = "Liquid density"]
        A = A, [description = "Cross sectional tank area"]
        K = K, [description = "Effluent valve constant"]
        h_ς = h_ς, [description = "Scaling level in valve model"]
    end

    systems = @named begin
    end

    # Model variables, with initial values needed
    vars = @variables begin
        m(t), [description = "Liquid mass"]
        md_i(t), [description = "Influent mass flow rate"]
        md_e(t), [description = "Effluent mass flow rate"]
        V(t), [description = "Liquid volume"]
        h(t), [description = "level"]
    end

    # Providing model equations
    equations = Equation[
        D(m) ~ md_i - md_e,
        m ~ ρ * V,
        V ~ A * h,
        md_e ~ K * sqrt(h / h_ς),
    ]

    return System(equations, t, vars, pars; name, systems)
end

@named tank_noi = Tank_noi()
@unpack md_i, h, m = tank_noi
m_ss = 2.4000000003229878
@test_nowarn linearize(tank_noi, [md_i], [h]; op = Dict(m => m_ss, md_i => 2))

# Test initialization
@variables x(t) y(t) u(t) = 1.0
@parameters p = 1.0
eqs = [D(x) ~ p * u, x ~ y]
@named sys = System(eqs, t)

matrices1, _ = linearize(sys, [u], []; op = Dict(x => 2.0))
matrices2, _ = linearize(sys, [u], []; op = Dict(y => 2.0))
@test matrices1 == matrices2

# Ensure parameter values passed as `Dict` are respected
linfun, _ = linearization_function(sys, [u], []; op = Dict(x => 2.0))
matrices = linfun([1.0], Dict(p => 3.0), 1.0)
# this would be 1 if the parameter value isn't respected
@test matrices.f_u[] == 3.0

@testset "linearization_function handles dependent values" begin
    @parameters q
    matrices = @test_nowarn linfun([1.0], Dict(p => 3q, q => 1.0), 1.0)
    @test matrices.f_u[] == 3.0
end

@testset "Issue #2941 and #3400" begin
    @variables x(t) y(t)
    @parameters p
    eqs = [0 ~ x * log(y) - p]
    @named sys = System(eqs, t; initial_conditions = [p => 1.0])
    sys = complete(sys)
    @test_throws ModelingToolkit.MissingGuessError linearize(
        sys, [x], []; op = Dict(x => 1.0), allow_input_derivatives = true,
        missing_guess_value = MissingGuessValue.Error()
    )
    @test_nowarn linearize(
        sys, [x], []; op = Dict(x => 1.0), guesses = Dict(y => 1.0),
        allow_input_derivatives = true
    )
end

@testset "Symbolic values for parameters in `linearize`" begin
    @named tank_noi = Tank_noi()
    @unpack md_i, h, m, ρ, A, K = tank_noi
    m_ss = 2.4000000003229878
    @test_nowarn linearize(
        tank_noi, [md_i], [h]; op = Dict(m => m_ss, md_i => 2, ρ => A / K, A => 5)
    )
end

@testset "Warn on empty operating point" begin
    @named tank_noi = Tank_noi()
    @unpack md_i, h, m = tank_noi
    m_ss = 2.4000000003229878
    @test_warn ["empty operating point", "empty_operating_point"] linearize(
        tank_noi, [md_i], [h]; p = [md_i => 1.0, m => m_ss]
    )
end

@testset "Issue#4694: `setsym` on a variable `x` also updates `Initial(x)`" begin
    @parameters a = 1.0
    @variables x(t) = 1.0 u(t) = 0.0 [input = true]
    @named sys = System([D(x) ~ -a * x^3 + u], t, [x, u], [a])
    sys = complete(sys)
    # Reference: a full rebuild at (x=2, a=3) gives A = -3*3*2^2 = -36.
    Afresh(xv, av) = linearize(sys, [sys.u], [sys.x]; op = Dict(sys.x => xv, sys.a => av))[1].A[1]
    @test Afresh(2.0, 3.0) ≈ -36.0
    build() = LinearizationProblem(
        linearization_function(sys, [sys.u], [sys.x]; op = Dict(sys.x => 1.0, sys.a => 1.0))[1], 0.0
    )
    A(lp) = solve(lp)[1].A[1]
    ix = Initial(sys.x)
    lp = build(); setsym(lp, [sys.x, sys.a])(lp, [2.0, 3.0])
    @test A(lp) ≈ -36.0
    lp = build(); setu(lp, sys.x)(lp, 2.0); setp(lp, sys.a)(lp, 3.0)
    @test A(lp) ≈ -36.0
    lp = build(); setsym(lp, [ix, sys.a])(lp, [2.0, 3.0])
    @test A(lp) ≈ -36.0
    lp = build(); setp(lp, [ix, sys.a])(lp, [2.0, 3.0])
    @test A(lp) ≈ -36.0
end

@testset "Issue#4830: Loop opening variables can be given a `missing` value in `op`" begin
    @component function FirstOrder(; name, k = 1.0)
        @variables begin
            u(t), [input = true]
            x(t) = 0.0
            y(t), [output = true]
        end
        @parameters k = k
        System([D(x) ~ -x + k * u, y ~ x], t; name)
    end
    @named P = FirstOrder(k = 1.0)
    @named C = FirstOrder(k = -2.0)
    eqs = [connect(P.y, :y, C.u), connect(C.y, :u, P.u)]
    @named sys = System(eqs, t; systems = [P, C])
    csys = complete(sys) # for operating-point key access only

    m1, _ = ModelingToolkit.linearize(sys, :u, :y; loop_openings = [:y], op = Dict(csys.C.u => 0.0))
    m2, _ = ModelingToolkit.linearize(sys, :u, :y; loop_openings = [:y], op = Dict(csys.C.u => missing))
    @test m1.A ≈ m2.A
    @test m1.B ≈ m2.B
    @test m1.C ≈ m2.C
    @test m1.D ≈ m2.D

    # The same analysis point as input and output is ambiguous between the sensitivity
    # function and the complementary sensitivity function.
    @test_throws "get_sensitivity` or `get_comp_sensitivity" linearize(
        sys, :u, :u; op = Dict(csys.P.x => 0.0, csys.C.x => 0.0)
    )
    @test_throws ArgumentError linearization_function(sys, [:u, :y], [:u])

    # Loop openings also apply when the inputs and outputs are variables.
    op = Dict(csys.P.x => 0.0, csys.C.x => 0.0)
    m_closed, _ = linearize(sys, [], [csys.P.y]; op)
    m_open, _ = linearize(sys, [], [csys.P.y]; loop_openings = [:u], op)
    m_open_ap, _ = linearize(sys, :u, :y; loop_openings = [:u], op)
    @test m_closed.A ≈ [-1.0 1.0; -2.0 -1.0]
    # With the connection to `P.u` removed, the state of `C` does not affect `P`.
    @test m_open.A ≈ [-1.0 0.0; -2.0 -1.0]
    @test m_open.A ≈ m_open_ap.A
end

@testset "Linearization without inputs" begin
    @variables x(t) y(t)
    @named sys0 = System([D(x) ~ -x^2, y ~ 2x], t)
    for autodiff in (AutoForwardDiff(), AutoFiniteDiff())
        lsys, _ = linearize(sys0, [], [y]; op = Dict(x => 1.0), autodiff)
        @test lsys.A ≈ [-2.0;;]
        @test size(lsys.B) == (1, 0)
        @test lsys.C == [2.0;;]
        @test size(lsys.D) == (1, 0)
    end
    # A model without unknowns and inputs
    @named sys1 = System([y ~ 2.0 + 0 * t], t)
    lsys, _ = linearize(sys1, [], [y])
    @test size(lsys.A) == (0, 0)
    @test size(lsys.B) == (0, 0)
    @test size(lsys.C) == (1, 0)
    @test size(lsys.D) == (1, 0)
end

@testset "Input Jacobians use initialized inputs" begin
    @variables x(t) = 1.0 u(t) [input = true] y(t) [output = true]
    @named sys = System([D(x) ~ -x + u^2, y ~ x], t)
    op = Dict(y => 4.0, D(x) => 0.0, u => missing, x => nothing)
    mats, _, extras = linearize(
        sys, [u], [y]; op, guesses = Dict(u => 1.0, x => 1.0),
        initialization_abstol = 1.0e-12, initialization_reltol = 1.0e-12
    )
    @test mats.A ≈ [-1.0;;]
    @test mats.B ≈ [4.0;;] atol = 1.0e-10
    @test extras.x ≈ [4.0]
end

@testset "Input Jacobians without unknowns use supplied inputs" begin
    @variables u(t) [input = true] y(t) [output = true]
    @named sys = System([y ~ u^2], t)
    linfun, _ = linearization_function(sys, [u], [y]; op = Dict(u => 3.0))
    @test only(linfun(nothing, [u => 5.0], 0.0).h_u) ≈ 10.0
end

@testset "Operating point with values for some elements of an array variable" begin
    import OrdinaryDiffEqDefault
    @variables x(t)[1:2] u(t) [input = true] y(t) [output = true]
    @named sys = System([D(x[1]) ~ -x[1] + u^2, x[2] ~ 2x[1], y ~ x[2]^2], t)
    # Only `x[1]` is an unknown of the compiled system; `x[2]` is observed.
    mats, _, extras = linearize(sys, [u], [y]; op = Dict(x[1] => 3.0, u => 2.0))
    @test mats.A ≈ [-1.0;;]
    @test mats.B ≈ [4.0;;]
    @test mats.C ≈ [24.0;;]
    @test extras.x ≈ [3.0]

    ssys = mtkcompile(sys; inputs = [u], outputs = [y])
    prob = ODEProblem(ssys, [x[1] => 1.0, u => 2.0], (0.0, 1.0))
    sol = solve(prob)
    x1 = sol(1.0; idxs = x[1])
    mats, _, extras = linearize(sys, [u], [y]; op = LinearizationOpPoint(sol, 1.0))
    @test mats.C ≈ [8x1;;] rtol = 1.0e-4
    @test extras.x ≈ [x1] rtol = 1.0e-4
    ress, _, extrass = linearize(sys, [u], [y]; op = LinearizationOpPoint(sol, [0.5, 1.0]))
    @test ress[1].C ≈ [8sol(0.5; idxs = x[1]);;] rtol = 1.0e-4
    @test ress[2].C ≈ [8x1;;] rtol = 1.0e-4
end

@testset "Operating point from a solution with an event at the linearization time" begin
    import OrdinaryDiffEqTsit5
    @variables x(t) = 1.0 u(t) [input = true] y(t) [output = true]
    @discretes q(t)
    event = ModelingToolkit.SymbolicDiscreteCallback(
        [0.5], [q ~ 3.0, x ~ 5.0]; discrete_parameters = [q], iv = t
    )
    @named sys = System(
        [D(x) ~ -x + u, y ~ q * x^2 + u^2], t, [x, u, y, q], [];
        discrete_events = [event], initial_conditions = [q => 1.0]
    )
    ssys = mtkcompile(sys; inputs = [u], outputs = [y])
    # The state variable `x` and the discrete parameter `q` before and after the event, in the
    # order of integration from the start of the time span.
    forward(τ) = τ < 0.5 ? (exp(-τ), 1.0) : (5exp(0.5 - τ), 3.0)
    backward(τ) = τ > 0.5 ? (exp(1 - τ), 1.0) : (5exp(0.5 - τ), 3.0)
    times = [0.25, 0.5, 0.75]
    for (tspan, expected) in (((0.0, 1.0), forward), ((1.0, 0.0), backward))
        prob = ODEProblem(ssys, [u => 0.0], tspan)
        sol = solve(prob, OrdinaryDiffEqTsit5.Tsit5(); tstops = [0.5], reltol = 1.0e-10, abstol = 1.0e-10)
        for τ in times
            x0, q0 = expected(τ)
            mats, _, extras = linearize(sys, [u], [y]; op = LinearizationOpPoint(sol, τ))
            @test mats.C ≈ [2q0 * x0;;] rtol = 1.0e-6
            @test extras.x ≈ [x0] rtol = 1.0e-6
            # A symbolic value in `op` is also evaluated after the event.
            mats, _, _ = linearize(sys, [u], [y]; op = LinearizationOpPoint(sol, τ; op = Dict(u => x)))
            @test mats.D ≈ [2x0;;] rtol = 1.0e-6
            mats, _, _ = linearize(sys, [u], [y]; op = LinearizationOpPoint(sol, τ; op = Dict(u => x + q)))
            @test mats.D ≈ [2(x0 + q0);;] rtol = 1.0e-6
        end
        # At the start of the time span, the discrete parameter has its initial value.
        mats, _, _ = linearize(sys, [u], [y]; op = LinearizationOpPoint(sol, first(tspan); op = Dict(u => q)))
        @test mats.D ≈ [2.0;;]
        # A symbolic value is evaluated from the solution, which a numeric value of `q` does not change.
        mats, _, _ = linearize(sys, [u], [y]; op = LinearizationOpPoint(sol, 0.5; op = Dict(q => 7.0, u => q)))
        @test mats.C ≈ [70.0;;] rtol = 1.0e-6
        @test mats.D ≈ [6.0;;] rtol = 1.0e-6
        ress, _, _ = linearize(sys, [u], [y]; op = LinearizationOpPoint(sol, times; op = Dict(u => x)))
        for (res, τ) in zip(ress, times)
            x0, q0 = expected(τ)
            @test res.C ≈ [2q0 * x0;;] rtol = 1.0e-6
            @test res.D ≈ [2x0;;] rtol = 1.0e-6
        end
    end
end

@testset "Operating point from a solution with coincident events" begin
    import Sundials
    import SciMLBase, OrdinaryDiffEqTsit5
    @variables x(t) = 1.0 y(t) [output = true]
    @named sys = System([D(x) ~ -x, y ~ x^2], t)
    ssys = mtkcompile(sys; outputs = [y])
    prob = ODEProblem(ssys, [], (0.0, 1.0))
    reset1 = SciMLBase.DiscreteCallback((u, t, integ) -> t == 0.5, integ -> (integ.u[1] = 5.0))
    reset2 = SciMLBase.DiscreteCallback((u, t, integ) -> t == 0.5, integ -> (integ.u[1] = 9.0))
    for alg in (OrdinaryDiffEqTsit5.Tsit5(), Sundials.CVODE_BDF())
        sol = solve(prob, alg; tstops = [0.5], callback = SciMLBase.CallbackSet(reset1, reset2), dense = false)
        # The value after the last of the events at the linearization time.
        mats, _, extras = linearize(sys, Num[], [y]; op = LinearizationOpPoint(sol, 0.5))
        @test mats.C ≈ [18.0;;]
        @test extras.x ≈ [9.0]
    end
end

@testset "Operating point from a solution without parameter history" begin
    import Sundials
    @variables x(t) = 1.0 u(t) [input = true] y(t) [output = true]
    @discretes q(t)
    event = ModelingToolkit.SymbolicDiscreteCallback(
        [0.5], [q ~ 3.0]; discrete_parameters = [q], iv = t
    )
    @named sys = System(
        [D(x) ~ -x + u, y ~ q * x^2], t, [x, u, y, q], [];
        discrete_events = [event], initial_conditions = [q => 1.0]
    )
    ssys = mtkcompile(sys; inputs = [u], outputs = [y])
    prob = DAEProblem(ssys, [u => 0.0, D(x) => -1.0], (0.0, 0.25))
    sol = solve(prob, Sundials.IDA())
    @test SymbolicIndexingInterface.is_parameter_timeseries(sol) isa SymbolicIndexingInterface.NotTimeseries
    mats, _, _ = linearize(sys, [u], [y]; op = LinearizationOpPoint(sol, 0.25))
    @test mats.C ≈ [2sol(0.25; idxs = x);;] rtol = 1.0e-4
end

@testset "Operating point before the first tick of a clocked discrete parameter" begin
    @variables x(t) = 1.0 u(t) [input = true] y(t) [output = true]
    @discretes q(t)
    event = ModelingToolkit.SymbolicDiscreteCallback(
        ModelingToolkit.Clock(1.0; phase = 0.5), [q ~ 3.0, x ~ 5.0]; discrete_parameters = [q], iv = t
    )
    @named sys = System(
        [D(x) ~ -x + u, y ~ q * x^2], t, [x, u, y, q], [];
        discrete_events = [event], initial_conditions = [q => 1.0]
    )
    ssys = mtkcompile(sys; inputs = [u], outputs = [y])
    prob = ODEProblem(ssys, [u => 0.0], (0.0, 1.0))
    sol = solve(prob, OrdinaryDiffEqTsit5.Tsit5(); reltol = 1.0e-10, abstol = 1.0e-10)
    if first(SymbolicIndexingInterface.current_time(SymbolicIndexingInterface.get_parameter_timeseries_collection(sol)[1])) > 0.25
        @test_throws ArgumentError linearize(sys, [u], [y]; op = LinearizationOpPoint(sol, 0.25))
    end
    # A value in `op` replaces the value that the solution does not hold.
    mats, _, _ = linearize(sys, [u], [y]; op = LinearizationOpPoint(sol, 0.25; op = Dict(q => 2.0)))
    @test mats.C ≈ [4exp(-0.25);;] rtol = 1.0e-6
    # A symbolic value is also accepted.
    mats, _, _ = linearize(sys, [u], [y]; op = LinearizationOpPoint(sol, 0.25; op = Dict(q => x)))
    @test mats.C ≈ [2exp(-0.5);;] rtol = 1.0e-6
    ress, _, _ = linearize(sys, [u], [y]; op = LinearizationOpPoint(sol, [0.25]; op = Dict(q => x)))
    @test ress[1].C ≈ [2exp(-0.5);;] rtol = 1.0e-6
end

@testset "Symbolic operating-point value that depends on an unavailable array element" begin
    import OrdinaryDiffEqTsit5
    @discretes a(t)[1:2]
    @parameters c = 1.0
    @variables ax(t) = 1.0
    event = ModelingToolkit.SymbolicDiscreteCallback(
        [0.5], [a ~ -Pre(a)]; discrete_parameters = [a], iv = t, initialize_save_discretes = false
    )
    @named sys = System([D(ax) ~ -c * ax + a[2]], t; discrete_events = [event])
    ssys = mtkcompile(sys)
    prob = ODEProblem(ssys, [a => [1.0, 2.0]], (0.0, 1.0))
    sol = solve(prob, OrdinaryDiffEqTsit5.Tsit5())
    # The solution saves `a` first at the event, so it holds no value of `a[1]` at 0.25.
    op = LinearizationOpPoint(sol, 0.25; op = Dict(a => [1.0, 2.0], c => a[1]))
    @test_throws ArgumentError linearize(sys, Num[], [ax]; op)
    mats, _, _ = linearize(sys, Num[], [ax]; op = LinearizationOpPoint(sol, 0.75; op = Dict(c => a[1])))
    @test mats.A ≈ [1.0;;]
end

@testset "Integer operating-point value of a parameter in a vector of parameters" begin
    @variables ax(t) = 1.0
    @parameters rate = 1.0 delta = 0.125
    @named plain = System([D(ax) ~ -rate * ax + delta], t)
    sys = mtkcompile(plain; split = false)
    prob = ODEProblem(sys, [], (0.0, 1.0))
    sol = solve(prob, OrdinaryDiffEqTsit5.Tsit5())
    mats, _, _ = linearize(plain, Num[], [ax]; op = LinearizationOpPoint(sol, 0.25; op = Dict(rate => 2)))
    @test mats.A ≈ [-2.0;;]
end

@testset "Array-valued symbolic operating-point values from a solution" begin
    import OrdinaryDiffEqTsit5
    @discretes a(t)[1:2]
    @parameters b[1:2]
    @variables xa(t) = 1.0
    event = ModelingToolkit.SymbolicDiscreteCallback(
        [0.5], [a ~ -Pre(a)]; discrete_parameters = [a], iv = t
    )
    @named sys = System([D(xa) ~ xa * (a[1] + b[2])], t; discrete_events = [event])
    ssys = mtkcompile(sys)
    prob = ODEProblem(ssys, [a => [1.0, 2.0], b => [0.0, 0.0]], (0.0, 1.0))
    sol = solve(prob, OrdinaryDiffEqTsit5.Tsit5())
    # After the event, a = [-1, -2] and b = a.
    mats, _, _ = linearize(sys, Num[], [xa]; op = LinearizationOpPoint(sol, 0.5; op = Dict(b => a)))
    @test mats.A ≈ [-3.0;;]
    ress, _, _ = linearize(sys, Num[], [xa]; op = LinearizationOpPoint(sol, [0.25, 0.5]; op = Dict(b => a)))
    @test ress[1].A ≈ [3.0;;]
    @test ress[2].A ≈ [-3.0;;]
end

@testset "Values of a solution that do not determine the operating point" begin
    import OrdinaryDiffEqTsit5, OrdinaryDiffEqRosenbrock, OrdinaryDiffEqNonlinearSolve
    affect(f, modified) = ModelingToolkit.ImperativeAffect((m, o, c, i) -> f(); modified)

    # A parameter omitted from `save_idxs` has no history in the solution.
    @variables x(t) = 1.0 z(t) [irreducible = true] u(t) [input = true] y(t) [output = true]
    @discretes q(t) r(t)
    event = ModelingToolkit.SymbolicDiscreteCallback([0.5], affect(() -> (; q = 3.0, r = 4.0), (; q, r)))
    @named source = System(
        [D(x) ~ -x, 0 ~ z^3 + z - x], t, [x, z, q, r], [];
        discrete_events = [event], initial_conditions = [q => 1.0, r => 2.0], guesses = [z => 1.0]
    )
    sol = solve(ODEProblem(mtkcompile(source), [], (0.0, 1.0)), OrdinaryDiffEqRosenbrock.Rodas5P(); save_idxs = [x, q])
    @named target = System(
        [D(x) ~ -x + u, y ~ q * x^2 + u^2 + r], t, [x, u, y, q, r], [];
        discrete_events = [event], initial_conditions = [q => 1.0, r => 2.0]
    )
    @test_throws ArgumentError linearize(target, [u], [y]; op = LinearizationOpPoint(sol, 0.25; op = Dict(r => 2.0, u => x + r)))
    mats, _, _ = linearize(target, [u], [y]; op = LinearizationOpPoint(sol, 0.25; op = Dict(r => 2.0, u => x)))
    @test mats.D ≈ [2exp(-0.25);;] rtol = 1.0e-4

    # A bound parameter and an array index that depend on a parameter without a value at 0.25.
    @variables x(t) = 1.0 u(t) [input = true] y(t) [output = true] s(t)
    @discretes q(t) = 1.0 i(t)::Int = 1
    @parameters p = 2q table[1:2] = [10.0, 25.0]
    event = ModelingToolkit.SymbolicDiscreteCallback(
        [0.5], affect(() -> (; q = 3.0, i = 2), (; q, i)); iv = t, initialize_save_discretes = false
    )
    @named source = System([D(x) ~ -x, s ~ x + table[i]], t, [x, s], [p, q, i, table]; discrete_events = [event])
    sol = solve(ODEProblem(mtkcompile(source), [], (0.0, 1.0)), OrdinaryDiffEqTsit5.Tsit5())
    @named target = System([D(x) ~ -x + u, y ~ u^2 + x], t)
    for v in (p, s, table[i])
        @test_throws ArgumentError linearize(target, [u], [y]; op = LinearizationOpPoint(sol, 0.25; op = Dict(u => v)))
    end
    # After the event, `i = 2` and `s = x + table[2]`. `linearize_hybrid` disregards the
    # parameters of the solution that the target model does not contain.
    part = linearize_hybrid(target, [u], [y]; op = LinearizationOpPoint(sol, 0.75; op = Dict(u => s))).partitions[1]
    @test part.D ≈ [2(exp(-0.75) + 25.0);;] rtol = 1.0e-4

    # A solution that saves no value of a discrete parameter supplies the value it holds.
    @variables x(t) = 1.0 y(t) [output = true]
    @discretes q(t)
    event = ModelingToolkit.SymbolicDiscreteCallback([0.5], [q ~ 10.0]; discrete_parameters = [q], iv = t)
    @named sys = System([D(x) ~ -q * x, y ~ x], t, [x, y, q], []; discrete_events = [event], initial_conditions = [q => 1.0])
    prob = ODEProblem(mtkcompile(sys; outputs = [y]), [], (0.0, 1.0); save_discretes = false)
    sol = solve(prob, OrdinaryDiffEqTsit5.Tsit5())
    mats, _, _ = linearize(sys, Num[], [y]; op = LinearizationOpPoint(sol, 1.0))
    @test mats.A ≈ [-10.0;;]
end

@testset "Array literals and array elements in the operating point of a solution" begin
    import OrdinaryDiffEqTsit5
    @discretes a(t)[1:2]
    @parameters b[1:2]
    @variables xa(t) = 1.0
    event = ModelingToolkit.SymbolicDiscreteCallback(
        [0.5], [a ~ [3.0, 4.0]]; discrete_parameters = [a], iv = t, initialize_save_discretes = false
    )
    @named sys = System([D(xa) ~ xa * (a[1] + b[2])], t; discrete_events = [event])
    prob = ODEProblem(mtkcompile(sys), [a => [1.0, 2.0], b => [0.0, 0.0]], (0.0, 1.0))
    sol = solve(prob, OrdinaryDiffEqTsit5.Tsit5())
    # The elements of an array literal are evaluated from the solution, not from the values in `op`.
    for value in (a, [a[1], a[2]])
        mats, _, _ = linearize(sys, Num[], [xa]; op = LinearizationOpPoint(sol, 0.5; op = Dict(a => [7.0, 7.0], b => value)))
        @test mats.A ≈ [11.0;;]
    end
    # The elements of an array without a value at 0.25 can be given individually.
    mats, _, _ = linearize(sys, Num[], [xa]; op = LinearizationOpPoint(sol, 0.25; op = Dict(a[1] => 1.0, a[2] => 2.0, b => [0.0, 0.0])))
    @test mats.A ≈ [1.0;;]
end

@testset "Signed zero as the time of an event" begin
    import OrdinaryDiffEqTsit5
    @variables x(t) = 1.0 u(t) [input = true] y(t) [output = true]
    @discretes q(t)
    event = ModelingToolkit.SymbolicDiscreteCallback(
        [0.0], [q ~ 3.0, x ~ 5.0]; discrete_parameters = [q], iv = t
    )
    @named sys = System(
        [D(x) ~ -x + u, y ~ q * x^2 + u^2], t, [x, u, y, q], [];
        discrete_events = [event], initial_conditions = [q => 1.0]
    )
    ssys = mtkcompile(sys; inputs = [u], outputs = [y])
    sol = solve(ODEProblem(ssys, [u => 0.0], (-1.0, 1.0)), OrdinaryDiffEqTsit5.Tsit5(); tstops = [0.0])
    for τ in (0.0, -0.0)
        mats, _, _ = linearize(sys, [u], [y]; op = LinearizationOpPoint(sol, τ; op = Dict(u => q)))
        @test mats.C ≈ [30.0;;] rtol = 1.0e-6
        @test mats.D ≈ [6.0;;] rtol = 1.0e-6
    end
end
