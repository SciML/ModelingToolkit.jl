using ModelingToolkitBase, DiffEqBase, JumpProcesses, Test, LinearAlgebra
using SymbolicIndexingInterface, OrderedCollections
using Random, StableRNGs, NonlinearSolve
using OrdinaryDiffEq, StochasticDiffEq, Statistics
using ModelingToolkitBase: t_nounits as t, D_nounits as D
using BenchmarkTools
using Accessors: @reset
using Symbolics: SymbolicT, unwrap
import SymbolicIndexingInterface as SII
MT = ModelingToolkitBase

rng = StableRNG(12345)

# basic MT SIR model with tweaks
@parameters β γ
@constants h = 1
@variables S(t) I(t) R(t)
rate₁ = β * S * I * h
affect₁ = [S ~ Pre(S) - 1 * h, I ~ Pre(I) + 1]
rate₂ = γ * I + t
affect₂ = [I ~ Pre(I) - 1, R ~ Pre(R) + 1]
j₁ = ConstantRateJump(rate₁, affect₁)
j₂ = VariableRateJump(rate₂, affect₂)
@named js = JumpSystem([j₁, j₂], t, [S, I, R], [β, γ, h])
unknowntoid = Dict(MT.value(unknown) => i for (i, unknown) in enumerate(unknowns(js)))
mtjump1 = MT.assemble_crj(js, j₁, unknowntoid)
mtjump2 = MT.assemble_vrj(js, j₂, unknowntoid)

# doc version
rate1(u, p, t) = (0.1 / 1000.0) * u[1] * u[2]
function affect1!(integrator)
    integrator.u[1] -= 1
    return integrator.u[2] += 1
end
jump1 = ConstantRateJump(rate1, affect1!)
rate2(u, p, t) = 0.01u[2] + t
function affect2!(integrator)
    integrator.u[2] -= 1
    return integrator.u[3] += 1
end
jump2 = VariableRateJump(rate2, affect2!)

# test crjs
u = [100, 9, 5]
p = (0.1 / 1000, 0.01, 1)
tf = 1.0
mutable struct TestInt{U, V, T}
    u::U
    p::V
    t::T
end
SII.state_values(x::TestInt) = x.u
SII.parameter_values(x::TestInt) = x.p
SII.current_time(x::TestInt) = x.t
mtintegrator = TestInt(u, p, tf)
integrator = TestInt(u, p, tf)
@test abs(mtjump1.rate(u, p, tf) - jump1.rate(u, p, tf)) < 10 * eps()
@test abs(mtjump2.rate(u, p, tf) - jump2.rate(u, p, tf)) < 10 * eps()
mtjump1.affect!(mtintegrator)
jump1.affect!(integrator)
@test all(integrator.u .== mtintegrator.u)
mtintegrator.u .= u;
integrator.u .= u;
mtjump2.affect!(mtintegrator)
jump2.affect!(integrator)
@test all(integrator.u .== mtintegrator.u)

# test MT can make and solve a jump problem
rate₃ = γ * I * h
affect₃ = [I ~ Pre(I) * h - 1, R ~ Pre(R) + 1]
j₃ = ConstantRateJump(rate₃, affect₃)
@named js2 = JumpSystem([j₁, j₃], t, [S, I, R], [β, γ, h])
js2 = complete(js2)
u₀ = [999, 1, 0];
tspan = (0.0, 250.0);
u₀map = [S => 999, I => 1, R => 0]
parammap = [β => 0.1 / 1000, γ => 0.01]
jprob = JumpProblem(
    js2, [u₀map; parammap], tspan; aggregator = Direct(),
    save_positions = (false, false)
)
p = parameter_values(jprob)
@test jprob.prob isa DiscreteProblem
Nsims = 1000
function getmean(jprob, Nsims; use_stepper = true)
    m = 0.0
    for i in 1:Nsims
        i % 200 == 0 && @info i
        sol = use_stepper ? solve(jprob, SSAStepper(); rng) : solve(jprob; rng)
        m += sol[end, end]
    end
    return m / Nsims
end
m = getmean(jprob, Nsims)

# test auto-alg selection works
jprobb = JumpProblem(js2, [u₀map; parammap], tspan; save_positions = (false, false))
mb = getmean(jprobb, Nsims; use_stepper = false)
@test abs(m - mb) / m < 0.01

@variables S2(t)
obs = [S2 ~ 2 * S]
@named js2b = JumpSystem([j₁, j₃], t, [S, I, R], [β, γ, h], observed = obs)
js2b = complete(js2b)
jprob = JumpProblem(
    js2b, [u₀map; parammap], tspan; aggregator = Direct(),
    save_positions = (false, false)
)
@test jprob.prob isa DiscreteProblem
sol = solve(jprob, SSAStepper(); saveat = tspan[2] / 10, rng)
@test all(2 .* sol[S] .== sol[S2])

# test save_positions is working
jprob = JumpProblem(
    js2, [u₀map; parammap], tspan; aggregator = Direct(),
    save_positions = (false, false)
)
sol = solve(jprob, SSAStepper(); saveat = 1.0, rng)
@test all((sol.t) .== collect(0.0:tspan[2]))

#test the MT JumpProblem rates/affects are correct
rate2(u, p, t) = 0.01u[2]
jump2 = ConstantRateJump(rate2, affect2!)
mtjumps = jprob.discrete_jump_aggregation
@test abs(mtjumps.rates[1](u, p, tf) - jump1.rate(u, p, tf)) < 10 * eps()
@test abs(mtjumps.rates[2](u, p, tf) - jump2.rate(u, p, tf)) < 10 * eps()

@reset mtintegrator.p = parameter_values(jprob)
mtjumps.affects![1](mtintegrator)
jump1.affect!(integrator)
@test all(integrator.u .== mtintegrator.u)
mtintegrator.u .= u;
integrator.u .= u;
mtjumps.affects![2](mtintegrator)
jump2.affect!(integrator)
@test all(integrator.u .== mtintegrator.u)

# direct vers
p = (0.1 / 1000, 0.01)
prob = DiscreteProblem([999, 1, 0], (0.0, 250.0), p)
r1(u, p, t) = (0.1 / 1000.0) * u[1] * u[2]
function a1!(integrator)
    integrator.u[1] -= 1
    return integrator.u[2] += 1
end
j1 = ConstantRateJump(r1, a1!)
r2(u, p, t) = 0.01u[2]
function a2!(integrator)
    integrator.u[2] -= 1
    return integrator.u[3] += 1
end
j2 = ConstantRateJump(r2, a2!)
jset = JumpSet((), (j1, j2), nothing, nothing)
jprob = JumpProblem(prob, Direct(), jset; save_positions = (false, false))
m2 = getmean(jprob, Nsims)

# test JumpSystem solution agrees with direct version
@test abs(m - m2) / m < 0.01

# mass action jump tests for SIR model
maj1 = SymbolicMassActionJump(2 * β / 2, [S => 1, I => 1], [S => -1, I => 1])
maj2 = SymbolicMassActionJump(γ, [I => 1], [I => -1, R => 1])
@named js3 = JumpSystem([maj1, maj2], t, [S, I, R], [β, γ])
js3 = complete(js3)
jprob = JumpProblem(js3, [u₀map; parammap], tspan; aggregator = Direct())
@test jprob.prob isa DiscreteProblem
m3 = getmean(jprob, Nsims)
@test abs(m - m3) / m < 0.01

# maj jump test with various dep graphs
@named js3b = JumpSystem([maj1, maj2], t, [S, I, R], [β, γ])
js3b = complete(js3b)
jprobb = JumpProblem(js3b, [u₀map; parammap], tspan; aggregator = NRM())
@test jprobb.prob isa DiscreteProblem
m4 = getmean(jprobb, Nsims)
@test abs(m - m4) / m < 0.01
jprobc = JumpProblem(js3b, [u₀map; parammap], tspan; aggregator = RSSA())
@test jprobc.prob isa DiscreteProblem
m4 = getmean(jprobc, Nsims)
@test abs(m - m4) / m < 0.01

# mass action jump tests for other reaction types (zero order, decay)
maj1 = SymbolicMassActionJump(2.0, [0 => 1], [S => 1])
maj2 = SymbolicMassActionJump(γ, [S => 1], [S => -1])
@named js4 = JumpSystem([maj1, maj2], t, [S], [β, γ])
js4 = complete(js4)
jprob = JumpProblem(
    js4, [S => 999, β => 100.0, γ => 0.01], (0, 1000.0); aggregator = Direct()
)
@test jprob.prob isa DiscreteProblem
m4 = getmean(jprob, Nsims)
@test abs(m4 - 2.0 / 0.01) * 0.01 / 2.0 < 0.01

# test second order rx runs
maj1 = SymbolicMassActionJump(2.0, [0 => 1], [S => 1])
maj2 = SymbolicMassActionJump(γ, [S => 2], [S => -1])
@named js4 = JumpSystem([maj1, maj2], t, [S], [β, γ])
js4 = complete(js4)
jprob = JumpProblem(
    js4, [S => 999, β => 100.0, γ => 0.01], (0, 1000.0); aggregator = Direct()
)
@test jprob.prob isa DiscreteProblem
sol = solve(jprob, SSAStepper(); rng);

# issue #819
@testset "Combined system name collisions" begin
    sys1 = JumpSystem([maj1, maj2], t, [S], [β, γ], name = :sys1)
    sys2 = JumpSystem([maj1, maj2], t, [S], [β, γ], name = :sys1)
    @test_throws ModelingToolkitBase.NonUniqueSubsystemsError JumpSystem(
        [sys1.γ ~ sys2.γ], t, [], [],
        systems = [sys1, sys2], name = :foo
    )
end

# test if param mapper is setup correctly for callbacks
@testset "Parammapper with callbacks" begin
    @parameters k1 k2 k3
    @variables A(t) B(t)
    maj1 = SymbolicMassActionJump(k1 * k3, [0 => 1], [A => -1, B => 1])
    maj2 = SymbolicMassActionJump(k2, [B => 1], [A => 1, B => -1])
    @named js5 = JumpSystem([maj1, maj2], t, [A, B], [k1, k2, k3])
    js5 = complete(js5)
    p = [k1 => 2.0, k2 => 0.0, k3 => 0.5]
    u₀ = [A => 100, B => 0]
    tspan = (0.0, 2000.0)
    jprob = JumpProblem(
        js5, [u₀; p], tspan; aggregator = Direct(), save_positions = (false, false)
    )
    @test jprob.prob isa DiscreteProblem
    # The definition stores no rates: the aggregator's working rates are filled at `init`.
    @test jprob.massaction_jump.scaled_rates === nothing
    init(jprob, SSAStepper())
    @test jprob.discrete_jump_aggregation.maj_rates == [1.0, 0.0]

    pcondit(u, t, integrator) = t == 1000.0
    function paffect!(integrator)
        integrator.ps[k1] = 0.0
        integrator.ps[k2] = 1.0
        reset_aggregated_jumps!(integrator)
    end
    cb = DiscreteCallback(pcondit, paffect!)
    sol = solve(jprob, SSAStepper(); tstops = [1000.0], callback = cb, rng)
    @test sol.u[end][1] == 100
end

# observed variable handling
@testset "Observed handling tests" begin
    @variables OBS(t)
    @named js5 = JumpSystem([maj1, maj2], t, [S], [β, γ]; observed = [OBS ~ 2 * S * h])
    OBS2 = OBS
    @test isequal(OBS2, @nonamespace js5.OBS)
    @unpack OBS = js5
    @test isequal(OBS2, OBS)
end

# test to make sure dep graphs are correct
@testset "Dependency graph tests" begin
    # A + 2X --> 3X
    # 3X --> A + 2X
    # B --> X
    # X --> B
    @variables A(t) X(t) B(t)
    jumps = [
        SymbolicMassActionJump(1.0, [A => 1, X => 2], [A => -1, X => 1]),
        SymbolicMassActionJump(1.0, [X => 3], [A => 1, X => -1]),
        SymbolicMassActionJump(1.0, [B => 1], [B => -1, X => 1]),
        SymbolicMassActionJump(1.0, [X => 1], [B => 1, X => -1]),
    ]
    @named js = JumpSystem(jumps, t, [A, X, B], [])
    jdeps = asgraph(js; eqs = MT.jumps(js))
    vdeps = variable_dependencies(js; eqs = MT.jumps(js))
    vtoj = jdeps.badjlist
    @test vtoj == [[1], [1, 2, 4], [3]]
    jtov = vdeps.badjlist
    @test jtov == [[1, 2], [1, 2], [2, 3], [2, 3]]
    jtoj = eqeq_dependencies(jdeps, vdeps).fadjlist
    @test jtoj == [[1, 2, 4], [1, 2, 4], [1, 2, 3, 4], [1, 2, 3, 4]]
end

# The same maps with array unknowns scalarized by hand: elements of a vector and of a matrix,
# before and after a scalar unknown. The maps index variables by position in the state.
@testset "Dependency graphs with scalarized array unknowns" begin
    @variables A(t) X(t)[1:2] Y(t)[1:2, 1:2]
    @parameters k
    # mass action jumps first, as the aggregators number them
    jumps = [
        SymbolicMassActionJump(k, [X[1] => 1], [X[1] => -1, X[2] => 1]),
        SymbolicMassActionJump(k, [X[2] => 1, A => 1], [X[2] => -1, A => -1, Y[2, 1] => 1]),
        ConstantRateJump(k * (X[1] + X[2]), [A ~ Pre(A) + 1]),
        ConstantRateJump(k * Y[1, 2] * A, [A ~ Pre(A) - 1]),
    ]
    @named js = JumpSystem(jumps, t, [collect(X); A; vec(collect(Y))], [k])
    js = complete(js)
    @test isequal(unknowns(js), MT.flat_unknowns(js))

    # the variables each jump's rate depends on and the variables each jump changes
    depends = [[X[1]], [X[2], A], [X[1], X[2]], [Y[1, 2], A]]
    changes = [[X[1], X[2]], [X[2], A, Y[2, 1]], [A], [A]]
    idxs(vars) = sort!([variable_index(js, v) for v in vars])
    vtoj = [findall(vars -> i in idxs(vars), depends) for i in 1:length(unknowns(js))]
    jtov = [idxs(vars) for vars in changes]
    jtoj = [findall(vars -> !isdisjoint(idxs(vars), idxs(c)), depends) for c in changes]

    jdeps = asgraph(js; eqs = MT.jumps(js))
    vdeps = variable_dependencies(js; eqs = MT.jumps(js))
    @test jdeps.badjlist == vtoj
    @test vdeps.badjlist == jtov
    @test eqeq_dependencies(jdeps, vdeps).fadjlist == jtoj
end

# `JumpProblem` rejects unscalarized array unknowns, whose flat state the jump and event code
# doesn't index correctly. With the unknowns scalarized, the aggregators that use dependency
# maps must update every rate a jump changes.
@testset "Array unknowns: rejected unless scalarized" begin
    @variables V(t) A(t) X(t)[1:2] B(t)
    @parameters k
    # both mass action jumps consume the single X[2], after which their rates and the rate of
    # the constant rate jump, which uses both elements of `X`, must be zero
    jumps = [
        SymbolicMassActionJump(k, [X[2] => 1], [X[2] => -1, A => 1]),
        SymbolicMassActionJump(k, [X[2] => 1], [X[2] => -1]),
        ConstantRateJump(k * (X[1] + X[2]), [B ~ Pre(B) + 1]),
    ]
    op = [A => 0, X => [0, 1], B => 0, k => 1.0]
    tspan = (0.0, 50.0)

    @named arraysys = JumpSystem(jumps, t, [A, X, B], [k])
    arraysys = complete(arraysys)
    @test_throws ArgumentError JumpProblem(arraysys, op, tspan)
    @test_throws ArgumentError JumpProblem(arraysys, op, tspan; check_compatibility = false)
    @named hybridsys = JumpSystem([D(V) ~ 1; jumps], t, [V, A, X, B], [k])
    hybridsys = complete(hybridsys)
    @test_throws ArgumentError JumpProblem(hybridsys, [op; V => 0.0], tspan)

    @named sys = JumpSystem(jumps, t, [A; collect(X); B], [k])
    sys = complete(sys)
    aggregators = (
        JumpProcesses.NullAggregator(), Direct(), NRM(), SortingDirect(), RDirect(),
        DirectCR(), CCNRM(), RSSA(), RSSACR(), Coevolve(),
    )
    for aggregator in aggregators, _ in 1:3
        sol = solve(JumpProblem(sys, op, tspan; aggregator), SSAStepper(); rng)
        x2 = sol[X[2]]
        @test all(>=(0), x2)
        @test x2[end] == 0
        @test sol[A][end] <= 1
        # B stops changing once X[2], and so all of X, is zero
        b = sol[B][findfirst(iszero, x2):end]
        @test all(==(b[1]), b)
    end
end

# Create JumpProblems for systems without parameters
# Issue#2559
@parameters k
@variables X(t)
rate = k
affect = [X ~ X - 1]

crj = ConstantRateJump(1.0, [X ~ Pre(X) - 1])
js1 = complete(JumpSystem([crj], t, [X], [k]; name = :js1))
js2 = complete(JumpSystem([crj], t, [X], []; name = :js2))

maj = SymbolicMassActionJump(1.0, [X => 1], [X => -1])
js3 = complete(JumpSystem([maj], t, [X], [k]; name = :js2))
js4 = complete(JumpSystem([maj], t, [X], []; name = :js3))

u0 = [X => 10]
tspan = (0.0, 1.0)
ps = [k => 1.0]

@test_nowarn jp1 = JumpProblem(js1, [u0; ps], tspan; aggregator = Direct())
@test_nowarn jp2 = JumpProblem(js2, u0, tspan; aggregator = Direct())
@test_nowarn jp3 = JumpProblem(js3, [u0; ps], tspan; aggregator = Direct())
@test_nowarn jp4 = JumpProblem(js4, u0, tspan; aggregator = Direct())

# Ensure `mtkcompile` (and `@mtkcompile`) works on JumpSystem (by doing nothing)
# Issue#2558
@parameters k
@variables X(t)
rate = k
affect = [X ~ Pre(X) - 1]

j1 = ConstantRateJump(k, [X ~ Pre(X) - 1])
@test_nowarn @mtkcompile js1 = JumpSystem([j1], t, [X], [k])

# test correct autosolver is selected, which implies appropriate dep graphs are available
@testset "Autosolver test" begin
    @parameters k
    @variables X(t)
    rate = k
    affect = [X ~ Pre(X) - 1]
    j1 = ConstantRateJump(k, [X ~ Pre(X) - 1])

    Nv = [1, JumpProcesses.USE_DIRECT_THRESHOLD + 1, JumpProcesses.USE_RSSA_THRESHOLD + 1]
    algtypes = [Direct, RSSA, RSSACR]
    for (N, algtype) in zip(Nv, algtypes)
        @named jsys = JumpSystem([deepcopy(j1) for _ in 1:N], t, [X], [k])
        jsys = complete(jsys)
        jprob = JumpProblem(jsys, [X => 10, k => 1], (0.0, 10.0))
        @test jprob.aggregator isa algtype
    end
end

# basic VariableRateJump test
@testset "VRJ test" begin
    N = 1000  # number of simulations for testing solve accuracy
    Random.seed!(rng, 1111)
    @variables A(t) B(t) C(t)
    @parameters k
    vrj = VariableRateJump(k * (sin(t) + 1), [A ~ Pre(A) + 1, C ~ Pre(C) + 2])
    js = complete(JumpSystem([vrj], t, [A, C], [k]; name = :js, observed = [B ~ C * A]))
    jprob = JumpProblem(
        js, [A => 0, C => 0, k => 1], (0.0, 10.0); aggregator = Direct()
    )
    @test jprob.prob isa ODEProblem
    sol = solve(jprob, Tsit5(); rng)

    # test observed and symbolic indexing work
    @test all(sol[:A] .* sol[:C] .== sol[:B])

    dt = 1.0
    tv = range(0.0, 10.0; step = 1.0)
    cmean = zeros(11)
    for n in 1:N
        sol = solve(jprob, Tsit5(); save_everystep = false, saveat = dt, rng)
        cmean += Array(sol(tv; idxs = :C))
    end
    cmean ./= N

    vrjrate(u, p, t) = p[1] * (sin(t) + 1)
    function vrjaffect!(integ)
        integ.u[1] += 1
        integ.u[2] += 2
        nothing
    end
    vrj2 = VariableRateJump(vrjrate, vrjaffect!)
    oprob2 = ODEProblem((du, u, p, t) -> (du .= 0; nothing), [0, 0], (0.0, 10.0), (1.0,))
    jprob2 = JumpProblem(oprob2, Direct(), vrj2)
    cmean2 = zeros(11)
    for n in 1:N
        sol2 = solve(jprob2, Tsit5(); saveat = dt, rng)
        cmean2 += Array(sol2(tv; idxs = 2))
    end
    cmean2 ./= N

    @test all(abs.(cmean .- cmean2) .<= 0.1 .* cmean)
end

# collect_vars! tests for jumps
@testset "`collect_vars!` for jumps" begin
    @variables x1(t) x2(t) x3(t) x4(t) x5(t)
    @parameters p1 p2 p3 p4 p5
    j1 = ConstantRateJump(p1, [x1 ~ Pre(x1) + 1])
    j2 = SymbolicMassActionJump(p2, [x2 => 1], [x3 => -1])
    j3 = VariableRateJump(p3, [x3 ~ Pre(x3) + 1, x4 ~ Pre(x4) + 1])
    j4 = SymbolicMassActionJump(p4 * p5, [x1 => 1, x5 => 1], [x1 => -1, x5 => -1, x2 => 1])
    us = OrderedSet{SymbolicT}()
    ps = OrderedSet{SymbolicT}()
    iv = unwrap(t)

    MT.collect_vars!(us, ps, j1, iv)
    @test issetequal(us, [x1])
    @test issetequal(ps, [p1])

    empty!(us)
    empty!(ps)
    MT.collect_vars!(us, ps, j2, iv)
    @test issetequal(us, [x2, x3])
    @test issetequal(ps, [p2])

    empty!(us)
    empty!(ps)
    MT.collect_vars!(us, ps, j3, iv)
    @test issetequal(us, [x3, x4])
    @test issetequal(ps, [p3])

    empty!(us)
    empty!(ps)
    MT.collect_vars!(us, ps, j4, iv)
    @test issetequal(us, [x1, x5, x2])
    @test issetequal(ps, [p4, p5])
end

# scoping tests
@testset "Scoping tests" begin
    @variables x1(t) x2(t) x3(t) x4(t)
    x2 = ParentScope(x2)
    x3 = ParentScope(ParentScope(x3))
    x4 = GlobalScope(x4)
    @parameters p1 p2 p3 p4
    p2 = ParentScope(p2)
    p3 = ParentScope(ParentScope(p3))
    p4 = GlobalScope(p4)

    j1 = ConstantRateJump(p1, [x1 ~ Pre(x1) + 1])
    j2 = SymbolicMassActionJump(p2, [x2 => 1], [x3 => -1])
    j3 = VariableRateJump(p3, [x3 ~ Pre(x3) + 1, x4 ~ Pre(x4) + 1])
    j4 = SymbolicMassActionJump(p4 * p4, [x1 => 1, x4 => 1], [x1 => -1, x4 => -1, x2 => 1])
    @named js = JumpSystem([j1, j2, j3, j4], t, [x1, x2, x3, x4], [p1, p2, p3, p4])

    us = OrderedSet{SymbolicT}()
    ps = OrderedSet{SymbolicT}()
    iv = unwrap(t)
    MT.collect_scoped_vars!(us, ps, js, iv)
    @test issetequal(us, [x2])
    @test issetequal(ps, [p2])

    empty!.((us, ps))
    MT.collect_scoped_vars!(us, ps, js, iv; depth = 0)
    @test issetequal(us, [x1])
    @test issetequal(ps, [p1])

    empty!.((us, ps))
    MT.collect_scoped_vars!(us, ps, js, iv; depth = 1)
    @test issetequal(us, [x2])
    @test issetequal(ps, [p2])

    empty!.((us, ps))
    MT.collect_scoped_vars!(us, ps, js, iv; depth = 2)
    @test issetequal(us, [x3])
    @test issetequal(ps, [p3])

    empty!.((us, ps))
    MT.collect_scoped_vars!(us, ps, js, iv; depth = -1)
    @test issetequal(us, [x4])
    @test issetequal(ps, [p4])
end

# PDMP test
@testset "PDMP test" begin
    seed = 1111
    @variables X(t) Y(t)
    @parameters k1 k2
    vrj1 = VariableRateJump(k1 * X, [X ~ Pre(X) - 1]; save_positions = (false, false))
    vrj2 = VariableRateJump(k1, [Y ~ Pre(Y) + 1]; save_positions = (false, false))
    eqs = [D(X) ~ k2, D(Y) ~ -k2 / 10 * Y]
    @named jsys = JumpSystem([vrj1, vrj2, eqs[1], eqs[2]], t, [X, Y], [k1, k2])
    jsys = complete(jsys)
    X0 = 0.0
    Y0 = 3.0
    u0 = [X => X0, Y => Y0]
    k1val = 1.0
    k2val = 20.0
    p = [k1 => k1val, k2 => k2val]
    tspan = (0.0, 10.0)
    jprob = JumpProblem(jsys, [u0; p], tspan; save_positions = (false, false))

    times = range(0.0, tspan[2], length = 100)
    Nsims = 4000
    Xv = zeros(length(times))
    Yv = zeros(length(times))
    for n in 1:Nsims
        sol = solve(jprob, Tsit5(); saveat = times, rng = StableRNG(seed))
        Xv .+= sol[1, :]
        Yv .+= sol[2, :]
        seed += 1
    end
    Xv ./= Nsims
    Yv ./= Nsims

    Xact(t) = X0 * exp(-k1val * t) + (k2val / k1val) * (1 - exp(-k1val * t))
    function Yact(t)
        Y0 * exp(-k2val / 10 * t) + (k1val / (k2val / 10)) * (1 - exp(-k2val / 10 * t))
    end
    @test all(abs.(Xv .- Xact.(times)) .<= 0.05 .* Xv)
    @test all(abs.(Yv .- Yact.(times)) .<= 0.1 .* Yv)
end

# that mixes ODEs and jump types, and then contin events
@testset "ODEs + Jumps + Continuous events" begin
    seed = 1111
    @variables X(t) Y(t)
    @parameters α β
    vrj = VariableRateJump(β * X, [X ~ Pre(X) - 1]; save_positions = (false, false))
    crj = ConstantRateJump(β * Y, [Y ~ Pre(Y) - 1])
    maj = SymbolicMassActionJump(α, [0 => 1], [Y => 1])
    eqs = [D(X) ~ α * (1 + Y)]
    @named jsys = JumpSystem([maj, crj, vrj, eqs[1]], t, [X, Y], [α, β])
    jsys = complete(jsys)
    p = (α = 6.0, β = 2.0, X₀ = 2.0, Y₀ = 1.0)
    u0map = [X => p.X₀, Y => p.Y₀]
    pmap = [α => p.α, β => p.β]
    tspan = (0.0, 20.0)
    jprob = JumpProblem(jsys, [u0map; pmap], tspan; save_positions = (false, false))
    times = range(0.0, tspan[2], length = 100)
    Nsims = 4000
    Xv = zeros(length(times))
    Yv = zeros(length(times))
    for n in 1:Nsims
        sol = solve(jprob, Tsit5(); saveat = times, rng = StableRNG(seed))
        Xv .+= sol[1, :]
        Yv .+= sol[2, :]
        seed += 1
    end
    Xv ./= Nsims
    Yv ./= Nsims

    function Yf(t, p)
        local α, β, X₀, Y₀ = p
        return (α / β) + (Y₀ - α / β) * exp(-β * t)
    end
    function Xf(t, p)
        local α, β, X₀, Y₀ = p
        return (α / β) + (α^2 / β^2) + α * (Y₀ - α / β) * t * exp(-β * t) +
            (X₀ - α / β - α^2 / β^2) * exp(-β * t)
    end
    Xact = [Xf(t, p) for t in times]
    Yact = [Yf(t, p) for t in times]
    @test all(abs.(Xv .- Xact) .<= 0.05 .* Xv)
    @test all(abs.(Yv .- Yact) .<= 0.05 .* Yv)

    function affect!(mod, obs, ctx, integ)
        savevalues!(integ, true)
        terminate!(integ)
        (;)
    end
    cevents = [t ~ 0.2] => (; f = affect!)
    @named jsys = JumpSystem(
        [maj, crj, vrj, eqs[1]], t, [X, Y], [α, β];
        continuous_events = cevents
    )
    jsys = complete(jsys)
    tspan = (0.0, 200.0)
    jprob = JumpProblem(jsys, [u0map; pmap], tspan; save_positions = (false, false))
    Xsamp = 0.0
    Nsims = 4000
    for n in 1:Nsims
        sol = solve(jprob, Tsit5(); saveat = tspan[2], rng = StableRNG(seed))
        @test sol.retcode == ReturnCode.Terminated
        Xsamp += sol[1, end]
        seed += 1
    end
    Xsamp /= Nsims
    @test abs(Xsamp - Xf(0.2, p)) < 0.05 * Xf(0.2, p)
end

@testset "JumpProcess simulation should be Int64 valued (#3446)" begin
    @parameters p d
    @variables X(t)
    rate1 = p
    rate2 = X * d
    affect1 = [X ~ Pre(X) + 1]
    affect2 = [X ~ Pre(X) - 1]
    j1 = ConstantRateJump(rate1, affect1)
    j2 = ConstantRateJump(rate2, affect2)

    # Works.
    @mtkcompile js = JumpSystem([j1, j2], t, [X], [p, d])
    jprob = JumpProblem(
        js, [X => 15, p => 2.0, d => 0.5], (0.0, 10.0); aggregator = Direct(), u0_eltype = Int
    )
    sol = solve(jprob, SSAStepper())
    @test eltype(sol[X]) === Int64
end

@testset "Tuple operating points for pure jumps" begin
    @parameters rate
    @variables X(t)
    jump = ConstantRateJump(rate, [X ~ Pre(X) + 1])
    @mtkcompile sys = JumpSystem([jump], t, [X], [rate])
    tspan = (0.0, 10.0)
    # An odd integer above Float64's exact integer range detects premature promotion.
    x0 = Int64(2)^53 + 1
    @testset "$label" for (label, op) in (
            ("flat", (X => x0, rate => 2.5)),
            ("grouped", ([X => x0], [rate => 2.5])),
        )
        prob = JumpProblem(sys, op, tspan; aggregator = Direct(), u0_eltype = Int64)
        sol = solve(prob, SSAStepper(); rng = Random.Xoshiro(123))
        @test eltype(sol[X]) === Int64
        @test first(sol[X]) === x0
        @test last(sol[X]) > x0
        @test prob.ps[rate] === 2.5
    end
    prob = JumpProblem(sys, (X => 1.25f0, rate => 2.5f0), tspan; aggregator = Direct())
    sol = solve(prob, SSAStepper(); rng = Random.Xoshiro(123))
    @test first(sol[X]) === 1.25f0
    @test_throws ArgumentError JumpProblem(sys, ([X => 1], [rate => 2.5, X => 2]), tspan)
end

@testset "`remake` keeps an integer `u0`" begin
    @parameters p d Y0
    @variables X(t) Y(t) = Y0
    j1 = ConstantRateJump(p, [X ~ Pre(X) + 1])
    j2 = ConstantRateJump(d * X, [X ~ Pre(X) - 1])
    j3 = ConstantRateJump(d * Y, [Y ~ Pre(Y) - 1])
    @mtkcompile js = JumpSystem([j1, j2, j3], t, [X, Y], [p, d, Y0])
    ps = [p => 2.0, d => 0.5, Y0 => 10.0]
    jprob = JumpProblem(js, [X => 15; ps], (0.0, 10.0); aggregator = Direct(), u0_eltype = Int)
    @test jprob.prob.u0 isa Vector{Int}

    # `Y` is filled in from its default, the float parameter `Y0`.
    for u0 in ([X => 5], Dict(X => 5), (X => 5,), [:X => 5])
        jprob2 = remake(jprob; u0)
        @test jprob2.prob.u0 isa Vector{Int}
        @test jprob2[X] == 5
        @test jprob2[Y] == 10
    end
    jprob2 = remake(jprob; u0 = [X => 5], p = [Y0 => 4.0])
    @test jprob2.prob.u0 isa Vector{Int}
    @test jprob2[Y] == 4
    sol = solve(remake(jprob; u0 = [X => 5]), SSAStepper())
    @test sol.u[end] isa Vector{Int}

    # A float value in the map is converted to the integer type (and must be a whole number).
    jprob2 = remake(jprob; u0 = [X => 5.0])
    @test jprob2.prob.u0 isa Vector{Int}
    @test jprob2[X] == 5
    @test_throws InexactError remake(jprob; u0 = [X => 5.5])

    # A numeric `u0` gives a float `u0`, as does a float problem.
    @test eltype(remake(jprob; u0 = [5.0, 10.0]).prob.u0) == Float64
    fprob = JumpProblem(js, [X => 15; ps], (0.0, 10.0); aggregator = Direct())
    @test eltype(remake(fprob; u0 = [X => 5]).prob.u0) == Float64

    # A filled-in value that isn't a whole number can't be stored in an integer `u0`.
    @test_throws InexactError remake(jprob; u0 = [X => 5], p = [Y0 => 10.5])
end

@testset "Issue#3571: `remake(::JumpProblem)`" begin
    @variables X(t)
    @parameters a b
    eq = D(X) ~ a
    rate = b * X
    affect = [X ~ Pre(X) - 1]
    crj = ConstantRateJump(rate, affect)
    @named jsys = JumpSystem([crj, eq], t, [X], [a, b])
    jsys = complete(jsys)
    jprob = JumpProblem(jsys, [:X => 1.0, :a => 1.0, :b => 0.5], (0.0, 10.0))
    jprob2 = remake(jprob; u0 = [:X => 10.0])
    @test jprob2[X] ≈ 10.0
end

@testset "Proper substitution in `JumpSysMajParamWrapper`" begin
    @variables X(t)
    @parameters p d
    jump1 = SymbolicMassActionJump(exp(p), Pair{Num, Real}[], [X => 1])
    jump2 = ConstantRateJump(d * exp(X) * X, [X ~ Pre(X) - 1])
    @named sys = JumpSystem([jump1, jump2], t, [X], [p, d])
    sys = complete(sys)
    jprob = JumpProblem(sys, [:X => 0.1, :p => 1.0, :d => 2.0], (0.0, 1.0))
    # the aggregator's mass action rate is filled from the parameters at `init`
    init(jprob, SSAStepper())
    @test jprob.discrete_jump_aggregation.maj_rates[1] ≈ exp(1.0)
end

@testset "Issue#4216: Discrete events fire once in hybrid JumpProblems" begin
    @variables X(t)
    @parameters a b

    # Create ODE equation
    eq = D(X) ~ a

    # Create jump
    crj = ConstantRateJump(b * X, [X ~ Pre(X) - 1])

    # Discrete event: at t=1.0, add 5.0 to X
    discrete_event = [1.0] => [X ~ Pre(X) + 5.0]

    # Create hybrid JumpSystem with ODE + jump + discrete event
    @named jsys = JumpSystem([crj, eq], t, [X], [a, b]; discrete_events = [discrete_event])
    jsys = complete(jsys)

    # Create JumpProblem
    jprob = JumpProblem(jsys, [:X => 10.0, :a => 1.0, :b => 0.01], (0.0, 3.0))

    # Callback should NOT be stored in the underlying problem (only in JumpProblem)
    @test !haskey(jprob.prob.kwargs, :callback)
    @test haskey(jprob.kwargs, :callback)

    # Solve and verify discrete event fires exactly once
    sol = solve(jprob, Tsit5(); rng)
    X_before = sol(0.99; idxs = X)
    X_after = sol(1.01; idxs = X)
    change = X_after - X_before

    # The change should be approximately 5.0 (not ~10.0 which would indicate double firing)
    @test isapprox(change, 5.0, atol = 0.1)
end

@testset "Issue#4216: Continuous events not duplicated in hybrid JumpProblems" begin
    @variables X(t)
    @parameters a b

    # Create ODE equation: X grows linearly
    eq = D(X) ~ a

    # Create jump
    crj = ConstantRateJump(b * X, [X ~ Pre(X) - 1])

    # Continuous event: when X crosses 15.0, add 5.0 to X
    continuous_event = [X ~ 15.0] => [X ~ Pre(X) + 5.0]

    # Create hybrid JumpSystem with ODE + jump + continuous event
    @named jsys = JumpSystem(
        [crj, eq], t, [X], [a, b]; continuous_events = [continuous_event]
    )
    jsys = complete(jsys)

    # Create JumpProblem (starting at X=10, with a=10 so X grows quickly)
    jprob = JumpProblem(jsys, [:X => 10.0, :a => 10.0, :b => 0.001], (0.0, 3.0))

    # Callback should NOT be stored in the underlying problem (only in JumpProblem)
    @test !haskey(jprob.prob.kwargs, :callback)
    @test haskey(jprob.kwargs, :callback)

    # Solve - the continuous event should fire when X crosses 15.0
    sol = solve(jprob, Tsit5(); rng)

    # After crossing 15.0, X should jump by 5.0 (to ~20.0), not by 10.0 (which would be ~25.0)
    # With a=10, X reaches 15 at t≈0.5, then jumps to ~20, continues growing
    # At t=1.0, X should be around 20 + 5 = 25 (not 30 which would indicate double firing)
    X_at_1 = sol(1.0; idxs = X)

    # X starts at 10, grows at rate 10, crosses 15 at t≈0.5, jumps by 5 to ~20
    # Then continues growing: at t=1.0, X ≈ 20 + 10*(1.0-0.5) = 25
    # If event fired twice: X ≈ 25 + 10*(1.0-0.5) = 30
    @test X_at_1 < 28.0  # Should be ~25, not ~30
end

# Test save_positions kwarg is correctly forwarded to JumpProcesses for discrete jumps
# Note: save_positions to JumpProblem controls MAJs and CRJs only.
# VRJs have their own save_positions set at construction time.
@testset "save_positions kwarg forwarding" begin
    # Test 1: DiscreteProblem-based JumpProblem with MassActionJumps
    @testset "MassActionJump with DiscreteProblem" begin
        @variables A(t)
        @parameters k
        maj = SymbolicMassActionJump(k, [A => 1], [A => -1])
        @named jsys = JumpSystem([maj], t, [A], [k])
        jsys = complete(jsys)

        # With save_positions=(false, false) and saveat, should get exact number of points
        jprob = JumpProblem(
            jsys, [A => 100, k => 1.0], (0.0, 10.0);
            aggregator = Direct(), save_positions = (false, false)
        )
        @test jprob.prob isa DiscreteProblem

        # Verify save_positions reaches the aggregator
        @test jprob.discrete_jump_aggregation.save_positions == (false, false)

        # Solve with saveat and verify no extra points from jumps
        times = 0.0:1.0:10.0
        sol = solve(jprob, SSAStepper(); saveat = times, rng)
        @test length(sol.t) == length(times)
        @test all(sol.t .== collect(times))
    end

    # Test 2: DiscreteProblem-based JumpProblem with ConstantRateJumps
    @testset "ConstantRateJump with DiscreteProblem" begin
        @variables A(t)
        @parameters k
        crj = ConstantRateJump(k * A, [A ~ Pre(A) - 1])
        @named jsys = JumpSystem([crj], t, [A], [k])
        jsys = complete(jsys)

        jprob = JumpProblem(
            jsys, [A => 100, k => 0.1], (0.0, 10.0);
            aggregator = Direct(), save_positions = (false, false)
        )
        @test jprob.prob isa DiscreteProblem

        # Verify save_positions reaches the aggregator
        @test jprob.discrete_jump_aggregation.save_positions == (false, false)

        times = 0.0:1.0:10.0
        sol = solve(jprob, SSAStepper(); saveat = times, rng)
        @test length(sol.t) == length(times)
    end

    # Test 3: ODEProblem-based JumpProblem with VariableRateJumps only
    # VRJs have their own save_positions - the JumpProblem-level save_positions
    # should not cause an error (i.e., should not be passed to ODEProblem)
    @testset "VariableRateJump with ODEProblem" begin
        @variables A(t)
        @parameters k
        vrj = VariableRateJump(k * (1 + sin(t)), [A ~ Pre(A) + 1])
        @named jsys = JumpSystem([vrj], t, [A], [k])
        jsys = complete(jsys)

        # This previously errored because save_positions was passed to ODEProblem
        jprob = JumpProblem(
            jsys, [A => 0, k => 1.0], (0.0, 10.0);
            aggregator = Direct(), save_positions = (false, false)
        )
        @test jprob.prob isa ODEProblem

        # Verify save_positions is NOT in the ODEProblem kwargs (this was the bug)
        @test !haskey(jprob.prob.kwargs, :save_positions)

        # Should solve without error
        sol = solve(jprob, Tsit5(); rng)
        @test SciMLBase.successful_retcode(sol)
    end

    # Test 4: Hybrid system with ODEs and ConstantRateJumps
    @testset "Hybrid ODE + ConstantRateJump" begin
        @variables X(t)
        @parameters a b
        eq = D(X) ~ a
        crj = ConstantRateJump(b * X, [X ~ Pre(X) - 1])
        @named jsys = JumpSystem([crj, eq], t, [X], [a, b])
        jsys = complete(jsys)

        jprob = JumpProblem(
            jsys, [X => 10.0, a => 1.0, b => 0.1], (0.0, 10.0);
            save_positions = (false, false)
        )
        @test jprob.prob isa ODEProblem

        # Verify save_positions is NOT in the ODEProblem kwargs
        @test !haskey(jprob.prob.kwargs, :save_positions)

        # Verify save_positions reaches the discrete aggregator
        @test jprob.discrete_jump_aggregation.save_positions == (false, false)

        sol = solve(jprob, Tsit5(); rng)
        @test SciMLBase.successful_retcode(sol)

        times = 0.0:1.0:10.0
        sol = solve(jprob, Tsit5(); saveat = times, rng)
        @test length(sol.t) == length(times)
    end

    # Test 5: Hybrid system with ODEs, VRJs, CRJs, and MAJs
    # save_positions should reach the discrete aggregator for CRJs/MAJs
    # VRJs use their own save_positions from construction
    @testset "Hybrid ODE + all jump types" begin
        @variables X(t) Y(t)
        @parameters a b c d
        eq = D(X) ~ a
        # VRJ with its own save_positions
        vrj = VariableRateJump(b * (1 + sin(t)), [X ~ Pre(X) + 1]; save_positions = (false, false))
        crj = ConstantRateJump(c * Y, [Y ~ Pre(Y) - 1])
        maj = SymbolicMassActionJump(d, [0 => 1], [Y => 1])
        @named jsys = JumpSystem([vrj, crj, maj, eq], t, [X, Y], [a, b, c, d])
        jsys = complete(jsys)

        jprob = JumpProblem(
            jsys, [X => 0.0, Y => 10, a => 0.1, b => 0.5, c => 0.1, d => 1.0], (0.0, 10.0);
            save_positions = (false, false)
        )
        @test jprob.prob isa ODEProblem

        # Verify save_positions is NOT in the ODEProblem kwargs
        @test !haskey(jprob.prob.kwargs, :save_positions)

        # Verify save_positions reaches the discrete aggregator (for CRJs/MAJs)
        @test jprob.discrete_jump_aggregation.save_positions == (false, false)

        sol = solve(jprob, Tsit5(); rng)
        @test SciMLBase.successful_retcode(sol)

        # With all jumps having save_positions=(false,false), saveat should give exact points
        times = 0.0:1.0:10.0
        sol = solve(jprob, Tsit5(); saveat = times, rng)
        @test length(sol.t) == length(times)
    end

    # Test 6: Default save_positions for discrete jumps should be (true, true)
    @testset "Default save_positions for discrete jumps" begin
        @variables A(t)
        @parameters k
        maj = SymbolicMassActionJump(k, [A => 1], [A => -1])
        @named jsys = JumpSystem([maj], t, [A], [k])
        jsys = complete(jsys)

        # No save_positions specified - should default to (true, true) for discrete aggregator
        jprob = JumpProblem(jsys, [A => 100, k => 1.0], (0.0, 10.0))

        @test jprob.discrete_jump_aggregation.save_positions == (true, true)
    end
end

# Test that JumpProblem correctly detects brownians and creates SDEProblem
# Issue: JumpProblem was only checking get_noise_eqs(sys), not brownians(sys)
# Also tests that mtkcompile properly processes brownians for systems with jumps
@testset "JumpProblem with brownians creates SDEProblem" begin
    # Test 1: System with brownians and a mass action jump
    @testset "Brownians + MassActionJump" begin
        @variables X(t) = 10.0
        @parameters k = 1.0
        @brownians B

        # Equation with Brownian noise: dX = -k*X*dt + sqrt(k)*dB
        eqs = [D(X) ~ -k * X + sqrt(k) * B]

        # A simple mass action jump: X -> 0 with rate k
        jump = SymbolicMassActionJump(k, [X => 1], [X => -1])

        # Build the system with @mtkcompile - this properly processes brownians
        @mtkcompile sys = System(eqs, t; jumps = [jump])

        # After mtkcompile, brownians are converted to noise_eqs
        @test MT.get_noise_eqs(sys) !== nothing

        # Create JumpProblem - should create SDEProblem
        op = [X => 10.0, k => 1.0]
        tspan = (0.0, 1.0)
        jprob = JumpProblem(sys, op, tspan)

        # The underlying problem should be SDEProblem, not ODEProblem
        @test jprob.prob isa SDEProblem

        # Should be solvable without error
        sol = solve(jprob, SOSRI(); rng)
        @test SciMLBase.successful_retcode(sol)
    end

    # Test 2: System with brownians and a constant rate jump
    @testset "Brownians + ConstantRateJump" begin
        @variables X(t) = 5.0
        @parameters k = 0.5
        @brownians B

        eqs = [D(X) ~ k + 0.1 * B]
        crj = ConstantRateJump(k * X, [X ~ Pre(X) - 1])

        @mtkcompile sys = System(eqs, t; jumps = [crj])

        @test MT.get_noise_eqs(sys) !== nothing

        op = [X => 5.0, k => 0.5]
        tspan = (0.0, 1.0)
        jprob = JumpProblem(sys, op, tspan)

        @test jprob.prob isa SDEProblem

        sol = solve(jprob, SOSRI(); rng)
        @test SciMLBase.successful_retcode(sol)
    end

    # Test 3: System with brownians and a variable rate jump
    @testset "Brownians + VariableRateJump" begin
        @variables X(t) = 5.0
        @parameters k = 0.5
        @brownians B

        eqs = [D(X) ~ k + 0.1 * B]
        vrj = VariableRateJump(k * (1 + sin(t)), [X ~ Pre(X) + 1])

        @mtkcompile sys = System(eqs, t; jumps = [vrj])

        @test MT.get_noise_eqs(sys) !== nothing

        op = [X => 5.0, k => 0.5]
        tspan = (0.0, 1.0)
        jprob = JumpProblem(sys, op, tspan)

        @test jprob.prob isa SDEProblem

        sol = solve(jprob, SOSRI(); rng)
        @test SciMLBase.successful_retcode(sol)
    end

    # Test 4: System with brownians and multiple jump types
    @testset "Brownians + mixed jump types" begin
        @variables X(t) = 10.0 Y(t) = 5.0
        @parameters k1 = 1.0 k2 = 0.5
        @brownians B

        eqs = [D(X) ~ -k1 * X + 0.1 * B, D(Y) ~ k2]
        maj = SymbolicMassActionJump(k1, [X => 1], [X => -1])
        crj = ConstantRateJump(k2 * Y, [Y ~ Pre(Y) - 1])

        @mtkcompile sys = System(eqs, t; jumps = [maj, crj])

        @test MT.get_noise_eqs(sys) !== nothing

        op = [X => 10.0, Y => 5.0, k1 => 1.0, k2 => 0.5]
        tspan = (0.0, 1.0)
        jprob = JumpProblem(sys, op, tspan)

        @test jprob.prob isa SDEProblem

        sol = solve(jprob, SOSRI(); rng)
        @test SciMLBase.successful_retcode(sol)
    end

    # Test 5: Ensure systems WITHOUT brownians still work correctly
    # (i.e., VRJ-only systems should create ODEProblem, not SDEProblem)
    @testset "No brownians, VRJ only -> ODEProblem" begin
        @variables X(t) = 5.0
        @parameters k = 0.5

        # No brownians, but has equations and variable rate jump
        eqs = [D(X) ~ k]
        vrj = VariableRateJump(k * (1 + sin(t)), [X ~ Pre(X) + 1])

        @mtkcompile sys = System(eqs, t; jumps = [vrj])

        @test isempty(MT.brownians(sys))
        @test MT.get_noise_eqs(sys) === nothing

        op = [X => 5.0, k => 0.5]
        tspan = (0.0, 1.0)
        jprob = JumpProblem(sys, op, tspan)

        # Should be ODEProblem since there are no brownians
        @test jprob.prob isa ODEProblem

        sol = solve(jprob, Tsit5(); rng)
        @test SciMLBase.successful_retcode(sol)
    end
end

# Correctness tests: verify symbolic SDE+jump solutions match analytical/direct expectations
@testset "Brownians + Jumps correctness" begin
    # Test 1: Pure diffusion + constant rate jump
    # dX = sig*dB, X(0) = 0, with jumps X → X + delta at rate lam
    # E[X(T)] = lam*delta*T (diffusion has zero mean)
    @testset "Diffusion + CRJ mean" begin
        @variables X(t) = 0.0
        @parameters sig = 0.3 lam = 2.0 delta = 1.0
        @brownians B

        eqs = [D(X) ~ sig * B]
        crj = ConstantRateJump(lam, [X ~ Pre(X) + delta])

        # Must pass all parameters explicitly since System doesn't auto-collect from jumps
        @mtkcompile sys = System(eqs, t, [X], [sig, lam, delta], [B]; jumps = [crj])

        T = 2.0
        Nsims = 4000
        sig_val, lam_val, delta_val = 0.3, 2.0, 1.0
        E_X = lam_val * delta_val * T  # = 4.0

        # Create JumpProblem once, use seed parameter to vary randomness
        jprob = JumpProblem(
            sys, [X => 0.0, sig => sig_val, lam => lam_val, delta => delta_val],
            (0.0, T); save_positions = (false, false)
        )

        seed = 1111
        Xfinal = zeros(Nsims)
        for i in 1:Nsims
            sol = solve(jprob, SOSRI(); save_everystep = false, rng = StableRNG(seed))
            Xfinal[i] = sol[X, end]
            seed += 1
        end

        sample_mean = mean(Xfinal)
        rel_error = abs(sample_mean - E_X) / E_X
        @test rel_error < 0.05  # 5% relative error

        # Also check variance: Var[X(T)] = sig^2 * T + lam * delta^2 * T
        sample_var = var(Xfinal)
        E_var = sig_val^2 * T + lam_val * delta_val^2 * T  # = 0.09*2 + 2*1*2 = 4.18
        @test abs(sample_var - E_var) < 0.1 * E_var  # 10% tolerance for variance estimates
    end

    # Test 2: Compare symbolic vs direct JumpProcesses construction
    # Verifies that the symbolic system produces the same statistics as manual construction
    @testset "Symbolic vs Direct JumpProcesses" begin
        sig_val = 0.2
        lam_val = 3.0
        delta_val = 0.5
        X0 = 1.0
        T = 1.5
        Nsims = 3000

        # Build symbolically
        @variables X(t) = X0
        @parameters sig = sig_val lam = lam_val delta = delta_val
        @brownians B

        eqs = [D(X) ~ sig * B]
        crj = ConstantRateJump(lam, [X ~ Pre(X) + delta])

        # Must pass all parameters explicitly since System doesn't auto-collect from jumps
        @mtkcompile sys = System(eqs, t, [X], [sig, lam, delta], [B]; jumps = [crj])

        # Create JumpProblem once for symbolic version
        jprob_sym = JumpProblem(
            sys, [X => X0, sig => sig_val, lam => lam_val, delta => delta_val],
            (0.0, T); save_positions = (false, false)
        )

        seed = 2222
        Xfinal_sym = zeros(Nsims)
        for i in 1:Nsims
            sol = solve(jprob_sym, SOSRI(); save_everystep = false, rng = StableRNG(seed))
            Xfinal_sym[i] = sol[X, end]
            seed += 1
        end

        # Build directly with JumpProcesses
        f_direct(du, u, p, t) = (du[1] = 0.0)
        g_direct(du, u, p, t) = (du[1] = sig_val)
        sprob = SDEProblem(f_direct, g_direct, [X0], (0.0, T))
        rate_direct(u, p, t) = lam_val
        affect_direct!(integ) = (integ.u[1] += delta_val)
        crj_direct = ConstantRateJump(rate_direct, affect_direct!)

        jprob_direct = JumpProblem(sprob, Direct(), crj_direct; save_positions = (false, false))

        seed = 2222  # Use same seeds for comparison
        Xfinal_direct = zeros(Nsims)
        for i in 1:Nsims
            sol = solve(jprob_direct, SOSRI(); save_everystep = false, rng = StableRNG(seed))
            Xfinal_direct[i] = sol[end][1]
            seed += 1
        end

        # Expected mean: X0 + lam*delta*T = 1.0 + 3.0*0.5*1.5 = 3.25
        E_X = X0 + lam_val * delta_val * T

        mean_sym = mean(Xfinal_sym)
        mean_direct = mean(Xfinal_direct)

        # Both should match each other and the analytical value within 5%
        @test abs(mean_sym - mean_direct) / E_X < 0.05
        @test abs(mean_sym - E_X) / E_X < 0.05
        @test abs(mean_direct - E_X) / E_X < 0.05

        # Also check variances match between implementations
        var_sym = var(Xfinal_sym)
        var_direct = var(Xfinal_direct)
        @test abs(var_sym - var_direct) < 0.1 * var_direct
    end

    # Test 3: Drift + diffusion + MassActionJump (birth-death with noise)
    # dX = (alph - bet*X)*dt + sig*dB
    # Birth: ∅ → X at rate gam
    # At steady state (long time), E[X] ≈ (alph + gam) / bet
    @testset "Drift + diffusion + MAJ steady state" begin
        @variables X(t) = 5.0
        @parameters alph = 2.0 bet = 0.5 gam = 3.0 sig = 0.1
        @brownians B

        # ODE part drives toward alph/bet, MAJ adds gam births per unit time
        eqs = [D(X) ~ alph - bet * X + sig * B]
        birth = SymbolicMassActionJump(gam, [0 => 1], [X => 1])

        # Must pass all parameters explicitly since System doesn't auto-collect from jumps
        @mtkcompile sys = System(eqs, t, [X], [alph, bet, gam, sig], [B]; jumps = [birth])

        T = 20.0  # Long enough to reach steady state
        Nsims = 2000
        alph_val, bet_val, gam_val, sig_val = 2.0, 0.5, 3.0, 0.1
        E_X_ss = (alph_val + gam_val) / bet_val  # = 10

        jprob = JumpProblem(
            sys, [X => 5.0, alph => alph_val, bet => bet_val, gam => gam_val, sig => sig_val],
            (0.0, T); save_positions = (false, false)
        )

        seed = 3333
        Xfinal = zeros(Nsims)
        for i in 1:Nsims
            sol = solve(jprob, SOSRI(); save_everystep = false, rng = StableRNG(seed))
            Xfinal[i] = sol[X, end]
            seed += 1
        end

        sample_mean = mean(Xfinal)
        rel_error = abs(sample_mean - E_X_ss) / E_X_ss
        @test rel_error < 0.05  # 5% relative error
    end
end

# Test that specifying both brownians and noise_eqs throws an error
@testset "Both brownians and noise_eqs throws error" begin
    @variables X(t) = 1.0
    @parameters k = 1.0
    @brownians B

    eqs = [D(X) ~ -k * X]
    noise_eqs = reshape([sqrt(k)], (1, 1))

    # brownians is 5th positional arg: System(eqs, iv, unknowns, params, brownians; ...)
    @test_throws ArgumentError System(eqs, t, [X], [k], [B]; noise_eqs)
end

# Test Symbol keys work with discrete events in JumpProblems
# This tests the fix for the bug where Symbol keys in op failed to convert
# when process_events created ImplicitDiscreteProblems for affect subsystems
@testset "Symbol keys with discrete events in JumpProblem" begin
    # Test 1: Pure discrete jump system with Symbol keys and discrete event
    # The main test is that JumpProblem construction doesn't error with Symbol keys
    @testset "Pure discrete jumps with Symbol keys and discrete events" begin
        @variables X(t)
        @parameters k X0

        # A discrete event that resets X to parameter X0
        discrete_event = [5.0] => [X ~ X0]

        # Mass action jump: X decays
        maj = SymbolicMassActionJump(k, [X => 1], [X => -1])

        @named jsys = JumpSystem([maj], t, [X], [k, X0]; discrete_events = [discrete_event])
        jsys = complete(jsys)

        # Using Symbol keys - this previously failed with TypeError because :X0
        # couldn't be found in the affect system's symbol table
        jprob = JumpProblem(
            jsys, [:X => 50, :k => 0.1, :X0 => 100], (0.0, 10.0);
            aggregator = Direct()
        )
        @test jprob.prob isa DiscreteProblem

        # Solve and verify the discrete event fires correctly
        sol = solve(jprob, SSAStepper(); rng)
        @test SciMLBase.successful_retcode(sol)

        # After t=5.0, X should have been reset to X0=100
        # (may be off by a few due to jumps occurring after the reset)
        idx_after = findfirst(t -> t > 5.0, sol.t)
        if idx_after !== nothing
            # X should be close to 100 (reset value), allow for a few jumps
            @test sol[X][idx_after] >= 95  # reset to 100, minus a few jumps
        end
    end

    # Test 2: Constant rate jump with Symbol keys and discrete event
    @testset "ConstantRateJump with Symbol keys and discrete events" begin
        @variables X(t)
        @parameters k reset_val

        discrete_event = [2.0] => [X ~ reset_val]
        crj = ConstantRateJump(k * X, [X ~ Pre(X) - 1])

        @named jsys = JumpSystem([crj], t, [X], [k, reset_val]; discrete_events = [discrete_event])
        jsys = complete(jsys)

        # Using Symbol keys - main test is that this doesn't error
        jprob = JumpProblem(
            jsys, [:X => 20, :k => 0.5, :reset_val => 50], (0.0, 5.0);
            aggregator = Direct()
        )
        @test jprob.prob isa DiscreteProblem

        sol = solve(jprob, SSAStepper(); rng)
        @test SciMLBase.successful_retcode(sol)

        # Verify X was reset at t=2.0 (allow for a few jumps)
        idx_after = findfirst(t -> t > 2.0, sol.t)
        if idx_after !== nothing
            @test sol[X][idx_after] >= 45  # reset to 50, minus a few jumps
        end
    end

    # Test 3: Hybrid system (ODE + jumps) with Symbol keys and discrete events
    @testset "Hybrid ODE + jumps with Symbol keys and discrete events" begin
        @variables X(t)
        @parameters a b X0

        eq = D(X) ~ a
        crj = ConstantRateJump(b * X, [X ~ Pre(X) - 1])
        discrete_event = [1.5] => [X ~ X0]

        @named jsys = JumpSystem([crj, eq], t, [X], [a, b, X0]; discrete_events = [discrete_event])
        jsys = complete(jsys)

        # Using Symbol keys
        jprob = JumpProblem(
            jsys, [:X => 10.0, :a => 1.0, :b => 0.01, :X0 => 50.0], (0.0, 3.0)
        )
        @test jprob.prob isa ODEProblem

        sol = solve(jprob, Tsit5(); rng)
        @test SciMLBase.successful_retcode(sol)

        # Verify the reset happened - X should be ~50 just after t=1.5
        X_after = sol(1.51; idxs = X)
        @test isapprox(X_after, 50.0, atol = 1.0)
    end

    # Test 4: Multiple discrete events with Symbol keys
    @testset "Multiple discrete events with Symbol keys" begin
        @variables X(t)
        @parameters k val1 val2

        event1 = [2.0] => [X ~ val1]
        event2 = [4.0] => [X ~ val2]
        maj = SymbolicMassActionJump(k, [X => 1], [X => -1])

        @named jsys = JumpSystem([maj], t, [X], [k, val1, val2]; discrete_events = [event1, event2])
        jsys = complete(jsys)

        # Main test: construction with Symbol keys doesn't error
        jprob = JumpProblem(
            jsys, [:X => 100, :k => 0.05, :val1 => 200, :val2 => 50], (0.0, 6.0);
            aggregator = Direct()
        )

        sol = solve(jprob, SSAStepper(); rng)
        @test SciMLBase.successful_retcode(sol)

        # Check first reset at t=2 (allow for jumps to occur)
        idx1 = findfirst(t -> t > 2.0, sol.t)
        if idx1 !== nothing
            @test sol[X][idx1] >= 195  # reset to 200, minus a few jumps
        end

        # Check second reset at t=4 (allow for jumps)
        idx2 = findfirst(t -> t > 4.0, sol.t)
        if idx2 !== nothing
            @test sol[X][idx2] >= 45  # reset to 50, minus a few jumps
        end
    end

    # Test 5: VariableRateJump with Symbol keys and discrete events
    @testset "VariableRateJump with Symbol keys and discrete events" begin
        @variables X(t)
        @parameters k X0

        vrj = VariableRateJump(k * (1 + sin(t)), [X ~ Pre(X) + 1])
        discrete_event = [3.0] => [X ~ X0]

        @named jsys = JumpSystem([vrj], t, [X], [k, X0]; discrete_events = [discrete_event])
        jsys = complete(jsys)

        # VRJ systems get an ODEProblem
        jprob = JumpProblem(
            jsys, [:X => 0, :k => 1.0, :X0 => 100], (0.0, 5.0)
        )
        @test jprob.prob isa ODEProblem

        sol = solve(jprob, Tsit5(); rng)
        @test SciMLBase.successful_retcode(sol)

        # Verify reset at t=3
        X_after = sol(3.01; idxs = X)
        @test isapprox(X_after, 100.0, atol = 2.0)
    end

    # Test 6: Continuous events with Symbol keys
    # The fix also affects continuous events since process_events handles both types
    @testset "Continuous events with Symbol keys" begin
        @variables X(t)
        @parameters a b threshold

        eq = D(X) ~ a
        crj = ConstantRateJump(b * X, [X ~ Pre(X) - 1])

        # Continuous event with parameter in condition
        continuous_event = [X ~ threshold] => [X ~ Pre(X) + 5.0]

        @named jsys = JumpSystem(
            [crj, eq], t, [X], [a, b, threshold];
            continuous_events = [continuous_event]
        )
        jsys = complete(jsys)

        # Using Symbol keys - main test is that JumpProblem construction doesn't error
        # Previously this would fail with TypeError when Symbol keys couldn't be
        # converted in compile_equational_affect
        jprob = JumpProblem(
            jsys, [:X => 10.0, :a => 10.0, :b => 0.001, :threshold => 15.0],
            (0.0, 3.0)
        )
        @test jprob.prob isa ODEProblem

        # Callbacks should be in the JumpProblem (same pattern as existing tests)
        @test !haskey(jprob.prob.kwargs, :callback)
        @test haskey(jprob.kwargs, :callback)

        sol = solve(jprob, Tsit5(); rng)
        @test SciMLBase.successful_retcode(sol)

        # Correctness test matching Issue#4216 pattern:
        # X starts at 10, grows at rate 10, crosses 15 at t≈0.5
        # If event fires once: X jumps to ~20, continues to ~25 at t=1
        # If event fires twice: X would be ~30 at t=1
        # If event doesn't fire: X = 10 + 10*1 = 20 at t=1
        X_at_1 = sol(1.0; idxs = X)
        @test X_at_1 < 28.0  # Should not fire twice (same check as Issue#4216)
    end
end

# Test that SymbolicTstops are created and forwarded correctly for JumpProblems.
# Covers all inner-problem paths: pure jumps (DiscreteProblem), VRJ-only (raw ODEProblem),
# jumps+ODEs (MTK ODEProblem).
@testset "Symbolic tstops with JumpProblems" begin
    # Path 4: Pure jumps (CRJ) → DiscreteProblem + SSAStepper
    # Multiple tstops including a multi-parameter expression
    @testset "Pure CRJ with symbolic tstops" begin
        @variables X(t)
        @parameters k t1 t2
        crj = ConstantRateJump(k, [X ~ Pre(X) - 1])
        ev1 = (t == t1) => [X ~ Pre(X) + 1000]
        ev2 = (t == t1 + t2) => [X ~ Pre(X) + 2000]
        @mtkcompile jsys = System(
            Equation[], t, [X], [k, t1, t2]; jumps = [crj],
            discrete_events = [ev1, ev2], tstops = [[t1], [t1 + t2]]
        )

        jprob = JumpProblem(
            jsys, [X => 100, k => 0.1, t1 => 3.0, t2 => 4.0],
            (0.0, 10.0); aggregator = Direct()
        )

        @test jprob.prob isa DiscreteProblem
        @test haskey(jprob.kwargs, :tstops)
        @test jprob.kwargs[:tstops] isa MT.SymbolicTstops
        @test Set(jprob.kwargs[:tstops](jprob.prob.p, (0.0, 10.0))) == Set([3.0, 7.0])

        sol = solve(jprob, SSAStepper(); rng)
        @test SciMLBase.successful_retcode(sol)
        @test 3.0 ∈ sol.t
        @test 7.0 ∈ sol.t

        # Check the event effects by comparing X before and after each tstop
        idx3 = findlast(==(3.0), sol.t)
        @test sol[X][idx3] - sol[X][idx3 - 1] == 1000
        idx7 = findlast(==(7.0), sol.t)
        @test sol[X][idx7] - sol[X][idx7 - 1] == 2000
    end

    # Path 4: Pure jumps (MAJ) → DiscreteProblem + SSAStepper
    @testset "Pure MAJ with symbolic tstops" begin
        @variables X(t)
        @parameters k t1 t2
        maj = SymbolicMassActionJump(k, [X => 1], [X => -1])
        ev1 = (t == t1) => [X ~ Pre(X) + 500]
        ev2 = (t == t2) => [X ~ Pre(X) + 500]
        @mtkcompile jsys = System(
            Equation[], t, [X], [k, t1, t2]; jumps = [maj],
            discrete_events = [ev1, ev2], tstops = [[t1], [t2]]
        )

        jprob = JumpProblem(
            jsys, [X => 100, k => 0.1, t1 => 2.0, t2 => 6.0],
            (0.0, 10.0); aggregator = Direct()
        )

        @test jprob.prob isa DiscreteProblem
        @test haskey(jprob.kwargs, :tstops)
        @test Set(jprob.kwargs[:tstops](jprob.prob.p, (0.0, 10.0))) == Set([2.0, 6.0])

        sol = solve(jprob, SSAStepper(); rng)
        @test SciMLBase.successful_retcode(sol)
        @test 2.0 ∈ sol.t
        @test 6.0 ∈ sol.t

        # Check the event effects by comparing X before and after each tstop
        idx2 = findlast(==(2.0), sol.t)
        @test sol[X][idx2] - sol[X][idx2 - 1] == 500
        idx6 = findlast(==(6.0), sol.t)
        @test sol[X][idx6] - sol[X][idx6 - 1] == 500
    end

    # Path 3: VRJ only (no ODEs) → raw ODEProblem, tstops forwarded via JumpProblem
    # Multiple tstops with multi-parameter expression
    @testset "VRJ only with symbolic tstops" begin
        @variables X(t)
        @parameters k t1 t2
        vrj = VariableRateJump(k * (1 + sin(t)), [X ~ Pre(X) + 1])
        ev1 = (t == t1) => [X ~ Pre(X) + 1000]
        ev2 = (t == t1 + t2) => [X ~ Pre(X) + 2000]
        @mtkcompile jsys = System(
            Equation[], t, [X], [k, t1, t2]; jumps = [vrj],
            discrete_events = [ev1, ev2], tstops = [[t1], [t1 + t2]]
        )

        jprob = JumpProblem(
            jsys, [X => 0, k => 1.0, t1 => 2.0, t2 => 3.0],
            (0.0, 8.0)
        )

        @test jprob.prob isa ODEProblem
        @test haskey(jprob.kwargs, :tstops)
        @test jprob.kwargs[:tstops] isa MT.SymbolicTstops
        # tstops should NOT be in the inner raw ODEProblem's kwargs
        @test !haskey(jprob.prob.kwargs, :tstops)
        @test Set(jprob.kwargs[:tstops](jprob.prob.p, (0.0, 8.0))) == Set([2.0, 5.0])

        sol = solve(jprob, Tsit5(); rng)
        @test SciMLBase.successful_retcode(sol)
        @test 2.0 ∈ sol.t
        @test 5.0 ∈ sol.t

        # Check event effects via the jump in X across each tstop
        @test sol(2.0 + 0.001; idxs = X) - sol(2.0 - 0.001; idxs = X) ≈ 1000 atol = 5
        @test sol(5.0 + 0.001; idxs = X) - sol(5.0 - 0.001; idxs = X) ≈ 2000 atol = 5
    end

    # Path 2: ODEs + jumps → MTK ODEProblem (tstops created at JumpProblem level)
    # Multiple tstops with multi-parameter expression
    @testset "ODEs + jumps with symbolic tstops" begin
        @variables X(t)
        @parameters a b t1 t2
        eq = D(X) ~ a
        crj = ConstantRateJump(b, [X ~ Pre(X) - 1])
        ev1 = (t == t1) => [X ~ Pre(X) + 100.0]
        ev2 = (t == t1 * t2) => [X ~ Pre(X) + 200.0]
        @mtkcompile jsys = System(
            [eq], t, [X], [a, b, t1, t2]; jumps = [crj],
            discrete_events = [ev1, ev2], tstops = [[t1], [t1 * t2]]
        )

        jprob = JumpProblem(
            jsys,
            [X => 10.0, a => 1.0, b => 0.01, t1 => 2.0, t2 => 3.0],
            (0.0, 10.0)
        )

        @test jprob.prob isa ODEProblem
        # tstops are created at JumpProblem level; inner problem has _skip_tstops
        @test haskey(jprob.kwargs, :tstops)
        @test jprob.kwargs[:tstops] isa MT.SymbolicTstops
        @test !haskey(jprob.prob.kwargs, :tstops)
        @test Set(jprob.kwargs[:tstops](jprob.prob.p, (0.0, 10.0))) == Set([2.0, 6.0])

        sol = solve(jprob, Tsit5(); rng)
        @test SciMLBase.successful_retcode(sol)

        # Check event effects via the jump in X across each tstop
        @test sol(2.0 + 0.001; idxs = X) - sol(2.0 - 0.001; idxs = X) ≈ 100.0 atol = 2
        @test sol(6.0 + 0.001; idxs = X) - sol(6.0 - 0.001; idxs = X) ≈ 200.0 atol = 2
    end

    # Path 1: SDEs + jumps → MTK SDEProblem (tstops created at JumpProblem level)
    # Multiple tstops with multi-parameter expression
    @testset "SDEs + jumps with symbolic tstops" begin
        @variables X(t)
        @parameters k σ_noise t1 t2
        @brownians B
        eqs = [D(X) ~ k + σ_noise * B]
        crj = ConstantRateJump(k, [X ~ Pre(X) - 1])
        ev1 = (t == t1) => [X ~ Pre(X) + 100.0]
        ev2 = (t == t1 + t2) => [X ~ Pre(X) + 200.0]
        @mtkcompile jsys = System(
            eqs, t, [X], [k, σ_noise, t1, t2], [B]; jumps = [crj],
            discrete_events = [ev1, ev2], tstops = [[t1], [t1 + t2]]
        )

        jprob = JumpProblem(
            jsys,
            [X => 10.0, k => 0.5, σ_noise => 0.01, t1 => 1.0, t2 => 2.0],
            (0.0, 5.0)
        )

        @test jprob.prob isa SDEProblem
        # tstops are created at JumpProblem level; inner problem has _skip_tstops
        @test haskey(jprob.kwargs, :tstops)
        @test jprob.kwargs[:tstops] isa MT.SymbolicTstops
        @test !haskey(jprob.prob.kwargs, :tstops)
        @test Set(jprob.kwargs[:tstops](jprob.prob.p, (0.0, 5.0))) == Set([1.0, 3.0])

        sol = solve(jprob, SOSRI(); rng)
        @test SciMLBase.successful_retcode(sol)

        # Events at t1=1.0 and t1+t2=3.0 should fire
        @test sol(1.0 + 0.001; idxs = X) - sol(1.0 - 0.001; idxs = X) ≈ 100.0 atol = 2
        @test sol(3.0 + 0.001; idxs = X) - sol(3.0 - 0.001; idxs = X) ≈ 200.0 atol = 2
    end

    # Test scalar (periodic) and mixed tstops forms
    @testset "Periodic scalar tstops" begin
        @variables X(t)
        @parameters k t1
        crj = ConstantRateJump(k, [X ~ Pre(X) - 1])
        # Events at t1, 2*t1, 3*t1 with distinct effects to verify periodicity
        ev1 = (t == t1) => [X ~ Pre(X) + 100]
        ev2 = (t == 2 * t1) => [X ~ Pre(X) + 200]
        ev3 = (t == 3 * t1) => [X ~ Pre(X) + 300]
        # Scalar tstop t1 → periodic range (tspan[1]+t1):t1:tspan[2]
        @mtkcompile jsys = System(
            Equation[], t, [X], [k, t1]; jumps = [crj],
            discrete_events = [ev1, ev2, ev3], tstops = [t1]
        )

        jprob = JumpProblem(
            jsys, [X => 1000, k => 0.1, t1 => 3.0],
            (0.0, 10.0); aggregator = Direct()
        )

        tstop_vals = jprob.kwargs[:tstops](jprob.prob.p, (0.0, 10.0))
        @test Set(tstop_vals) == Set(3.0:3.0:10.0)

        sol = solve(jprob, SSAStepper(); rng)
        @test SciMLBase.successful_retcode(sol)

        # Events should fire at t=3.0 (+100), t=6.0 (+200), t=9.0 (+300)
        idx3 = findlast(==(3.0), sol.t)
        @test sol[X][idx3] - sol[X][idx3 - 1] == 100
        idx6 = findlast(==(6.0), sol.t)
        @test sol[X][idx6] - sol[X][idx6 - 1] == 200
        idx9 = findlast(==(9.0), sol.t)
        @test sol[X][idx9] - sol[X][idx9 - 1] == 300
    end

    @testset "Mixed scalar and array tstops" begin
        @variables X(t)
        @parameters k t1 t2
        crj = ConstantRateJump(k, [X ~ Pre(X) - 1])
        ev1 = (t == t1) => [X ~ Pre(X) + 500]
        ev2 = (t == t2) => [X ~ Pre(X) + 700]
        # t1 as scalar (periodic range), [t2] as array (exact time)
        @mtkcompile jsys = System(
            Equation[], t, [X], [k, t1, t2]; jumps = [crj],
            discrete_events = [ev1, ev2], tstops = [t1, [t2]]
        )

        jprob = JumpProblem(
            jsys, [X => 1000, k => 0.1, t1 => 2.0, t2 => 5.0],
            (0.0, 10.0); aggregator = Direct()
        )

        tstop_vals = jprob.kwargs[:tstops](jprob.prob.p, (0.0, 10.0))
        # t1=2.0 periodic → 2:2:10, t2=5.0 exact → [5.0]
        @test Set(tstop_vals) == Set(vcat(collect(2.0:2.0:10.0), 5.0))

        sol = solve(jprob, SSAStepper(); rng)
        @test SciMLBase.successful_retcode(sol)

        # Event at t==t1=2.0 should fire (periodic tstop hits t=2.0)
        idx2 = findlast(==(2.0), sol.t)
        @test sol[X][idx2] - sol[X][idx2 - 1] == 500
        # Event at t==t2=5.0 should fire (array tstop exact time)
        idx5 = findlast(==(5.0), sol.t)
        @test sol[X][idx5] - sol[X][idx5 - 1] == 700
    end

    # User-provided tstops should error with a clear message
    @testset "User-provided tstops error" begin
        @variables X(t)
        @parameters k
        crj = ConstantRateJump(k, [X ~ Pre(X) - 1])
        @mtkcompile jsys = System(Equation[], t, [X], [k]; jumps = [crj])

        err = @test_throws ArgumentError JumpProblem(
            jsys, [X => 100, k => 1.0], (0.0, 10.0);
            aggregator = Direct(), tstops = [1.0, 2.0]
        )
        @test contains(
            err.value.msg,
            "Passing `tstops` directly to `JumpProblem(::System, ...)` is not supported"
        )
    end

    # Test that systems with no tstops don't break anything
    @testset "No symbolic tstops (regression)" begin
        @variables X(t)
        @parameters k
        crj = ConstantRateJump(k, [X ~ Pre(X) - 1])
        @mtkcompile jsys = System(Equation[], t, [X], [k]; jumps = [crj])

        jprob = JumpProblem(
            jsys, [X => 100, k => 1.0], (0.0, 10.0);
            aggregator = Direct()
        )
        @test !haskey(jprob.kwargs, :tstops)

        sol = solve(jprob, SSAStepper(); rng)
        @test SciMLBase.successful_retcode(sol)
    end
end

# Tests for rescale_rates_on_update enforcement and higher-order MAJ correctness

@testset "Higher-order MassActionJump parameter updates (pre-scaled)" begin
    @parameters k
    @variables X(t) Y(t)

    # 3X → Y: rate expression pre-scaled by 1/3!
    maj = SymbolicMassActionJump(k / factorial(3), [X => 3], [X => -3, Y => 1])

    @named js = JumpSystem([maj], t, [X, Y], [k])
    js = complete(js)

    u0 = [:X => 100, :Y => 0]
    ps = [:k => 6.0]
    tspan = (0.0, 10.0)

    # working rates of the aggregator, filled from the problem's parameters at `init`
    function working_rate(jprob)
        init(jprob, SSAStepper())
        return jprob.discrete_jump_aggregation.maj_rates[1]
    end

    jprob = JumpProblem(js, [u0; ps], tspan)
    # Contract: rescale_rates_on_update must be false for MTK-constructed MAJ
    @test jprob.massaction_jump.rescale_rates_on_update == false
    @test working_rate(jprob) ≈ 6.0 / factorial(3)  # 1.0

    # remake
    jprob2 = remake(jprob; p = [:k => 12.0])
    @test working_rate(jprob2) ≈ 12.0 / factorial(3)  # 2.0, NOT 2.0/6
    # remade problems share the original's jump state, so re-initializing the original
    # refills the shared rates from the original's own parameters
    @test working_rate(jprob) ≈ 6.0 / factorial(3)

    # remake round-trip
    jprob3 = remake(jprob2; p = [:k => 6.0])
    @test working_rate(jprob3) ≈ 6.0 / factorial(3)

    # problems built from one system have independent rates
    jprob4 = JumpProblem(js, [u0; :k => 12.0], tspan)
    @test working_rate(jprob4) ≈ 12.0 / factorial(3)
    @test working_rate(jprob) ≈ 6.0 / factorial(3)
    @test jprob4.discrete_jump_aggregation.maj_rates[1] ≈ 12.0 / factorial(3)

    # the mapper fills a destination without mutating the definition or parameters
    maj_def = jprob.massaction_jump
    params = copy(jprob.ps[[:k]])
    dest = zeros(1)
    maj_def.param_mapper(dest, maj_def, parameter_values(jprob))
    @test dest[1] ≈ 6.0 / factorial(3)
    @test maj_def.scaled_rates === nothing
    @test jprob.ps[[:k]] == params

    # callback with reset_aggregated_jumps!
    jprob_cb = JumpProblem(
        js, [u0; ps], (0.0, 200.0);
        save_positions = (false, false)
    )
    condit(u, t, integrator) = t == 100.0
    function affect!(integrator)
        integrator.ps[:k] = 24.0
        reset_aggregated_jumps!(integrator)
    end
    cb = DiscreteCallback(condit, affect!)
    sol = solve(jprob_cb, SSAStepper(); tstops = [100.0], callback = cb)
    @test jprob_cb.discrete_jump_aggregation.maj_rates[1] ≈ 24.0 / factorial(3)  # 4.0

    # symbolic indexing on integrator
    jprob_integ = JumpProblem(js, [u0; ps], tspan)
    integ = init(jprob_integ, SSAStepper())
    integ.ps[:k] = 18.0
    reset_aggregated_jumps!(integ)
    @test jprob_integ.discrete_jump_aggregation.maj_rates[1] ≈ 18.0 / factorial(3)  # 3.0
end

# Pre-scaled nonlinear mass-action rates must be filled from each problem's current
# parameters in common workflows. Each MTK solve is compared, trajectory by trajectory, with
# the same model built directly with JumpProcesses from the expected scaled rates.
@testset "Scaled mass-action rates in sequential, remade, and ensemble solves" begin
    @parameters k1 k2 k3 k4
    @variables A(t) B(t) C(t)
    jumps = [
        SymbolicMassActionJump(k1 / 2, [A => 2], [A => -2, B => 1]),  # 2A --> B
        SymbolicMassActionJump(k2, [A => 1, B => 1], [A => -1, B => -1, C => 1]),  # A + B --> C
        SymbolicMassActionJump(k3 * k4 / 6, [C => 3], [C => -3, A => 1]),  # 3C --> A
        SymbolicMassActionJump(k4, [0 => 1], [A => 1]),  # 0 --> A
    ]
    @named jsys = JumpSystem(jumps, t, [A, B, C], [k1, k2, k3, k4])
    jsys = complete(jsys)
    params(v) = [k1 => v[1], k2 => v[2], k3 => v[3], k4 => v[4]]
    scaled_rates(v) = [v[1] / 2, v[2], v[3] * v[4] / 6, v[4]]
    # dyadic values, so the scaled rates are exact however they are evaluated
    v1 = [0.5, 0.03125, 0.375, 2.0]
    v2 = [1.0, 0.0625, 0.75, 4.0]
    tspan = (0.0, 2.0)
    saveat = 0.25
    jprob = JumpProblem(
        jsys, [[A => 40, B => 10, C => 12]; params(v1)], tspan;
        aggregator = Direct(), save_positions = (false, false)
    )

    # the reference: JumpProcesses' own problem with the expected scaled rates
    maj = jprob.massaction_jump
    function reference(v)
        refmaj = MassActionJump(
            scaled_rates(v), maj.reactant_stoch, maj.net_stoch; scale_rates = false
        )
        dprob = DiscreteProblem(copy(jprob.prob.u0), tspan)
        return JumpProblem(dprob, Direct(), refmaj; save_positions = (false, false))
    end
    same_paths(sol1, sol2) = sol1.t == sol2.t && sol1.u == sol2.u
    function working_rates(prob)
        init(prob, SSAStepper())
        return prob.discrete_jump_aggregation.maj_rates
    end

    # the usual parameter object of a JumpProblem over a DiscreteProblem
    @test jprob.prob isa DiscreteProblem
    @test jprob.prob.p isa MTKParameters
    @test working_rates(jprob) == scaled_rates(v1)

    # sequential solves of one problem
    for seed in 1:3
        sol = solve(jprob, SSAStepper(); saveat, rng = StableRNG(seed))
        @test SciMLBase.successful_retcode(sol)
        ref = solve(reference(v1), SSAStepper(); saveat, rng = StableRNG(seed))
        @test same_paths(sol, ref)
    end

    # parameters set in place take effect at the next solve
    setp(jprob, [k1, k2, k3, k4])(jprob, v2)
    @test working_rates(jprob) == scaled_rates(v2)
    sol = solve(jprob, SSAStepper(); saveat, rng = StableRNG(4))
    ref = solve(reference(v2), SSAStepper(); saveat, rng = StableRNG(4))
    @test same_paths(sol, ref)

    # a remade problem is initialized from its own parameters. It shares the original's
    # jump state, so re-initializing the original refills the shared rates from the
    # original's parameters.
    jprob1 = remake(jprob; p = params(v1))
    @test working_rates(jprob1) == scaled_rates(v1)
    sol = solve(jprob1, SSAStepper(); saveat, rng = StableRNG(5))
    ref = solve(reference(v1), SSAStepper(); saveat, rng = StableRNG(5))
    @test same_paths(sol, ref)
    @test working_rates(jprob) == scaled_rates(v2)

    # ensembles, serial and threaded
    trajectories = 8
    vs = [isodd(i) ? v1 : v2 for i in 1:trajectories]
    ref_default = EnsembleProblem(reference(v2))
    ref_varying = EnsembleProblem(
        reference(v1); prob_func = (prob, ctx) -> reference(vs[ctx.sim_id])
    )
    # per-trajectory StableRNGs, seeded from the ensemble's master StableRNG
    rng_func = ctx -> StableRNG(ctx.sim_seed)
    for alg in (EnsembleSerial(), EnsembleThreads())
        # the default `prob_func` reuses the problem, or one copy per task
        sols = solve(
            EnsembleProblem(jprob), SSAStepper(), alg; trajectories, saveat,
            rng = StableRNG(6), rng_func
        )
        refs = solve(
            ref_default, SSAStepper(), EnsembleSerial(); trajectories, saveat,
            rng = StableRNG(6), rng_func
        )
        @test all(SciMLBase.successful_retcode, sols.u)
        @test all(map(same_paths, sols.u, refs.u))

        # per-trajectory parameters through `remake`
        eprob = EnsembleProblem(
            jprob; prob_func = (prob, ctx) -> remake(prob; p = params(vs[ctx.sim_id]))
        )
        sols = solve(
            eprob, SSAStepper(), alg; trajectories, saveat, rng = StableRNG(7), rng_func
        )
        refs = solve(
            ref_varying, SSAStepper(), EnsembleSerial(); trajectories, saveat,
            rng = StableRNG(7), rng_func
        )
        @test all(SciMLBase.successful_retcode, sols.u)
        @test all(map(same_paths, sols.u, refs.u))
    end
end

# The compiled rate mapper receives whatever parameter object the integrator holds. Check
# exact scaled rates, before and after a parameter update, for the despecialized parameters
# of a hybrid ODE integrator and for the plain parameter vector of a nonsplit system.
@testset "Scaled mass-action rates with other parameter representations" begin
    @parameters k1 k2 d
    @variables A(t) B(t) C(t)
    jumps = [
        SymbolicMassActionJump(k1 / 6, [A => 3], [A => -3, B => 1]),  # 3A --> B
        SymbolicMassActionJump(k1 * k2 / 2, [A => 2, B => 1], [A => -2, B => -1]),  # 2A + B --> 0
    ]
    scaled_rates(v) = [v[1] / 6, v[1] * v[2] / 2]
    # dyadic values, so the scaled rates are exact however they are evaluated
    v1 = [3.0, 0.5]
    v2 = [12.0, 0.25]

    # hybrid ODE integrator without variable-rate jumps, under an explicit (deprecated)
    # `AutoDespecialize`: `DespecializedParameters`
    hybrid = mtkcompile(
        System(
            [D(A) ~ 0, D(B) ~ 0, D(C) ~ -d * C], t, [A, B, C], [k1, k2, d];
            jumps, name = :hybrid
        )
    )
    jprob = @test_deprecated JumpProblem{true, SciMLBase.AutoDespecialize}(
        hybrid, [A => 20, B => 10, C => 1.0, k1 => v1[1], k2 => v1[2], d => 1.0],
        (0.0, 1.0)
    )
    integ = init(jprob, Tsit5())
    @test integ.p isa SciMLBase.DespecializedParameters
    @test jprob.discrete_jump_aggregation.maj_rates == scaled_rates(v1)
    setp(integ, [k1, k2])(integ, v2)
    reset_aggregated_jumps!(integ)
    @test jprob.discrete_jump_aggregation.maj_rates == scaled_rates(v2)

    # nonsplit system: a plain parameter vector
    @named jsys = JumpSystem(jumps, t, [A, B], [k1, k2])
    jsys = complete(jsys; split = false)
    jprob = JumpProblem(
        jsys, [A => 20, B => 10, k1 => v1[1], k2 => v1[2]], (0.0, 1.0);
        aggregator = Direct()
    )
    integ = init(jprob, SSAStepper())
    @test integ.p isa Vector{Float64}
    @test jprob.discrete_jump_aggregation.maj_rates == scaled_rates(v1)
    setp(integ, [k1, k2])(integ, v2)
    reset_aggregated_jumps!(integ)
    @test jprob.discrete_jump_aggregation.maj_rates == scaled_rates(v2)
end

@testset "JumpProblem rejects a constructor RNG" begin
    @parameters k
    @variables X(t)
    @named jsys = JumpSystem([SymbolicMassActionJump(k, [X => 1], [X => -1])], t, [X], [k])
    jsys = complete(jsys)
    err = @test_throws ArgumentError JumpProblem(
        jsys, [X => 10, k => 1.0], (0.0, 1.0); rng = StableRNG(1)
    )
    @test occursin("Pass `rng` to `solve` or `init`", err.value.msg)
end

# The rate mapper runs at every `init`, including for systems without parameters.
@testset "MassActionJumps without parameters" begin
    @variables X(t)
    maj = SymbolicMassActionJump(2.0, [0 => 1], [X => 1])
    @named js = JumpSystem([maj], t, [X], [])
    js = complete(js)
    jprob = JumpProblem(js, [X => 0], (0.0, 10.0); aggregator = Direct())
    init(jprob, SSAStepper())
    @test jprob.discrete_jump_aggregation.maj_rates == [2.0]
    @test SciMLBase.successful_retcode(solve(jprob, SSAStepper(); rng))
end

@testset "JumpSystem rejects rescale_rates_on_update = true" begin
    @parameters k
    @variables X(t) Y(t)

    # raw rate — not pre-scaled, scale_rates = true (JumpProcesses default)
    maj = MassActionJump(k, [X => 3], [X => -3, Y => 1])

    @test_throws ArgumentError JumpSystem([maj], t, [X, Y], [k]; name = :test)
end

@testset "SymbolicMassActionJump rejects scale_rates = true" begin
    @parameters k
    @variables X(t) Y(t)

    @test_throws ArgumentError SymbolicMassActionJump(
        k, [X => 3], [X => -3, Y => 1]; scale_rates = true
    )
end

@testset "JumpProblems built from the same system have the same type" begin
    @parameters β γ
    @variables S(t) I(t) R(t)
    j₁ = ConstantRateJump(β * S * I, [S ~ Pre(S) - 1, I ~ Pre(I) + 1])
    j₂ = VariableRateJump(γ * I * (1 + t / 100), [I ~ Pre(I) - 1, R ~ Pre(R) + 1])
    op = [S => 999, I => 1, R => 0, β => 0.1 / 1000, γ => 0.01]
    # a new type for each build makes the solver recompile for each new problem
    for jumps in ([j₁], [j₁, j₂])
        @named js = JumpSystem(jumps, t, [S, I, R], [β, γ])
        js = complete(js)
        jprob1 = JumpProblem(js, op, (0.0, 250.0); aggregator = Direct())
        jprob2 = JumpProblem(js, op, (0.0, 250.0); aggregator = Direct())
        @test typeof(jprob1) == typeof(jprob2)
    end
end

@testset "Implicit affect on an SSA integrator" begin
    @parameters d
    @variables A(t) B(t) Bobs(t)

    # `A ~ Pre(A) / 2` is not mass-action so it stays a callback affect, and it does not
    # write `B`, leaving the appended observed equation algebraic: hence an `ImplicitAffect`.
    j = ConstantRateJump(d * A, [A ~ Pre(A) / 2])
    @named js = JumpSystem([j], t, [A, B], [d], observed = [Bobs ~ 2 * B])
    js = complete(js)
    jprob = JumpProblem(
        js, [A => 100.0, B => 3.0, d => 1.0], (0.0, 10.0); aggregator = Direct()
    )

    sol = solve(jprob, SSAStepper(); rng)
    @test SciMLBase.successful_retcode(sol)
    @test sol[A][end] < sol[A][1]
    @test all(sol[Bobs] .≈ 2 .* sol[B])
end

@testset "vr_aggregator is not forwarded to the inner problem" begin
    @variables A(t)
    @parameters k
    vrj = VariableRateJump(k * (1 + sin(t)), [A ~ Pre(A) + 1])
    @named vrjsys = JumpSystem([vrj], t, [A], [k])
    vrjsys = complete(vrjsys)
    for vr_aggregator in (VR_FRM(), VR_Direct(), VR_DirectFW())
        jprob = JumpProblem(vrjsys, [A => 0, k => 1.0], (0.0, 10.0); vr_aggregator)
        @test jprob.prob isa ODEProblem
        @test !haskey(jprob.prob.kwargs, :vr_aggregator)
        sol = solve(jprob, Tsit5(); rng)
        @test SciMLBase.successful_retcode(sol)
        @test sol[A][end] > 0
    end

    crj = ConstantRateJump(k * A, [A ~ Pre(A) - 1])
    @named crjsys = JumpSystem([crj], t, [A], [k])
    crjsys = complete(crjsys)
    jprob = JumpProblem(
        crjsys, [A => 100, k => 0.1], (0.0, 10.0);
        aggregator = Direct(), vr_aggregator = VR_Direct()
    )
    @test jprob.prob isa DiscreteProblem
    @test !haskey(jprob.prob.kwargs, :vr_aggregator)
    @test SciMLBase.successful_retcode(solve(jprob, SSAStepper(); rng))
end

@testset "JumpProblem defaults to FullSpecialize" begin
    @variables X(t) = 10.0 Z(t) = 1.0
    @parameters k = 1.0 b = 1.0
    @brownians w
    maj = SymbolicMassActionJump(k, [X => 1], [X => -1])
    crj = ConstantRateJump(k * X / (1 + X), [X ~ Pre(X) + 1])
    vrj = VariableRateJump(k * (1 + sin(t)), [Z ~ Pre(Z) + 1])
    @mtkcompile odesys = System([D(X) ~ 0, D(Z) ~ b - k * Z], t; jumps = [maj, crj])
    @mtkcompile sdesys = System([D(X) ~ 0, D(Z) ~ b - k * Z + w], t; jumps = [maj, crj])
    @mtkcompile vrjsys = System([D(Z) ~ b - k * Z], t; jumps = [vrj])
    tspan = (0.0, 5.0)

    full = SciMLBase.FullSpecialize
    @test SciMLBase.specialization(JumpProblem(odesys, [], tspan).prob.f) === full
    @test SciMLBase.specialization(JumpProblem{true}(odesys, [], tspan).prob.f) === full
    @test SciMLBase.specialization(JumpProblem(sdesys, [], tspan).prob.f) === full
    # VR_FRM rebuilds the ODE function, so check the VRJ system with VR_Direct
    jprob = JumpProblem(vrjsys, [], tspan; vr_aggregator = VR_Direct())
    @test SciMLBase.specialization(jprob.prob.f) === full

    # FunctionWrapper-based aggregators type their wrappers on `typeof(prob.p)`, so they
    # threw a `MethodError` when solving ODE-coupled problems under `AutoDespecialize`.
    for aggregator in (DirectFW(), SortingDirect(), NRM(), RSSA(), RSSACR(), Coevolve())
        jprob = JumpProblem(odesys, [], tspan; aggregator)
        @test SciMLBase.successful_retcode(solve(jprob, Tsit5(); rng))
    end
    for vr_aggregator in (VR_Direct(), VR_DirectFW())
        jprob = JumpProblem(vrjsys, [], tspan; vr_aggregator)
        @test SciMLBase.successful_retcode(solve(jprob, Tsit5(); rng))
    end

    # Other specializations are deprecated but still honored
    jprob = @test_deprecated JumpProblem{true, SciMLBase.AutoDespecialize}(
        odesys, [], tspan; aggregator = Direct()
    )
    @test SciMLBase.specialization(jprob.prob.f) === SciMLBase.AutoDespecialize
    @test SciMLBase.successful_retcode(solve(jprob, Tsit5(); rng))
end
