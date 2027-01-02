using ModelingToolkitBase, OrdinaryDiffEq, StochasticDiffEq, JumpProcesses, Test
import SciMLLogging
using OrdinaryDiffEqRosenbrock
using SciMLStructures: canonicalize, Discrete
using ModelingToolkitBase: SymbolicContinuousCallback,
    SymbolicDiscreteCallback,
    t_nounits as t,
    D_nounits as D,
    affects, affect_negs, system, observed, AffectSystem
import DiffEqNoiseProcess
using Symbolics
using Symbolics: unwrap

using StableRNGs
import SciMLBase
import DiffEqBase
using SymbolicIndexingInterface
using Accessors: @set, @reset
using LinearAlgebra
rng = StableRNG(12345)

function get_callback(prob)
    return prob.kwargs[:callback]
end

@variables x(t) = 0

eqs = [D(x) ~ 1]
affect = [x ~ 0]
affect_neg = [x ~ 1]

@testset "Symbolic event detection" begin
    @named no_events = System([D(x) ~ 1], t)
    @test !ModelingToolkitBase._has_symbolic_events(no_events)

    @named child = System([D(x) ~ 1], t; continuous_events = [x ~ 1])
    @named parent = System(Equation[], t; systems = [child])
    @test ModelingToolkitBase._has_symbolic_events(parent)
end

@testset "SymbolicContinuousCallback constructors" begin
    e = SymbolicContinuousCallback(eqs[])
    @test e isa SymbolicContinuousCallback
    @test isequal(equations(e), eqs)
    @test e.affect === nothing
    @test e.affect_neg === nothing
    @test e.rootfind == SciMLBase.LeftRootFind

    e = SymbolicContinuousCallback(eqs)
    @test e isa SymbolicContinuousCallback
    @test isequal(equations(e), eqs)
    @test e.affect === nothing
    @test e.affect_neg === nothing
    @test e.rootfind == SciMLBase.LeftRootFind

    e = SymbolicContinuousCallback(eqs, nothing)
    @test e isa SymbolicContinuousCallback
    @test isequal(equations(e), eqs)
    @test e.affect === nothing
    @test e.affect_neg === nothing
    @test e.rootfind == SciMLBase.LeftRootFind

    e = SymbolicContinuousCallback(eqs[], nothing)
    @test e isa SymbolicContinuousCallback
    @test isequal(equations(e), eqs)
    @test e.affect === nothing
    @test e.affect_neg === nothing
    @test e.rootfind == SciMLBase.LeftRootFind

    e = SymbolicContinuousCallback(eqs => nothing)
    @test e isa SymbolicContinuousCallback
    @test isequal(equations(e), eqs)
    @test e.affect === nothing
    @test e.affect_neg === nothing
    @test e.rootfind == SciMLBase.LeftRootFind

    e = SymbolicContinuousCallback(eqs[] => nothing)
    @test e isa SymbolicContinuousCallback
    @test isequal(equations(e), eqs)
    @test e.affect === nothing
    @test e.affect_neg === nothing
    @test e.rootfind == SciMLBase.LeftRootFind

    ## With affect
    e = SymbolicContinuousCallback(eqs[], affect)
    @test e isa SymbolicContinuousCallback
    @test isequal(equations(e), eqs)
    @test e.rootfind == SciMLBase.LeftRootFind

    # with only positive edge affect
    e = SymbolicContinuousCallback(eqs[], affect, affect_neg = nothing)
    @test e isa SymbolicContinuousCallback
    @test isequal(equations(e), eqs)
    @test isnothing(e.affect_neg)
    @test e.rootfind == SciMLBase.LeftRootFind

    # with explicit edge affects
    e = SymbolicContinuousCallback(eqs[], affect, affect_neg = affect_neg)
    @test e isa SymbolicContinuousCallback
    @test isequal(equations(e), eqs)
    @test e.rootfind == SciMLBase.LeftRootFind

    # with different root finding ops
    e = SymbolicContinuousCallback(
        eqs[], affect, affect_neg = affect_neg, rootfind = SciMLBase.LeftRootFind
    )
    @test e isa SymbolicContinuousCallback
    @test isequal(equations(e), eqs)
    @test e.rootfind == SciMLBase.LeftRootFind
end

@testset "ImperativeAffect constructors" begin
    fmfa(o, x, i, c) = nothing
    m = ModelingToolkitBase.ImperativeAffect(fmfa)
    @test m isa ModelingToolkitBase.ImperativeAffect
    @test m.f == fmfa
    @test m.obs == []
    @test m.obs_syms == []
    @test m.modified == []
    @test m.mod_syms == []
    @test m.ctx === nothing

    m = ModelingToolkitBase.ImperativeAffect(fmfa, (;))
    @test m isa ModelingToolkitBase.ImperativeAffect
    @test m.f == fmfa
    @test m.obs == []
    @test m.obs_syms == []
    @test m.modified == []
    @test m.mod_syms == []
    @test m.ctx === nothing

    m = ModelingToolkitBase.ImperativeAffect(fmfa, (; x))
    @test m isa ModelingToolkitBase.ImperativeAffect
    @test m.f == fmfa
    @test isequal(m.obs, [])
    @test m.obs_syms == []
    @test isequal(m.modified, [x])
    @test m.mod_syms == [:x]
    @test m.ctx === nothing

    m = ModelingToolkitBase.ImperativeAffect(fmfa, (; y = x))
    @test m isa ModelingToolkitBase.ImperativeAffect
    @test m.f == fmfa
    @test isequal(m.obs, [])
    @test m.obs_syms == []
    @test isequal(m.modified, [x])
    @test m.mod_syms == [:y]
    @test m.ctx === nothing

    m = ModelingToolkitBase.ImperativeAffect(fmfa; observed = (; y = x))
    @test m isa ModelingToolkitBase.ImperativeAffect
    @test m.f == fmfa
    @test isequal(m.obs, [x])
    @test m.obs_syms == [:y]
    @test m.modified == []
    @test m.mod_syms == []
    @test m.ctx === nothing

    m = ModelingToolkitBase.ImperativeAffect(fmfa; modified = (; x))
    @test m isa ModelingToolkitBase.ImperativeAffect
    @test m.f == fmfa
    @test isequal(m.obs, [])
    @test m.obs_syms == []
    @test isequal(m.modified, [x])
    @test m.mod_syms == [:x]
    @test m.ctx === nothing

    m = ModelingToolkitBase.ImperativeAffect(fmfa; modified = (; y = x))
    @test m isa ModelingToolkitBase.ImperativeAffect
    @test m.f == fmfa
    @test isequal(m.obs, [])
    @test m.obs_syms == []
    @test isequal(m.modified, [x])
    @test m.mod_syms == [:y]
    @test m.ctx === nothing

    m = ModelingToolkitBase.ImperativeAffect(fmfa, (; x), (; x))
    @test m isa ModelingToolkitBase.ImperativeAffect
    @test m.f == fmfa
    @test isequal(m.obs, [x])
    @test m.obs_syms == [:x]
    @test isequal(m.modified, [x])
    @test m.mod_syms == [:x]
    @test m.ctx === nothing

    m = ModelingToolkitBase.ImperativeAffect(fmfa, (; y = x), (; y = x))
    @test m isa ModelingToolkitBase.ImperativeAffect
    @test m.f == fmfa
    @test isequal(m.obs, [x])
    @test m.obs_syms == [:y]
    @test isequal(m.modified, [x])
    @test m.mod_syms == [:y]
    @test m.ctx === nothing

    m = ModelingToolkitBase.ImperativeAffect(
        fmfa; modified = (; y = x), observed = (; y = x)
    )
    @test m isa ModelingToolkitBase.ImperativeAffect
    @test m.f == fmfa
    @test isequal(m.obs, [x])
    @test m.obs_syms == [:y]
    @test isequal(m.modified, [x])
    @test m.mod_syms == [:y]
    @test m.ctx === nothing

    m = ModelingToolkitBase.ImperativeAffect(
        fmfa; modified = (; y = x), observed = (; y = x), ctx = 3
    )
    @test m isa ModelingToolkitBase.ImperativeAffect
    @test m.f == fmfa
    @test isequal(m.obs, [x])
    @test m.obs_syms == [:y]
    @test isequal(m.modified, [x])
    @test m.mod_syms == [:y]
    @test m.ctx === 3

    m = ModelingToolkitBase.ImperativeAffect(fmfa, (; x), (; x), 3)
    @test m isa ModelingToolkitBase.ImperativeAffect
    @test m.f == fmfa
    @test isequal(m.obs, [x])
    @test m.obs_syms == [:x]
    @test isequal(m.modified, [x])
    @test m.mod_syms == [:x]
    @test m.ctx === 3
end

@testset "Condition Compilation" begin
    @named sys = System(eqs, t, continuous_events = [x ~ 1])
    cevt1 = getfield(sys, :continuous_events)[]
    @test getfield(sys, :continuous_events)[] ==
        SymbolicContinuousCallback(Equation[x ~ 1], nothing; zero_crossing_id = cevt1.zero_crossing_id)
    @test isequal(equations(getfield(sys, :continuous_events))[], x ~ 1)
    fsys = flatten(sys)
    @test isequal(equations(getfield(fsys, :continuous_events))[], x ~ 1)

    @named sys2 = System([D(x) ~ 1], t, continuous_events = [x ~ 2], systems = [sys])
    cevt2 = getfield(sys2, :continuous_events)[]
    @test getfield(sys2, :continuous_events)[] ==
        SymbolicContinuousCallback(Equation[x ~ 2], nothing; zero_crossing_id = cevt2.zero_crossing_id)
    @test all(
        ModelingToolkitBase.continuous_events(sys2) .== [
            SymbolicContinuousCallback(Equation[x ~ 2], nothing; zero_crossing_id = cevt2.zero_crossing_id),
            SymbolicContinuousCallback(Equation[sys.x ~ 1], nothing; zero_crossing_id = cevt1.zero_crossing_id),
        ]
    )

    @test isequal(equations(getfield(sys2, :continuous_events))[1], x ~ 2)
    @test length(ModelingToolkitBase.continuous_events(sys2)) == 2
    @test isequal(equations(ModelingToolkitBase.continuous_events(sys2)[1])[], x ~ 2)
    @test isequal(equations(ModelingToolkitBase.continuous_events(sys2)[2])[], sys.x ~ 1)

    sys = complete(sys)
    sys_nosplit = complete(sys; split = false)
    sys2 = complete(sys2)

    # Test proper rootfinding
    prob = ODEProblem(sys, Pair[], (0.0, 2.0))
    p0 = 0
    t0 = 0
    @test get_callback(prob) isa ModelingToolkitBase.DiffEqCallbacks.ContinuousCallback
    cb = ModelingToolkitBase.generate_continuous_callbacks(sys)
    cond = cb.condition
    out = [0.0]
    cond.f(out, [0], p0, t0)
    @test out[] ≈ -1 # signature is u,p,t
    cond.f(out, [1], p0, t0)
    @test out[] ≈ 0  # signature is u,p,t
    cond.f(out, [2], p0, t0)
    @test out[] ≈ 1  # signature is u,p,t

    prob = ODEProblem(sys, Pair[], (0.0, 2.0))
    prob_nosplit = ODEProblem(sys_nosplit, Pair[], (0.0, 2.0))
    sol = solve(prob, Tsit5())
    sol_nosplit = solve(prob_nosplit, Tsit5())
    @test minimum(t -> abs(t - 1), sol.t) < 1.0e-10 # test that the solver stepped at the root
    @test minimum(t -> abs(t - 1), sol_nosplit.t) < 1.0e-10 # test that the solver stepped at the root

    # Test user-provided callback is respected
    test_callback = DiscreteCallback(x -> x, x -> x)
    prob = ODEProblem(sys, Pair[], (0.0, 2.0), callback = test_callback)
    prob_nosplit = ODEProblem(sys_nosplit, Pair[], (0.0, 2.0), callback = test_callback)
    cbs = get_callback(prob)
    cbs_nosplit = get_callback(prob_nosplit)
    @test cbs isa CallbackSet
    @test cbs.discrete_callbacks[1] == test_callback
    @test cbs_nosplit isa CallbackSet
    @test cbs_nosplit.discrete_callbacks[1] == test_callback

    prob = ODEProblem(sys2, Pair[], (0.0, 3.0))
    cb = get_callback(prob)
    @test cb isa ModelingToolkitBase.DiffEqCallbacks.VectorContinuousCallback

    cond = cb.condition
    out = [0.0, 0.0]
    # the root to find is 2
    cond.f(out, [0, 0], p0, t0)
    @test out[1] ≈ -2 # signature is u,p,t
    cond.f(out, [1, 0], p0, t0)
    @test out[1] ≈ -1  # signature is u,p,t
    cond.f(out, [2, 0], p0, t0) # this should return 0
    @test out[1] ≈ 0  # signature is u,p,t

    # the root to find is 1
    out = [0.0, 0.0]
    cond.f(out, [0, 0], p0, t0)
    @test out[2] ≈ -1 # signature is u,p,t
    cond.f(out, [0, 1], p0, t0) # this should return 0
    @test out[2] ≈ 0  # signature is u,p,t
    cond.f(out, [0, 2], p0, t0)
    @test out[2] ≈ 1  # signature is u,p,t

    sol = solve(prob, Tsit5())
    @test minimum(t -> abs(t - 1), sol.t) < 1.0e-9 # test that the solver stepped at the first root
    @test minimum(t -> abs(t - 2), sol.t) < 1.0e-9 # test that the solver stepped at the second root

    @named sys = System(eqs, t, continuous_events = [x ~ 1, x ~ 2]) # two root eqs using the same unknown
    sys = complete(sys)
    prob = ODEProblem(sys, Pair[], (0.0, 3.0))
    @test get_callback(prob) isa ModelingToolkitBase.DiffEqCallbacks.VectorContinuousCallback
    sol = solve(prob, Tsit5())
    @test minimum(t -> abs(t - 1), sol.t) < 1.0e-9 # test that the solver stepped at the first root
    @test minimum(t -> abs(t - 2), sol.t) < 1.0e-9 # test that the solver stepped at the second root
end

@testset "Bouncing Ball" begin
    ###### 1D Bounce
    @variables x(t) = 1 v(t) = 0

    root_eqs = [x ~ 0]
    affect = [v ~ -Pre(v)]

    @named ball = System(
        [
            D(x) ~ v
            D(v) ~ -9.8
        ], t, continuous_events = root_eqs => affect
    )

    cev = only(continuous_events(ball))
    @test isequal(only(equations(cev)), x ~ 0)
    @test isequal(only(cev.affect.affect), v ~ -Pre(v))
    ball = mtkcompile(ball)

    @test length(ModelingToolkitBase.continuous_events(ball)) == 1
    cev = only(continuous_events(ball))
    @test isequal(only(equations(cev)), x ~ 0)
    @test isequal(only(observed(cev.affect.system)), v ~ -Pre(v))

    tspan = (0.0, 5.0)
    prob = ODEProblem(ball, Pair[], tspan)
    sol = solve(prob, Tsit5())
    @test 0 <= minimum(sol[x]) <= 1.0e-10 # the ball never went through the floor but got very close

    ###### 2D bouncing ball
    @variables x(t) = 1 y(t) = 0 vx(t) = 0 vy(t) = 1

    events = [
        [x ~ 0] => [vx ~ -Pre(vx)]
        [y ~ -1.5, y ~ 1.5] => [vy ~ -Pre(vy)]
    ]

    @named ball = System(
        [
            D(x) ~ vx
            D(y) ~ vy
            D(vx) ~ -9.8
            D(vy) ~ -0.01vy
        ], t; continuous_events = events
    )

    _ball = ball
    ball = mtkcompile(_ball)
    ball_nosplit = mtkcompile(_ball; split = false)

    tspan = (0.0, 5.0)
    prob = ODEProblem(ball, Pair[], tspan)
    prob_nosplit = ODEProblem(ball_nosplit, Pair[], tspan)

    cb = get_callback(prob)
    @test cb isa ModelingToolkitBase.DiffEqCallbacks.VectorContinuousCallback
    _cevs = getfield(ball, :continuous_events)
    @test isequal(only(equations(_cevs[1])), x ~ 0)
    @test issetequal(equations(_cevs[2]), [y ~ -1.5, y ~ 1.5])
    @test isequal(only(observed(_cevs[1].affect.system)), vx ~ -Pre(vx))
    @test isequal(only(observed(_cevs[2].affect.system)), vy ~ -Pre(vy))
    cond = cb.condition
    out = [0.0, 0.0, 0.0]
    p0 = 0.0
    t0 = 0.0
    cond.f(out, [0, 0, 0, 0], p0, t0)
    @test out ≈ [0, 1.5, -1.5]

    sol = solve(prob, Tsit5())
    sol_nosplit = solve(prob_nosplit, Tsit5())
    @test 0 <= minimum(sol[abs(x)]) <= 1.0e-10 # the ball never went through the floor but got very close
    @test minimum(sol[y]) ≈ -1.5 # check wall conditions
    @test maximum(sol[y]) ≈ 1.5  # check wall conditions
    @test 0 <= minimum(sol_nosplit[abs(x)]) <= 1.0e-10 # the ball never went through the floor but got very close
    @test minimum(sol_nosplit[y]) ≈ -1.5 # check wall conditions
    @test maximum(sol_nosplit[y]) ≈ 1.5  # check wall conditions

    ## Test multi-variable affect
    # in this test, there are two variables affected by a single event.
    events = [[x ~ 0] => [vx ~ -Pre(vx), vy ~ -Pre(vy)]]

    @named ball = System(
        [
            D(x) ~ vx
            D(y) ~ vy
            D(vx) ~ -1
            D(vy) ~ 0
        ], t; continuous_events = events
    )

    ball_nosplit = mtkcompile(ball)
    ball = mtkcompile(ball)

    tspan = (0.0, 5.0)
    prob = ODEProblem(ball, Pair[], tspan)
    prob_nosplit = ODEProblem(ball_nosplit, Pair[], tspan)
    sol = solve(prob, Tsit5())
    sol_nosplit = solve(prob_nosplit, Tsit5())
    @test 0 <= minimum(sol[x]) <= 1.0e-10 # the ball never went through the floor but got very close
    @test -minimum(sol[y]) ≈ maximum(sol[y]) ≈ sqrt(2)  # the ball will never go further than √2 in either direction (gravity was changed to 1 to get this particular number)
    @test 0 <= minimum(sol_nosplit[x]) <= 1.0e-10 # the ball never went through the floor but got very close
    @test -minimum(sol_nosplit[y]) ≈ maximum(sol_nosplit[y]) ≈ sqrt(2)  # the ball will never go further than √2 in either direction (gravity was changed to 1 to get this particular number)
end

# issue https://github.com/SciML/ModelingToolkitBase.jl/issues/1386
# tests that it works for ODAESystem
@testset "ODAESystem" begin
    @variables vs(t) v(t) vmeasured(t)
    eq = [
        vs ~ sin(2pi * t)
        D(v) ~ vs - v
        D(vmeasured) ~ 0.0
    ]
    ev = [sin(20pi * t) ~ 0.0] => [vmeasured ~ Pre(v)]
    @named sys = System(eq, t, continuous_events = ev)
    sys = mtkcompile(sys)
    prob = ODEProblem(sys, [v => 0, vmeasured => 0], (0.0, 5.1))
    sol = solve(prob, @isdefined(ModelingToolkit) ? Tsit5() : Rodas5P())
    @test all(minimum((0:0.1:5) .- sol.t', dims = 2) .< 0.0001) # test that the solver stepped every 0.1s as dictated by event
    @test sol([0.25 - eps()])[vmeasured][] == sol([0.23])[vmeasured][] # test the hold property
end

##  https://github.com/SciML/ModelingToolkit.jl/issues/1528
@testset "Handle Empty Events" begin
    Dₜ = D

    @discretes u(t) [input = true]  # Indicate that this is a controlled input
    @discretes y(t) [output = true] # Indicate that this is a measured output

    function Mass(; name, m = 1.0, p = 0, v = 0)
        ps = @parameters m = m
        sts = @variables pos(t) = p vel(t) = v
        eqs = Dₜ(pos) ~ vel
        System(eqs, t, [pos, vel], ps; name)
    end
    function Spring(; name, k = 1.0e4)
        ps = @parameters k = k
        @variables x(t) = 0 # Spring deflection
        System(Equation[], t, [x], ps; name)
    end
    function Damper(; name, c = 10)
        ps = @parameters c = c
        @variables vel(t) = 0
        System(Equation[], t, [vel], ps; name)
    end
    function SpringDamper(; name, k = false, c = false)
        spring = Spring(; name = :spring, k)
        damper = Damper(; name = :damper, c)
        compose(
            System(Equation[], t; name),
            spring, damper
        )
    end
    connect_sd(
        sd, m1, m2
    ) = [
        sd.spring.x ~ m1.pos - m2.pos, sd.damper.vel ~ m1.vel - m2.vel,
    ]
    sd_force(sd) = -sd.spring.k * sd.spring.x - sd.damper.c * sd.damper.vel
    @named mass1 = Mass(; m = 1)
    @named mass2 = Mass(; m = 1)
    @named sd = SpringDamper(; k = 1000, c = 10)
    function Model(u, d = 0)
        eqs = [
            connect_sd(sd, mass1, mass2)
            Dₜ(mass1.vel) ~ (sd_force(sd) + u) / mass1.m
            Dₜ(mass2.vel) ~ (-sd_force(sd) + d) / mass2.m
        ]
        @named _model = System(eqs, t; observed = [y ~ mass2.pos])
        @named model = compose(_model, mass1, mass2, sd)
    end
    model = Model(sin(30t))
    sys = mtkcompile(model)
    @test isempty(ModelingToolkitBase.continuous_events(sys))
end

@testset "SDE/ODESystem Discrete Callbacks" begin
    function testsol(
            sys, probtype, solver, u0, p, tspan; tstops = Float64[], paramtotest = nothing,
            kwargs...
        )
        prob = probtype(complete(sys), [u0; p], tspan; kwargs...)
        sol = solve(prob, solver(); tstops = tstops, abstol = 1.0e-10, reltol = 1.0e-10)
        @test isapprox(sol(1.0000000001)[1] - sol(0.999999999)[1], 1.0; rtol = 1.0e-6)
        paramtotest === nothing || (@test sol.ps[paramtotest] == [0.0, 1.0])
        @test isapprox(sol(4.0)[1], 2 * exp(-2.0); rtol = 1.0e-6)
        sol
    end

    @parameters t1 t2
    @discretes k(t)
    @variables A(t) B(t)

    cond1 = (t == t1)
    affect1 = [A ~ Pre(A) + 1]
    cb1 = cond1 => affect1
    cond2 = (t == t2)
    affect2 = [k ~ 1.0]
    cb2 = cond2 => affect2
    cb2 = SymbolicDiscreteCallback(cb2, discrete_parameters = [k], iv = t)

    ∂ₜ = D
    eqs = [∂ₜ(A) ~ -k * A]
    @named osys = System(eqs, t, [A], [k, t1, t2], discrete_events = [cb1, cb2])
    @named ssys = SDESystem(eqs, [0.0], t, [A], [k, t1, t2], discrete_events = [cb1, cb2])
    u0 = [A => 1.0]
    p = [k => 0.0, t1 => 1.0, t2 => 2.0]
    tspan = (0.0, 4.0)
    testsol(osys, ODEProblem, Tsit5, u0, p, tspan; tstops = [1.0, 2.0], paramtotest = k)
    testsol(ssys, SDEProblem, RI5, u0, p, tspan; tstops = [1.0, 2.0], paramtotest = k)

    cond1a = (t == t1)
    affect1a = [A ~ Pre(A) + 1, B ~ A]
    cb1a = cond1a => affect1a
    @named osys1 = System(eqs, t, [A, B], [k, t1, t2], discrete_events = [cb1a, cb2])
    @named ssys1 = SDESystem(
        eqs, [0.0], t, [A, B], [k, t1, t2],
        discrete_events = [cb1a, cb2]
    )
    u0′ = [A => 1.0, B => 0.0]
    sol = testsol(
        osys1, ODEProblem, Tsit5, u0′, p, tspan;
        tstops = [1.0, 2.0], check_length = false, paramtotest = k
    )
    @test sol(1.0000001, idxs = B) == 2.0

    sol = testsol(
        ssys1, SDEProblem, RI5, u0′, p, tspan; tstops = [1.0, 2.0],
        check_length = false, paramtotest = k
    )
    @test sol(1.0000001, idxs = B) == 2.0

    # same as above - but with set-time event syntax
    cb1‵ = [1.0] => affect1 # needs to be a Vector for the event to happen only once
    cb2‵ = SymbolicDiscreteCallback([2.0] => affect2, discrete_parameters = [k], iv = t)
    @named osys‵ = System(eqs, t, [A], [k, t1, t2], discrete_events = [cb1‵, cb2‵])
    @named ssys‵ = SDESystem(eqs, [0.0], t, [A], [k, t1, t2], discrete_events = [cb1‵, cb2‵])
    testsol(osys‵, ODEProblem, Tsit5, u0, p, tspan; paramtotest = k)
    testsol(ssys‵, SDEProblem, RI5, u0, p, tspan; paramtotest = k)

    # mixing discrete affects
    @named osys3 = System(eqs, t, [A], [k, t1, t2], discrete_events = [cb1, cb2‵])
    @named ssys3 = SDESystem(
        eqs, [0.0], t, [A], [k, t1, t2],
        discrete_events = [cb1, cb2‵]
    )
    testsol(osys3, ODEProblem, Tsit5, u0, p, tspan; tstops = [1.0], paramtotest = k)
    testsol(ssys3, SDEProblem, RI5, u0, p, tspan; tstops = [1.0], paramtotest = k)

    # mixing with a func affect
    function affect!(mod, obs, ctx, integ)
        return (; k = 1.0)
    end
    cb2‵‵ = [2.0] => (f = affect!, modified = (; k))
    @named osys4 = System(eqs, t, [A], [k, t1, t2], discrete_events = [cb1, cb2‵‵])
    @named ssys4 = SDESystem(
        eqs, [0.0], t, [A], [k, t1, t2],
        discrete_events = [cb1, cb2‵‵]
    )
    oprob4 = ODEProblem(complete(osys4), [u0; p], tspan)
    testsol(osys4, ODEProblem, Tsit5, u0, p, tspan; tstops = [1.0], paramtotest = k)
    testsol(ssys4, SDEProblem, RI5, u0, p, tspan; tstops = [1.0], paramtotest = k)

    # mixing with symbolic condition in the func affect
    cb2‵‵‵ = (t == t2) => (f = affect!, modified = (; k))
    @named osys5 = System(eqs, t, [A], [k, t1, t2], discrete_events = [cb1, cb2‵‵‵])
    @named ssys5 = SDESystem(
        eqs, [0.0], t, [A], [k, t1, t2],
        discrete_events = [cb1, cb2‵‵‵]
    )
    testsol(osys5, ODEProblem, Tsit5, u0, p, tspan; tstops = [1.0, 2.0])
    testsol(ssys5, SDEProblem, RI5, u0, p, tspan; tstops = [1.0, 2.0])
    @named osys6 = System(eqs, t, [A], [k, t1, t2], discrete_events = [cb2‵‵‵, cb1])
    @named ssys6 = SDESystem(
        eqs, [0.0], t, [A], [k, t1, t2],
        discrete_events = [cb2‵‵‵, cb1]
    )
    testsol(osys6, ODEProblem, Tsit5, u0, p, tspan; tstops = [1.0, 2.0], paramtotest = k)
    testsol(ssys6, SDEProblem, RI5, u0, p, tspan; tstops = [1.0, 2.0], paramtotest = k)

    # mix a continuous event too
    cond3 = A ~ 0.1
    affect3 = [k ~ 0.0]
    cb3 = SymbolicContinuousCallback(cond3 => affect3, discrete_parameters = [k], iv = t)
    @named osys7 = System(
        eqs, t, [A], [k, t1, t2], discrete_events = [cb1, cb2‵‵‵],
        continuous_events = [cb3]
    )
    @named ssys7 = SDESystem(
        eqs, [0.0], t, [A], [k, t1, t2],
        discrete_events = [cb1, cb2‵‵‵],
        continuous_events = [cb3]
    )

    sol = testsol(osys7, ODEProblem, Tsit5, u0, p, (0.0, 10.0); tstops = [1.0, 2.0])
    @test isapprox(sol(10.0)[1], 0.1; atol = 1.0e-10, rtol = 1.0e-10)
    sol = testsol(ssys7, SDEProblem, RI5, u0, p, (0.0, 10.0); tstops = [1.0, 2.0])
    @test isapprox(sol(10.0)[1], 0.1; atol = 1.0e-10, rtol = 1.0e-10)
end

@testset "JumpSystem Discrete Callbacks" begin
    function testsol(
            jsys, u0, p, tspan; tstops = Float64[], paramtotest = nothing,
            N = 40000, rng, kwargs...
        )
        jsys = complete(jsys)
        jprob = JumpProblem(jsys, [u0; p], tspan; aggregator = Direct(), kwargs...)
        sol = solve(jprob, SSAStepper(); tstops = tstops, rng)
        @test SciMLBase.successful_retcode(sol)
        @test (sol(1.000000000001)[1] - sol(0.99999999999)[1]) == 1
        paramtotest === nothing || (@test sol.ps[paramtotest] == [0.0, 1.0])
        @test sol(40.0)[1] == 0
        sol
    end

    @parameters t1 t2
    @discretes k(t)
    @variables A(t) B(t)

    eqs = [SymbolicMassActionJump(k, [A => 1], [A => -1])]
    cond1 = (t == t1)
    affect1 = [A ~ Pre(A) + 1]
    cb1 = cond1 => affect1
    cond2 = (t == t2)
    affect2 = [k ~ 1.0]
    cb2 = cond2 => affect2
    cb2 = SymbolicDiscreteCallback(cb2, discrete_parameters = [k], iv = t)

    @named jsys = JumpSystem(eqs, t, [A], [k, t1, t2], discrete_events = [cb1, cb2])
    u0 = [A => 1]
    p = [k => 0.0, t1 => 1.0, t2 => 2.0]
    tspan = (0.0, 40.0)
    testsol(jsys, u0, p, tspan; tstops = [1.0, 2.0], rng, paramtotest = k)

    cond1a = (t == t1)
    affect1a = [A ~ Pre(A) + 1, B ~ A]
    cb1a = cond1a => affect1a
    @named jsys1 = JumpSystem(eqs, t, [A, B], [k, t1, t2], discrete_events = [cb1a, cb2])
    u0′ = [A => 1, B => 0]
    sol = testsol(
        jsys1, u0′, p, tspan; tstops = [1.0, 2.0],
        check_length = false, rng, paramtotest = k
    )
    @test sol(1.000000001, idxs = B) == 2

    # same as above - but with set-time event syntax
    cb1‵ = [1.0] => affect1 # needs to be a Vector for the event to happen only once
    cb2‵ = SymbolicDiscreteCallback([2.0] => affect2, discrete_parameters = [k], iv = t)
    @named jsys‵ = JumpSystem(eqs, t, [A], [k], discrete_events = [cb1‵, cb2‵])
    testsol(jsys‵, u0, [p[1]], tspan; rng, paramtotest = k)

    # mixing discrete affects
    @named jsys3 = JumpSystem(eqs, t, [A], [k, t1, t2], discrete_events = [cb1, cb2‵])
    testsol(jsys3, u0, p, tspan; tstops = [1.0], rng, paramtotest = k)

    # mixing with a func affect
    function affect!(mod, obs, ctx, integrator)
        return (; k = 1.0)
    end
    cb2‵‵ = [2.0] => (f = affect!, modified = (; k))
    @named jsys4 = JumpSystem(eqs, t, [A], [k, t1], discrete_events = [cb1, cb2‵‵])
    testsol(jsys4, u0, p, tspan; tstops = [1.0], rng, paramtotest = k)

    # mixing with symbolic condition in the func affect
    cb2‵‵‵ = (t == t2) => (f = affect!, modified = (; k))
    @named jsys5 = JumpSystem(eqs, t, [A], [k, t1, t2], discrete_events = [cb1, cb2‵‵‵])
    testsol(jsys5, u0, p, tspan; tstops = [1.0, 2.0], rng, paramtotest = k)
    @named jsys6 = JumpSystem(eqs, t, [A], [k, t1, t2], discrete_events = [cb2‵‵‵, cb1])
    testsol(jsys6, u0, p, tspan; tstops = [1.0, 2.0], rng, paramtotest = k)
end

@testset "Namespacing" begin
    function oscillator_ce(k = 1.0; name)
        sts = @variables x(t) = 1.0 v(t) = 0.0 F(t)
        ps = @parameters k = k Θ = 0.5
        eqs = [D(x) ~ v, D(v) ~ -k * x + F]
        ev = [x ~ Θ] => [x ~ 1.0, v ~ 0.0]
        System(eqs, t, sts, ps; continuous_events = [ev], name)
    end

    @named oscce = oscillator_ce()
    eqs = [oscce.F ~ 0]
    @named eqs_sys = System(eqs, t)
    @named oneosc_ce = compose(eqs_sys, oscce)
    oneosc_ce_simpl = mtkcompile(oneosc_ce)

    prob = ODEProblem(oneosc_ce_simpl, [], (0.0, 2.0))
    sol = solve(prob, @isdefined(ModelingToolkit) ? Tsit5() : Rodas5P(), saveat = 0.1)

    @test typeof(oneosc_ce_simpl) == System
    @test sol(0.5, idxs = oscce.x) < 1.0 # test whether x(t) decreases over time
    @test sol(1.5, idxs = oscce.x) > 0.5 # test whether event happened
end

@testset "Additional SymbolicContinuousCallback options" begin
    # baseline affect (pos + neg + left root find)
    @variables c1(t) = 1.0 c2(t) = 1.0 # c1 = cos(t), c2 = cos(3t)
    eqs = [D(c1) ~ -sin(t); D(c2) ~ -3 * sin(3 * t)]
    function record_crossings(mod, obs, ctx, integ)
        push!(ctx, integ.t => obs.v)
        return (;)
    end
    cr1 = []
    cr2 = []
    evt1 = ModelingToolkitBase.SymbolicContinuousCallback(
        [c1 ~ 0], (f = record_crossings, observed = (; v = c1), ctx = cr1)
    )
    evt2 = ModelingToolkitBase.SymbolicContinuousCallback(
        [c2 ~ 0], (f = record_crossings, observed = (; v = c2), ctx = cr2)
    )
    @named trigsys = System(eqs, t; continuous_events = [evt1, evt2])
    trigsys_ss = mtkcompile(trigsys)
    prob = ODEProblem(trigsys_ss, [], (0.0, 2π))
    sol = solve(prob, Tsit5(); dtmax = 0.01)
    required_crossings_c1 = [π / 2, 3 * π / 2]
    required_crossings_c2 = [π / 6, π / 2, 5 * π / 6, 7 * π / 6, 3 * π / 2, 11 * π / 6]
    @test maximum(abs.(first.(cr1) .- required_crossings_c1)) < 1.0e-4
    @test maximum(abs.(first.(cr2) .- required_crossings_c2)) < 1.0e-4
    @test sign.(cos.(required_crossings_c1 .- 1.0e-6)) == sign.(last.(cr1))
    @test sign.(cos.(3 * (required_crossings_c2 .- 1.0e-6))) == sign.(last.(cr2))

    # with neg affect (pos * neg + left root find)
    cr1p = []
    cr2p = []
    cr1n = []
    cr2n = []
    evt1 = ModelingToolkitBase.SymbolicContinuousCallback(
        [c1 ~ 0], (f = record_crossings, observed = (; v = c1), ctx = cr1p);
        affect_neg = (f = record_crossings, observed = (; v = c1), ctx = cr1n)
    )
    evt2 = ModelingToolkitBase.SymbolicContinuousCallback(
        [c2 ~ 0], (f = record_crossings, observed = (; v = c2), ctx = cr2p);
        affect_neg = (f = record_crossings, observed = (; v = c2), ctx = cr2n)
    )
    @named trigsys = System(eqs, t; continuous_events = [evt1, evt2])
    trigsys_ss = mtkcompile(trigsys)
    prob = ODEProblem(trigsys_ss, [], (0.0, 2π))
    sol = solve(prob, Tsit5(); dtmax = 0.01)
    c1_pc = filter((<=)(0) ∘ sin, required_crossings_c1)
    c1_nc = filter((>=)(0) ∘ sin, required_crossings_c1)
    c2_pc = filter(c -> -sin(3c) > 0, required_crossings_c2)
    c2_nc = filter(c -> -sin(3c) < 0, required_crossings_c2)
    @test maximum(abs.(c1_pc .- first.(cr1p))) < 1.0e-5
    @test maximum(abs.(c1_nc .- first.(cr1n))) < 1.0e-5
    @test maximum(abs.(c2_pc .- first.(cr2p))) < 1.0e-5
    @test maximum(abs.(c2_nc .- first.(cr2n))) < 1.0e-5
    @test sign.(cos.(c1_pc .- 1.0e-6)) == sign.(last.(cr1p))
    @test sign.(cos.(c1_nc .- 1.0e-6)) == sign.(last.(cr1n))
    @test sign.(cos.(3 * (c2_pc .- 1.0e-6))) == sign.(last.(cr2p))
    @test sign.(cos.(3 * (c2_nc .- 1.0e-6))) == sign.(last.(cr2n))

    # with nothing neg affect (pos * neg + left root find)
    cr1p = []
    cr2p = []
    evt1 = ModelingToolkitBase.SymbolicContinuousCallback(
        [c1 ~ 0], (f = record_crossings, observed = (; v = c1), ctx = cr1p); affect_neg = nothing
    )
    evt2 = ModelingToolkitBase.SymbolicContinuousCallback(
        [c2 ~ 0], (f = record_crossings, observed = (; v = c2), ctx = cr2p); affect_neg = nothing
    )
    @named trigsys = System(eqs, t; continuous_events = [evt1, evt2])
    trigsys_ss = mtkcompile(trigsys)
    prob = ODEProblem(trigsys_ss, [], (0.0, 2π))
    sol = solve(prob, Tsit5(); dtmax = 0.01)
    @test maximum(abs.(c1_pc .- first.(cr1p))) < 1.0e-5
    @test maximum(abs.(c2_pc .- first.(cr2p))) < 1.0e-5
    @test sign.(cos.(c1_pc .- 1.0e-6)) == sign.(last.(cr1p))
    @test sign.(cos.(3 * (c2_pc .- 1.0e-6))) == sign.(last.(cr2p))

    #mixed
    cr1p = []
    cr2p = []
    cr1n = []
    cr2n = []
    evt1 = ModelingToolkitBase.SymbolicContinuousCallback(
        [c1 ~ 0], (f = record_crossings, observed = (; v = c1), ctx = cr1p); affect_neg = nothing
    )
    evt2 = ModelingToolkitBase.SymbolicContinuousCallback(
        [c2 ~ 0], (f = record_crossings, observed = (; v = c2), ctx = cr2p);
        affect_neg = (f = record_crossings, observed = (; v = c2), ctx = cr2n)
    )
    @named trigsys = System(eqs, t; continuous_events = [evt1, evt2])
    trigsys_ss = mtkcompile(trigsys)
    prob = ODEProblem(trigsys_ss, [], (0.0, 2π))
    sol = solve(prob, Tsit5(); dtmax = 0.01)
    c1_pc = filter((<=)(0) ∘ sin, required_crossings_c1)
    c2_pc = filter(c -> -sin(3c) > 0, required_crossings_c2)
    c2_nc = filter(c -> -sin(3c) < 0, required_crossings_c2)
    @test maximum(abs.(c1_pc .- first.(cr1p))) < 1.0e-5
    @test maximum(abs.(c2_pc .- first.(cr2p))) < 1.0e-5
    @test maximum(abs.(c2_nc .- first.(cr2n))) < 1.0e-5
    @test sign.(cos.(c1_pc .- 1.0e-6)) == sign.(last.(cr1p))
    @test sign.(cos.(3 * (c2_pc .- 1.0e-6))) == sign.(last.(cr2p))
    @test sign.(cos.(3 * (c2_nc .- 1.0e-6))) == sign.(last.(cr2n))

    # baseline affect w/ right rootfind (pos + neg + right root find)
    @variables c1(t) = 1.0 c2(t) = 1.0 # c1 = cos(t), c2 = cos(3t)
    cr1 = []
    cr2 = []
    evt1 = ModelingToolkitBase.SymbolicContinuousCallback(
        [c1 ~ 0], (f = record_crossings, observed = (; v = c1), ctx = cr1);
        rootfind = SciMLBase.RightRootFind
    )
    evt2 = ModelingToolkitBase.SymbolicContinuousCallback(
        [c2 ~ 0], (f = record_crossings, observed = (; v = c2), ctx = cr2);
        rootfind = SciMLBase.RightRootFind
    )
    @named trigsys = System(eqs, t; continuous_events = [evt1, evt2])
    trigsys_ss = mtkcompile(trigsys)
    prob = ODEProblem(trigsys_ss, [], (0.0, 2π))
    sol = solve(prob, Tsit5(); dtmax = 0.01)
    required_crossings_c1 = [π / 2, 3 * π / 2]
    required_crossings_c2 = [π / 6, π / 2, 5 * π / 6, 7 * π / 6, 3 * π / 2, 11 * π / 6]
    @test maximum(abs.(first.(cr1) .- required_crossings_c1)) < 1.0e-4
    @test maximum(abs.(first.(cr2) .- required_crossings_c2)) < 1.0e-4
    @test sign.(cos.(required_crossings_c1 .+ 1.0e-6)) == sign.(last.(cr1))
    @test sign.(cos.(3 * (required_crossings_c2 .+ 1.0e-6))) == sign.(last.(cr2))

    # baseline affect w/ mixed rootfind (pos + neg + right root find)
    cr1 = []
    cr2 = []
    evt1 = ModelingToolkitBase.SymbolicContinuousCallback(
        [c1 ~ 0], (f = record_crossings, observed = (; v = c1), ctx = cr1);
        rootfind = SciMLBase.LeftRootFind
    )
    evt2 = ModelingToolkitBase.SymbolicContinuousCallback(
        [c2 ~ 0], (f = record_crossings, observed = (; v = c2), ctx = cr2);
        rootfind = SciMLBase.RightRootFind
    )
    @named trigsys = System(eqs, t; continuous_events = [evt1, evt2])
    trigsys_ss = mtkcompile(trigsys)
    prob = ODEProblem(trigsys_ss, [], (0.0, 2π))
    sol = solve(prob, Tsit5(); dtmax = 0.01)
    @test maximum(abs.(first.(cr1) .- required_crossings_c1)) < 1.0e-4
    @test maximum(abs.(first.(cr2) .- required_crossings_c2)) < 1.0e-4
    @test sign.(cos.(required_crossings_c1 .- 1.0e-6)) == sign.(last.(cr1))
    @test sign.(cos.(3 * (required_crossings_c2 .+ 1.0e-6))) == sign.(last.(cr2))

    #flip order and ensure results are okay
    cr1 = []
    cr2 = []
    evt1 = ModelingToolkitBase.SymbolicContinuousCallback(
        [c1 ~ 0], (f = record_crossings, observed = (; v = c1), ctx = cr1);
        rootfind = SciMLBase.LeftRootFind
    )
    evt2 = ModelingToolkitBase.SymbolicContinuousCallback(
        [c2 ~ 0], (f = record_crossings, observed = (; v = c2), ctx = cr2);
        rootfind = SciMLBase.RightRootFind
    )
    @named trigsys = System(eqs, t; continuous_events = [evt2, evt1])
    trigsys_ss = mtkcompile(trigsys)
    prob = ODEProblem(trigsys_ss, [], (0.0, 2π))
    sol = solve(prob, Tsit5(); dtmax = 0.01)
    @test maximum(abs.(first.(cr1) .- required_crossings_c1)) < 1.0e-4
    @test maximum(abs.(first.(cr2) .- required_crossings_c2)) < 1.0e-4
    @test sign.(cos.(required_crossings_c1 .- 1.0e-6)) == sign.(last.(cr1))
    @test sign.(cos.(3 * (required_crossings_c2 .+ 1.0e-6))) == sign.(last.(cr2))
end

if @isdefined(ModelingToolkit)
    @testset "Discrete event reinitialization (#3142)" begin
        @connector function LiquidPort(; name, p = nothing, Vdot = nothing)
            vars = @variables begin
                p(t)::Float64, [
                        description = "Set pressure in bar",
                        guess = 1.01325,
                    ]
                Vdot(t)::Float64,
                    [
                        description = "Volume flow rate in L/min",
                        guess = 0.0,
                        connect = Flow,
                    ]
            end
            System(Equation[], t, vars, []; name)
        end

        @component function PressureSource(; name, p_set = 1.01325)
            pars = @parameters begin
                p_set::Float64 = p_set, [description = "Set pressure in bar"]
            end

            systems = @named begin
                port = LiquidPort()
            end

            vars = @variables begin
            end

            equations = Equation[
                port.p ~ p_set,
            ]

            return System(equations, t, vars, pars; name, systems)
        end

        @component function BinaryValve(; name, p_ref = 1.0, ρ_ref = 1000.0, k_V = 1.0, k_leakage = 1.0e-8, ρ = 1000.0, S = nothing, Δp = nothing, Vdot = nothing)
            pars = @parameters begin
                k_V::Float64 = k_V, [description = "Valve coefficient in L/min/bar"]
                k_leakage::Float64 = k_leakage, [description = "Leakage coefficient in L/min/bar"]
                ρ::Float64 = ρ, [description = "Density in kg/m^3"]
            end

            constants = @constants begin
                p_ref::Float64 = p_ref, [description = "Reference pressure drop in bar"]
                ρ_ref::Float64 = ρ_ref, [description = "Reference density in kg/m^3"]
            end
            append!(pars, constants)

            systems = @named begin
                port_in = LiquidPort()
                port_out = LiquidPort()
            end

            vars = @variables begin
                S(t)::Float64 = S, [description = "Valve state", guess = 1.0, irreducible = true]
                Δp(t)::Float64 = Δp, [description = "Pressure difference in bar", guess = 1.0]
                Vdot(t)::Float64 = Vdot, [description = "Volume flow rate in L/min", guess = 1.0]
            end

            equations = Equation[
                # Port handling
                port_in.Vdot ~ -Vdot
                port_out.Vdot ~ Vdot
                Δp ~ port_in.p - port_out.p
                # System behavior
                D(S) ~ 0.0
                Vdot ~ S * k_V * sign(Δp) * sqrt(abs(Δp) / p_ref * ρ_ref / ρ) + k_leakage * Δp # softplus alpha function to avoid negative values under the sqrt
            ]

            return System(equations, t, vars, pars; name, systems)
        end

        # Test System
        @component function TestSystem(; name)
            pars = @parameters begin
            end

            systems = @named begin
                pressure_source_1 = PressureSource(p_set = 2.0)
                binary_valve_1 = BinaryValve(S = 1.0, k_leakage = 0.0)
                binary_valve_2 = BinaryValve(S = 1.0, k_leakage = 0.0)
                pressure_source_2 = PressureSource(p_set = 1.0)
            end

            vars = @variables begin
            end

            equations = Equation[
                connect(pressure_source_1.port, binary_valve_1.port_in)
                connect(binary_valve_1.port_out, binary_valve_2.port_in)
                connect(binary_valve_2.port_out, pressure_source_2.port)
            ]

            discrete_events = [
                [30] => [binary_valve_1.S ~ 0.0, binary_valve_2.Δp ~ 0.0, binary_valve_2.S ~ 0.0]
                [60] => [binary_valve_1.S ~ 1.0, binary_valve_2.Δp ~ 1.0]
                [120] => [binary_valve_1.S ~ 0.0, binary_valve_2.S ~ Pre(binary_valve_2.S)]
            ]

            return System(equations, t, vars, pars; name, systems, discrete_events)
        end

        # Test Simulation
        @mtkcompile sys = TestSystem()

        # Test Simulation
        prob = ODEProblem(sys, [], (0.0, 150.0))
        sol = solve(prob)
        # This is singular at the second event, but the derivatives are zero so it's
        # constant after that point anyway. Just make sure it hits the last event and
        # had the correct `u`.
        @test sol.t[end] >= 120.0
        @test sol[sys.binary_valve_1.S][end] == 0.0
        @test sol[sys.binary_valve_2.S][end] == 0.0
    end
end

@testset "Discrete variable timeseries" begin
    @variables x(t)
    @discretes a(t) b(t) c(t)
    cb1 = SymbolicContinuousCallback([x ~ 1.0] => [a ~ -Pre(a)], discrete_parameters = [a])
    function save_affect!(mod, obs, ctx, integ)
        return (; b = 5.0)
    end
    cb2 = [x ~ 0.5] => (f = save_affect!, modified = (; b))
    cb3 = SymbolicDiscreteCallback(1.0 => [c ~ t], discrete_parameters = [c])

    @mtkcompile sys = System(
        D(x) ~ cos(t), t, [x], [a, b, c];
        continuous_events = [cb1, cb2], discrete_events = [cb3]
    )
    prob = ODEProblem(sys, [x => 1.0, a => 1.0, b => 2.0, c => 0.0], (0.0, 2pi))
    @test sort(canonicalize(Discrete(), prob.p)[1]) == [0.0, 1.0, 2.0]
    sol = solve(prob, Tsit5())

    @test sol[a] == [1.0, -1.0]
    @test sol[b] == [2.0, 5.0, 5.0]
    @test sol[c] == [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0]
end

@testset "Heater" begin
    @variables temp(t)
    params = @parameters furnace_on_threshold = 0.5 furnace_off_threshold = 0.7 furnace_power = 1.0 leakage = 0.1 furnace_on::Bool = false
    eqs = [
        D(temp) ~ furnace_on * furnace_power - temp^2 * leakage,
    ]

    furnace_off = ModelingToolkitBase.SymbolicContinuousCallback(
        [temp ~ furnace_off_threshold],
        ModelingToolkitBase.ImperativeAffect(modified = (; furnace_on)) do x, o, i, c
            @reset x.furnace_on = false
        end
    )
    furnace_enable = ModelingToolkitBase.SymbolicContinuousCallback(
        [temp ~ furnace_on_threshold],
        ModelingToolkitBase.ImperativeAffect(modified = (; furnace_on)) do x, o, i, c
            @reset x.furnace_on = true
        end
    )
    @named sys = System(
        eqs, t, [temp], params; continuous_events = [furnace_off, furnace_enable]
    )
    ss = mtkcompile(sys)
    prob = ODEProblem(ss, [temp => 0.0, furnace_on => true], (0.0, 100.0))
    sol = solve(prob, Tsit5(); dtmax = 0.01)
    @test all(sol[temp][sol.t .> 1.0] .<= 0.79) && all(sol[temp][sol.t .> 1.0] .>= 0.49)

    furnace_off = ModelingToolkitBase.SymbolicContinuousCallback(
        [temp ~ furnace_off_threshold],
        ModelingToolkitBase.ImperativeAffect(modified = (; furnace_on)) do x, o, c, i
            @reset x.furnace_on = false
        end; initialize = ModelingToolkitBase.ImperativeAffect(
            modified = (;
                temp,
            )
        ) do x, o, c, i
            @reset x.temp = 0.2
        end
    )
    furnace_enable = ModelingToolkitBase.SymbolicContinuousCallback(
        [temp ~ furnace_on_threshold],
        ModelingToolkitBase.ImperativeAffect(modified = (; furnace_on)) do x, o, c, i
            @reset x.furnace_on = true
        end
    )
    @named sys = System(
        eqs, t, [temp], params; continuous_events = [furnace_off, furnace_enable]
    )
    ss = mtkcompile(sys)
    prob = ODEProblem(ss, [temp => 0.0, furnace_on => true], (0.0, 100.0))
    sol = solve(prob, Tsit5(); dtmax = 0.01)
    @test all(sol[temp][sol.t .> 1.0] .<= 0.79) && all(sol[temp][sol.t .> 1.0] .>= 0.49)
    @test all(sol[temp][sol.t .!= 0.0] .<= 0.79) && all(sol[temp][sol.t .!= 0.0] .>= 0.2)
end

@testset "ImperativeAffect errors and warnings" begin
    @variables temp(t)
    params = @parameters furnace_on_threshold = 0.5 furnace_off_threshold = 0.7 furnace_power = 1.0 leakage = 0.1 furnace_on::Bool = false
    eqs = [
        D(temp) ~ furnace_on * furnace_power - temp^2 * leakage,
    ]

    furnace_off = ModelingToolkitBase.SymbolicContinuousCallback(
        [temp ~ furnace_off_threshold],
        ModelingToolkitBase.ImperativeAffect(
            modified = (; furnace_on), observed = (; furnace_on)
        ) do x, o, c, i
            @reset x.furnace_on = false
        end
    )
    @named sys = System(eqs, t, [temp], params; continuous_events = [furnace_off])
    ss = mtkcompile(sys)
    @test_logs (
        :warn,
        r"The symbols Any\[:furnace_on\] are declared as both observed and modified; this is a code smell because it becomes easy to confuse them and assign/not assign a value.",
    ) prob = ODEProblem(
        ss, [temp => 0.0, furnace_on => true], (0.0, 100.0)
    )

    @variables tempsq(t) # trivially eliminated
    eqs = [
        tempsq ~ temp^2
        D(temp) ~ furnace_on * furnace_power - temp^2 * leakage
    ]

    furnace_off = ModelingToolkitBase.SymbolicContinuousCallback(
        [temp ~ furnace_off_threshold],
        ModelingToolkitBase.ImperativeAffect(
            modified = (; furnace_on, tempsq), observed = (; furnace_on)
        ) do x, o, c, i
            @reset x.furnace_on = false
        end
    )
    @named sys = System(
        eqs, t, [temp, tempsq], params; continuous_events = [furnace_off]
    )
    ss = mtkcompile(sys)
    if @isdefined(ModelingToolkit)
        @test_throws "refers to missing variable(s)" prob = ODEProblem(
            ss, [temp => 0.0, furnace_on => true], (0.0, 100.0)
        )
    end

    @parameters not_actually_here
    furnace_off = ModelingToolkitBase.SymbolicContinuousCallback(
        [temp ~ furnace_off_threshold],
        ModelingToolkitBase.ImperativeAffect(
            modified = (; furnace_on),
            observed = (; furnace_on, not_actually_here)
        ) do x, o, c, i
            @reset x.furnace_on = false
        end
    )
    @named sys = System(
        eqs, t, [temp, tempsq], params; continuous_events = [furnace_off]
    )
    ss = mtkcompile(sys)
    @test_throws "refers to missing variable(s)" prob = ODEProblem(
        ss, [temp => 0.0, furnace_on => true], (0.0, 100.0)
    )

    furnace_off = ModelingToolkitBase.SymbolicContinuousCallback(
        [temp ~ furnace_off_threshold],
        ModelingToolkitBase.ImperativeAffect(
            modified = (; furnace_on),
            observed = (; furnace_on)
        ) do x, o, c, i
            return (; fictional2 = false)
        end
    )
    @named sys = System(
        eqs, t, [temp, tempsq], params; continuous_events = [furnace_off]
    )
    ss = mtkcompile(sys)
    prob = ODEProblem(
        ss, [temp => 0.0, furnace_on => true], (0.0, 100.0)
    )
    if @isdefined(ModelingToolkit)
        @test_throws "Tried to write back to" solve(prob, Tsit5())
    end
end

@testset "Quadrature" begin
    @variables theta(t) omega(t)
    params = @parameters qA = 0 qB = 0 hA = 0 hB = 0 cnt::Int = 0
    eqs = [
        D(theta) ~ omega
        omega ~ 1.0
    ]
    function decoder(oldA, oldB, newA, newB)
        state = (oldA, oldB, newA, newB)
        if state == (0, 0, 1, 0) || state == (1, 0, 1, 1) || state == (1, 1, 0, 1) ||
                state == (0, 1, 0, 0)
            return 1
        elseif state == (0, 0, 0, 1) || state == (0, 1, 1, 1) || state == (1, 1, 1, 0) ||
                state == (1, 0, 0, 0)
            return -1
        elseif state == (0, 0, 0, 0) || state == (0, 1, 0, 1) || state == (1, 0, 1, 0) ||
                state == (1, 1, 1, 1)
            return 0
        else
            return 0 # err is interpreted as no movement
        end
    end
    qAevt = ModelingToolkitBase.SymbolicContinuousCallback(
        [cos(100 * theta) ~ 0],
        ModelingToolkitBase.ImperativeAffect((; qA, hA, hB, cnt), (; qB)) do x, o, c, i
            @reset x.hA = x.qA
            @reset x.hB = o.qB
            @reset x.qA = 1
            @reset x.cnt += decoder(x.hA, x.hB, x.qA, o.qB)
            x
        end,
        affect_neg = ModelingToolkitBase.ImperativeAffect(
            (; qA, hA, hB, cnt), (; qB)
        ) do x, o, c, i
            @reset x.hA = x.qA
            @reset x.hB = o.qB
            @reset x.qA = 0
            @reset x.cnt += decoder(x.hA, x.hB, x.qA, o.qB)
            x
        end; rootfind = SciMLBase.RightRootFind
    )
    qBevt = ModelingToolkitBase.SymbolicContinuousCallback(
        [cos(100 * theta - π / 2) ~ 0],
        ModelingToolkitBase.ImperativeAffect((; qB, hA, hB, cnt), (; qA)) do x, o, c, i
            @reset x.hA = o.qA
            @reset x.hB = x.qB
            @reset x.qB = 1
            @reset x.cnt += decoder(x.hA, x.hB, o.qA, x.qB)
            x
        end,
        affect_neg = ModelingToolkitBase.ImperativeAffect(
            (; qB, hA, hB, cnt), (; qA)
        ) do x, o, c, i
            @reset x.hA = o.qA
            @reset x.hB = x.qB
            @reset x.qB = 0
            @reset x.cnt += decoder(x.hA, x.hB, o.qA, x.qB)
            x
        end; rootfind = SciMLBase.RightRootFind
    )
    @named sys = System(
        eqs, t, [theta, omega], params; continuous_events = [qAevt, qBevt]
    )
    ss = mtkcompile(sys)
    prob = ODEProblem(ss, [theta => 1.0e-5], (0.0, pi))
    sol = solve(prob, @isdefined(ModelingToolkit) ? Tsit5() : Rodas5P(); dtmax = 0.01)
    @test getp(sol, cnt)(sol) == 198 # we get 2 pulses per phase cycle (cos 0 crossing) and we go to 100 cycles; we miss a few due to the initial state
end

@testset "Initialization" begin
    @variables x(t)
    seen = false
    f = ModelingToolkitBase.ImperativeAffect(f = (m, o, ctx, int) -> (seen = true; return (;)))
    cb1 = ModelingToolkitBase.SymbolicContinuousCallback(
        [x ~ 0], nothing, initialize = [x ~ 1.5], finalize = f
    )
    @mtkcompile sys = System(D(x) ~ -1, t, [x], []; continuous_events = [cb1])
    prob = ODEProblem(sys, [x => 1.0], (0.0, 2))
    sol = solve(prob, Tsit5(); dtmax = 0.01)
    @test sol[x][1] ≈ 1.0
    @test sol[x][2] ≈ 1.5 # the initialize affect has been applied
    @test seen == true

    @variables x(t)
    seen = false
    f = ModelingToolkitBase.ImperativeAffect(f = (m, o, ctx, int) -> (seen = true; return (;)))
    cb1 = ModelingToolkitBase.SymbolicContinuousCallback(
        [x ~ 0], nothing, initialize = [x ~ 1.5], finalize = f
    )
    inited = false
    finaled = false
    a = ModelingToolkitBase.ImperativeAffect(
        f = (
            m, o, ctx, int,
        ) -> (inited = true; return (;))
    )
    b = ModelingToolkitBase.ImperativeAffect(
        f = (
            m, o, ctx, int,
        ) -> (finaled = true; return (;))
    )
    cb2 = ModelingToolkitBase.SymbolicContinuousCallback(
        [x ~ 0.1], nothing, initialize = a, finalize = b
    )
    @mtkcompile sys = System(D(x) ~ -1, t, [x], []; continuous_events = [cb1, cb2])
    prob = ODEProblem(sys, [x => 1.0], (0.0, 2))
    sol = solve(prob, Tsit5())
    @test sol[x][1] ≈ 1.0
    @test sol[x][2] ≈ 1.5 # the initialize affect has been applied
    @test seen == true
    @test inited == true
    @test finaled == true

    #periodic
    inited = false
    finaled = false
    cb3 = ModelingToolkitBase.SymbolicDiscreteCallback(
        1.0, [x ~ 2], initialize = a, finalize = b
    )
    @mtkcompile sys = System(D(x) ~ -1, t, [x], []; discrete_events = [cb3])
    prob = ODEProblem(sys, [x => 1.0], (0.0, 2))
    sol = solve(prob, Tsit5())
    @test inited == true
    @test finaled == true
    @test isapprox(sol[x][3], 0.0, atol = 1.0e-9)
    @test sol[x][4] ≈ 2.0
    @test sol[x][5] ≈ 1.0

    seen = false
    inited = false
    finaled = false
    cb3 = ModelingToolkitBase.SymbolicDiscreteCallback(1.0, f, initialize = a, finalize = b)
    @mtkcompile sys = System(D(x) ~ -1, t, [x], []; discrete_events = [cb3])
    prob = ODEProblem(sys, [x => 1.0], (0.0, 2))
    sol = solve(prob, Tsit5())
    @test seen == true
    @test inited == true

    #preset
    seen = false
    inited = false
    finaled = false
    cb3 = ModelingToolkitBase.SymbolicDiscreteCallback([1.0], f, initialize = a, finalize = b)
    @mtkcompile sys = System(D(x) ~ -1, t, [x], []; discrete_events = [cb3])
    prob = ODEProblem(sys, [x => 1.0], (0.0, 2))
    sol = solve(prob, Tsit5())
    @test seen == true
    @test inited == true
    @test finaled == true

    #equational
    seen = false
    inited = false
    finaled = false
    cb3 = ModelingToolkitBase.SymbolicDiscreteCallback(
        t == 1.0, f, initialize = a, finalize = b
    )
    @mtkcompile sys = System(D(x) ~ -1, t, [x], []; discrete_events = [cb3])
    prob = ODEProblem(sys, [x => 1.0], (0.0, 2))
    sol = solve(prob, Tsit5(); tstops = 1.0)
    @test seen == true
    @test inited == true
    @test finaled == true
end

@testset "Bump" begin
    @variables x(t) [irreducible = true] y(t) [irreducible = true]
    eqs = [x ~ y, D(x) ~ -1]
    cb = [x ~ 0.0] => [x ~ 0, y ~ 1]
    @mtkcompile pend = System(eqs, t; continuous_events = [cb])
    prob = ODEProblem(pend, [x => 1], (0.0, 3.0), guesses = [y => x])
    @test_broken !SciMLBase.successful_retcode(solve(prob, Rodas5()))

    cb = [x ~ 0.0] => [y ~ 1]
    @mtkcompile pend = System(eqs, t; continuous_events = [cb])
    prob = ODEProblem(pend, [x => 1], (0.0, 3.0), guesses = [y => x])
    @test_broken !SciMLBase.successful_retcode(solve(prob, Rodas5()))

    cb = [x ~ 0.0] => [x ~ 1, y ~ 1]
    @mtkcompile pend = System(eqs, t; continuous_events = [cb])
    prob = ODEProblem(pend, [x => 1], (0.0, 3.0), guesses = [y => x])
    @test all(≈(0.0; atol = 1.0e-9), solve(prob, Rodas5())[[x, y]][end])
end

@testset "Issue#3154 Array variable in discrete condition" begin
    @component function DECAY(; name, unrelated = zeros(2), k = 0.0)
        pars = @parameters begin
            unrelated[1:2] = unrelated
        end
        discs = @discretes begin
            k(t) = k
        end

        systems = @named begin
        end

        vars = @variables begin
            x(t) = 10.0
        end
        vars = [vars; discs]

        equations = Equation[
            D(x) ~ -k * x,
        ]

        discrete_events = [
            SymbolicDiscreteCallback((t == 1.0), [k ~ 1.0], discrete_parameters = [k]),
        ]

        return System(equations, t, vars, pars; name, systems, discrete_events)
    end
    @mtkcompile decay = DECAY()
    prob = ODEProblem(decay, [], (0.0, 10.0))
    @test_nowarn solve(prob, Tsit5(), tstops = [1.0])
end

@testset "Array parameter updates in ImperativeAffect" begin
    function weird1(max_time; name)
        params = @discretes begin
            θ(t) = 0.0
        end
        vars = @variables begin
            x(t) = 0.0
        end
        eqs = reduce(
            vcat, Symbolics.scalarize.(
                [
                    D(x) ~ 1.0,
                ]
            )
        )
        reset = ModelingToolkitBase.ImperativeAffect(
            modified = (; x, θ)
        ) do m, o, _, i
            @reset m.θ = 0.0
            @reset m.x = 0.0
            return m
        end
        return System(
            eqs, t, vars, params; name = name,
            continuous_events = [[x ~ max_time] => reset]
        )
    end

    function weird2(max_time; name)
        params = @discretes begin
            θ(t) = 0.0
        end
        vars = @variables begin
            x(t) = 0.0
        end
        eqs = reduce(
            vcat, Symbolics.scalarize.(
                [
                    D(x) ~ 1.0,
                ]
            )
        )
        return System(eqs, t, vars, params; name = name) # note no event
    end

    @named wd1 = weird1(0.021)
    @named wd2 = weird2(0.021)

    sys1 = mtkcompile(
        System(
            Equation[], t; name = :parent,
            discrete_events = [
                0.01 => ModelingToolkitBase.ImperativeAffect(
                    modified = (; θs = reduce(vcat, [[wd1.θ]])), ctx = [1]
                ) do m, o, c, i
                    @reset m.θs[1] = c[] += 1
                end
            ],
            systems = [wd1]
        )
    )
    sys2 = mtkcompile(
        System(
            Equation[], t; name = :parent,
            discrete_events = [
                0.01 => ModelingToolkitBase.ImperativeAffect(
                    modified = (; θs = reduce(vcat, [[wd2.θ]])), ctx = [1]
                ) do m, o, c, i
                    @reset m.θs[1] = c[] += 1
                end
            ],
            systems = [wd2]
        )
    )

    sol1 = solve(ODEProblem(sys1, [], (0.0, 1.0)), Tsit5())
    @test 100.0 ∈ sol1[sys1.wd1.θ]

    sol2 = solve(ODEProblem(sys2, [], (0.0, 1.0)), Tsit5())
    @test 100.0 ∈ sol2[sys2.wd2.θ]
end

if @isdefined(ModelingToolkit)
    @testset "Implicit affects with Pre" begin
        using ModelingToolkitBase: UnsolvableCallbackError
        @parameters g
        @variables x(t) y(t) λ(t)
        eqs = [
            D(D(x)) ~ λ * x
            D(D(y)) ~ λ * y - g
            x^2 + y^2 ~ 1
        ]
        c_evt = [t ~ 5.0] => [x ~ Pre(x) + 0.1]
        @mtkcompile pend = System(eqs, t, continuous_events = c_evt)
        prob = ODEProblem(pend, [x => -1, D(x) => 0, g => 1], (0.0, 10.0), guesses = [λ => 1, y => 1])
        sol = solve(prob, FBDF())
        @test ≈(sol(5.000001, idxs = x) - sol(4.999999, idxs = x), 0.1, rtol = 1.0e-4)
        @test ≈(sol(5.000001, idxs = x)^2 + sol(5.000001, idxs = y)^2, 1, rtol = 1.0e-4)

        # Implicit affect with Pre
        c_evt = [t ~ 5.0] => [x ~ Pre(x) + y^2]
        @mtkcompile pend = System(eqs, t, continuous_events = c_evt)
        prob = ODEProblem(pend, [x => 1, D(x) => 0, g => 1], (0.0, 10.0), guesses = [λ => 1, y => 1])
        sol = solve(prob, FBDF())
        @test ≈(
            sol(5.000001, idxs = y)^2 + sol(4.999999, idxs = x),
            sol(5.000001, idxs = x), rtol = 1.0e-4
        )
        @test ≈(sol(5.000001, idxs = x)^2 + sol(5.000001, idxs = y)^2, 1, rtol = 1.0e-4)

        # Impossible affect errors
        c_evt = [t ~ 5.0] => [x ~ Pre(x) + 2]
        @mtkcompile pend = System(eqs, t, continuous_events = c_evt)
        prob = ODEProblem(pend, [x => 1, y => 0, g => 1], (0.0, 10.0), guesses = [λ => 1])
        @test_throws UnsolvableCallbackError sol = solve(prob, FBDF())

        # Changing both variables and parameters in the same affect.
        @discretes g(t)
        eqs = [
            D(D(x)) ~ λ * x
            D(D(y)) ~ λ * y - g
            x^2 + y^2 ~ 1
        ]
        c_evt = SymbolicContinuousCallback(
            [t ~ 5.0], [x ~ Pre(x) + 0.1, g ~ Pre(g) + 1], discrete_parameters = [g], iv = t
        )
        @mtkcompile pend = System(eqs, t, continuous_events = c_evt)
        prob = ODEProblem(pend, [x => 1, y => 0, g => 1], (0.0, 10.0), guesses = [λ => 1])
        sol = solve(prob, FBDF())
        @test sol.ps[g] ≈ [1, 2]
        @test ≈(sol(5.0000001, idxs = x) - sol(4.999999, idxs = x), 0.1, rtol = 1.0e-4)

        # Proper re-initialization after parameter change
        eqs = [y ~ g^2, D(x) ~ x]
        c_evt = SymbolicContinuousCallback(
            [t ~ 5.0], [x ~ Pre(x) + 1, g ~ Pre(g) + 1], discrete_parameters = [g], iv = t
        )
        @mtkcompile sys = System(eqs, t, continuous_events = c_evt)
        prob = ODEProblem(sys, [x => 1.0, g => 2], (0.0, 10.0))
        sol = solve(prob, FBDF())
        @test sol.ps[g] ≈ [2.0, 3.0]
        @test ≈(sol(5.00000001, idxs = x) - sol(4.9999999, idxs = x), 1; rtol = 1.0e-4)
        @test ≈(sol(5.00000001, idxs = y), 9, rtol = 1.0e-4)

        # Parameters that don't appear in affects should not be mutated.
        c_evt = [t ~ 5.0] => [x ~ Pre(x) + 1]
        @mtkcompile sys = System(eqs, t, continuous_events = c_evt)
        prob = ODEProblem(sys, [x => 0.5, g => 2], (0.0, 10.0), guesses = [y => 0])
        sol = solve(prob, FBDF())
        @test prob.ps[g] == sol.ps[g]
    end

    @testset "Implicit affect solves at the ODE solver's tolerance" begin
        # Terms of magnitude 1e7 floor the algebraic equation's residual at 1.2e-9 in
        # Float64: above NonlinearSolve's default `abstol` of 3e-13 and below any
        # tolerance an ODE solve would be run at. Solving the affect at the nonlinear
        # default made this perfectly solvable callback throw.
        @variables x(t) = 1.0 y(t) = 1.0 w(t) = 0.0
        @discretes g(t) = 0.4785
        eqs = [D(x) ~ 1.0, D(w) ~ 1.0, 0 ~ 1.0e7 * (y^2 - x) - g]
        c_evt = SymbolicContinuousCallback(
            [w ~ 0.5], [g ~ Pre(g) + 0.1, x ~ Pre(x), w ~ Pre(w)];
            discrete_parameters = [g], iv = t
        )
        @mtkcompile sys = System(eqs, t, [x, y, w], [g]; continuous_events = c_evt)
        prob = ODEProblem(
            sys, [], (0.0, 1.0);
            verbose = MTKVerbosity(initialization = SciMLLogging.Silent)
        )

        sol = solve(prob, FBDF())
        @test SciMLBase.successful_retcode(sol)
        @test sol.ps[g] ≈ [0.4785, 0.5785]
        # The state saved right after the affect is the affect's own solution, so it
        # satisfies the algebraic equation to the tolerance the ODE is solved at.
        i = findlast(tᵢ -> abs(tᵢ - 0.5) < 1.0e-9, sol.t)
        @test abs(1.0e7 * (sol[y][i]^2 - sol[x][i]) - 0.5785) < 1.0e-6
    end

    @testset "`affect_tolerance` translates the integrator's tolerance values" begin
        using ModelingToolkitBase: affect_tolerance
        # `false` is what OrdinaryDiffEqCore stores for a tolerance that was not supplied
        # under a discrete problem. `Bool <: Number`, so forwarding it would reach the
        # nonlinear solve as a *zero* tolerance, which nothing can meet.
        discrete_opts = (; opts = (; abstol = false, reltol = false))
        @test affect_tolerance(discrete_opts, :abstol) === nothing
        @test affect_tolerance(discrete_opts, :reltol) === nothing
        # A scalar is used as given; a per-component array is reduced to its tightest
        # entry, since the nonlinear solve compares a scalar norm against the tolerance.
        @test affect_tolerance((; opts = (; abstol = 1.0e-8)), :abstol) == 1.0e-8
        @test affect_tolerance((; opts = (; abstol = [1.0e-6, 1.0e-9])), :abstol) == 1.0e-9
        @test affect_tolerance((; opts = (; abstol = Float64[])), :abstol) === nothing
        # An `SSAIntegrator` has no tolerances at all: its `opts` is `(callback = ...,)`.
        ssa_opts = (; opts = (; callback = nothing))
        @test affect_tolerance(ssa_opts, :abstol) === nothing
        @test affect_tolerance(ssa_opts, :reltol) === nothing
    end
end

@testset "Array parameter updates of parent components in ImperativeEffect" begin
    function child(vals; name, max_time = 0.1)
        vars = @variables begin
            x(t) = 0.0
        end
        eqs = reduce(
            vcat, Symbolics.scalarize.(
                [
                    D(x) ~ 1.0,
                ]
            )
        )
        reset = ModelingToolkitBase.ImperativeAffect(
            modified = (; vals = Symbolics.scalarize(ParentScope.(vals)), x)
        ) do m, o, _, i
            @reset m.vals = m.vals .+ 1
            @reset m.x = 0.0
            return m
        end
        return System(
            eqs, t, vars, []; name = name,
            continuous_events = [[x ~ max_time] => reset]
        )
    end
    shared_pars = @discretes begin
        vals(t)[1:2] = zeros(2)
    end

    @named sys = System(
        Equation[], t, [], Symbolics.scalarize(vals);
        systems = [child(vals; name = :child)]
    )
    sys = mtkcompile(sys)
    sol = solve(ODEProblem(sys, [], (0.0, 1.0)), Tsit5())
end

@testset "non-floating-point discretes and namespaced affects" begin
    function Inner(; name)
        @discretes p(t)::Int
        @variables x(t)
        cevs = ModelingToolkitBase.SymbolicContinuousCallback(
            [x ~ 1.0], [p ~ Pre(p) + 1]; iv = t, discrete_parameters = [p]
        )
        System([D(x) ~ 1], t, [x], [p]; continuous_events = [cevs], name)
    end
    @named inner = Inner()
    @mtkcompile sys = System(Equation[], t; systems = [inner])
    prob = ODEProblem(sys, [inner.x => 0.0, inner.p => 0], (0.0, 5.0))
    sol = solve(prob, Tsit5())
    @test SciMLBase.successful_retcode(sol)
    @test sol[inner.p][end] ≈ 1.0
end

mutable struct ParamTest
    y::Any
end

@testset "callable parameter and symbolic affect" begin
    (pt::ParamTest)(x) = pt.y - x

    p1 = ParamTest(1)
    tp1 = typeof(p1)
    @parameters (p_1::tp1)(..) = p1
    @discretes p2(t) = 1.0
    @variables x(t) = 0.0
    @variables x2(t)
    event = SymbolicDiscreteCallback([0.5], [p2 ~ Pre(t)]; discrete_parameters = [p2])

    eq = [
        D(x) ~ p2,
        x2 ~ p_1(x),
    ]
    @mtkcompile sys = System(eq, t, [x, x2], [p_1, p2], discrete_events = [event])

    prob = ODEProblem(sys, [], (0.0, 1.0))
    sol = solve(prob)
    @test SciMLBase.successful_retcode(sol)
    @test sol[p2] ≈ [1.0, 0.5]
    @test sol[x][end] ≈ 0.75 atol = 1.0e-6
end

if @isdefined(ModelingToolkit)
    @testset "Symbolic affects are compiled in `complete`" begin
        @parameters g
        @variables x(t) [state_priority = 10] y(t) [guess = 1.0]
        @variables λ(t) [guess = 1.0]
        eqs = [
            D(D(x)) ~ λ * x
            D(D(y)) ~ λ * y - g
            x^2 + y^2 ~ 1
        ]
        cevts = [[x ~ 0.0] => [D(x) ~ Pre(D(x)) + 0.1sign(Pre(D(x)))]]
        @named pend = System(eqs, t; continuous_events = cevts)

        scc = only(continuous_events(pend))
        @test scc.affect isa ModelingToolkitBase.SymbolicAffect

        pend = mtkcompile(pend)

        scc = only(continuous_events(pend))
        @test scc.affect isa ModelingToolkitBase.AffectSystem
        @test length(ModelingToolkitBase.all_equations(scc.affect)) == 5 # 1 affect, 3 algebraic, 1 observed

        u0 = [x => -1 / 2, D(x) => 1 / 2, g => 1]
        prob = ODEProblem(pend, u0, (0.0, 5.0))
        sol = solve(prob, FBDF())
        @test SciMLBase.successful_retcode(sol)
    end
end

@testset "Algebraic equation with input variable in symbolic affect" begin
    # Specifically happens when the variable marked as an input is an algebraic variable
    # in the affect system.
    @variables x(t) [input = true] y(t)
    dev = ModelingToolkitBase.SymbolicDiscreteCallback(1.0, [y ~ Pre(y) + 1])
    @named sys = System([D(y) ~ 2x + 1, x^2 ~ 2y^3], t; discrete_events = [dev])
    sys = @test_nowarn mtkcompile(sys)
end

@testset "Non-`Real` symtype parameters in callback with unknown" begin
    @component function MWE(; name, p = 1)
        pars = @parameters begin
        end

        discretes = @discretes begin
            p(t)::Int = p
        end

        systems = @named begin
        end

        vars = @variables begin
            x(t) = 1.0
        end
        append!(vars, discretes)

        equations = Equation[
            D(x) ~ p * x,
        ]

        discrete_events = [
            SymbolicDiscreteCallback(1.0, [x ~ p * Pre(x) * sin(x)]; discrete_parameters = [p]),
        ]

        return System(equations, t, vars, pars; name, systems, discrete_events)
    end
    @mtkcompile sys = MWE()
    @test_nowarn ODEProblem(sys, [], (0.0, 1.0))
end

@testset "Test erroneously created events yields errors" begin
    @discretes p(t)
    @parameters d
    @variables X(t)
    @test_throws "Vectors of symbolic conditions are not allowed" SymbolicDiscreteCallback(
        [
            X <
                5.0,
        ] => [
            X ~
                Pre(X) +
                10.0,
        ]
    )
    @test_throws "Vectors of symbolic conditions are not allowed" SymbolicDiscreteCallback(
        [
            X < 5.0, X > 10.0,
        ] => [X ~ Pre(X) + 10.0]
    )
    @test_throws "MethodError: no method" SymbolicContinuousCallback(
        (
            X <
                5.0
        ) => [
            X ~
                Pre(X) +
                10.0,
        ]
    )
end

@testset "Issue#3990: Scalarized array passed to `discrete_parameters` of symbolic affect" begin
    N = 2
    @discretes v(t)[1:N]
    @discretes M(t)[1:N, 1:N]

    @variables x(t)

    Mini = rand(N, N) ./ (N^2)
    vini = vec(sum(Mini, dims = 1))

    v_eq = [D(x) ~ x * Symbolics.scalarize(sum(v))]
    M_eq = [D(x) ~ x * Symbolics.scalarize(sum(M))]

    v_event = ModelingToolkitBase.SymbolicDiscreteCallback(
        1.0,
        [v ~ -Pre(v)],
        discrete_parameters = [v]
    )

    M_event = ModelingToolkitBase.SymbolicDiscreteCallback(
        1.0,
        [M ~ -Pre(M)],
        discrete_parameters = [M]
    )

    @mtkcompile v_sys = System(v_eq, t; discrete_events = v_event)
    @mtkcompile M_sys = System(M_eq, t; discrete_events = M_event)

    v_prob = ODEProblem(v_sys, [x => 1.0, v => vini], (0.0, 2.5))
    M_prob = ODEProblem(M_sys, [x => 1.0, M => Mini], (0.0, 2.5))

    v_sol = solve(v_prob, Tsit5())
    M_sol = solve(M_prob, Tsit5())

    @test v_sol[v] ≈ [vini, -vini, vini]
    @test M_sol[M] ≈ [Mini, -Mini, Mini]
end

@testset "Issue#3990: Scalarized array passed to `discrete_parameters` of symbolic affect" begin
    N = 2
    @discretes v(t)[1:N]
    @discretes M(t)[1:N, 1:N]

    @variables x(t)

    Mini = rand(N, N) ./ (N^2)
    vini = vec(sum(Mini, dims = 1))

    v_eq = [D(x) ~ x * Symbolics.scalarize(sum(v))]
    M_eq = [D(x) ~ x * Symbolics.scalarize(sum(M))]

    v_event = ModelingToolkitBase.SymbolicDiscreteCallback(
        1.0,
        [v ~ -Pre(v)],
        discrete_parameters = collect(v)
    )

    M_event = ModelingToolkitBase.SymbolicDiscreteCallback(
        1.0,
        [M ~ -Pre(M)],
        discrete_parameters = vec(collect(M))
    )

    @mtkcompile v_sys = System(v_eq, t; discrete_events = v_event)
    @mtkcompile M_sys = System(M_eq, t; discrete_events = M_event)

    v_prob = ODEProblem(v_sys, [x => 1.0, v => vini], (0.0, 2.5))
    M_prob = ODEProblem(M_sys, [x => 1.0, M => Mini], (0.0, 2.5))

    v_sol = solve(v_prob, Tsit5())
    M_sol = solve(M_prob, Tsit5())

    @test v_sol[v] ≈ [vini, -vini, vini]
    @test M_sol[M] ≈ [Mini, -Mini, Mini]
end

@testset "Check array parameter and variables event" begin
    # Creates the model using the macro.
    us = @variables begin
        X(t)[1:2] = [4.0, 4.0]
    end
    ps = @parameters begin
        kup = 2.0
    end
    discs = @discretes begin
        k(t)[1:2] = [1, 1]
    end
    ps = [ps; discs]
    eqs = [
        D(X[1]) ~ -k[1] * X[1] + k[2] * X[2]
        D(X[2]) ~ k[1] * X[1] - k[2] * X[2]
    ]
    c_event = SymbolicContinuousCallback(
        (k[2] ~ t) => [k[1] ~ Pre(k[1]) + kup]; discrete_parameters = [k[1]]
    )
    @mtkcompile model = System(eqs, t, us, ps; continuous_events = [c_event])

    # Simulates the model. Checks that the correct values are achieved.
    prob = ODEProblem(model, [], (0.0, 100.0))
    sol = solve(prob, Rosenbrock23())
    @test sol.ps[model.kup] == 2.0
    @test sol.ps[model.k[1]][end] == 3.0
    @test sol.ps[model.k[2]][end] == 1.0
    @test sol[model.X[1]][end] ≈ 2.0 atol = 1.0e-8 rtol = 1.0e-8
    @test sol[model.X[2]][end] ≈ 6.0 atol = 1.0e-8 rtol = 1.0e-8
end

# Let's not duplicate tests unnecessarily
if !@isdefined(ModelingToolkit)
    @testset "Issue#4231: bound discretes are not given extra initial values" begin
        @variables X(t)
        @parameters p Kᵢ Kₐ
        @discretes K(t) = Kᵢ
        discrete_events = [
            ModelingToolkitBase.SymbolicDiscreteCallback(
                [0.0] => [K ~ Kₐ];
                discrete_parameters = [K]
            ),
        ]
        eqs = [
            D(X) ~ p - K * X,
        ]
        @mtkcompile sys = System(eqs, t, [X], [p, Kᵢ, Kₐ, K]; discrete_events)
        @test_nowarn ODEProblem(sys, [X => 1, p => 1, Kᵢ => 1, Kₐ => 2], (0.0, 1.0))
    end

    @testset "Issue:4095: `Pre` recurses into expressions" begin
        @variables x(t)
        @parameters p (f::Function)(..)
        @discretes d(t)
        @test isequal(Pre(2x^2 + 3sin(f(x)) - ifelse(p < 0, d, d + 2) + 2p), 2Pre(x)^2 + 3sin(f(Pre(x))) - ifelse(p < 0, Pre(d), Pre(d) + 2) + 2p)
    end

    @testset "Issue#4272: Scalarized array params in `AffectSystem`" begin
        @variables u(t)
        @variables (x(t))[1:2]
        @variables y(t)

        @parameters A[1:4]
        @parameters b[1:2]
        @parameters c[1:2]

        eqs = [
            u ~ x[1] + x[2] * sin(t)
            D(x) ~ reshape(A, 2, 2) * x + b * u;
            y ~ dot(c, x)
        ]

        event1 = SymbolicDiscreteCallback([1.0], [x[1] ~ 1.0]; iv = t)
        @named sys = System(eqs, t, [u, x..., y], [A, b, c]; discrete_events = [event1])
        @test_nowarn complete(sys)
    end
    @testset "Issue#4031, #4239: `AssignmentAffect`" begin
        @variables x(t) y(t)
        @discretes d(t)

        aff = AssignmentAffect([y => y + 1, d => d + y + 1])
        @test aff isa ModelingToolkitBase.SymbolicAffect
        @test issetequal(aff.affect, [y ~ Pre(y) + 1, d ~ Pre(d) + Pre(y) + 1])
        @test issetequal(aff.discrete_parameters, [d])

        evt = [x ~ 1.0] => [y => y + 1, d => d + 5, x ~ 3Pre(x)]
        @mtkcompile sys = System([D(x) ~ 1, D(y) ~ 2 + d], t; continuous_events = [evt])
        prob = ODEProblem(sys, [x => 0, y => 0, d => 1], (0.0, 2.0))
        sol = solve(prob, Tsit5())
        event_index = findfirst(i -> sol.t[i] == sol.t[i + 1], 1:(length(sol.t) - 1))
        event_time = sol.t[event_index]
        @test event_time ≈ 1.0
        @test sol(prevfloat(event_time); idxs = [x, y, d]) ≈ [1.0, 3.0, 1.0]
        @test sol(event_time; idxs = [x, y, d], continuity = :right) ≈ [3.0, 4.0, 6.0]
        @test all(sol(1.001; idxs = [x, y, d]) .>= [3.0, 4.0, 6.0])
    end
end

if @isdefined(ModelingToolkit)
    @testset "Issue#4259: Array variables and empty affects" begin
        @component function MinimalBug(; name)
            vars = @variables begin
                s(t), [guess = 1.0]
                arr(t)[1:2]
            end
            eqs = [
                D(s) ~ 0.1
                arr[1] ~ s
                arr[2] ~ 2s
            ]
            continuous_events = [
                [s ~ 0.5] => Symbolics.Equation[],
            ]
            System(eqs, t, [s; collect(arr)], []; name, continuous_events)
        end

        @named sys = MinimalBug()
        @test_nowarn mtkcompile(sys)
    end
end

if !@isdefined(ModelingToolkit)
    @testset "`initialize_save_discretes` support" begin
        @variables x(t)
        @discretes d1(t) d2(t)
        cevt = SymbolicContinuousCallback(
            [x ~ 0.5], [d1 ~ Pre(d1) + 0.1]; discrete_parameters = [d1], initialize_save_discretes = false
        )
        devt = SymbolicDiscreteCallback(
            0.1, [d2 ~ Pre(d2) + 0.1]; discrete_parameters = [d2], initialize_save_discretes = false
        )
        @mtkcompile sys = System(
            [D(x) ~ sin(d1 * d2 * t)], t; continuous_events = [cevt], discrete_events = [devt]
        )
        prob = ODEProblem(sys, [x => 0.0, d1 => 1.0, d2 => 1.0], (0.0, 10.0))
        sol = solve(prob, Tsit5())
        @test sol.discretes[1].t[1] > 0.0
        @test sol.discretes[2].t[1] > 0.0
    end

    @testset "`SciMLBase.Clock(dt; phase)` as `SymbolicDiscreteCallback` condition" begin
        @variables x(t)
        @discretes d(t)

        @testset "Zero phase" begin
            devt = SymbolicDiscreteCallback(
                SciMLBase.Clock(0.1; phase = 0.0), [d ~ Pre(d) + 1]; discrete_parameters = [d],
            )
            @mtkcompile sys = System([D(x) ~ t], t, [x, d], []; discrete_events = [devt])
            prob = ODEProblem(sys, [x => 0.0, d => 0.0], (0.0, 1.0))
            sol = solve(prob, Tsit5())
            # It shouldn't tick at `tspan[2]`
            @test sol.discretes[1].t ≈ 0.0:0.1:0.999
            @test sol[d] ≈ 1:10
        end
        @testset "Nonzero phase" begin
            devt = SymbolicDiscreteCallback(
                SciMLBase.Clock(0.1; phase = 0.05), [d ~ Pre(d) + 1]; discrete_parameters = [d],
            )
            @mtkcompile sys = System([D(x) ~ t], t, [x, d], []; discrete_events = [devt])
            prob = ODEProblem(sys, [x => 0.0, d => 0.0], (0.0, 1.0))
            sol = solve(prob, Tsit5())
            @test sol.discretes[1].t ≈ 0.05:0.1:1.0
            @test sol[d] ≈ 1:10
        end
        @testset "Nonzero initial time" begin
            # The ticks are relative to the initial time of the simulation.
            for (phase, ticks) in ((0.0, 0.05:0.1:0.96), (0.05, 0.1:0.1:1.0), (0.1, 0.15:0.1:1.0))
                devt = SymbolicDiscreteCallback(
                    SciMLBase.Clock(0.1; phase), [d ~ Pre(d) + 1]; discrete_parameters = [d],
                )
                @mtkcompile sys = System([D(x) ~ t], t, [x, d], []; discrete_events = [devt])
                prob = ODEProblem(sys, [x => 0.0, d => 0.0], (0.05, 1.05))
                sol = solve(prob, Tsit5())
                @test sol.discretes[1].t ≈ ticks
                @test sol[d] ≈ 1:length(ticks)
            end
        end
        @testset "Issue #5334: ticks independent of the construction of the problem" begin
            # A fresh problem, `remake` and `reinit!` give the same ticks, at
            # `t0 + phase + k * dt`, also when `t0` is not a multiple of `dt`.
            for (phase, nticks_at_t0) in ((0.0, 1), (0.005, 0), (0.002, 0))
                calls = Float64[]
                cb = SymbolicDiscreteCallback(
                    SciMLBase.Clock(0.005; phase),
                    ModelingToolkitBase.ImperativeAffect((m, o, c, i) -> (push!(calls, i.t); nothing))
                )
                @mtkcompile sys = System([D(x) ~ -x], t, [x], []; discrete_events = [cb])
                prob0 = ODEProblem(sys, [x => 1.0], (0.0, 1.0))
                for t0 in (0.2, 0.203)
                    tspan = (t0, t0 + 0.05)
                    ticks = map((:fresh, :remake, :reinit)) do path
                        empty!(calls)
                        if path == :reinit
                            integ = init(prob0, Tsit5())
                            empty!(calls)
                            reinit!(integ; t0 = tspan[1], tf = tspan[2])
                            solve!(integ)
                        else
                            prob = path == :fresh ? ODEProblem(sys, [x => 1.0], tspan) :
                                remake(prob0; tspan)
                            solve(prob, Tsit5())
                        end
                        filter(<(tspan[2]), calls)
                    end
                    # the complete schedule, as `PeriodicCallback` computes it
                    expected = filter(<(tspan[2]), [(t0 + phase) + k * 0.005 for k in 0:20])
                    @test length(expected) >= 9
                    @test ticks[1] == ticks[2] == ticks[3] == expected
                    @test count(==(t0), ticks[1]) == nticks_at_t0
                end
            end
        end
    end

    vlk(v, i) = v[clamp(round(Int, i), 1, length(v))]
    @register_symbolic vlk(v::AbstractVector, i::Real)

    @testset "Issue#4870: Negative-edge affects are properly saved" begin
        # Case 1 of the issue
        gi = only(@discretes gi(t) = 1.0)
        ps = @parameters begin
            (up[1:3] = [1.0, 2.0, 1.0e6])
            (dn[1:3] = [-1.0e6, 0.5, 1.5])
        end
        upv, dnv = ps
        @variables y(t) = 0.0
        eqs = [D(y) ~ ifelse(t < 6, 0.5, -0.5)]   # triangle: 0 -> 3 -> 0

        cbu = SymbolicContinuousCallback([y ~ vlk(upv, gi)], [gi => min(gi + 1, 3)]; affect_neg = nothing)
        cbd = SymbolicContinuousCallback([y ~ vlk(dnv, gi)], nothing; affect_neg = [gi => max(gi - 1, 1)])
        @named sys = System(eqs, t, [y], [collect(Iterators.flatten(ps)); gi]; continuous_events = [cbu, cbd])
        s = mtkcompile(sys)
        sol = solve(ODEProblem(s, [], (0.0, 12.0)), Tsit5())
        @test sol[gi] ≈ [1, 2, 3, 2, 1]
    end
end

@testset "`ImperativeAffect` internals" begin
    @variables x(t) y(t)
    @parameters p
    @named sys = System([D(x) ~ p * x, D(y) ~ x], t)
    sys = complete(sys)

    @testset "`search_variables!` descends into non-symbolic entries" begin
        aff = ModelingToolkitBase.ImperativeAffect(
            (m, o, c, i) -> m; observed = (; xy = [x, y])
        )
        vars = Set{ModelingToolkitBase.SymbolicT}()
        SymbolicUtils.search_variables!(vars, aff)
        @test isequal(vars, Set(unwrap.([x, y])))
    end

    @testset "duplicate observed aliases warn" begin
        aff = ModelingToolkitBase.ImperativeAffect(
            (m, o, c, i) -> m, [x, y], [:a, :a], [], Symbol[], nothing, false
        )
        @test_logs (:warn, r"is aliased as a") match_mode = :any ModelingToolkitBase.compile_functional_affect(
            aff, sys
        )
    end

    @testset "`Substituter` on an `AffectSystem`" begin
        @parameters q
        aff = ModelingToolkitBase.AffectSystem(
            ModelingToolkitBase.SymbolicAffect([x ~ p]); iv = t, parent_sys = sys
        )
        subs = SymbolicUtils.Substituter{false}(
            Dict(unwrap(p) => unwrap(q)), SymbolicUtils.default_substitute_filter
        )
        newaff = subs(aff)
        @test isequal(only(observed(newaff.system)).rhs, unwrap(q))
        @test isequal(parameters(newaff.system), [unwrap(q)])
        @test isequal(newaff.parameters, [unwrap(q)])
    end
end

@testset "Issue#5220: array-valued continuous event conditions saving discretes" begin
    @variables x(t)[1:3]
    @discretes s(t)[1:3]
    flip = ModelingToolkitBase.ImperativeAffect(; modified = (; s)) do m, o, c, integ
        (; s = -m.s)
    end
    up = SymbolicContinuousCallback(
        [x .- [1.0, 2.0, 3.0] ~ zeros(3)], flip; affect_neg = nothing
    )
    down = SymbolicContinuousCallback(
        [x .+ [1.0, 2.0, 3.0] ~ zeros(3)], nothing; affect_neg = flip
    )
    @mtkcompile sys = System(
        [D(x) ~ [1.0, 1.0, -1.0]], t, [x], [s]; continuous_events = [up, down],
        initial_conditions = [x => zeros(3), s => ones(3)]
    )
    prob = ODEProblem(sys, [], (0.0, 4.0))
    vcb = get_callback(prob)
    @test vcb.len == 6
    @test length(vcb.saved_clock_partitions) == vcb.len
    sol = solve(prob, Tsit5())
    @test SciMLBase.successful_retcode(sol)
    @test sol(0.5; idxs = s) ≈ ones(3)
    @test sol(1.5; idxs = s) ≈ -ones(3)
    @test sol(2.5; idxs = s) ≈ ones(3)
    @test sol(3.5; idxs = s) ≈ -ones(3)
    @test sol[s] ≈ [ones(3), -ones(3), ones(3), -ones(3)]
end

@testset "Symbolic array index in affect (issue #5078)" begin
    @variables x(t) y(t)
    @discretes k(t)::Int = 1 c(t) = 1.0
    @parameters table[1:3] = [1.0, 2.0, 3.0]
    eqs = [D(x) ~ -c * x, 0 ~ y - x^2]
    event = SymbolicContinuousCallback(
        [x ~ 0.5] => [k ~ Pre(k) + 1, c ~ table[k]],
        discrete_parameters = [k, c],
    )
    @named sys = System(eqs, t, [x, y], [k, c, table]; continuous_events = [event])
    if @isdefined(ModelingToolkit)
        # ModelingToolkit.__mtkcompile calls discover_maybe_zeros; MTKBase's mtkcompile does not.
        sys = @test_nowarn mtkcompile(sys)
        scc = only(ModelingToolkitBase.continuous_events(sys))
        aff = ModelingToolkitBase.affects(scc)
        @test aff isa ModelingToolkitBase.AffectSystem
        # Pin the compiled affect's observed `c ~ table[...]` lookup.
        c_eq = only(filter(eq -> isequal(eq.lhs, unwrap(c)), observed(system(aff))))
        @test Symbolics.operation(unwrap(c_eq.rhs)) === getindex
        @test isequal(Symbolics.arguments(unwrap(c_eq.rhs))[1], unwrap(table))
    else
        tk = unwrap(table[k])
        @named raw = System(
            [k ~ Pre(k) + 1, c ~ table[k], 0 ~ y - x^2],
            t, [x, y, k, c], [tk, Pre(k)]; is_discrete = true
        )
        @test_nowarn ModelingToolkitBase.discover_maybe_zeros(raw)
    end
end

@testset "Issue#5077: nothing affect edges drop duplicate save and post-affect reinit" begin
    @variables x(t) y(t)
    @parameters k = 1.0
    eqs = [D(x) ~ -k, 0 ~ y - x^2]
    neg_hits = Ref(0)
    affect_neg = ModelingToolkitBase.ImperativeAffect(; modified = (;), observed = (;)) do m, o, ctx, integ
        neg_hits[] += 1
        nothing
    end

    # Negative crossing with affect_neg = nothing (issue reproducer)
    cb = SymbolicContinuousCallback(
        [x ~ 0], nothing; affect_neg = nothing,
        reinitializealg = DiffEqBase.BrownFullBasicInit()
    )
    @named sys = System(eqs, t, [x, y], [k]; continuous_events = [cb])
    sys = mtkcompile(sys)
    prob = ODEProblem(sys, [x => 1.0], (0.0, 2.0))
    sol = solve(prob, FBDF(); saveat = 0.5)
    @test SciMLBase.successful_retcode(sol)
    @test allunique(sol.t)
    @test minimum(t -> abs(t - 1), sol.t) < 1.0e-10

    # Symmetric: positive crossing with affect = nothing
    neg_hits[] = 0
    cb2 = SymbolicContinuousCallback(
        [x ~ 0], nothing; affect_neg = affect_neg,
        reinitializealg = DiffEqBase.BrownFullBasicInit()
    )
    @named sys2 = System(eqs, t, [x, y], [k]; continuous_events = [cb2])
    sys2 = mtkcompile(sys2)
    # x increases through 0
    prob2 = ODEProblem(sys2, [x => -1.0, k => -1.0], (0.0, 2.0))
    sol2 = solve(prob2, FBDF(); saveat = 0.5)
    @test SciMLBase.successful_retcode(sol2)
    @test neg_hits[] == 0
    @test allunique(sol2.t)
    @test minimum(t -> abs(t - 1), sol2.t) < 1.0e-10

    # VectorContinuousCallback: two conditions, ignored negative edges
    @variables z(t)
    eqs3 = [D(x) ~ -k, D(z) ~ -k, 0 ~ y - x^2]
    cb_a = SymbolicContinuousCallback(
        [x ~ 0], nothing; affect_neg = nothing,
        reinitializealg = DiffEqBase.BrownFullBasicInit()
    )
    cb_b = SymbolicContinuousCallback(
        [z ~ 0], nothing; affect_neg = nothing,
        reinitializealg = DiffEqBase.BrownFullBasicInit()
    )
    @named sys3 = System(eqs3, t, [x, y, z], [k]; continuous_events = [cb_a, cb_b])
    sys3 = mtkcompile(sys3)
    prob3 = ODEProblem(sys3, [x => 1.0, z => 1.5], (0.0, 2.0))
    sol3 = solve(prob3, FBDF(); saveat = 0.5)
    @test SciMLBase.successful_retcode(sol3)
    @test allunique(sol3.t)
    @test minimum(t -> abs(t - 1), sol3.t) < 1.0e-10
    @test minimum(t -> abs(t - 1.5), sol3.t) < 1.0e-6
end

@testset "Issue#5077: affect-less discrete and periodic events still solve" begin
    @variables x(t) y(t)
    @parameters k = 1.0
    eqs = [D(x) ~ -k, 0 ~ y - x^2]

    # Preset-time tick with no affect: still solves; saves include the tick.
    cb_preset = SymbolicDiscreteCallback([1.0], nothing)
    @named sys_p = System(eqs, t, [x, y], [k]; discrete_events = [cb_preset])
    sys_p = mtkcompile(sys_p)
    sol_p = solve(ODEProblem(sys_p, [x => 1.0], (0.0, 2.0)), FBDF(); saveat = 0.5)
    @test SciMLBase.successful_retcode(sol_p)
    @test all(t -> minimum(s -> abs(s - t), sol_p.t) < 1.0e-10, 0.5:0.5:2)
    @test any(t -> isapprox(t, 1.0; atol = 1.0e-10), sol_p.t)

    # Periodic tick with no affect: ticks at 0.5, 1.0, 1.5 (and possibly endpoints via save_positions).
    cb_per = SymbolicDiscreteCallback(0.5, nothing)
    @named sys_per = System(eqs, t, [x, y], [k]; discrete_events = [cb_per])
    sys_per = mtkcompile(sys_per)
    sol_per = solve(ODEProblem(sys_per, [x => 1.0], (0.0, 2.0)), FBDF())
    @test SciMLBase.successful_retcode(sol_per)
    @test sol_per.t[end] ≈ 2.0
    @test all(t -> minimum(s -> abs(s - t), sol_per.t) < 1.0e-8, 0.5:0.5:1.5)

    # Boolean discrete condition with no affect.
    cb_cond = SymbolicDiscreteCallback(x < 0.3, nothing)
    @named sys_c = System(eqs, t, [x, y], [k]; discrete_events = [cb_cond])
    sys_c = mtkcompile(sys_c)
    sol_c = solve(ODEProblem(sys_c, [x => 1.0], (0.0, 2.0)), FBDF(); saveat = 0.5)
    @test SciMLBase.successful_retcode(sol_c)
    @test all(t -> minimum(s -> abs(s - t), sol_c.t) < 1.0e-10, 0.5:0.5:2)
end

@testset "User `callback` with discrete events" begin
    @variables x(t) = 1.0
    @parameters k = 1.0
    @discretes d(t) = 0.0
    tick = SymbolicDiscreteCallback(0.1, [d ~ Pre(d) + 1]; discrete_parameters = [d])
    bump = SymbolicContinuousCallback([x ~ 0.2], [d ~ Pre(d) + 0.5]; discrete_parameters = [d])
    kick(integ) = (integ.u[1] += 1.0)
    for continuous_events in ([], [bump])
        @mtkcompile sys = System(
            [D(x) ~ -k * x + 0.01 * d], t, [x], [k, d];
            discrete_events = [tick], continuous_events
        )
        ref = solve(
            ODEProblem(sys, [], (0.0, 1.0)), Tsit5(); tstops = [0.5], abstol = 1.0e-10, reltol = 1.0e-10
        )
        user = DiscreteCallback((u, t, integ) -> t == 0.5, kick)
        prob = ODEProblem(sys, [], (0.0, 1.0); callback = user)
        @test user in get_callback(prob).discrete_callbacks
        sol = solve(prob, Tsit5(); tstops = [0.5], abstol = 1.0e-10, reltol = 1.0e-10)
        @test SciMLBase.successful_retcode(sol)
        # the kick decays like the homogeneous solution: the events depend only on time
        @test sol(1.0; idxs = x) - ref(1.0; idxs = x) ≈ exp(-0.5) rtol = 1.0e-6
        @test sol.ps[d] == ref.ps[d]
    end
end

@testset "ODEProblems built from the same system have the same type" begin
    @variables x(t)
    @parameters a t1
    @mtkcompile sys1 = System(
        [D(x) ~ -a * x], t; discrete_events = [[1.0] => [x ~ Pre(x) + 1]],
        continuous_events = [[x ~ 0.5] => [x ~ Pre(x) + 1]]
    )
    # symbolic tstops are also compiled into a generated function
    @mtkcompile sys2 = System(
        [D(x) ~ -a * x], t, [x], [a, t1];
        discrete_events = [(t == t1) => [x ~ Pre(x) + 1]], tstops = [[t1]]
    )
    # a new type for each build makes the solver recompile for each new problem
    for (sys, op) in ((sys1, [x => 1.0, a => 1.0]), (sys2, [x => 1.0, a => 1.0, t1 => 2.0]))
        prob1 = ODEProblem(sys, op, (0.0, 5.0))
        prob2 = ODEProblem(sys, op, (0.0, 5.0))
        @test typeof(prob1) == typeof(prob2)
    end
end

@testset "Code-generation options of the problem reach the event code" begin
    @variables x(t) = 1.0
    @discretes c(t) = 0.0
    # `sqrt` of a negative number is `NaN` with the default `nanmath = true`, and a
    # `DomainError` with `nanmath = false`
    affect = [c ~ sqrt(Pre(x) - 5)]
    imperative = ModelingToolkitBase.ImperativeAffect(
        modified = (; c), observed = (; root = sqrt(x - 5))
    ) do m, o, ctx, integ
        (; c = o.root)
    end
    tick = SymbolicDiscreteCallback(0.5, affect; discrete_parameters = [c])
    cross = SymbolicContinuousCallback([x ~ 0.5], affect; discrete_parameters = [c])
    tock = SymbolicDiscreteCallback(0.5, imperative; discrete_parameters = [c])
    for events in (
            (; discrete_events = [tick]), (; continuous_events = [cross]),
            (; discrete_events = [tock]),
        )
        @mtkcompile sys = System([D(x) ~ -x], t, [x], [c]; events...)
        sol = solve(ODEProblem(sys, [], (0.0, 1.0)), Tsit5())
        @test isnan(sol.ps[c][end])
        @test_throws DomainError solve(ODEProblem(sys, [], (0.0, 1.0); nanmath = false), Tsit5())
    end
    # `JumpProblem` compiles the events itself
    @variables n(t) = 10.0
    @parameters k = 0.1
    @mtkcompile sys = System(
        [D(x) ~ -x], t, [x, n], [k, c];
        jumps = [SymbolicMassActionJump(k, [n => 1], [n => -1])], discrete_events = [tick]
    )
    sol = solve(JumpProblem(sys, [], (0.0, 1.0)), Tsit5())
    @test isnan(sol.ps[c][end])
    @test_throws DomainError solve(JumpProblem(sys, [], (0.0, 1.0); nanmath = false), Tsit5())
    # `iip_config` and `skipzeros` describe the problem's function, not the event code
    below = SymbolicDiscreteCallback(x < 0.5, [c ~ Pre(c) + 1]; discrete_parameters = [c])
    @mtkcompile sys = System([D(x) ~ -x], t, [x], [c]; discrete_events = [below])
    sol = solve(ODEProblem{true}(sys, [], (0.0, 1.0); iip_config = (false, true)), Tsit5())
    @test SciMLBase.successful_retcode(sol)
    reset = SymbolicDiscreteCallback(0.5, [c ~ 0]; discrete_parameters = [c])
    @mtkcompile sys = System([D(x) ~ -x], t, [x], [c]; discrete_events = [reset])
    sol = solve(ODEProblem(sys, [x => 1.0, c => 5.0], (0.0, 1.0); skipzeros = true), Tsit5())
    @test sol.ps[c][end] == 0
end

include("replay_affect.jl")

@testset "Discrete storage before the first save" for Time in (Float32, Float64)
    storage = ModelingToolkitBase.TrackedDiscreteStorage((:a, :b), (1.0, 2.0), Float64, Time)
    @test storage.save_times === nothing
    @test fieldtype(typeof(storage), :save_times) === Union{Nothing, Vector{Time}}
    @test length(storage.positions) == 2 && all(isempty, storage.positions)
    @test storage.positions[1] !== storage.positions[2]
end

@testset "Replay is internal to imperative affects" begin
    @variables x(t) = 1.0
    @discretes p(t) = 1.0
    writer = ModelingToolkitBase.ImperativeAffect((m, o, ctx, integ) -> (; p = 2.0); modified = (; p))
    event = SymbolicDiscreteCallback([0.25f0], writer)
    @mtkcompile sys = System([D(x) ~ p], t, [x], [p]; discrete_events = [event])
    prob = ODEProblem(sys, [], (0.0f0, 0.5f0))
    sol = solve(prob, Tsit5())
    storage = ModelingToolkitBase.discrete_save_storage(sol)
    @test fieldtype(typeof(storage), :save_times) === Union{Nothing, typeof(sol.t)}
    @test storage.save_times === sol.t

    reader = ModelingToolkitBase.ImperativeAffect((m, o, ctx, integ, observed_at) -> nothing; observed = (; p))
    compiled = ModelingToolkitBase.compile_functional_affect(reader, sys)
    @test_throws MethodError compiled(SciMLBase.init(prob, Tsit5()))
end

@testset "saved-index observations preserve coincident affect phases" begin
    @variables phase_x(t) = 1.0 [irreducible = true]
    @discretes phase_p(t) = 1.0
    function set_phase(modified, observed, ctx, integrator)
        return (; phase_x = ctx, phase_p = ctx)
    end
    first_event = SymbolicDiscreteCallback(
        [0.02], ModelingToolkitBase.ImperativeAffect(
            set_phase; modified = (; phase_x, phase_p), ctx = 2.0
        ); reinitializealg = SciMLBase.NoInit()
    )
    second_event = SymbolicDiscreteCallback(
        [0.02], ModelingToolkitBase.ImperativeAffect(
            set_phase; modified = (; phase_x, phase_p), ctx = 3.0
        ); reinitializealg = SciMLBase.NoInit()
    )
    pairs = Tuple{Float64, Float64}[]
    function read_phases(modified, observed, ctx, integrator, observed_at)
        sol = SciMLBase.get_sol(integrator)
        empty!(pairs)
        for i in eachindex(sol.t)
            sol.t[i] == 0.02 || continue
            point = observed_at(sol, i)
            push!(pairs, (point.phase_x, point.phase_p))
        end
        return (;)
    end
    read_event = SymbolicDiscreteCallback(
        [0.03], ModelingToolkitBase.ImperativeAffect(
            ReplayAffect(read_phases); observed = (; phase_x, phase_p)
        ); reinitializealg = SciMLBase.NoInit()
    )
    @mtkcompile sys = System(
        [D(phase_x) ~ 0.0], t, [phase_x], [phase_p];
        discrete_events = [first_event, second_event, read_event]
    )
    sol = solve(ODEProblem(sys, [], (0.0, 0.04)), Tsit5(); dt = 0.01, adaptive = false)
    @test SciMLBase.successful_retcode(sol)
    event_indices = findall(==(0.02), sol.t)
    @test sol[phase_x][event_indices] == [1.0, 2.0, 2.0, 3.0]
    @test pairs == [(1.0, 1.0), (2.0, 2.0), (2.0, 2.0), (3.0, 3.0)]

    @testset "initial-time preset affects" begin
        for t0 in (0.0, 0.5), save_start in (true, false)
            init_first = SymbolicDiscreteCallback(
                [t0], ModelingToolkitBase.ImperativeAffect(
                    set_phase; modified = (; phase_x, phase_p), ctx = 2.0
                ); reinitializealg = SciMLBase.NoInit()
            )
            init_second = SymbolicDiscreteCallback(
                [t0], ModelingToolkitBase.ImperativeAffect(
                    set_phase; modified = (; phase_x, phase_p), ctx = 3.0
                ); reinitializealg = SciMLBase.NoInit()
            )
            init_pairs = Tuple{Float64, Float64}[]
            function read_init_phases(modified, observed, ctx, integrator, observed_at)
                sol = SciMLBase.get_sol(integrator)
                empty!(init_pairs)
                for i in eachindex(sol.t)
                    sol.t[i] == t0 || continue
                    point = observed_at(sol, i)
                    push!(init_pairs, (point.phase_x, point.phase_p))
                end
                return (;)
            end
            init_read = SymbolicDiscreteCallback(
                [t0 + 0.03], ModelingToolkitBase.ImperativeAffect(
                    ReplayAffect(read_init_phases); observed = (; phase_x, phase_p)
                ); reinitializealg = SciMLBase.NoInit()
            )
            @mtkcompile init_sys = System(
                [D(phase_x) ~ 0.0], t, [phase_x], [phase_p];
                discrete_events = [init_first, init_second, init_read]
            )
            init_sol = solve(
                ODEProblem(init_sys, [], (t0, t0 + 0.04)), Tsit5();
                dt = 0.01, adaptive = false, save_start
            )
            @test SciMLBase.successful_retcode(init_sol)
            init_indices = findall(==(t0), init_sol.t)
            expected = save_start ? [(1.0, 1.0), (3.0, 3.0)] : [(3.0, 3.0)]
            @test init_sol[phase_x][init_indices] == first.(expected)
            @test init_pairs == expected
        end
    end

    @testset "discarded solutions release discrete save-position bookkeeping" begin
        kept = solve(ODEProblem(sys, [], (0.0, 0.04)), Tsit5(); dt = 0.01, adaptive = false)
        kept_ref = WeakRef(ModelingToolkitBase.discrete_save_storage(kept).positions)
        dropped_refs = WeakRef[]
        @noinline function run_and_drop!(refs, prob)
            for _ in 1:50
                s = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
                push!(refs, WeakRef(ModelingToolkitBase.discrete_save_storage(s).positions))
                s = nothing
            end
            return nothing
        end
        run_and_drop!(dropped_refs, ODEProblem(sys, [], (0.0, 0.04)))
        solve(ODEProblem(sys, [], (0.0, 0.04)), Tsit5(); dt = 0.01, adaptive = false)
        GC.gc(true)
        GC.gc(true)
        @test all(r -> r.value === nothing, dropped_refs)
        @test kept_ref.value !== nothing
        kept_indices = findall(==(0.02), kept.t)
        p_getter = SymbolicIndexingInterface.getp(sys, phase_p)
        kept_pairs = [
            (
                kept[phase_x][i],
                p_getter(ModelingToolkitBase.solution_index_parameter_values(kept, i)),
            )
                for i in kept_indices
        ]
        @test kept_pairs == [(1.0, 1.0), (2.0, 2.0), (2.0, 2.0), (3.0, 3.0)]
    end

    @testset "deferred first partition save uses live pre-affect values" begin
        @variables def_x(t) = 1.0 [irreducible = true]
        @discretes def_p(t) = 1.0
        def_init = SymbolicDiscreteCallback(
            Float64[], nothing;
            initialize = ModelingToolkitBase.ImperativeAffect(
                (m, o, ctx, integ) -> (; def_x = 10.0, def_p = 10.0);
                modified = (; def_x, def_p)
            ),
            reinitializealg = SciMLBase.NoInit(),
            initialize_save_discretes = false
        )
        def_late = SymbolicDiscreteCallback(
            [0.02], ModelingToolkitBase.ImperativeAffect(
                (m, o, ctx, integ) -> (; def_x = 11.0, def_p = 11.0);
                modified = (; def_x, def_p)
            );
            reinitializealg = SciMLBase.NoInit(),
            initialize_save_discretes = false
        )
        def_pairs = Tuple{Float64, Float64}[]
        function read_deferred_pairs(m, o, ctx, integ, observed_at)
            sol = SciMLBase.get_sol(integ)
            empty!(def_pairs)
            for i in eachindex(sol.t)
                sol.t[i] == 0.02 || continue
                pt = observed_at(sol, i)
                push!(def_pairs, (pt.def_x, pt.def_p))
            end
            return (;)
        end
        def_read = SymbolicDiscreteCallback(
            [0.03], ModelingToolkitBase.ImperativeAffect(
                ReplayAffect(read_deferred_pairs); observed = (; def_x, def_p)
            ); reinitializealg = SciMLBase.NoInit()
        )
        @mtkcompile def_sys = System(
            [D(def_x) ~ 0.0], t, [def_x], [def_p];
            discrete_events = [def_init, def_late, def_read]
        )
        def_sol = solve(ODEProblem(def_sys, [], (0.0, 0.04)), Tsit5(); dt = 0.01, adaptive = false)
        @test SciMLBase.successful_retcode(def_sol)
        @test def_sol.discretes[1].t == [0.02]
        @test def_pairs == [(10.0, 10.0), (11.0, 11.0)]
    end
end

@testset "saved-index replay uses original positions and private parameters" begin
    @variables x(t) = 1.0 [irreducible = true] y(t) = 3.0 [irreducible = true]
    @discretes p(t) = 1.0
    write_event = SymbolicDiscreteCallback(
        [0.02], ModelingToolkitBase.ImperativeAffect(
            (m, o, ctx, integ) -> (; x = 2.0, p = 2.0); modified = (; x, p)
        ); reinitializealg = SciMLBase.NoInit()
    )
    reader = Ref{Any}()
    read_event = SymbolicDiscreteCallback(
        [0.03], ModelingToolkitBase.ImperativeAffect(
            ReplayAffect((m, o, ctx, integ, observed_at) -> (reader[] = observed_at; nothing));
            observed = (; x, p)
        ); reinitializealg = SciMLBase.NoInit()
    )
    @mtkcompile sys = System(
        [D(x) ~ 0.0, D(y) ~ 1.0], t, [x, y], [p]; discrete_events = [write_event, read_event]
    )
    prob = ODEProblem(sys, [], (0.0, 0.04))
    sol = solve(prob, Tsit5(); dt = 0.01, adaptive = false)
    pre, post = findall(==(0.02), sol.t)
    collection = get_parameter_timeseries_collection(sol)
    p_getter = getp(sys, p)
    cache = parameter_values(collection)
    original = p_getter(cache)
    @test original == 1.0

    @test reader[](sol, pre) == (; x = 1.0, p = 1.0)
    @test reader[](sol, post) == (; x = 2.0, p = 2.0)
    @test_throws ArgumentError reader[](sol[[post]], 1)

    pre_ready = Channel{Nothing}(1)
    post_ready = Channel{Nothing}(1)
    pre_task = @async begin
        buffer = ModelingToolkitBase.solution_index_parameter_values(sol, pre)
        put!(pre_ready, nothing)
        take!(post_ready)
        p_getter(buffer)
    end
    post_task = @async begin
        take!(pre_ready)
        buffer = ModelingToolkitBase.solution_index_parameter_values(sol, post)
        put!(post_ready, nothing)
        p_getter(buffer)
    end
    bind(pre_ready, pre_task)
    bind(post_ready, post_task)
    @test (fetch(pre_task), fetch(post_task)) == (1.0, 2.0)
    @test p_getter(cache) == original

    foreach(empty!, ModelingToolkitBase.discrete_save_storage(sol).positions)
    @test_throws ArgumentError reader[](sol, pre)

    partial = solve(prob, Tsit5(); dt = 0.01, adaptive = false, save_idxs = [x, p])
    @test SciMLBase.successful_retcode(partial)
    before, after = findall(==(0.02), partial.t)
    @test reader[](partial, before) == (; x = 1.0, p = 1.0)
    @test reader[](partial, after) == (; x = 2.0, p = 2.0)

    @discretes q(t) = 3.0 r(t) = 4.0
    other = SymbolicDiscreteCallback(
        [0.01], [q ~ 5.0, r ~ 6.0]; discrete_parameters = [q, r], reinitializealg = SciMLBase.NoInit()
    )
    @mtkcompile mixed = System(
        [D(x) ~ 0.0, D(y) ~ 1.0], t, [x, y], [p, q, r]; discrete_events = [other, write_event, read_event]
    )
    mixed_sol = solve(
        ODEProblem(mixed, [], (0.0, 0.04)), Tsit5(); dt = 0.01, adaptive = false, save_idxs = [x, p, q]
    )
    @test SciMLBase.successful_retcode(mixed_sol)
    before, after = findall(==(0.02), mixed_sol.t)
    @test reader[](mixed_sol, before) == (; x = 1.0, p = 1.0)
    @test reader[](mixed_sol, after) == (; x = 2.0, p = 2.0)
    @test_throws ArgumentError ModelingToolkitBase.solution_index_parameter_values(mixed_sol, before)
end

@testset "Replayed arrays are independent of saved values" begin
    @variables x(t) = 1.0 [irreducible = true]
    @discretes p(t)[1:2]
    write_event = SymbolicDiscreteCallback(
        [0.02], ModelingToolkitBase.ImperativeAffect(
            (m, o, ctx, integ) -> (; p = -m.p); modified = (; p)
        ); reinitializealg = SciMLBase.NoInit()
    )
    @mtkcompile sys = System(
        [D(x) ~ 0.0], t, [x], [p]; discrete_events = [write_event],
        initial_conditions = [p => [3.0, 4.0]]
    )
    sol = solve(ODEProblem(sys, [], (0.0, 0.04)), Tsit5(); dt = 0.01, adaptive = false)
    @test SciMLBase.successful_retcode(sol)
    get_p = getp(sys, p)
    post = findlast(==(0.02), sol.t)
    a = ModelingToolkitBase.solution_index_parameter_values(sol, post)
    b = ModelingToolkitBase.solution_index_parameter_values(sol, post)
    get_p(a)[1] = 1234.0
    @test get_p(b) == [-3.0, -4.0]
    @test sol[p][end] == [-3.0, -4.0]
end

@testset "deferred first save of $kind writer replays both phases" for (kind, compiled_type) in (
        ("an imperative", ModelingToolkitBase.FunctionalAffect),
        ("an explicit equation", ModelingToolkitBase.ExplicitAffect),
        ("an implicit equation", ModelingToolkitBase.ImplicitAffect),
    )
    @variables x(t) = 1.0 [irreducible = true]
    @discretes p(t) = 1.0
    options = (; reinitializealg = SciMLBase.NoInit(), initialize_save_discretes = false)
    writer = if compiled_type === ModelingToolkitBase.FunctionalAffect
        SymbolicDiscreteCallback(
            [0.25], ModelingToolkitBase.ImperativeAffect(
                (m, o, ctx, integ) -> (; x = 2.0, p = 2.0); modified = (; x, p)
            ); options...
        )
    elseif compiled_type === ModelingToolkitBase.ExplicitAffect
        SymbolicDiscreteCallback([0.25], [x ~ 2.0, p ~ 2.0]; discrete_parameters = [p], options...)
    else
        SymbolicDiscreteCallback(
            [0.25], [x ~ 2.0, 0 ~ p^3 + p - 10.0]; discrete_parameters = [p], options...
        )
    end
    reader = Ref{Any}()
    read_event = SymbolicDiscreteCallback(
        [0.4], ModelingToolkitBase.ImperativeAffect(
            ReplayAffect((m, o, ctx, integ, observed_at) -> (reader[] = observed_at; nothing));
            observed = (; x, p)
        ); reinitializealg = SciMLBase.NoInit()
    )
    @mtkcompile sys = System([D(x) ~ 0.0], t, [x], [p]; discrete_events = [writer, read_event])
    compiled = Any[]
    record(aff, ev, sys; role) = (push!(compiled, aff); aff)
    prob = ODEProblem(sys, [], (0.0, 0.5); affect_transform = record)
    @test first(compiled) isa compiled_type

    sol = solve(prob, Tsit5())
    replayed = [reader[](sol, i) for i in findall(==(0.25), sol.t)]
    @test [point.x for point in replayed] == [1.0, 2.0]
    @test [point.p for point in replayed] ≈ [1.0, 2.0]
    # no discrete value was saved by the initial time
    @test_throws ArgumentError reader[](sol, firstindex(sol.t))

    @testset "force-save around the write" begin
        function save_around_write(aff, ev, sys; role)
            aff isa compiled_type && !isempty(aff.mod_partitions) || return aff
            return function (integ)
                SciMLBase.savevalues!(integ, true)
                aff(integ)
                SciMLBase.savevalues!(integ, true)
                return
            end
        end
        transformed = ODEProblem(sys, [], (0.0, 0.5); affect_transform = save_around_write)
        sol = solve(transformed, Tsit5(); save_everystep = false)
        event = findall(==(0.25), sol.t)
        replayed = [reader[](sol, i) for i in event]
        @test [point.x for point in replayed] == [1.0, 1.0, 2.0, 2.0]
        @test [point.p for point in replayed] ≈ [1.0, 1.0, 2.0, 2.0]
    end

    unsaved = solve(prob, Tsit5(); save_discretes = false)
    @test_throws ArgumentError reader[](unsaved, findfirst(==(0.25), unsaved.t))
    @test isempty(ModelingToolkitBase.discrete_save_storage(unsaved).slot_values)
end

@testset "saved-index replay requires the observed unknowns to be saved (hooks: $hooked)" for hooked in (true, false)
    @variables x(t) = 10.0 y(t) = 20.0 u(t)[1:2] = [1.0, 2.0] z(t)
    readers = Dict{Symbol, Any}()
    function capture(name, time, observed)
        affect = ModelingToolkitBase.ImperativeAffect(
            ReplayAffect((m, o, ctx, integ, observed_at) -> (readers[name] = observed_at; nothing)); observed
        )
        return SymbolicDiscreteCallback([time], affect; reinitializealg = SciMLBase.NoInit())
    end
    @mtkcompile sys = System(
        [D(x) ~ 2.0, D(y) ~ 4.0, D(u) ~ -u], t, [x, y, u], []; observed = [z ~ 3y],
        discrete_events = [
            capture(:xy, 0.6, (; x, y)), capture(:x, 0.7, (; x)),
            capture(:z, 0.8, (; z)), capture(:u, 0.9, (; u = collect(u))),
            capture(:pair, 0.95, (; pair = (x, y))),
        ]
    )
    strip_hooks(aff, ev, sys; role) = aff isa ModelingToolkitBase.FunctionalAffect ?
        ModelingToolkitBase.without_parameter_hooks(aff) : aff
    prob = ODEProblem(sys, [], (0.0, 1.0); affect_transform = hooked ? nothing : strip_hooks)
    function replay(name; kwargs...)
        sol = solve(prob, Tsit5(); tstops = [0.5], kwargs...)
        return readers[name](sol, findfirst(==(0.5), sol.t))
    end

    point = replay(:xy)
    @test point.x ≈ 11.0
    @test point.y ≈ 22.0
    @test_throws ArgumentError replay(:xy; save_idxs = [x])
    @test replay(:x; save_idxs = [x]).x ≈ 11.0
    @test_throws ArgumentError replay(:z; save_idxs = [x])
    @test replay(:z; save_idxs = [y]).z ≈ 66.0
    @test_throws ArgumentError replay(:pair; save_idxs = [x])
    @test all(replay(:pair; save_idxs = [x, y]).pair .≈ (11.0, 22.0))
    @test_throws ArgumentError replay(:u; save_idxs = [x, u[1]])
    @test replay(:u; save_idxs = [u]).u == replay(:u).u
end

@testset "observed alias with a symbolic subscript" begin
    @variables x(t) = 0.0 u(t)[1:2] = [5.0, 20.0] z(t)
    @parameters k::Int = 2
    point = Ref{Any}()
    reader = Ref{Any}()
    read_point = SymbolicDiscreteCallback(
        [0.75], ModelingToolkitBase.ImperativeAffect(
            (m, o, ctx, integ) -> (point[] = o; nothing); observed = (; z)
        ); reinitializealg = SciMLBase.NoInit()
    )
    capture_reader = SymbolicDiscreteCallback(
        [0.8], ModelingToolkitBase.ImperativeAffect(
            ReplayAffect((m, o, ctx, integ, observed_at) -> (reader[] = observed_at; nothing));
            observed = (; z)
        ); reinitializealg = SciMLBase.NoInit()
    )
    @mtkcompile sys = System(
        [D(x) ~ 1.0, D(u) ~ [1.0, 4.0]], t, [x, u], [k]; observed = [z ~ u[k]],
        discrete_events = [read_point, capture_reader]
    )
    prob = ODEProblem(sys, [], (0.0, 1.0))
    function replay(; kwargs...)
        sol = solve(prob, Tsit5(); tstops = [0.5], kwargs...)
        return reader[](sol, findfirst(==(0.5), sol.t)).z
    end
    @test replay() ≈ 22.0
    @test point[].z ≈ 23.0
    @test replay(; save_idxs = [u]) ≈ 22.0
    @test_throws ArgumentError replay(; save_idxs = [u[1]])
end

@testset "replayed symbolic subscripts use the saved discrete" begin
    @variables u(t)[1:2] = [5.0, 20.0] z(t)
    @discretes k(t)::Int = 2
    reader = Ref{Any}()
    events = [
        SymbolicDiscreteCallback(
            [0.6], ModelingToolkitBase.ImperativeAffect(
                (m, o, ctx, integ) -> (; k = 1); modified = (; k)
            ); reinitializealg = SciMLBase.NoInit()
        ),
        SymbolicDiscreteCallback(
            [0.8], ModelingToolkitBase.ImperativeAffect(
                ReplayAffect((m, o, ctx, integ, observed_at) -> (reader[] = observed_at; nothing));
                observed = (; z)
            ); reinitializealg = SciMLBase.NoInit()
        ),
    ]
    @mtkcompile sys = System(
        [D(u) ~ [1.0, 4.0]], t, [u], [k]; observed = [z ~ u[k]], discrete_events = events
    )
    sol = solve(ODEProblem(sys, [], (0.0, 1.0)), Tsit5(); tstops = [0.5])
    @test reader[](sol, findfirst(==(0.5), sol.t)).z ≈ 22.0
    @test reader[](sol, lastindex(sol.t)).z ≈ 6.0
end

@testset "replaying discretes needs split parameters (split: $split)" for split in (true, false)
    @variables x(t) = 1.0 [irreducible = true]
    @variables u(t)[1:2] = [5.0, 20.0] total(t)
    @discretes p(t) = 1.0
    write_event = SymbolicDiscreteCallback(
        [0.25], [x ~ 2.0, p ~ 2.0]; discrete_parameters = [p],
        reinitializealg = SciMLBase.NoInit()
    )
    readers = Dict{Symbol, Any}()
    function capture(name, observed)
        affect = ModelingToolkitBase.ImperativeAffect(
            ReplayAffect((m, o, ctx, integ, observed_at) -> (readers[name] = observed_at; nothing)); observed
        )
        return SymbolicDiscreteCallback([0.4], affect; reinitializealg = SciMLBase.NoInit())
    end
    sys = mtkcompile(
        System(
            [D(x) ~ 0.0, D(u) ~ [1.0, 4.0]], t, [x, u], [p]; observed = [total ~ sum(u)],
            discrete_events = [
                write_event, capture(:xp, (; x, p)), capture(:x, (; x)), capture(:total, (; total)),
            ], name = :sys
        ); split
    )
    prob = ODEProblem(sys, [], (0.0, 0.5))
    sol = solve(prob, Tsit5())
    saves = findall(==(0.25), sol.t)
    @test [readers[:x](sol, i).x for i in saves] == [1.0, 2.0]
    if split
        @test [readers[:xp](sol, i) for i in saves] == [(; x = 1.0, p = 1.0), (; x = 2.0, p = 2.0)]
    else
        for i in saves
            @test_throws ArgumentError readers[:xp](sol, i)
        end
    end
    @test readers[:xp](sol.u[first(saves)], prob.p, 0.25) == (; x = 1.0, p = 1.0)

    partial = solve(prob, Tsit5(); save_idxs = [u[1]])
    @test_throws ArgumentError readers[:total](partial, 1)
end

@testset "saved-index replay rejects an unpartitioned discrete written through setp" begin
    @variables x(t) = 0.0
    @discretes p(t) = 1.0
    writer = ModelingToolkitBase.ImperativeAffect() do m, o, ctx, integ
        set_p!(integ, 2.0)
        return (;)
    end
    live_values = Float64[]
    reader = Ref{Any}()
    reader_affect = ReplayAffect() do m, o, ctx, integ, observed_at
        push!(live_values, o.p)
        reader[] = observed_at
        return (;)
    end
    observe = ModelingToolkitBase.ImperativeAffect(reader_affect; observed = (; p))
    events = [
        SymbolicDiscreteCallback([0.25], writer; reinitializealg = SciMLBase.NoInit()),
        SymbolicDiscreteCallback([0.125, 0.375], observe; reinitializealg = SciMLBase.NoInit()),
    ]
    @mtkcompile sys = System([D(x) ~ p], t, [x], [p]; discrete_events = events) split = false
    prob = ODEProblem(sys, [], (0.0, 0.5))
    set_p! = setp(prob, p)
    sol = solve(prob, Tsit5())
    @test SciMLBase.successful_retcode(sol)
    @test live_values == [1.0, 2.0]
    @test_throws ArgumentError reader[](sol, firstindex(sol.t))
end

@testset "replay of a discrete written only at $slot" for slot in (:initialize, :finalize)
    @variables x(t) = 1.0 [irreducible = true]
    @discretes p(t) = 1.0 q(t) = 1.0
    lifecycle = ModelingToolkitBase.ImperativeAffect(
        (m, o, ctx, integ) -> (; x = 2.0, p = 2.0); modified = (; x, p)
    )
    lifecycle_event = SymbolicDiscreteCallback(
        [0.25]; reinitializealg = SciMLBase.NoInit(), (slot => lifecycle,)...
    )
    tick = SymbolicDiscreteCallback(
        [0.125], [q ~ 3.0]; discrete_parameters = [q], reinitializealg = SciMLBase.NoInit()
    )
    readers = Dict{Symbol, Any}()
    function capture(name, observed)
        affect = ModelingToolkitBase.ImperativeAffect(
            ReplayAffect((m, o, ctx, integ, observed_at) -> (readers[name] = observed_at; nothing)); observed
        )
        return SymbolicDiscreteCallback([0.375], affect; reinitializealg = SciMLBase.NoInit())
    end
    @mtkcompile sys = System(
        [D(x) ~ 0.0], t, [x], [p, q];
        discrete_events = [
            lifecycle_event, tick, capture(:x, (; x)), capture(:p, (; p)),
            capture(:q, (; q)), capture(:pq, (; p, q)),
        ]
    )
    function hook_free_readers(affect, cb, sys; role)
        return affect isa ModelingToolkitBase.FunctionalAffect ?
            ModelingToolkitBase.without_parameter_hooks(affect) : affect
    end
    prob = ODEProblem(sys, [], (0.0, 0.5); affect_transform = hook_free_readers)
    sol = solve(prob, Tsit5())
    @test SciMLBase.successful_retcode(sol)
    first_save = firstindex(sol.t)
    @test readers[:x](sol, first_save).x == 1.0
    @test readers[:x](sol, findfirst(==(0.375), sol.t)).x == (slot === :initialize ? 2.0 : 1.0)
    @test readers[:q](sol, first_save).q == 1.0
    @test readers[:q](sol, lastindex(sol.t)).q == 3.0
    @test_throws ArgumentError readers[:p](sol, first_save)
    @test_throws ArgumentError readers[:pq](sol, first_save)
end

@testset "Saved states bracket initialization and finalization" begin
    @variables x(t) = 1.0 [irreducible = true]
    @discretes p(t) = 1.0
    initial = ModelingToolkitBase.ImperativeAffect(
        (m, o, ctx, integ) -> (; p = 2.0); modified = (; p)
    )
    final = ModelingToolkitBase.ImperativeAffect(
        (m, o, ctx, integ) -> (; x = 4.0, p = 4.0); modified = (; x, p)
    )
    events = [
        SymbolicDiscreteCallback([0.0], initial; reinitializealg = SciMLBase.NoInit()),
        SymbolicDiscreteCallback(
            [0.25], [p ~ 3.0]; discrete_parameters = [p], reinitializealg = SciMLBase.NoInit()
        ),
        SymbolicDiscreteCallback([0.375]; finalize = final, reinitializealg = SciMLBase.NoInit()),
    ]
    @mtkcompile sys = System([D(x) ~ 0.0], t, [x], [p]; discrete_events = events)
    function strip_hooks(affect, cb, sys; role)
        return affect isa ModelingToolkitBase.FunctionalAffect ?
            ModelingToolkitBase.without_parameter_hooks(affect) : affect
    end
    get_p = SymbolicIndexingInterface.getp(sys, p)
    function save_final(save_before, save_after)
        return function (affect, cb, sys; role)
            role === :finalize || return affect
            return function (integ)
                save_before && SciMLBase.savevalues!(integ, true)
                affect(integ)
                save_after && SciMLBase.savevalues!(integ, true)
                return
            end
        end
    end
    for (transform, expected) in (
            (nothing, [(4.0, 4.0)]),
            (strip_hooks, [(4.0, 4.0)]),
            (save_final(true, false), [(1.0, 3.0)]),
            (save_final(false, true), [(4.0, 4.0)]),
            (save_final(true, true), [(1.0, 3.0), (4.0, 4.0)]),
        )
        prob = ODEProblem(sys, [], (0.0, 0.5); affect_transform = transform)
        sol = solve(prob, Tsit5(); save_everystep = false, save_start = true, save_end = true)
        @test SciMLBase.successful_retcode(sol)
        saved = [get_p(ModelingToolkitBase.solution_index_parameter_values(sol, i)) for i in eachindex(sol.t)]
        @test first(saved) == 1.0
        @test saved[findall(==(0.25), sol.t)] == [2.0, 3.0]
        endpoint = findall(==(0.5), sol.t)
        @test collect(zip(sol[x][endpoint], saved[endpoint])) == expected
    end

    @testset "continue at the endpoint (clock first: $clock_first)" for clock_first in (true, false)
        prob = ODEProblem(sys, [], (0.0, 0.5))
        integ = init(prob, Tsit5(); save_everystep = false, save_start = true, save_end = true)
        solve!(integ)
        reinit!(integ; t0 = 0.5, tf = 1.0, erase_sol = false)
        setu(prob, x)(integ, 8.0)
        setp(prob, p)(integ, 8.0)
        partition = timeseries_parameter_index(sys, p).timeseries_idx
        clock_first && SciMLBase.save_discretes!(integ, partition)
        SciMLBase.savevalues!(integ, true)
        clock_first || SciMLBase.save_discretes!(integ, partition)

        sol = SciMLBase.get_sol(integ)
        endpoint = findall(==(0.5), sol.t)
        saved = [get_p(ModelingToolkitBase.solution_index_parameter_values(sol, i)) for i in endpoint]
        @test sol[x][endpoint] == [4.0, 8.0]
        @test saved == [4.0, 8.0]
    end
end

@testset "`affect_transform` can omit a grouped continuous finalizer" begin
    @variables x(t) = 1.0 [irreducible = true]
    @discretes p(t) = 1.0
    final = ModelingToolkitBase.ImperativeAffect(
        (m, o, ctx, integ) -> (; p = 4.0); modified = (; p)
    )
    roots = SymbolicContinuousCallback(
        [t ~ 0.125, t ~ 0.375]; finalize = final, reinitializealg = SciMLBase.NoInit()
    )
    tick = SymbolicDiscreteCallback(
        [0.25], [p ~ 2.0]; discrete_parameters = [p], reinitializealg = SciMLBase.NoInit()
    )
    @mtkcompile sys = System(
        [D(x) ~ p], t, [x], [p]; continuous_events = [roots], discrete_events = [tick]
    )
    omit_finalizer(affect, cb, sys; role) = role === :finalize ? nothing : affect
    for save_discretes in (true, false)
        prob = ODEProblem(sys, [], (0.0, 0.5); affect_transform = omit_finalizer, save_discretes)
        sol = solve(prob, Tsit5())
        @test SciMLBase.successful_retcode(sol)
        @test getp(sys, p)(parameter_values(sol)) == 2.0
    end
end

@testset "disabling discrete saves omits pre-affect snapshots" begin
    @variables x(t) = 0.0
    @discretes p(t) = 1.0
    tick = SymbolicDiscreteCallback(
        [0.25, 0.5, 0.75], ModelingToolkitBase.ImperativeAffect(
            (m, o, ctx, integ) -> (; p = m.p + 1); modified = (; p)
        ); reinitializealg = SciMLBase.NoInit(), initialize_save_discretes = false
    )
    @mtkcompile sys = System([D(x) ~ p], t, [x], [p]; discrete_events = [tick])
    for (problem_kw, solve_kw) in (
            ((; save_discretes = false), (;)),
            ((; save_discretes = true), (; save_discretes = false)),
        )
        prob = ODEProblem(sys, [], (0.0, 1.0); problem_kw...)
        sol = solve(prob, Tsit5(); dt = 0.25, adaptive = false, solve_kw...)
        @test sol[x][end] ≈ 2.5
        @test isempty(sol.ps[p])
        @test isempty(ModelingToolkitBase.discrete_save_storage(sol).slot_values)
    end
end

@testset "discrete-save dispatch is unambiguous for stochastic solutions" begin
    @test !any(
        m -> Base.isambiguous(m...),
        Iterators.product(
            methods(SciMLBase.save_discretes!, (SciMLBase.AbstractODESolution, Any, ModelingToolkitBase.NestedGetIndex, Any)),
            methods(SciMLBase.save_discretes!, (SciMLBase.AbstractRODESolution, Any, Any, Any)),
        )
    )
end

@testset "saved-index observations only replay their discrete dependencies ($use_observed)" for use_observed in (false, true)
    @variables x(t) = 1.0 [irreducible = true]
    @variables alias_p1(t)
    @discretes p1(t) = 1.0 p2(t) = 1.0
    first_clock = SymbolicDiscreteCallback(
        [0.02], [x ~ 2.0, p1 ~ 2.0]; discrete_parameters = [p1],
        reinitializealg = SciMLBase.NoInit()
    )
    deferred_clock = SymbolicDiscreteCallback(
        [0.03], [p2 ~ 3.0]; discrete_parameters = [p2],
        reinitializealg = SciMLBase.NoInit(), initialize_save_discretes = false
    )
    pairs = Tuple{Float64, Float64}[]
    function read_pairs(m, o, ctx, integ, observed_at)
        sol = SciMLBase.get_sol(integ)
        for i in findall(==(0.02), sol.t)
            point = observed_at(sol, i)
            push!(pairs, (point.x, point.p1))
        end
        return (;)
    end
    reader = SymbolicDiscreteCallback(
        [0.04], ModelingToolkitBase.ImperativeAffect(
            ReplayAffect(read_pairs); observed = (; x, p1 = use_observed ? alias_p1 : p1)
        ); reinitializealg = SciMLBase.NoInit()
    )
    @mtkcompile sys = System(
        [D(x) ~ 0.0], t, [x], [p1, p2]; observed = [alias_p1 ~ p1^2],
        discrete_events = [first_clock, deferred_clock, reader]
    )
    sol = solve(ODEProblem(sys, [], (0.0, 0.05)), Tsit5(); dt = 0.01, adaptive = false)
    @test SciMLBase.successful_retcode(sol)
    expected = use_observed ? [(1.0, 1.0), (2.0, 4.0)] : [(1.0, 1.0), (2.0, 2.0)]
    @test pairs == expected
    p2_partition = timeseries_parameter_index(sys, sys.p2).timeseries_idx
    @test sol.discretes[p2_partition].t == [0.03]
end

@testset "`reinitializealg` takes part in the hash of an event" begin
    @variables x(t)
    for cb in (
            SymbolicContinuousCallback([x ~ 0], [x ~ Pre(x) + 1]; reinitializealg = SciMLBase.NoInit()),
            SymbolicDiscreteCallback(1.0, [x ~ Pre(x) + 1]; reinitializealg = SciMLBase.NoInit()),
        )
        # affects and zero-crossing ids compare by identity, so only change `reinitializealg`
        other = @set cb.reinitializealg = SciMLBase.CheckInit()
        @test cb != other
        @test hash(cb) != hash(other)
        @test hash(cb) == hash(@set cb.reinitializealg = SciMLBase.NoInit())
    end
end

# A value provider standing in for the integrator, as a GPU kernel would pass one
# (field names differ from the integrator's, so only the interface methods can be used)
struct AffectStandIn{U, P, T}
    state::U
    params::P
    time::T
    hook_calls::Vector{Any}
end
AffectStandIn(u, p, t) = AffectStandIn(u, p, t, Any[])
SymbolicIndexingInterface.state_values(s::AffectStandIn) = s.state
SymbolicIndexingInterface.parameter_values(s::AffectStandIn) = s.params
SymbolicIndexingInterface.current_time(s::AffectStandIn) = s.time
SymbolicIndexingInterface.finalize_parameters_hook!(s::AffectStandIn, sym) = push!(s.hook_calls, sym)

@testset "`affect_transform` and `save_discretes`" begin
    @variables x(t) = 1.0
    @parameters k = 1.0
    @discretes g(t) = 1.0 h(t) = 0.0
    up = ModelingToolkitBase.ImperativeAffect(modified = (; g), observed = (; x)) do m, o, c, integ
        (; g = m.g + o.x)
    end
    down = ModelingToolkitBase.ImperativeAffect(modified = (; h)) do m, o, c, integ
        (; h = m.h + 1)
    end
    tick = ModelingToolkitBase.ImperativeAffect(modified = (; h), observed = (; x)) do m, o, c, integ
        (; h = m.h + 0.1 * o.x)
    end
    cont = SymbolicContinuousCallback([x ~ 0.6], up; affect_neg = down, discrete_parameters = [g, h])
    per = SymbolicDiscreteCallback(0.1, tick; discrete_parameters = [h])
    @mtkcompile sys = System(
        [D(x) ~ -k * x + 0.01 * g + 0.01 * h], t, [x], [k, g, h];
        continuous_events = [cont], discrete_events = [per]
    )
    ref = solve(ODEProblem(sys, [], (0.0, 1.0)), Tsit5(); abstol = 1.0e-10, reltol = 1.0e-10)

    # the transform sees every compiled affect, and returning it unchanged changes nothing
    seen = Tuple{Symbol, Any}[]
    record(aff, ev, sys; role) = (push!(seen, (role, typeof(ev))); aff)
    prob = ODEProblem(sys, [], (0.0, 1.0); affect_transform = record)
    sol = solve(prob, Tsit5(); abstol = 1.0e-10, reltol = 1.0e-10)
    @test sol.u == ref.u
    @test sol.ps[g] == ref.ps[g]
    @test sol.ps[h] == ref.ps[h]
    # only the slots the events define: neither has `initialize` or `finalize`
    @test sort(seen; by = string) == sort(
        [
            (:affect, SymbolicContinuousCallback), (:affect_neg, SymbolicContinuousCallback),
            (:affect, SymbolicDiscreteCallback),
        ]; by = string
    )

    # affects without their parameter hooks, and no discrete saving
    strip_hooks(aff, ev, sys; role) = aff isa ModelingToolkitBase.FunctionalAffect ?
        ModelingToolkitBase.without_parameter_hooks(aff) : aff
    prob = ODEProblem(
        sys, [], (0.0, 1.0); affect_transform = strip_hooks, save_discretes = false
    )
    sol = solve(prob, Tsit5(); abstol = 1.0e-10, reltol = 1.0e-10)
    @test sol.u ≈ ref.u
    @test isempty(sol.ps[g])
    @test isempty(sol.ps[h])

    # the problem stores `save_discretes` as a solve option and builds the callbacks as usual,
    # so a value passed to `solve` takes precedence over it
    prob = ODEProblem(sys, [], (0.0, 1.0); save_discretes = false)
    @test prob.kwargs[:save_discretes] === false
    sol = solve(prob, Tsit5(); abstol = 1.0e-10, reltol = 1.0e-10)
    @test isempty(sol.ps[g])
    @test isempty(sol.ps[h])
    sol = solve(prob, Tsit5(); abstol = 1.0e-10, reltol = 1.0e-10, save_discretes = true)
    @test sol.ps[g] == ref.ps[g]
    @test sol.ps[h] == ref.ps[h]
    sol = solve(
        ODEProblem(sys, [], (0.0, 1.0)), Tsit5();
        abstol = 1.0e-10, reltol = 1.0e-10, save_discretes = false
    )
    @test isempty(sol.ps[g])
    @test isempty(sol.ps[h])

    # `save_discretes` is forwarded to the solve, so it also applies to callbacks that are
    # not built from symbolic events, at initialization and after an affect
    @mtkcompile csys = System(
        [D(x) ~ -k * x + 0.01 * h], t, [x], [k, h];
        continuous_events = [SymbolicContinuousCallback([x ~ 0.6], down; discrete_parameters = [h])]
    )
    hparts = ODEProblem(csys, [], (0.0, 1.0)).kwargs[:callback].saved_clock_partitions
    plain = SciMLBase.DiscreteCallback(
        (u, t, integ) -> t == 0.25, integ -> nothing;
        saved_clock_partitions = hparts
    )
    nh = length(solve(ODEProblem(csys, [], (0.0, 1.0)), Tsit5()).ps[h])
    cprob = ODEProblem(csys, [], (0.0, 1.0); callback = plain)
    @test !haskey(cprob.kwargs, :save_discretes)
    @test length(solve(cprob, Tsit5(); tstops = [0.25]).ps[h]) == nh + 1
    cprob = ODEProblem(csys, [], (0.0, 1.0); callback = plain, save_discretes = false)
    @test cprob.kwargs[:save_discretes] === false
    csol = solve(cprob, Tsit5(); tstops = [0.25])
    @test SciMLBase.successful_retcode(csol)
    @test isempty(csol.ps[h])
    for kw in ((; expression = Val{true}), (; _skip_events = true))
        @test ModelingToolkitBase.process_kwargs(csys; save_discretes = false, kw...)[:save_discretes] === false
    end

    # a stripped affect is `isbits` and runs on a plain value provider
    captured = Any[]
    function capture_periodic(aff, ev, sys; role)
        ev isa SymbolicDiscreteCallback && role === :affect && push!(captured, aff)
        return aff
    end
    ODEProblem(sys, [], (0.0, 1.0); affect_transform = capture_periodic)
    hooked = only(captured)
    @test hooked isa ModelingToolkitBase.FunctionalAffect
    @test !isbits(hooked)
    stripped = ModelingToolkitBase.without_parameter_hooks(hooked)
    @test isbits(stripped)
    parts = ModelingToolkitBase.functional_affect_parts(hooked)
    @test parts.modified_names == (:h,)
    @test parts.observed_names == (:x,)
    standin = AffectStandIn([2.0], deepcopy(prob.p), 0.5)
    hooked(standin)
    @test getp(sys, h)(standin) ≈ 0.2
    @test length(standin.hook_calls) == 1
    empty!(standin.hook_calls)
    stripped(standin)
    @test getp(sys, h)(standin) ≈ 0.4
    parts.setters.h(standin, 0.5)
    @test getp(sys, h)(standin) == 0.5
    @test isempty(standin.hook_calls)

    # the vector continuous callback path
    @variables y(t) = 1.0
    upy = ModelingToolkitBase.ImperativeAffect(modified = (; g), observed = (; y)) do m, o, c, integ
        (; g = m.g + o.y)
    end
    e1 = SymbolicContinuousCallback([y ~ 0.7], upy; discrete_parameters = [g])
    e2 = SymbolicContinuousCallback([y ~ 0.4], down; discrete_parameters = [h])
    @mtkcompile vsys = System([D(y) ~ -y], t, [y], [g, h]; continuous_events = [e1, e2])
    naffects = Ref(0)
    count_affects(aff, ev, sys; role) = (role === :affect && (naffects[] += 1); aff)
    vref = solve(ODEProblem(vsys, [], (0.0, 2.0)), Tsit5())
    vprob = ODEProblem(vsys, [], (0.0, 2.0); affect_transform = count_affects)
    @test vprob.kwargs[:callback] isa SciMLBase.VectorContinuousCallback
    @test naffects[] == 2
    @test solve(vprob, Tsit5()).u == vref.u
end

@testset "`affect_transform` runs per slot when `affect_neg` is `affect`" begin
    # x = cos(t) on (0, 8): x ~ 0.5 is crossed falling at π/3 and 7π/3 and rising at 5π/3;
    # x ~ -0.5 falling at 2π/3 and rising at 4π/3
    @variables x(t) = 1.0 v(t) = 0.0
    @discretes c(t) = 0.0
    eqs = [D(x) ~ v, D(v) ~ -x]
    # the default `affect_neg = affect` keeps one object in both slots for an
    # `ImperativeAffect` (an equational affect is built twice), and with no affect both are
    # `nothing`
    bump = ModelingToolkitBase.ImperativeAffect(modified = (; c)) do m, o, ctx, integ
        (; c = m.c + 1)
    end
    # events share a `VectorContinuousCallback` only with the same `reinitializealg`, and an
    # `ImperativeAffect` defaults to `CheckInit`
    counted = SymbolicContinuousCallback(
        [x ~ 0.5], bump; discrete_parameters = [c], reinitializealg = SciMLBase.NoInit()
    )
    empty = SymbolicContinuousCallback([x ~ -0.5], nothing)
    @test counted.affect_neg === counted.affect
    @test empty.affect_neg === empty.affect

    calls = Dict{Symbol, Int}()
    function tag(aff, ev, sys; role)
        role in (:affect, :affect_neg) || return aff
        return integ -> (calls[role] = get(calls, role, 0) + 1; aff(integ))
    end
    # the event without an affect is not transformed: its slots keep `EMPTY_AFFECT`
    for (events, nrise, nfall) in (([counted], 1, 2), ([empty], 0, 0), ([counted, empty], 1, 2))
        @mtkcompile sys = System(eqs, t, [x, v], [c]; continuous_events = events)
        ref = solve(ODEProblem(sys, [], (0.0, 8.0)), Tsit5(); abstol = 1.0e-10, reltol = 1.0e-10)
        prob = ODEProblem(sys, [], (0.0, 8.0); affect_transform = tag)
        CB = length(events) == 1 ? SciMLBase.ContinuousCallback : SciMLBase.VectorContinuousCallback
        @test prob.kwargs[:callback] isa CB
        empty!(calls)
        sol = solve(prob, Tsit5(); abstol = 1.0e-10, reltol = 1.0e-10)
        @test calls == filter(!iszero ∘ last, Dict(:affect => nrise, :affect_neg => nfall))
        @test sol.u == ref.u
        @test sol.ps[c][end] == ref.ps[c][end] == (counted in events ? 3 : 0)
    end
    cb = ODEProblem(
        mtkcompile(System(eqs, t, [x, v], [c]; continuous_events = [empty], name = :esys)),
        [], (0.0, 8.0); affect_transform = tag
    ).kwargs[:callback]
    @test cb.affect! === cb.affect_neg! === ModelingToolkitBase.EMPTY_AFFECT

    # a real and an empty event at the same root share a `VectorContinuousCallback`, which
    # skips the empty one; a transparent transform of every slot it is given changes nothing
    # (neither event has `initialize`/`finalize`, whose vector placeholder is `nothing`)
    twin = SymbolicContinuousCallback([x ~ 0.5], nothing; reinitializealg = SciMLBase.NoInit())
    @mtkcompile tsys = System(eqs, t, [x, v], [c]; continuous_events = [counted, twin])
    passthrough(aff, ev, sys; role) = (args...) -> aff(args...)
    edges_only(aff, ev, sys; role) = role in (:affect, :affect_neg) ? passthrough(aff, ev, sys; role) : aff
    tref = solve(ODEProblem(tsys, [], (0.0, 8.0)), Tsit5(); abstol = 1.0e-10, reltol = 1.0e-10)
    @test length(tref.ps[c]) == 4
    for transform in (edges_only, passthrough)
        tprob = ODEProblem(tsys, [], (0.0, 8.0); affect_transform = transform)
        @test tprob.kwargs[:callback] isa SciMLBase.VectorContinuousCallback
        tsol = solve(tprob, Tsit5(); abstol = 1.0e-10, reltol = 1.0e-10)
        @test tsol.u == tref.u
        @test tsol.ps[c] == tref.ps[c]
    end
end

@testset "`affect_transform`: grouped setters, `JumpProblem`, initialize and finalize" begin
    @variables x(t) = 1.0 v(t) = 0.0 n(t) = 10.0
    @parameters k = 0.1
    @discretes g(t) = 0.0 h(t) = 0.0 c(t) = 0.0

    both = ModelingToolkitBase.ImperativeAffect(modified = (; ghx = [g, h, x], v)) do m, o, ctx, integ
        (; ghx = [m.ghx[1] + 2, m.ghx[2] + 1, m.ghx[3] + 2], v = m.v + 3)
    end
    @mtkcompile gsys = System(
        [D(x) ~ -x + v + 0.01 * (g + h), D(v) ~ -v], t, [x, v], [g, h];
        discrete_events = [SymbolicDiscreteCallback(0.1, both; discrete_parameters = [g, h])]
    )
    captured = Any[]
    function capture_discrete(aff, ev, sys; role)
        ev isa SymbolicDiscreteCallback && role === :affect && push!(captured, aff)
        return aff
    end
    gprob = ODEProblem(gsys, [], (0.0, 1.0); affect_transform = capture_discrete)
    hooked = only(captured)
    stripped = ModelingToolkitBase.without_parameter_hooks(hooked)
    @test isbits(stripped)
    parts = ModelingToolkitBase.functional_affect_parts(hooked)
    standin = AffectStandIn(copy(gprob.u0), deepcopy(gprob.p), 0.5)
    hooked(standin)
    @test getp(gsys, [g, h])(standin) == [2.0, 1.0]
    @test getu(gsys, [x, v])(standin) == [3.0, 3.0]
    @test length(standin.hook_calls) == 2
    empty!(standin.hook_calls)
    stripped(standin)
    @test getp(gsys, [g, h])(standin) == [4.0, 2.0]
    @test getu(gsys, [x, v])(standin) == [5.0, 6.0]
    parts.setters.ghx(standin, (1.0, 2.0, 3.0))
    parts.setters.v(standin, 4.0)
    @test getp(gsys, [g, h])(standin) == [1.0, 2.0]
    @test getu(gsys, [x, v])(standin) == [3.0, 4.0]
    @test isempty(standin.hook_calls)

    # `JumpProblem` compiles its events itself, with and without equations
    tick = SymbolicDiscreteCallback(0.25, [c ~ Pre(c) + 1]; discrete_parameters = [c])
    jump = SymbolicMassActionJump(k, [n => 1], [n => -1])
    for (eqs, unks, alg) in (([D(x) ~ -x], [x, n], Tsit5()), (Equation[], [n], SSAStepper()))
        @mtkcompile jsys = System(eqs, t, unks, [k, c]; jumps = [jump], discrete_events = [tick])
        roles = Symbol[]
        times = Float64[]
        # The wrapper logs when it runs, so the test fails if the transform's return value
        # is not the affect that ends up in the callback.
        function record(aff, ev, sys; role)
            push!(roles, role)
            return (integ, args...) -> (push!(times, integ.t); aff(integ, args...))
        end
        tspan = (0.0, 0.9)
        jprob = JumpProblem(jsys, [], tspan; affect_transform = record, save_discretes = false)
        @test roles == [:affect]
        @test jprob.prob.kwargs[:save_discretes] === false
        jref = JumpProblem(jsys, [], tspan)
        if alg isa SSAStepper
            jsol = solve(jprob, alg; rng = StableRNG(123))
            @test SciMLBase.successful_retcode(jsol)
            @test times == [0.25, 0.5, 0.75]
            @test jsol.ps[c] == solve(jref, alg; rng = StableRNG(123)).ps[c] == [0.0, 1.0, 2.0, 3.0]
            for save_discretes in (false, true)
                @test_throws MethodError solve(jprob, alg; rng = StableRNG(123), save_discretes)
            end
        else
            nref = length(solve(jref, alg).ps[c])
            @test nref > 1
            @test isempty(solve(jprob, alg).ps[c])
            @test times == [0.25, 0.5, 0.75]
            @test length(solve(jprob, alg; save_discretes = true).ps[c]) == nref
        end
    end

    noop = ModelingToolkitBase.ImperativeAffect(modified = (; c)) do m, o, ctx, integ
        (; c = m.c)
    end
    edges = (; initialize = noop, finalize = noop, discrete_parameters = [c])
    nonedges = (; edges..., reinitializealg = SciMLBase.NoInit())
    cases = (
        [SymbolicContinuousCallback([x ~ 0.5], noop; edges...)],
        [
            SymbolicContinuousCallback([x ~ 0.5], noop; nonedges...),
            SymbolicContinuousCallback([x ~ -0.5], noop; nonedges...),
        ],
        [SymbolicDiscreteCallback(0.5, noop; edges...)],
        [SymbolicDiscreteCallback([0.3, 0.6], noop; edges...)],
        [SymbolicDiscreteCallback(x < 0.5, noop; edges...)],
    )
    for events in cases
        continuous = events[1] isa SymbolicContinuousCallback
        @mtkcompile esys = System(
            [D(x) ~ v, D(v) ~ -x], t, [x, v], [c];
            (continuous ? (; continuous_events = events) : (; discrete_events = events))...
        )
        built = Dict{Symbol, Int}()
        lifecycle_slots = Set{Tuple{Symbol, Any}}()
        ran = Dict{Tuple{Symbol, Any}, Int}()
        function wrap(aff, ev, sys; role)
            built[role] = get(built, role, 0) + 1
            role in (:initialize, :finalize) || return aff
            slot = (role, ev)
            push!(lifecycle_slots, slot)
            return (args...) -> (ran[slot] = get(ran, slot, 0) + 1; aff(args...))
        end
        eprob = ODEProblem(esys, [], (0.0, 2.0); affect_transform = wrap)
        nev = length(events)
        @test built[:initialize] == built[:finalize] == built[:affect] == nev
        @test get(built, :affect_neg, 0) == (continuous ? nev : 0)
        @test length(lifecycle_slots) == 2 * nev
        @test SciMLBase.successful_retcode(solve(eprob, Tsit5()))
        @test ran == Dict(slot => 1 for slot in lifecycle_slots)
    end
end

@testset "Problem saveat with implicit event affect" begin
    @variables x(t) = 0.0 y(t) [guess = 1.0]
    @discretes q(t) = 0.0
    event = SymbolicContinuousCallback(
        [t ~ 0.5], [q ~ Pre(y), x ~ Pre(x)]; discrete_parameters = [q], iv = t
    )
    @named model = System([D(x) ~ q + 1, y^2 ~ x + 1], t; continuous_events = [event])
    sys = mtkcompile(model)
    prob = ODEProblem(sys, [], (0.0, 1.0); saveat = 0.1)
    sol = solve(prob, Rodas5P(); reltol = 1.0e-9, abstol = 1.0e-11)
    expected_q = sqrt(1.5)
    expected_x = 0.5 + 0.5 * (1 + expected_q)
    @test SciMLBase.successful_retcode(sol)
    grid = collect(0.0:0.1:1.0)
    @test all(any(isapprox(time; atol = 1.0e-12), sol.t) for time in grid)
    @test all(any(isapprox(time; atol = 1.0e-12), grid) for time in sol.t)
    @test sol(0.5; idxs = sys.x) ≈ 0.5 atol = 1.0e-8
    @test sol(0.5; idxs = sys.q, continuity = :right) ≈ expected_q atol = 1.0e-8
    @test sol(1.0; idxs = sys.q) ≈ expected_q atol = 1.0e-8
    @test sol(1.0; idxs = sys.x) ≈ expected_x atol = 1.0e-8
    @test sol(1.0; idxs = sys.y) ≈ sqrt(expected_x + 1) atol = 1.0e-8

    solve_sol = solve(
        ODEProblem(sys, [], (0.0, 1.0)), Rodas5P();
        saveat = 0.1, reltol = 1.0e-9, abstol = 1.0e-11
    )
    @test SciMLBase.successful_retcode(solve_sol)
    @test solve_sol(1.0; idxs = sys.q) ≈ expected_q atol = 1.0e-8
    @test solve_sol(1.0; idxs = sys.x) ≈ expected_x atol = 1.0e-8
    @test solve_sol(1.0; idxs = sys.y) ≈ sqrt(expected_x + 1) atol = 1.0e-8
end
