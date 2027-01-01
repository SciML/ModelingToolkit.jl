# Pyomo's ipopt otherwise starts one OpenMP thread per visible CPU, which can take hours on
# a CI runner that sees more CPUs than it may use. Python copies ENV when it starts.
get!(ENV, "OMP_NUM_THREADS", "1")

using ModelingToolkitBase
using ModelingToolkitBase: t_nounits as t, D_nounits as D
import InfiniteOpt
using DiffEqBase
import OrdinaryDiffEqExplicitTableaus as ExplicitTableaus
import OrdinaryDiffEqImplicitTableaus as ImplicitTableaus
using SimpleDiffEq
using OrdinaryDiffEqSDIRK, OrdinaryDiffEqVerner, OrdinaryDiffEqTsit5, OrdinaryDiffEqFIRK
using Ipopt
using DataInterpolations
using DataInterpolations: ConstantInterpolation
using CasADi
using Pyomo
using Test

import DiffEqBase: solve
const M = ModelingToolkitBase

const ENABLE_CASADI = VERSION >= v"1.11"

@testset "ODE Solution, no cost" begin
    # Test solving without anything attached.
    @parameters α = 1.5 β = 1.0 γ = 3.0 δ = 1.0
    @variables x(..) y(..)

    eqs = [
        D(x(t)) ~ α * x(t) - β * x(t) * y(t),
        D(y(t)) ~ -γ * y(t) + δ * x(t) * y(t),
    ]

    @mtkcompile sys = System(eqs, t)
    tspan = (0.0, 1.0)
    u0map = [x(t) => 4.0, y(t) => 2.0]
    parammap = [α => 1.5, β => 1.0, γ => 3.0, δ => 1.0]

    # Test explicit method.
    jprob = JuMPDynamicOptProblem(sys, [u0map; parammap], tspan, dt = 0.01)
    jsol = solve(jprob, JuMPCollocation(Ipopt.Optimizer, ExplicitTableaus.RK4()))
    oprob = ODEProblem(sys, [u0map; parammap], tspan)
    osol = solve(oprob, SimpleRK4(), dt = 0.01)

    @test jsol.sol.u ≈ osol.u
    if ENABLE_CASADI
        cprob = CasADiDynamicOptProblem(sys, [u0map; parammap], tspan, dt = 0.01)
        csol = solve(cprob, CasADiCollocation("ipopt", ExplicitTableaus.RK4()))
        @test csol.sol.u ≈ osol.u
    end

    # Implicit method.
    osol2 = solve(oprob, ImplicitEuler(), dt = 0.01, adaptive = false)
    jsol2 = solve(jprob, JuMPCollocation(Ipopt.Optimizer, ImplicitTableaus.ImplicitEuler()))
    @test ≈(jsol2.sol.u, osol2.u, rtol = 0.001)
    iprob = InfiniteOptDynamicOptProblem(sys, [u0map; parammap], tspan, dt = 0.01)
    isol = solve(iprob, InfiniteOptCollocation(Ipopt.Optimizer))
    @test ≈(isol.sol.u, osol2.u, rtol = 0.001)
    if ENABLE_CASADI
        csol2 = solve(cprob, CasADiCollocation("ipopt", ImplicitTableaus.ImplicitEuler()))
        @test ≈(csol2.sol.u, osol2.u, rtol = 0.001)
    end
    if @isdefined(Pyomo)
        pprob = PyomoDynamicOptProblem(sys, [u0map; parammap], tspan, dt = 0.01)
        psol = solve(pprob, PyomoCollocation("ipopt", BackwardEuler()))
        @test all([≈(psol.sol(t), osol2(t), rtol = 1.0e-2) for t in 0.0:0.01:1.0])
    end

    # With a constraint
    u0map = Pair[]
    guess = [x(t) => 4.0, y(t) => 2.0]
    constr = [x(0.6) ~ 3.5, x(0.3) ~ 7.0]
    @mtkcompile lksys = System(eqs, t; constraints = constr)

    jprob = JuMPDynamicOptProblem(
        lksys, [u0map; parammap], tspan; guesses = guess, dt = 0.01
    )
    jsol = solve(jprob, JuMPCollocation(Ipopt.Optimizer, ExplicitTableaus.Tsitouras5()))
    @test jsol.sol(0.6; idxs = x(t)) ≈ 3.5
    @test jsol.sol(0.3; idxs = x(t)) ≈ 7.0

    if ENABLE_CASADI
        cprob = CasADiDynamicOptProblem(
            lksys, [u0map; parammap], tspan; guesses = guess, dt = 0.01
        )
        csol = solve(cprob, CasADiCollocation("ipopt", ExplicitTableaus.Tsitouras5()))
        @test csol.sol(0.6; idxs = x(t)) ≈ 3.5
        @test csol.sol(0.3; idxs = x(t)) ≈ 7.0
    end

    if @isdefined(Pyomo)
        pprob = PyomoDynamicOptProblem(
            lksys, [u0map; parammap], tspan; guesses = guess, dt = 0.01
        )
        psol = solve(pprob, PyomoCollocation("ipopt", LagrangeLegendre(3)))
        @test psol.sol(0.6; idxs = x(t)) ≈ 3.5
        @test psol.sol(0.3; idxs = x(t)) ≈ 7.0
    end

    iprob = InfiniteOptDynamicOptProblem(
        lksys, [u0map; parammap], tspan; guesses = guess, dt = 0.01
    )
    isol = solve(
        iprob,
        InfiniteOptCollocation(Ipopt.Optimizer, InfiniteOpt.OrthogonalCollocation(3))
    ) # 48.564 ms, 9.58 MiB
    sol = isol.sol
    @test sol(0.6; idxs = x(t)) ≈ 3.5
    @test sol(0.3; idxs = x(t)) ≈ 7.0

    # Test whole-interval constraints
    constr = [x(t) ≳ 1, y(t) ≳ 1]
    @mtkcompile lksys = System(eqs, t; constraints = constr)
    iprob = InfiniteOptDynamicOptProblem(
        lksys, [u0map; parammap], tspan; guesses = guess, dt = 0.01
    )
    isol = solve(
        iprob,
        InfiniteOptCollocation(Ipopt.Optimizer, InfiniteOpt.OrthogonalCollocation(3))
    )
    @test all(u -> u > [1, 1], isol.sol.u)

    jprob = JuMPDynamicOptProblem(
        lksys, [u0map; parammap], tspan; guesses = guess, dt = 0.01
    )
    jsol = solve(jprob, JuMPCollocation(Ipopt.Optimizer, ImplicitTableaus.RadauIA3()))
    @test all(u -> u > [1, 1], jsol.sol.u)

    if @isdefined(Pyomo)
        pprob = PyomoDynamicOptProblem(
            lksys, [u0map; parammap], tspan; guesses = guess, dt = 0.01
        )
        psol = solve(pprob, PyomoCollocation("ipopt", MidpointEuler()))
        @test all(u -> u > [1, 1], psol.sol.u)
    end

    if ENABLE_CASADI
        cprob = CasADiDynamicOptProblem(
            lksys, [u0map; parammap], tspan; guesses = guess, dt = 0.01
        )
        csol = solve(cprob, CasADiCollocation("ipopt", ImplicitTableaus.RadauIA3()))
        @test all(u -> u > [1, 1], csol.sol.u)
    end
end

function is_bangbang(input_sol, lbounds, ubounds, rtol = 1.0e-4)
    for v in 1:(length(input_sol.u[1]) - 1)
        all(i -> ≈(i[v], bounds[v]; rtol) || ≈(i[v], bounds[u]; rtol), input_sol.u) ||
            return false
    end
    return true
end

function ctrl_to_spline(inputsol, splineType)
    us = reduce(vcat, inputsol.u)
    ts = reduce(vcat, inputsol.t)
    return splineType(us, ts)
end

@testset "Linear systems" begin
    # Double integrator
    @variables x(..) v(..)
    @variables u(..) [bounds = (-1.0, 1.0), input = true]
    constr = [v(1.0) ~ 0.0]
    cost = [-x(1.0)] # Maximize the final distance.
    @named block = System(
        [D(x(t)) ~ v(t), D(v(t)) ~ u(t)], t; costs = cost, constraints = constr
    )
    block = mtkcompile(block; inputs = [u(t)])

    u0map = [x(t) => 0.0, v(t) => 0.0]
    tspan = (0.0, 1.0)
    parammap = [u(t) => 0.0]
    jprob = JuMPDynamicOptProblem(block, [u0map; parammap], tspan; dt = 0.01)
    jsol = solve(
        jprob, JuMPCollocation(Ipopt.Optimizer, ExplicitTableaus.Verner8()), verbose = true
    )
    # Linear systems have bang-bang controls
    @test is_bangbang(jsol.input_sol, [-1.0], [1.0])
    # Test reached final position.
    @test ≈(jsol.sol[x(t)][end], 0.25, rtol = 1.0e-5)

    if ENABLE_CASADI
        cprob = CasADiDynamicOptProblem(block, [u0map; parammap], tspan; dt = 0.01)
        csol = solve(cprob, CasADiCollocation("ipopt", ExplicitTableaus.Verner8()))
        @test is_bangbang(csol.input_sol, [-1.0], [1.0])
        # Test reached final position.
        @test ≈(csol.sol[x(t)][end], 0.25, rtol = 1.0e-5)
    end

    # Test dynamics
    @parameters (u_interp::ConstantInterpolation)(..)
    @mtkcompile block_ode = System([D(x(t)) ~ v(t), D(v(t)) ~ u_interp(t)], t)
    spline = ctrl_to_spline(jsol.input_sol, ConstantInterpolation)
    oprob = ODEProblem(block_ode, [u0map; [u_interp => spline]], tspan)
    osol = solve(oprob, Vern8(), dt = 0.01, adaptive = false)
    @test ≈(jsol.sol.u, osol.u, rtol = 0.05)
    if ENABLE_CASADI
        @test ≈(csol.sol.u, osol.u, rtol = 0.05)
    end

    iprob = InfiniteOptDynamicOptProblem(block, [u0map; parammap], tspan; dt = 0.01)
    isol = solve(iprob, InfiniteOptCollocation(Ipopt.Optimizer))
    @test is_bangbang(isol.input_sol, [-1.0], [1.0])
    @test ≈(isol.sol[x(t)][end], 0.25, rtol = 1.0e-5)

    if @isdefined(Pyomo)
        pprob = PyomoDynamicOptProblem(block, [u0map; parammap], tspan; dt = 0.01)
        psol = solve(pprob, PyomoCollocation("ipopt", BackwardEuler()))
        @test is_bangbang(psol.input_sol, [-1.0], [1.0])
        @test ≈(psol.sol[x(t)][end], 0.25, rtol = 1.0e-3)
        @test all([≈(psol.sol(t), osol(t), rtol = 0.05) for t in 0.0:0.01:1.0])
    end

    spline = ctrl_to_spline(isol.input_sol, ConstantInterpolation)
    oprob = ODEProblem(block_ode, [u0map; u_interp => spline], tspan)
    @test ≈(isol.sol.u, osol.u, rtol = 0.05)

    # Test user-provided bounds kwarg overriding metadata bounds
    # With u ∈ (-0.5, 0.5) instead of (-1, 1), optimal x(1) = 0.125
    jprob_b = JuMPDynamicOptProblem(
        block, [u0map; parammap], tspan;
        dt = 0.01, bounds = Dict(u(t) => (-0.5, 0.5))
    )
    jsol_b = solve(jprob_b, JuMPCollocation(Ipopt.Optimizer, ExplicitTableaus.Verner8()))
    @test ≈(jsol_b.sol[x(t)][end], 0.125, rtol = 1.0e-4)

    # Verify bounds are set as variable bounds, not nonlinear constraints
    m = jprob_b.wrapped_model
    @test InfiniteOpt.has_lower_bound(m.V[1])
    @test InfiniteOpt.has_upper_bound(m.V[1])
    @test InfiniteOpt.lower_bound(m.V[1]) == -0.5
    @test InfiniteOpt.upper_bound(m.V[1]) == 0.5

    iprob = InfiniteOptDynamicOptProblem(
        block, [u0map; parammap], tspan;
        dt = 0.01, bounds = Dict(u(t) => (-0.5, 0.5))
    )
    isol = solve(iprob, InfiniteOptCollocation(Ipopt.Optimizer))
    @test ≈(isol.sol[x(t)][end], 0.125, rtol = 1.0e-4)

    m = iprob.wrapped_model
    @test InfiniteOpt.has_lower_bound(m.V[1])
    @test InfiniteOpt.has_upper_bound(m.V[1])
    @test InfiniteOpt.lower_bound(m.V[1]) == -0.5
    @test InfiniteOpt.upper_bound(m.V[1]) == 0.5

    if ENABLE_CASADI
        cprob = CasADiDynamicOptProblem(
            block, [u0map; parammap], tspan;
            dt = 0.01, bounds = Dict(u(t) => (-0.5, 0.5))
        )
        csol = solve(cprob, CasADiCollocation("ipopt", ExplicitTableaus.Tsitouras5()))
        @test ≈(csol.sol[x(t)][end], 0.125, rtol = 1.0e-4)
    end

    if @isdefined(Pyomo)
        pprob = PyomoDynamicOptProblem(
            block, [u0map; parammap], tspan;
            dt = 0.01, bounds = Dict(u(t) => (-0.5, 0.5))
        )
        psol = solve(pprob, PyomoCollocation("ipopt", BackwardEuler()))
        @test ≈(psol.sol[x(t)][end], 0.125, rtol = 1.0e-4)
    end

    ###################
    ### Bee example ###
    ###################
    # From Lawrence Evans' notes
    @variables w(..) q(..) α(t) [input = true, bounds = (0, 1)]
    @parameters b c μ s ν

    tspan = (0, 4)
    eqs = [
        D(w(t)) ~ -μ * w(t) + b * s * α * w(t),
        D(q(t)) ~ -ν * q(t) + c * (1 - α) * s * w(t),
    ]
    costs = [-q(tspan[2])]

    @named beesys = System(eqs, t; costs)
    beesys = mtkcompile(beesys; inputs = [α])
    u0map = [w(t) => 40, q(t) => 2]
    pmap = [b => 1, c => 1, μ => 1, s => 1, ν => 1, α => 1]

    jprob = JuMPDynamicOptProblem(beesys, [u0map; pmap], tspan, dt = 0.01)
    jsol = solve(jprob, JuMPCollocation(Ipopt.Optimizer, ExplicitTableaus.Tsitouras5()))
    @test is_bangbang(jsol.input_sol, [0.0], [1.0])
    iprob = InfiniteOptDynamicOptProblem(beesys, [u0map; pmap], tspan, dt = 0.01)
    isol = solve(iprob, InfiniteOptCollocation(Ipopt.Optimizer))
    @test is_bangbang(isol.input_sol, [0.0], [1.0])
    if ENABLE_CASADI
        cprob = CasADiDynamicOptProblem(beesys, [u0map; pmap], tspan; dt = 0.01)
        csol = solve(cprob, CasADiCollocation("ipopt", ExplicitTableaus.Tsitouras5()))
        @test is_bangbang(csol.input_sol, [0.0], [1.0])
    end
    if @isdefined(Pyomo)
        pprob = PyomoDynamicOptProblem(beesys, [u0map; pmap], tspan, dt = 0.01)
        psol = solve(pprob, PyomoCollocation("ipopt", BackwardEuler()))
        @test is_bangbang(psol.input_sol, [0.0], [1.0])
    end

    @parameters (α_interp::LinearInterpolation)(..)
    eqs = [
        D(w(t)) ~ -μ * w(t) + b * s * α_interp(t) * w(t),
        D(q(t)) ~ -ν * q(t) + c * (1 - α_interp(t)) * s * w(t),
    ]
    @mtkcompile beesys_ode = System(eqs, t)
    u0map = [w(t) => 40, q(t) => 2]
    pmap = [b => 1, c => 1, μ => 1, s => 1, ν => 1]
    oprob = ODEProblem(
        beesys_ode,
        merge(
            Dict(u0map), Dict(pmap),
            Dict(α_interp => ctrl_to_spline(jsol.input_sol, LinearInterpolation))
        ),
        tspan
    )
    osol = solve(oprob, Tsit5(); saveat = 0.01)
    @test ≈(osol.u, jsol.sol.u, rtol = 0.01)
    if ENABLE_CASADI
        @test ≈(osol.u, csol.sol.u, rtol = 0.01)
    end
    osol2 = solve(oprob, ImplicitEuler(); saveat = 0.01)
    @test ≈(osol2.u, isol.sol.u, rtol = 0.01)

    if @isdefined(Pyomo)
        @test all([≈(psol.sol(t), osol2(t), rtol = 0.01) for t in 0.0:0.01:4.0])
    end
end

@testset "Rocket launch" begin

    ps = @parameters h_c m₀ h₀ g₀ D_c c Tₘ m_c
    vars = @variables h(t) v(t) m(t) = m₀ [bounds = (m_c, 1)] T(t) [input = true, bounds = (0, Tₘ)]
    drag(h, v) = D_c * v^2 * exp(-h_c * (h - h₀) / h₀)
    gravity(h) = g₀ * (h₀ / h)

    eqs = [
        D(h) ~ v,
        D(v) ~ (T - drag(h, v)) / m - gravity(h),
        D(m) ~ -T / c,
    ]

    (ts, te) = (0.0, 0.2)
    costs = [-EvalAt(te)(h)]
    cons = [EvalAt(te)(T) ~ 0, EvalAt(te)(m) ~ m_c]
    @named rocket = System(eqs, t, vars, ps; costs, constraints = cons)
    rocket = mtkcompile(rocket; inputs = [T])

    u0map = [h => h₀, v => 0]
    pmap = [
        g₀ => 1, m₀ => 1.0, h_c => 500, c => 0.5 * √(g₀ * h₀), D_c => 0.5 * 620 * m₀ / g₀,
        Tₘ => 3.5 * g₀ * m₀, T => 0.0, h₀ => 1, m_c => 0.6,
    ]
    jprob = JuMPDynamicOptProblem(rocket, [u0map; pmap], (ts, te); dt = 0.001, cse = false)
    jsol = solve(jprob, JuMPCollocation(Ipopt.Optimizer, ImplicitTableaus.RadauIIA5()))
    @test jsol.sol[h][end] > 1.012

    if ENABLE_CASADI
        cprob = CasADiDynamicOptProblem(
            rocket, [u0map; pmap], (ts, te); dt = 0.001, cse = false
        )
        csol = solve(cprob, CasADiCollocation("ipopt"))
        @test csol.sol[h][end] > 1.012
    end

    iprob = InfiniteOptDynamicOptProblem(rocket, [u0map; pmap], (ts, te); dt = 0.001)
    isol = solve(iprob, InfiniteOptCollocation(Ipopt.Optimizer))
    @test isol.sol[h][end] > 1.012

    if @isdefined(Pyomo)
        pprob = PyomoDynamicOptProblem(rocket, [u0map; pmap], (ts, te); dt = 0.001, cse = false)
        psol = solve(pprob, PyomoCollocation("ipopt", LagrangeRadau(4)))
        @test psol.sol[h][end] > 1.012
    end

    # Test solution
    @parameters (T_interp::CubicSpline)(..)
    eqs = [
        D(h) ~ v,
        D(v) ~ (T_interp(t) - drag(h, v)) / m - gravity(h),
        D(m) ~ -T_interp(t) / c,
    ]
    @mtkcompile rocket_ode = System(eqs, t)
    interpmap = Dict(T_interp => ctrl_to_spline(jsol.input_sol, CubicSpline))
    u0map = [h => h₀, v => 0]
    pmap = [
        g₀ => 1, m₀ => 1.0, h_c => 500, c => 0.5 * √(g₀ * h₀), D_c => 0.5 * 620 * m₀ / g₀,
        h₀ => 1, m_c => 0.6,
    ]
    oprob = ODEProblem(rocket_ode, merge(Dict(u0map), Dict(pmap), interpmap), (ts, te))
    osol = solve(oprob, RadauIIA5(); adaptive = false, dt = 0.001)
    @test ≈(jsol.sol.u, osol.u, rtol = 0.02)
    if ENABLE_CASADI
        @test ≈(csol.sol.u, osol.u, rtol = 0.02)
    end

    interpmap1 = Dict(T_interp => ctrl_to_spline(isol.input_sol, CubicSpline))
    oprob1 = ODEProblem(rocket_ode, merge(Dict(u0map), Dict(pmap), interpmap1), (ts, te))
    osol1 = solve(oprob1, ImplicitEuler(); adaptive = false, dt = 0.001)
    @test ≈(isol.sol.u, osol1.u, rtol = 0.01)

    if @isdefined(Pyomo)
        interpmap2 = Dict(T_interp => ctrl_to_spline(psol.input_sol, CubicSpline))
        oprob2 = ODEProblem(rocket_ode, merge(Dict(u0map), Dict(pmap), interpmap2), (ts, te))
        osol2 = solve(oprob2, RadauIIA5(); adaptive = false, dt = 0.001)
        @test all([≈(psol.sol(t), osol2(t), rtol = 0.01) for t in 0:0.001:0.2])
    end
end

@testset "Composed system with bound inputs" begin
    # When subsystems are connected, inputs become "bound" in equations.
    # Optimal control should still treat them as control variables.
    @variables x(t) u(t) [input = true, bounds = (-1, 1)]
    costs = [EvalAt(2.0)(x)^2]
    cons = [EvalAt(0.0)(x) ~ 1.0]
    @named plant = System([D(x) ~ u], t; costs, constraints = cons)

    @variables y(t) [output = true] v(t) [input = true, bounds = (-1, 1)]
    @named gain = System([y ~ v], t)

    @named composed = System(
        [connect(gain.y, plant.u)], t; systems = [plant, gain]
    )
    sys = mtkcompile(composed; inputs = [gain.v])

    # After mtkcompile with connect, the input is bound but should still be a control
    @test !isempty(M.inputs(sys))
    @test isempty(M.unbound_inputs(sys))

    jprob = JuMPDynamicOptProblem(sys, [plant.x => 1.0, gain.v => 0.0], (0.0, 2.0); dt = 0.1)
    jsol = solve(jprob, JuMPCollocation(Ipopt.Optimizer, ImplicitTableaus.RadauIIA5()))
    # Minimizing x(2)² with D(x) = u, x(0) = 1 → x(2) = 0 is achievable and optimal
    @test jsol.sol[plant.x][end] ≈ 0.0 atol = 1.0e-5
end

@testset "Free final time problems" begin

    @variables x(..) u(..) [input = true, bounds = (0, 1)]
    @parameters tf
    eqs = [D(x(t)) ~ -2 + 0.5 * u(t)]
    # Integral cost function
    costs = [-Symbolics.Integral(t in (0, tf))(x(t) - u(t)), -x(tf)]
    consolidate(u, sub) = u[1] + u[2] + sum(sub)
    @named rocket = System(eqs, t; costs, consolidate)
    rocket = mtkcompile(rocket; inputs = [u(t)])

    u0map = [x(t) => 17.5]
    pmap = [u(t) => 0.0, tf => 8]
    jprob = JuMPDynamicOptProblem(rocket, [u0map; pmap], (0, tf); steps = 201)
    jsol = solve(jprob, JuMPCollocation(Ipopt.Optimizer, ExplicitTableaus.Tsitouras5()))
    @test isapprox(jsol.sol.t[end], 10.0, rtol = 1.0e-3)
    @test ≈(M.objective_value(jsol), -92.75, atol = 0.25)

    if ENABLE_CASADI
        cprob = CasADiDynamicOptProblem(rocket, [u0map; pmap], (0, tf); steps = 201)
        csol = solve(cprob, CasADiCollocation("ipopt", ExplicitTableaus.Tsitouras5()))
        @test isapprox(csol.sol.t[end], 10.0, rtol = 1.0e-3)
        @test ≈(M.objective_value(csol), -92.75, atol = 0.25)
    end

    iprob = InfiniteOptDynamicOptProblem(rocket, [u0map; pmap], (0, tf); steps = 200)
    isol = solve(iprob, InfiniteOptCollocation(Ipopt.Optimizer))
    @test isapprox(isol.sol.t[end], 10.0, rtol = 1.0e-3)
    @test ≈(M.objective_value(isol), -92.75, atol = 0.25)

    if @isdefined(Pyomo)
        pprob = PyomoDynamicOptProblem(rocket, [u0map; pmap], (0, tf); steps = 201)
        psol = solve(pprob, PyomoCollocation("ipopt", BackwardEuler()))
        @test isapprox(psol.sol.t[end], 10.0, rtol = 1.0e-3)
        @test ≈(M.objective_value(psol), -92.75, atol = 0.1)
    end

    @variables x(..) v(..)
    @variables u(..) [bounds = (-1.0, 1.0), input = true]
    @parameters tf
    constr = [v(tf) ~ 0, x(tf) ~ 0]
    cost = [tf] # Minimize time

    @named block = System(
        [D(x(t)) ~ v(t), D(v(t)) ~ u(t)], t; costs = cost, constraints = constr
    )
    block = mtkcompile(block, inputs = [u(t)])

    u0map = [x(t) => 1.0, v(t) => 0.0]
    tspan = (0.0, tf)
    parammap = [u(t) => 1.0, tf => 1.0]
    jprob = JuMPDynamicOptProblem(block, [u0map; parammap], tspan; steps = 51)
    jsol = solve(jprob, JuMPCollocation(Ipopt.Optimizer, ExplicitTableaus.Verner8()))
    @test isapprox(jsol.sol.t[end], 2.0, atol = 1.0e-5)

    if ENABLE_CASADI
        cprob = CasADiDynamicOptProblem(block, [u0map; parammap], (0, tf); steps = 51)
        csol = solve(cprob, CasADiCollocation("ipopt", ExplicitTableaus.Verner8()))
        @test isapprox(csol.sol.t[end], 2.0, atol = 1.0e-5)
    end

    iprob = InfiniteOptDynamicOptProblem(block, [u0map; parammap], tspan; steps = 51)
    isol = solve(iprob, InfiniteOptCollocation(Ipopt.Optimizer), verbose = true)
    @test isapprox(isol.sol.t[end], 2.0, atol = 1.0e-5)

    if @isdefined(Pyomo)
        pprob = PyomoDynamicOptProblem(block, [u0map; parammap], tspan; steps = 51)
        psol = solve(pprob, PyomoCollocation("ipopt", BackwardEuler()))
        @test isapprox(psol.sol.t[end], 2.0, atol = 1.0e-5)
    end
end

@testset "Cart-pole problem" begin
    t = M.t_nounits
    D = M.D_nounits
    # gravity, length, moment of Inertia, drag coeff
    @parameters g l mₚ mₖ
    @variables x(..) θ(..) u(t) [input = true, bounds = (-10, 10)]

    s = sin(θ(t))
    c = cos(θ(t))
    H = [
        mₖ + mₚ mₚ * l * c
        mₚ * l * c mₚ * l^2
    ]
    C = [
        0 -mₚ * D(θ(t)) * l * s
        0 0
    ]
    qd = [D(x(t)), D(θ(t))]
    G = [0, mₚ * g * l * s]
    B = [1, 0]

    tf = 5
    rhss = -H \ Vector(C * qd + G - B * u)
    eqs = [D(D(x(t))) ~ rhss[1], D(D(θ(t))) ~ rhss[2]]
    cons = [θ(tf) ~ π, x(tf) ~ 0, D(θ(tf)) ~ 0, D(x(tf)) ~ 0]
    costs = [Symbolics.Integral(t in (0, tf))(u^2)]
    tspan = (0, tf)

    @named cartpole = System(eqs, t; costs, constraints = cons)
    cartpole = mtkcompile(cartpole; inputs = [u])

    var_order = [θ(t), x(t), D(θ(t)), D(x(t))]

    u0map = [D(x(t)) => 0.0, D(θ(t)) => 0.0, θ(t) => 0.0, x(t) => 0.0]
    pmap = [mₖ => 1.0, mₚ => 0.2, l => 0.5, g => 9.81, u => 0]
    jprob = JuMPDynamicOptProblem(cartpole, [u0map; pmap], tspan; dt = 0.04)
    jsol = solve(jprob, JuMPCollocation(Ipopt.Optimizer, ExplicitTableaus.RK4()))
    @test jsol.sol[var_order][end] ≈ [π, 0, 0, 0]

    if ENABLE_CASADI
        cprob = CasADiDynamicOptProblem(cartpole, [u0map; pmap], tspan; dt = 0.04)
        csol = solve(cprob, CasADiCollocation("ipopt", ExplicitTableaus.RK4()))
        @test csol.sol[var_order][end] ≈ [π, 0, 0, 0]
    end

    iprob = InfiniteOptDynamicOptProblem(cartpole, [u0map; pmap], tspan; dt = 0.04)
    isol = solve(
        iprob,
        InfiniteOptCollocation(Ipopt.Optimizer, InfiniteOpt.OrthogonalCollocation(2))
    )
    @test isol.sol[var_order][end] ≈ [π, 0, 0, 0]

    if @isdefined(Pyomo)
        pprob = PyomoDynamicOptProblem(cartpole, [u0map; pmap], tspan; dt = 0.04)
        psol = solve(pprob, PyomoCollocation("ipopt", LagrangeLegendre(4)))
        @test psol.sol[var_order][end] ≈ [π, 0, 0, 0]
    end
end

@testset "Parameter defaults usage" begin
    # Test that parameter defaults are used when not explicitly provided in op
    @parameters α = 1.5 β = 1.0 γ = 3.0 δ = 1.0
    @variables x(t) y(t)

    eqs = [
        D(x) ~ α * x - β * x * y
        D(y) ~ -γ * y + δ * x * y
    ]

    sys = mtkcompile(System(eqs, t, name = :sys))
    tspan = (0.0, 1.0)
    u0map = [x => 4.0, y => 2.0]

    # Only provide initial conditions, rely on parameter defaults
    jprob = JuMPDynamicOptProblem(sys, u0map, tspan, dt = 0.01)
    jsol = solve(jprob, JuMPCollocation(Ipopt.Optimizer, ExplicitTableaus.RK4()))

    # Compare with ODEProblem that also uses defaults
    oprob = ODEProblem(sys, u0map, tspan)
    osol = solve(oprob, SimpleRK4(), dt = 0.01)

    @test jsol.sol.u ≈ osol.u

    iprob = InfiniteOptDynamicOptProblem(sys, u0map, tspan, dt = 0.01)
    isol = solve(iprob, InfiniteOptCollocation(Ipopt.Optimizer, InfiniteOpt.OrthogonalCollocation(3)))
    @test isol.sol.u ≈ osol.u rtol = 1.0e-4

    if ENABLE_CASADI
        cprob = CasADiDynamicOptProblem(sys, u0map, tspan, dt = 0.01)
        csol = solve(cprob, CasADiCollocation("ipopt", ExplicitTableaus.RK4()))
        @test csol.sol.u ≈ osol.u
    end

    if @isdefined(Pyomo)
        pprob = PyomoDynamicOptProblem(sys, u0map, tspan, dt = 0.01)
        psol = solve(pprob, PyomoCollocation("ipopt", BackwardEuler()))

        @test psol.sol.u ≈ osol.u rtol = 1.0e-2
    end
end

@testset "Parameter estimation" begin
    @parameters α = 1.5 β = 1.0 [tunable = false] γ = 3.0 δ = 1.0
    @variables x(t) y(t)

    eqs = [
        D(x) ~ α * x - β * x * y,
        D(y) ~ -γ * y + δ * x * y,
    ]

    @mtkcompile sys0 = System(eqs, t)
    tspan = (0.0, 1.0)
    u0map = [x => 4.0, y => 2.0]
    parammap = [α => 2.5, β => 1.0, γ => 3.0, δ => 1.8]

    oprob = ODEProblem(sys0, [u0map; parammap], tspan)
    osol = solve(oprob, Tsit5())
    ts = range(tspan..., length = 51)
    data = osol(ts, idxs = x).u

    costs = [abs2(EvalAt(t)(x) - data[i]) for (i, t) in enumerate(ts)]
    consolidate(u, sub) = sum(u)

    @mtkcompile sys = System(eqs, t; costs, consolidate)

    sys′ = subset_tunables(sys, [δ, α])
    jprob = JuMPDynamicOptProblem(sys′, u0map, tspan; dt = 1 / 50, tune_parameters = true)
    jsol = solve(jprob, JuMPCollocation(Ipopt.Optimizer, ExplicitTableaus.Tsitouras5()))

    @test jsol.sol.ps[δ] ≈ 1.8 rtol = 1.0e-4
    @test jsol.sol.ps[α] ≈ 2.5 rtol = 1.0e-4

    # test with different time stepping

    jprob = JuMPDynamicOptProblem(sys′, u0map, tspan; dt = 1 / 120, tune_parameters = true)
    err_msg = "Found extra 40 collocation points."
    @test_throws err_msg solve(jprob, JuMPCollocation(Ipopt.Optimizer, ExplicitTableaus.Tsitouras5()))

    iprob = InfiniteOptDynamicOptProblem(sys′, u0map, tspan, dt = 1 / 50, tune_parameters = true)
    isol = solve(iprob, InfiniteOptCollocation(Ipopt.Optimizer, InfiniteOpt.OrthogonalCollocation(3)))

    @test isol.sol.ps[δ] ≈ 1.8 rtol = 1.0e-3
    @test isol.sol.ps[α] ≈ 2.5 rtol = 1.0e-3

    # test with different time stepping

    iprob = InfiniteOptDynamicOptProblem(sys′, u0map, tspan, dt = 1 / 120, tune_parameters = true)
    isol = solve(iprob, InfiniteOptCollocation(Ipopt.Optimizer, InfiniteOpt.OrthogonalCollocation(3)))

    @test isol.sol.ps[δ] ≈ 1.8 rtol = 1.0e-4
    @test isol.sol.ps[α] ≈ 2.5 rtol = 1.0e-4

    if ENABLE_CASADI
        cprob = CasADiDynamicOptProblem(sys′, u0map, tspan; dt = 1 / 50, tune_parameters = true)
        csol = solve(cprob, CasADiCollocation("ipopt", ExplicitTableaus.RK4()))
        @test csol.sol.ps[δ] ≈ 1.8 rtol = 1.0e-4
        @test csol.sol.ps[α] ≈ 2.5 rtol = 1.0e-4

        # test with different time stepping

        cprob = CasADiDynamicOptProblem(sys′, u0map, tspan; dt = 1 / 120, tune_parameters = true)
        csol = solve(cprob, CasADiCollocation("ipopt", ExplicitTableaus.RK4()))
        @test csol.sol.ps[δ] ≈ 1.8 rtol = 1.0e-4
        @test csol.sol.ps[α] ≈ 2.5 rtol = 1.0e-3
    end

    if @isdefined(Pyomo)
        pprob = PyomoDynamicOptProblem(sys′, u0map, tspan, dt = 1 / 50, tune_parameters = true)
        psol = solve(pprob, PyomoCollocation("ipopt", LagrangeLegendre(4)))

        @test psol.sol.ps[δ] ≈ 1.8 rtol = 1.0e-4
        @test psol.sol.ps[α] ≈ 2.5 rtol = 1.0e-4
    end
    # test with different time stepping

    # pprob = PyomoDynamicOptProblem(sys′, u0map, tspan, dt = 1/120, tune_parameters=true)
    # psol = solve(pprob, PyomoCollocation("ipopt", LagrangeLegendre(4)))

    # @test psol.sol.ps[δ] ≈ 1.8 rtol=1e-4
    # @test psol.sol.ps[α] ≈ 2.5 rtol=1e-4
end

@testset "Observed variable substitution in dynamic optimization (issue #4089)" begin
    # Test that observed variables are properly substituted in differential equations
    # when creating dynamic optimization problems. This was causing MethodError when
    # observed variables appeared in diff_equations() without substitution.

    @variables begin
        x(t) = 1.0
        sensor_output(t)
        y(t) = 0.0
        sensor_input(t)
        u(t), [input = true, bounds = (-1.0, 1.0)]
    end

    te = 1.0
    costs = [-EvalAt(te)(x)]  # Terminal cost

    eqs = [
        D(x) ~ -x + u,
        sensor_output ~ 2x,       # Creates observed variable
        D(y) ~ sensor_input,      # Uses observed variable in differential equation
        sensor_input ~ sensor_output,  # Chained observed variable
    ]

    @named sys = System(eqs, t; costs)
    sys = mtkcompile(sys; inputs = [u])

    # Verify observed variables exist
    @test length(observed(sys)) == 2

    u0map = [x => 1.0, y => 0.0]
    pmap = [u => 0.0]
    tspan = (0.0, te)

    # This should not throw - observed variables should be substituted
    iprob = InfiniteOptDynamicOptProblem(sys, [u0map; pmap], tspan; dt = 0.1)
    isol = solve(iprob, InfiniteOptCollocation(Ipopt.Optimizer))

    # Verify the solution makes sense: y should integrate 2x over time
    @test isol.sol[y][end] > 0  # y increases since it integrates 2x (positive)

    # Test with JuMP backend as well
    jprob = JuMPDynamicOptProblem(sys, [u0map; pmap], tspan; dt = 0.1)
    jsol = solve(jprob, JuMPCollocation(Ipopt.Optimizer, ExplicitTableaus.RK4()))
    @test jsol.sol[y][end] > 0

    if ENABLE_CASADI
        cprob = CasADiDynamicOptProblem(sys, [u0map; pmap], tspan; dt = 0.1)
        csol = solve(cprob, CasADiCollocation("ipopt", ExplicitTableaus.RK4()))
        @test csol.sol[y][end] > 0
    end

    # Test with constraints containing observed variables
    constraints = [sensor_output ≳ 0]  # Constraint using observed variable
    @named sys_constrained = System(eqs, t; costs, constraints)
    sys_constrained = mtkcompile(sys_constrained; inputs = [u])

    iprob2 = InfiniteOptDynamicOptProblem(sys_constrained, [u0map; pmap], tspan; dt = 0.1)
    isol2 = solve(iprob2, InfiniteOptCollocation(Ipopt.Optimizer))
    @test isol2.sol[y][end] > 0
end

@testset "Parameter bindings resolved in dynamic optimization pmap" begin
    # When a subsystem parameter is bound to a parent parameter after mtkcompile,
    # the pmap used for symbolic substitution must include the bound parameter values
    # so that observed equations and constraints referencing pre-binding names resolve.

    @parameters k = 2.0 q = k
    @variables x(t) obs_val(t)
    @variables u(t) [input = true, bounds = (-10.0, 10.0)]

    # q is bound to k: after mtkcompile, q won't be in parameters(sys),
    # but observed equations may reference it.
    eqs = [
        D(x) ~ -k * x + u,
        obs_val ~ q * x,  # observed equation references bound parameter q
    ]
    cost = [-EvalAt(1.0)(obs_val)]

    @named sys = System(eqs, t; costs = cost)
    sys = mtkcompile(sys; inputs = [u])

    # Confirm q is a bound parameter
    @test q ∉ Set(parameters(sys))
    b = bindings(sys)
    @test haskey(b, q)

    u0map = [x => 1.0]
    pmap = [u => 0.0]
    tspan = (0.0, 1.0)

    # Without the binding resolution fix, this would fail because
    # pmap would not contain q, and the cost substitution would be incomplete.
    jprob = JuMPDynamicOptProblem(sys, [u0map; pmap], tspan; dt = 0.1)
    jsol = solve(jprob, JuMPCollocation(Ipopt.Optimizer, ExplicitTableaus.RK4()))
    @test jsol.sol[x][end] > jsol.sol[x][begin]

    iprob = InfiniteOptDynamicOptProblem(sys, [u0map; pmap], tspan; dt = 0.1)
    isol = solve(iprob, InfiniteOptCollocation(Ipopt.Optimizer))
    @test isol.sol[x][end] > isol.sol[x][begin]

    if ENABLE_CASADI
        cprob = CasADiDynamicOptProblem(sys, [u0map; pmap], tspan; dt = 0.1)
        csol = solve(cprob, CasADiCollocation("ipopt", ExplicitTableaus.RK4()))
        @test csol.sol[x][end] > csol.sol[x][begin]
    end

    # test with free final t
    @parameters tf
    cost2 = [-EvalAt(tf)(obs_val)]

    @named sys = System(eqs, t; costs = cost2)
    sys = mtkcompile(sys; inputs = [u])

    @test q ∉ Set(parameters(sys))

    u0map = [x => 1.0]
    pmap = [u => 0.0, tf => 1.0]
    tspan = (0.0, tf)

    jprob = JuMPDynamicOptProblem(sys, [u0map; pmap], tspan; steps = 101)
    jsol = solve(jprob, JuMPCollocation(Ipopt.Optimizer, ExplicitTableaus.RK4()))
    @test jsol.sol[x][end] > jsol.sol[x][begin]

    if ENABLE_CASADI
        cprob = CasADiDynamicOptProblem(sys, [u0map; pmap], tspan; steps = 101)
        csol = solve(cprob, CasADiCollocation("ipopt", ExplicitTableaus.RK4()))
        @test csol.sol[x][end] > csol.sol[x][begin]
    end
end

@testset "Observed variables with bound parameters in constraints" begin
    @parameters k = 2.0 q = k
    @variables x(t) obs_val(t)
    @variables u(t) [input = true, bounds = (-10.0, 10.0)]

    eqs = [
        D(x) ~ -k * x + u,
        obs_val ~ q * x,
    ]

    # Fixed-time constraint using observed variable with bound parameter
    constr = [EvalAt(1.0)(obs_val) ≲ 0.8]
    @named sys = System(eqs, t; constraints = constr)
    sys = mtkcompile(sys; inputs = [u])

    @test q ∉ Set(parameters(sys))

    u0map = [x => 1.0]
    pmap = [u => 0.0]
    tspan = (0.0, 1.0)

    jprob = JuMPDynamicOptProblem(sys, [u0map; pmap], tspan; dt = 0.1)
    jsol = solve(jprob, JuMPCollocation(Ipopt.Optimizer, ExplicitTableaus.RK4()))
    # obs_val(1.0) = 2*x(1.0) should satisfy the constraint ≤ 5.0
    @test 2 * jsol.sol[x][end] ≤ 0.8

    # Free final time constraint using observed variable with bound parameter
    @parameters tf
    constr_tf = [EvalAt(tf)(obs_val) ≲ 0.8]
    @named sys_tf = System(eqs, t; constraints = constr_tf)
    sys_tf = mtkcompile(sys_tf; inputs = [u])

    pmap_tf = [u => 0.0, tf => 1.0]
    jprob_tf = JuMPDynamicOptProblem(sys_tf, [u0map; pmap_tf], (0.0, tf); steps = 101)
    jsol_tf = solve(jprob_tf, JuMPCollocation(Ipopt.Optimizer, ExplicitTableaus.RK4()))
    @test 2 * jsol_tf.sol[x][end] ≤ 0.8
end

struct UnsupportedTrajectoryBackend end

@testset "Expression-valued initial trajectories" begin
    @variables x(..) v(..)
    @variables u(..) [bounds = (-1.0, 1.0), input = true]
    constr = [v(1.0) ~ 0.0]
    cost = [-x(1.0)]

    @named block = System(
        [D(x(t)) ~ v(t), D(v(t)) ~ u(t)], t; costs = cost, constraints = constr
    )
    block = mtkcompile(block; inputs = [u(t)])

    u0map = [x(t) => 0.0, v(t) => 0.0]
    tspan = (0.0, 1.0)
    parammap = [u(t) => 0.0]

    # Trajectories are symbolic expressions in the independent variable
    traj = Dict(x(t) => 0.125 * t^2, v(t) => 0.25 * t)

    iprob = InfiniteOptDynamicOptProblem(
        block, [u0map; parammap], tspan; dt = 0.01,
        initial_trajectory = traj
    )
    isol = solve(iprob, InfiniteOptCollocation(Ipopt.Optimizer))
    @test ≈(isol.sol[x(t)][end], 0.25, rtol = 1.0e-3)

    # Without trajectory should also work
    iprob2 = InfiniteOptDynamicOptProblem(block, [u0map; parammap], tspan; dt = 0.01)
    isol2 = solve(iprob2, InfiniteOptCollocation(Ipopt.Optimizer))
    @test ≈(isol2.sol[x(t)][end], 0.25, rtol = 1.0e-3)

    if ENABLE_CASADI
        cprob = CasADiDynamicOptProblem(
            block, [u0map; parammap], tspan; dt = 0.01,
            initial_trajectory = traj
        )
        csol = solve(cprob, CasADiCollocation("ipopt"))
        @test ≈(csol.sol[x(t)][end], 0.25, rtol = 1.0e-3)
    end

    # Backends without a `set_initial_trajectory!` method report it clearly
    @test_throws ArgumentError M.set_initial_trajectory!(
        UnsupportedTrajectoryBackend(), nothing, 1, identity
    )

    # Expressions are compiled to callables of the independent variable
    p_test = iprob.p
    fx = M.build_trajectory_function(block, x(t), 0.125 * t^2, p_test)
    @test fx isa Function
    @test fx(2.0) ≈ 0.5

    # A constant expression is still a valid trajectory
    fc = M.build_trajectory_function(block, x(t), 3.0, p_test)
    @test fc isa Function
    @test fc(2.0) == 3.0

    # Callables are rejected: trajectories are symbolic-only for now
    g = τ -> 7.0
    @test_throws ArgumentError M.build_trajectory_function(block, x(t), g, p_test)

    # Parameters stay symbolic and are read from the parameter object when the
    # trajectory is evaluated
    @parameters a
    @named psys = System([D(x(t)) ~ a * v(t), D(v(t)) ~ 0.0], t)
    psys = mtkcompile(psys)
    oprob = ODEProblem(psys, [x(t) => 0.0, v(t) => 0.0, a => 4.0], tspan)
    fp = M.build_trajectory_function(psys, x(t), a * t, oprob.p)
    @test fp(2.0) ≈ 8.0

    # Anything that does not reduce to time and parameters is reported
    @parameters b
    @test_throws ArgumentError M.build_trajectory_function(block, x(t), b * t, p_test)
end

@testset "Callable parameter registration" begin
    # A parameter that is called in the equations (here an interpolator) must be
    # registered as a solver nonlinear operator; without it the collocation
    # backends cannot trace the RHS symbolically.
    @parameters (forcing::LinearInterpolation)(..)
    @variables x(t)

    eqs = [D(x) ~ -x + forcing(t)]
    @named sys = System(eqs, t)
    sys = mtkcompile(sys)

    # Constant extrapolation is required for the InfiniteOpt backend: MOI builds the
    # Lagrangian Hessian by running ForwardDiff over the operator's gradient, which
    # perturbs `t` past the last knot at the boundary collocation point.
    interp = LinearInterpolation(
        [1.0, 2.0, 1.5], [0.0, 0.5, 1.0];
        extrapolation = ExtrapolationType.Constant
    )

    u0map = [x => 0.5]
    pmap = [forcing => interp]
    tspan = (0.0, 1.0)

    # JuMP backend: direct collocation evaluates the callable at numeric time points.
    jprob = JuMPDynamicOptProblem(sys, [u0map; pmap], tspan; dt = 0.05)
    jsol = solve(jprob, JuMPCollocation(Ipopt.Optimizer, ImplicitTableaus.ImplicitEuler()))
    @test all(isfinite, jsol.sol[x])
    @test length(jsol.sol[x]) > 1

    # InfiniteOpt backend: the callable is registered as a JuMP nonlinear operator and
    # the equational constraints substitute it in symbolically (see register_operator!).
    iprob = InfiniteOptDynamicOptProblem(sys, [u0map; pmap], tspan; dt = 0.05)
    isol = solve(iprob, InfiniteOptCollocation(Ipopt.Optimizer))
    @test isol.sol[x][end] > isol.sol[x][begin]
end

@testset "Residual scaling of dynamics constraints" begin
    # Double integrator with nominal_values - should converge to same answer
    @variables x(..) v(..)
    @variables u(..) [bounds = (-1.0, 1.0), input = true]
    constr = [v(1.0) ~ 0.0]
    cost = [-x(1.0)]

    @named block = System(
        [D(x(t)) ~ v(t), D(v(t)) ~ u(t)], t; costs = cost, constraints = constr
    )
    block = mtkcompile(block; inputs = [u(t)])

    u0map = [x(t) => 0.0, v(t) => 0.0]
    tspan = (0.0, 1.0)
    parammap = [u(t) => 0.0]

    # With scaling
    nominal_values = Dict(x(t) => 10.0, v(t) => 1.0)
    iprob = InfiniteOptDynamicOptProblem(
        block, [u0map; parammap], tspan; dt = 0.01,
        nominal_values = nominal_values
    )
    isol = solve(iprob, InfiniteOptCollocation(Ipopt.Optimizer))
    @test ≈(isol.sol[x(t)][end], 0.25, rtol = 1.0e-3)

    # Without scaling - should also work
    iprob2 = InfiniteOptDynamicOptProblem(block, [u0map; parammap], tspan; dt = 0.01)
    isol2 = solve(iprob2, InfiniteOptCollocation(Ipopt.Optimizer))
    @test ≈(isol2.sol[x(t)][end], 0.25, rtol = 1.0e-3)

    # Nominal values kwarg passes through JuMP without error
    jprob = JuMPDynamicOptProblem(
        block, [u0map; parammap], tspan; dt = 0.01,
        nominal_values = nominal_values
    )
    jsol = solve(jprob, JuMPCollocation(Ipopt.Optimizer, ExplicitTableaus.Verner8()))
    @test ≈(jsol.sol[x(t)][end], 0.25, rtol = 1.0e-3)

    if ENABLE_CASADI
        cprob = CasADiDynamicOptProblem(
            block, [u0map; parammap], tspan; dt = 0.01,
            nominal_values = nominal_values
        )
        csol = solve(cprob, CasADiCollocation("ipopt", ExplicitTableaus.Verner8()))
        @test ≈(csol.sol[x(t)][end], 0.25, rtol = 1.0e-3)
    end

    # Scaling a residual does not move the optimum, so the solves above pass with or
    # without `nominal_values` and cannot tell whether the scale was applied at all. Assert
    # directly that it reaches the dynamics constraint.
    function dynamics_constraint_strings(nominal_values)
        prob = InfiniteOptDynamicOptProblem(
            block, [u0map; parammap], tspan; dt = 0.5, nominal_values = nominal_values
        )
        m = prob.wrapped_model.model
        strs = String[]
        for (F, S) in InfiniteOpt.list_of_constraint_types(m)
            for c in InfiniteOpt.all_constraints(m, F, S)
                push!(strs, string(InfiniteOpt.constraint_object(c).func))
            end
        end
        return strs
    end

    unscaled = dynamics_constraint_strings(Dict())
    rescaled = dynamics_constraint_strings(Dict(x(t) => 10.0))
    @test length(unscaled) == length(rescaled)
    # Only the constraint for `x` changes, and it picks up the 1/10 factor.
    changed = [(a, b) for (a, b) in zip(unscaled, rescaled) if a != b]
    @test length(changed) == 1
    @test occursin("0.1", last(only(changed)))
end

@testset "Verbose flag propagation" begin
    @variables x(..)
    @variables u(..) [bounds = (-1.0, 1.0), input = true]
    @named vsys = System([D(x(t)) ~ u(t)], t; costs = [EvalAt(1.0)(x(t))^2])
    vsys = mtkcompile(vsys; inputs = [u(t)])
    op = [x(t) => 1.0, u(t) => 0.0]

    # The silent flag used to be applied before `set_optimizer`, which resets it:
    # `verbose = false` solves still printed the full solver log. Assert the flag
    # survives on the model that `optimize!` actually saw.
    silent_flag(m) = InfiniteOpt.get_attribute(m, InfiniteOpt.MOI.Silent())
    for (verbose, silent) in ((false, true), (true, false))
        jprob = JuMPDynamicOptProblem(vsys, op, (0.0, 1.0); dt = 0.25)
        solve(jprob, JuMPCollocation(Ipopt.Optimizer, ExplicitTableaus.Verner8()); verbose)
        @test silent_flag(jprob.wrapped_model.model) == silent

        iprob = InfiniteOptDynamicOptProblem(vsys, op, (0.0, 1.0); dt = 0.25)
        solve(iprob, InfiniteOptCollocation(Ipopt.Optimizer); verbose)
        @test silent_flag(iprob.wrapped_model.model) == silent
    end
end

@testset "Observed variable bounds" begin
    # Test that bounds on observed variables are enforced via auxiliary variables
    @variables x(t) = 1.0
    @variables obs_val(t) [bounds = (0.0, 2.0)]  # observed variable with bounds
    @variables u(t) [input = true, bounds = (-10.0, 10.0)]

    te = 1.0
    costs = [EvalAt(te)(x)^2]

    eqs = [
        D(x) ~ -x + u,
        obs_val ~ 2x,  # observed: obs_val = 2x, so x should stay in [0, 1]
    ]

    @named sys = System(eqs, t; costs)
    sys = mtkcompile(sys; inputs = [u])

    u0map = [x => 1.0]
    pmap = [u => 0.0]
    tspan = (0.0, te)

    # InfiniteOpt should lift the observed bounds into auxiliary variables
    iprob = InfiniteOptDynamicOptProblem(sys, [u0map; pmap], tspan; dt = 0.05)
    isol = solve(iprob, InfiniteOptCollocation(Ipopt.Optimizer))

    # obs_val = 2x should respect bounds [0, 2], so x ∈ [0, 1]
    obs_values = 2 .* isol.sol[x]
    @test all(v -> v ≥ -0.01, obs_values)  # allow small numerical tolerance
    @test all(v -> v ≤ 2.01, obs_values)

    # Test with user-provided bounds dict for observed variables
    @variables x2(t) = 1.0
    @variables obs2(t)
    @variables u2(t) [input = true, bounds = (-10.0, 10.0)]

    eqs2 = [
        D(x2) ~ -x2 + u2,
        obs2 ~ 3x2,
    ]

    costs2 = [EvalAt(te)(x2)^2]
    @named sys2 = System(eqs2, t; costs = costs2)
    sys2 = mtkcompile(sys2; inputs = [u2])

    u0map2 = [x2 => 1.0]
    pmap2 = [u2 => 0.0]

    # Provide bounds for observed variable via user dict
    user_bounds = Dict(obs2 => (0.0, 3.0))
    iprob2 = InfiniteOptDynamicOptProblem(
        sys2, [u0map2; pmap2], tspan; dt = 0.05,
        bounds = user_bounds
    )
    isol2 = solve(iprob2, InfiniteOptCollocation(Ipopt.Optimizer))

    obs2_values = 3 .* isol2.sol[x2]
    @test all(v -> v ≥ -0.01, obs2_values)
    @test all(v -> v ≤ 3.01, obs2_values)

    # The cases above stay inside their bounds on their own, so they cannot tell an
    # enforced bound from a silently dropped one. Here the bound binds: maximizing
    # x(1) subject to ẋ = u, u ∈ [-1, 1], x(0) = 0 gives x(1) = 1 unconstrained, but
    # obs = 2x ≤ 1 forces x(1) = 0.5.
    @variables xb(t) = 0.0
    @variables obb(t) [bounds = (0.0, 1.0)]
    @variables ub(t) [input = true, bounds = (-1.0, 1.0)]
    @named bsys = System([D(xb) ~ ub, obb ~ 2xb], t; costs = [-EvalAt(1.0)(xb)])
    bsys = mtkcompile(bsys; inputs = [ub])
    bop = [[xb => 0.0]; [ub => 0.0]]
    btspan = (0.0, 1.0)

    # Reference without the bound, to confirm it is what moves the answer.
    @variables xf(t) = 0.0
    @variables obf(t)
    @variables uf(t) [input = true, bounds = (-1.0, 1.0)]
    @named fsys = System([D(xf) ~ uf, obf ~ 2xf], t; costs = [-EvalAt(1.0)(xf)])
    fsys = mtkcompile(fsys; inputs = [uf])
    fprob = InfiniteOptDynamicOptProblem(
        fsys, [[xf => 0.0]; [uf => 0.0]], btspan; dt = 0.01
    )
    fsol = solve(fprob, InfiniteOptCollocation(Ipopt.Optimizer))
    @test ≈(fsol.sol[xf][end], 1.0, rtol = 1.0e-4)

    for meth in (:auto, :lift, :constraint)
        prob = InfiniteOptDynamicOptProblem(
            bsys, bop, btspan; dt = 0.01, observed_bounds_method = meth
        )
        sol = solve(prob, InfiniteOptCollocation(Ipopt.Optimizer))
        @test ≈(sol.sol[xb][end], 0.5, rtol = 1.0e-4)
    end

    if ENABLE_CASADI
        # `:auto` falls back to `:constraint`, which every backend can do. Before this
        # was wired up, observed bounds were silently dropped outside InfiniteOpt.
        cprob = CasADiDynamicOptProblem(bsys, bop, btspan; dt = 0.01)
        csol = solve(cprob, CasADiCollocation("ipopt"))
        @test ≈(csol.sol[xb][end], 0.5, rtol = 1.0e-4)

        @test_throws ArgumentError CasADiDynamicOptProblem(
            bsys, bop, btspan; dt = 0.01, observed_bounds_method = :lift
        )
    end

    @test_throws ArgumentError InfiniteOptDynamicOptProblem(
        bsys, bop, btspan; dt = 0.01, observed_bounds_method = :bogus
    )
end
