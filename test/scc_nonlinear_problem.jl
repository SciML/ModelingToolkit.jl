using ModelingToolkit
using NonlinearSolve, SCCNonlinearSolve
using OrdinaryDiffEq
using OrdinaryDiffEqBDF
using SteadyStateDiffEq
using SciMLBase, Symbolics
using SymbolicIndexingInterface: getu, getp
using StaticArrays
using LinearAlgebra, Test
using SymbolicUtils
using Graphs
import ModelingToolkitBase
using Symbolics: SymbolicT, VartypeT, unwrap
using ModelingToolkit: t_nounits as t, D_nounits as D

@testset "Trivial case" begin
    function f!(du, u, p)
        du[1] = cos(u[2]) - u[1]
        du[2] = sin(u[1] + u[2]) + u[2]
        du[3] = 2u[4] + u[3] + 1.0
        du[4] = u[5]^2 + u[4]
        du[5] = u[3]^2 + u[5]
        du[6] = u[1] + u[2] + u[3] + u[4] + u[5] + 2.0u[6] + 2.5u[7] + 1.5u[8]
        du[7] = u[1] + u[2] + u[3] + 2.0u[4] + u[5] + 4.0u[6] - 1.5u[7] + 1.5u[8]
        du[8] = u[1] + 2.0u[2] + 3.0u[3] + 5.0u[4] + 6.0u[5] + u[6] - u[7] - u[8]
    end
    @variables u[1:8] [irreducible = true]
    eqs = Any[0 for _ in 1:8]
    f!(eqs, u, nothing)
    eqs = 0 .~ eqs
    @named model = System(eqs)
    @test_throws ["simplified", "required"] SCCNonlinearProblem(model, [])
    _model = mtkcompile(model; split = false)
    @test_throws ["not compatible"] SCCNonlinearProblem(_model, [])
    model = mtkcompile(model)
    prob = NonlinearProblem(model, [u => zeros(8)])
    sccprob = SCCNonlinearProblem(model, collect(u[1:5]) .=> zeros(5))
    sol1 = solve(prob, NewtonRaphson())
    sol2 = solve(sccprob, NewtonRaphson())
    @test SciMLBase.successful_retcode(sol1)
    @test SciMLBase.successful_retcode(sol2)
    @test sol1[u] ≈ sol2[u]

    sccprob = SCCNonlinearProblem{false}(model, SA[(collect(u[1:5]) .=> zeros(5))...])
    for prob in sccprob.probs
        if prob isa LinearProblem
            @test prob.A isa SMatrix
            @test prob.b isa SVector
        else
            @test prob.u0 isa SVector
        end
        @test !SciMLBase.isinplace(prob)
    end

    # Test BLT sorted
    @test istril(StructuralTransformations.sorted_incidence_matrix(model), 2)
end

@testset "sorted_incidence_matrix column permutation" begin
    # Non-square incidence with distinct columns and unmatched dummy derivatives:
    # `var_sccs` alone is an incomplete column permutation (the #4961 failure mode).
    @variables x(t) y(t)
    @named sys = System([D(x) ~ -x, D(y) ~ -x - y], t)
    compiled = mtkcompile(sys)
    @test ModelingToolkit.get_schedule(compiled) !== nothing
    ts = ModelingToolkit.get_tearing_state(compiled)
    imat = Graphs.incidence_matrix(ts.structure.graph)
    var_sccs = ModelingToolkit.get_schedule(compiled).var_sccs
    matched = reduce(vcat, var_sccs)
    q = vcat(matched, setdiff(axes(imat, 2), matched))
    @test length(matched) < size(imat, 2)
    @test length(q) == size(imat, 2)
    @test !all(imat[:, i] == imat[:, 1] for i in axes(imat, 2))
    @test Matrix(imat[:, q]) != Matrix(imat[:, reverse(q)])
    M = StructuralTransformations.sorted_incidence_matrix(compiled)
    @test M == imat[axes(imat, 1), q]
end

@testset "With parameters" begin
    function f!(du, u, (p1, p2), t)
        x = (*)(p1[4], u[1])
        y = (*)(p1[4], (+)(0.1016, (*)(-1, u[1])))
        z1 = ifelse(
            (<)(p2[1], 0),
            (*)((*)(457896.07999999996, p1[2]), sqrt((*)(1.1686468413521012e-5, p1[3]))),
            0
        )
        z2 = ifelse(
            (>)(p2[1], 0),
            (*)((*)((*)(0.58, p1[2]), sqrt((*)(1 // 86100, p1[3]))), u[4]),
            0
        )
        z3 = ifelse(
            (>)(p2[1], 0),
            (*)((*)(457896.07999999996, p1[2]), sqrt((*)(1.1686468413521012e-5, p1[3]))),
            0
        )
        z4 = ifelse(
            (<)(p2[1], 0),
            (*)((*)((*)(0.58, p1[2]), sqrt((*)(1 // 86100, p1[3]))), u[5]),
            0
        )
        du[1] = p2[1]
        du[2] = (+)(z1, (*)(-1, z2))
        du[3] = (+)(z3, (*)(-1, z4))
        du[4] = (+)((*)(-1, u[2]), (*)((*)(1 // 86100, y), u[4]))
        du[5] = (+)((*)(-1, u[3]), (*)((*)(1 // 86100, x), u[5]))
    end
    p = (
        [
            0.04864391799335977, 7.853981633974484e-5, 1.4034843205574914,
            0.018241469247509915, 300237.05, 9.226186337232914,
        ],
        [0.0508],
    )
    u0 = [0.0, 0.0, 0.0, 789476.0, 101325.0]
    tspan = (0.0, 1.0)
    mass_matrix = [
        1.0 0.0 0.0 0.0 0.0; 0.0 1.0 0.0 0.0 0.0; 0.0 0.0 1.0 0.0 0.0;
        0.0 0.0 0.0 0.0 0.0; 0.0 0.0 0.0 0.0 0.0
    ]
    dt = 1.0e-3
    function nlf(u1, (u0, p))
        resid = Any[0 for _ in u0]
        f!(resid, u1, p, 0.0)
        return mass_matrix * (u1 - u0) - dt * resid
    end

    prob = NonlinearProblem(nlf, u0, (u0, p))
    @test_throws Exception solve(prob, SimpleNewtonRaphson(), abstol = 1.0e-9)
    sol = solve(prob, TrustRegion(); abstol = 1.0e-9)

    @variables u[1:5] [irreducible = true]
    @parameters p1[1:6] p2
    eqs = 0 .~ collect(nlf(u, (u0, (p1, p2))))
    @mtkcompile sys = System(eqs, [u], [p1, p2])
    sccprob = SCCNonlinearProblem(sys, [u => u0, p1 => p[1], p2 => p[2][]])
    sccsol = solve(sccprob, SimpleNewtonRaphson(); abstol = 1.0e-9)
    sccresid = prob.f(sccsol[u], (u0, p))
    @test SciMLBase.successful_retcode(sccsol)
    @test norm(sccresid) < norm(sol.resid)

    # Test BLT sorted
    @test istril(StructuralTransformations.sorted_incidence_matrix(sys), 1)
end

@testset "Transistor amplifier" begin
    C = [k * 1.0e-6 for k in 1:5]
    Ub = 6
    UF = 0.026
    α = 0.99
    β = 1.0e-6
    R0 = 1000
    R = 9000
    Ue(t) = 0.1 * sin(200 * π * t)

    function transamp(out, du, u, p, t)
        g(x) = 1.0e-6 * (exp(x / 0.026) - 1)
        y1, y2, y3, y4, y5, y6, y7, y8 = u
        out[1] = -Ue(t) / R0 + y1 / R0 + C[1] * du[1] - C[1] * du[2]
        out[2] = -Ub / R + y2 * 2 / R - (α - 1) * g(y2 - y3) - C[1] * du[1] + C[1] * du[2]
        out[3] = -g(y2 - y3) + y3 / R + C[2] * du[3]
        out[4] = -Ub / R + y4 / R + α * g(y2 - y3) + C[3] * du[4] - C[3] * du[5]
        out[5] = -Ub / R + y5 * 2 / R - (α - 1) * g(y5 - y6) - C[3] * du[4] + C[3] * du[5]
        out[6] = -g(y5 - y6) + y6 / R + C[4] * du[6]
        out[7] = -Ub / R + y7 / R + α * g(y5 - y6) + C[5] * du[7] - C[5] * du[8]
        out[8] = y8 / R - C[5] * du[7] + C[5] * du[8]
    end

    u0 = [0, Ub / 2, Ub / 2, Ub, Ub / 2, Ub / 2, Ub, 0]
    du0 = [
        51.338775,
        51.338775,
        -Ub / (2 * (C[2] * R)),
        -24.9757667,
        -24.9757667,
        -Ub / (2 * (C[4] * R)),
        -10.00564453,
        -10.00564453,
    ]
    daeprob = DAEProblem(transamp, du0, u0, (0.0, 0.1))
    daesol = solve(daeprob, DImplicitEuler())

    t0 = daesol.t[5]
    t1 = daesol.t[6]
    u0 = daesol.u[5]
    u1 = daesol.u[6]
    dt = t1 - t0

    @variables y(t)[1:8]
    eqs = Any[0 for _ in 1:8]
    transamp(eqs, collect(D(y)), y, nothing, t)
    eqs = 0 .~ eqs
    subrules = Dict(Symbolics.unwrap(D(y[i])) => ((y[i] - u0[i]) / dt) for i in 1:8)
    eqs = substitute.(eqs, (subrules,))
    @mtkcompile sys = System(eqs)
    prob = NonlinearProblem(sys, [y => u0, t => t0])
    sol = solve(prob, NewtonRaphson(); abstol = 1.0e-12)

    sccprob = SCCNonlinearProblem(sys, [y => u0, t => t0])
    sccsol = solve(sccprob, NewtonRaphson(); abstol = 1.0e-12)

    @test sol.u ≈ sccsol.u atol = 1.0e-8

    # Test BLT sorted
    @test istril(StructuralTransformations.sorted_incidence_matrix(sys), 1)
end

@testset "Expression caching" begin
    @variables x[1:4] = rand(4)
    val = Ref(0)
    function func(x, y)
        val[] += 1
        x + y
    end
    @register_symbolic func(x, y)
    @mtkcompile sys = System(
        [
            0 ~ x[1]^3 + x[2]^3 - 5
            0 ~ sin(x[1] - x[2]) - 0.5
            0 ~ func(x[1], x[2]) * exp(x[3]) - x[4]^3 - 5
            0 ~ func(x[1], x[2]) * exp(x[4]) - x[3]^3 - 4
        ]
    )
    sccprob = SCCNonlinearProblem(sys, [])
    @test val[] == 0
    sccsol = solve(sccprob, NewtonRaphson())
    @test SciMLBase.successful_retcode(sccsol)
    @test val[] == 1
end

import ModelingToolkitStandardLibrary.Blocks as B
import ModelingToolkitStandardLibrary.Mechanical.Translational as T
import ModelingToolkitStandardLibrary.Hydraulic.IsothermalCompressible as IC

@testset "Caching of subexpressions of different types" begin
    liquid_pressure(rho, rho_0, bulk) = (rho / rho_0 - 1) * bulk
    gas_pressure(rho, rho_0, p_gas, rho_gas) = rho * ((0 - p_gas) / (rho_0 - rho_gas))
    full_pressure(
        rho,
        rho_0,
        bulk,
        p_gas,
        rho_gas
    ) = ifelse(
        rho >= rho_0, liquid_pressure(rho, rho_0, bulk),
        gas_pressure(rho, rho_0, p_gas, rho_gas)
    )

    @component function Volume(;
            #parameters
            area,
            direction = +1,
            x_int,
            name
        )
        pars = @parameters begin
            area = area
            x_int = x_int
            rho_0 = 1000
            bulk = 1.0e9
            p_gas = -1000
            rho_gas = 1
        end

        vars = @variables begin
            x(t) = x_int
            dx(t), [guess = 0]
            p(t), [guess = 0]
            f(t), [guess = 0]
            rho(t), [guess = 0]
            m(t), [guess = 0]
            dm(t), [guess = 0]
        end

        systems = @named begin
            port = IC.HydraulicPort()
            flange = T.MechanicalPort()
        end

        eqs = [
            # connectors
            port.p ~ p
            port.dm ~ dm
            flange.v * direction ~ dx
            flange.f * direction ~ -f

            # differentials
            D(x) ~ dx
            D(m) ~ dm

            # physics
            p ~ full_pressure(rho, rho_0, bulk, p_gas, rho_gas)
            f ~ p * area
            m ~ rho * x * area
        ]

        return System(eqs, t, vars, pars; name, systems)
    end

    systems = @named begin
        fluid = IC.HydraulicFluid(; bulk_modulus = 1.0e9)

        src1 = IC.Pressure()
        src2 = IC.Pressure()

        vol1 = Volume(; area = 0.01, direction = +1, x_int = 0.1)
        vol2 = Volume(; area = 0.01, direction = +1, x_int = 0.1)

        mass = T.Mass(; m = 10)

        sin1 = B.Sine(; frequency = 0.5, amplitude = +0.5e5, offset = 10.0e5)
        sin2 = B.Sine(; frequency = 0.5, amplitude = -0.5e5, offset = 10.0e5)
    end

    eqs = [
        connect(fluid, src1.port)
        connect(fluid, src2.port)
        connect(src1.port, vol1.port)
        connect(src2.port, vol2.port)
        connect(vol1.flange, mass.flange, vol2.flange)
        connect(src1.p, sin1.output)
        connect(src2.p, sin2.output)
        src2.port.dm ~ 0
    ]

    initialization_eqs = [
        mass.s ~ 0.0
        mass.v ~ 0.0
    ]

    @mtkcompile sys = System(eqs, t, [], []; systems, initialization_eqs)
    prob = ODEProblem(sys, [], (0, 5))
    sol = solve(prob)
    @test SciMLBase.successful_retcode(sol)
end

@testset "Array variables split across SCCs" begin
    @variables x[1:3]
    @parameters (f::Function)(..)
    @mtkcompile sys = System(
        [
            0 ~ x[1]^2 - 9, x[2] ~ 2x[1], 0 ~ x[3]^2 - x[1]^2 + f(x),
        ]
    )
    prob = SCCNonlinearProblem(sys, [x => ones(3), f => sum])
    sol = solve(prob, NewtonRaphson())
    @test SciMLBase.successful_retcode(sol)
end

@testset "SCCNonlinearProblem retains parameter order" begin
    @variables x y z
    @parameters σ β ρ
    @mtkcompile fullsys = System(
        [0 ~ x^3 * β + y^3 * ρ - σ, 0 ~ x^2 + 2x * y + y^2, 0 ~ z^2 - 4z + 4],
        [x, y, z], [σ, β, ρ]
    )

    u0 = [
        x => 1.0,
        y => 0.0,
        z => 0.0,
    ]

    p = [
        σ => 28.0,
        ρ => 10.0,
        β => 8 / 3,
    ]

    sccprob = SCCNonlinearProblem(fullsys, [u0; p])
    @test isequal(parameters(fullsys), parameters(sccprob.f.sys))
end

@testset "Vector parameters in function arguments" begin
    @variables x y
    @parameters p[1:2] (f::Function)(..)

    @mtkcompile sys = System([x^2 - p[1]^2 ~ 0, y^2 ~ f(p)])
    prob = SCCNonlinearProblem(sys, [x => 1.0, y => 1.0, p => ones(2), f => sum])
    @test_nowarn solve(prob, NewtonRaphson())
end

@testset "Subproblems retain bound parameters" begin
    # This can cause bad codegen, since `update_A`/`update_b` for LinearProblem SCCs
    # won't have access to the necessary bound parameters. I'm unable to MWE that behavior,
    # but checking the `bound_parameters` of the subsystems is a good proxy.
    @parameters p[1:3, 1:3] q[1:3, 1:3] = p r[1:3] s[1:3] = r
    @variables x[1:3] y[1:3]
    @mtkcompile sys = System([p * x ~ r, q * y ~ s])
    @test issetequal(bound_parameters(sys), [q, s])
    prob = SCCNonlinearProblem(sys, [p => ones(3, 3), r => ones(3)]; combine_sccs = false)
    @test issetequal(bound_parameters(prob.probs[1].f.sys), [q, s])
    @test issetequal(bound_parameters(prob.probs[2].f.sys), [q, s])
end

@testset "SCCs are sorted when combined" begin
    # NOTE: This test is best-effort. It depends on the `active::Set{Int}` in the
    # `SCCDecomposition` constructor hashing `2` before `1`. In other words,
    # ```julia
    # active = Set{Int}([1, 2])
    # @assert collect(active) == [2, 1]
    # ```
    # But I can't guarantee that.
    @variables x [irreducible = true] y [irreducible = true] z [irreducible = true] a b
    @mtkcompile sys = System([2x ~ 4 + b, 3y ~ 7 + a, x^2 + z^2 ~ 100, a ~ 3, b ~ sin(a)])
    # Ensure the system simplifies the way we expect
    dvs = unknowns(sys)
    @test issetequal(dvs, [y, x, z])
    sched = ModelingToolkit.get_schedule(sys)
    # NOTE: Intentionally not `var_sccs`
    @test isequal(dvs[reduce(vcat, sched.var_sccs)], [y, x, z])
    prob = SCCNonlinearProblem(sys, [z => 1])
    sol = solve(prob)
    @test SciMLBase.successful_retcode(sol)
end

@testset "SCC cache preserves a large integer conditional branch" begin
    limit = Int64(2)^53
    exact = limit + 1
    @parameters p
    @variables x [irreducible = true] y [irreducible = true] cached
    # Keep y in the comparison so the SCC caches the observed value itself.
    # For real y, the threshold is exactly `limit`.
    threshold = ifelse(y^2 >= 0, limit, exact)
    conditionals = (
        ("ifelse", ifelse, 0.5),
        ("ifelse_eager", Symbolics.ifelse_eager, 0.5),
        ("ifelse_branching", Symbolics.ifelse_branching, 0.5),
        ("abs(ifelse(...))", (cond, a, b) -> abs(ifelse(cond, -a, b)), 0.5),
        ("abs with integer branches", (cond, a, b) -> abs(ifelse(cond, -a, a - 1)), limit),
        ("floor(ifelse(...))", (cond, a, b) -> floor(ifelse(cond, a, b)), 0.0),
        ("ceil(ifelse(...))", (cond, a, b) -> ceil(ifelse(cond, a, b)), 1.0),
        ("conditional under multiplication and addition", (cond, a, b) -> 3 * ifelse(cond, (a - 6) ÷ 3, b) + 6, 7.5),
    )
    @testset "$label" for (label, conditional, false_value) in conditionals
        value = Symbolics.wrap(conditional(unwrap(x > 0), exact, 0.5))
        eqs = [
            0 ~ x^3 + x - p, cached ~ value,
            0 ~ y^2 - ifelse(cached > threshold, 4, 9),
        ]
        @mtkcompile sys = System(eqs)
        for (parameter, root, expected) in ((2.0, 2, exact), (-2.0, 3, false_value))
            op = [x => sign(parameter), y => 2.5, p => parameter]
            prob = SCCNonlinearProblem(sys, op)
            @test length(prob.probs) == 2
            sol = solve(prob, NewtonRaphson())
            @test SciMLBase.successful_retcode(sol)
            @test sol[y] ≈ root
            @test any(prob.p.caches) do buf
                any(i -> isassigned(buf, i) && buf[i] === expected, eachindex(buf))
            end

            uncached_sol = solve(NonlinearProblem(sys, op), NewtonRaphson())
            @test SciMLBase.successful_retcode(uncached_sol)
            @test uncached_sol[y] ≈ root
        end
    end

    @variables z(t) x(t) [irreducible = true] y(t) [irreducible = true] cached(t)
    threshold = ifelse(y^2 >= 0, limit, exact)
    eqs = [
        D(z) ~ y, 0 ~ x^3 + x - 2, cached ~ ifelse(x > 0, exact, 0.5),
        0 ~ y^2 - ifelse(cached > threshold, 4, 9),
    ]
    @mtkcompile odesys = System(eqs, t)
    odeprob = ODEProblem(
        odesys, [z => 0.0], (0.0, 0.01); guesses = [x => 1.0, y => 2.5]
    )
    @test odeprob.f.initialization_data.initializeprob isa SCCNonlinearProblem
    odesol = solve(odeprob, Rodas5P())
    @test SciMLBase.successful_retcode(odesol)
    @test first(odesol[y]) ≈ 2 atol = 1.0e-6
end

@testset "SCC cache follows conditional callables" begin
    @variables x
    callable_type = SymbolicUtils.FnType{Tuple, Float64, Nothing}
    f = Symbolics.SSym(:f; type = callable_type)
    g = Symbolics.SSym(:g; type = callable_type)
    expr = ifelse(unwrap(x > 0), f, g)(unwrap(x))
    @test ModelingToolkit.scc_cache_type(expr) === Any
end

struct SCCCacheA <: Real
    value::Int64
end

struct SCCCacheB <: Real
    value::Int64
end

Base.hash(x::Union{SCCCacheA, SCCCacheB}, h::UInt) = hash((typeof(x), x.value), h)
Base.isequal(x::Union{SCCCacheA, SCCCacheB}, y::Union{SCCCacheA, SCCCacheB}) = x === y

const scc_cache_promotion_calls = Ref(0)

function Base.promote_rule(::Type{SCCCacheA}, ::Type{SCCCacheB})
    scc_cache_promotion_calls[] += 1
    scc_cache_promotion_calls[] <= 8 || error("Repeated promotion of the same SCC cache types")
    return Union{SCCCacheA, SCCCacheB}
end

@testset "SCC cache type selection for a union-returning promote_rule" begin
    @test promote_type(SCCCacheA, SCCCacheB) === Union{SCCCacheA, SCCCacheB}
    @variables x [irreducible = true] y [irreducible = true]
    limit = Int64(2)^53
    a, b = SCCCacheA(limit + 1), SCCCacheB(0)
    # SymbolicUtils 4.56 rejects the union in `promote_type_fast_path`, whose return
    # type assertion requires a DataType. Insert the conditional after system
    # compilation to exercise SCC cache selection with the original branch values.
    expr = Symbolics.STerm(ifelse, Symbolics.SArgsT((unwrap(x > 0), a, b)); type = Float64)
    threshold = ifelse(y^2 >= 0, limit, limit + 1)
    eq = 0 ~ y^2 - ifelse(Symbolics.wrap(expr) > threshold, 4, 9)
    @mtkcompile sys = System([0 ~ x^3 + x - 2, 0 ~ y^2 - x])
    var_sccs = ModelingToolkit.get_schedule(sys).var_sccs
    decomposition = ModelingToolkit.SCCDecomposition(sys, var_sccs, [[1], [2]])
    i = only(findall(subsys -> isequal(only(unknowns(subsys)), unwrap(y)), decomposition.subsystems))
    decomposition.subsystems[i] = ModelingToolkit.ConstructionBase.setproperties(
        decomposition.subsystems[i]; eqs = [eq]
    )

    scc_cache_promotion_calls[] = 0
    ModelingToolkit.build_caches!(sys, decomposition)
    T = only(T for (T, exprs) in decomposition.scc_cacheexprs[i] if any(isequal(expr), exprs))
    @test T === Any
    buffer = ModelingToolkitBase._new_cache_buffer(T, 1)
    for branch in (a, b)
        @test begin
            buffer[1] = branch
            buffer[1] === branch
        end
    end
end

@testset "`subexpressions_not_involving_vars!`" begin
    @variables x[1:3]
    @parameters (f::Function)(..)
    ir = IRStructure{VartypeT}()
    expr = f([x[1], 2x[2], x[2]^2 + x[3]]) + f(x) + f(x[2] + 1)
    state = Dict{SymbolicT, SymbolicT}()
    banned_vars = Set{SymbolicT}([x[3], x])
    ModelingToolkitBase.subexpressions_not_involving_vars!(ir, [unwrap(expr)], banned_vars, state)
    @test issetequal(keys(state), [x[1], 2x[2], x[2]^2, f(x[2] + 1)])
end

@testset "`specialize` is threaded through to the SCC blocks" begin
    @variables x y z
    @mtkcompile sys = System([0 ~ x^3 + x - 1, 0 ~ y^3 + y - x, 0 ~ z^3 + z - y])
    op = [x => 1.0, y => 1.0, z => 1.0]
    constructor, constructor_kwargs = ModelingToolkitBase._initialization_problem_constructor(
        SCCNonlinearProblem, true, SciMLBase.AutoDespecialize
    )
    @test constructor === SCCNonlinearProblem{true}
    @test constructor_kwargs === (; specialize = SciMLBase.AutoDespecialize)
    keyword_prob = SCCNonlinearProblem{true}(
        sys, op; specialize = SciMLBase.AutoDespecialize
    )
    @test all(
        sp -> SciMLBase.specialization(sp.f) === SciMLBase.AutoDespecialize,
        keyword_prob.probs
    )
    for (ctor, spec) in (
            (SCCNonlinearProblem, SciMLBase.AutoSpecialize),
            (SCCNonlinearProblem{true, SciMLBase.AutoDespecialize}, SciMLBase.AutoDespecialize),
        )
        prob = ctor(sys, op)
        @test prob isa SCCNonlinearProblem
        @test all(sp -> SciMLBase.specialization(sp.f) === spec, prob.probs)
        sol = solve(prob, NewtonRaphson())
        @test SciMLBase.successful_retcode(sol)
        @test sol[x]^3 + sol[x] ≈ 1 atol = 1.0e-8
    end
end

@testset "Initialization `SCCNonlinearProblem` blocks are despecialized and wrapped once" begin
    @variables a(t) b(t) c(t) d(t)
    @mtkcompile sys1 = System(
        [D(a) ~ b, 0 ~ b^3 + b + a - 2, 0 ~ c^3 + c - b, 0 ~ d - c * b], t
    )
    @mtkcompile sys2 = System(
        [D(a) ~ b, 0 ~ b^3 + 2b + a - 3, 0 ~ c^3 + 2c - b, 0 ~ d - 2c * b], t
    )
    probs = [ODEProblem(sys, [a => 0.5], (0.0, 1.0)) for sys in (sys1, sys2)]
    initprobs = [prob.f.initialization_data.initializeprob for prob in probs]
    @test initprobs[1] isa SCCNonlinearProblem
    @test typeof(initprobs[1]) === typeof(initprobs[2])
    @test typeof(initprobs[1].probs) === typeof(initprobs[2].probs)
    @test typeof(initprobs[1].explicitfuns!) === typeof(initprobs[2].explicitfuns!)
    blocks = filter(sp -> sp isa NonlinearProblem, collect(initprobs[1].probs))
    @test !isempty(blocks)
    @test all(sp -> SciMLBase.specialization(sp.f) === SciMLBase.AutoDespecialize, blocks)
    @test all(sp -> sp.p isa SciMLBase.DespecializedParameters, blocks)
    @test allequal(typeof.(blocks))
    for (prob, k) in zip(probs, (1, 2))
        integ = init(prob, Rodas5P(); abstol = 1.0e-10, reltol = 1.0e-10)
        @test integ[c]^3 + k * integ[c] ≈ integ[b] atol = 1.0e-8
        @test SciMLBase.successful_retcode(solve(prob, Rodas5P()))
    end
end

@testset "HashedRandom missing guesses in init `SCCNonlinearProblem` (#4603)" begin
    # Initialization decomposes into multiple SCCs and no guesses are provided,
    # so the default `HashedRandom` missing-guess strategy is used for the SCC
    # init problem. This previously errored with
    # `MethodError: no method matching stable_eachindex(::Vector{Int64})`.
    @variables a(t) b(t) c(t) d(t)
    @mtkcompile sys = System(
        [D(a) ~ b, 0 ~ b^3 + b + a - 2, 0 ~ c^3 + c - b, 0 ~ d - c * b], t
    )
    prob = ODEProblem(sys, [a => 0.5], (0.0, 1.0))
    @test SciMLBase.specialization(prob.f) === SciMLBase.AutoDespecialize
    @test prob.f.initialization_data.initializeprob isa SCCNonlinearProblem
    sol = solve(prob, Rodas5P())
    @test SciMLBase.successful_retcode(sol)
end

@testset "SteadyStateProblem stores its SCC lowering" begin
    # `irreducible` keeps all three states in the residual system, so the
    # steady-state residual decomposes into a linear `{a, b}` SCC and a
    # nonlinear scalar `{x}` SCC. The steady state is a = 1, b = 2, x = ∛3.
    @variables a(t) = 1.0 b(t) = 1.0 x(t) = 1.0 [irreducible = true]
    @mtkcompile sys = System(
        [D(a) ~ 5 - 3a - b, D(b) ~ 5 - a - 2b, D(x) ~ a + b - x^3], t
    )
    prob = SteadyStateProblem(sys, Dict())

    # The lowering is stored deferred in the `lowered_problem` field...
    builder = prob.lowered_problem
    @test builder !== nothing
    @test builder isa Base.Callable

    # ...and materializes through `SCCNonlinearProblem(prob)` against the
    # problem's current operating point.
    sccprob = SCCNonlinearProblem(prob)
    @test sccprob isa SCCNonlinearProblem
    @test length(sccprob.probs) == 2
    @test sccprob.probs[1] isa LinearProblem
    @test sccprob.probs[2] isa NonlinearProblem
    @test getu(sccprob, a)(sccprob) == 1.0
    @test getu(sccprob, x)(sccprob) == 1.0

    # Non-dynamic solves prefer the stored lowering.
    @test NonlinearProblem(prob) isa SCCNonlinearProblem

    sol = solve(sccprob, NewtonRaphson())
    @test SciMLBase.successful_retcode(sol)
    @test sol[[a, b, x]] ≈ [1, 2, cbrt(3)] atol = 1.0e-10

    # `remake` carries the builder, which rebuilds the operating point from the
    # remade `u0`/`p` rather than the construction-time `op`. `prob.u0` is in
    # `unknowns(sys)` order, `[x, b, a]` here, so `u0 = [4, 5, 6]` means
    # `x => 4`, `b => 5`, `a => 6`.
    prob2 = remake(prob; u0 = [4.0, 5.0, 6.0])
    sccprob2 = SCCNonlinearProblem(prob2)
    @test sccprob2 isa SCCNonlinearProblem
    @test getu(sccprob2, a)(sccprob2) == 6.0
    @test getu(sccprob2, x)(sccprob2) == 4.0
    sol2 = solve(sccprob2, NewtonRaphson())
    @test sol2[[a, b, x]] ≈ [1, 2, cbrt(3)] atol = 1.0e-10

    # Still stored when initialization data is not built.
    prob3 = SteadyStateProblem(sys, Dict(); build_initializeprob = false)
    @test prob3.f.initialization_data === nothing
    @test SCCNonlinearProblem(prob3) isa SCCNonlinearProblem

    # Not stored on non-steady-state problems.
    odeprob = ODEProblem(sys, Dict(), (0.0, 1.0))
    @test SCCNonlinearProblem(odeprob) === nothing
end

@testset "SteadyStateProblem SCC lowering regressions" begin
    # https://github.com/SciML/ModelingToolkit.jl/issues/5162
    @parameters α = 1.3 β = 0.9 γ = 0.8 δ = 1.8
    @variables x(t) = 3.1 y(t) = 1.5
    eqs = [D(x) ~ α * x - β * x * y, D(y) ~ -δ * y + γ * x * y]

    # `complete` before `mtkcompile` records a parent snapshot whose
    # `parameter_bindings_graph` is invalidated; the lowering walks to it.
    sys = mtkcompile(complete(System(eqs, t; name = :lotka)))
    sol = solve(SteadyStateProblem(sys, []))
    @test SciMLBase.successful_retcode(sol)
    @test sol[x] ≈ 2.25 atol = 1.0e-8
    @test sol[y] ≈ 13 / 9 atol = 1.0e-8

    # `initialization_eqs` referring to unknowns translate to `Initial`
    # constraints on the time-independent residual system.
    model = System(eqs, t; initialization_eqs = [x ~ 3.1], name = :lotka)
    sys = mtkcompile(model)
    sol = solve(SteadyStateProblem(sys, []))
    @test SciMLBase.successful_retcode(sol)
    @test sol[x] ≈ 2.25 atol = 1.0e-8
    @test sol[y] ≈ 13 / 9 atol = 1.0e-8

    # Only some elements of a whole-array unknown have derivative initialization
    # equations; each element derivative still vanishes in the steady-state residual.
    @variables ya(t)[1:2]
    ya_eqs = [D(ya[1]) ~ 1 - ya[1], D(ya[2]) ~ ya[1] - ya[2]]
    model = System(
        ya_eqs, t, [ya], []; name = :array_init,
        initialization_eqs = [D(ya[1]) ~ 0]
    )
    sys = mtkcompile(model)
    prob = SteadyStateProblem(
        sys, [ya => [0.5, 0.5]]; build_initializeprob = false
    )
    sol = solve(prob, NewtonRaphson())
    @test SciMLBase.successful_retcode(sol)
    @test sol[ya] ≈ [1.0, 1.0] atol = 1.0e-8

    # Bound parameters belong to the lowered system's `bindings`, not the
    # operating point.
    @parameters p2
    model = System(
        eqs, t, [x, y], [α, β, γ, δ, p2];
        bindings = [p2 => 2α], name = :lotka
    )
    sys = mtkcompile(model)
    sol = solve(SteadyStateProblem(sys, []))
    @test SciMLBase.successful_retcode(sol)
    @test sol[x] ≈ 2.25 atol = 1.0e-8
    @test sol[y] ≈ 13 / 9 atol = 1.0e-8

    # The `iv => Inf` binding is only added at the top level of a hierarchical
    # conversion; subsystems receive it through domain bindings.
    @variables u(t) [guess = 1.0] v(t) [guess = 1.0]
    @parameters subβ = 1.0
    @named inner = System(
        [D(u) ~ subβ - u], t, [u], [subβ];
        initialization_eqs = [u ~ 3.0]
    )
    model = System(
        [D(v) ~ α * inner.u - v], t, [v], [α];
        name = :outer, systems = [inner], initialization_eqs = [v ~ 2.0]
    )
    sys = mtkcompile(model)
    sol = solve(SteadyStateProblem(sys, []))
    @test SciMLBase.successful_retcode(sol)
    @test sol[inner.u] ≈ 1.0 atol = 1.0e-8
    @test sol[v] ≈ 1.3 atol = 1.0e-8

    # A residual splitting into multiple SCCs lowers to an `SCCNonlinearProblem`;
    # `solve` must route it to `SCCAlg` rather than the generic conversion that
    # reads `prob.u0` (which `SCCNonlinearProblem` does not have).
    @variables x2(t) y2(t) z2(t)
    @mtkcompile sys = System(
        [D(x2) ~ α - x2^3, D(y2) ~ x2^3 - y2^3, D(z2) ~ y2 - z2^3],
        t, [x2, y2, z2], [α, β]
    )
    prob = SteadyStateProblem(sys, [])
    @test SciMLBase.NonlinearProblem(prob) isa SciMLBase.SCCNonlinearProblem
    for sol in (solve(prob), solve(prob, NewtonRaphson()))
        @test SciMLBase.successful_retcode(sol)
        @test sol[x2] ≈ cbrt(1.3) atol = 1.0e-8
        @test sol[y2] ≈ cbrt(1.3) atol = 1.0e-8
        @test sol[z2] ≈ cbrt(cbrt(1.3)) atol = 1.0e-8
    end

    # A residual reduced entirely to `observed` assignments leaves an empty
    # schedule; the lowering is a stateless `NonlinearProblem`.
    @variables x3(t) y3(t)
    @mtkcompile sys = System(
        [D(x3) ~ α - x3, D(y3) ~ β + x3 - y3], t, [x3, y3], [α, β]
    )
    prob = SteadyStateProblem(sys, [])
    @test SciMLBase.NonlinearProblem(prob) isa SciMLBase.NonlinearProblem
    sol = solve(prob)
    @test SciMLBase.successful_retcode(sol)
    @test sol[x3] ≈ 1.3 atol = 1.0e-8
    @test sol[y3] ≈ 2.2 atol = 1.0e-8

    # https://github.com/SciML/ModelingToolkit.jl/issues/5177
    # The residual of a reaction network with conservation laws is structurally
    # singular (`s1s2` appears in none of the right-hand sides), so it has no SCC
    # lowering: the builder falls back to the unlowered residual instead of
    # throwing from `mtkcompile`, and `DynamicSS` integrates the ODE, keeping the
    # conserved quantities of the initial condition.
    @parameters k1 = 1.0 c1 = 2.0
    @variables s1(t) = 2.0 s1s2(t) = 2.0 s2(t) = 2.0
    eqs = [
        D(s1) ~ -0.25 * c1 * k1 * s1 * s2,
        D(s1s2) ~ 0.25 * c1 * k1 * s1 * s2,
        D(s2) ~ -0.25 * c1 * k1 * s1 * s2,
    ]
    for sys in (
            complete(System(eqs, t; name = :reactionsystem)),
            mtkcompile(System(eqs, t; name = :reactionsystem)),
        )
        prob = SteadyStateProblem(sys, [c1 => 3.0])
        @test prob.lowered_problem !== nothing
        for _ in 1:2 # the fallback is memoized
            lowered = SCCNonlinearProblem(prob)
            @test lowered isa NonlinearProblem
            @test lowered.u0 == prob.u0
            @test lowered.p === prob.p
        end
        sol = solve(prob, DynamicSS(Tsit5()))
        @test SciMLBase.successful_retcode(sol)
        @test sol.prob isa SteadyStateProblem
        @test sol[s1] + sol[s1s2] ≈ 4 atol = 1.0e-6
        @test sol[s2] + sol[s1s2] ≈ 4 atol = 1.0e-6
        @test sol[s1] < 1.0e-2
        @test SciMLBase.successful_retcode(solve(prob, NewtonRaphson()))
    end
end

@testset "SteadyStateProblem SCC lowering: connectors, array unknowns and `Initial` values" begin
    # The lowering compiles `NonlinearSystem` of the unexpanded model, so the outer stream
    # connectors of `Wrapper` must keep their connector type.
    @connector function FluidPort(; name)
        vars = @variables p(t) [guess = 1.0] m_flow(t) [connect = Flow, guess = 1.0] h_outflow(t) [connect = Stream, guess = 1.0]
        System(Equation[], t, vars, []; name)
    end
    function Boundary(; name, p0, h0)
        @named port = FluidPort()
        @parameters p0 = p0 h0 = h0
        System([port.p ~ p0, port.h_outflow ~ h0], t, [], [p0, h0]; systems = [port], name)
    end
    function MixingPipe(; name)
        @named a = FluidPort()
        @named b = FluidPort()
        @variables h(t) = 0.0
        @parameters k = 1.0 tau = 1.0
        eqs = [
            a.m_flow ~ k * (a.p - b.p),
            a.m_flow + b.m_flow ~ 0,
            tau * D(h) ~ a.m_flow * (instream(a.h_outflow) - h),
            a.h_outflow ~ h,
            b.h_outflow ~ h,
        ]
        System(eqs, t, [h], [k, tau]; systems = [a, b], name)
    end
    function Wrapper(; name)
        @named pa = FluidPort()
        @named pb = FluidPort()
        @named inner = MixingPipe()
        System([connect(pa, inner.a), connect(inner.b, pb)], t, [], []; systems = [pa, pb, inner], name)
    end
    @named src = Boundary(p0 = 2.0, h0 = 10.0)
    @named wrap = Wrapper()
    @named snk = Boundary(p0 = 1.0, h0 = 5.0)
    @named fluid = System(
        [connect(src.port, wrap.pa), connect(wrap.pb, snk.port)], t; systems = [src, wrap, snk]
    )
    sol = solve(SteadyStateProblem(mtkcompile(fluid), []), SSRootfind())
    @test SciMLBase.successful_retcode(sol)
    @test sol[wrap.inner.h] ≈ 10.0 atol = 1.0e-8
    @test sol[wrap.inner.a.m_flow] ≈ 1.0 atol = 1.0e-8

    # The dynamic system has `Initial(D(x))` parameters, here the array-valued `Initial(xˍt)`,
    # which the time-independent residual system does not. They must not reach its
    # initialization system.
    @variables x(t)[1:2] = [1.0, 1.0] y(t) [guess = 0.5]
    @parameters k = 2.0
    @mtkcompile sys = System([D(x[1]) ~ 1 - k * x[1], D(x[2]) ~ x[1] - x[2], 0 ~ y^3 + y - x[2]], t)
    prob = SteadyStateProblem(sys, [])
    sol = solve(prob, SSRootfind())
    @test SciMLBase.successful_retcode(sol)
    @test sol[x] ≈ [0.5, 0.5] atol = 1.0e-8
    @test sol[y]^3 + sol[y] ≈ 0.5 atol = 1.0e-8

    # `Initial` values that the residual system does have are transferred: the conserved
    # total is 3 from the initial values, so the steady state is X1 = 2, X2 = 1.
    @variables X1(t) = 1.0 X2(t) = 2.0
    @parameters k1 = 1.0 k2 = 2.0 Γ = Initial(X1) + Initial(X2)
    @mtkcompile sys = System([D(X1) ~ -k1 * X1 + k2 * X2, 0 ~ X1 + X2 - Γ], t)
    prob = SteadyStateProblem(sys, [])
    sccprob = SciMLBase.NonlinearProblem(prob)
    @test getp(sccprob, Γ)(sccprob) ≈ 3.0
    sol = solve(prob, SSRootfind())
    @test SciMLBase.successful_retcode(sol)
    @test sol[X1] ≈ 2.0 atol = 1.0e-8
    @test sol[X2] ≈ 1.0 atol = 1.0e-8
    sol = solve(remake(prob; p = [k2 => 4.0]), SSRootfind())
    @test SciMLBase.successful_retcode(sol)
    @test sol[X1] ≈ 2.4 atol = 1.0e-8
end

@testset "Persistent `DiffCache` buffers coexist with SCC cache buffers in `p.caches`" begin
    @variables u1 u2 u3 u4
    @parameters a = 1.0
    eqs = [
        0 ~ u1^3 - 2u1 - a
        0 ~ u2 - exp(u1)
        0 ~ u3^2 + u3 - u2
        0 ~ u4 - sin(u3) - u1
    ]
    @named sys = System(eqs, [u1, u2, u3, u4], [a])
    sys, dcp = ModelingToolkitBase.add_diffcache(sys, 5)
    sys = mtkcompile(sys)
    prob = SCCNonlinearProblem(sys, [u1 => 1.0, u2 => 1.0, u3 => 1.0, u4 => 1.0])
    ic = ModelingToolkit.get_index_cache(sys)
    # the `DiffCache` buffer is the persistent prefix, SCC caches are appended after it
    @test length(ic.caches_buffer_sizes) == 1
    @test prob.p.caches[1] isa Vector{<:ModelingToolkitBase.DiffCacheAllocatorAPIWrapper}
    @test length(prob.p.caches) > 1
    @test prob.ps[dcp] isa ModelingToolkitBase.DiffCacheAllocatorAPIWrapper
    sol = solve(prob, NewtonRaphson())
    @test SciMLBase.successful_retcode(sol)
    @test sol[u2] ≈ exp(sol[u1]) atol = 1.0e-8
    @test sol[u3]^2 + sol[u3] ≈ sol[u2] atol = 1.0e-8
    @test sol[u4] ≈ sin(sol[u3]) + sol[u1] atol = 1.0e-8
end

@testset "Linear SCC state cache" begin
    @variables begin
        x, [irreducible = true]
        y, [irreducible = true]
        z, [irreducible = true]
        w, [irreducible = true]
    end
    four_blocks = [
        0 ~ 2 - x^3 - x,
        0 ~ ifelse(x > 0, x, 0.5) - y^2,
        0 ~ ifelse(y > 0, 4.0, 9.0) - z^2,
        0 ~ 2 - z * w,
    ]
    homogeneous_cache = [
        0 ~ 2 - x^3 - x,
        0 ~ ifelse(x > 0, 4.0, 9.0) - z^2,
        0 ~ 2 - z * w,
    ]
    cases = (
        ("four-block model", [x, y, z, w], four_blocks, [1.0, 1.0, 2.0, 1.0]),
        ("homogeneous conditional", [x, z, w], homogeneous_cache, [1.0, 2.0, 1.0]),
    )
    @testset "$label with persistent prefix = $persistent" for (label, vars, eqs, roots) in cases, persistent in (false, true)
        @named model = System(eqs)
        if persistent
            model, _ = ModelingToolkitBase.add_diffcache(model, 5)
        end
        sys = mtkcompile(model)
        prob = SCCNonlinearProblem(sys, vars .=> (0.9 .* roots))
        @test length(prob.probs) == length(vars)
        @test last(prob.probs) isa LinearProblem
        @test length(ModelingToolkit.get_index_cache(sys).caches_buffer_sizes) == Int(persistent)
        @test count(buf -> eltype(buf) === Float64, prob.p.caches) == 2
        sol = solve(prob, NewtonRaphson())
        @test SciMLBase.successful_retcode(sol)
        @test [sol[var] for var in vars] ≈ roots
    end
end

@testset "SCC cache buffers are zero-initialized, not `undef`" begin
    # `remake` reads the SCC cache buffers (to recompute the linear blocks' `A`/`b`)
    # before the `CacheWriter`s fill them. Leftover NaN/Inf in an `undef` buffer made
    # reverse-mode gradients through `remake` intermittently NaN.
    p = MTKParameters((), (), (), (), (), ())
    p = ModelingToolkitBase.rebuild_with_caches(
        p, ModelingToolkitBase.BufferTemplate(Float64, 3),
        ModelingToolkitBase.BufferTemplate(Int, 2),
        ModelingToolkitBase.BufferTemplate(Complex{Int}, 2),
        ModelingToolkitBase.BufferTemplate(Vector{Float64}, 2),
        ModelingToolkitBase.BufferTemplate(Irrational{:π}, 2)
    )
    @test p.caches[1] == zeros(3)
    @test p.caches[2] == zeros(Int, 2)
    @test p.caches[3] == zeros(Complex{Int}, 2)
    # non-numeric buffers stay `undef`, so a premature read throws
    @test p.caches[4] isa Vector{Vector{Float64}}
    @test !any(Base.Fix1(isassigned, p.caches[4]), eachindex(p.caches[4]))
    # singleton types (a cached `π`) have no `zero`; `undef` already holds their only value
    @test p.caches[5] == [π, π]

    # nonlinear block followed by two linear blocks whose `A`/`b` read the cache
    @variables a b c
    @parameters k
    @mtkcompile sys = System([0 ~ a^3 + a - k, 0 ~ a * b - k, 0 ~ b * c - a * k], [a, b, c], [k])
    prob = SCCNonlinearProblem(sys, [a => 1.0, b => 1.0, c => 1.0, k => 2.0])
    npersistent = length(ModelingToolkit.get_index_cache(sys).caches_buffer_sizes)
    scc_caches = prob.p.caches[(npersistent + 1):end]
    @test !isempty(scc_caches)
    @test all(buf -> all(iszero, buf), scc_caches)
    sol = solve(remake(prob; p = [k => 3.0]), NewtonRaphson())
    @test SciMLBase.successful_retcode(sol)
    @test sol[a]^3 + sol[a] ≈ 3.0 atol = 1.0e-8
    @test sol[b] * sol[c] ≈ 3.0 * sol[a] atol = 1.0e-8
end

include("scc_two_blocks_regression.jl")
include("scc_zero_state_regression.jl")
include("scc_array_cache_regression.jl")
