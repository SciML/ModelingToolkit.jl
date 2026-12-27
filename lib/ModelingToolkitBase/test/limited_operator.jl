using ModelingToolkitBase
using ModelingToolkitBase: limited, limitnew, limitold, has_limited, has_any_limited,
    lower_limited, strip_limited_system, LimitedCtx, StageLimitedCtx,
    attach_stage_limiters, bounds_limiter_specs, LIMIT_NEW, LIMIT_OLD,
    t_nounits as t, D_nounits as D
using ForwardDiff
using NonlinearSolve
using Random
import NonlinearSolveBase
using OrdinaryDiffEqBDF
using OrdinaryDiffEqSDIRK
# `NonlinearSolveAlg` — the only stepper option that consumes `ODEFunction.nlstep_data` —
# is not exported by any package that declares it.
import OrdinaryDiffEqNonlinearSolve
using SciMLBase
using Symbolics
using SymbolicUtils: getmetadata
using Test

# The classic SPICE3 junction-voltage limiting rule, registered as an opaque function
# so its branches keep Julia short-circuit semantics.
function pnjlim(vnew, vold, vt, vcrit)
    if vnew > vcrit && abs(vnew - vold) > 2vt
        if vold > 0
            arg = 1 + (vnew - vold) / vt
            vnew = arg > 0 ? vold + vt * log(arg) : vcrit
        else
            vnew = vt * log(vnew / vt)
        end
    end
    return vnew
end
@register_symbolic pnjlim(vnew, vold, vt, vcrit)

@testset "runtime numeric fallback is the actual branch" begin
    @test ModelingToolkitBase.limited(2.0, 5.0) == 2.0
end

@testset "derivative treats the operator as actual" begin
    @variables a b
    d = Symbolics.derivative(limited(a^2, b), a)
    @test !has_limited(d)
    @test isequal(Symbolics.simplify(d), Symbolics.simplify(2a))
    @test isequal(Symbolics.derivative(limited(a^2, b), b), 0)
end

@testset "ForwardDiff through sparse nonlinear solves" begin
    @variables u1 u2
    @parameters sp = 5.0
    @mtkcompile sys_sparse = System([0 ~ sp - u1^2 - u2^2 - u1, 0 ~ u2 - 0.5 * u1])
    for (alg, sparse, jac) in (
            (NewtonRaphson(), true, false),
            (NewtonRaphson(), true, true),
            (NewtonRaphson(), false, false),
            (FastShortcutNonlinearPolyalg(), true, false),
        )
        @testset "$(nameof(typeof(alg))), sparse=$sparse, jac=$jac" begin
            dv = ForwardDiff.derivative(5.0) do pv
                prob = NonlinearProblem(sys_sparse, [u1 => 1.0, u2 => 0.5, sp => pv]; sparse, jac)
                sol = solve(prob, alg; abstol = 1.0e-12, reltol = 1.0e-12)
                @test SciMLBase.successful_retcode(sol)
                sol[u1]
            end
            @test dv ≈ 1 / sqrt(26.0) atol = 1.0e-8
        end
    end
end

@testset "lowering: augmentation, irreducibility, guesses, registry" begin
    @variables v
    @parameters Vs R Is Vt vcrit
    eqs = [
        0 ~ (v - Vs) / R +
            Is * (exp(limited(v, pnjlim(limitnew, limitold, Vt, vcrit)) / Vt) - 1),
    ]
    @named rawsys = System(eqs)
    @test has_any_limited(rawsys)
    low = lower_limited(rawsys)
    @test !has_any_limited(low)
    dvs = unknowns(low)
    @test length(equations(low)) == 2
    lv = only(filter(u -> occursin("limited_1", string(u)), dvs))
    @test ModelingToolkitBase.isirreducible(lv)
    # sentinels are removed from the discovered variables
    @test !any(
        u -> occursin("limitnew", string(u)) || occursin("limitold", string(u)),
        string.(dvs)
    )
    @test !any(
        p -> occursin("limitnew", string(p)) || occursin("limitold", string(p)),
        string.(ModelingToolkitBase.get_ps(low))
    )
    specs = getmetadata(low, LimitedCtx, nothing)
    @test specs !== nothing && length(specs) == 1
end

@testset "nested limited operators are rejected" begin
    @variables x
    @named sys = System([0 ~ limited(limited(x, limitnew), limitnew) - 1])
    @test_throws ArgumentError lower_limited(sys)
end

@testset "compiled system solves with automatic PCNR limiting" begin
    @variables v
    @parameters Vs R Is Vt vcrit
    eqs = [
        0 ~ (v - Vs) / R +
            Is * (exp(limited(v, pnjlim(limitnew, limitold, Vt, vcrit)) / Vt) - 1),
    ]
    @mtkcompile sys = System(eqs)
    # the irreducible limited quantity survives structural simplification as the
    # representative of its alias class
    @test any(u -> occursin("limited_1", string(u)), string.(unknowns(sys)))
    pvals = [
        Vs => 5.0, R => 1.0e3, Is => 1.0e-14, Vt => 0.025,
        vcrit => 0.025 * log(0.025 / (sqrt(2) * 1.0e-14)),
    ]
    prob = NonlinearProblem(sys, [v => 0.0; pvals])
    @test haskey(prob.kwargs, :postcondition)
    sol = solve(prob, NewtonRaphson(); maxiters = 1000)
    @test SciMLBase.successful_retcode(sol)
    @test abs(sol[v] - 0.6698509496766559) < 1.0e-6

    # a corrector passed at solve time replaces the model-declared one
    calls = Ref(0)
    solve(
        prob, NewtonRaphson();
        postcondition = (up, uprev, p, cache) -> (calls[] += 1; nothing), maxiters = 1000
    )
    @test calls[] > 0

    eqs_plain = [0 ~ (v - Vs) / R + Is * (exp(v / Vt) - 1)]
    @mtkcompile sys_plain = System(eqs_plain)
    prob_plain = NonlinearProblem(
        sys_plain,
        [v => 0.0, Vs => 5.0, R => 1.0e3, Is => 1.0e-14, Vt => 0.025]
    )
    sol_plain = solve(prob_plain, NewtonRaphson(); maxiters = 1000)
    @test sol.stats.nsteps < sol_plain.stats.nsteps ÷ 4
end

@testset "hierarchical components: limiting composes through namespacing" begin
    function DCDiode(; name, Is = 1.0e-14, Vt = 0.025)
        @variables v i
        ps = @parameters begin
            (Is::Float64 = Is)
            (Vt::Float64 = Vt)
            (vcrit::Float64 = Vt * log(Vt / (sqrt(2) * Is)))
        end
        eqs = [i ~ Is * (exp(limited(v, pnjlim(limitnew, limitold, Vt, vcrit)) / Vt) - 1)]
        return System(eqs, [v, i], ps; name)
    end
    function DCResistor(; name, R = 1.0e3)
        @variables v i
        @parameters R = R
        return System([v ~ i * R], [v, i], [R]; name)
    end
    @named diode = DCDiode()
    @named res = DCResistor()
    @parameters Vs = 5.0
    conn = [res.i ~ diode.i, Vs ~ res.v + diode.v]
    @named circuit = System(conn, [], [Vs]; systems = [diode, res])
    csys = mtkcompile(circuit)
    prob = NonlinearProblem(
        csys, [diode.v => 0.0, diode.i => 0.0, res.v => 0.0, res.i => 0.0]
    )
    @test haskey(prob.kwargs, :postcondition)
    sol = solve(prob, NewtonRaphson(); maxiters = 1000)
    @test SciMLBase.successful_retcode(sol)
    @test abs(sol[diode.v] - 0.6698509496766559) < 1.0e-5
    @test abs(sol[diode.i] - 0.004330149050323345) < 1.0e-8
    @test sol.stats.nsteps < 40
end

# The transient RC-diode circuit used by the stage-limiting testsets below: a capacitor
# charged through a resistor and clamped by a diode, so the state is the junction voltage.
function rc_diode_system(; vcrit = 0.71, limiting = true)
    @variables v(t) = 0.0
    @parameters Is = 1.0e-14 Vt = 0.025 C = 1.0e-6 R = 1.0e3 Vsrc = 5.0
    vd = limiting ? limited(v, pnjlim(limitnew, limitold, Vt, vcrit)) : v
    eqs = [D(v) ~ ((Vsrc - v) / R - Is * (exp(vd / Vt) - 1)) / C]
    @named tsys = System(eqs, t)
    return v, tsys
end

@testset "time-dependent systems strip the operator but record it" begin
    v, tsys = rc_diode_system()
    ctsys = mtkcompile(tsys)
    @test !has_any_limited(ctsys)
    @test getmetadata(ctsys, LimitedCtx, nothing) === nothing
    specs = getmetadata(ctsys, StageLimitedCtx, nothing)
    @test specs !== nothing && length(specs) == 1
    @test isequal(only(specs)[1], ModelingToolkitBase.unwrap(v))
    # the limiter is canonicalized to the toplevel sentinels
    @test occursin("__limitnew_", string(only(specs)[2]))
    oprob = ODEProblem(ctsys, [], (0.0, 1.0e-5))
    du = [0.0]
    oprob.f(du, oprob.u0, oprob.p, 0.0)
    @test du[1] ≈ (5.0 / 1.0e3) / 1.0e-6 rtol = 1.0e-6
end

@testset "stage limiters: the limiter is conjugated onto the stage unknown" begin
    v, tsys = rc_diode_system()
    ctsys = mtkcompile(tsys)
    uv = ModelingToolkitBase.unwrap(v)

    # Mimic `inner_nlsystem`: the stage unknown `z` enters the right-hand side as the
    # physical value `γ₂ z + inner_tmp`, and the stage residual is that rhs minus `z`.
    @parameters g2 tmp
    subrules = Dict(uv => ModelingToolkitBase.unwrap(g2 * v + tmp))
    rhs = substitute(equations(ctsys)[1].rhs, subrules)
    stage = System(
        [0 ~ rhs - v], [v], [parameters(ctsys); g2; tmp]; name = :stage
    )
    stage = attach_stage_limiters(ctsys, complete(stage), subrules)

    specs = getmetadata(stage, LimitedCtx, nothing)
    @test specs !== nothing && length(specs) == 1
    @test isequal(only(specs)[1], uv)

    prob = NonlinearProblem(stage, [v => 0.0, g2 => 0.5, tmp => 0.1])
    @test haskey(prob.kwargs, :postcondition)
    post = prob.kwargs[:postcondition]

    # the corrector limits the physical quantity `0.5 z + 0.1` and writes back the `z`
    # that produces the limited value
    up = [3.0]
    post(up, [0.0], prob.p, nothing)
    @test up[1] ≈ (pnjlim(0.5 * 3.0 + 0.1, 0.5 * 0.0 + 0.1, 0.025, 0.71) - 0.1) / 0.5
    @test 0.5 * up[1] + 0.1 < 0.5 * 3.0 + 0.1

    # limiters are the identity at a fixed point, so converged iterates are untouched
    fixed = [0.9]
    post(fixed, [0.9], prob.p, nothing)
    @test fixed[1] ≈ 0.9

    zero_gain = NonlinearProblem(stage, [v => 0.0, g2 => 0.0, tmp => 0.1])
    unchanged = [3.0]
    zero_gain.kwargs[:postcondition](unchanged, [0.0], zero_gain.p, nothing)
    @test unchanged == [3.0]

    zero_gain_dual = NonlinearProblem(
        stage, [v => 0.0, g2 => ForwardDiff.Dual(0.0, -1.0), tmp => 0.1]
    )
    unchanged_dual = [ForwardDiff.Dual(3.0, 0.0)]
    zero_gain_dual.kwargs[:postcondition](unchanged_dual, [0.0], zero_gain_dual.p, nothing)
    @test SciMLBase.value(unchanged_dual[1]) == 3.0
    @test !isnan(ForwardDiff.partials(unchanged_dual[1], 1))
end

# The single-state stage system for a bounded transient model, built the way
# `inner_nlsystem` would: the physical quantity is `g2 * z + tmp`, the stage unknown is `z`.
function bounded_stage(; xbounds = (0.0, 1.0), limiting = false)
    @variables x(t) = 0.5 [bounds = xbounds]
    @parameters k = 1.0 g2 tmp
    xd = limiting ? limited(x, limitold + (limitnew - limitold) / 2) : x
    @named bsys = System([D(x) ~ -k * xd^2 * (1 - x)], t)
    cbsys = mtkcompile(bsys)
    subrules = Dict(
        ModelingToolkitBase.unwrap(x) => ModelingToolkitBase.unwrap(g2 * x + tmp)
    )
    rhs = substitute(equations(cbsys)[1].rhs, subrules)
    stage = System([0 ~ rhs - x], [x], [parameters(cbsys); g2; tmp]; name = :stage)
    return x, g2, tmp, cbsys, complete(stage), subrules
end

# `generate_ODENLStepData` builds the stage problem with the box explicitly disabled, since
# the stage unknowns are increments rather than states; mirror that here.
function stage_problem(stage, op)
    return NonlinearProblem(stage, op; lb = nothing, ub = nothing)
end

limiter_value(expr, new) = Symbolics.build_function(
    expr, [LIMIT_NEW]; expression = Val{false}
)([new])

@testset "bounds become a clamping limiter of the physical quantity" begin
    x, g2, tmp, cbsys, _, _ = bounded_stage()
    specs = bounds_limiter_specs(cbsys)
    @test length(specs) == 1
    @test isequal(only(specs)[1], ModelingToolkitBase.unwrap(x))
    clamp2 = only(specs)[2]
    @test limiter_value(clamp2, 3.0) == 1.0
    @test limiter_value(clamp2, -3.0) == 0.0
    @test limiter_value(clamp2, 0.5) == 0.5
    # an infinite side contributes no comparison at all
    _, _, _, half, _, _ = bounded_stage(; xbounds = (0.0, Inf))
    clamp1 = only(bounds_limiter_specs(half))[2]
    @test limiter_value(clamp1, 3.0) == 3.0
    @test limiter_value(clamp1, -3.0) == 0.0
    # and a wholly unbounded state contributes no corrector
    _, _, _, none, _, _ = bounded_stage(; xbounds = (-Inf, Inf))
    @test isempty(bounds_limiter_specs(none))
end

@testset "stage limiters: bounds are conjugated into stage coordinates" begin
    x, g2, tmp, cbsys, stage, subrules = bounded_stage()
    # the escape hatch turns the clamp off, but it is not what a user has to reach for
    @test getmetadata(
        attach_stage_limiters(cbsys, stage, subrules; limit_bounds = false),
        LimitedCtx, nothing
    ) === nothing

    stage = attach_stage_limiters(cbsys, stage, subrules)
    specs = getmetadata(stage, LimitedCtx, nothing)
    @test specs !== nothing && length(specs) == 1
    @test isequal(only(specs)[1], ModelingToolkitBase.unwrap(x))

    prob = stage_problem(stage, [x => 0.5, g2 => 0.5, tmp => 0.1])
    post = prob.kwargs[:postcondition]

    # the clamp acts on the physical quantity `0.5 z + 0.1`: z = 6 proposes 3.1, which is
    # projected to the upper bound 1.0, i.e. to the increment (1.0 - 0.1) / 0.5
    up = [6.0]
    post(up, [0.0], prob.p, nothing)
    @test up[1] ≈ 1.8
    @test 0.5 * up[1] + 0.1 ≈ 1.0
    # below the lower bound, symmetrically
    up = [-4.0]
    post(up, [0.0], prob.p, nothing)
    @test 0.5 * up[1] + 0.1 ≈ 0.0
    # and an in-range iterate is left exactly alone
    up = [1.0]
    post(up, [0.0], prob.p, nothing)
    @test up[1] == 1.0
end

@testset "stage limiters: a user limiter and bounds compose as clamp ∘ limiter" begin
    x, g2, tmp, cbsys, stage, subrules = bounded_stage(; limiting = true)
    stage = attach_stage_limiters(cbsys, stage, subrules)
    specs = getmetadata(stage, LimitedCtx, nothing)
    # both correctors are registered against the same stage unknown, in that order
    @test length(specs) == 2
    @test all(s -> isequal(s[1], ModelingToolkitBase.unwrap(x)), specs)

    prob = stage_problem(stage, [x => 0.5, g2 => 0.5, tmp => 0.1])
    post = prob.kwargs[:postcondition]

    # z = 6 proposes the physical value 3.1 against the previous 0.1. The halving limiter
    # takes it to 1.6, the clamp then projects that onto the upper bound 1.0. Applying the
    # two the other way round would give 0.55, so this pins the order.
    up = [6.0]
    post(up, [0.0], prob.p, nothing)
    @test 0.5 * up[1] + 0.1 ≈ 1.0
    # z = 2 proposes 1.1 -> halved to 0.6, which is in range and so survives the clamp;
    # the clamp alone would have produced 1.0.
    up = [2.0]
    post(up, [0.0], prob.p, nothing)
    @test 0.5 * up[1] + 0.1 ≈ 0.6
    # a converged iterate is a fixed point of both
    up = [0.8]
    post(up, [0.8], prob.p, nothing)
    @test up[1] ≈ 0.8
end

@testset "stage limiters: a box that cannot be conjugated is dropped, not an error" begin
    @variables x(t) = 0.5 [bounds = (0.0, 1.0)] y(t) = 0.5
    @parameters g2 tmp1 tmp2
    @named osys = System([D(x) ~ -x^2 * y, D(y) ~ -y^2], t)
    cosys = mtkcompile(osys)
    subrules = Dict(
        ModelingToolkitBase.unwrap(x) => ModelingToolkitBase.unwrap(g2 * x + tmp1),
        ModelingToolkitBase.unwrap(y) => ModelingToolkitBase.unwrap(g2 * y + tmp2)
    )
    # a stage system that has torn `x` away as a nonlinear function of `y`, leaving the box
    # on `x` with no single affine stage unknown to act on
    stage = complete(
        System(
            [0 ~ y - g2 * y^2 - tmp2], [y], [g2, tmp1, tmp2];
            observed = [x ~ y^2], name = :stage
        )
    )
    @test getmetadata(attach_stage_limiters(cosys, stage, subrules), LimitedCtx, nothing) ===
        nothing
end

@testset "explicit `lb`/`ub` of `nothing` suppress the metadata-derived box" begin
    @variables y [bounds = (0.0, 1.0)]
    @parameters a = 2.0
    @mtkcompile nsys = System([0 ~ y^2 - a * y + 0.5])
    derived = NonlinearProblem(nsys, [y => 0.3])
    @test derived.lb == [0.0] && derived.ub == [1.0]
    plain = NonlinearProblem(nsys, [y => 0.3]; lb = nothing, ub = nothing)
    @test plain.lb === nothing && plain.ub === nothing
    @test NonlinearProblem(nsys, [y => 0.3]; lb = [-1.0]).lb == [-1.0]
end

# Build the two-state stage system for `eqs`, the way `inner_nlsystem` would.
function two_state_stage(eqs, x, y, g2, tmp1, tmp2)
    @named bad = System(eqs, t)
    cbad = mtkcompile(bad)
    ux, uy = ModelingToolkitBase.unwrap(x), ModelingToolkitBase.unwrap(y)
    subrules = Dict(
        ux => ModelingToolkitBase.unwrap(g2 * x + tmp1),
        uy => ModelingToolkitBase.unwrap(g2 * y + tmp2)
    )
    rhss = [substitute(eq.rhs, subrules) for eq in equations(cbad)]
    stage = System(
        [0 ~ rhss[1] - x, 0 ~ rhss[2] - y], [x, y],
        [parameters(cbad); g2; tmp1; tmp2]; name = :stage
    )
    return cbad, complete(stage), subrules
end

@testset "stage limiters: quantities that cannot be conjugated are rejected" begin
    @parameters g2 tmp1 tmp2
    @variables x(t) = 1.0 y(t) = 1.0

    # spans two stage unknowns: there is no single iterate entry to correct
    cbad, stage, subrules = two_state_stage(
        [D(x) ~ -limited(x - y, limitnew / 2) - y, D(y) ~ -y - x], x, y, g2, tmp1, tmp2
    )
    err = try
        attach_stage_limiters(cbad, stage, subrules)
    catch e
        e
    end
    @test err isa ArgumentError
    @test occursin("exactly one unknown", sprint(showerror, err))

    # nonlinear in its stage unknown: correcting the quantity is not correcting the unknown
    cbad, stage, subrules = two_state_stage(
        [D(x) ~ -limited(x^2, limitnew / 2) - y, D(y) ~ -y - x], x, y, g2, tmp1, tmp2
    )
    err = try
        attach_stage_limiters(cbad, stage, subrules)
    catch e
        e
    end
    @test err isa ArgumentError
    @test occursin("affine", sprint(showerror, err))
end

# `nlstep = true` needs `generate_ODENLStepData`, which lives in ModelingToolkit.jl; this
# file is also run from the root package's suite, where it is loaded.
if @isdefined(ModelingToolkit)
    @testset "nlstep transient solve limits its stage Newton iterates" begin
        v, tsys = rc_diode_system()
        ctsys = mtkcompile(tsys)
        tspan = (0.0, 1.0e-4)

        prob = ODEProblem(ctsys, [], tspan; nlstep = true)
        nlstep = prob.f.nlstep_data
        @test nlstep !== nothing
        @test haskey(nlstep.nlprob.kwargs, :postcondition)
        # the stage system is still the ODE unknowns: no auxiliary unknown was introduced
        @test length(nlstep.u0perm) == length(unknowns(ctsys))
        @test nlstep.u0perm == [1]
        # and the corrector survives into the stage solver's cache, which is where the
        # implicit stepper drives it from
        stage_cache = init(nlstep.nlprob, NewtonRaphson())
        @test NonlinearSolveBase.get_postcondition(stage_cache) isa
            ModelingToolkitBase.LimitedPostcondition

        alg = ImplicitEuler(
            nlsolve = OrdinaryDiffEqNonlinearSolve.NonlinearSolveAlg()
        )
        sol = solve(prob, alg; dt = 1.0e-6, adaptive = false)
        @test SciMLBase.successful_retcode(sol)

        # limiting damps the stage iteration; it must not move the trajectory, so the
        # unannotated model integrated the same way has to agree
        vp, psys = rc_diode_system(; limiting = false)
        cpsys = mtkcompile(psys)
        @test getmetadata(cpsys, StageLimitedCtx, nothing) === nothing
        prob_plain = ODEProblem(cpsys, [], tspan; nlstep = true)
        @test !haskey(prob_plain.f.nlstep_data.nlprob.kwargs, :postcondition)
        sol_plain = solve(prob_plain, alg; dt = 1.0e-6, adaptive = false)
        @test SciMLBase.successful_retcode(sol_plain)
        @test sol[v, end] ≈ sol_plain[vp, end] rtol = 1.0e-6
    end

    @testset "nlstep rejects limiters it cannot attach" begin
        v, tsys = rc_diode_system()
        ctsys = mtkcompile(tsys)
        # the SCC decomposition splits the problem the corrector is attached to
        @test_throws ArgumentError ODEProblem(
            ctsys, [], (0.0, 1.0e-4); nlstep = true, nlstep_scc = true
        )
        # a `bounds` box, on the other hand, is nobody's request: it must not turn a model
        # that decomposes perfectly well into a construction error
        @variables x(t) = 0.5 [bounds = (0.0, 1.0)]
        @parameters k = 1.0
        @mtkcompile bsys = System([D(x) ~ -k * x^2 * (1 - x)], t)
        sccprob = ODEProblem(
            bsys, [], (0.0, 1.0); nlstep = true, nlstep_scc = true
        )
        @test sccprob.f.nlstep_data !== nothing
    end

    # A nonlinear right-hand side is essential here: `mtkcompile` solves a linear stage
    # system exactly and tears it to zero unknowns, so a linear model has no stage unknown
    # for a box to be attached to in the first place.
    function bounded_ode(; xbounds = (0.0, 1.0))
        @variables x(t) = 0.5 [bounds = xbounds]
        @parameters k = 1.0
        @named bsys = System([D(x) ~ -k * x^2 * (1 - x)], t)
        return x, mtkcompile(bsys)
    end

    @testset "nlstep does not put the state's box on the stage increments" begin
        x, bsys = bounded_ode()
        prob = ODEProblem(bsys, [], (0.0, 1.0); nlstep = true)
        nlprob = prob.f.nlstep_data.nlprob
        # the stage system really does iterate on a variable carrying the metadata
        @test length(unknowns(nlprob.f.sys)) == 1
        @test ModelingToolkitBase.getbounds(only(unknowns(nlprob.f.sys))) == (0.0, 1.0)
        # ... but the box describes `γ₂ z + inner_tmp`, not `z`, so it must not be here
        @test nlprob.lb === nothing
        @test nlprob.ub === nothing
        # which is what keeps the stage problem in the raw coordinates the implicit
        # stepper writes into `nlprob.u0`
        @test !NonlinearSolveBase.needs_bounds_transform(nlprob, NewtonRaphson())
        # the escape hatch is the only way to end up with neither
        noclamp = ODEProblem(
            bsys, [], (0.0, 1.0); nlstep = true, nlstep_limit_bounds = false
        )
        @test !haskey(noclamp.f.nlstep_data.nlprob.kwargs, :postcondition)
    end

    @testset "nlstep delivers the box as a per-stage clamp, automatically" begin
        x, bsys = bounded_ode()
        prob = ODEProblem(bsys, [], (0.0, 1.0); nlstep = true)
        nd = prob.f.nlstep_data
        nlprob = nd.nlprob
        @test nlprob.lb === nothing && nlprob.ub === nothing
        @test !NonlinearSolveBase.needs_bounds_transform(nlprob, NewtonRaphson())
        @test haskey(nlprob.kwargs, :postcondition)
        post = nlprob.kwargs[:postcondition]

        # `a` and `b` of the conjugation are the live stage parameters, so driving them the
        # way the stepper does moves the box the corrector enforces on the increment
        nd.set_γ_c(nlprob, (1.0, 0.5, 1.0, 0.0))
        nd.set_inner_tmp(nlprob, [0.1])
        up = [6.0]
        post(up, [0.0], nlprob.p, nothing)
        @test 0.5 * up[1] + 0.1 ≈ 1.0
        @test up[1] ≈ 1.8

        nd.set_γ_c(nlprob, (1.0, 0.25, 1.0, 0.0))
        nd.set_inner_tmp(nlprob, [-0.5])
        up = [8.0]
        post(up, [0.0], nlprob.p, nothing)
        @test 0.25 * up[1] - 0.5 ≈ 1.0
        @test up[1] ≈ 6.0
        up = [-6.0]
        post(up, [0.0], nlprob.p, nothing)
        @test 0.25 * up[1] - 0.5 ≈ 0.0

        alg = ImplicitEuler(nlsolve = OrdinaryDiffEqNonlinearSolve.NonlinearSolveAlg())
        sol = solve(prob, alg; dt = 0.05, adaptive = false)
        @test SciMLBase.successful_retcode(sol)
        # clamping intermediate iterates of a solve whose stage solutions are inside the
        # box changes how the step is found, not what it is
        _, psys = bounded_ode(; xbounds = (-Inf, Inf))
        prob_plain = ODEProblem(psys, [], (0.0, 1.0); nlstep = true)
        @test !haskey(prob_plain.f.nlstep_data.nlprob.kwargs, :postcondition)
        sol_plain = solve(prob_plain, alg; dt = 0.05, adaptive = false)
        @test SciMLBase.successful_retcode(sol_plain)
        # the two stage iterations take different paths to the same root, so they agree to
        # the stage solver's tolerance rather than to machine precision
        @test sol[x, end] ≈ sol_plain[unknowns(psys)[1], end] rtol = 1.0e-6
    end
end

@testset "guards" begin
    @variables x y
    # un-lowered limited nodes are rejected at NonlinearFunction construction
    @named gsys = System([0 ~ limited(x, limitnew) - 1])
    csys = complete(gsys)
    @test_throws ArgumentError NonlinearFunction(csys)
    # limiter referencing other unknowns is rejected at problem construction
    @named bsys = System([0 ~ limited(x, limitnew + y) - 1, 0 ~ y^2 + x - 3])
    sys2 = mtkcompile(bsys)
    err = try
        NonlinearProblem(sys2, [x => 1.0, y => 1.0])
        nothing
    catch e
        e
    end
    @test err isa ArgumentError
    @test occursin("unknowns", sprint(showerror, err))
end

@testset "has_any_limited finds a node among array equations" begin
    @variables v(t)[1:3]
    @named plain = System([D(v[i]) ~ -v[i] for i in 1:3], t)
    @test !has_any_limited(complete(plain))
    @named sys = System([D(v[1]) ~ -v[1], D(v[2]) ~ -limited(v[2], 2.0), D(v[3]) ~ -v[3]], t)
    @test has_any_limited(complete(sys))
end

@testset "has_any_limited finds a node on an equation lhs" begin
    @variables x
    @named sys = System([limited(x, 2.0) ~ 1])
    @test has_any_limited(sys)
end

@testset "has_any_limited finds a node in a subsystem of an unflattened parent" begin
    @variables x
    @named child = System([0 ~ limited(x, 2.0) - 1])
    @named parent = System(Equation[]; systems = [child])
    @test has_any_limited(parent)
end

@testset "time-dependent initialization applies recorded limiters" begin
    Is_val, Vt_val, R_val, Vs_val = 1.0e-14, 0.02585, 1.0e3, 5.0
    Vc_val = Vt_val * log(Vt_val / (sqrt(2) * Is_val))
    diode_res(v, vd, Vs, R, Is, Vt) = (Vs - v) / R - Is * (exp(vd / Vt) - 1)

    @testset "steady-state initialization of diode ODE" begin
        @variables v(t)
        @parameters Is = Is_val Vt = Vt_val R = R_val Vs = Vs_val vcrit = Vc_val
        @mtkcompile s_plain = System(
            [D(v) ~ diode_res(v, v, Vs, R, Is, Vt)], t;
            initialization_eqs = [D(v) ~ 0], guesses = [v => 0.0]
        )
        @mtkcompile s_lim = System(
            [
                D(v) ~ diode_res(
                    v, limited(v, pnjlim(limitnew, limitold, Vt, vcrit)), Vs, R, Is, Vt
                ),
            ], t;
            initialization_eqs = [D(v) ~ 0], guesses = [v => 0.0]
        )
        oprob_plain = ODEProblem(s_plain, [], (0.0, 1.0))
        oprob_lim = ODEProblem(s_lim, [], (0.0, 1.0))
        ip_plain = oprob_plain.f.initialization_data.initializeprob
        ip_lim = oprob_lim.f.initialization_data.initializeprob

        @test !haskey(ip_plain.kwargs, :postcondition)
        @test haskey(ip_lim.kwargs, :postcondition)

        sol_plain = solve(ip_plain, NewtonRaphson(); maxiters = 1000)
        sol_lim = solve(ip_lim, NewtonRaphson(); maxiters = 1000)
        @test SciMLBase.successful_retcode(sol_plain)
        @test SciMLBase.successful_retcode(sol_lim)
        @test sol_lim[v] ≈ sol_plain[v] rtol = 1.0e-8
        @test sol_lim.stats.nsteps < sol_plain.stats.nsteps ÷ 4

        ode_sol = solve(oprob_lim, ImplicitEuler())
        @test SciMLBase.successful_retcode(ode_sol)
        @test ode_sol[v, 1] ≈ sol_lim[v] rtol = 1.0e-6
    end

    @testset "explicit initial condition leaves initialization untouched" begin
        _, tsys = rc_diode_system()
        ctsys = mtkcompile(tsys)
        oprob = ODEProblem(ctsys, [], (0.0, 1.0e-5))
        ip = oprob.f.initialization_data.initializeprob
        @test !haskey(ip.kwargs, :postcondition)
    end

    @testset "algebraic DAE initialization applies limiter" begin
        @variables x(t) v(t)
        @parameters Is = Is_val Vt = Vt_val R = R_val Vs = Vs_val vcrit = Vc_val
        @mtkcompile sys_plain = System(
            [D(x) ~ -x, 0 ~ diode_res(v, v, Vs, R, Is, Vt)], t;
            guesses = [v => 0.0]
        )
        @mtkcompile sys_lim = System(
            [
                D(x) ~ -x,
                0 ~ diode_res(
                    v, limited(v, pnjlim(limitnew, limitold, Vt, vcrit)), Vs, R, Is, Vt
                ),
            ], t;
            guesses = [v => 0.0]
        )
        ip_plain = ODEProblem(sys_plain, [x => 1.0], (0.0, 1.0)).f.initialization_data.initializeprob
        ip_lim = ODEProblem(sys_lim, [x => 1.0], (0.0, 1.0)).f.initialization_data.initializeprob
        @test !haskey(ip_plain.kwargs, :postcondition)
        @test haskey(ip_lim.kwargs, :postcondition)
        sol_plain = solve(ip_plain, NewtonRaphson(); maxiters = 1000)
        sol_lim = solve(ip_lim, NewtonRaphson(); maxiters = 1000)
        @test SciMLBase.successful_retcode(sol_lim)
        @test sol_lim[v] ≈ sol_plain[v] rtol = 1.0e-8
        @test sol_lim.stats.nsteps < sol_plain.stats.nsteps ÷ 4
    end

    @testset "hierarchical component with observed voltage and bound parameter" begin
        function TransDiode(; name, Is = Is_val, Vt = Vt_val)
            @variables v(t) i(t)
            ps = @parameters begin
                (Is::Float64 = Is)
                (Vt::Float64 = Vt)
                (vcrit::Float64 = Vt * log(Vt / (sqrt(2) * Is)))
            end
            eqs = [
                i ~ Is * (exp(limited(v, pnjlim(limitnew, limitold, Vt, vcrit)) / Vt) - 1),
            ]
            return System(eqs, t, [v, i], ps; name)
        end
        function TransResistor(; name, R = R_val)
            @variables v(t) i(t)
            @parameters R = R
            return System([v ~ i * R], t, [v, i], [R]; name)
        end
        @named diode = TransDiode()
        @named res = TransResistor()
        @variables x(t)
        @parameters Vs = Vs_val
        # `diode.v` is eliminated into `observed` as the affine expression `Vs - res.v`
        # when `res.v` survives as the unknown, exercising observed resolution + conjugation.
        @named circuit = System(
            [D(x) ~ -x, res.i ~ diode.i, Vs ~ res.v + diode.v], t, [x], [Vs];
            systems = [diode, res],
            guesses = [diode.v => 0.0, res.v => Vs_val, res.i => 0.0, diode.i => 0.0]
        )
        csys = mtkcompile(circuit)
        ip = ODEProblem(csys, [x => 1.0], (0.0, 1.0)).f.initialization_data.initializeprob
        @test haskey(ip.kwargs, :postcondition)
        sol = solve(ip, NewtonRaphson(); maxiters = 1000)
        @test SciMLBase.successful_retcode(sol)
        vd = sol[diode.v]
        @test diode_res(vd, vd, Vs_val, R_val, Is_val, Vt_val) ≈ 0.0 atol = 1.0e-9
        @test sol.stats.nsteps < 40
    end

    @testset "multi-unknown actual triggers PCNR augmentation in initialization" begin
        @variables x(t) v1(t) v2(t)
        @parameters Is = Is_val Vt = Vt_val R = R_val Vs = Vs_val vcrit = Vc_val
        for use_guesses in (true, false)
            gs = use_guesses ? [v1 => 0.0, v2 => 0.0] : []
            @mtkcompile sys_lim = System(
                [
                    D(x) ~ -x,
                    0 ~ (Vs - v1) / R -
                        Is * (
                        exp(limited(v1 - v2, pnjlim(limitnew, limitold, Vt, vcrit)) / Vt) - 1
                    ),
                    0 ~ v2 + 0.1 * v2^3 - 0.1 * v1,
                ], t;
                guesses = gs
            )
            oprob = ODEProblem(sys_lim, [x => 1.0], (0.0, 1.0))
            ip = oprob.f.initialization_data.initializeprob
            @test haskey(ip.kwargs, :postcondition)
            @test any(u -> occursin("limited_1", string(u)), string.(unknowns(ip.f.sys)))
            aux = only(filter(u -> occursin("limited_1", string(u)), unknowns(ip.f.sys)))
            u0_orig = copy(oprob.u0)
            sol = solve(ip, NewtonRaphson(); maxiters = 1000)
            @test SciMLBase.successful_retcode(sol)
            sv2 = sol[v2]
            sv1 = sol[aux] + sv2
            @test (Vs_val - sv1) / R_val - Is_val * (exp((sv1 - sv2) / Vt_val) - 1) ≈ 0.0 atol = 1.0e-8
            @test sv2 + 0.1 * sv2^3 - 0.1 * sv1 ≈ 0.0 atol = 1.0e-8
            use_guesses && @test sol.stats.nsteps < 40

            oprob2 = remake(oprob; p = [Vs => 6.0])
            ip2 = oprob2.f.initialization_data.initializeprob
            @test haskey(ip2.kwargs, :postcondition)
            sol2 = solve(ip2, NewtonRaphson(); maxiters = 1000)
            @test SciMLBase.successful_retcode(sol2)
            aux2 = only(filter(u -> occursin("limited_1", string(u)), unknowns(ip2.f.sys)))
            sv2_2 = sol2[v2]
            sv1_2 = sol2[aux2] + sv2_2
            @test (6.0 - sv1_2) / R_val - Is_val * (exp((sv1_2 - sv2_2) / Vt_val) - 1) ≈ 0.0 atol = 1.0e-8
            @test sv2_2 + 0.1 * sv2_2^3 - 0.1 * sv1_2 ≈ 0.0 atol = 1.0e-8
            @test sol2.stats.nsteps < 40

            oprob_fresh = ODEProblem(sys_lim, [x => 1.0, Vs => 6.0], (0.0, 1.0))
            sol_fresh = solve(
                oprob_fresh.f.initialization_data.initializeprob,
                NewtonRaphson(); maxiters = 1000
            )
            @test SciMLBase.successful_retcode(sol_fresh)
            @test sol2[v2] ≈ sol_fresh[v2] rtol = 1.0e-8

            @test oprob.u0 == u0_orig
            sol_repeat = solve(ip, NewtonRaphson(); maxiters = 1000)
            @test SciMLBase.successful_retcode(sol_repeat)
            @test sol_repeat[v2] ≈ sv2 rtol = 1.0e-10
        end
    end

    @testset "out-of-place InitializationProblem and remake" begin
        @variables v(t)
        @parameters Is = Is_val Vt = Vt_val R = R_val Vs = Vs_val vcrit = Vc_val
        @mtkcompile s_lim = System(
            [
                D(v) ~ diode_res(
                    v, limited(v, pnjlim(limitnew, limitold, Vt, vcrit)), Vs, R, Is, Vt
                ),
            ], t;
            initialization_eqs = [D(v) ~ 0], guesses = [v => 0.0]
        )
        ip = ModelingToolkitBase.InitializationProblem{false}(s_lim, 0.0, [])
        @test !SciMLBase.isinplace(ip)
        @test haskey(ip.kwargs, :postcondition)
        sol = solve(ip, NewtonRaphson(); maxiters = 1000)
        @test SciMLBase.successful_retcode(sol)
        @test sol.stats.nsteps < 40

        oprob = ODEProblem(s_lim, [], (0.0, 1.0))
        oprob2 = remake(oprob; p = [Vs => 6.0])
        ip2 = oprob2.f.initialization_data.initializeprob
        @test haskey(ip2.kwargs, :postcondition)
        sol2 = solve(ip2, NewtonRaphson(); maxiters = 1000)
        @test SciMLBase.successful_retcode(sol2)
        @test sol2[v] > sol[v]
        @test sol2.stats.nsteps < 40
    end

    @testset "underdetermined initialization NLLS carries postcondition" begin
        @variables v(t) w(t)
        @parameters Is = Is_val Vt = Vt_val R = R_val Vs = Vs_val vcrit = Vc_val
        @mtkcompile s_lim = System(
            [
                D(v) ~ diode_res(
                    v, limited(v, pnjlim(limitnew, limitold, Vt, vcrit)), Vs, R, Is, Vt
                ),
                D(w) ~ -w,
            ], t;
            initialization_eqs = [D(v) ~ 0], guesses = [v => 0.0, w => 1.0]
        )
        oprob = ODEProblem(s_lim, [], (0.0, 1.0); fully_determined = false)
        ip = oprob.f.initialization_data.initializeprob
        @test ip isa SciMLBase.NonlinearLeastSquaresProblem
        @test haskey(ip.kwargs, :postcondition)
        sol = solve(ip, GaussNewton(); maxiters = 1000)
        @test SciMLBase.successful_retcode(sol)
        @test sol.stats.nsteps < 40
    end

    if @isdefined(ModelingToolkit)
        @testset "multi-SCC initialization attaches postcondition only to limited blocks" begin
            @variables x(t) a(t) b(t)
            @parameters Is = Is_val Vt = Vt_val R = R_val Vs = Vs_val vcrit = Vc_val
            @mtkcompile sys_scc = System(
                [
                    D(x) ~ -x,
                    0 ~ diode_res(
                        a, limited(a, pnjlim(limitnew, limitold, Vt, vcrit)), Vs, R, Is, Vt
                    ),
                    0 ~ b^2 - a - 1,
                ], t;
                guesses = [a => 0.0, b => 1.0]
            )
            ip = ModelingToolkit.InitializationProblem(sys_scc, 0.0, [x => 1.0])
            @test ip isa SciMLBase.SCCNonlinearProblem
            @test length(ip.probs) == 2
            npost = count(p -> haskey(p.kwargs, :postcondition), ip.probs)
            @test npost == 1
            sol = solve(ip; maxiters = 1000)
            @test SciMLBase.successful_retcode(sol)
            @test sol[b]^2 ≈ sol[a] + 1 rtol = 1.0e-8
        end
    end
end

@testset "initialization limiter regressions" begin
    L = max(limitold - 0.25, min(limitold + 0.25, limitnew))
    @variables v(t)
    @testset "least-squares objective" begin
        for target in (1.0, 1.01)
            values = Float64[]
            for use_limiter in (false, true)
                q = use_limiter ? limited(v^2, L) : v^2
                @mtkcompile sys = System(
                    [D(v) ~ sin(q)], t;
                    initialization_eqs = [exp(v^2) ~ exp(1.0), v^3 ~ target],
                    guesses = [v => 1.0]
                )
                prob = ModelingToolkitBase.InitializationProblem(sys, 0.0, []; fully_determined = false)
                sol = solve(prob, GaussNewton(); abstol = 1.0e-12, reltol = 1.0e-12)
                @test SciMLBase.successful_retcode(sol)
                x = sol[v]
                gradient = 4x * exp(x^2) * (exp(x^2) - exp(1.0)) + 6x^2 * (x^3 - target)
                @test abs(gradient) < 1.0e-8
                push!(values, (exp(x^2) - exp(1.0))^2 + (x^3 - target)^2)
            end
            @test values[1] ≈ values[2] atol = 1.0e-12
        end
        if @isdefined(ModelingToolkit)
            @variables w(t) z(t)
            sol_vs = Float64[]
            sol_fs = Float64[]
            for use_limiter in (false, true)
                q = use_limiter ? limited(v^2, L) : v^2
                @mtkcompile sys_s = System(
                    [D(v) ~ sin(q), D(w) ~ -w, D(z) ~ -z], t;
                    initialization_eqs = [exp(v^2) ~ exp(1.0), v^3 ~ 1.01, w^2 + z^2 ~ 5.0],
                    guesses = [v => 1.0, w => 1.0, z => 2.0]
                )
                prob_s = ModelingToolkitBase.InitializationProblem(
                    sys_s, 0.0, []; fully_determined = false
                )
                @test prob_s isa SciMLBase.NonlinearLeastSquaresProblem
                @test !any(u -> occursin("limited_", string(u)), string.(unknowns(prob_s.f.sys)))
                sol_s = solve(prob_s, LevenbergMarquardt(); abstol = 1.0e-12, reltol = 1.0e-12)
                @test SciMLBase.successful_retcode(sol_s)
                x = sol_s[v]
                gradient = 4x * exp(x^2) * (exp(x^2) - exp(1.0)) + 6x^2 * (x^3 - 1.01)
                @test abs(gradient) < 1.0e-8
                push!(sol_vs, x)
                push!(sol_fs, (exp(x^2) - exp(1.0))^2 + (x^3 - 1.01)^2)
            end
            @test sol_vs[1] ≈ sol_vs[2] atol = 1.0e-10
            @test sol_fs[1] ≈ sol_fs[2] atol = 1.0e-12
        end
    end
    @testset "explicit corrector retains state layout" begin
        @mtkcompile sys = System(
            [D(v) ~ sin(limited(v^2, L)) + v^3 - 2], t;
            initialization_eqs = [D(v) ~ 0], guesses = [v => 1.0]
        )
        calls = Ref(0)
        function correct!(up, old, p, cache)
            calls[] += 1
            for i in eachindex(up, old)
                up[i] = max(old[i] - 0.25, min(old[i] + 0.25, up[i]))
            end
            return nothing
        end
        prob = ModelingToolkitBase.InitializationProblem(sys, 0.0, []; use_scc = false, postcondition = correct!)
        sol = solve(prob, NewtonRaphson())
        @test SciMLBase.successful_retcode(sol)
        @test calls[] > 0
        @test sol[v] ≈ 1.0382046846370843
        @test !any(u -> occursin("limited_", string(u)), string.(unknowns(prob.f.sys)))
        generated = ModelingToolkitBase.InitializationProblem(sys, 0.0, []; use_scc = false)
        @test haskey(generated.kwargs, :postcondition)
        @test length(prob.u0) < length(generated.u0)
    end
    @testset "zero runtime affine gain" begin
        @variables x(t)
        @parameters k
        @mtkcompile sys = System(
            [D(x) ~ 4 - x^2 - sin(limited(v - k * x, L)), D(v) ~ -v], t;
            initialization_eqs = [D(x) ~ 0, v ~ x], guesses = [x => 1.0, v => 1.0]
        )
        control = ODEProblem(sys, [k => 0.5], (0.0, 0.1))
        for prob in (control, ODEProblem(sys, [k => 1.0], (0.0, 0.1)), remake(control; p = [k => 1.0]))
            ip = prob.f.initialization_data.initializeprob
            sol = solve(ip, NewtonRaphson())
            @test SciMLBase.successful_retcode(sol)
            proposal = copy(sol.u)
            ip.kwargs[:postcondition](proposal, sol.u, ip.p, nothing)
            @test proposal ≈ sol.u
            osol = solve(prob, ImplicitEuler(); dt = 0.01, adaptive = false)
            @test SciMLBase.successful_retcode(osol)
            @test osol[v, 1] ≈ sol[v] rtol = 1.0e-6
        end
        for iip in (true, false)
            f_init = a -> begin
                ip_ad = ModelingToolkitBase.InitializationProblem{iip}(
                    sys, 0.0, [k => a]; use_scc = false
                )
                sol_ad = solve(ip_ad, NewtonRaphson(); abstol = 1.0e-12, reltol = 1.0e-12)
                @test SciMLBase.successful_retcode(sol_ad)
                sol_ad[v]
            end
            @test f_init(1.0) ≈ 2.0 rtol = 1.0e-8
            @test ForwardDiff.derivative(f_init, 1.0) ≈ 0.5 rtol = 1.0e-5
            @test isfinite(ForwardDiff.derivative(f_init, 0.5))
        end
        for use_remake in (false, true)
            f_ode = a -> begin
                op_ad = use_remake ? remake(control; p = [k => a]) :
                    ODEProblem(sys, [k => a], (0.0, 0.1))
                sol_ad = solve(
                    op_ad, ImplicitEuler(); dt = 0.01, adaptive = false,
                    abstol = 1.0e-12, reltol = 1.0e-12
                )
                @test SciMLBase.successful_retcode(sol_ad)
                @test SciMLBase.value(sol_ad[v, 1]) ≈ 2.0 rtol = 1.0e-6
                sol_ad[v, 1]
            end
            @test ForwardDiff.derivative(f_ode, 1.0) ≈ 0.5 rtol = 1.0e-4
        end
    end
    @testset "bound parameter in non-affine limited quantity" begin
        @variables v(t)
        @parameters a = 2.0 b = 2a
        L = max(limitold - a, min(limitold + a, limitnew))
        @mtkcompile s = System(
            [D(v) ~ 16 - limited(b * v^2, L)], t;
            initialization_eqs = [D(v) ~ 0], guesses = [v => 1.0]
        )
        prob = ODEProblem(s, [], (0.0, 0.1))
        ip = prob.f.initialization_data.initializeprob
        @test getmetadata(ip.f.sys, LimitedCtx, nothing) !== nothing
        sol = ip isa SciMLBase.SCCNonlinearProblem ? solve(ip) : solve(ip, NewtonRaphson())
        @test SciMLBase.successful_retcode(sol)
        @test sol[v] ≈ 2.0 rtol = 1.0e-8

        prob2 = remake(prob; p = [a => 4.0])
        ip2 = prob2.f.initialization_data.initializeprob
        @test getmetadata(ip2.f.sys, LimitedCtx, nothing) !== nothing
        sol2 = ip2 isa SciMLBase.SCCNonlinearProblem ? solve(ip2) :
            solve(ip2, NewtonRaphson())
        @test SciMLBase.successful_retcode(sol2)
        @test sol2[v] ≈ sqrt(2.0) rtol = 1.0e-8

        @mtkcompile s_c = System(
            [D(v) ~ 16 - limited(b * v^2, L) - v], t;
            initialization_eqs = [D(v) ~ 0], guesses = [v => 1.0]
        )
        prob_c = ODEProblem(s_c, [], (0.0, 0.1))
        ip_c = prob_c.f.initialization_data.initializeprob
        @test ip_c isa SciMLBase.NonlinearProblem
        @test haskey(ip_c.kwargs, :postcondition)
        @test any(u -> occursin("limited_1", string(u)), string.(unknowns(ip_c.f.sys)))
        sol_c = solve(ip_c, NewtonRaphson())
        @test SciMLBase.successful_retcode(sol_c)
        @test 4 * sol_c[v]^2 + sol_c[v] ≈ 16 rtol = 1.0e-8

        prob_c2 = remake(prob_c; p = [a => 4.0])
        ip_c2 = prob_c2.f.initialization_data.initializeprob
        @test haskey(ip_c2.kwargs, :postcondition)
        sol_c2 = solve(ip_c2, NewtonRaphson())
        @test SciMLBase.successful_retcode(sol_c2)
        @test 8 * sol_c2[v]^2 + sol_c2[v] ≈ 16 rtol = 1.0e-8
    end
    @testset "mixed affine and non-affine least-squares initialization" begin
        @variables v(t)
        L = max(limitold - 0.25, min(limitold + 0.25, limitnew))
        @mtkcompile sys_mixed = System(
            [D(v) ~ sin(limited(v^2, L)) + limited(v, L) - sin(1.0) - 1.0], t;
            initialization_eqs = [D(v) ~ 0, v^3 ~ 1.0],
            guesses = [v => 1.0]
        )
        @mtkcompile sys_plain = System(
            [D(v) ~ sin(v^2) + v - sin(1.0) - 1.0], t;
            initialization_eqs = [D(v) ~ 0, v^3 ~ 1.0],
            guesses = [v => 1.0]
        )
        @variables vn
        @named raw_standalone = System(
            [
                0 ~ sin(limited(vn^2, L)) + limited(vn, L) - sin(1.0) - 1.0,
                0 ~ vn^3 - 1.0,
            ]
        )
        sys_standalone = mtkcompile(raw_standalone; fully_determined = false)
        prob_standalone = NonlinearLeastSquaresProblem(sys_standalone, [vn => 1.0])
        ip_mixed = ModelingToolkitBase.InitializationProblem(
            sys_mixed, 0.0, []; fully_determined = false
        )
        ip_plain = ModelingToolkitBase.InitializationProblem(
            sys_plain, 0.0, []; fully_determined = false
        )
        @test ip_mixed isa SciMLBase.NonlinearLeastSquaresProblem
        @test haskey(ip_mixed.kwargs, :postcondition)
        @test count(u -> occursin("limited_", string(u)), string.(unknowns(ip_mixed.f.sys))) == 2
        expected_extra = @isdefined(ModelingToolkit) ? 0 : 1
        @test length(unknowns(ip_mixed.f.sys)) == length(unknowns(prob_standalone.f.sys)) + expected_extra
        sol_mixed = solve(ip_mixed, GaussNewton(); abstol = 1.0e-12, reltol = 1.0e-12)
        sol_plain = solve(ip_plain, GaussNewton(); abstol = 1.0e-12, reltol = 1.0e-12)
        sol_standalone = solve(prob_standalone, GaussNewton(); abstol = 1.0e-12, reltol = 1.0e-12)
        @test SciMLBase.successful_retcode(sol_mixed)
        @test SciMLBase.successful_retcode(sol_plain)
        @test SciMLBase.successful_retcode(sol_standalone)
        @test sol_mixed[v] ≈ 1.0 atol = 1.0e-8
        @test sol_mixed[v] ≈ sol_plain[v] atol = 1.0e-8
        @test sol_mixed[v] ≈ sol_standalone[vn] atol = 1.0e-8
    end
    @testset "expression = Val{true} rejected for NLLS with generated limiters" begin
        @variables x
        @parameters p = 1.0
        @named raw_nlls = System(
            [
                0 ~ limited(x^2, max(limitold - p, min(limitold + p, limitnew))) - 1,
                0 ~ x - 1,
            ]
        )
        s_nlls = mtkcompile(raw_nlls; fully_determined = false)
        @test_throws ArgumentError NonlinearLeastSquaresProblem(
            s_nlls, [x => 0.5]; expression = Val{true}
        )
    end
    @testset "standalone HomotopyProblem attaches limited postcondition" begin
        @variables x
        L = max(limitold - 0.5, min(limitold + 0.5, limitnew))
        @mtkcompile s_h = System([0 ~ homotopy(limited(x, L)^2 - 2, x - 1.4)])
        hprob = SciMLBase.HomotopyProblem(s_h, [x => 1.0])
        @test haskey(hprob.kwargs, :postcondition)
        sol = solve(hprob; abstol = 1.0e-10, reltol = 1.0e-10)
        @test SciMLBase.successful_retcode(sol)
        @test sol[x] ≈ sqrt(2) atol = 1.0e-6
    end
    if @isdefined(ModelingToolkit)
        @testset "SCCNonlinearProblem rejects limiter referencing another unknown" begin
            @variables x y
            @mtkcompile s_bad = System([0 ~ limited(x, limitnew + y) - 1, 0 ~ y^2 - 2])
            err = try
                SCCNonlinearProblem(s_bad, [x => 1.0, y => 1.0])
                nothing
            catch e
                e
            end
            @test err isa ArgumentError
            @test occursin("unknowns", sprint(showerror, err))
            @test occursin("y", sprint(showerror, err))
        end
        @testset "explicit postcondition overrides SCC splitting in multi-block initialization" begin
            @variables x(t) a(t) b(t)
            @mtkcompile sys_scc = System(
                [D(x) ~ -x, 0 ~ limited(a, L)^2 - 2, 0 ~ b^2 - a], t;
                guesses = [a => 1.5, b => 1.2]
            )
            for use_scc in (true, false)
                calls = Ref(0)
                widths = Int[]
                function correct!(up, old, p, cache)
                    calls[] += 1
                    push!(widths, length(up))
                    for i in eachindex(up, old)
                        up[i] = max(old[i] - 0.25, min(old[i] + 0.25, up[i]))
                    end
                    return nothing
                end
                prob = ModelingToolkit.InitializationProblem(
                    sys_scc, 0.0, [x => 1.0]; use_scc, postcondition = correct!
                )
                @test !(prob isa SciMLBase.SCCNonlinearProblem)
                @test prob.kwargs[:postcondition] === correct!
                sol = solve(prob, NewtonRaphson(); abstol = 1.0e-12, reltol = 1.0e-12)
                @test SciMLBase.successful_retcode(sol)
                @test calls[] > 0
                @test all(==(2), widths)
                @test sol[a] ≈ sqrt(2) atol = 1.0e-8
                @test sol[b] ≈ sqrt(sqrt(2)) atol = 1.0e-8
            end
        end
        @testset "SCCNonlinearProblem preserves repeated limiter composition order" begin
            @variables a b
            @parameters c = 1.0
            L1 = limitold + (limitnew - limitold) / 2
            L2 = max(0.0, min(c, limitnew))
            @mtkcompile s_comp = System([0 ~ a^2 - 0.5, 0 ~ b^2 - a], [a, b], [c])
            ua = ModelingToolkitBase.unwrap(a)
            s_comp = ModelingToolkitBase.setmetadata(
                s_comp, LimitedCtx,
                Pair{ModelingToolkitBase.SymbolicT, ModelingToolkitBase.SymbolicT}[
                    ua => ModelingToolkitBase.unwrap(L1),
                    ua => ModelingToolkitBase.unwrap(L2),
                ]
            )
            prob = SCCNonlinearProblem(s_comp, [a => 0.5, b => 0.5])
            @test prob isa SciMLBase.SCCNonlinearProblem
            @test length(prob.probs) == 2
            post = prob.probs[1].kwargs[:postcondition]
            # Proposing 1.6 from 0.0: L1 halves to 0.8 then L2 clamps to [0, 1] -> 0.8.
            # Applying L2 then L1 would yield 0.5, pinning the composition order.
            up = [1.6]
            post(up, [0.0], prob.probs[1].p, nothing)
            @test up[1] ≈ 0.8
            up = [6.0]
            post(up, [0.0], prob.probs[1].p, nothing)
            @test up[1] ≈ 1.0
            sol = solve(prob; abstol = 1.0e-10, reltol = 1.0e-10)
            @test SciMLBase.successful_retcode(sol)
            @test sol[a] ≈ sqrt(0.5) atol = 1.0e-8
            prob2 = remake(prob; p = [c => 2.0])
            sol2 = solve(prob2; abstol = 1.0e-10, reltol = 1.0e-10)
            @test SciMLBase.successful_retcode(sol2)
            @test sol2[a] ≈ sqrt(0.5) atol = 1.0e-8
        end
    end
    @testset "first-pass limiter regressions" begin
        if @isdefined(ModelingToolkit)
            @testset "guess propagation follows eliminated variables" begin
                @variables x(t) v1(t) v2(t)
                @mtkcompile s_gp = System(
                    [D(x) ~ -x, 0 ~ 5 - limited(v1^2 + v2^2, L), 0 ~ v1 - 2 * v2], t;
                    guesses = [v1 => 2.0]
                )
                prob = ODEProblem(
                    s_gp, [x => 1.0], (0.0, 0.1);
                    missing_guess_value = ModelingToolkitBase.MissingGuessValue.Error()
                )
                ip = prob.f.initialization_data.initializeprob
                sol = solve(ip, NewtonRaphson())
                @test SciMLBase.successful_retcode(sol)
                @test sol[v1] ≈ 2.0 rtol = 1.0e-8
                aux = only(filter(u -> occursin("limited_1", string(u)), unknowns(ip.f.sys)))
                @test sol[aux] ≈ 5.0 rtol = 1.0e-8
            end
            @testset "uninitialized state is not pulled into PCNR augmentation" begin
                @variables y(t) v(t)
                @mtkcompile s_uninit = System(
                    [D(y) ~ limited(v^2 + y, L) - y, D(v) ~ -v], t;
                    initialization_eqs = [v^2 ~ 1.0],
                    guesses = [v => 1.0]
                )
                @test_throws ModelingToolkitBase.IncompleteInitializationError ODEProblem(
                    s_uninit, [], (0.0, 0.1); allow_incomplete = false
                )
                ip_inc = ModelingToolkitBase.InitializationProblem(
                    s_uninit, 0.0, [y => 0.0]; allow_incomplete = true, algebraic_only = true
                )
                @test !any(u -> occursin("limited_", string(u)), string.(unknowns(ip_inc.f.sys)))
                @test SciMLBase.successful_retcode(solve(ip_inc, NewtonRaphson()))
            end
        end
        @testset "eval_expression and eval_module are honored for limited problems" begin
            @variables x
            @parameters p = 0.5
            @mtkcompile s_nl = System([0 ~ limited(x^2, max(limitold - p, min(limitold + p, limitnew))) - 1])
            @named raw_ls = System([0 ~ limited(x^2, max(limitold - p, min(limitold + p, limitnew))) - 1, 0 ~ x - 1])
            s_ls = mtkcompile(raw_ls; fully_determined = false)
            mod = @eval module $(gensym(:TestLimitedEvalMod))
            using ModelingToolkitBase
            end
            pnl = NonlinearProblem(s_nl, [x => 0.5]; eval_expression = true, eval_module = mod)
            pls = NonlinearLeastSquaresProblem(s_ls, [x => 0.5]; eval_expression = true, eval_module = mod)
            @test !(pnl.kwargs[:postcondition].fn isa ModelingToolkitBase.RuntimeGeneratedFunctions.RuntimeGeneratedFunction)
            @test !(pls.kwargs[:postcondition].fn isa ModelingToolkitBase.RuntimeGeneratedFunctions.RuntimeGeneratedFunction)
            @test Base.parentmodule(pnl.kwargs[:postcondition].fn) === mod
            @test Base.parentmodule(pls.kwargs[:postcondition].fn) === mod
        end
        @testset "ReconstructInitializeprob honors missing_guess_value for auxiliaries" begin
            @variables x(t) v1(t) v2(t)
            @parameters Vs = 5.0
            @mtkcompile s_mg = System(
                [D(x) ~ -x, 0 ~ Vs - limited(v1^2 + v2^2, L) - v1, 0 ~ v2 - 0.5 * v1], t
            )
            for (use_scc, expect_const) in ((true, false), (false, true)),
                    mg in (
                        ModelingToolkitBase.MissingGuessValue.Constant(0.25),
                        ModelingToolkitBase.MissingGuessValue.Random(MersenneTwister(42)),
                    )
                oprob = ODEProblem(
                    s_mg, [x => 1.0], (0.0, 0.1); missing_guess_value = mg, use_scc
                )
                u0_orig = copy(oprob.u0)
                ip = oprob.f.initialization_data.initializeprob
                aux = only(filter(u -> occursin("limited_1", string(u)), unknowns(ip.f.sys)))
                aux_idx = findfirst(isequal(aux), unknowns(ip.f.sys))
                seed = ip.u0[aux_idx]
                if expect_const &&
                        ModelingToolkitBase.Moshi.Data.isa_variant(
                        mg, ModelingToolkitBase.MissingGuessValue.Constant
                    )
                    @test seed == 0.25
                end
                setter = ModelingToolkitBase.SymbolicIndexingInterface.setp_oop(oprob, [Vs])
                oprob2 = remake(oprob; p = setter(oprob, [6.0]))
                oprob3 = remake(oprob; p = setter(oprob, [7.0]))
                @test oprob2.f.initialization_data.initializeprob.u0[aux_idx] == seed
                @test oprob3.f.initialization_data.initializeprob.u0[aux_idx] == seed
                @test oprob.u0 == u0_orig
            end
            # Array-unknown model: `var"#limited_1"` must not inherit an expression
            # guess referencing unguessed array unknowns, so numeric remake reuses the
            # exact fresh auxiliary seed.
            @variables ax(t) aw(t)[1:2]
            @parameters aVs = 5.0
            @mtkcompile s_arr = System(
                [D(ax) ~ -ax, 0 ~ aVs - limited(aw[1]^2 + aw[2]^2, L) - aw[1], 0 ~ aw[2] - 0.5 * aw[1]],
                t
            )
            for mg in (
                    ModelingToolkitBase.MissingGuessValue.Constant(0.25),
                    ModelingToolkitBase.MissingGuessValue.Random(MersenneTwister(7)),
                )
                oprob = ODEProblem(
                    s_arr, [ax => 1.0], (0.0, 0.1);
                    missing_guess_value = mg, use_scc = false
                )
                ip = oprob.f.initialization_data.initializeprob
                aux = only(filter(u -> occursin("limited_1", string(u)), unknowns(ip.f.sys)))
                aux_idx = findfirst(isequal(aux), unknowns(ip.f.sys))
                seed = ip.u0[aux_idx]
                if ModelingToolkitBase.Moshi.Data.isa_variant(
                        mg, ModelingToolkitBase.MissingGuessValue.Constant
                    )
                    @test seed == 0.25
                end
                setter = ModelingToolkitBase.SymbolicIndexingInterface.setp_oop(oprob, [aVs])
                oprob2 = remake(oprob; p = setter(oprob, [6.0]))
                @test oprob2.f.initialization_data.initializeprob.u0[aux_idx] == seed
            end
        end
        @testset "ForwardDiff through limited ODE initialization (MTKParameters IFT)" begin
            L_half = max(limitold - 0.5, min(limitold + 0.5, limitnew))
            @variables x(t) v1(t) v2(t)
            @parameters Vs = 5.0
            @mtkcompile s_h = System(
                [D(x) ~ -x, 0 ~ Vs - limited(v1^2 + v2^2, L_half) - v1, 0 ~ v2 - 0.5 * v1],
                t
            )
            v1_exact = (-1 + sqrt(26.0)) / 2.5
            v1_neg = (-1 - sqrt(26.0)) / 2.5
            dv1_exact = 1 / sqrt(26.0)
            mg = ModelingToolkitBase.MissingGuessValue.Constant(0.25)

            for use_scc in (false, true)
                for init_kw in (
                        (;),
                        (; initializealg = SciMLBase.OverrideInit(nlsolve = NewtonRaphson())),
                        (; postcondition = nothing),
                    )
                    prob_kw = haskey(init_kw, :postcondition) ?
                        (; missing_guess_value = mg, use_scc, postcondition = nothing) :
                        (; missing_guess_value = mg, use_scc)
                    solve_kw = haskey(init_kw, :initializealg) ?
                        (; abstol = 1.0e-12, reltol = 1.0e-12, initializealg = init_kw.initializealg) :
                        (; abstol = 1.0e-12, reltol = 1.0e-12)
                    op0 = ODEProblem(s_h, Dict(x => 1.0, Vs => 5.0), (0.0, 0.1); prob_kw...)
                    sol0 = solve(op0, FBDF(); solve_kw...)
                    v10 = sol0[v1][1]
                    if @isdefined(ModelingToolkit)
                        @test v10 ≈ v1_exact atol = 1.0e-10
                    else
                        @test isapprox(v10, v1_exact; atol = 1.0e-10) ||
                            isapprox(v10, v1_neg; atol = 1.0e-10)
                    end
                    dv_expected = 1 / (2.5 * v10 + 1)
                    dv = ForwardDiff.derivative(5.0) do vs_val
                        opd = ODEProblem(
                            s_h, Dict(x => 1.0, Vs => vs_val), (0.0, 0.1); prob_kw...
                        )
                        solve(opd, FBDF(); solve_kw...)[v1][1]
                    end
                    @test dv ≈ dv_expected atol = 1.0e-8
                end
            end

            # Direct InitializationProblem solve across all polyalg sub-algorithms.
            for alg in (
                    FastShortcutNonlinearPolyalg(),
                    Broyden(),
                    Klement(),
                    NewtonRaphson(),
                    TrustRegion(),
                    RobustMultiNewton(),
                )
                ip0 = ModelingToolkitBase.InitializationProblem(
                    s_h, 0.0, Dict(x => 1.0, Vs => 5.0);
                    missing_guess_value = mg, use_scc = false
                )
                sol0_ip = solve(ip0, alg; abstol = 1.0e-12, reltol = 1.0e-12)
                if !@isdefined(ModelingToolkit) && !SciMLBase.successful_retcode(sol0_ip)
                    continue
                end
                dv_expected = 1 / (2.5 * sol0_ip[v1] + 1)
                d_ip = ForwardDiff.derivative(5.0) do vs_val
                    ipd = ModelingToolkitBase.InitializationProblem(
                        s_h, 0.0, Dict(x => 1.0, Vs => vs_val);
                        missing_guess_value = mg, use_scc = false
                    )
                    sol_ip = solve(ipd, alg; abstol = 1.0e-12, reltol = 1.0e-12)
                    sol_ip[v1]
                end
                @test d_ip ≈ dv_expected atol = 1.0e-8
            end
            # SimpleNewtonRaphson does not support `postcondition`; verify the
            # MTKParameters IFT disambiguation method works when opted out.
            d_simple = ForwardDiff.derivative(5.0) do vs_val
                ipd = ModelingToolkitBase.InitializationProblem(
                    s_h, 0.0, Dict(x => 1.0, Vs => vs_val);
                    missing_guess_value = mg, use_scc = false, postcondition = nothing
                )
                sol_ip = solve(ipd, SimpleNewtonRaphson(); abstol = 1.0e-12, reltol = 1.0e-12)
                sol_ip[v1]
            end
            @test d_simple ≈ dv1_exact atol = 1.0e-8

            # Multi-parameter gradient (chunk size N = 2).
            @variables x2(t) w1(t) w2(t)
            @parameters p1 = 5.0 p2 = 0.5
            @mtkcompile s_g = System(
                [D(x2) ~ -x2, 0 ~ p1 - limited(w1^2 + w2^2, L_half) - w1, 0 ~ w2 - p2 * w1],
                t
            )
            g = ForwardDiff.gradient([5.0, 0.5]) do pv
                opd = ODEProblem(
                    s_g, Dict(x2 => 1.0, p1 => pv[1], p2 => pv[2]), (0.0, 0.1);
                    missing_guess_value = mg, use_scc = false
                )
                solve(opd, FBDF(); abstol = 1.0e-12, reltol = 1.0e-12)[w1][1]
            end
            # w1^2 * (1 + p2^2) + w1 - p1 = 0 => dw1/dp1 = 1/sqrt(26), dw1/dp2 = -2*p2*w1^2/sqrt(26)
            @test g[1] ≈ dv1_exact atol = 1.0e-8
            @test g[2] ≈ -(2 * 0.5 * v1_exact^2) / sqrt(26.0) atol = 1.0e-8

            # Differential IC sensitivity (Dual in p.initials).
            @variables xd(t) vd(t)
            @parameters Vd = 5.0
            @mtkcompile s_ic = System(
                [D(xd) ~ -xd, 0 ~ Vd * xd - limited(vd^2, L_half) - vd], t
            )
            d_ic = ForwardDiff.derivative(1.0) do x0
                opd = ODEProblem(
                    s_ic, Dict(xd => x0, Vd => 5.0), (0.0, 0.1);
                    missing_guess_value = mg, use_scc = false
                )
                solve(opd, FBDF(); abstol = 1.0e-12, reltol = 1.0e-12)[vd][1]
            end
            @test d_ic ≈ 5.0 / sqrt(21.0) atol = 1.0e-8

            # Out-of-place (iip = false).
            d_oop = ForwardDiff.derivative(5.0) do vs_val
                opd = ODEProblem{false}(
                    s_h, Dict(x => 1.0, Vs => vs_val), (0.0, 0.1);
                    missing_guess_value = mg, use_scc = false
                )
                solve(opd, FBDF(); abstol = 1.0e-12, reltol = 1.0e-12)[v1][1]
            end
            @test d_oop ≈ dv1_exact atol = 1.0e-8

            # Numeric remake with Dual parameter on a concretized Float64 ODEProblem.
            op_f64 = ODEProblem(
                s_h, Dict(x => 1.0, Vs => 5.0), (0.0, 0.1);
                missing_guess_value = mg, use_scc = false
            )
            setter_vs = ModelingToolkitBase.SymbolicIndexingInterface.setp_oop(op_f64, [Vs])
            d_remake = ForwardDiff.derivative(5.0) do vs_val
                opd = remake(op_f64; p = setter_vs(op_f64, [vs_val]))
                solve(opd, FBDF(); abstol = 1.0e-12, reltol = 1.0e-12)[v1][1]
            end
            @test d_remake ≈ dv1_exact atol = 1.0e-8
        end
        @testset "generate_limited_postcondition uses flat_unknowns indices" begin
            @variables w[1:2] v
            @named raw_flat = System([0 ~ w[1] - 1, 0 ~ w[2] - 2, 0 ~ v - 3], [w, v], [])
            s_flat = complete(raw_flat)
            s_flat = ModelingToolkitBase.setmetadata(
                s_flat, LimitedCtx,
                Pair{ModelingToolkitBase.SymbolicT, ModelingToolkitBase.SymbolicT}[
                    ModelingToolkitBase.unwrap(v) => ModelingToolkitBase.unwrap(limitnew),
                ]
            )
            post = ModelingToolkitBase.generate_limited_postcondition(s_flat, true)
            @test post.idxs == [3]
        end
        @testset "exact AST preservation matches standalone nonlinear lowering" begin
            L_ast = max(limitold - 0.5, min(limitold + 0.5, limitnew))
            @testset "folded power limited(v^2, L)^2" begin
                @variables x(t) v(t) vn
                @parameters Vs = 5.0
                @mtkcompile s_fold = System(
                    [D(x) ~ -x, 0 ~ Vs - limited(v^2, L_ast)^2 - v], t;
                    guesses = [v => 1.0]
                )
                @test !has_any_limited(s_fold)
                @mtkcompile s_nl = System([0 ~ Vs - limited(vn^2, L_ast)^2 - vn])
                ip = ModelingToolkitBase.InitializationProblem(
                    s_fold, 0.0, [x => 1.0]; use_scc = false
                )
                p_nl = NonlinearProblem(s_nl, [vn => 1.0])
                @test haskey(ip.kwargs, :postcondition)
                aux = only(filter(u -> occursin("limited_1", string(u)), unknowns(ip.f.sys)))
                # Auxiliary must be coupled into the residual equation, not decoupled.
                res_eqs = filter(
                    eq -> !isequal(eq.lhs, ModelingToolkitBase.unwrap(aux)),
                    equations(ip.f.sys)
                )
                @test any(
                    eq -> any(
                        isequal(ModelingToolkitBase.unwrap(aux)),
                        ModelingToolkitBase.unwrap.(ModelingToolkitBase.get_variables(eq.rhs - eq.lhs))
                    ),
                    res_eqs
                )
                @test length(unknowns(ip.f.sys)) == length(unknowns(p_nl.f.sys))
                sol = solve(ip, NewtonRaphson(); abstol = 1.0e-12, reltol = 1.0e-12)
                sol_nl = solve(p_nl, NewtonRaphson(); abstol = 1.0e-12, reltol = 1.0e-12)
                @test SciMLBase.successful_retcode(sol)
                @test SciMLBase.successful_retcode(sol_nl)
                @test sol[v]^4 + sol[v] ≈ 5.0 atol = 1.0e-10
                @test sol[v] ≈ sol_nl[vn] atol = 1.0e-10
            end

            @testset "distributed negation Vs - limited(v1^2 + v2^2, L) - v1" begin
                @variables x(t) v1(t) v2(t) vn1 vn2
                @parameters Vs = 5.0
                @mtkcompile s_neg = System(
                    [
                        D(x) ~ -x,
                        0 ~ Vs - limited(v1^2 + v2^2, L_ast) - v1,
                        0 ~ v2 - 0.5 * v1,
                    ], t;
                    guesses = [v1 => 1.0, v2 => 0.5]
                )
                @test !has_any_limited(s_neg)
                @mtkcompile s_nl = System(
                    [
                        0 ~ Vs - limited(vn1^2 + vn2^2, L_ast) - vn1,
                        0 ~ vn2 - 0.5 * vn1,
                    ]
                )
                ip = ModelingToolkitBase.InitializationProblem(
                    s_neg, 0.0, [x => 1.0]; use_scc = false
                )
                p_nl = NonlinearProblem(s_nl, [vn1 => 1.0, vn2 => 0.5])
                @test haskey(ip.kwargs, :postcondition)
                aux = only(filter(u -> occursin("limited_1", string(u)), unknowns(ip.f.sys)))
                @test length(unknowns(ip.f.sys)) == length(unknowns(p_nl.f.sys))
                if @isdefined(ModelingToolkit)
                    @test length(unknowns(ip.f.sys)) == 1
                    @test any(eq -> isequal(eq.lhs, ModelingToolkitBase.unwrap(v1)), observed(ip.f.sys))
                else
                    @test any(
                        eq -> any(
                            isequal(ModelingToolkitBase.unwrap(aux)),
                            ModelingToolkitBase.unwrap.(ModelingToolkitBase.get_variables(eq.rhs - eq.lhs))
                        ),
                        filter(
                            eq -> !isequal(eq.lhs, ModelingToolkitBase.unwrap(aux)),
                            equations(ip.f.sys)
                        )
                    )
                end
                sol = solve(ip, NewtonRaphson(); abstol = 1.0e-12, reltol = 1.0e-12)
                sol_nl = solve(p_nl, NewtonRaphson(); abstol = 1.0e-12, reltol = 1.0e-12)
                @test SciMLBase.successful_retcode(sol)
                @test SciMLBase.successful_retcode(sol_nl)
                @test 1.25 * sol[v1]^2 + sol[v1] ≈ 5.0 atol = 1.0e-10
                @test sol[v1] ≈ sol_nl[vn1] atol = 1.0e-10
            end

            @testset "torn intermediate variable y ~ limited(v1^2 + v2^2, L)" begin
                @variables x(t) y(t) v1(t) v2(t)
                @parameters Vs = 5.0
                @mtkcompile s_torn = System(
                    [
                        D(x) ~ -x,
                        y ~ limited(v1^2 + v2^2, L_ast),
                        0 ~ Vs - y - v1,
                        0 ~ v2 - 0.5 * v1,
                    ], t;
                    guesses = [v1 => 1.0, v2 => 0.5]
                )
                @test !has_any_limited(s_torn)
                ip = ModelingToolkitBase.InitializationProblem(
                    s_torn, 0.0, [x => 1.0]; use_scc = false
                )
                @test haskey(ip.kwargs, :postcondition)
                @test any(u -> occursin("limited_1", string(u)), string.(unknowns(ip.f.sys)))
                sol = solve(ip, NewtonRaphson(); abstol = 1.0e-12, reltol = 1.0e-12)
                @test SciMLBase.successful_retcode(sol)
                @test 1.25 * sol[v1]^2 + sol[v1] ≈ 5.0 atol = 1.0e-10
            end

            @testset "overdetermined least-squares initialization lowers active non-affine limited" begin
                @variables v(t) vn
                @mtkcompile s_ols = System(
                    [D(v) ~ sin(limited(v^2, L_ast)) - sin(1.0)], t;
                    initialization_eqs = [D(v) ~ 0, v^3 ~ 1.0],
                    guesses = [v => 1.0]
                )
                @named raw_ols = System(
                    [0 ~ sin(limited(vn^2, L_ast)) - sin(1.0), 0 ~ vn^3 - 1.0]
                )
                s_ols_nl = mtkcompile(raw_ols; fully_determined = false)
                ip = ModelingToolkitBase.InitializationProblem(
                    s_ols, 0.0, []; fully_determined = false
                )
                p_nl = NonlinearLeastSquaresProblem(s_ols_nl, [vn => 1.0])
                @test ip isa SciMLBase.NonlinearLeastSquaresProblem
                @test haskey(ip.kwargs, :postcondition)
                @test any(u -> occursin("limited_1", string(u)), string.(unknowns(ip.f.sys)))
                expected_extra = @isdefined(ModelingToolkit) ? 0 : 1
                @test length(unknowns(ip.f.sys)) == length(unknowns(p_nl.f.sys)) + expected_extra
                sol = solve(ip, GaussNewton(); abstol = 1.0e-12, reltol = 1.0e-12)
                sol_nl = solve(p_nl, GaussNewton(); abstol = 1.0e-12, reltol = 1.0e-12)
                @test SciMLBase.successful_retcode(sol)
                @test SciMLBase.successful_retcode(sol_nl)
                @test sol[v] ≈ 1.0 atol = 1.0e-8
                @test sol[v] ≈ sol_nl[vn] atol = 1.0e-8
            end

            @testset "limited directly inside initialization_eqs" begin
                @variables v(t)
                @mtkcompile s_ieq = System(
                    [D(v) ~ -v], t;
                    initialization_eqs = [0 ~ limited(v^2, L_ast)^2 + v - 5],
                    guesses = [v => 1.0]
                )
                ip = ModelingToolkitBase.InitializationProblem(
                    s_ieq, 0.0, []; use_scc = false
                )
                @test haskey(ip.kwargs, :postcondition)
                @test any(u -> occursin("limited_1", string(u)), string.(unknowns(ip.f.sys)))
                sol = solve(ip, NewtonRaphson(); abstol = 1.0e-12, reltol = 1.0e-12)
                @test SciMLBase.successful_retcode(sol)
                @test sol[v]^4 + sol[v] ≈ 5.0 atol = 1.0e-10
            end

            if @isdefined(ModelingToolkit)
                @testset "high-index DAE pendulum preserves limited constraint for init" begin
                    @variables x(t) y(t) vx(t) vy(t) T(t)
                    @mtkcompile s_pend = System(
                        [
                            D(x) ~ vx,
                            D(y) ~ vy,
                            D(vx) ~ T * x,
                            D(vy) ~ T * y - 9.81,
                            0 ~ exp(limited(x^2 + y^2, L_ast) - 1) - 1,
                        ], t;
                        guesses = [y => 0.8, vy => -0.375, T => -1.0]
                    )
                    @test !has_any_limited(s_pend)
                    ip = ModelingToolkit.InitializationProblem(
                        s_pend, 0.0, [x => 0.6, vx => 0.5]
                    )
                    has_post = ip isa SciMLBase.SCCNonlinearProblem ?
                        any(p -> haskey(p.kwargs, :postcondition), ip.probs) :
                        haskey(ip.kwargs, :postcondition)
                    @test has_post
                    sol = solve(ip; abstol = 1.0e-10, reltol = 1.0e-10)
                    @test SciMLBase.successful_retcode(sol)
                    @test sol[x]^2 + sol[y]^2 ≈ 1.0 atol = 1.0e-8
                    @test 0.6 * 0.5 + sol[y] * sol[vy] ≈ 0.0 atol = 1.0e-8
                end
            end
        end

        @testset "Neon review P1 regressions" begin
            L_reg = max(limitold - 0.5, min(limitold + 0.5, limitnew))

            @testset "multi-component nlstep records a single limiter per diode" begin
                @variables vd(t) id(t) vr(t) ir(t)
                @parameters Is = 1.0e-14 Vt = 0.025 vcrit = 0.71 R = 1.0e3 C = 1.0e-6 Vs = 5.0
                @named dio = System(
                    [id ~ Is * (exp(limited(vd, pnjlim(limitnew, limitold, Vt, vcrit)) / Vt) - 1)],
                    t, [vd, id], [Is, Vt, vcrit]
                )
                @named res = System([vr ~ ir * R], t, [vr, ir], [R])
                @named ckt = System(
                    [
                        dio.vd ~ Vs - res.vr,
                        D(res.vr) ~ (dio.id - res.ir) / C,
                    ],
                    t, [], [C, Vs]; systems = [dio, res]
                )
                cckt = mtkcompile(ckt)
                @test !has_any_limited(cckt)
                @test length(getmetadata(cckt, StageLimitedCtx, nothing)) == 1
                if @isdefined(ModelingToolkit)
                    op = ODEProblem(cckt, [res.vr => 5.0], (0.0, 1.0e-4); nlstep = true)
                    nlstep = op.f.nlstep_data
                    @test nlstep !== nothing
                    @test length(getmetadata(nlstep.nlprob.f.sys, LimitedCtx, nothing)) == 1
                    alg = ImplicitEuler(
                        nlsolve = OrdinaryDiffEqNonlinearSolve.NonlinearSolveAlg()
                    )
                    sol = solve(op, alg; dt = 1.0e-6, adaptive = false)
                    @test SciMLBase.successful_retcode(sol)
                end
            end

            @testset "all_affine shortcut strips inactive cancelling limited nodes" begin
                @variables v(t) z(t)
                @parameters Is = 1.0e-14 Vt = 0.025 vcrit = 0.71 R = 1.0e3 C = 1.0e-6 Vs = 5.0
                @mtkcompile s_mix = System(
                    [
                        D(v) ~ (
                            (Vs - v) / R -
                                Is * (exp(limited(v, pnjlim(limitnew, limitold, Vt, vcrit)) / Vt) - 1)
                        ) / C,
                        D(z) ~ -z,
                    ],
                    t;
                    initialization_eqs = [
                        D(v) ~ 0,
                        0 ~ (limited(Vs, L_reg) - Vs) * z^2 + (z - 3.0),
                    ],
                    guesses = [v => 0.5, z => 1.0]
                )
                ip = ModelingToolkitBase.InitializationProblem(s_mix, 0.0, []; use_scc = false)
                @test haskey(ip.kwargs, :postcondition)
                if @isdefined(ModelingToolkit)
                    @test length(unknowns(ip.f.sys)) == 1
                    @test isequal(only(unknowns(ip.f.sys)), v)
                else
                    @test any(u -> isequal(u, v), unknowns(ip.f.sys))
                end
                sol = solve(ip, NewtonRaphson(); abstol = 1.0e-12, reltol = 1.0e-12)
                @test SciMLBase.successful_retcode(sol)
                @test sol[z] ≈ 3.0 atol = 1.0e-10
                @test (5.0 - sol[v]) / 1.0e3 ≈
                    1.0e-14 * (exp(sol[v] / 0.025) - 1) atol = 1.0e-10
            end

            @testset "unscalarized array unknown expressions lower via PCNR" begin
                @variables x(t) aw(t)[1:2] v(t)
                @parameters Vs = 5.0 Vs2 = 7.25

                @mtkcompile s_arr = System(
                    [
                        D(x) ~ -x,
                        0 ~ Vs - limited(sum(aw), L_reg)^2 - aw[1],
                        0 ~ aw[2]^2 - aw[1],
                    ],
                    t; guesses = [aw => [0.5, 0.5]]
                )
                ip_arr = ModelingToolkitBase.InitializationProblem(
                    s_arr, 0.0, [x => 1.0]; use_scc = false
                )
                @test haskey(ip_arr.kwargs, :postcondition)
                @test any(u -> occursin("limited_1", string(u)), string.(unknowns(ip_arr.f.sys)))
                sol_arr = solve(ip_arr, NewtonRaphson(); abstol = 1.0e-12, reltol = 1.0e-12)
                @test SciMLBase.successful_retcode(sol_arr)
                @test sol_arr[aw[2]]^2 ≈ sol_arr[aw[1]] atol = 1.0e-10
                @test (sol_arr[aw[1]] + sol_arr[aw[2]])^2 + sol_arr[aw[1]] ≈ 5.0 atol = 1.0e-10

                @mtkcompile s_arr2 = System(
                    [
                        D(x) ~ -x,
                        0 ~ Vs2 - limited(v + sum(aw), L_reg)^2 - v,
                        0 ~ aw[1]^2 + v^2 - 2.0,
                        0 ~ aw[2]^2 + 0.25 * v^2 - 0.5,
                    ],
                    t; guesses = Dict(v => 0.8, aw => [0.8, 0.4])
                )
                ip_arr2 = ModelingToolkitBase.InitializationProblem(
                    s_arr2, 0.0, [x => 1.0]; use_scc = false
                )
                @test haskey(ip_arr2.kwargs, :postcondition)
                @test any(u -> occursin("limited_1", string(u)), string.(unknowns(ip_arr2.f.sys)))
                sol_arr2 = solve(ip_arr2, NewtonRaphson(); abstol = 1.0e-12, reltol = 1.0e-12)
                @test SciMLBase.successful_retcode(sol_arr2)
                @test sol_arr2[aw[1]]^2 + sol_arr2[v]^2 ≈ 2.0 atol = 1.0e-10
                @test sol_arr2[aw[2]]^2 + 0.25 * sol_arr2[v]^2 ≈ 0.5 atol = 1.0e-10
                @test (sol_arr2[v] + sol_arr2[aw[1]] + sol_arr2[aw[2]])^2 + sol_arr2[v] ≈
                    7.25 atol = 1.0e-10
            end

            @testset "ForwardDiff Dual resid_prototype and AutoDespecialize remade initializeprob" begin
                @variables x(t) v1(t) v2(t)
                @parameters Vs = 5.0
                @mtkcompile s_fd = System(
                    [D(x) ~ -x, 0 ~ Vs - limited(v1^2 + v2^2, L_reg) - v1, 0 ~ v2 - 0.5 * v1],
                    t
                )
                mg = ModelingToolkitBase.MissingGuessValue.Constant(0.25)
                dv1_exact = 1 / sqrt(26.0)

                # Explicit Dual resid_prototype on a NonlinearProblem with MTKParameters.
                ip_base = ModelingToolkitBase.InitializationProblem(
                    s_fd, 0.0, Dict(x => 1.0, Vs => 5.0);
                    missing_guess_value = mg, use_scc = false
                )
                setter_ip = ModelingToolkitBase.SymbolicIndexingInterface.setp_oop(ip_base, [Vs])
                d_rproto = ForwardDiff.derivative(5.0) do vs_val
                    p_dual = setter_ip(ip_base, [vs_val])
                    u0_dual = typeof(vs_val).(ip_base.u0)
                    f_dual = remake(ip_base.f; resid_prototype = similar(u0_dual))
                    prob_dual = remake(ip_base; f = f_dual, u0 = u0_dual, p = p_dual)
                    solve(prob_dual, NewtonRaphson(); abstol = 1.0e-12, reltol = 1.0e-12)[v1]
                end
                @test d_rproto ≈ dv1_exact atol = 1.0e-8

                # Direct solve of remade AutoDespecialize ODEProblem initializeprob.
                op_desp = ODEProblem(
                    s_fd, Dict(x => 1.0, Vs => 5.0), (0.0, 0.1);
                    missing_guess_value = mg, use_scc = false,
                    specialize = SciMLBase.AutoDespecialize
                )
                setter_op = ModelingToolkitBase.SymbolicIndexingInterface.setp_oop(op_desp, [Vs])
                d_desp = ForwardDiff.derivative(5.0) do vs_val
                    opd = remake(op_desp; p = setter_op(op_desp, [vs_val]))
                    sol_init = solve(
                        opd.f.initialization_data.initializeprob, NewtonRaphson();
                        abstol = 1.0e-12, reltol = 1.0e-12
                    )
                    sol_init[v1]
                end
                @test d_desp ≈ dv1_exact atol = 1.0e-8
            end
        end
    end
end
