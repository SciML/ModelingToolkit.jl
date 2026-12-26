using ModelingToolkitBase, DelayDiffEq, OrdinaryDiffEq, StaticArrays, Test
import DiffEqNoiseProcess
using SymbolicIndexingInterface: current_time, get_history_function, is_markovian,
    parameter_values, state_values
using ModelingToolkitBase: t_nounits as t, D_nounits as D
using Setfield: @set!
import SciMLBase

p0 = 0.2;
q0 = 0.3;
v0 = 1;
d0 = 5;
p1 = 0.2;
q1 = 0.3;
v1 = 1;
d1 = 1;
d2 = 1;
beta0 = 1;
beta1 = 1;
tau = 1;
function bc_model(du, u, h, p, t)
    du[1] = (v0 / (1 + beta0 * (h(p, t - tau)[3]^2))) * (p0 - q0) * u[1] - d0 * u[1]
    du[2] = (v0 / (1 + beta0 * (h(p, t - tau)[3]^2))) * (1 - p0 + q0) * u[1] +
        (v1 / (1 + beta1 * (h(p, t - tau)[3]^2))) * (p1 - q1) * u[2] - d1 * u[2]
    return du[3] = (v1 / (1 + beta1 * (h(p, t - tau)[3]^2))) * (1 - p1 + q1) * u[2] - d2 * u[3]
end
lags = [tau]
h(p, t) = ones(3)
h2(p, t) = ones(3) .- t * q1 * 10
tspan = (0.0, 10.0)
u0 = [1.0, 1.0, 1.0]
prob = DDEProblem(bc_model, u0, h, tspan, constant_lags = lags)
alg = MethodOfSteps(Vern9())
sol = solve(prob, alg, reltol = 1.0e-7, abstol = 1.0e-10)
prob2 = DDEProblem(bc_model, u0, h2, tspan, constant_lags = lags)
sol2 = solve(prob2, alg, reltol = 1.0e-7, abstol = 1.0e-10)

@parameters p0 = 0.2 p1 = 0.2 q0 = 0.3 q1 = 0.3 v0 = 1 v1 = 1 d0 = 5 d1 = 1 d2 = 1 beta0 = 1 beta1 = 1
@variables x₀(t) x₁(t) x₂(..)
tau = 1
eqs = [
    D(x₀) ~ (v0 / (1 + beta0 * (x₂(t - tau)^2))) * (p0 - q0) * x₀ - d0 * x₀
    D(x₁) ~
        (v0 / (1 + beta0 * (x₂(t - tau)^2))) * (1 - p0 + q0) * x₀ +
        (v1 / (1 + beta1 * (x₂(t - tau)^2))) * (p1 - q1) * x₁ - d1 * x₁
    D(x₂(t)) ~ (v1 / (1 + beta1 * (x₂(t - tau)^2))) * (1 - p1 + q1) * x₁ - d2 * x₂(t)
]
@mtkcompile sys = System(eqs, t)
@test ModelingToolkitBase.is_dde(sys)
@test !is_markovian(sys)
prob = DDEProblem(
    sys,
    [x₀ => 1.0, x₁ => 1.0, x₂(t) => 1.0],
    tspan,
    constant_lags = [tau]
)
sol_mtk = solve(prob, alg, reltol = 1.0e-7, abstol = 1.0e-10)
@test sol_mtk[[x₀, x₁, x₂(t)]][end] ≈ sol.u[end]
prob2 = DDEProblem(
    sys,
    [x₀ => 1.0 - t * q1 * 10, x₁ => 1.0 - t * q1 * 10, x₂(t) => 1.0 - t * q1 * 10],
    tspan,
    constant_lags = [tau]
)
sol2_mtk = solve(prob2, alg, reltol = 1.0e-7, abstol = 1.0e-10)
@test sol2_mtk[[x₀, x₁, x₂(t)]][end] ≈ sol2.u[end]
@test_nowarn sol2_mtk[[x₀, x₁, x₂(t)]]
@test_nowarn sol2_mtk[[x₀, x₁, x₂(t - 0.1)]]

@testset "Functional affect readers on a delay system" begin
    @variables z(..) delayed(t)
    affect = ModelingToolkitBase.ImperativeAffect(
        modified = (; z = z(t)), observed = (; delayed)
    ) do m, o, ctx, integ
        (; z = m.z + o.delayed)
    end
    tick = ModelingToolkitBase.SymbolicDiscreteCallback([0.25], affect)
    @mtkcompile delayed_sys = System(
        [D(z(t)) ~ z(t - 1)], t; observed = [delayed ~ z(t - 1)], discrete_events = [tick]
    )
    samples = Tuple{Float64, Float64}[]
    function with_history(affect, event, sys; role)
        parts = ModelingToolkitBase.functional_affect_parts(affect)
        return function (integ)
            args = (state_values(integ), get_history_function(integ), parameter_values(integ), current_time(integ))
            modified = NamedTuple{parts.modified_names}(parts.modified_values(args...))
            observed = NamedTuple{parts.observed_names}(parts.observed_values(args...))
            push!(samples, (modified.z, observed.delayed))
            update = parts.user_affect(modified, observed, parts.ctx, integ)
            parts.setters.z(integ, update.z)
            return
        end
    end
    prob = DDEProblem(
        delayed_sys, [z(t) => 2.0], (0.0, 0.75);
        constant_lags = (1.0,), affect_transform = with_history
    )
    sol = solve(prob, MethodOfSteps(Tsit5()))
    @test length(samples) == 1
    @test first(only(samples)) ≈ 2.5
    @test last(only(samples)) == 2.0
    @test sol[z(t)][end] ≈ 5.5
end

function hayes_modelf(du, u, h, p, t)
    τ, a, b, c, α, β, γ = p
    return du .= a .* u .+ b .* h(p, t - τ) .+ c
end
function hayes_modelg(du, u, h, p, t)
    τ, a, b, c, α, β, γ = p
    return du .= α .* u .+ γ
end
h(p, t) = (ones(1) .+ t);
tspan = (0.0, 10.0)

pmul = [
    1.0,
    -4.0, -2.0, 10.0,
    -1.3, -1.2, 1.1,
]

prob = SDDEProblem(
    hayes_modelf, hayes_modelg, [1.0], h, tspan, pmul;
    constant_lags = (pmul[1],)
);
# FIXME: SDDEs don't work
# sol = solve(prob, MethodOfSteps(RKMil()), seed = 100)

@variables x(..) delx(t)
@parameters a = -4.0 b = -2.0 c = 10.0 α = -1.3 β = -1.2 γ = 1.1
@brownians η
τ = 1.0
eqs = [D(x(t)) ~ a * x(t) + b * x(t - τ) + c + (α * x(t) + γ) * η, delx ~ x(t - τ)]
if @isdefined(ModelingToolkit)
    @mtkcompile sys = System(eqs, t)
else
    @mtkcompile sys = System([eqs[1]], t)
    @set! sys.observed = [eqs[2]]
    sys = complete(sys)
end
@test ModelingToolkitBase.has_observed_with_lhs(sys, delx)
@test ModelingToolkitBase.is_dde(sys)
@test !is_markovian(sys)
@test equations(sys) == [D(x(t)) ~ a * x(t) + b * x(t - τ) + c]
@test isequal(ModelingToolkitBase.get_noise_eqs(sys), [α * x(t) + γ;;])
prob_mtk = SDDEProblem(sys, [x(t) => 1.0 + t], tspan; constant_lags = (τ,));
# FIXME: SDDEs don't work
# @test_nowarn sol_mtk = solve(prob_mtk, MethodOfSteps(RKMil()), seed = 100)

prob_sa = SDDEProblem(
    sys, [x(t) => 1.0 + t], tspan; constant_lags = (τ,), u0_constructor = SVector{1}
)
@test prob_sa.u0 isa SVector{1, Float64}

@parameters τp = 1.0
@mtkcompile sys = System(
    [D(x(t)) ~ a * x(t) + b * x(t - τp) + c + (α * x(t) + γ) * η], t
)
prob = SDDEProblem(sys, [x(t) => 1.0 + t], tspan; constant_lags = [τp])
@test isempty(prob.constant_lags)
prob = SDDEProblem(sys, [x(t) => 1.0 + t], tspan; constant_lags = [1.0])
@test prob.constant_lags == [1.0]
prob = SDDEProblem(sys, [x(t) => 1.0 + t], tspan; constant_lags = Set([τp]))
@test isempty(prob.constant_lags)
prob = SDDEProblem(sys, [x(t) => 1.0 + t], tspan; constant_lags = Set([1.0]))
@test collect(prob.constant_lags) == [1.0]
prob = SDDEProblem(sys, [x(t) => 1.0 + t], tspan; constant_lags = nothing)
@test isempty(prob.constant_lags)
prob = SDDEProblem(sys, [x(t) => 1.0 + t], tspan)
@test isempty(prob.constant_lags)

@parameters x(..) a

function oscillator(; name, k = 1.0, τ = 0.01)
    @parameters k = k τ = τ
    @variables x(..) = 0.1 y(t) = 0.1 jcn(t) delx(t)
    eqs = [
        D(x(t)) ~ y,
        D(y) ~ -k * x(t - τ) + jcn,
        delx ~ x(t - τ),
    ]
    return System(eqs, t; name = name)
end

systems = @named begin
    osc1 = oscillator(k = 1.0, τ = 0.01)
    osc2 = oscillator(k = 2.0, τ = 0.04)
end
eqs = [
    osc1.jcn ~ osc2.delx,
    osc2.jcn ~ osc1.delx,
]
@named coupledOsc = System(eqs, t)
@named coupledOsc = compose(coupledOsc, systems)
@test ModelingToolkitBase.is_dde(coupledOsc)
@test !is_markovian(coupledOsc)
@named coupledOsc2 = System(eqs, t; systems)
@test ModelingToolkitBase.is_dde(coupledOsc2)
@test !is_markovian(coupledOsc2)
if @isdefined(ModelingToolkit)
    for coupledOsc in [coupledOsc, coupledOsc2]
        local sys = mtkcompile(coupledOsc)
        @test length(equations(sys)) == 4
        @test length(unknowns(sys)) == 4
    end
end
sys = mtkcompile(coupledOsc)
prob = DDEProblem(sys, [], (0.0, 10.0); constant_lags = [sys.osc1.τ, sys.osc2.τ])
@test isempty(prob.constant_lags)
prob_lags = DDEProblem(sys, [], (0.0, 10.0); constant_lags = [0.01, 0.04])
@test prob_lags.constant_lags == [0.01, 0.04]
sol = solve(prob, MethodOfSteps(@isdefined(ModelingToolkit) ? Tsit5() : Rodas5P()))
obsfn = ModelingToolkitBase.build_explicit_observed_function(
    sys, [sys.osc1.delx, sys.osc2.delx]
)
@test_nowarn sol[[sys.osc1.delx, sys.osc2.delx]]
mask = sol.t .>= 0.01
@test sol[sys.osc1.delx][mask] ≈ sol(sol.t[mask] .- 0.01; idxs = sys.osc1.x).u rtol = 1.0e-3

N = length(unknowns(sys))
prob_sa = DDEProblem(
    sys, [], (0.0, 10.0); constant_lags = [sys.osc1.τ, sys.osc2.τ],
    u0_constructor = x -> SVector{length(x)}(x)
)
@test prob_sa.u0 isa SVector{N, Float64}

if @isdefined(ModelingToolkit)
    @testset "DDE observed with array variables" begin
        @component function valve(; name)
            @discretes open(t)::Bool = false
            @parameters begin
                Kp = 2
                Ksnap = 1.1
                τ = 0.1
            end
            @variables begin
                opening(..)
                lag_opening(t)
                snap_opening(t)
            end
            eqs = [
                D(opening(t)) ~ Kp * (open - opening(t))
                lag_opening ~ opening(t - τ)
                snap_opening ~ clamp(Ksnap * lag_opening - 1 / Ksnap, 0, 1)
            ]
            return System(eqs, t; name = name)
        end

        @component function veccy(; name)
            @parameters dx[1:3] = ones(3)
            @variables begin
                x(t)[1:3] = zeros(3)
            end
            return System([D(x) ~ dx], t; name = name)
        end

        @mtkcompile ssys = System(
            Equation[], t; systems = [valve(name = :valve), veccy(name = :vvecs)]
        )
        prob = DDEProblem(ssys, [ssys.valve.opening => 1.0], (0.0, 1.0))
        sol = solve(prob, MethodOfSteps(Tsit5()))
        obsval = @test_nowarn sol[ssys.valve.lag_opening + sum(ssys.vvecs.x)]
        @test obsval ≈
            sol(sol.t .- prob.ps[ssys.valve.τ]; idxs = ssys.valve.opening).u .+
            sum.(sol[ssys.vvecs.x])
    end
end

@testset "Issue#3165 DDEs with non-tunables" begin
    @variables x(..) = 1.0
    @parameters w = 1.0 [tunable = false] τ = 0.5
    eqs = [D(x(t)) ~ -w * x(t - τ)]

    @named sys = System(eqs, t)
    sys = mtkcompile(sys)

    prob = DDEProblem(
        sys,
        [],
        (0.0, 10.0),
        constant_lags = [τ]
    )

    alg = MethodOfSteps(Vern7())
    @test_nowarn solve(prob, alg)

    @brownians r
    eqs = [D(x(t)) ~ -w * x(t - τ) + r]
    @named sys = System(eqs, t)
    sys = mtkcompile(sys)
    prob = SDDEProblem(
        sys,
        [],
        (0.0, 10.0),
        constant_lags = [τ]
    )


    # FIXME: SDDEs don't work
    # @test_nowarn solve(prob, RKMil())
end

@testset "Delay indexed by a parameter" begin
    @variables y(..)
    @parameters τ[1:2] = [0.5, 0.25] k::Int = 1
    @named sys = System([D(y(t)) ~ -y(t - τ[k])], t, [y(t)], [τ, k])
    sys = mtkcompile(sys)
    prob = DDEProblem(sys, [y(t) => 1.0], (0.0, 1.0); h = (p, t) -> 1.0)
    sol = solve(prob, MethodOfSteps(Tsit5()); reltol = 1.0e-10, abstol = 1.0e-10)
    @test sol[y(t)][end] ≈ 0.125 rtol = 1.0e-6
end

@testset "constant_lags" begin
    @variables y(..)
    @parameters τ = 0.0005
    @named sys = System([D(y(t)) ~ -y(t - τ)], t, [y(t)], [τ])
    sys = mtkcompile(sys)
    tspan = (0.0, 1.0)
    alg = MethodOfSteps(Tsit5(); constrained = true)
    # `constrained = true` needs lags to constrain the step to; without them it fails
    # in the oldest supported DelayDiffEq
    alg_unconstrained = MethodOfSteps(Tsit5())

    @testset "nothing means no lags" begin
        prob = DDEProblem(sys, [y(t) => 1.0], tspan; constant_lags = nothing)
        @test isempty(prob.constant_lags)
        @test SciMLBase.successful_retcode(solve(prob, alg_unconstrained))
    end

    @testset "numeric lags are forwarded" begin
        prob = DDEProblem(sys, [y(t) => 1.0, τ => 0.5], tspan; constant_lags = [0.5])
        @test prob.constant_lags == [0.5]
        sol = solve(prob, alg; reltol = 1.0e-10, abstol = 1.0e-10)
        @test SciMLBase.successful_retcode(sol)
        @test sol[y(t)][end] ≈ 0.125 rtol = 1.0e-6
    end

    @testset "symbolic lags are not snapshotted, so remake cannot leave them stale" begin
        prob = DDEProblem(sys, [y(t) => 1.0], tspan; constant_lags = [τ])
        @test isempty(prob.constant_lags)
        remade = remake(prob; p = [τ => 0.5])
        fresh = DDEProblem(sys, [y(t) => 1.0, τ => 0.5], tspan; constant_lags = [0.5])
        @test remade.constant_lags == ()
        @test fresh.constant_lags == [0.5]
        sol_remade = solve(remade, alg_unconstrained; maxiters = 1000, reltol = 1.0e-10, abstol = 1.0e-10)
        sol_fresh = solve(fresh, alg; maxiters = 1000, reltol = 1.0e-10, abstol = 1.0e-10)
        @test SciMLBase.successful_retcode(sol_remade)
        @test SciMLBase.successful_retcode(sol_fresh)
        @test sol_remade[y(t)][end] ≈ 0.125 rtol = 1.0e-6
        @test sol_fresh[y(t)][end] ≈ 0.125 rtol = 1.0e-6
    end

    @testset "lag sets" begin
        prob = DDEProblem(sys, [y(t) => 1.0], tspan; constant_lags = Set([τ]))
        @test isempty(prob.constant_lags)
        remade = remake(prob; p = [τ => 0.5])
        sol = solve(remade, alg_unconstrained; reltol = 1.0e-10, abstol = 1.0e-10)
        @test SciMLBase.successful_retcode(sol)
        @test sol[y(t)][end] ≈ 0.125 rtol = 1.0e-6

        prob = DDEProblem(sys, [y(t) => 1.0, τ => 0.5], tspan; constant_lags = Set([0.5]))
        @test collect(prob.constant_lags) == [0.5]
    end
end
