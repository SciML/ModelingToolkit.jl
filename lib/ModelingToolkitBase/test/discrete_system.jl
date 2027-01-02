# Example: Compartmental models in epidemiology
#=
- https://github.com/epirecipes/sir-julia/blob/master/markdown/function_map/function_map.md
- https://en.wikipedia.org/wiki/Compartmental_models_in_epidemiology#Deterministic_versus_stochastic_epidemic_models
=#
using ModelingToolkitBase, SciMLBase, SymbolicIndexingInterface, Test
using ModelingToolkitBase: t_nounits as t
using Accessors: @reset

missing_guess_value = if @isdefined(ModelingToolkit)
    MissingGuessValue.Error()
else
    MissingGuessValue.Constant(1.0)
end

@enum ShiftedPhase rising falling

@testset "A shift index applied to a symbolic" begin
    kc = ShiftIndex(Clock(0.25))

    # a variable that is not a number is shifted as a number is
    @variables p(t)::ShiftedPhase
    @test Symbolics.symtype(p(kc)) === ShiftedPhase
    @test Symbolics.getmetadata(p(kc), ModelingToolkitBase.VariableTimeDomain) == kc.clock
    for steps in (-1, 1)
        shifted = p(kc + steps)
        @test Symbolics.symtype(shifted) === ShiftedPhase
        @test operation(shifted) isa Shift
        @test operation(shifted).steps == steps
        @test Symbolics.getmetadata(only(arguments(shifted)), ModelingToolkitBase.VariableTimeDomain) == kc.clock
    end
end

@testset "A shift index applied to a shifted signal adds the offsets" begin
    k = ShiftIndex(t)
    @variables p(t)::ShiftedPhase x(t) u(t)[1:2]
    for sig in (p, Symbolics.unwrap(p), x, u, u[1])
        @test isequal(sig(k - 1)(k - 1), sig(k - 2))
        @test isequal(sig(k - 2)(k + 1), sig(k - 1))
        @test isequal(sig(k - 1)(k + 1), sig(k))
        @test isequal(sig(k - 1)(k), sig(k - 1))
    end
    # a projection of a shifted signal is shifted along the signal's independent variable
    @test isequal(operation(Symbolics.unwrap(u(k - 1)[1](k - 1))).t, Symbolics.unwrap(t))

    twice = System([p(k) ~ p(k - 1)(k - 1)], t; name = :phase)
    once = System([p(k) ~ p(k - 2)], t; name = :phase)
    @test isequal(equations(twice), equations(once))
end

# Make sure positive shifts error
@variables x(t)
k = ShiftIndex(t)
@test_throws ErrorException @mtkcompile sys = System([x(k + 1) ~ x + x(k - 1)], t)

@inline function rate_to_proportion(r, t)
    return 1 - exp(-r * t)
end;

# Independent and dependent variables and parameters
@parameters c nsteps δt β γ
@constants h = 1
@variables S(t) I(t) R(t)
infection = rate_to_proportion(
    β * c * I(k - 1) / (S(k - 1) * h + I(k - 1) + R(k - 1)), δt * h
) * S(k - 1)
recovery = rate_to_proportion(γ * h, δt) * I(k - 1)

# Equations
eqs = [
    S ~ S(k - 1) - infection * h,
    I ~ I(k - 1) + infection - recovery,
    R ~ R(k - 1) + recovery,
]

# System
@named sys = System(eqs, t, [S, I, R], [c, nsteps, δt, β, γ, h])
syss = mtkcompile(sys)
@test syss == syss

df = DiscreteFunction(syss)
# iip
du = zeros(3)
u = ModelingToolkitBase.varmap_to_vars(
    Dict([S(k - 1) => 1, I(k - 1) => 2, R(k - 1) => 3]), unknowns(syss)
)
p = MTKParameters(syss, [c, nsteps, δt, β, γ] .=> collect(1:5))
df.f(du, u, p, 0)
reorderer = getu(syss, [S(k - 1), I(k - 1), R(k - 1)])
@test reorderer(du) ≈ [0.01831563888873422, 0.9816849729159067, 4.999999388195359]

# oop
@test reorderer(df.f(u, p, 0)) ≈
    [0.01831563888873422, 0.9816849729159067, 4.999999388195359]

# Problem
u0 = [S => 990.0, I => 10.0, R => 0.0]
p = [β => 0.05, c => 10.0, γ => 0.25, δt => 0.1, nsteps => 400]
tspan = (0.0, ModelingToolkitBase.value(substitute(nsteps, p))) # value function (from Symbolics) is used to convert a Num to Float64
prob_map = DiscreteProblem(
    syss, [u0; p], tspan; guesses = [S(k - 1) => 1.0, I(k - 1) => 1.0, R(k - 1) => 1.0]
)
@test prob_map.f.sys === syss

# Solution
using OrdinaryDiffEqFunctionMap
sol_map = solve(prob_map, FunctionMap());
@test sol_map[S] isa Vector
@test sol_map[S(k - 1)] isa Vector

@testset "Discrete step time types" begin
    @variables x(t)
    k = ShiftIndex(t)
    @mtkcompile doubling = System([x(k) ~ 2x(k - 1)], t)
    # The recurrence is evaluated once to initialize x at the start of the span.
    history = [x(k - 1) => 0.5]
    expected_times = [0.0, 0.25, 0.5, 0.75, 1.0]
    expected_values = [1, 2, 4, 8, 16]

    @testset "Fractional step, tspan = $tspan" for tspan in ((0.0, 1.0), (0, 1), [0, 1])
        sol = solve(DiscreteProblem(doubling, history, tspan; dt = 0.25), FunctionMap())
        @test sol.t == expected_times
        @test sol[x] == expected_values
    end

    @testset "Unsigned step with a negative endpoint" begin
        prob = DiscreteProblem(doubling, history, (-1, 1); dt = UInt(1))
        @test prob.tspan === (-1, 1)
        sol = solve(prob, FunctionMap())
        @test sol.t == [-1, 0, 1]
        @test sol[x] == [1, 2, 4]
    end

    @testset "Integral floating-point step with large integer endpoints" begin
        tspan = (9_007_199_254_740_992, 9_007_199_254_740_993)
        prob = DiscreteProblem(doubling, history, tspan; dt = 1.0)
        @test prob.tspan === tspan
        sol = solve(prob, FunctionMap())
        @test sol.t == [9_007_199_254_740_992, 9_007_199_254_740_993]
        @test sol[x] == [1, 2]
    end

    @testset "The solver clips the last rational step" for span in (
            ((typemax(Int) - 1) // 1, typemax(Int) // 1),
            (typemax(Int) - 1, typemax(Int)),
        )
        sol = solve(DiscreteProblem(doubling, history, span; dt = 3 // 2), FunctionMap())
        @test sol.t == [(typemax(Int) - 1) // 1, typemax(Int) // 1]
        @test sol[x] == [1, 2]
    end

    @testset "A floating-point endpoint near the precision limit" begin
        span = (9_007_199_254_740_994.0, 9_007_199_254_740_996.0)
        sol = solve(DiscreteProblem(doubling, history, span; dt = 1.0), FunctionMap())
        @test sol.t == [9_007_199_254_740_994.0, 9_007_199_254_740_996.0]
    end

    @testset "Widening would round an endpoint" begin
        tspan = (9_007_199_254_740_992, 9_007_199_254_740_993)
        prob = DiscreteProblem(doubling, history, tspan; dt = 0.25)
        @test prob.tspan === tspan
        @test_throws InexactError solve(prob, FunctionMap())
    end

    @testset "Exactly representable endpoints with an unresolvable step" begin
        tspan = (9_007_199_254_740_992, 9_007_199_254_740_994)
        prob = DiscreteProblem(doubling, history, tspan; dt = 0.25)
        @test_throws ArgumentError("dt = 0.25 cannot advance across tspan = $tspan in Float64") solve(prob, FunctionMap())
        sol = solve(prob, FunctionMap(); dt = 1)
        @test sol.t == [9_007_199_254_740_992, 9_007_199_254_740_993, 9_007_199_254_740_994]
        @test sol[x] == [1, 2, 4]

        half_ulp_span = (4_503_599_627_370_497, 4_503_599_627_370_500)
        @test_throws ArgumentError solve(DiscreteProblem(doubling, history, half_ulp_span; dt = 0.5), FunctionMap())
    end

    @testset "A step within the solver's endpoint tolerance is rejected" for (span, dt) in (
            ((128, 129), Float16(0.25)), ((2^46, 2^46 + 1), 0.25),
        )
        @test_throws ArgumentError solve(DiscreteProblem(doubling, history, span; dt), FunctionMap())
    end

    @testset "A step wider than the endpoint tolerance is resolved" begin
        sol = solve(DiscreteProblem(doubling, history, (2^40, 2^40 + 1); dt = 0.25), FunctionMap())
        @test sol.t == [2.0^40 + k / 4 for k in 0:4]
        @test sol[x] == [1, 2, 4, 8, 16]
    end

    @testset "A solve-time rational step selects the time type" begin
        prob = DiscreteProblem(doubling, history, (0, 1); dt = Float16(0.25))
        sol = solve(prob, FunctionMap(); dt = 1 // 10)
        @test eltype(sol.t) === Rational{Int}
        @test sol.t == [0 // 1, 1 // 10, 1 // 5, 3 // 10, 2 // 5, 1 // 2, 3 // 5, 7 // 10, 4 // 5, 9 // 10, 1 // 1]
        @test sol[x] == [1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024]
    end

    sol = solve(DiscreteProblem(doubling, history, (0, 1)), FunctionMap())
    @test sol.t == [0, 1]
    @test sol[x] == [1, 2]
end

# Using defaults constructor
@parameters c = 10.0 nsteps = 400 δt = 0.1 β = 0.05 γ = 0.25
@variables S(t) = 990.0 I(t) = 10.0 R(t) = 0.0 R2(t)

infection2 = rate_to_proportion(β * c * I(k - 1) / (S(k - 1) + I(k - 1) + R(k - 1)), δt) *
    S(k - 1)
recovery2 = rate_to_proportion(γ, δt) * I(k - 1)

eqs2 = [
    S ~ S(k - 1) - infection2,
    I ~ I(k - 1) + infection2 - recovery2,
    R ~ R(k - 1) + recovery2,
]

@mtkcompile sys = System(
    eqs2, t, [S, I, R], [c, nsteps, δt, β, γ]
)
push!(ModelingToolkitBase.get_observed(sys), R2 ~ R)
sys = complete(sys)
@test ModelingToolkitBase.initial_conditions(sys) != Dict()

prob_map2 = DiscreteProblem(sys, [], tspan; guesses = [S(k - 1) => 1.0, R(k - 1) => 1.0, I(k - 1) => 1.0])
# prob_map2 = DiscreteProblem(sys, [S(k - 1) => S, I(k - 1) => I, R(k - 1) => R], tspan)
sol_map2 = solve(prob_map2, FunctionMap());

@test sol_map[[S(k - 1), I(k - 1), R(k - 1)]] ≈ sol_map2[[S(k - 1), I(k - 1), R(k - 1)]]
for p in parameters(sys)
    @test sol_map.prob.ps[p] ≈ sol_map2.prob.ps[p]
end
@test sol_map2[R2][begin:(end - 1)] == sol_map2[R(k - 1)][(begin + 1):end] ==
    sol_map2[R][begin:(end - 1)]
# Direct Implementation

function sir_map!(u_diff, u, p, t)
    (S, I, R) = u
    (β, c, γ, δt) = p
    N = S + I + R
    infection = rate_to_proportion(β * c * I / N, δt) * S
    recovery = rate_to_proportion(γ, δt) * I
    @inbounds begin
        u_diff[1] = S - infection
        u_diff[2] = I + infection - recovery
        u_diff[3] = R + recovery
    end
    return nothing
end;
u0 = sol_map2[[S, I, R], 1];
p = [0.05, 10.0, 0.25, 0.1];
prob_map = DiscreteProblem(sir_map!, u0, tspan, p);
sol_map2 = solve(prob_map, FunctionMap());

@test reduce(hcat, sol_map[[S, I, R]]) ≈ Array(sol_map2)

# Delayed difference equation
# @variables x(..) y(..) z(t)
# D1 = Difference(t; dt = 1.5)
# D2 = Difference(t; dt = 2)

# @test ModelingToolkit.is_delay_var(Symbolics.value(t), Symbolics.value(x(t - 2)))
# @test ModelingToolkit.is_delay_var(Symbolics.value(t), Symbolics.value(y(t - 1)))
# @test !ModelingToolkit.is_delay_var(Symbolics.value(t), Symbolics.value(z))
# @test_throws ErrorException ModelingToolkit.get_delay_val(Symbolics.value(t),
#     Symbolics.arguments(Symbolics.value(x(t +
#                                           2)))[1])
# @test_throws ErrorException z(t)

# # Equations
# eqs = [
#     D1(x(t)) ~ 0.4x(t) + 0.3x(t - 1.5) + 0.1x(t - 3),
#     D2(y(t)) ~ 0.3y(t) + 0.7y(t - 2) + 0.1z * h,
# ]

# # System
# @named sys = System(eqs, t, [x(t), x(t - 1.5), x(t - 3), y(t), y(t - 2), z], [])

# eqs2, max_delay = ModelingToolkit.linearize_eqs(sys; return_max_delay = true)

# @test max_delay[Symbolics.operation(Symbolics.value(x(t)))] ≈ 3
# @test max_delay[Symbolics.operation(Symbolics.value(y(t)))] ≈ 2

# linearized_eqs = [eqs
#     x(t - 3.0) ~ x(t - 1.5)
#     x(t - 1.5) ~ x(t)
#     y(t - 2.0) ~ y(t)]
# @test all(eqs2 .== linearized_eqs)

# observed variable handling
@variables x(t) RHS(t)
@parameters τ
@named fol = System(
    [x ~ (1 - x(k - 1)) / τ], t, [x, RHS], [τ]; observed = [RHS ~ (1 - x) / τ * h]
)
@test isequal(RHS, @nonamespace fol.RHS)
RHS2 = RHS
@unpack RHS = fol
@test isequal(RHS, RHS2)

# @testset "Preface tests" begin
#     using OrdinaryDiffEq
#     using Symbolics
#     using DiffEqBase: isinplace
#     using ModelingToolkit
#     using SymbolicUtils.Code
#     using SymbolicUtils: Sym

#     c = [0]
#     f = function f(c, d::Vector{Float64}, u::Vector{Float64}, p, t::Float64, dt::Float64)
#         c .= [c[1] + 1]
#         d .= randn(length(u))
#         nothing
#     end

#     dummy_identity(x, _) = x
#     @register_symbolic dummy_identity(x, y)

#     u0 = ones(5)
#     p0 = Float64[]
#     syms = [Symbol(:a, i) for i in 1:5]
#     syms_p = Symbol[]
#     dt = 0.1
#     @assert isinplace(f, 6)
#     wf = let c = c, buffer = similar(u0), u = similar(u0), p = similar(p0), dt = dt
#         t -> (f(c, buffer, u, p, t, dt); buffer)
#     end

#     num = hash(f) ⊻ length(u0) ⊻ length(p0)
#     buffername = Symbol(:fmi_buffer_, num)

#     Δ = DiscreteUpdate(t; dt = dt)
#     us = map(s -> (@variables $s(t))[1], syms)
#     ps = map(s -> (@variables $s(t))[1], syms_p)
#     buffer, = @variables $buffername[1:length(u0)]
#     dummy_var = Sym{Any}(:_) # this is safe because _ cannot be a rvalue in Julia

#     ss = Iterators.flatten((us, ps))
#     vv = Iterators.flatten((u0, p0))
#     defs = Dict{Any, Any}(s => v for (s, v) in zip(ss, vv))

#     preface = [Assignment(dummy_var, SetArray(true, term(getfield, wf, Meta.quot(:u)), us))
#         Assignment(dummy_var, SetArray(true, term(getfield, wf, Meta.quot(:p)), ps))
#         Assignment(buffer, term(wf, t))]
#     eqs = map(1:length(us)) do i
#         Δ(us[i]) ~ dummy_identity(buffer[i], us[i])
#     end

#     @mtkcompile sys = System(eqs, t, us, ps; defaults = defs, preface = preface)
#     prob = DiscreteProblem(sys, [], (0.0, 1.0))
#     sol = solve(prob, FunctionMap(); dt = dt)
#     @test c[1] + 1 == length(sol)
# end

@variables x(t) y(t) u(t)
if @isdefined(ModelingToolkit)
    eqs = [x ~ x(k - 1) + u, u ~ 1]
    @mtkcompile de = System(eqs, t)
    @reset de.observed = [ModelingToolkitBase.get_observed(de); [y ~ x + u]]
    de = complete(de)
else
    eqs = [x ~ x(k - 1) + u]
    @mtkcompile de = System(eqs, t) inputs = [u]
    @reset de.observed = [u ~ 1; ModelingToolkitBase.get_observed(de); y ~ x + u]
    filter!(!isequal(u), ModelingToolkitBase.get_ps(de))
    empty!(ModelingToolkitBase.get_inputs(de))
    de = complete(de)
end
prob = DiscreteProblem(de, [x(k - 1) => 0.0], (0, 10))
sol = solve(prob, FunctionMap())

@test sol[x] == 1:11

# Issue#2585
if @isdefined(ModelingToolkit)
    getdata(buffer, t) = buffer[mod1(Int(t), length(buffer))]
    @register_symbolic getdata(buffer::Vector, t)
    k = ShiftIndex(t)
    function SampledData(; name, buffer)
        L = length(buffer)
        pars = @parameters begin
            buffer[1:L] = buffer
        end
        @variables output(t) time(t)
        eqs = [
            time ~ time(k - 1) + 1
            output ~ getdata(buffer, time)
        ]
        return System(eqs, t; name)
    end
    function DiscSystem(; name, buffer)
        @named y_sys = SampledData(; buffer = buffer)
        pars = @parameters begin
            α = 0.5, [description = "alpha"]
            β = 0.5, [description = "beta"]
        end
        vars = @variables y(t) = 0.0 y_shk(t) = 0.0

        eqs = [
            y_shk ~ y_sys.output
            # y[t] = 0.5 * y[t - 1] + 0.5 * y[t + 1] + y_shk[t]
            y(k - 1) ~ α * y(k - 2) + (β * y(k) + y_shk(k - 1))
        ]

        return System(eqs, t, vars, pars; systems = [y_sys], name = name)
    end

    @test_nowarn @mtkcompile sys = DiscSystem(; buffer = ones(10))
end

@testset "Passing `nothing` to `u0`" begin
    @variables x(t) = 1
    k = ShiftIndex(t)
    @mtkcompile sys = System([x(k) ~ x(k - 1) + 1], t)
    prob = @test_nowarn DiscreteProblem(sys, nothing, (0.0, 1.0); missing_guess_value)
    sol = solve(prob, FunctionMap())
    @test SciMLBase.successful_retcode(sol)
end

@testset "Shifted array variables" begin
    @variables x(t)[1:2] y(t)[1:2]
    k = ShiftIndex(t)
    eqs = [
        x(k) ~ x(k - 1) + x(k - 2),
        y[1](k) ~ y[1](k - 1) + y[1](k - 2),
        y[2](k) ~ y[2](k - 1) + y[2](k - 2),
    ]
    @mtkcompile sys = System(eqs, t)
    prob = DiscreteProblem(
        sys,
        [
            x(k - 1) => ones(2), x(k - 2) => zeros(2), y[1](k - 1) => 1.0,
            y[1](k - 2) => 0.0, y[2](k - 1) => 1.0, y[2](k - 2) => 0.0,
        ],
        (0, 4)
    )
    @test all(isone, prob.u0)
    sol = solve(prob, FunctionMap())
    @test sol[[x..., y...]][end] == 8ones(4)
end

@testset "initial conditionsare totermed appropriately" begin
    @parameters σ ρ β q
    @variables x(t) y(t) z(t)
    k = ShiftIndex(t)
    p = [
        σ => 28.0,
        ρ => 10.0,
        β => 8 / 3,
    ]

    @mtkcompile discsys = System(
        [
            x ~ x(k - 1) * ρ + y(k - 2), y ~ y(k - 1) * σ - z(k - 2),
            z ~ z(k - 1) * β + x(k - 2),
        ],
        t; initial_conditions = [
            x => 1.0, y => 1.0, z => 1.0, x(k - 1) => 1.0,
            y(k - 1) => 1.0, z(k - 1) => 1.0,
        ]
    )
    discprob = DiscreteProblem(discsys, p, (0, 10); missing_guess_value)
    sol = solve(discprob, FunctionMap())
    @test SciMLBase.successful_retcode(sol)
end

@testset "`Shift(steps)` constructor" begin
    s = Shift(2)
    @test s.t === nothing
    @test s.steps == 2
end

@testset "`throw_invalid_operator` names non-derivative operators" begin
    @variables x(t)
    err = try
        ModelingToolkitBase.throw_invalid_operator(Shift(t)(x), x ~ Shift(t)(x), Shift)
    catch e
        e
    end
    @test err isa ModelingToolkitBase.InvalidSystemException
    @test occursin("difference variable", sprint(showerror, err))
end

import ModelingToolkitBase as MTKBase
import SymbolicUtils as SU

# An operator defined outside ModelingToolkitBase, such as a clock change of another package.
# Its term denotes the value at the current tick and is not entered by shifts.
struct LatestValue <: MTKBase.Operator end
(op::LatestValue)(x) = MTKBase.STerm(op, MTKBase.SArgsT((x,)); type = SU.symtype(x), shape = SU.shape(x))
SU.promote_symtype(::LatestValue, ::Type{T}) where {T} = T
SU.promote_shape(::LatestValue, @nospecialize(x::SU.ShapeT)) = x
Base.nameof(::LatestValue) = :LatestValue
SU.isbinop(::LatestValue) = false

@testset "Shifts are not distributed into operators other than `Shift` and `Differential`" begin
    @variables x(t) y(t)
    k = ShiftIndex(t)
    term = LatestValue()(x)
    @test isequal(MTKBase.distribute_shift(Shift(t, -1)(y + term)), y(k - 1) + term)
    @test isequal(MTKBase.distribute_shift(Shift(t, -1)(Sample(Clock(0.1))(x) + Hold(y))), Sample(Clock(0.1))(x) + Hold(y))
    @test isequal(MTKBase.distribute_shift(Shift(t, -1)(Shift(t, 1)(x))), x)
    @test isequal(MTKBase.distribute_shift(Shift(t, -1)(Differential(t)(x))), Differential(t)(Shift(t, -1)(x)))
end

@testset "`remake` of an integer `DiscreteProblem` with initialization data accepts fractions" begin
    # The integer `u0` of a `DiscreteProblem` without initialization data (e.g. a pure-jump
    # `JumpProblem`'s) is kept by `remake`; with initialization data, `u0` may become a float.
    k = ShiftIndex(t)
    @variables a(t) b(t)
    @parameters c
    @mtkcompile sys = System([a ~ a(k - 1) + 1, b ~ b(k - 1) + 1], t, [a, b], [c])
    prob = DiscreteProblem(sys, [a(k - 1) => 1, b(k - 1) => 2, c => 1.0], (0, 10); u0_eltype = Int)
    @test prob.f.initialization_data !== nothing
    x1 = unknowns(sys)[1]
    prob2 = remake(prob; u0 = [x1 => 5.5])
    @test prob2[x1] == 5.5
    @test eltype(state_values(prob2)) == Float64
end
