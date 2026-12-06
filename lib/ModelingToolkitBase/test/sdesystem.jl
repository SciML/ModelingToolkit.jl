using ModelingToolkitBase, StaticArrays, LinearAlgebra
using StochasticDiffEq, OrdinaryDiffEq, SparseArrays
using DiffEqNoiseProcess: NoiseWrapper
using Random, Test
using Setfield
using Statistics
# imported as tt because `t` is used extensively below
using ModelingToolkitBase: t_nounits as tt, D_nounits as D, MTKParameters
using Symbolics: value
using SymbolicIndexingInterface: variable_index
import SymbolicUtils as SU
import DiffEqNoiseProcess

# Define some variables
@parameters σ ρ β
@variables x(tt) y(tt) z(tt)

eqs = [
    D(x) ~ σ * (y - x),
    D(y) ~ x * (ρ - z) - y,
    D(z) ~ x * y - β * z,
]

noiseeqs = [
    0.1 * x,
    0.1 * y,
    0.1 * z,
]

# System -> SDESystem shorthand constructor
@named sys = System(eqs, tt, [x, y, z], [σ, ρ, β])

@named de = SDESystem(eqs, noiseeqs, tt, [x, y, z], [σ, ρ, β])
de = complete(de)
f = eval(generate_diffusion_function(de)[1])
@test f(ones(3), rand(3), nothing) == 0.1ones(3)

f = SDEFunction(de)
prob = SDEProblem(
    de, [unknowns(de) .=> [1.0, 0.0, 0.0]; parameters(de) .=> [10.0, 26.0, 2.33]],
    (0.0, 100.0)
)
sol = solve(prob, SRIW1(), seed = 1)

probexpr = SDEProblem(
    de, [unknowns(de) .=> [1.0, 0.0, 0.0]; parameters(de) .=> [10.0, 26.0, 2.33]],
    (0.0, 100.0)
)
solexpr = solve(eval(probexpr), SRIW1(), seed = 1)

@test all(x -> x == 0, Array(sol - solexpr))

noiseeqs_nd = [
    0.01 * x 0.01 * x * y 0.02 * x * z
    σ 0.01 * y 0.02 * x * z
    ρ β 0.01 * z
]
@named de = SDESystem(eqs, noiseeqs_nd, tt, [x, y, z], [σ, ρ, β])
de = complete(de)
f = eval(generate_diffusion_function(de)[1])
p = MTKParameters(de, [σ => 0.1, ρ => 0.2, β => 0.3])
@test f([1, 2, 3.0], p, nothing) == [
    0.01 * 1 0.01 * 1 * 2 0.02 * 1 * 3
    0.1 0.01 * 2 0.02 * 1 * 3
    0.2 0.3 0.01 * 3
]

f = eval(generate_diffusion_function(de)[2])
du = ones(3, 3)
f(du, [1, 2, 3.0], p, nothing)
@test du == [
    0.01 * 1 0.01 * 1 * 2 0.02 * 1 * 3
    0.1 0.01 * 2 0.02 * 1 * 3
    0.2 0.3 0.01 * 3
]

prob = SDEProblem(
    de, [x => 1.0, y => 0.0, z => 0.0, σ => 10.0, ρ => 26.0, β => 2.33],
    (0.0, 100.0), noise_rate_prototype = zeros(3, 3)
)
sol = solve(prob, EM(), dt = 0.001)

u0map = [
    x => 1.0,
    y => 0.0,
    z => 0.0,
]

parammap = [
    σ => 10.0,
    β => 26.0,
    ρ => 2.33,
]

prob = SDEProblem(de, [u0map; parammap], (0.0, 100.0))
@test prob.f.sys === de
@test size(prob.noise_rate_prototype) == (3, 3)
@test prob.noise_rate_prototype isa Matrix
sol = solve(prob, EM(), dt = 0.001)

prob = SDEProblem(de, [u0map; parammap], (0.0, 100.0), sparsenoise = true)
@test size(prob.noise_rate_prototype) == (3, 3)
@test prob.noise_rate_prototype isa SparseMatrixCSC
sol = solve(prob, EM(), dt = 0.001)

# Test eval_expression=false
function test_SDEFunction_no_eval()
    # Need to test within a function scope to trigger world age issues
    f = SDEFunction(de, eval_expression = false)
    p = MTKParameters(de, [σ => 10.0, ρ => 26.0, β => 2.33])
    return @test f([1.0, 0.0, 0.0], p, (0.0, 100.0)) ≈ [-10.0, 26.0, 0.0]
end
test_SDEFunction_no_eval()

# modelingtoolkitize and Ito <-> Stratonovich sense
seed = 10
Random.seed!(seed)

# simple 2D diagonal noise
u0 = rand(2)
t = randn()
trange = (0.0, 100.0)
p = [1.01, 0.87]
f1!(du, u, p, t) = (du .= p[1] * u)
σ1!(du, u, p, t) = (du .= p[2] * u)

prob = SDEProblem(f1!, σ1!, u0, trange, p)
# no correction
sys = modelingtoolkitize(prob)
fdrift = eval(generate_rhs(sys)[1])
fdif = eval(generate_diffusion_function(sys)[1])
@test fdrift(u0, p, t) == p[1] * u0
@test fdif(u0, p, t) == p[2] * u0
fdrift! = eval(generate_rhs(sys)[2])
fdif! = eval(generate_diffusion_function(sys)[2])
du = similar(u0)
fdrift!(du, u0, p, t)
@test du == p[1] * u0
fdif!(du, u0, p, t)
@test du == p[2] * u0

# Ito -> Strat
sys2 = stochastic_integral_transform(sys, -1 // 2)
fdrift = eval(generate_rhs(sys2)[1])
fdif = eval(generate_diffusion_function(sys2)[1])
@test fdrift(u0, p, t) == p[1] * u0 - 1 // 2 * p[2]^2 * u0
@test fdif(u0, p, t) == p[2] * u0
fdrift! = eval(generate_rhs(sys2)[2])
fdif! = eval(generate_diffusion_function(sys2)[2])
du = similar(u0)
fdrift!(du, u0, p, t)
@test du == p[1] * u0 - 1 // 2 * p[2]^2 * u0
fdif!(du, u0, p, t)
@test du == p[2] * u0

# Strat -> Ito
sys2 = stochastic_integral_transform(sys, 1 // 2)
fdrift = eval(generate_rhs(sys2)[1])
fdif = eval(generate_diffusion_function(sys2)[1])
@test fdrift(u0, p, t) == p[1] * u0 + 1 // 2 * p[2]^2 * u0
@test fdif(u0, p, t) == p[2] * u0
fdrift! = eval(generate_rhs(sys2)[2])
fdif! = eval(generate_diffusion_function(sys2)[2])
du = similar(u0)
fdrift!(du, u0, p, t)
@test du == p[1] * u0 + 1 // 2 * p[2]^2 * u0
fdif!(du, u0, p, t)
@test du == p[2] * u0

# somewhat complicated 1D without explicit parameters but with explicit time-dependence
f2!(du, u, p, t) = (du[1] = sin(t) + cos(u[1]))
σ2!(du, u, p, t) = (du[1] = pi + atan(u[1]))

u0 = rand(1)
prob = SDEProblem(f2!, σ2!, u0, trange)
# no correction
sys = modelingtoolkitize(prob)
fdrift = eval(generate_rhs(sys)[1])
fdif = eval(generate_diffusion_function(sys)[1])
@test fdrift(u0, p, t) == @. sin(t) + cos(u0)
@test fdif(u0, p, t) == pi .+ atan.(u0)
fdrift! = eval(generate_rhs(sys)[2])
fdif! = eval(generate_diffusion_function(sys)[2])
du = similar(u0)
fdrift!(du, u0, p, t)
@test du == @. sin(t) + cos(u0)
fdif!(du, u0, p, t)
@test du == pi .+ atan.(u0)

# Ito -> Strat
sys2 = stochastic_integral_transform(sys, -1 // 2)
fdrift = eval(generate_rhs(sys2)[1])
fdif = eval(generate_diffusion_function(sys2)[1])
@test fdrift(u0, p, t) == @. sin(t) + cos(u0) - 1 // 2 * 1 / (1 + u0^2) * (pi + atan(u0))
@test fdif(u0, p, t) == pi .+ atan.(u0)
fdrift! = eval(generate_rhs(sys2)[2])
fdif! = eval(generate_diffusion_function(sys2)[2])
du = similar(u0)
fdrift!(du, u0, p, t)
@test du == @. sin(t) + cos(u0) - 1 // 2 * 1 / (1 + u0^2) * (pi + atan(u0))
fdif!(du, u0, p, t)
@test du == pi .+ atan.(u0)

# Strat -> Ito
sys2 = stochastic_integral_transform(sys, 1 // 2)
fdrift = eval(generate_rhs(sys2)[1])
fdif = eval(generate_diffusion_function(sys2)[1])
@test fdrift(u0, p, t) ≈ @. sin(t) + cos(u0) + 1 // 2 * 1 / (1 + u0^2) * (pi + atan(u0))
@test fdif(u0, p, t) == pi .+ atan.(u0)
fdrift! = eval(generate_rhs(sys2)[2])
fdif! = eval(generate_diffusion_function(sys2)[2])
du = similar(u0)
fdrift!(du, u0, p, t)
@test du ≈ @. sin(t) + cos(u0) + 1 // 2 * 1 / (1 + u0^2) * (pi + atan(u0))
fdif!(du, u0, p, t)
@test du == pi .+ atan.(u0)

# 2D diagonal noise with mixing terms (no parameters, no time-dependence)
u0 = rand(2)
t = randn()
function f3!(du, u, p, t)
    du[1] = u[1] / 2
    du[2] = u[2] / 2
    return nothing
end
function σ3!(du, u, p, t)
    du[1] = u[2]
    du[2] = u[1]
    return nothing
end

prob = SDEProblem(f3!, σ3!, u0, trange, p)
# no correction
sys = modelingtoolkitize(prob)
fdrift = eval(generate_rhs(sys)[1])
fdif = eval(generate_diffusion_function(sys)[1])
@test fdrift(u0, p, t) == u0 / 2
@test fdif(u0, p, t) == reverse(u0)
fdrift! = eval(generate_rhs(sys)[2])
fdif! = eval(generate_diffusion_function(sys)[2])
du = similar(u0)
fdrift!(du, u0, p, t)
@test du == u0 / 2
fdif!(du, u0, p, t)
@test du == reverse(u0)

# Ito -> Strat
sys2 = stochastic_integral_transform(sys, -1 // 2)
fdrift = eval(generate_rhs(sys2)[1])
fdif = eval(generate_diffusion_function(sys2)[1])
@test fdrift(u0, p, t) == u0 * 0
@test fdif(u0, p, t) == reverse(u0)
fdrift! = eval(generate_rhs(sys2)[2])
fdif! = eval(generate_diffusion_function(sys2)[2])
du = similar(u0)
fdrift!(du, u0, p, t)
@test du == u0 * 0
fdif!(du, u0, p, t)
@test du == reverse(u0)

# Strat -> Ito
sys2 = stochastic_integral_transform(sys, 1 // 2)
fdrift = eval(generate_rhs(sys2)[1])
fdif = eval(generate_diffusion_function(sys2)[1])
@test fdrift(u0, p, t) == u0
@test fdif(u0, p, t) == reverse(u0)
fdrift! = eval(generate_rhs(sys2)[2])
fdif! = eval(generate_diffusion_function(sys2)[2])
du = similar(u0)
fdrift!(du, u0, p, t)
@test du == u0
fdif!(du, u0, p, t)
@test du == reverse(u0)

# simple 2D diagonal noise oop
u0 = rand(2)
t = randn()
p = [1.01, 0.87]
f1(u, p, t) = p[1] * u
σ1(u, p, t) = p[2] * u

prob = SDEProblem(f1, σ1, u0, trange, p)
# no correction
sys = modelingtoolkitize(prob)
fdrift = eval(generate_rhs(sys)[1])
fdif = eval(generate_diffusion_function(sys)[1])
@test fdrift(u0, p, t) == p[1] * u0
@test fdif(u0, p, t) == p[2] * u0
fdrift! = eval(generate_rhs(sys)[2])
fdif! = eval(generate_diffusion_function(sys)[2])
du = similar(u0)
fdrift!(du, u0, p, t)
@test du == p[1] * u0
fdif!(du, u0, p, t)
@test du == p[2] * u0

# Ito -> Strat
sys2 = stochastic_integral_transform(sys, -1 // 2)
fdrift = eval(generate_rhs(sys2)[1])
fdif = eval(generate_diffusion_function(sys2)[1])
@test fdrift(u0, p, t) == p[1] * u0 - 1 // 2 * p[2]^2 * u0
@test fdif(u0, p, t) == p[2] * u0
fdrift! = eval(generate_rhs(sys2)[2])
fdif! = eval(generate_diffusion_function(sys2)[2])
du = similar(u0)
fdrift!(du, u0, p, t)
@test du == p[1] * u0 - 1 // 2 * p[2]^2 * u0
fdif!(du, u0, p, t)
@test du == p[2] * u0

# Strat -> Ito
sys2 = stochastic_integral_transform(sys, 1 // 2)
fdrift = eval(generate_rhs(sys2)[1])
fdif = eval(generate_diffusion_function(sys2)[1])
@test fdrift(u0, p, t) == p[1] * u0 + 1 // 2 * p[2]^2 * u0
@test fdif(u0, p, t) == p[2] * u0
fdrift! = eval(generate_rhs(sys2)[2])
fdif! = eval(generate_diffusion_function(sys2)[2])
du = similar(u0)
fdrift!(du, u0, p, t)
@test du == p[1] * u0 + 1 // 2 * p[2]^2 * u0
fdif!(du, u0, p, t)
@test du == p[2] * u0

# non-diagonal noise
u0 = rand(2)
t = randn()
p = [1.01, 0.3, 0.6, 1.2, 0.2]
f4!(du, u, p, t) = du .= p[1] * u
function g4!(du, u, p, t)
    du[1, 1] = p[2] * u[1]
    du[1, 2] = p[3] * u[1]
    du[2, 1] = p[4] * u[1]
    du[2, 2] = p[5] * u[2]
    return nothing
end

prob = SDEProblem(f4!, g4!, u0, trange, noise_rate_prototype = zeros(2, 2), p)
# no correction
sys = modelingtoolkitize(prob)
fdrift = eval(generate_rhs(sys)[1])
fdif = eval(generate_diffusion_function(sys)[1])
@test fdrift(u0, p, t) == p[1] * u0
@test fdif(u0, p, t) == [
    p[2] * u0[1] p[3] * u0[1]
    p[4] * u0[1] p[5] * u0[2]
]
fdrift! = eval(generate_rhs(sys)[2])
fdif! = eval(generate_diffusion_function(sys)[2])
du = similar(u0)
fdrift!(du, u0, p, t)
@test du == p[1] * u0
du = similar(u0, size(prob.noise_rate_prototype))
fdif!(du, u0, p, t)
@test du == [
    p[2] * u0[1] p[3] * u0[1]
    p[4] * u0[1] p[5] * u0[2]
]

# Ito -> Strat
sys2 = stochastic_integral_transform(sys, -1 // 2)
fdrift = eval(generate_rhs(sys2)[1])
fdif = eval(generate_diffusion_function(sys2)[1])
@test fdrift(u0, p, t) ≈ [
    p[1] * u0[1] - 1 // 2 * (p[2]^2 * u0[1] + p[3]^2 * u0[1]),
    p[1] * u0[2] - 1 // 2 * (p[2] * p[4] * u0[1] + p[5]^2 * u0[2]),
]
@test fdif(u0, p, t) == [
    p[2] * u0[1] p[3] * u0[1]
    p[4] * u0[1] p[5] * u0[2]
]
fdrift! = eval(generate_rhs(sys2)[2])
fdif! = eval(generate_diffusion_function(sys2)[2])
du = similar(u0)
fdrift!(du, u0, p, t)
@test du ≈ [
    p[1] * u0[1] - 1 // 2 * (p[2]^2 * u0[1] + p[3]^2 * u0[1]),
    p[1] * u0[2] - 1 // 2 * (p[2] * p[4] * u0[1] + p[5]^2 * u0[2]),
]
du = similar(u0, size(prob.noise_rate_prototype))
fdif!(du, u0, p, t)
@test du == [
    p[2] * u0[1] p[3] * u0[1]
    p[4] * u0[1] p[5] * u0[2]
]

# Strat -> Ito
sys2 = stochastic_integral_transform(sys, 1 // 2)
fdrift = eval(generate_rhs(sys2)[1])
fdif = eval(generate_diffusion_function(sys2)[1])
@test fdrift(u0, p, t) ≈ [
    p[1] * u0[1] + 1 // 2 * (p[2]^2 * u0[1] + p[3]^2 * u0[1]),
    p[1] * u0[2] + 1 // 2 * (p[2] * p[4] * u0[1] + p[5]^2 * u0[2]),
]
@test fdif(u0, p, t) == [
    p[2] * u0[1] p[3] * u0[1]
    p[4] * u0[1] p[5] * u0[2]
]
fdrift! = eval(generate_rhs(sys2)[2])
fdif! = eval(generate_diffusion_function(sys2)[2])
du = similar(u0)
fdrift!(du, u0, p, t)
@test du ≈ [
    p[1] * u0[1] + 1 // 2 * (p[2]^2 * u0[1] + p[3]^2 * u0[1]),
    p[1] * u0[2] + 1 // 2 * (p[2] * p[4] * u0[1] + p[5]^2 * u0[2]),
]
du = similar(u0, size(prob.noise_rate_prototype))
fdif!(du, u0, p, t)
@test du == [
    p[2] * u0[1] p[3] * u0[1]
    p[4] * u0[1] p[5] * u0[2]
]

# non-diagonal noise: Torus -- Strat and Ito are identical
u0 = rand(2)
t = randn()
p = rand(1)
f5!(du, u, p, t) = du .= false
function g5!(du, u, p, t)
    du[1, 1] = cos(p[1]) * sin(u[1])
    du[1, 2] = cos(p[1]) * cos(u[1])
    du[1, 3] = -sin(p[1]) * sin(u[2])
    du[1, 4] = -sin(p[1]) * cos(u[2])
    du[2, 1] = sin(p[1]) * sin(u[1])
    du[2, 2] = sin(p[1]) * cos(u[1])
    du[2, 3] = cos(p[1]) * sin(u[2])
    du[2, 4] = cos(p[1]) * cos(u[2])
    return nothing
end

prob = SDEProblem(f5!, g5!, u0, trange, noise_rate_prototype = zeros(2, 4), p)
# no correction
sys = modelingtoolkitize(prob)
fdrift = eval(generate_rhs(sys)[1])
fdif = eval(generate_diffusion_function(sys)[1])
@test fdrift(u0, p, t) == 0 * u0
@test fdif(u0, p, t) ==
    [
    cos(p[1]) * sin(u0[1]) cos(p[1]) * cos(u0[1]) -sin(p[1]) * sin(u0[2]) -sin(p[1]) * cos(u0[2])
    sin(p[1]) * sin(u0[1]) sin(p[1]) * cos(u0[1]) cos(p[1]) * sin(u0[2]) cos(p[1]) * cos(u0[2])
]
fdrift! = eval(generate_rhs(sys)[2])
fdif! = eval(generate_diffusion_function(sys)[2])
du = similar(u0)
fdrift!(du, u0, p, t)
@test du == 0 * u0
du = similar(u0, size(prob.noise_rate_prototype))
fdif!(du, u0, p, t)
@test du ==
    [
    cos(p[1]) * sin(u0[1]) cos(p[1]) * cos(u0[1]) -sin(p[1]) * sin(u0[2]) -sin(p[1]) * cos(u0[2])
    sin(p[1]) * sin(u0[1]) sin(p[1]) * cos(u0[1]) cos(p[1]) * sin(u0[2]) cos(p[1]) * cos(u0[2])
]

# Ito -> Strat
sys2 = stochastic_integral_transform(sys, -1 // 2)
fdrift = eval(generate_rhs(sys2)[1])
fdif = eval(generate_diffusion_function(sys2)[1])
@test fdrift(u0, p, t) == 0 * u0
@test fdif(u0, p, t) ==
    [
    cos(p[1]) * sin(u0[1]) cos(p[1]) * cos(u0[1]) -sin(p[1]) * sin(u0[2]) -sin(p[1]) * cos(u0[2])
    sin(p[1]) * sin(u0[1]) sin(p[1]) * cos(u0[1]) cos(p[1]) * sin(u0[2]) cos(p[1]) * cos(u0[2])
]
fdrift! = eval(generate_rhs(sys2)[2])
fdif! = eval(generate_diffusion_function(sys2)[2])
du = similar(u0)
fdrift!(du, u0, p, t)
@test du == 0 * u0
du = similar(u0, size(prob.noise_rate_prototype))
fdif!(du, u0, p, t)
@test du ==
    [
    cos(p[1]) * sin(u0[1]) cos(p[1]) * cos(u0[1]) -sin(p[1]) * sin(u0[2]) -sin(p[1]) * cos(u0[2])
    sin(p[1]) * sin(u0[1]) sin(p[1]) * cos(u0[1]) cos(p[1]) * sin(u0[2]) cos(p[1]) * cos(u0[2])
]

# Strat -> Ito
sys2 = stochastic_integral_transform(sys, 1 // 2)
fdrift = eval(generate_rhs(sys2)[1])
fdif = eval(generate_diffusion_function(sys2)[1])
@test fdrift(u0, p, t) == 0 * u0
@test fdif(u0, p, t) ==
    [
    cos(p[1]) * sin(u0[1]) cos(p[1]) * cos(u0[1]) -sin(p[1]) * sin(u0[2]) -sin(p[1]) * cos(u0[2])
    sin(p[1]) * sin(u0[1]) sin(p[1]) * cos(u0[1]) cos(p[1]) * sin(u0[2]) cos(p[1]) * cos(u0[2])
]
fdrift! = eval(generate_rhs(sys2)[2])
fdif! = eval(generate_diffusion_function(sys2)[2])
du = similar(u0)
fdrift!(du, u0, p, t)
@test du == 0 * u0
du = similar(u0, size(prob.noise_rate_prototype))
fdif!(du, u0, p, t)
@test du ==
    [
    cos(p[1]) * sin(u0[1]) cos(p[1]) * cos(u0[1]) -sin(p[1]) * sin(u0[2]) -sin(p[1]) * cos(u0[2])
    sin(p[1]) * sin(u0[1]) sin(p[1]) * cos(u0[1]) cos(p[1]) * sin(u0[2]) cos(p[1]) * cos(u0[2])
]

# issue #819
@testset "Combined system name collisions" begin
    @independent_variables t
    D = Differential(t)
    eqs_short = [
        D(x) ~ σ * (y - x),
        D(y) ~ x * (ρ - z) - y,
    ]
    noise_eqs = [
        y - x
        x - y
    ]
    sys1 = SDESystem(eqs_short, noise_eqs, t, [x, y, z], [σ, ρ, β], name = :sys1)
    sys2 = SDESystem(eqs_short, noise_eqs, t, [x, y, z], [σ, ρ, β], name = :sys1)
    @test_throws ModelingToolkitBase.NonUniqueSubsystemsError SDESystem(
        [sys2.y ~ sys1.z], [sys2.y], t, [], [],
        systems = [sys1, sys2], name = :foo
    )
end

# observed variable handling
@variables x(tt) RHS(tt)
@parameters τ
@named fol = SDESystem(
    [D(x) ~ (1 - x) / τ], [x], tt, [x], [τ];
    observed = [RHS ~ (1 - x) / τ]
)
@test isequal(RHS, @nonamespace fol.RHS)
RHS2 = RHS
@unpack RHS = fol
@test isequal(RHS, RHS2)

# issue #1644
using ModelingToolkitBase: rename
eqs = [D(x) ~ x]
noiseeqs = [0.1 * x]
@named de = SDESystem(eqs, noiseeqs, tt, [x], [])
@test nameof(rename(de, :newname)) == :newname

@testset "observed functionality" begin
    @parameters α β
    @variables x(tt) y(tt) z(tt)
    @variables weight(tt)

    eqs = [D(x) ~ α * x]
    noiseeqs = [β * x]
    dt = 1 // 2^(7)
    x0 = 0.1

    u0map = [
        x => x0,
    ]

    parammap = [
        α => 1.5,
        β => 1.0,
    ]

    @named de = SDESystem(eqs, noiseeqs, tt, [x], [α, β], observed = [weight ~ x * 10])
    de = complete(de)
    prob = SDEProblem(de, [u0map; parammap], (0.0, 1.0))
    sol = solve(prob, EM(), dt = dt)
    @test observed(de) == [weight ~ x * 10]
    @test sol[weight] == 10 * sol[x]

    @named ode = System(eqs, tt, [x], [α, β], observed = [weight ~ x * 10])
    ode = complete(ode)
    odeprob = ODEProblem(ode, [u0map; parammap], (0.0, 1.0))
    solode = solve(odeprob, Tsit5())
    @test observed(ode) == [weight ~ x * 10]
    @test solode[weight] == 10 * solode[x]
end

@testset "Measure Transformation for variance reduction" begin
    @parameters α β
    @variables x(tt) y(tt) z(tt)

    # Evaluate Exp [(X_T)^2]
    # SDE: X_t = x + \int_0^t α X_z dz + \int_0^t b X_z dW_z
    eqs = [D(x) ~ α * x]
    noiseeqs = [β * x]

    @named de = SDESystem(eqs, noiseeqs, tt, [x], [α, β])
    de = complete(de)
    g(x) = x[1]^2
    dt = 1 // 2^(7)
    x0 = 0.1

    ## Standard approach
    # EM with 1`000 trajectories for stepsize 2^-7
    u0map = [
        x => x0,
    ]

    parammap = [
        α => 1.5,
        β => 1.0,
    ]

    prob = SDEProblem(de, [u0map; parammap], (0.0, 1.0))

    @static if pkgversion(SciMLBase) < v"3"
        function prob_func(prob, i, repeat)
            remake(prob, seed = seeds[i])
        end
    else
        function prob_func(prob, ctx)
            remake(prob, seed = seeds[ctx.sim_id])
        end
    end
    numtraj = Int(1.0e3)
    seed = 100
    Random.seed!(seed)
    seeds = rand(UInt, numtraj)

    ensemble_prob = EnsembleProblem(
        prob;
        output_func = (sol, ctx) -> (g(sol.u[end]), false),
        prob_func = prob_func
    )

    sim = solve(ensemble_prob, EM(), dt = dt, trajectories = numtraj)
    μ = mean(sim)
    σ = std(sim) / sqrt(numtraj)

    ## Variance reduction method
    u = x
    demod = complete(ModelingToolkitBase.Girsanov_transform(de, u; θ0 = 0.1))

    probmod = SDEProblem(demod, [u0map; parammap], (0.0, 1.0))

    ensemble_probmod = EnsembleProblem(
        probmod;
        output_func = (sol, ctx) -> (
            g(sol[x][end]) *
                sol[demod.weight][end],
            false,
        ),
        prob_func = prob_func
    )

    simmod = solve(ensemble_probmod, EM(), dt = dt, trajectories = numtraj)
    μmod = mean(simmod)
    σmod = std(simmod) / sqrt(numtraj)

    display("μ = $(round(μ, digits = 2)) ± $(round(σ, digits = 2))")
    display("μmod = $(round(μmod, digits = 2)) ± $(round(σmod, digits = 2))")

    @test μ ≈ μmod atol = 2σ
    @test σ > σmod
end

sts = @variables x(tt) y(tt) z(tt)
ps = @parameters σ ρ
@brownians β η
s = 0.001
β *= s
η *= s

eqs = [
    D(x) ~ σ * (y - x) + x * β,
    D(y) ~ x * (ρ - z) - y + y * β + x * η,
    D(z) ~ x * y - β * z + (x * z) * β,
]
@named sys1 = System(eqs, tt)
sys1 = mtkcompile(sys1)

drift_eqs = [
    D(x) ~ σ * (y - x),
    D(y) ~ x * (ρ - z) - y,
    D(z) ~ x * y,
]

diffusion_eqs = [
    s * x 0
    s * y s * x
    (s * x * z) - s * z 0
]

sys2 = SDESystem(drift_eqs, diffusion_eqs, tt, sts, ps, name = :sys1)
sys2 = complete(sys2)

@test issetequal(ModelingToolkitBase.get_noise_eqs(sys1), ModelingToolkitBase.get_noise_eqs(sys2))

prob = SDEProblem(
    sys1, [sts .=> [1.0, 0.0, 0.0]; ps .=> [10.0, 26.0]],
    (0.0, 100.0)
)
solve(prob, LambaEulerHeun(), seed = 1)

# Test ill-formed due to more equations than states in noise equations

@independent_variables t
@parameters p d
@variables X(t)
eqs = [D(X) ~ p - d * X]
noise_eqs = [sqrt(p), -sqrt(d * X)]
@test_throws ModelingToolkitBase.IllFormedNoiseEquationsError SDESystem(
    eqs, noise_eqs, t, [X], [p, d]; name = :ssys
)

noise_eqs = reshape([sqrt(p), -sqrt(d * X)], 1, 2)
ssys = SDESystem(eqs, noise_eqs, t, [X], [p, d]; name = :ssys)

# SDEProblem construction with StaticArrays
# Issue#2814
@parameters p d
@variables x(tt)
@brownians a
eqs = [D(x) ~ p - d * x + a * sqrt(p)]
@mtkcompile sys = System(eqs, tt)
u0 = @SVector[x => 10.0]
tspan = (0.0, 10.0)
ps = @SVector[p => 5.0, d => 0.5]
sprob = SDEProblem(sys, [u0; ps], tspan)
@test !isinplace(sprob)
@test !isinplace(sprob.f)
@test_nowarn solve(sprob, ImplicitEM())

# Ensure diagonal noise generates vector noise function
@variables y(tt)
@brownians b
eqs = [
    D(x) ~ p - d * x + a * sqrt(p)
    D(y) ~ p - d * y + b * sqrt(d)
]
@mtkcompile sys = System(eqs, tt)
u0 = @SVector[x => 10.0, y => 20.0]
tspan = (0.0, 10.0)
ps = @SVector[p => 5.0, d => 0.5]
sprob = SDEProblem(sys, [u0; ps], tspan)
@test sprob.f.g(sprob.u0, sprob.p, sprob.tspan[1]) isa SVector{2, Float64}
@test_nowarn solve(sprob, ImplicitEM())

let
    @parameters σ ρ β
    @variables x(t) y(t) z(t)
    @brownians a
    eqs = [
        D(x) ~ σ * (y - x) + 0.1a * x,
        D(y) ~ x * (ρ - z) - y + 0.1a * y,
        D(z) ~ x * y - β * z + 0.1a * z,
    ]

    @mtkcompile de = System(eqs, t)

    u0map = [
        x => 1.0,
        y => 0.0,
        z => 0.0,
    ]

    parammap = [
        σ => 10.0,
        β => 26.0,
        ρ => 2.33,
    ]
    prob = SDEProblem(de, [u0map; parammap], (0.0, 100.0))
    # TODO: re-enable this when we support scalar noise
    @test solve(prob, SOSRI()).retcode == ReturnCode.Success
end

let # test to make sure that scalar noise always receive the same kicks
    @variables x(t) y(t)
    @brownians a
    eqs = [
        D(x) ~ a,
        D(y) ~ a,
    ]

    @mtkcompile de = System(eqs, t)
    prob = SDEProblem(de, [x => 0, y => 0], (0.0, 10.0))
    sol = solve(prob, SOSRI())
    @test sol.u[end][1] == sol.u[end][2]
end

let # test that diagonal noise is correctly handled
    @parameters σ ρ β
    @variables x(t) y(t) z(t)
    @brownians a b c
    eqs = [
        D(x) ~ σ * (y - x) + 0.1a * x,
        D(y) ~ x * (ρ - z) - y + 0.1b * y,
        D(z) ~ x * y - β * z + 0.1c * z,
    ]

    @mtkcompile de = System(eqs, t)

    u0map = [
        x => 1.0,
        y => 0.0,
        z => 0.0,
    ]

    parammap = [
        σ => 10.0,
        β => 26.0,
        ρ => 2.33,
    ]

    prob = SDEProblem(de, [u0map; parammap], (0.0, 100.0))
    # SOSRI only works for diagonal and scalar noise
    @test solve(prob, SOSRI()).retcode == ReturnCode.Success
end

@testset "Non-diagonal noise check" begin
    @parameters σ ρ β
    @variables x(tt) y(tt) z(tt)
    @brownians a b c d e f
    eqs = [
        D(x) ~ σ * (y - x) + 0.1a * x + d,
        D(y) ~ x * (ρ - z) - y + 0.1b * y + e,
        D(z) ~ x * y - β * z + 0.1c * z + f,
    ]
    @mtkcompile de = System(eqs, tt)

    u0map = [
        x => 1.0,
        y => 0.0,
        z => 0.0,
    ]

    parammap = [
        σ => 10.0,
        β => 26.0,
        ρ => 2.33,
    ]

    prob = SDEProblem(de, [u0map; parammap], (0.0, 100.0); seed = 42)
    # SOSRI only works for diagonal and scalar noise
    @test_throws ErrorException solve(prob, SOSRI()).retcode == ReturnCode.Success
    # ImplicitEM does work for non-diagonal noise
    @test solve(prob, ImplicitEM()).retcode == ReturnCode.Success
    @test size(ModelingToolkitBase.get_noise_eqs(de)) == (3, 6)
end

@testset "Diagonal noise, less brownians than equations" begin
    @parameters σ ρ β
    @variables x(tt) y(tt) z(tt)
    @brownians a b
    eqs = [
        D(x) ~ σ * (y - x) + 0.1a * x,     # One brownian
        D(y) ~ x * (ρ - z) - y + 0.1b * y, # Another brownian
        D(z) ~ x * y - β * z,
    ]              # no brownians -- still diagonal
    @mtkcompile de = System(eqs, tt)

    u0map = [
        x => 1.0,
        y => 0.0,
        z => 0.0,
    ]

    parammap = [
        σ => 10.0,
        β => 26.0,
        ρ => 2.33,
    ]

    prob = SDEProblem(de, [u0map; parammap], (0.0, 100.0))
    @test solve(prob, SOSRI()).retcode == ReturnCode.Success
end

@testset "Passing `nothing` to `u0`" begin
    @variables x(t) = 1
    @brownians b
    @mtkcompile sys = System([D(x) ~ x + b], t)
    prob = @test_nowarn SDEProblem(sys, nothing, (0.0, 1.0))
    @test_nowarn solve(prob, ImplicitEM())
end

if @isdefined(ModelingToolkit)
    @testset "Issue#3212: Noise dependent on observed" begin
        sts = @variables begin
            x(t) = 1.0
            input(t)
            [input = true]
        end
        ps = @parameters a = 2
        browns = @brownians η

        eqs = [
            D(x) ~ -a * x + (input + 1) * η
            input ~ 0.0
        ]

        sys = System(eqs, t, sts, ps, browns; name = :name)
        sys = mtkcompile(sys)
        @test value.(ModelingToolkitBase.get_noise_eqs(sys)) ≈ [1.0]
        prob = SDEProblem(sys, [], (0.0, 1.0))
        @test_nowarn solve(prob, RKMil())
    end

    @testset "Observed variables retained after `mtkcompile`" begin
        @variables x(t) y(t) z(t)
        @brownians a
        @mtkcompile sys = System([D(x) ~ x + a, D(y) ~ y + a, z ~ x + y], t)
        @test length(observed(sys)) == 1
        prob = SDEProblem(sys, [x => 1.0, y => 1.0], (0.0, 1.0))
        @test prob[z] ≈ 2.0
    end
end

@testset "SDESystem to System" begin
    @variables x(t) y(t) z(t)
    @testset "Scalar noise" begin
        @named sys = SDESystem(
            [D(x) ~ x, D(y) ~ y, z ~ x + y], [x, y, 3],
            t, [x, y, z], [], is_scalar_noise = true
        )
        odesys = noise_to_brownians(sys)
        vs = SU.search_variables(equations(odesys))
        nbrownian = count(
            v -> ModelingToolkitBase.getvariabletype(v) == ModelingToolkitBase.BROWNIAN, vs
        )
        @test length(brownians(odesys)) == 3
        @test nbrownian == 3
        for eq in equations(odesys)
            ModelingToolkitBase.isdiffeq(eq) || continue
            @test length(arguments(eq.rhs)) == 4
        end
    end

    @testset "Non-scalar vector noise" begin
        @named sys = SDESystem(
            [D(x) ~ x, D(y) ~ y, z ~ x + y], [x; y; 0;;],
            t, [x, y, z], []; is_scalar_noise = false
        )
        odesys = noise_to_brownians(sys)
        vs = SU.search_variables(equations(odesys))
        nbrownian = count(
            v -> ModelingToolkitBase.getvariabletype(v) == ModelingToolkitBase.BROWNIAN, vs
        )
        @test nbrownian == 1
        for eq in equations(odesys)
            ModelingToolkitBase.isdiffeq(eq) || continue
            @test length(arguments(eq.rhs)) == 2
        end
    end

    @testset "Matrix noise" begin
        noiseeqs = [
            x + y y + z z + x
            2y 2z 2x
            z + 1 x + 1 y + 1
        ]
        @named sys = SDESystem([D(x) ~ x, D(y) ~ y, D(z) ~ z], noiseeqs, t, [x, y, z], [])
        odesys = noise_to_brownians(sys)
        vs = SU.search_variables(equations(odesys))
        nbrownian = count(
            v -> ModelingToolkitBase.getvariabletype(v) == ModelingToolkitBase.BROWNIAN, vs
        )
        @test nbrownian == 3
        for eq in equations(odesys)
            @test length(arguments(eq.rhs)) == 4
        end
    end
end

if @isdefined(ModelingToolkit)
    @testset "`mtkcompile(::SDESystem)`" begin
        @variables x(t) y(t)
        @mtkcompile sys = SDESystem(
            [D(x) ~ x, y ~ 2x], [x, 0], t, [x, y], []
        )
        @test length(equations(sys)) == 1
        @test length(ModelingToolkitBase.get_noise_eqs(sys)) == 1
        @test length(observed(sys)) == 1
    end
end

# Test validating types of states
@testset "Validate input types" begin
    @parameters p d
    @variables X(t)::Int64
    @brownians z
    eq2 = D(X) ~ p - d * X + z
    @test_throws ModelingToolkitBase.ContinuousOperatorDiscreteArgumentError @mtkcompile ssys = System(
        [eq2], t
    )
    noiseeq = [1]
    @test_throws ModelingToolkitBase.ContinuousOperatorDiscreteArgumentError @named ssys = SDESystem(
        [eq2], [noiseeq], t
    )
end

@testset "SDEFunctionExpr" begin
    @parameters σ ρ β
    @variables x(tt) y(tt) z(tt)

    eqs = [
        D(x) ~ σ * (y - x),
        D(y) ~ x * (ρ - z) - y,
        D(z) ~ x * y - β * z,
    ]

    noiseeqs = [
        0.1 * x,
        0.1 * y,
        0.1 * z,
    ]

    @named sys = System(eqs, tt, [x, y, z], [σ, ρ, β])

    @named de = SDESystem(eqs, noiseeqs, tt, [x, y, z], [σ, ρ, β])
    de = complete(de)

    f = SDEFunction(de; expression = Val{true})
    @test f isa Expr

    @testset "Configuration Tests" begin
        # Test with `tgrad`
        f_tgrad = SDEFunction(de; tgrad = true, expression = Val{true})
        @test f_tgrad isa Expr

        # Test with `jac`
        f_jac = SDEFunction(de; jac = true, expression = Val{true})
        @test f_jac isa Expr

        # Test with sparse Jacobian
        f_sparse = SDEFunction(de; sparse = true, expression = Val{true})
        @test f_sparse isa Expr
    end

    @testset "Ordering Tests" begin
        dvs = [z, y, x]
        ps = [β, ρ, σ]
        f_order = SDEFunction(de; expression = Val{true})
        @test f_order isa Expr
    end
end

@testset "Error when constructing SDEProblem without `mtkcompile`" begin
    @parameters σ ρ β
    @variables x(tt) y(tt) z(tt)
    @brownians a
    eqs = [
        D(x) ~ σ * (y - x) + 0.1a * x,
        D(y) ~ x * (ρ - z) - y + 0.1a * y,
        D(z) ~ x * y - β * z + 0.1a * z,
    ]

    @named de = System(eqs, t)
    de = complete(de)

    u0map = [x => 1.0, y => 0.0, z => 0.0]
    parammap = [σ => 10.0, β => 26.0, ρ => 2.33]

    @test_throws ["Brownian", "mtkcompile"] SDEProblem(
        de, [u0map; parammap], (0.0, 100.0)
    )
    de = mtkcompile(de)
    @test SDEProblem(de, [u0map; parammap], (0.0, 100.0)) isa SDEProblem
end

@testset "`@brownian` is deprecated" begin
    @test_deprecated @brownian a b c

    @brownian p q
    @test ModelingToolkitBase.isbrownian(p)
    @test ModelingToolkitBase.isbrownian(q)
end

@testset "noise kwarg propagation (issue #3664)" begin
    @parameters σ ρ β
    @variables x(tt) y(tt) z(tt)

    u0 = [1.0, 0.0, 0.0]
    T = (0.0, 5.0)

    eqs = [
        D(x) ~ σ * (y - x),
        D(y) ~ x * (ρ - z) - y,
        D(z) ~ x * y - β * z,
    ]
    noiseeqs = [
        3.0,
        3.0,
        3.0,
    ]
    @mtkbuild sde_lorentz = SDESystem(eqs, noiseeqs, tt, [x, y, z], [σ, ρ, β])
    parammap = [σ, ρ, β] .=> [10, 28.0, 8 / 3]

    # Test that user-provided noise is respected
    Random.seed!(1)
    noise1 = StochasticDiffEq.RealWienerProcess(0.0, 0.0, 0.0; save_everystep = true)
    u0_dict = Dict(unknowns(sde_lorentz) .=> u0)
    prob1 = SDEProblem(sde_lorentz, merge(u0_dict, Dict(parammap)), T; noise = noise1)
    # Use fixed-step solver to ensure deterministic timesteps for NoiseWrapper comparison
    sol1 = solve(prob1, EM(), dt = 0.01)

    # Verify noise was actually used (curW should be modified)
    @test noise1.curW != 0.0

    # Test that using the same noise via NoiseWrapper gives deterministic results
    # Must wrap sol1.W (the solved noise) since StochasticDiffEq copies the noise process
    # Use fixed-step solver since adaptive solvers may take different timesteps
    noise2 = NoiseWrapper(sol1.W)
    prob2 = SDEProblem(sde_lorentz, merge(u0_dict, Dict(parammap)), T; noise = noise2)
    sol2 = solve(prob2, EM(), dt = 0.01)

    # Same noise should give same results
    @test sol1.u[end] ≈ sol2.u[end]

    # Test that without providing noise, different results are obtained
    Random.seed!(1)
    prob3 = SDEProblem(sde_lorentz, merge(u0_dict, Dict(parammap)), T)
    Random.seed!(2)
    prob4 = SDEProblem(sde_lorentz, merge(u0_dict, Dict(parammap)), T)
    sol3 = solve(prob3, SRIW1(), seed = 1)
    sol4 = solve(prob4, SRIW1(), seed = 2)
    @test !(sol3.u[end] ≈ sol4.u[end])
end

@testset "Pure SDE with symbolic tstops" begin
    @variables X(tt)
    @parameters k σ_noise t1 t2
    @brownians B
    eqs = [D(X) ~ k + σ_noise * B]
    ev1 = (tt == t1) => [X ~ Pre(X) + 50.0]
    ev2 = (tt == t1 * t2) => [X ~ Pre(X) + 100.0]
    @mtkcompile sys = System(
        eqs, tt, [X], [k, σ_noise, t1, t2], [B];
        discrete_events = [ev1, ev2], tstops = [[t1], [t1 * t2]]
    )

    sprob = SDEProblem(
        sys,
        [X => 0.0, k => 1.0, σ_noise => 0.01, t1 => 2.0, t2 => 3.0],
        (0.0, 10.0)
    )

    @test haskey(sprob.kwargs, :tstops)
    @test sprob.kwargs[:tstops] isa ModelingToolkitBase.SymbolicTstops
    @test Set(sprob.kwargs[:tstops](sprob.p, (0.0, 10.0))) == Set([2.0, 6.0])

    sol = solve(sprob, SOSRI())
    @test SciMLBase.successful_retcode(sol)

    # Events at t1=2.0 and t1*t2=6.0 should fire
    @test sol(2.0 + 0.001; idxs = X) - sol(2.0 - 0.001; idxs = X) ≈ 50.0 atol = 2
    @test sol(6.0 + 0.001; idxs = X) - sol(6.0 - 0.001; idxs = X) ≈ 100.0 atol = 2
end

# Periodic scalar tstops on pure SDE with a symbolic periodic condition.
# Verifies that scalar tstops exclude tspan[1] (consistent with PeriodicCallback)
# and that the event fires at multiple periodic stops.
@testset "Periodic scalar tstops on pure SDE" begin
    @variables X(tt)
    @parameters k σ_noise t1
    @brownians B
    eqs = [D(X) ~ k + σ_noise * B]
    # Single event with symbolic periodic condition: fires at every multiple of t1
    ev = (mod(tt, t1) == 0) => [X ~ Pre(X) + 50.0]
    # Scalar tstop t1 → periodic range (tspan[1]+t1):t1:tspan[2]
    @mtkcompile sys = System(
        eqs, tt, [X], [k, σ_noise, t1], [B];
        discrete_events = [ev], tstops = [t1]
    )

    sprob = SDEProblem(
        sys,
        [X => 0.0, k => 1.0, σ_noise => 0.01, t1 => 3.0],
        (0.0, 10.0)
    )

    @test haskey(sprob.kwargs, :tstops)
    @test sprob.kwargs[:tstops] isa ModelingToolkitBase.SymbolicTstops
    @test Set(sprob.kwargs[:tstops](sprob.p, (0.0, 10.0))) == Set(3.0:3.0:10.0)

    sol = solve(sprob, SOSRI())
    @test SciMLBase.successful_retcode(sol)

    # Periodic event should fire at t=3.0 and t=6.0 (+50 each time)
    @test sol(3.0 + 0.001; idxs = X) - sol(3.0 - 0.001; idxs = X) ≈ 50.0 atol = 2
    @test sol(6.0 + 0.001; idxs = X) - sol(6.0 - 0.001; idxs = X) ≈ 50.0 atol = 2
end

if !@isdefined(ModelingToolkit)
    @testset "MTKBase `mtkcompile` creates appropriately sized `noise_eqs`" begin
        @variables X(t) A(t)
        @parameters p d k
        eqs = [
            D(X) ~ p - d * X
            k + A^3 ~ 3 + 2 * X^2
        ]
        noise_eqs = [2p 1; 0 0]
        @mtkcompile ssys = System(eqs, t; noise_eqs)
        @test isequal(ModelingToolkitBase.get_noise_eqs(ssys), noise_eqs)
    end
end

if @isdefined(ModelingToolkit)
    @testset "MTK `mtkcompile` retains `DiffCache` param info" begin
        @variables X(t) A(t)
        @parameters p d k
        eqs = [
            D(X) ~ p - d * X
            k + A^3 ~ 3 + 2 * X^2
        ]
        noise_eqs = [2p 1; 0 0]
        @named sys = System(eqs, t; noise_eqs)
        sys, dcp = ModelingToolkitBase.add_diffcache(sys, 3)
        ssys = mtkcompile(sys)
        @test SU.getmetadata(ssys, ModelingToolkitBase.DiffCacheParams, nothing)[dcp] == 3
    end

    @testset "Issue #4875: deferred scalarization is appropriately handled in SDEs" begin
        @variables x(t)[1:2]
        @parameters A[1:2, 1:2] = [-1 0; 0 -2]
        @brownians Brw1 Brw2

        # array-valued differential equation + brownian term -> fails
        eqs = [D(x) ~ A * x + [Brw1, Brw2]]

        @named sys = System(eqs, t, [x], [A], [Brw1, Brw2])
        @test_nowarn mtkcompile(sys)
    end
end

@testset "Array unknowns on a `complete`d system" begin
    @variables x(tt)[1:3] y(tt)
    @parameters a[1:3] b
    drift = [
        D(x[1]) ~ -a[1] * x[1],
        D(x[2]) ~ -a[2] * x[2],
        D(x[3]) ~ -a[3] * x[3],
        D(y) ~ -b * y,
    ]
    diffusion = [0.1 * x[1], 0.1 * x[2], 0.1 * x[3], 0.1 * y]
    @named sys = System(drift, tt, [x, y], [a, b]; noise_eqs = diffusion)
    csys = complete(sys)
    op = [x => [1.0, 2.0, 3.0], y => 4.0, a => [1.0, 2.0, 3.0], b => 1.0]

    prob = SDEProblem(csys, op, (0.0, 1.0))
    @test length(prob.u0) == 4
    @test prob.u0 ≈ [1.0, 2.0, 3.0, 4.0]
    @test prob.f(prob.u0, prob.p, 0.0) ≈ [-1.0, -4.0, -9.0, -4.0]
    @test prob.g(prob.u0, prob.p, 0.0) ≈ [0.1, 0.2, 0.3, 0.4]
    @test prob[x] ≈ [1.0, 2.0, 3.0]

    # the unknown order after `mtkcompile` is not guaranteed; compare through the indices
    msys = mtkcompile(sys)
    mprob = SDEProblem(msys, op, (0.0, 1.0))
    @test length(mprob.u0) == 4
    @test mprob[x] ≈ prob[x]
    @test mprob[y] ≈ prob[y]
    midx = [variable_index(mprob, x[i]) for i in 1:3]
    push!(midx, variable_index(mprob, y))
    @test mprob.f(mprob.u0, mprob.p, 0.0)[midx] ≈ [-1.0, -4.0, -9.0, -4.0]
    @test mprob.g(mprob.u0, mprob.p, 0.0)[midx] ≈ [0.1, 0.2, 0.3, 0.4]

    sol = solve(prob, SOSRI(); seed = 1, saveat = 0.1)
    @test SciMLBase.successful_retcode(sol)
    @test length(sol[x][end]) == 3
end

@testset "Expanded array flow equations in SDEProblem" begin
    @connector function SDEFlowPort(; name)
        vars = @variables p(tt) f(tt)[1:2] [connect = Flow]
        return System(Equation[], tt, vars, []; name)
    end

    @named a = SDEFlowPort()
    @named network = System([D(a.p) ~ a.f[1] - 2 * a.p], tt, [], []; systems = [a])
    expanded = expand_connections(network)
    @named sys = System(equations(expanded), tt, unknowns(expanded), []; noise_eqs = [0.25, 0.0, 0.0])
    op = [a.p => 3.0, a.f => zeros(2)]
    prob = SDEProblem(complete(sys), op, (0.0, 1.0))
    u = [3.0, 2.0, 5.0]
    @test prob.f(u, prob.p, 0.0) == [-4.0, 2.0, 5.0]
    @test prob.g(u, prob.p, 0.0) == [0.25, 0.0, 0.0]
    @test diag(prob.f.mass_matrix) == [1.0, 0.0, 0.0]
    out = fill(NaN, 3)
    prob.f(out, u, prob.p, 0.0)
    @test out == [-4.0, 2.0, 5.0]
    prob.g(out, u, prob.p, 0.0)
    @test out == [0.25, 0.0, 0.0]

    compiled = SDEProblem(mtkcompile(sys), op, (0.0, 1.0))
    @test compiled.f(u, compiled.p, 0.0) == [-4.0, 2.0, 5.0]
    @test compiled.g(u, compiled.p, 0.0) == [0.25, 0.0, 0.0]
end

@testset "Scalar noise shorthand for array drift" begin
    @variables x(tt)[1:2]
    eqs = [D(x) ~ -x]
    @named inferred = SDESystem(eqs, [0.25], tt; is_scalar_noise = true)
    @named explicit = SDESystem(eqs, [0.25], tt, [x], []; is_scalar_noise = true)
    for sys in (inferred, explicit)
        prob = SDEProblem(complete(sys), [x => [2.0, 5.0]], (0.0, 1.0))
        @test prob.g(prob.u0, prob.p, 0.0) == [0.25, 0.25]
    end
end
