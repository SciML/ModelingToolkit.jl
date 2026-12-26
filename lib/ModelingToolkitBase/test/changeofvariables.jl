using ModelingToolkitBase, OrdinaryDiffEq, StochasticDiffEq
using Test, LinearAlgebra
import DiffEqNoiseProcess
using Symbolics: unwrap

common_alg = @isdefined(ModelingToolkit) ? Tsit5() : Rodas5P()

# Change of variables: z = log(x)
# (this implies that x = exp(z) is automatically non-negative)
@independent_variables t
@variables z(t)[1:2, 1:2]
D = Differential(t)
eqs = [D(D(z)) ~ ones(2, 2)]
@mtkcompile sys = System(eqs, t)
@test_nowarn ODEProblem(sys, [z => zeros(2, 2), D(z) => ones(2, 2)], (0.0, 10.0))

@parameters α
@variables x(t)
D = Differential(t)
eqs = [D(x) ~ α * x]

tspan = (0.0, 1.0)
def = [x => 1.0, α => -0.5]

@mtkcompile sys = System(eqs, t; initial_conditions = def)
prob = ODEProblem(sys, [], tspan)
sol = solve(prob, Tsit5())

@variables z(t)
forward_subs = [log(x) => z]
backward_subs = [x => exp(z)]
new_sys = change_of_variables(sys, t, forward_subs, backward_subs)
@test equations(new_sys)[1] == (D(z) ~ α)

new_prob = ODEProblem(new_sys, [], tspan)
new_sol = solve(new_prob, common_alg)

@test isapprox(new_sol[x][end], sol[x][end], atol = 1.0e-4)

# Riccati equation
@parameters α
@variables x(t)
D = Differential(t)
eqs = [D(x) ~ t^2 + α - x^2]
def = [x => 1.0, α => 1.0]
@mtkcompile sys = System(eqs, t; initial_conditions = def)

@variables z(t)
forward_subs = [t + α / (x + t) => z]
backward_subs = [x => α / (z - t) - t]

new_sys = change_of_variables(
    sys, t, forward_subs, backward_subs; simplify = true, t0 = 0.0
)
# output should be equivalent to
# t^2 + α - z^2 + 2   (but this simplification is not found automatically)

tspan = (0.0, 1.0)
prob = ODEProblem(sys, [], tspan)
new_prob = ODEProblem(new_sys, [], tspan)

sol = solve(prob, Tsit5())
new_sol = solve(new_prob, common_alg)

@test isapprox(sol[x][end], new_sol[x][end], rtol = 1.0e-4)

# Linear transformation to diagonal system
@independent_variables t
@variables x(t)[1:3]
D = Differential(t)
A = [0.0 -1.0 0.0; -0.5 0.5 0.0; 0.0 0.0 -1.0]
right = A * x
eqs = [D(x) ~ right]

tspan = (0.0, 10.0)
u0 = [x => [1.0, 2.0, -1.0]]

@mtkcompile sys = System(eqs, t; initial_conditions = u0)
prob = ODEProblem(sys, [], tspan)
sol = solve(prob, Tsit5())

T = eigen(A).vectors
T_inv = inv(T)

@variables z(t)[1:3]
z = reshape(z, 3, 1)
forward_subs = vec(collect(T_inv * x) .=> collect(z))
backward_subs = vec(collect(x) .=> collect(T * z))

new_sys = change_of_variables(sys, t, forward_subs, backward_subs; simplify = true)

new_prob = ODEProblem(new_sys, [], tspan)
new_sol = solve(new_prob, common_alg)

# test RHS
if @isdefined(ModelingToolkit)
    new_rhs = [eq.rhs for eq in equations(new_sys)]
    # `z` is a lazy `ReshapedArray` view of a symbolic `Arr`; `collect` it so
    # `jacobian` gets concrete scalar variables rather than a symbolic container.
    new_A = Symbolics.value.(Symbolics.jacobian(new_rhs, collect(z)))
    A = diagm(eigen(A).values)
    A = sortslices(A, dims = 1)
    new_A = sortslices(new_A, dims = 1)
    @test isapprox(A, new_A, rtol = 1.0e-10)
end
@test isapprox(new_sol[x[1]][end], sol[x[1]][end], rtol = 1.0e-4)

# logistic equation
# Change of variables: w = log(x / (1 - x))
# the exact solution is x(t) = 1 / (1 + ((1 - x0) / x0) * exp(-r*t)), and it is compared with new_sol[x] at t = 1.0
# the substitution guarantees that x is always between 0 and 1.
@parameters r
@variables x(t)
D = Differential(t)
eqs = [D(x) ~ r * x * (1 - x)]

tspan = (0.0, 1.0)
def = [x => 0.1, r => 2]

@mtkcompile sys = System(eqs, t; initial_conditions = def)

@variables w(t)
forward_subs = [log(x) - log(1 - x) => w]
backward_subs = [x => exp(w) / (1 + exp(w))]
new_sys = change_of_variables(sys, t, forward_subs, backward_subs)

@test equations(new_sys)[1] == (D(w) ~ r)

new_prob = ODEProblem(new_sys, [], tspan)
new_sol = solve(new_prob, common_alg)
exact = 1 / (1 + (1 - 0.1) / 0.1 * exp(-2.0 * 1.0))

@test isapprox(new_sol[x][end], exact, atol = 1.0e-8)

@test all(v -> 0 < v < 1, new_sol[x])

# Change of variables for sde
noise_eqs = ModelingToolkitBase.get_noise_eqs
value = ModelingToolkitBase.value

@independent_variables t
@brownians B
@parameters μ σ
@variables x(t) y(t)
D = Differential(t)
eqs = [D(x) ~ μ * x + σ * x * B]

def = [x => 0.0, μ => 2.0, σ => 1.0]
@mtkcompile sys = System(eqs, t; initial_conditions = def)
forward_subs = [log(x) => y]
backward_subs = [x => exp(y)]
new_sys = change_of_variables(sys, t, forward_subs, backward_subs)
@test equations(new_sys)[1] == (D(y) ~ μ - 1 / 2 * σ^2)
@test noise_eqs(new_sys)[1] === value(σ)

#Multiple Brownian and equations
@independent_variables t
@brownians Bx By
@parameters μ σ α
@variables x(t) y(t) z(t) w(t) u(t) v(t)
D = Differential(t)
eqs = [D(x) ~ μ * x + σ * x * Bx, D(y) ~ α * By, D(u) ~ μ * u + σ * u * Bx + α * u * By]
def = [x => 0.0, y => 0.0, u => 0.0, μ => 2.0, σ => 1.0, α => 3.0]
forward_subs = [log(x) => z, y^2 => w, log(u) => v]
backward_subs = [x => exp(z), y => w^0.5, u => exp(v)]

@mtkcompile sys = System(eqs, t; initial_conditions = def)
new_sys = change_of_variables(sys, t, forward_subs, backward_subs)
@test equations(new_sys)[1] == (D(z) ~ μ - 1 / 2 * σ^2)
@test equations(new_sys)[2] == (D(w) ~ α^2)
@test equations(new_sys)[3] == (D(v) ~ μ - 1 / 2 * (α^2 + σ^2))
col1 = isequal(noise_eqs(new_sys)[1, 1], unwrap(σ))::Bool ? 1 : 2
col2 = 3 - col1
@test value(noise_eqs(new_sys)[1, col1]) === value(σ)
@test value(noise_eqs(new_sys)[1, col2]) === value(0)
@test value(noise_eqs(new_sys)[2, col1]) === value(0)
@test isequal(noise_eqs(new_sys)[2, col2], simplify(substitute(2 * α * y, backward_subs[2])))
@test value(noise_eqs(new_sys)[3, col1]) === value(σ)
@test value(noise_eqs(new_sys)[3, col2]) === value(α)

# Test for  Brownian instead of noise
@named sys = System(eqs, t; initial_conditions = def)
new_sys = change_of_variables(sys, t, forward_subs, backward_subs; simplify = false)
@test simplify(equations(new_sys)[1]) == simplify((D(z) ~ μ - 1 / 2 * σ^2 + σ * Bx))
@test simplify(equations(new_sys)[2]) == simplify((D(w) ~ α^2 + 2 * α * w^0.5 * By))
@test simplify(equations(new_sys)[3]) ==
    simplify((D(v) ~ μ - 1 / 2 * (α^2 + σ^2) + σ * Bx + α * By))
