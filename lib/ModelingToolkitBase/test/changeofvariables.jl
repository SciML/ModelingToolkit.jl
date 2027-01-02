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

# Multivariate Itô's lemma: linear combination, product, multiple Brownians,
# mixed/diagonal second derivatives, reordered substitutions, and numeric noise
@testset "Multivariate SDE change of variables" begin
    @independent_variables t
    @brownians B B1 B2
    @parameters μ1 μ2 σ1 σ2 σ11 σ12 σ21 σ22
    @variables x(t) y(t) p(t) q(t)
    D = Differential(t)

    # `mtkcompile` may reorder equations, so look them up by their unknown
    drift_of(sys, v) = only(eq.rhs for eq in equations(sys) if isequal(eq.lhs, D(v)))
    noise_of(sys, v) = noise_eqs(sys)[findfirst(isequal(value(v)), unknowns(sys)), 1]

    # Example 1: p = x + 2y (uncompiled brownians and compiled noise_eqs)
    @named s_lin = System([D(x) ~ μ1 + σ1 * B, D(y) ~ μ2 + σ2 * B], t)
    new_lin = change_of_variables(
        s_lin, t, [x + 2y => p, y => q], [x => p - 2q, y => q]; simplify = false
    )
    @test isequal(
        value(simplify(equations(new_lin)[1].rhs - (μ1 + 2μ2 + B * σ1 + 2B * σ2); expand = true)),
        0
    )

    @mtkcompile s_lin_c = System([D(x) ~ μ1 + σ1 * B, D(y) ~ μ2 + σ2 * B], t)
    new_lin_c = change_of_variables(
        s_lin_c, t, [x + 2y => p, y => q], [x => p - 2q, y => q]; simplify = true
    )
    @test isequal(value(simplify(drift_of(new_lin_c, p) - (μ1 + 2μ2); expand = true)), 0)
    @test isequal(value(simplify(noise_of(new_lin_c, p) - (σ1 + 2σ2); expand = true)), 0)

    # Example 2: p = x * y (cross-term σ1 * σ2 and distinct partial derivatives)
    @named s_prod = System([D(x) ~ μ1 + σ1 * B, D(y) ~ μ2 + σ2 * B], t)
    new_prod = change_of_variables(
        s_prod, t, [x * y => p, y => q], [x => p / q, y => q]; simplify = false
    )
    @test isequal(
        value(
            simplify(
                equations(new_prod)[1].rhs -
                    ((p * μ2) / q + q * μ1 + σ1 * σ2 + B * q * σ1 + (B * p * σ2) / q);
                expand = true
            )
        ),
        0
    )

    @mtkcompile s_prod_c = System([D(x) ~ μ1 + σ1 * B, D(y) ~ μ2 + σ2 * B], t)
    new_prod_c = change_of_variables(
        s_prod_c, t, [x * y => p, y => q], [x => p / q, y => q]; simplify = true
    )
    @test isequal(
        value(
            simplify(
                drift_of(new_prod_c, p) - ((p * μ2) / q + q * μ1 + σ1 * σ2);
                expand = true
            )
        ),
        0
    )
    @test isequal(
        value(simplify(noise_of(new_prod_c, p) - (q * σ1 + (p * σ2) / q); expand = true)),
        0
    )

    # Multiple shared Brownians: cross-term sums over all independent Brownians
    @named s_multi = System(
        [D(x) ~ μ1 + σ11 * B1 + σ12 * B2, D(y) ~ μ2 + σ21 * B1 + σ22 * B2], t
    )
    new_multi = change_of_variables(
        s_multi, t, [x * y => p, y => q], [x => p / q, y => q]; simplify = false
    )
    expected_multi = (p * μ2) / q + q * μ1 + σ11 * σ21 + σ12 * σ22 +
        B1 * (q * σ11 + (p * σ21) / q) + B2 * (q * σ12 + (p * σ22) / q)
    @test isequal(
        value(simplify(equations(new_multi)[1].rhs - expected_multi; expand = true)), 0
    )

    # Disjoint Brownians: cross-term is zero
    @named s_disj = System([D(x) ~ μ1 + σ1 * B1, D(y) ~ μ2 + σ2 * B2], t)
    new_disj = change_of_variables(
        s_disj, t, [x * y => p, y => q], [x => p / q, y => q]; simplify = false
    )
    expected_disj = (p * μ2) / q + q * μ1 + B1 * q * σ1 + (B2 * p * σ2) / q
    @test isequal(
        value(simplify(equations(new_disj)[1].rhs - expected_disj; expand = true)), 0
    )

    # Reordered forward_subs relative to equations(sys)
    @named s_reordered = System([D(x) ~ μ1 + σ1 * B, D(y) ~ μ2 + σ2 * B], t)
    new_reordered = change_of_variables(
        s_reordered, t, [y => q, x * y => p], [x => p / q, y => q]; simplify = false
    )
    @test isequal(
        value(
            simplify(
                equations(new_reordered)[2].rhs -
                    ((p * μ2) / q + q * μ1 + σ1 * σ2 + B * q * σ1 + (B * p * σ2) / q);
                expand = true
            )
        ),
        0
    )

    # Numeric noise coefficients (constant Itô correction term)
    @named s_num = System([D(x) ~ 1 + 2 * B, D(y) ~ 3 + 5 * B], t)
    new_num = change_of_variables(
        s_num, t, [x * y => p, y => q], [x => p / q, y => q]; simplify = false
    )
    expected_num = (3p) / q + q + 10 + 2B * q + (5B * p) / q
    @test isequal(
        value(simplify(equations(new_num)[1].rhs - expected_num; expand = true)), 0
    )

    # Both diagonal and mixed second derivatives: p = x^2 * y
    @named s_sq = System([D(x) ~ μ1 + σ1 * B, D(y) ~ μ2 + σ2 * B], t)
    new_sq = change_of_variables(
        s_sq, t, [x^2 * y => p, y => q], [x => sqrt(p / q), y => q]; simplify = false
    )
    expected_sq = (p * μ2) / q + 2q * sqrt(p / q) * μ1 + q * σ1^2 +
        2sqrt(p / q) * σ1 * σ2 + B * (2q * sqrt(p / q) * σ1 + (p * σ2) / q)
    @test isequal(
        value(simplify(equations(new_sq)[1].rhs - expected_sq; expand = true)), 0
    )

    # No noise: `isSDE = true` must return the ODE drift, with no Itô correction
    @named s_ode = System([D(x) ~ μ1 * x, D(y) ~ μ2 * y], t)
    for isSDE in (true, false)
        new_sq_ode = change_of_variables(
            s_ode, t, [x^2 => p, y => q], [x => sqrt(p), y => q]; isSDE
        )
        @test isequal(value(simplify(drift_of(new_sq_ode, p) - 2μ1 * p; expand = true)), 0)
        new_prod_ode = change_of_variables(
            s_ode, t, [x * y => p, y => q], [x => p / q, y => q]; isSDE
        )
        @test isequal(
            value(simplify(drift_of(new_prod_ode, p) - (μ1 + μ2) * p; expand = true)), 0
        )
    end
end
