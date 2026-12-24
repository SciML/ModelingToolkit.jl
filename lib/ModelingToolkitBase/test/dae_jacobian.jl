using ModelingToolkitBase
using Sundials, Test, SparseArrays
import SciMLBase
using ModelingToolkitBase: t_nounits as t, D_nounits as D
using SymbolicIndexingInterface: all_symbols

# Comparing solution obtained by defining explicit Jacobian function with solution obtained from
# symbolically generated Jacobian

function testjac(res, du, u, p, t) #System of equations
    res[1] = du[1] - 1.5 * u[1] + 1.0 * u[1] * u[2]
    return res[2] = du[2] + 3 * u[2] - u[1] * u[2]
end

function testjac_jac(J, du, u, p, gamma, t) #Explicit Jacobian
    J[1, 1] = gamma - 1.5 + 1.0 * u[2]
    J[1, 2] = 1.0 * u[1]
    J[2, 1] = -1 * u[2]
    J[2, 2] = gamma + 3 - u[1]
    return nothing
end

testjac_f = DAEFunction(
    testjac, jac = testjac_jac,
    jac_prototype = sparse([1, 2, 1, 2], [1, 1, 2, 2], zeros(4))
)

prob1 = DAEProblem(
    testjac_f,
    [0.5, -2.0],
    ones(2),
    (0.0, 10.0),
    differential_vars = [true, true]
)
sol1 = solve(prob1, IDA(linear_solver = :KLU))

# Now MTK style solution with generated Jacobian

@variables u1(t) u2(t)
@parameters p1 p2

eqs = [
    D(u1) ~ p1 * u1 - u1 * u2,
    D(u2) ~ u1 * u2 - p2 * u2,
]

@named sys = System(eqs, t)

u0 = [
    u1 => 1.0,
    u2 => 1.0,
]

tspan = (0.0, 10.0)

du0 = [D(u1) => 0.5, D(u2) => -2.0]

p = [
    p1 => 1.5,
    p2 => 3.0,
]

prob = DAEProblem(complete(sys), [du0; p], tspan, jac = true, sparse = true, missing_guess_value = MissingGuessValue.Constant(1.0))
sol = solve(prob, IDA(linear_solver = :KLU))

@test maximum(sol - sol1) < 2.0e-12

@testset "`DAEProblem` from `SciMLProblemOptions` with default flags" begin
    @variables x(t) = 1.0
    @parameters k = 2.0
    @mtkcompile dsys = System([D(x) ~ -k * x], t; name = :dae_opts)
    opts = ModelingToolkitBase.SciMLProblemOptions(
        dsys; fn_opts = ModelingToolkitBase.SciMLFunctionOptions(; t = 0.0),
        build_initializeprob = true, time_dependent_init = true,
        circular_dependency_max_cycle_length = length(all_symbols(dsys))
    )
    @test !opts.implicit_dae
    optprob = DAEProblem{true, SciMLBase.AutoSpecialize}(dsys, [], (0.0, 1.0), opts)
    kwprob = DAEProblem(dsys, [], (0.0, 1.0))
    @test optprob.u0 == kwprob.u0 == [1.0]
    @test optprob.du0 ≈ kwprob.du0 ≈ [-2.0]
    @test optprob.differential_vars == kwprob.differential_vars == [true]
    @test !opts.implicit_dae
    sol = solve(optprob, IDA(); reltol = 1.0e-10, abstol = 1.0e-10)
    @test sol(1.0)[1] ≈ exp(-2.0) rtol = 1.0e-6
end
