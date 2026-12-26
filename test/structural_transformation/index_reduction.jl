using ModelingToolkit
using Graphs
using DiffEqBase
using Test
using UnPack
using OrdinaryDiffEq
using LinearAlgebra
using ModelingToolkit: t_nounits as t, D_nounits as D

# Define some variables
@parameters L g
@variables x(t) y(t) z(t) w(t) T(t)

# Simple pendulum in cartesian coordinates
eqs = [
    D(x) ~ w,
    D(y) ~ z,
    D(w) ~ T * x,
    D(z) ~ T * y - g,
    0 ~ x^2 + y^2 - L^2,
]
pendulum = System(eqs, t, [x, y, w, z, T], [L, g], name = :pendulum)

state = TearingState(pendulum)
@unpack graph, var_to_diff = state.structure
@test StructuralTransformations.maximal_matching(
    graph;
    srcfilter = eq -> true,
    dstfilter = v -> var_to_diff[v] === nothing
) == map(state.fullvars) do v
    if operation(v) isa Differential
        return findfirst(eq -> isequal(eq.lhs, v), equations(state))
    end
    return StructuralTransformations.unassigned
end
eqs2 = [
    D(D(x)) ~ T * x,
    D(D(y)) ~ T * y - g,
    0 ~ x^2 + y^2 - L^2,
]
pendulum2 = System(eqs2, t, [x, y, T], [L, g], name = :pendulum)

eqs = [
    D(x) ~ w,
    D(y) ~ z,
    D(w) ~ T * x,
    D(z) ~ T * y - g,
    0 ~ x^2 + y^2 - L^2,
]
pendulum = System(eqs, t, [x, y, w, z, T], [L, g], name = :pendulum)

let sys = mtkcompile(pendulum2)
    ivs = [
        x => sqrt(2) / 2,
        y => sqrt(2) / 2,
        L => 1.0,
        g => 9.8,
    ]

    prob_auto = ODEProblem(sys, ivs, (0.0, 0.5), guesses = [T => 0.0])
    sol = solve(prob_auto, FBDF())
    @test sol.retcode == ReturnCode.Success
    @test norm(sol[x] .^ 2 + sol[y] .^ 2 .- 1) < 1.0e-2
end

let
    @parameters g
    @variables x(t) [state_priority = 10] y(t) λ(t)

    eqs = [
        D(D(x)) ~ λ * x
        D(D(y)) ~ λ * y - g
        x^2 + y^2 ~ 1
    ]
    @named pend = System(eqs, t)
    sys = complete(mtkcompile(pend; dummy_derivative = false))
    prob = ODEProblem(
        sys, [x => 1, y => 0, D(x) => 0.0, g => 1], (0.0, 10.0), guesses = [λ => 0.0]
    )
    sol = solve(prob, Rodas5P())
    @test SciMLBase.successful_retcode(sol)
    @test sol[x^2 + y^2][end] < 1.1
end

# Index reduction through a struct-typed unknown. `pendulum2` above is the same system
# written with three free-standing scalars, so it is the control: the record version must
# reduce to the same structure and integrate to the same trajectory.
let
    struct PendulumState
        x::Float64
        y::Float64
        λ::Float64
    end
    @symstruct PendulumState

    @parameters L g
    @variables p(t)::PendulumState

    eqs = [
        D(D(p.x)) ~ p.λ * p.x
        D(D(p.y)) ~ p.λ * p.y - g
        0 ~ p.x^2 + p.y^2 - L^2
    ]
    struct_sys = mtkcompile(System(eqs, t, [p], [L, g]; name = :pendulum_struct))
    scalar_sys = mtkcompile(pendulum2)

    # Same reduction: index 3 -> 1, same number of states and equations.
    @test length(unknowns(struct_sys)) == length(unknowns(scalar_sys))
    @test length(equations(struct_sys)) == length(equations(scalar_sys))
    # Every state is a field access, i.e. a projection of a record rather than a
    # free-standing variable.
    @test all(ModelingToolkitBase.is_symstruct_field, unknowns(struct_sys))

    ivs = [p.x => sqrt(2) / 2, p.y => sqrt(2) / 2, L => 1.0, g => 9.8]
    sivs = [x => sqrt(2) / 2, y => sqrt(2) / 2, L => 1.0, g => 9.8]
    struct_prob = ODEProblem(struct_sys, ivs, (0.0, 0.5); guesses = [p.λ => 0.0])
    scalar_prob = ODEProblem(scalar_sys, sivs, (0.0, 0.5); guesses = [T => 0.0])

    # A surviving constraint means a singular mass matrix in both cases.
    @test struct_prob.f.mass_matrix == scalar_prob.f.mass_matrix
    @test !(struct_prob.f.mass_matrix === I)

    kw = (; saveat = 0.05, reltol = 1.0e-10, abstol = 1.0e-10)
    ssol = solve(struct_prob, FBDF(); kw...)
    csol = solve(scalar_prob, FBDF(); kw...)
    @test SciMLBase.successful_retcode(ssol)
    @test ssol.t == csol.t
    @test maximum(abs.(ssol[p.x] .- csol[x])) < 1.0e-8
    @test maximum(abs.(ssol[p.y] .- csol[y])) < 1.0e-8
    # The constraint is respected along the whole trajectory.
    @test norm(ssol[p.x] .^ 2 + ssol[p.y] .^ 2 .- 1) < 1.0e-2
end

@testset "Rows of differentiated equations rewritten by exact linear tearing" begin
    # The equations `x ~ 2a + 3b + k` and `y ~ 5a + 7b + k` are not integer-linear because
    # of the parameter `k`, but their derivatives are. Their derivatives form a linear
    # system in `D(a)` and `D(b)`, which the tearing algorithm rewrites in triangular form.
    # The symbolic equations must be rewritten accordingly; at t = 0, the solution of
    # [2 3; 5 7] [D(a); D(b)] = [-x; -y] is D(a) = 1, D(b) = -1.
    @parameters k = 0.5
    @variables x(t)=1.0 y(t)=2.0 a(t) b(t) c(t) d(t)
    @named sys = System(
        [D(x) ~ -x, D(y) ~ -y, x ~ 2a + 3b + k, y ~ 5a + 7b + k, D(a) ~ c, D(b) ~ d], t)
    ssys = mtkcompile(sys)
    prob = ODEProblem(ssys, [], (0.0, 1.0); guesses = [a => 0.0, b => 0.0])
    sol = solve(prob, Rodas5P())
    @test SciMLBase.successful_retcode(sol)
    @test sol[c][1] ≈ 1.0
    @test sol[d][1] ≈ -1.0
    @test sol[c] ≈ exp.(-sol.t) rtol = 1e-5
end

@testset "Rows of `mm` remapped with the sign of a perfect alias" begin
    # `d` is eliminated as an alias of `-c` (from `a + b + c ~ 0` and `a + b - d ~ 0`). The
    # rows of the integer-linear subsystem must be remapped with the sign, since the exact
    # linear tearing rewrites the symbolic equations from these rows. The derivatives are
    # D(x) = -1 and D(y) = 1, from 3D(x) + 4D(y) = g - c and 2D(x) + 3D(y) = f with
    # c = f = 1 and g = 2.
    @variables a(t) b(t) c(t) d(t) x(t) y(t) f(t) g(t)
    @named sys = System(
        [0 ~ a + b + c, 0 ~ a + b - d, 0 ~ c + 3D(x) + 4D(y) - g, 0 ~ 2D(x) + 3D(y) - f,
            0 ~ f^2 - 1, 0 ~ g^2 - 4, 0 ~ c^2 - 1, 0 ~ a^2 + d^2 - 2], t)
    ssys = mtkcompile(sys)
    us = unknowns(ssys)
    val(v) = isequal(v, g) ? 2.0 : isequal(v, x) || isequal(v, y) ? 0.0 : 1.0
    dval(v) = isequal(v, x) ? -1.0 : isequal(v, y) ? 1.0 : 0.0
    prob = DAEProblem(ssys, [us .=> val.(us); D.(us) .=> dval.(us)], (0.0, 1.0);
        build_initializeprob = false)
    residual = similar(prob.u0)
    prob.f(residual, prob.du0, prob.u0, prob.p, 0.0)
    @test norm(residual) < 1e-12
end
