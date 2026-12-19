using ModelingToolkitBase, Test, SparseArrays, SciMLBase
using ModelingToolkitBase: t_nounits as t, D_nounits as D, jacobian_dae_sparsity
using OrdinaryDiffEqBDF: DFBDF
using DiffEqBase: BrownFullBasicInit

stored_pattern(A) = Set(zip(findnz(A)[1], findnz(A)[2]))

@testset "sparse DAE prototype includes left-hand-side derivatives" begin
    @variables x(t) v(t)
    @named sys = System([D(x) ~ v, D(v) ~ -x - v], t)
    sys = complete(sys)

    sparsity = jacobian_dae_sparsity(sys)
    pattern = stored_pattern(sparsity)
    # F = [v - D(x), -x - v - D(v)]. The first residual does not depend on x,
    # so the (1, 1) entry comes only from the derivative on the left-hand side.
    @test (1, 1) in pattern
    @test (1, 2) in pattern
    @test (2, 1) in pattern
    @test (2, 2) in pattern

    prob = DAEProblem(
        sys, [x => 1.0, v => 0.0, D(x) => 0.0, D(v) => -1.0], (0.0, 1.0);
        sparse = true, build_initializeprob = false
    )
    @test (1, 1) in stored_pattern(prob.f.jac_prototype)
    # Downgraded SciMLBase stacks omit `DAEFunction.mass_matrix`, and DFBDF's
    # sparse setup reads that field. The prototype checks still cover the fix.
    if hasfield(typeof(prob.f), :mass_matrix)
        sol = solve(prob, DFBDF(); abstol = 1.0e-8, reltol = 1.0e-8)
        @test SciMLBase.successful_retcode(sol)
        @test sol.u[end][1] ≈ 0.6597001549658223 rtol = 1.0e-5
    end
end

@testset "sparse DAE prototype follows array-equation residual rows" begin
    @variables u(t)[1:4]
    eqs = [D(u[2:4]) ~ u[1:3] .- u[2:4], D(u[1]) ~ -u[1]]
    @named sys = System(eqs, t, collect(u), [])
    sys = complete(sys)

    # Residual rows follow equation order: D(u[2]), D(u[3]), D(u[4]), D(u[1]).
    # du follows unknown order, so the derivative entries are a permutation.
    pattern = stored_pattern(jacobian_dae_sparsity(sys))
    @test (1, 2) in pattern
    @test (2, 3) in pattern
    @test (3, 4) in pattern
    @test (4, 1) in pattern

    prob = DAEProblem(
        sys, vcat([u[i] => Float64(i) for i in 1:4], [D(u[i]) => 0.0 for i in 1:4]), (0.0, 0.2);
        sparse = true, build_initializeprob = false
    )
    if hasfield(typeof(prob.f), :mass_matrix)
        sol = solve(
            prob, DFBDF(); initializealg = BrownFullBasicInit(),
            abstol = 1.0e-8, reltol = 1.0e-8
        )
        @test SciMLBase.successful_retcode(sol)
    end
end
