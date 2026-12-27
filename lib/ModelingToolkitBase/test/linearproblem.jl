using ModelingToolkitBase
using LinearSolve
using SciMLBase
using StaticArrays
using SparseArrays
using Test
using ModelingToolkitBase: t_nounits as t, D_nounits as D, SystemCompatibilityError
import SymbolicUtils as SU
using SymbolicIndexingInterface: all_symbols

@testset "Rejects non-affine systems" begin
    @variables x y
    @mtkbuild sys = System([0 ~ x^2 + y, 0 ~ x - y])
    @test_throws SystemCompatibilityError LinearProblem(sys, nothing)
end

@variables x[1:3] [irreducible = true]
@parameters p[1:3, 1:3] q[1:3]

# Do not use `mtkcompile` to ensure a consistent variable/equation
# ordering.
eqs = SU.scalarize(zeros(3) ~ q - p * x)
@named sys = System(eqs, collect(x), [p, q])
sys = complete(sys)
# sanity check
@test length(unknowns(sys)) == length(equations(sys)) == 3
A = Float64[1 2 3; 4 3.5 1.7; 5.2 1.8 9.7]
b = Float64[2, 5, 8]
ps = [p => A, q => b]

@testset "Basics" begin
    # Ensure it works without providing `u0`
    prob = LinearProblem(sys, ps)
    @test prob.u0 === nothing
    @test SciMLBase.isinplace(prob)
    @test prob.A ≈ A
    @test prob.b ≈ b
    @test eltype(prob.A) == Float64
    @test eltype(prob.b) == Float64

    @test prob.ps[p * q] ≈ A * b

    sol = solve(prob)
    @test SciMLBase.successful_retcode(sol)
    @test prob.A * sol.u - prob.b ≈ zeros(3) atol = 1.0e-10

    A2 = rand(3, 3)
    b2 = rand(3)
    @testset "remake" begin
        prob2 = remake(prob; p = [p => A2, q => b2])
        @test prob2.ps[p] ≈ A2
        @test prob2.ps[q] ≈ b2
        @test prob2.A ≈ A2
        @test prob2.b ≈ b2
    end

    prob.ps[p] = A2
    @test prob.A ≈ A2
    prob.ps[q] = b2
    @test prob.b ≈ b2
    A2[1, 1] = prob.ps[p[1, 1]] = 1.5
    @test prob.A ≈ A2
    b2[1] = prob.ps[q[1]] = 2.5
    @test prob.b ≈ b2

    @testset "expression = Val{true}" begin
        prob3e = LinearProblem(sys, ps; expression = Val{true})
        @test prob3e isa Expr
        prob3 = eval(prob3e)

        @test prob3.u0 === nothing
        @test SciMLBase.isinplace(prob3)
        @test prob3.A ≈ A
        @test prob3.b ≈ b
        @test eltype(prob3.A) == Float64
        @test eltype(prob3.b) == Float64

        @test prob3.ps[p * q] ≈ A * b

        sol = solve(prob3)
        @test SciMLBase.successful_retcode(sol)
        @test prob3.A * sol.u - prob3.b ≈ zeros(3) atol = 1.0e-10
    end
end

@testset "With `u0`" begin
    prob = LinearProblem(sys, [x => ones(3); ps])
    @test prob.u0 ≈ ones(3)
    @test SciMLBase.isinplace(prob)
    @test eltype(prob.u0) == Float64

    # Observed should work
    @test prob[x[1] + x[2]] ≈ 2.0

    @testset "expression = Val{true}" begin
        prob3e = LinearProblem(sys, [x => ones(3); ps]; expression = Val{true})
        @test prob3e isa Expr
        prob3 = eval(prob3e)
        @test prob3.u0 ≈ ones(3)
        @test eltype(prob3.u0) == Float64
    end
end

@testset "SArray OOP form" begin
    prob = LinearProblem(sys, SVector{2}(ps))
    @test prob.A isa SMatrix{3, 3, Float64}
    @test prob.b isa SVector{3, Float64}
    @test !SciMLBase.isinplace(prob)
    @test prob.ps[p * q] ≈ A * b

    sol = solve(prob)
    # https://github.com/SciML/LinearSolve.jl/issues/532
    @test SciMLBase.successful_retcode(sol)
    @test prob.A * sol.u - prob.b ≈ zeros(3) atol = 1.0e-10

    A2 = rand(3, 3)
    b2 = rand(3)
    @testset "remake" begin
        prob2 = remake(prob; p = [p => A2, q => b2])
        # Despite passing `Array` to `remake`
        @test prob2.A isa SMatrix{3, 3, Float64}
        @test prob2.b isa SVector{3, Float64}
        @test prob2.ps[p] ≈ A2
        @test prob2.ps[q] ≈ b2
        @test prob2.A ≈ A2
        @test prob2.b ≈ b2
    end

    @testset "expression = Val{true}" begin
        prob3e = LinearProblem(sys, SVector{2}(ps); expression = Val{true})
        @test prob3e isa Expr
        prob3 = eval(prob3e)
        @test prob3.A isa SMatrix{3, 3, Float64}
        @test prob3.b isa SVector{3, Float64}
        @test !SciMLBase.isinplace(prob3)
        @test prob3.ps[p * q] ≈ A * b

        sol = solve(prob3)
        # https://github.com/SciML/LinearSolve.jl/issues/532
        @test SciMLBase.successful_retcode(sol)
        @test prob3.A * sol.u - prob3.b ≈ zeros(3) atol = 1.0e-10
    end
end

@testset "u0_constructor" begin
    prob = LinearProblem{false}(sys, ps; u0_constructor = x -> SArray{Tuple{size(x)...}}(x))
    @test prob.A isa SMatrix{3, 3, Float64}
    @test prob.b isa SVector{3, Float64}
    @test prob.ps[p * q] ≈ A * b
end

@testset "sparse form" begin
    prob = LinearProblem(sys, ps; sparse = true)
    @test issparse(prob.A)
    @test !issparse(prob.b)

    sol = solve(prob)
    # This might end up failing because of
    # https://github.com/SciML/LinearSolve.jl/issues/532
    @test SciMLBase.successful_retcode(sol)

    A2 = rand(3, 3)
    prob.ps[p] = A2
    @test prob.A ≈ A2
    b2 = rand(3)
    prob.ps[q] = b2
    @test prob.b ≈ b2

    A2 = rand(3, 3)
    b2 = rand(3)
    @testset "remake" begin
        prob2 = remake(prob; p = [p => A2, q => b2])
        @test issparse(prob2.A)
        @test !issparse(prob2.b)
        @test prob2.ps[p] ≈ A2
        @test prob2.ps[q] ≈ b2
        @test prob2.A ≈ A2
        @test prob2.b ≈ b2
    end

    @testset "expression = Val{true}" begin
        prob3e = LinearProblem(sys, ps; sparse = true, expression = Val{true})
        @test prob3e isa Expr
        prob3 = eval(prob3e)
        @test issparse(prob3.A)
        @test !issparse(prob3.b)

        sol = solve(prob3)
        # This might end up failing because of
        # https://github.com/SciML/LinearSolve.jl/issues/532
        @test SciMLBase.successful_retcode(sol)
    end
end

@testset "Product of unknowns in system" begin
    @variables x y
    @named sys = System([0 ~ x * y + 1, 0 ~ 2x + 3y - 2])
    sys = complete(sys)
    @test_throws ModelingToolkitBase.NotAffineError ModelingToolkitBase.calculate_A_b(sys)
end

@testset "Unscalarized array observed in `A`" begin
    @variables x[1:2] y z[1:2]
    @parameters (f::Any)(..)
    @mtkcompile sys = System([x[1] ~ 2, x[2] ~ 3, y ~ f(x), [x[1] y; x[2] 5] * z ~ [3, 4]])
    # `x` and `y` are observed. `full_equations` should then contain `f([2, 3])` instead of
    # `f(x)`. This is verified by ensuring `calculate_A_b` works as intended.
    @test ModelingToolkitBase.calculate_A_b(sys; throw = false) !== nothing
end

@testset "`LinearProblem` from `SciMLProblemOptions` with default flags" begin
    opts = ModelingToolkitBase.SciMLProblemOptions(
        sys; fn_opts = ModelingToolkitBase.SciMLFunctionOptions(),
        time_dependent_init = false,
        circular_dependency_max_cycle_length = length(all_symbols(sys))
    )
    @test !opts.return_operating_point
    optprob = LinearProblem{true}(sys, ps, opts)
    kwprob = LinearProblem(sys, ps)
    @test optprob.u0 === nothing
    @test optprob.A ≈ kwprob.A ≈ A
    @test optprob.b ≈ kwprob.b ≈ b
    @test solve(optprob).u ≈ A \ b
    @test !opts.return_operating_point

    @variables z
    @parameters m c
    @mtkcompile scalar_sys = System([0 ~ m * z - c])
    scalar_opts = ModelingToolkitBase.SciMLProblemOptions(
        scalar_sys; fn_opts = ModelingToolkitBase.SciMLFunctionOptions(),
        time_dependent_init = false,
        circular_dependency_max_cycle_length = length(all_symbols(scalar_sys))
    )
    scalar_ps = [m => 2.0, c => 6.0]
    scalar_prob = LinearProblem{true}(scalar_sys, scalar_ps, scalar_opts)
    scalar_kwprob = LinearProblem(scalar_sys, scalar_ps)
    @test scalar_prob.A ≈ scalar_kwprob.A
    @test scalar_prob.b ≈ scalar_kwprob.b
    @test only(solve(scalar_prob).u) ≈ 3.0
end
