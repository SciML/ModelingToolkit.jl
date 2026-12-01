using ModelingToolkitBase, NonlinearSolve, NonlinearSolveHomotopyContinuation,
    SymbolicIndexingInterface
using SymbolicUtils
import ModelingToolkitBase as MTK
using LinearAlgebra
using Test

allrootsalg = HomotopyContinuationJL{true}(; threading = false)
singlerootalg = HomotopyContinuationJL{false}(; threading = false)

function test_single_root(sol; atol = 1.0e-10)
    @test SciMLBase.successful_retcode(sol)
    return @test norm(sol.resid) ≈ 0.0 atol = atol
end

function test_all_roots(sol; atol = 1.0e-10)
    @test sol.converged
    for nlsol in sol.u
        @test SciMLBase.successful_retcode(nlsol)
        @test norm(nlsol.resid) ≈ 0.0 atol = 1.0e-10
    end
    return
end

function solve_allroots_closest(prob)
    sol = solve(prob, allrootsalg; seed = 0x00012345)
    return argmin(sol.u) do nlsol
        return norm(nlsol.u - prob.u0)
    end
end

@testset "Polynomial transformation reports unmatched terms and unknowns" begin
    @variables x y
    @named mixed = System([0 ~ x + sin(x)], [x], [])
    @named unused = System([0 ~ x^2 - 4], [x, y], [])
    for (label, sys, reason, value, op) in (
            ("term", mixed, MTK.UnmatchedTerms, sin(x), [x => 0.0]),
            ("unknown", unused, MTK.UnmatchedUnknowns, y, [x => 0.0, y => 0.0]),
        )
        @testset "$label" begin
            completed = complete(sys)
            result = MTK.PolynomialTransformation(completed)
            @test result isa MTK.NotPolynomialError
            @test result.transformation_err isa reason
            @test isequal(result.transformation_err.unmatched, [MTK.unwrap(value)])
            @test_throws MTK.NotPolynomialError HomotopyContinuationProblem(completed, op)
        end
    end
end

@testset "Polynomial transformation recovers prerequisite stages first" begin
    @variables x y z
    @named sys = System([y^2 ~ 4, exp(x + y) ~ 2, exp(z + y) ~ 3], [x, y, z], [])
    sys = complete(sys)
    transformation = MTK.PolynomialTransformation(sys)
    @test transformation.stage_dependencies == [Int[], [1], [1]]
    stages = transformation.solve_stages
    @test isequal(stages[1].var, MTK.unwrap(y))
    @test Set(stage.var for stage in stages[2:end]) == Set(MTK.unwrap.([x, z]))

    prob = HomotopyContinuationProblem(sys, [x => 0.0, y => 1.0, z => 0.0])
    for yroot in (-2.0, 2.0)
        @test only(prob.f.unpolynomialize([2.0, yroot, 3.0], prob.p)) ≈
            [log(2) - yroot, yroot, log(3) - yroot]
    end

    sol = solve(prob, allrootsalg; seed = 0x00012345)
    @test sol.converged
    roots = sort!([candidate.u for candidate in sol.u]; by = u -> u[2])
    expected = [[log(2) - yroot, yroot, log(3) - yroot] for yroot in (-2.0, 2.0)]
    @test roots ≈ expected
end

@testset "Polynomial transformation matches the normalized residual" begin
    @variables x y
    @testset "Single equation" begin
        @named sys = System([x + exp(x) ~ x + 2], [x], [])
        prob = HomotopyContinuationProblem(complete(sys), [x => 1.0])
        @test only(prob.f.unpolynomialize([2.0], prob.p)) ≈ [log(2)]
        sol = solve(prob, allrootsalg; seed = 0x00012345)
        @test sol.converged
        @test only(sol.u)[x] ≈ log(2)
    end
    @testset "Multiple equations" begin
        @named sys = System([x + exp(x) ~ x + 2, y^2 + sin(y) ~ 4 + sin(y)], [x, y], [])
        prob = HomotopyContinuationProblem(complete(sys), [x => 1.0, y => 2.0])
        sol = solve(prob, allrootsalg; seed = 0x00012345)
        @test sol.converged
        roots = sort!([candidate.u for candidate in sol.u]; by = last)
        @test roots ≈ [[log(2), -2.0], [log(2), 2.0]]
    end
end

@testset "Homotopy recovery inverts coordinates independently of the equations" begin
    @variables x

    @testset "Nested sine at zero" begin
        @named sys = System([sin(exp(x) - 3) ~ 0], [x], [])
        prob = HomotopyContinuationProblem(complete(sys), [x => 1.0])
        roots = prob.f.unpolynomialize([0.0], prob.p)
        @test any(root -> only(root) ≈ log(3), roots)
        @test !any(iszero, prob.f.denominator([0.0], prob.p))

        sol = solve(prob, singlerootalg; seed = 0x00012345)
        @test SciMLBase.successful_retcode(sol)
        @test sol[x] ≈ log(3)
    end

    @testset "Exponential at a non-root coordinate" begin
        @named sys = System([exp(x) ~ 2], [x], [])
        prob = HomotopyContinuationProblem(complete(sys), [x => 1.0])
        @test prob.f.unpolynomialize([3.0], prob.p) ≈ [[log(3)]]
        @test !any(iszero, prob.f.denominator([3.0], prob.p))
    end
end

@testset "Homotopy construction allows unused coordinates with check_length=false" begin
    @variables x y
    for (eq, recovered_x) in ((x^2 ~ 4, 2.0), (exp(x) ~ 2, log(2)))
        @testset "$eq" begin
            @named sys = System([eq], [x, y], [])
            prob = HomotopyContinuationProblem(
                complete(sys), [x => 1.0, y => 5.0]; check_length = false
            )
            @test prob isa NonlinearProblem
            @test prob.u0 == [1.0, 5.0]
            @test only(prob.f.unpolynomialize([2.0, 7.0], prob.p)) ≈ [recovered_x, 7.0]
        end
    end
end

@testset "Polynomial recovery rejects a singular inverse" begin
    @variables x y
    @named sys = System([exp(x * y) ~ 2, y^2 - y ~ 0], [x, y], [])
    prob = HomotopyContinuationProblem(complete(sys), [x => 1.0, y => 1.0])
    @test isempty(prob.f.unpolynomialize([2.0, 0.0], prob.p))
    @test any(iszero, prob.f.denominator([2.0, 0.0], prob.p))
    @test only(prob.f.unpolynomialize([2.0, 1.0], prob.p)) ≈ [log(2), 1.0]
    @test isempty(prob.f.unpolynomialize([-2.0, 1.0], prob.p))

    sol = solve(prob, allrootsalg; seed = 0x00012345)
    @test sol.converged
    root = only(sol.u)
    @test all(isfinite, root.u)
    @test root.u ≈ [log(2), 1.0]
    @test exp(root[x] * root[y]) ≈ 2.0
    @test root[y]^2 - root[y] ≈ 0.0 atol = 1.0e-10
end

@testset "Polynomial recovery across coordinate scales" begin
    @variables x
    for (label, eq, target) in (
            ("large residual form", 0 ~ exp(x) - 1.0e12, 1.0e12),
            ("large equality form", 1.0e12 ~ exp(x), 1.0e12),
            ("small residual form", 0 ~ exp(x) - 1.0e-12, 1.0e-12),
        )
        @testset "$label" begin
            @named sys = System([eq], [x], [])
            prob = HomotopyContinuationProblem(complete(sys), [x => log(target) + 0.1])
            roots = prob.f.unpolynomialize([target], prob.p)
            @test length(roots) == 1
            if length(roots) == 1
                @test only(roots) ≈ [log(target)]
            end
            @test !any(iszero, prob.f.denominator([target], prob.p))
            sol = solve(prob, singlerootalg; seed = 0x00012345)
            @test SciMLBase.successful_retcode(sol)
            @test sol[x] ≈ log(target)
        end
    end
end

@testset "Polynomial recovery handles repeated and tiny roots" begin
    @variables x
    @testset "Repeated root with multiplier $multiplier" for multiplier in (1.0, 1.0e20)
        @named sys = System([0 ~ multiplier * (exp(x) - 3)^2], [x], [])
        prob = HomotopyContinuationProblem(complete(sys), [x => 1.0])
        roots = prob.f.unpolynomialize([3.0], prob.p)
        @test length(roots) == 1
        if length(roots) == 1
            @test only(roots) ≈ [log(3.0)]
        end
        @test !any(iszero, prob.f.denominator([3.0], prob.p))
    end

    @parameters target
    @testset "Tiny prescribed coordinate $rhs" for (rhs, ps, op) in (
            (1.0e-20, [], [x => 0.0]),
            (target, [target], [x => 0.0, target => 1.0e-20]),
        )
        @named sys = System([exp(x) ~ rhs], [x], ps)
        prob = HomotopyContinuationProblem(complete(sys), op)
        @test only(prob.f.unpolynomialize([1.0e-20], prob.p)) ≈ [log(1.0e-20)]
    end
end

@testset "Polynomial recovery at a cosine zero" begin
    @variables x
    @named sys = System([cos(x) ~ 0], [x], [])
    prob = HomotopyContinuationProblem(complete(sys), [x => 1.0])

    roots = prob.f.unpolynomialize([0.0], prob.p)
    @test any(root -> only(root) ≈ π / 2, roots)
    @test all(root -> abs(cos(only(root))) <= 1.0e-15, roots)
    @test !any(iszero, prob.f.denominator([0.0], prob.p))

    sol = solve(prob, singlerootalg; seed = 0x00012345)
    @test SciMLBase.successful_retcode(sol)
    @test abs(cos(sol[x])) <= 1.0e-15
end

@testset "Opaque powers do not contribute standalone terms" begin
    @variables x
    power = MTK.unwrap(x^1.5)
    data = MTK.PolynomialData()
    @test !MTK.process_polynomial!(data, power, MTK.unwrap.([x]))
    @test isempty(data.solo_terms)
    @test isequal(data.non_polynomial_terms, [power])
end

@testset "Polynomial transformation chooses unused generated names" begin
    @variables x
    @parameters __mtk_polynomial_1
    @named sys = System([exp(x) ~ __mtk_polynomial_1], [x], [__mtk_polynomial_1])
    prob = HomotopyContinuationProblem(complete(sys), [x => 1.0, __mtk_polynomial_1 => 2.0])
    @test only(prob.f.unpolynomialize([2.0], prob.p)) ≈ [log(2)]
    sol = solve(prob, allrootsalg; seed = 0x00012345)
    @test sol.converged
    @test only(sol.u)[x] ≈ log(2)
end

@testset "No parameters" begin
    @variables x y z
    eqs = [
        0 ~ x^2 + y^2 + 2x * y
        0 ~ x^2 + 4x + 4
        0 ~ y * z + 4x^2
    ]
    @mtkcompile sys = System(eqs)
    u0 = [x => 1.0, y => 1.0, z => 1.0]
    prob = HomotopyContinuationProblem(sys, u0)
    @test prob isa NonlinearProblem
    @test prob[x] == prob[y] == prob[z] == 1.0
    @test prob[x + y] == 2.0
    sol = solve(prob, singlerootalg)
    test_single_root(sol)
    sol = solve(prob, allrootsalg)
    test_all_roots(sol)
end

struct Wrapper
    x::Matrix{Float64}
end

@testset "Parameters" begin
    wrapper(w::Wrapper) = det(w.x)
    @register_symbolic wrapper(w::Wrapper)

    @variables x y z
    @parameters p q::Int r::Wrapper

    eqs = [
        0 ~ x^2 + y^2 + p * x * y
        0 ~ x^2 + 4x + q
        0 ~ y * z + 4x^2 + wrapper(r)
    ]

    @mtkcompile sys = System(eqs)
    prob = HomotopyContinuationProblem(
        sys,
        [x => 1.0, y => 1.0, z => 1.0, p => 2.0, q => 4, r => Wrapper([1.0 1.0; 0.0 0.0])]
    )
    @test prob.ps[p] == 2.0
    @test prob.ps[q] == 4
    @test prob.ps[r].x == [1.0 1.0; 0.0 0.0]
    @test prob.ps[p * q] == 8.0
    sol = solve(prob, singlerootalg)
    test_single_root(sol)
    sol = solve(prob, allrootsalg)
    test_all_roots(sol)
end

@testset "Array variables" begin
    @variables x[1:3]
    @parameters p[1:3]
    _x = collect(x)
    eqs = collect(0 .~ vec(sum(_x * _x'; dims = 2)) + collect(p))
    @mtkcompile sys = System(eqs)
    prob = HomotopyContinuationProblem(sys, [x => ones(3), p => 1:3])
    @test prob[x] == ones(3)
    @test prob[p + x] == [2, 3, 4]
    prob[x] = 2ones(3)
    @test prob[x] == 2ones(3)
    prob.ps[p] = [2, 3, 4]
    @test prob.ps[p] == [2, 3, 4]
    sol = @test_nowarn solve(prob, singlerootalg)
    @test sol.retcode == ReturnCode.ConvergenceFailure
end

@testset "Parametric exponents" begin
    @variables x = 1.0
    @parameters n::Integer = 4
    @mtkcompile sys = System([x^n + x^2 - 1 ~ 0])
    prob = HomotopyContinuationProblem(sys, [])
    sol = solve(prob, singlerootalg)
    test_single_root(sol)
    sol = solve(prob, allrootsalg)
    test_all_roots(sol)
end

@testset "Polynomial check and warnings" begin
    @variables x = 1.0
    @mtkcompile sys = System([x^1.5 + x^2 - 1 ~ 0])
    @test_throws [
        "Cannot convert", "Unmatched terms",
        "Exponent", "not an integer", "not a polynomial",
    ] HomotopyContinuationProblem(
        sys, []
    )

    @mtkcompile sys = System([x^x - x ~ 0])
    @test_throws [
        "Cannot convert", "Unmatched terms",
        "Exponent", "unknowns", "not a polynomial",
    ] HomotopyContinuationProblem(
        sys, []
    )
    @mtkcompile sys = System([((x^2) / sin(x))^2 + x ~ 0])
    @test_throws [
        "Cannot convert", "Unmatched terms",
        "recognized", "sin", "not a polynomial",
    ] HomotopyContinuationProblem(
        sys, []
    )

    @variables y = 2.0
    @mtkcompile sys = System([x^2 + y^2 + 2 ~ 0, y ~ sin(x)])
    @test_throws ["Cannot convert", "recognized", "sin", "not a polynomial"] HomotopyContinuationProblem(
        sys, []
    )

    @mtkcompile sys = System([x^2 + y^2 - 2 ~ 0, sin(x + y) ~ 0])
    @test_throws ["Cannot convert", "Unmatched terms"] HomotopyContinuationProblem(
        sys, []
    )

    @mtkcompile sys = System([sin(x)^2 + 1 ~ 0, cos(y) - cos(x) - 1 ~ 0])
    @test_throws ["Cannot convert", "Unmatched terms"] HomotopyContinuationProblem(
        sys, []
    )

    @mtkcompile sys = System([sin(x^2)^2 + sin(x^2) - 1 ~ 0])
    @test_throws ["import Nemo"] HomotopyContinuationProblem(sys, [])
end

import Nemo

@testset "Polynomial recovery propagates prerequisite branches" begin
    @variables x y
    @named sys = System([exp(y^2) ~ exp(4.0), exp(x + y) ~ 2], [x, y], [])
    prob = HomotopyContinuationProblem(complete(sys), [x => 1.0, y => 2.0])
    roots = sort!(prob.f.unpolynomialize([2.0, exp(4.0)], prob.p); by = last)
    @test roots ≈ [[log(2) + 2, -2.0], [log(2) - 2, 2.0]]
    for (xroot, yroot) in roots
        @test exp(yroot^2) ≈ exp(4.0)
        @test exp(xroot + yroot) ≈ 2.0
    end
end

@testset "With Nemo" begin
    @variables x = 2.0
    @mtkcompile sys = System([sin(x^2)^2 + sin(x^2) - 1 ~ 0])
    prob = HomotopyContinuationProblem(sys, [])
    @test prob[1] ≈ 2.0
    # singlerootalg doesn't converge
    sol = solve(prob, allrootsalg).u[1]
    _x = sol[1]
    @test sin(_x^2)^2 + sin(_x^2) - 1 ≈ 0.0 atol = 1.0e-12
end

@testset "Function of polynomial" begin
    @variables x = 0.25 y = 0.125
    a = sin(x^2 - 4x + 1)
    b = cos(3log(y) + 4)
    @mtkcompile sys = System(
        [
            (a^2 - 5a * b + 6b^2) / (a - 0.25) ~ 0
            (a^2 - 0.75a + 0.125) ~ 0
        ]
    )
    prob = HomotopyContinuationProblem(sys, [])
    @test prob[x] ≈ 0.25
    @test prob[y] ≈ 0.125
    sol = solve(prob, allrootsalg).u[1]
    @test SciMLBase.successful_retcode(sol)
    @test sol[a] ≈ 0.5 atol = 1.0e-6
    @test isapprox(sol[b], 0.25; atol = 1.0e-6) || isapprox(sol[b], 0.5 / 3; atol = 1.0e-6)
end

@testset "Rational functions" begin
    @variables x = 2.0 y = 2.0
    @parameters n = 5
    @mtkcompile sys = System(
        [
            0 ~ (x^2 - n * x + 6) * (x - 1) / (x - 2) / (x - 3),
        ]
    )
    prob = HomotopyContinuationProblem(sys, [])
    sol = solve_allroots_closest(prob)
    @test sol[x] ≈ 1.0
    p = parameter_values(prob)
    for invalid in [2.0, 3.0]
        for err in [-9.0e-8, 0, 9.0e-8]
            @test any(<=(1.0e-7), prob.f.denominator([invalid + err, 2.0], p))
        end
    end

    @named sys = System(
        [
            0 ~ (x - 2) / (x - 4) + ((x - 3) / (y - 7)) / ((x^2 - 4x + y) / (x - 2.5)),
            0 ~ ((y - 3) / (y - 4)) * (n / (y - 5)) + ((x - 1.5) / (x - 5.5))^2,
        ],
        [x, y],
        [n]; initial_conditions = [n => 4]
    )
    sys = complete(sys)
    prob = HomotopyContinuationProblem(sys, [])
    sol = solve(prob, singlerootalg)
    disallowed_x = [4, 5.5]
    disallowed_y = [7, 5, 4]
    @test all(!isapprox(sol[x]; atol = 1.0e-8), disallowed_x)
    @test all(!isapprox(sol[y]; atol = 1.0e-8), disallowed_y)
    @test abs(sol[x^2 - 4x + y]) >= 1.0e-8

    p = parameter_values(prob)
    for val in disallowed_x
        for err in [-9.0e-8, 0, 9.0e-8]
            @test any(<=(1.0e-7), prob.f.denominator([val + err, 2.0], p))
        end
    end
    for val in disallowed_y
        for err in [-9.0e-8, 0, 9.0e-8]
            @test any(<=(1.0e-7), prob.f.denominator([2.0, val + err], p))
        end
    end
    @test any(<=(1.0e-8), prob.f.denominator([2.0, 4.0], p))

    @testset "Rational function in observed" begin
        @variables x = 1 y = 1
        @mtkcompile sys = System([x^2 + y^2 - 2x - 2 ~ 0, y ~ (x - 1) / (x - 2)])
        prob = HomotopyContinuationProblem(sys, [])
        @test any(prob.f.denominator(2ones(length(unknowns(sys))), parameter_values(prob)) .≈ 0.0)
        if @isdefined(ModelingToolkit)
            @test SciMLBase.successful_retcode(solve(prob, singlerootalg))
        end
    end

    @testset "Rational function forced to common denominators" begin
        @variables x = 1
        @mtkcompile sys = System([0 ~ 1 / (1 + x) - x])
        prob = HomotopyContinuationProblem(sys, [])
        @test any(prob.f.denominator([-1.0], parameter_values(prob)) .≈ 0.0)
        sol = solve(prob, singlerootalg)
        @test SciMLBase.successful_retcode(sol)
        @test 1 / (1 + sol.u[1]) - sol.u[1] ≈ 0.0 atol = 1.0e-10
    end
end

if @isdefined(ModelingToolkit)
    @testset "Non-polynomial observed not used in equations" begin
        @variables x = 1 y
        @mtkcompile sys = System([x^2 - 2 ~ 0, y ~ sin(x)])
        prob = HomotopyContinuationProblem(sys, [])
        sol = @test_nowarn solve(prob, singlerootalg)
        @test sol[x] ≈ √2.0
        @test sol[y] ≈ sin(√2.0)
    end
end

@testset "`fraction_cancel_fn`" begin
    @variables x = 1
    @named sys = System(
        [
            0 ~ ((x^2 - 5x + 6) / (x - 2) - 1) * (x^2 - 7x + 12) /
                (x - 4)^3,
        ]
    )
    sys = complete(sys)

    @testset "`simplify_fractions`" begin
        prob = HomotopyContinuationProblem(sys, [])
        @test prob.f.denominator([0.0], parameter_values(prob)) ≈ [4.0]
    end
    @testset "`nothing`" begin
        prob = HomotopyContinuationProblem(sys, []; fraction_cancel_fn = nothing)
        @test sort(prob.f.denominator([0.0], parameter_values(prob))) ≈ [2.0, 4.0^3]
    end
end
