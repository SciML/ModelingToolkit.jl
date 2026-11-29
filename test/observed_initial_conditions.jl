using ModelingToolkit
using ModelingToolkit: t_nounits as t, D_nounits as D, SciMLBase
import NonlinearSolve
using OrdinaryDiffEqTsit5: Tsit5
using Test

@testset "ODEProblem observed initial conditions" begin
    @variables x(t) y(t) z(t)
    @parameters k
    @named model = System(
        [D(x) ~ -k * x, y ~ x], t; initial_conditions = [x => 1.0, k => 1.0]
    )
    namespaced_y = model.y
    sys = mtkcompile(model)
    span = (0.0, 1.0)

    @testset "Constructor inputs" begin
        @test_throws ArgumentError ODEProblem(sys, [2.0], span)
        @test ODEProblem(sys, [x => 2.0], span).u0 == [2.0]
        @test ODEProblem(sys, nothing, span).u0 == [1.0]
        @test ODEProblem(sys, [x => 2.0], nothing).u0 == [2.0]
    end

    @testset "Unrequested observation" begin
        @mtkcompile domain = System([D(x) ~ -x, y ~ x, z ~ sqrt(-x)], t)
        @test !any(isequal(z), unknowns(domain))
        for op in ([x => 1.0], [x => 1.0, y => 1.0])
            prob = ODEProblem(domain, op, span)
            @test prob.u0 == [1.0]
            sol = solve(prob, Tsit5())
            @test SciMLBase.successful_retcode(sol)
            @test sol(0.0; idxs = y) ≈ 1.0
        end
    end

    @testset "Duplicate observation keys" begin
        for op in (
                [y => 2.0, y => 1.0],
                [y => 2.0, :y => 1.0],
                [namespaced_y => 2.0, y => 1.0],
            )
            @test_throws ["duplicate entries", "y(t)"] ODEProblem(sys, op, span)
        end
    end

    @testset "Observation alias" begin
        @test !any(isequal(y), unknowns(sys))
        @test !isequal(namespaced_y, y)
        @test ODEProblem(sys, nothing, span)[namespaced_y] ≈ 1.0
        for op in ([y => k], [namespaced_y => 1.0], [:y => 1.0])
            sol = solve(ODEProblem(sys, op, span), Tsit5(); abstol = 1.0e-10, reltol = 1.0e-10)
            @test SciMLBase.successful_retcode(sol)
            @test sol(0.0; idxs = y) ≈ 1.0
            @test sol(0.5; idxs = y) ≈ exp(-0.5)
        end
        conflict = solve(ODEProblem(sys, [namespaced_y => 2.0], span), Tsit5())
        @test conflict.retcode == SciMLBase.ReturnCode.InitialFailure
    end
end

@testset "Canonical state takes precedence over an observation alias" begin
    @variables x(t) y(t)
    child = System([D(y) ~ -y], t; name = :shared, initial_conditions = [y => 1.0])
    parent = System([D(x) ~ -x, y ~ x], t; name = :shared, systems = [child])
    @test isequal(parent.y, child.y)
    span = (0.0, 1.0)
    sys = mtkcompile(parent)
    prob = ODEProblem(sys, [x => 1.0, child.y => 3.0], span)
    @test prob.u0 == [1.0, 3.0]
    sol = solve(prob, Tsit5(); abstol = 1.0e-10, reltol = 1.0e-10)
    @test SciMLBase.successful_retcode(sol)
    @test sol(0.5; idxs = child.y) ≈ 3 * exp(-0.5)
end
