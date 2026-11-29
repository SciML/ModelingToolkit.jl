using ModelingToolkit
using ModelingToolkit: t_nounits as t, D_nounits as D, SciMLBase
import NonlinearSolve
using LinearSolve: LUFactorization
using OrdinaryDiffEqTsit5: Tsit5
using SCCNonlinearSolve: SCCAlg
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
                Iterators.filter(Returns(true), Iterators.Stateful([namespaced_y => 2.0, y => 1.0])),
            )
            @test_throws ["duplicate entries", "y(t)"] ODEProblem(sys, op, span)
        end
    end

    @testset "Indexed observation aliases" begin
        @variables a(t)[1:2]
        @named array_model = System(
            [D(x) ~ -x], t, [x], []; observed = [a ~ [3x, 4x]], guesses = [x => 0.5]
        )
        array_sys = complete(array_model)
        for (i, supplied, expected_x) in ((1, 3.0, 1.0), (2, 8.0, 2.0))
            @testset "Single assignment at index $i" begin
                prob = ODEProblem(array_sys, [array_model.a[i] => supplied], span)
                sol = solve(prob, Tsit5())
                @test SciMLBase.successful_retcode(sol)
                @test sol(0.0; idxs = x) ≈ expected_x
                @test sol(0.0; idxs = a) ≈ [3expected_x, 4expected_x]
            end
        end
        @testset "Conflicting assignments" begin
            op = [a[1] => 3.0, array_model.a[1] => 4.0]
            @test_throws ["duplicate entries", string(a[1])] ODEProblem(array_sys, op, span)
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

@testset "ODEProblem operating-point iterables" begin
    @parameters p
    @variables y(t)
    @named model = System(
        Equation[], t, [], [p]; observed = [y ~ p], initial_conditions = [p => 1.0]
    )
    sys = complete(model; split = true)
    span = (0.0, 1.0)

    for kwargs in ((;), (; build_initializeprob = false))
        for make_op in (
                () -> [p => 2.0],
                () -> Dict(p => 2.0),
                () -> Iterators.filter(Returns(true), Iterators.Stateful([p => 2.0])),
            )
            @test ODEProblem(sys, make_op(), span; kwargs...).ps[p] == 2.0
        end
        calls = Ref(0)
        filtered = Iterators.filter([p => 2.0]) do _
            calls[] += 1
            return false
        end
        empty_generator = (pair for pair in filtered)
        @test ODEProblem(sys, empty_generator, span; kwargs...).ps[p] == 1.0
        @test calls[] == 1
    end
end

@testset "Canonical state takes precedence over an observation alias" begin
    @variables x(t) y(t) a(t)[1:2]
    @parameters rate
    scalar_child = System(
        [D(y) ~ -rate * y], t; name = :shared, initial_conditions = [y => 1.0, rate => 1.0]
    )
    scalar_parent = System([D(x) ~ -x, y ~ x], t; name = :shared, systems = [scalar_child])
    @test isequal(scalar_parent.y, scalar_child.y)

    array_child = System(
        [D(a[1]) ~ -a[1], D(a[2]) ~ -a[2]], t, [a[1], a[2]], [];
        name = :shared, initial_conditions = [a => [1.0, 2.0]]
    )
    array_parent = System(
        [D(x) ~ -x], t; name = :shared, systems = [array_child], observed = [a ~ [3x, 4x]]
    )
    array_key = array_parent.a
    scalar_sys = mtkcompile(scalar_parent)
    array_sys = complete(array_parent)
    @test all(element -> any(isequal(element), unknowns(array_sys)), (array_key[1], array_key[2]))
    @test !any(isequal(array_key), unknowns(array_sys))

    span = (0.0, 1.0)
    for (label, sys, assignment, expected, idx, at_half) in (
            ("scalar", scalar_sys, scalar_child.y => 3.0, [1.0, 3.0], scalar_child.y, 3 * exp(-0.5)),
            ("parameter", scalar_sys, scalar_child.rate => 2.0, [1.0, 1.0], scalar_child.y, exp(-1)),
            ("array root", array_sys, array_key => [3.0, 4.0], [1.0, 3.0, 4.0], array_key[1], 3 * exp(-0.5)),
            ("indexed element", array_sys, array_key[1] => 3.0, [1.0, 3.0, 2.0], array_key[1], 3 * exp(-0.5)),
        )
        @testset "$label" begin
            prob = ODEProblem(sys, [x => 1.0, assignment], span)
            @test prob.u0 == expected
            sol = solve(prob, Tsit5(); abstol = 1.0e-10, reltol = 1.0e-10)
            @test SciMLBase.successful_retcode(sol)
            @test sol(0.5; idxs = idx) ≈ at_half
        end
    end
end

@testset "Initial coefficients from the operating point" begin
    @variables x(t) y(t)
    @mtkcompile sys = System([D(x) ~ -x, D(y) ~ -y], t; guesses = [y => 1.0])

    for (coefficient, residual_count) in ((0.0, 1), (2.0, 0))
        @testset "x(0) = $coefficient" begin
            prob = ODEProblem(
                sys, [x => coefficient], (0.0, 1.0);
                initialization_eqs = [Initial(x) * y ~ 1]
            )
            isys = prob.f.initialization_data.initializeprob.f.sys
            @test length(equations(isys)) == residual_count
            # Use a linear solver that reports a singular initialization matrix.
            initializealg = SciMLBase.OverrideInit(;
                nlsolve = SCCAlg(; linalg = LUFactorization())
            )
            sol = solve(prob, Tsit5(); initializealg)
            if iszero(coefficient)
                @test sol.retcode == SciMLBase.ReturnCode.InitialFailure
            else
                @test SciMLBase.successful_retcode(sol)
                @test sol(0.0; idxs = y) ≈ 0.5
            end
        end
    end
end
