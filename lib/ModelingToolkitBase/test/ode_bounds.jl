using ModelingToolkitBase, OrdinaryDiffEqTsit5, Test
using ModelingToolkitBase: t_nounits as t, D_nounits as D

@testset "ODE bounds and instability diagnostics" begin
    @testset "Either domain predicate can reject a step" begin
        @variables x(t) [bounds = (0.0, 1.0)]
        @mtkcompile bounded = System([D(x) ~ 1.0], t)

        metadata_limited = ODEProblem(
            bounded, [x => 0.0], (0.0, 2.0);
            enforce_bounds = true, isoutofdomain = Returns(false)
        )
        caller_limited = ODEProblem(
            bounded, [x => 0.0], (0.0, 2.0);
            enforce_bounds = true, isoutofdomain = (u, p, t) -> u[1] > 0.5
        )
        for (prob, limit) in ((metadata_limited, 1.0), (caller_limited, 0.5))
            sol = solve(prob, Tsit5())
            @test !SciMLBase.successful_retcode(sol)
            @test sol.u[end][1] ≈ limit atol = 1.0e-6
        end
        domain = metadata_limited.kwargs[:isoutofdomain]
        @test !domain([0.0], metadata_limited.p, 0.0)
        @test !domain([1.0], metadata_limited.p, 0.0)
        @test domain([prevfloat(0.0)], metadata_limited.p, 0.0)
        @test domain([nextfloat(1.0)], metadata_limited.p, 0.0)
        @test domain([NaN], metadata_limited.p, 0.0)

        unchecked = ODEProblem(bounded, [x => 0.0], (0.0, 2.0))
        sol = solve(unchecked, Tsit5())
        @test SciMLBase.successful_retcode(sol)
        @test sol.u[end][1] ≈ 2.0

        @test_throws ArgumentError ODEProblem(
            bounded, [x => 0.0], (0.0, 2.0); enforce_bounds = true, expression = Val{true}
        )
    end

    @testset "An unordered state does not break the failure diagnostic" begin
        @variables q(t) [bounds = (0.0, 1.0)]
        @mtkcompile complex_sys = System([D(q) ~ q], t)
        prob = ODEProblem(complex_sys, [q => 0.5 + 0.2im], (0.0, 10.0))
        sol = solve(prob, Tsit5(); dt = 0.1, maxiters = 1)
        @test sol.retcode == SciMLBase.ReturnCode.MaxIters
        @test isempty(SciMLBase.diagnose_symbolic_instability(complex_sys, [1.25 + 0.2im], [0.5 + 0.2im]))
        report = SciMLBase.diagnose_symbolic_instability(complex_sys, [1.25], [0.5])
        @test occursin("q(t) exceeded its upper bound 1.0 by 0.25", report)
    end

    @testset "Enforcement and diagnostics identify elements of retained arrays" begin
        @variables (x(t))[1:2] [bounds = ([0.0, 2.0], [1.0, 3.0])]
        @named sys = System([D(x) ~ x], t)
        sys = complete(sys)
        @test length(unknowns(sys)) == 1
        prob = ODEProblem(sys, [x => [0.5, 2.5]], (0.0, 1.0); enforce_bounds = true)
        domain = prob.kwargs[:isoutofdomain]
        @test !domain([0.5, 2.5], prob.p, 0.0)
        @test domain([0.5, 3.25], prob.p, 0.0)
        @test domain([1.25, 2.5], prob.p, 0.0)

        report = SciMLBase.diagnose_symbolic_instability(sys, [0.5, 3.25], [0.5, 2.5])
        @test occursin("$(x[2]) exceeded its upper bound 3.0 by 0.25", report)
        @test !occursin("$(x[1]) exceeded", report)
    end
end
