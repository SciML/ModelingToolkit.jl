using ModelingToolkitBase, OrdinaryDiffEqTsit5, Test
using ModelingToolkitBase: t_nounits as t, D_nounits as D

@testset "ODE bounds and instability diagnostics" begin
    @testset "Either domain predicate can reject a step" begin
        @variables x(t) [bounds = (0.0, 1.0)]
        @mtkcompile bounded = System([D(x) ~ 1.0], t)

        for (predicate, limit) in ((Returns(false), 1.0), ((u, p, t) -> u[1] > 0.5, 0.5))
            prob = ODEProblem(
                bounded, [x => 0.0], (0.0, 2.0);
                enforce_bounds = true, isoutofdomain = predicate
            )
            sol = solve(prob, Tsit5())
            @test !SciMLBase.successful_retcode(sol)
            @test sol.u[end][1] ≈ limit atol = 1.0e-6
        end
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
        report = SciMLBase.diagnose_symbolic_instability(complex_sys, [1.25], [0.5])
        @test occursin("q(t) exceeded its upper bound 1.0 by 0.25", report)
    end
end
