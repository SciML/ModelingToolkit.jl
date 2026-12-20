using ModelingToolkit, NonlinearSolve, OrdinaryDiffEq, Test
using ModelingToolkit: t_nounits as t, D_nounits as D
import ModelingToolkitBase as MTKBase

@testset "Parameter calls stay out of linear initialization SCCs" begin
    calls = Ref(0)
    rhs = x -> (calls[] += 1; -x)
    @parameters (f::Any)(..)
    @variables x(t) [irreducible = true] a(t) [irreducible = true]
    @mtkcompile sys = System([D(x) ~ a, a ~ f(x)], t)
    prob = ODEProblem(sys, [x => 1.0, f => rhs], (0.0, 0.1))
    @test calls[] == 0
    sol = solve(prob, Rodas5P(); abstol = 1.0e-9, reltol = 1.0e-9)
    @test SciMLBase.successful_retcode(sol)
    @test isapprox(sol(0.1; idxs = x), exp(-0.1); atol = 1.0e-7)

    @variables u v
    @parameters p
    @named plain = System([0 ~ u - p, 0 ~ v - 2u])
    @test MTKBase.is_linear_scc(complete(plain))
    @named callable = System([0 ~ u - p, 0 ~ v - f(u)])
    @test !MTKBase.is_linear_scc(complete(callable))
end
