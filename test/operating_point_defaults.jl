using ModelingToolkit, JumpProcesses, Test
using ModelingToolkit: t_nounits as t, D_nounits as D
import ModelingToolkitBase

include(joinpath(pkgdir(ModelingToolkitBase), "test", "common", "rc_model.jl"))

@testset "Operating point parameters reach dependent values" begin
    @parameters b = 2.0 a = b + 1
    @variables x(t) = a + 1 y = a + 1 n(t)
    @mtkcompile ode = System([D(x) ~ -a * x], t)
    @named opt = OptimizationSystem((y - a)^2, [y], [a, b])
    opt = complete(opt)
    jump = ConstantRateJump(a * n, [n ~ Pre(n) - 1])
    @named jumps = JumpSystem([jump], t, [n], [a, b])
    jumps = complete(jumps)
    tspan = (0.0, 1.0)

    # the second pass checks that the override does not persist in the system
    for (op, bval) in (([b => 4.0], 4.0), (Pair[], 2.0))
        odeprob = ODEProblem(ode, op, tspan)
        optprob = OptimizationProblem(opt, op)
        jumpprob = JumpProblem(jumps, [n => 6.0; op], tspan; aggregator = Direct())
        for prob in (odeprob, optprob, jumpprob.prob)
            @test prob.ps[b] == bval
            @test prob.ps[a] == bval + 1
        end
        @test odeprob[x] == bval + 2
        @test optprob[y] == bval + 2
    end

    # with separate maps, the parameter map wins
    odeprob = ODEProblem(ode, [b => 4.0], tspan, [b => 7.0])
    optprob = OptimizationProblem(opt, [b => 4.0], [b => 7.0])
    @test (odeprob.ps[b], odeprob.ps[a], odeprob[x]) == (7.0, 8.0, 9.0)
    @test (optprob.ps[b], optprob.ps[a], optprob[y]) == (7.0, 8.0, 9.0)
end

@testset "linearize prefers a given parameter value over its default" begin
    @parameters c = 2.0
    @variables z(t) = 1.0
    @named sys = System([D(z) ~ -c * z], t)
    @test linearize(sys, [], [z]; op = [c => 4.0])[1].A == fill(-4.0, 1, 1)
    lin_fun, ssys = linearization_function(sys, [], [z])
    @test linearize(ssys, lin_fun; p = [c => 4.0])[1].A == fill(-4.0, 1, 1)
    @test linearize(sys, [], [z])[1].A == fill(-2.0, 1, 1)
end

@testset "Component parameter set through the operating point" begin
    sys = mtkcompile(rc_model)
    prob = ODEProblem(sys, [sys.capacitor.v => 0.0, sys.R => 1234.0], (0.0, 10.0))
    @test prob.ps[sys.resistor.R] == 1234.0
end
