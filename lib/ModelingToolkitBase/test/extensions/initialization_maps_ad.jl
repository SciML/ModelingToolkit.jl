using Enzyme, ForwardDiff, ModelingToolkitBase, Test, Zygote
using ModelingToolkitBase: t_nounits as t, D_nounits as D, SciMLBase
using SymbolicIndexingInterface: ProblemState
using SciMLStructures: Tunable, replace

@testset "FullSpecialize parameter buffer gradients" begin
    for prototype in ([0.0], ModelingToolkitBase.SVector(0.0), Any[0.0])
        loss(x) = sum(abs2, ModelingToolkitBase._static_initialization_buffer(prototype, (x,)))
        @test only(Zygote.gradient(loss, 2.0)) == 4.0
    end

    function tagged_loss(x)
        buffer = ModelingToolkitBase._static_initialization_buffer([Val(1)], (Val(1),))
        return x^2 + length(buffer)
    end
    @test only(Zygote.gradient(tagged_loss, 2.0)) == 4.0
end

@testset "FullSpecialize initialization map gradients" begin
    @variables x(t) y(t)
    @parameters a = 1.0
    @mtkcompile sys = System(
        [D(x) ~ -a * x, D(y) ~ -y], t;
        initialization_eqs = [x^3 + x ~ 2, y ~ 2x + 1]
    )
    prob = ODEProblem{true, SciMLBase.FullSpecialize}(
        sys, [], (0.0, 1.0); guesses = [x => 1.0, y => 1.0]
    )
    data = prob.f.initialization_data
    initprob = data.initializeprob
    loss(u) = sum(abs2, data.initializeprobmap(ProblemState(; u, p = initprob.p, t = 0.0)))
    @test only(Zygote.gradient(loss, initprob.u0)) ≈ ForwardDiff.gradient(loss, initprob.u0)

    function parameter_loss(p)
        state = ProblemState(; u = initprob.u0, p = replace(Tunable(), initprob.p, p), t = 0.0)
        return sum(abs2, data.initializeprobpmap(prob, state).tunable)
    end
    p = initprob.p.tunable
    expected = ForwardDiff.gradient(parameter_loss, p)
    @test expected == 2p
    @test only(Zygote.gradient(parameter_loss, p)) ≈ expected
end

@testset "AutoDespecialize initialization map Enzyme gradients" begin
    @variables x(t) = 1.0 y(t) z(t)
    @parameters c = 2.0 n::Int = 2 flag::Bool = true
    @mtkcompile sys = System(
        [D(x) ~ -c * n * ifelse(flag, 1.0, 2.0) * x, D(y) ~ -y, D(z) ~ -z], t;
        initial_conditions = [y => 2c, z => n]
    )
    prob = ODEProblem{true, SciMLBase.AutoDespecialize}(sys, [], (0.0, 1.0))
    data = prob.f.initialization_data
    initprob = data.initializeprob

    function map_loss(p)
        state = ProblemState(; u = initprob.u0, p = replace(Tunable(), initprob.p, p), t = 0.0)
        return sum(data.initializeprobmap(state))
    end
    p = initprob.p.tunable
    expected = ForwardDiff.gradient(map_loss, p)
    # d/dc of y = 2c and d/dInitial(x) of x
    @test sort(filter(!iszero, expected)) == [1.0, 2.0]
    mode = Enzyme.set_runtime_activity(Enzyme.Reverse)
    @test only(Enzyme.gradient(mode, Enzyme.Const(map_loss), p)) ≈ expected
end
