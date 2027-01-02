using ForwardDiff
using ModelingToolkitBase
using ModelingToolkitBase: SymbolicDiscreteCallback, t_nounits as t, D_nounits as D
using OrdinaryDiffEqTsit5
using SciMLBase
using SciMLSensitivity
using SciMLStructures
using Test
using Zygote

@testset "despecialized parameter sensitivities" begin
    @parameters a = 2.0
    @variables x(t) = 1.0
    sys = mtkcompile(System([D(x) ~ -a * x], t; name = :despecialized_parameter_ad))
    prob = ODEProblem(sys, [], (0.0, 1.0))

    function terminal_value(a_value)
        p = SciMLStructures.replace(SciMLStructures.Tunable(), prob.p, [a_value])
        remade = remake(prob; p)
        sol = solve(
            remade, Tsit5(); saveat = [1.0], abstol = 1.0e-10, reltol = 1.0e-10
        )
        return sol[x][end]
    end

    expected = -exp(-2)
    @test ForwardDiff.derivative(terminal_value, 2.0) ≈ expected rtol = 1.0e-6
    @test only(Zygote.gradient(terminal_value, 2.0)) ≈ expected rtol = 1.0e-6
end

@testset "discrete parameter reconstruction preserves dual values" begin
    @parameters c = 2.0
    @discretes d(t) = 1.0
    @variables x(t)
    ev = SymbolicDiscreteCallback(
        0.5 => [d ~ Pre(d) + 1.0]; discrete_parameters = [d]
    )
    sys = mtkcompile(
        System(
            [D(x) ~ -c * x * d], t, [x], [c, d];
            name = :discrete_parameter_reconstruction_ad,
            initial_conditions = [x => 1.0], discrete_events = [ev]
        )
    )

    for specialize in (
            SciMLBase.AutoDespecialize, SciMLBase.AutoSpecialize, SciMLBase.FullSpecialize,
        )
        prob = ODEProblem{true, specialize}(sys, [], (0.0, 1.0))

        terminal_value_p = c_value -> solve(
            remake(prob; p = [c => c_value]), Tsit5();
            abstol = 1.0e-12, reltol = 1.0e-12
        ).u[end][1]
        terminal_value_u0 = x0 -> solve(
            remake(prob; u0 = [x => x0]), Tsit5();
            abstol = 1.0e-12, reltol = 1.0e-12
        ).u[end][1]

        @test ForwardDiff.derivative(terminal_value_p, 2.2) ≈
            -1.5 * exp(-1.5 * 2.2) rtol = 1.0e-6
        @test ForwardDiff.derivative(terminal_value_u0, 1.0) ≈
            exp(-1.5 * 2.0) rtol = 1.0e-6
    end
end

@testset "discrete reconstruction respects the declared float type" begin
    @parameters a = 1.0 + 2.0^-25
    @discretes d(t)::Float32
    @variables x(t)
    ev = SymbolicDiscreteCallback(
        0.5 => [d ~ ifelse(Pre(d) > 1, 3, 1)]; discrete_parameters = [d]
    )
    sys = mtkcompile(
        System(
            [D(x) ~ -d * x], t, [x], [a, d]; name = :typed_discrete_reconstruction,
            bindings = [d => a], initial_conditions = [x => 1.0], discrete_events = [ev]
        )
    )
    prob = ODEProblem(sys, [], (0.0, 1.0))
    sol = solve(prob, Tsit5(); abstol = 1.0e-10, reltol = 1.0e-10)

    @test SciMLBase.successful_retcode(sol)
    @test sol.t[end] == 1.0
    @test first(sol.ps[d]) === 1.0f0
    @test last(sol.ps[d]) === 1.0f0
    @test sol[x][end] ≈ exp(-1.0) rtol = 1.0e-8

    seeded_prob = remake(prob; u0 = [x => ForwardDiff.Dual(1.0, 1.0)])
    seeded_sol = solve(seeded_prob, Tsit5(); abstol = 1.0e-10, reltol = 1.0e-10)
    @test SciMLBase.successful_retcode(seeded_sol)
    @test ForwardDiff.value(first(seeded_sol.ps[d])) == 1.0
    @test ForwardDiff.value(last(seeded_sol.ps[d])) == 1.0
    @test ForwardDiff.value(seeded_sol[x][end]) ≈ exp(-1.0) rtol = 1.0e-8
    @test ForwardDiff.partials(seeded_sol[x][end], 1) ≈ exp(-1.0) rtol = 1.0e-8
end

@testset "array-valued discrete tangent" begin
    @parameters a = 2.0
    @discretes d(t)[1:2]
    @variables x(t)
    ev = SymbolicDiscreteCallback(
        0.5 => [d ~ 2 * Pre(d)]; discrete_parameters = [d]
    )
    sys = mtkcompile(
        System(
            [D(x) ~ -(d[1] + d[2]) * x], t; name = :array_discrete_ad,
            initial_conditions = [x => 1.0], bindings = [d => [a, 1.0]], discrete_events = [ev]
        )
    )
    prob = ODEProblem(sys, [], (0.0, 1.0))
    function terminal_value(a_value)
        sol = solve(
            remake(prob; p = [a => a_value]), Tsit5();
            abstol = 1.0e-10, reltol = 1.0e-10
        )
        @test SciMLBase.successful_retcode(sol)
        return sol[x][end]
    end
    @test terminal_value(2.0) ≈ exp(-4.5) rtol = 1.0e-8
    @test ForwardDiff.derivative(terminal_value, 2.0) ≈ -1.5 * exp(-4.5) rtol = 1.0e-6
end

@testset "discrete reconstruction preserves duals in nested blocks" begin
    d = ForwardDiff.Dual(1.0 + 2.0^-25, 2.0)
    source = ModelingToolkitBase.BlockedArray([[d], [d, d]], [1, 1])
    destination = ModelingToolkitBase.BlockedArray([[0.0f0], [0.0f0, 0.0f0]], [1, 1])
    result = ModelingToolkitBase._convert_discrete_buffer(
        typeof(destination), eltype(destination), source
    )

    @test ModelingToolkitBase.blocksize(result) == ModelingToolkitBase.blocksize(destination)
    @test length.(result) == length.(destination)
    @test ForwardDiff.value(result[2][1]) == 1.0
    @test ForwardDiff.partials(result[2][1], 1) == 2.0
end
