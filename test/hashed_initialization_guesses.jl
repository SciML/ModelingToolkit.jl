using ModelingToolkit, NonlinearSolve, OrdinaryDiffEqBDF, OrdinaryDiffEqNonlinearSolve, Test
using ModelingToolkit: Symbolics, t_nounits as t, D_nounits as D
using ModelingToolkitBase: varmap_to_vars
import SciMLBase

@testset "Stable fallback for a scalarized initialization unknown (#5454)" begin
    @variables x(t)[1:6]
    w = Symbolics.scalarize(x)[2]
    @mtkcompile sys = System(
        [D(w) ~ (w - 0.5)^2 - 0.04], t; initialization_eqs = [D(w) ~ 0]
    )

    # A fixed guess and root catch changes to the fallback across dependency versions.
    expected_guess = 0.6652790603755636
    prob = ODEProblem(sys, [], (0.0, 1.0))
    @test only(prob.f.initialization_data.initializeprob.u0) == expected_guess

    policy = MissingGuessValue.Constant(expected_guess)
    constant = ODEProblem(sys, [], (0.0, 1.0); missing_guess_value = policy)
    reference = init(constant, FBDF(); abstol = 1.0e-8, reltol = 1.0e-8)
    integrator = init(prob, FBDF(); abstol = 1.0e-8, reltol = 1.0e-8)
    @test only(reference.u) ≈ 0.7 atol = 1.0e-8
    @test only(integrator.u) ≈ only(reference.u) atol = 1.0e-8
end

@testset "Hashed initialization guesses agree with and without SCCs" begin
    @variables coldstart(t)[1:4] downstream(t)
    w = Symbolics.scalarize(coldstart)[3]
    @mtkcompile sys = System(
        [D(w) ~ (w - 0.64) * (w - 0.8), D(downstream) ~ downstream^3 + downstream - w], t;
        initialization_eqs = [D(w) ~ 0, D(downstream) ~ 0]
    )

    # SHA-256 of "(coldstart(t))[3]" starts with bfae939529207eb3.
    # Taking the high 53 bits and dividing by 2^53 gives this exact Float64.
    expected_guess = 0.7487575759088275
    scc = ODEProblem(sys, [], (0.0, 0.1))
    full = ODEProblem(sys, [], (0.0, 0.1); use_scc = false)
    scc_init = scc.f.initialization_data.initializeprob
    full_init = full.f.initialization_data.initializeprob
    @test scc_init isa SciMLBase.SCCNonlinearProblem
    @test length(scc_init.probs) == 2
    @test full_init isa SciMLBase.NonlinearProblem

    block = only(p for p in scc_init.probs if any(isequal(w), unknowns(p.f.sys)))
    for (prob, initprob) in ((scc, block), (full, full_init))
        i = findfirst(isequal(w), unknowns(initprob.f.sys))
        @test initprob.u0[i] == expected_guess
        integrator = init(prob, FBDF(); abstol = 1.0e-10, reltol = 1.0e-10)
        @test integrator[w] ≈ 0.8 atol = 1.0e-8
    end
end

@testset "Hashed guesses retain the declared integer type" begin
    @parameters flags[1:2, 1:3]::Bool
    vars = vec(Symbolics.scalarize(flags))
    policy = MissingGuessValue.HashedRandom()
    scalar_guesses = varmap_to_vars(Dict(), vars; missing_values = policy, tofloat = false)
    array_guesses = only(varmap_to_vars(Dict(), [flags]; missing_values = policy, tofloat = false))
    @test array_guesses isa Matrix{Bool}
    @test scalar_guesses isa Vector{Bool}
    @test vec(array_guesses) == scalar_guesses
end

@testset "Hashed guesses agree for array and scalarized unknowns" begin
    @variables x(t)[1:2, 1:3]
    vars = vec(Symbolics.scalarize(x))
    policy = MissingGuessValue.HashedRandom()
    scalar_guesses = varmap_to_vars(Dict(), vars; missing_values = policy)
    array_guesses = only(varmap_to_vars(Dict(), [x]; missing_values = policy))
    @test size(array_guesses) == size(x)
    @test vec(array_guesses) == scalar_guesses
    @test all(value -> 0 <= value < 1, scalar_guesses)
    @test allunique(scalar_guesses)

    guesses = varmap_to_vars(Dict(first(vars) => 2.0), vars; missing_values = policy)
    @test guesses[1] == 2.0
    @test guesses[2:end] == scalar_guesses[2:end]
end
