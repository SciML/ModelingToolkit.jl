using ModelingToolkit, NonlinearSolve, OrdinaryDiffEqBDF, OrdinaryDiffEqNonlinearSolve, Test
using ModelingToolkit: Symbolics, t_nounits as t, D_nounits as D, renamespace
using ModelingToolkitBase: varmap_to_vars
import SciMLBase
using SHA: sha256
import SymbolicUtils as SU

struct GuessDisplayAlias end
const guess_display_alias_enabled = Ref(false)

function SU.show_metadata(io::IO, ::SU.BasicSymbolic, ::Type{GuessDisplayAlias}, label)
    guess_display_alias_enabled[] || return false
    print(io, label)
    return true
end

with_display_alias(x) = Symbolics.wrap(setmetadata(Symbolics.unwrap(x), GuessDisplayAlias, "alias"))

# A hex digit represents four bits. Take the top 53 bits of the first 14 digits.
sha_guess(identifier) = (parse(UInt64, bytes2hex(sha256(identifier))[1:14]; base = 16) >> 3) / 2.0^53

sha_word(identifier) = parse(UInt64, bytes2hex(sha256(identifier))[1:16]; base = 16)
sha_integer(::Type{Bool}, identifier) = isodd(sha_word(identifier))
function sha_integer(::Type{T}, identifier) where {T <: Integer}
    U = unsigned(T)
    bits = sha_word(identifier) & UInt64(typemax(U))
    return reinterpret(T, U(bits))
end

@testset "Bounded SCC starting iterate for an integer unknown" begin
    @variables count::UInt reservoir [irreducible = true]
    @mtkcompile sys = System(
        [exp(count) + count ~ exp(1) + 1, exp(reservoir) + reservoir ~ count],
        nothing, [count, reservoir], []
    )

    prob = SCCNonlinearProblem(sys, []; build_initializeprob = false)
    @test prob isa SciMLBase.SCCNonlinearProblem
    @test length(prob.probs) == 2
    block = only(b for b in prob.probs if any(isequal(count), unknowns(b.f.sys)))
    @test 0 <= only(block.u0) < 1

    sol = solve(prob, NewtonRaphson(); abstol = 1.0e-10, reltol = 1.0e-10)
    @test SciMLBase.successful_retcode(sol)
    @test sol[count] ≈ 1.0 atol = 1.0e-8
end

@testset "Stable fallback for a scalarized initialization unknown (#5454)" begin
    @variables x(t)[1:6]
    w = Symbolics.scalarize(x)[2]
    @mtkcompile sys = System(
        [D(w) ~ (w - 0.5)^2 - 0.04], t; initialization_eqs = [D(w) ~ 0]
    )

    # A fixed guess and root catch changes to the fallback across dependency versions.
    expected_guess = sha_guess("(x(t))[2]")
    prob = ODEProblem(sys, [], (0.0, 1.0))
    @test only(prob.f.initialization_data.initializeprob.u0) == expected_guess

    policy = MissingGuessValue.Constant(expected_guess)
    constant = ODEProblem(sys, [], (0.0, 1.0); missing_guess_value = policy)
    reference = init(constant, FBDF(); abstol = 1.0e-8, reltol = 1.0e-8)
    integrator = init(prob, FBDF(); abstol = 1.0e-8, reltol = 1.0e-8)
    @test only(reference.u) ≈ 0.7 atol = 1.0e-8
    @test only(integrator.u) ≈ only(reference.u) atol = 1.0e-8

    explicit_guess = ODEProblem(sys, [], (0.0, 1.0); guesses = [w => 0.3])
    @test only(explicit_guess.f.initialization_data.initializeprob.u0) == 0.3
    @test only(init(explicit_guess, FBDF()).u) ≈ 0.3 atol = 1.0e-8
    explicit_u0 = ODEProblem(sys, [w => 0.3], (0.0, 1.0))
    @test only(init(explicit_u0, FBDF()).u) ≈ 0.3 atol = 1.0e-8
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
    expected_guess = sha_guess("(coldstart(t))[3]")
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

@testset "Hashed guesses for integer-declared unknowns" begin
    policy = MissingGuessValue.HashedRandom()
    for T in (Bool, Int8, UInt, Int)
        @variables typed_scalar::T typed_array[1:2, 1:3]::T
        vars = vec(Symbolics.scalarize(typed_array))
        scalar_guess = only(varmap_to_vars(Dict(), [typed_scalar]; missing_values = policy, tofloat = false))
        scalar_guesses = varmap_to_vars(Dict(), vars; missing_values = policy, tofloat = false)
        array_guesses = only(varmap_to_vars(Dict(), [typed_array]; missing_values = policy, tofloat = false))
        array_identifiers = ["typed_array[$i, $j]" for i in 1:2, j in 1:3]
        expected = sha_integer.(T, array_identifiers)
        @test scalar_guess === sha_integer(T, "typed_scalar")
        @test array_guesses isa Matrix{T}
        @test scalar_guesses isa Vector{T}
        @test array_guesses == expected
        @test scalar_guesses == vec(expected)

        # SCCs use bounded floating-point guesses. The full system converts the
        # declared integer guesses to the solver's floating-point iterate.
        @variables integer_downstream [irreducible = true]
        targets = [typed_scalar; vars]
        eqs = [0 ~ exp(x) + x - 4 for x in targets]
        push!(eqs, 0 ~ exp(integer_downstream) + integer_downstream - sum(targets))
        @mtkcompile sys = System(eqs, nothing, [targets; integer_downstream], [])
        scc_iterate = [sha_guess("typed_scalar"); vec(sha_guess.(array_identifiers))]
        full_iterate = Float64[sha_integer(T, "typed_scalar"); vec(expected)]
        for (use_scc, expected_iterate) in ((true, scc_iterate), (false, full_iterate))
            constructor = use_scc ? SCCNonlinearProblem : NonlinearProblem
            prob = constructor(sys, []; is_initializeprob = true, build_initializeprob = false)
            @test (prob isa SciMLBase.SCCNonlinearProblem) == use_scc
            blocks = use_scc ? prob.probs : (prob,)
            for (var, value) in zip(targets, expected_iterate)
                block = only(b for b in blocks if any(isequal(var), unknowns(b.f.sys)))
                idx = findfirst(isequal(var), unknowns(block.f.sys))
                @test block.u0[idx] === value
            end
        end
    end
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

@testset "Display-independent hashed guesses" begin
    @testset "Display aliases do not affect hashed initialization" begin
        @variables review_a(t) review_b(t) downstream(t)[1:2]
        a, b = with_display_alias.((review_a, review_b))
        d = with_display_alias(Symbolics.scalarize(downstream)[2])
        coupled_eqs = [D(a) ~ log((a - b)^2) - log(0.36), D(b) ~ exp(a + b) - exp(1.0)]
        @mtkcompile coupled = System(coupled_eqs, t; initialization_eqs = [D(a) ~ 0, D(b) ~ 0])
        @mtkcompile two_blocks = System(
            [coupled_eqs; D(d) ~ d^3 + d - a - 1.2], t;
            initialization_eqs = [D(a) ~ 0, D(b) ~ 0, D(d) ~ 0]
        )
        expected = Dict(
            Symbolics.unwrap(a) => sha_guess("review_a(t)"),
            Symbolics.unwrap(b) => sha_guess("review_b(t)"),
            Symbolics.unwrap(d) => sha_guess("(downstream(t))[2]"),
        )

        for (sys, opts, num_blocks) in ((coupled, (; use_scc = false), 0), (two_blocks, (;), 2), (two_blocks, (; use_scc = false), 0))
            @testset "$(nameof(sys)), $opts" begin
                for enabled in (false, true)
                    guess_display_alias_enabled[] = enabled
                    try
                        prob = ODEProblem(sys, [], (0.0, 0.1); opts...)
                        ip = prob.f.initialization_data.initializeprob
                        @test (ip isa SciMLBase.SCCNonlinearProblem) == (num_blocks > 0)
                        subproblems = num_blocks > 0 ? ip.probs : (ip,)
                        @test length(subproblems) == max(1, num_blocks)
                        @test allunique(string(v) for block in subproblems for v in unknowns(block.f.sys)) == !enabled
                        @test allunique(reduce(vcat, (block.u0 for block in subproblems)))
                        for block in subproblems
                            @test block.u0 == getindex.(Ref(expected), unknowns(block.f.sys))
                        end

                        integrator = init(prob, FBDF(); abstol = 1.0e-10, reltol = 1.0e-10)
                        @test integrator[a] ≈ 0.8 atol = 1.0e-8
                        @test integrator[b] ≈ 0.2 atol = 1.0e-8
                    finally
                        guess_display_alias_enabled[] = false
                    end
                end
            end
        end
    end

    @testset "Hashed array guesses retain qualified names and indices under display aliases" begin
        @variables x(t)[1:2, 1:2]
        arrays = [renamespace(ns, with_display_alias(x)) for ns in (:left, :right)]
        scalarized = [with_display_alias.(vec(Symbolics.scalarize(arr))) for arr in arrays]
        expected = [
            [sha_guess("($(ns)₊x(t))[$i, $j]") for i in 1:2, j in 1:2] for ns in (:left, :right)
        ]
        policy = MissingGuessValue.HashedRandom()
        for enabled in (false, true)
            guess_display_alias_enabled[] = enabled
            try
                guesses = varmap_to_vars(Dict(), arrays; missing_values = policy)
                @test guesses == expected
                @test allunique(vcat(vec.(guesses)...))
                for (vars, values) in zip(scalarized, expected)
                    @test varmap_to_vars(Dict(), vars; missing_values = policy) == vec(values)
                end
            finally
                guess_display_alias_enabled[] = false
            end
        end
    end
end

@testset "Named guess identifiers distinguish names and indices" begin
    @variables b literal_time
    @variables var"a.b" var"x(t)"
    named = only(@variables x(t))
    other_time = only(@variables x(literal_time))
    vector = only(@variables x[1:12])
    matrix = only(@variables x[1:2, 1:2])
    vars = [renamespace(:a, b), var"a.b", named, var"x(t)", other_time, vector[12], matrix[1, 2]]
    identifiers = ["a₊b", "var\"a.b\"", "x(t)", "var\"x(t)\"", "x(literal_time)", "x[12]", "x[1, 2]"]
    expected = sha_guess.(identifiers)
    @test allunique(expected)
    @test varmap_to_vars(Dict(), vars; missing_values = MissingGuessValue.HashedRandom()) == expected
end

@testset "Other symbolic forms retain the legacy seed" begin
    @variables sensor(..) downstream(t)
    w = sensor(t, 2)
    @mtkcompile sys = System(
        [D(w) ~ exp(w) + w - exp(1) - 1, D(downstream) ~ exp(downstream) + downstream - w],
        t; initialization_eqs = [D(w) ~ 0, D(downstream) ~ 0]
    )
    expected = Base.hash(Symbolics.unwrap(w)) / 0x1p64
    for use_scc in (true, false)
        prob = ODEProblem(sys, [], (0.0, 1.0); use_scc)
        ip = prob.f.initialization_data.initializeprob
        @test (ip isa SciMLBase.SCCNonlinearProblem) == use_scc
        blocks = use_scc ? ip.probs : (ip,)
        block = only(b for b in blocks if any(isequal(w), unknowns(b.f.sys)))
        idx = findfirst(isequal(w), unknowns(block.f.sys))
        @test block.u0[idx] == expected
    end
end

@testset "Offset-array initial values use consistent storage indices" begin
    @variables x(t)[0:2] y(t)
    @parameters idx::Int
    @mtkcompile sys = System([D(x[1]) ~ -x[1], D(y) ~ -y], t, [x[1], y], [idx])

    # The dense value uses one-based storage, so index 1 reads its first entry.
    direct, symbolic = map((x[1], x[idx])) do initial_value
        prob = ODEProblem(
            sys, [x => [10.0, 20.0, 30.0], idx => 1, y => initial_value],
            (0.0, 1.0); build_initializeprob = false
        )
        @test prob[x[1]] == 10.0
        return prob[y]
    end
    @test direct == symbolic == 10.0
end
