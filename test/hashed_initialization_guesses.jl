using ModelingToolkit, NonlinearSolve, OrdinaryDiffEqBDF, OrdinaryDiffEqNonlinearSolve, Test
using ModelingToolkit: Symbolics, t_nounits as t, D_nounits as D, renamespace
using ModelingToolkitBase: Shift, varmap_to_vars, write_guess_identifier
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

struct HashedGuessInner
    b::Float64
end
@symstruct HashedGuessInner

struct HashedGuessOuter
    a::HashedGuessInner
    var"a.b"::Float64
end
@symstruct HashedGuessOuter

function hashed_guess_fields(s)
    # Construct the same projections as `s.a.b` and `getproperty(s, Symbol("a.b"))`.
    # The operator API also works on Symbolics 7.47 with Julia's stricter world ages.
    a = Symbolics.SymbolicGetproperty{HashedGuessOuter, :a}()(s)
    nested = Symbolics.SymbolicGetproperty{HashedGuessInner, :b}()(a)
    dotted = Symbolics.SymbolicGetproperty{HashedGuessOuter, Symbol("a.b")}()(s)
    return nested, dotted
end

@testset "Canonical hashed guess identifiers" begin
    @variables u
    plain = only(@variables x)
    state = only(@variables x(t))
    vector = only(@variables x[1:12])
    matrix = only(@variables x[1:2, 1:2])
    literal_call = only(@variables var"x(t)")
    @variables s(t)::HashedGuessOuter
    p, q = hashed_guess_fields(s)
    aliased_t, aliased_u = with_display_alias.((t, u))
    Dₜ, Dᵤ = Differential.((aliased_t, aliased_u))
    nested = Dₜ(Dₜ(state))
    second = Differential(aliased_t, 2)(state)
    fixtures = (
        with_display_alias(plain) => "x",
        with_display_alias(state) => "x(t)",
        with_display_alias(vector[1]) => "x[1]",
        with_display_alias(matrix[1, 2]) => "x[1, 2]",
        with_display_alias(vector[12]) => "x[12]",
        with_display_alias(renamespace(:sys, plain)) => "sys₊x",
        with_display_alias(literal_call) => "var\"x(t)\"",
        with_display_alias(p) => "s(t).a.b",
        with_display_alias(q) => "s(t).var\"a.b\"",
        Dₜ(state) => "@Differential(t, @1)(x(t))",
        second => "@Differential(t, @2)(x(t))",
        Dₜ(Dᵤ(state)) => "@Differential(t, @1)(@Differential(u, @1)(x(t)))",
        Shift(aliased_t, -1)(state) => "@Shift(t, @-1)(x(t))",
    )
    policy = MissingGuessValue.HashedRandom()
    @test isequal(nested, second)
    try
        for enabled in (false, true)
            guess_display_alias_enabled[] = enabled
            bytes = [sprint(write_guess_identifier, Symbolics.unwrap(var)) for (var, _) in fixtures]
            @test allunique(bytes)
            @test bytes == collect(last.(fixtures))
            @test sprint(write_guess_identifier, Symbolics.unwrap(nested)) == bytes[11]
            for (var, name) in fixtures
                @test only(varmap_to_vars(Dict(), [var]; missing_values = policy)) == sha_guess(name)
            end
        end
    finally
        guess_display_alias_enabled[] = false
    end
end

@testset "Literal dots in fields retain distinct initialization guesses" begin
    @variables s(t)::HashedGuessOuter downstream(t)
    p, q = hashed_guess_fields(s)
    @test !isequal(p, q)
    expected = [sha_guess("s(t).a.b"), sha_guess("s(t).var\"a.b\"")]
    @test allunique(expected)
    policy = MissingGuessValue.HashedRandom()
    @test varmap_to_vars(Dict(), [p, q]; missing_values = policy) == expected

    @named raw = System(
        [
            D(p) ~ log((p - q)^2) - log(0.36), D(q) ~ exp(p + q) - exp(1.0),
            D(downstream) ~ downstream^3 + downstream - p - 1.2,
        ],
        t, [s, downstream], []; initialization_eqs = [D(p) ~ 0, D(q) ~ 0, D(downstream) ~ 0],
        guesses = [downstream => 1.0]
    )
    sys = mtkcompile(raw)
    for opts in ((;), (; use_scc = false))
        prob = ODEProblem(sys, [], (0.0, 1.0); opts...)
        ip = prob.f.initialization_data.initializeprob
        @test (ip isa SciMLBase.SCCNonlinearProblem) == isempty(opts)
        blocks = isempty(opts) ? ip.probs : (ip,)
        block = only(b for b in blocks if any(isequal(p), unknowns(b.f.sys)))
        indices = Int[findfirst(isequal(v), unknowns(block.f.sys)) for v in (p, q)]
        @test block.u0[indices] == expected
        integrator = init(prob, FBDF(); abstol = 1.0e-10, reltol = 1.0e-10)
        @test integrator[p] ≈ 0.8 atol = 1.0e-8
        @test integrator[q] ≈ 0.2 atol = 1.0e-8
    end
end
