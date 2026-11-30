using ModelingToolkit, NonlinearSolve, OrdinaryDiffEqBDF, OrdinaryDiffEqNonlinearSolve, Test
using ModelingToolkit: Symbolics, t_nounits as t, D_nounits as D, renamespace
using ModelingToolkitBase: Shift, SymmapT, varmap_to_vars, write_guess_identifier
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
    # On Julia 1.12+, Symbolics 7.47's generated getproperty cannot see its
    # later-defined _literal_getproperty when diff2term lowers a record derivative.
    floor_world_age = VERSION >= v"1.12" && pkgversion(Symbolics) == v"7.47.0" &&
        pkgversion(SU) == v"4.55.0"
    sys = try
        mtkcompile(raw)
    catch err
        floor_world_age && err isa UndefVarError && err.var === :_literal_getproperty &&
            isdefined(err, :scope) && err.scope === Symbolics || rethrow()
        nothing
    end
    if floor_world_age && isnothing(sys)
        @test_broken sys isa System
    else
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
end

struct HashedGuessCallable end
(::HashedGuessCallable)(x) = sin(x)
@register_symbolic (f::HashedGuessCallable)(x)

@testset "Hashed guesses for symbolic calls with literal and opaque arguments" begin
    @variables component(..) downstream(t)
    for (argument, identifier) in (
            (π, "@irrational(@symbol(π))"),
            ("left", "@string(\"left\")"),
            (HashedGuessCallable()(t), nothing),
        )
        @testset "Argument $(typeof(argument))" begin
            w = component(t, argument)
            @mtkcompile sys = System(
                [D(w) ~ exp(w) + w - (exp(1.0) + 1), D(downstream) ~ exp(downstream) + downstream - w],
                t; initialization_eqs = [D(w) ~ 0, D(downstream) ~ 0]
            )
            guesses = Float64[]
            for opts in ((;), (; use_scc = false))
                prob = ODEProblem(sys, [], (0.0, 0.1); opts...)
                ip = prob.f.initialization_data.initializeprob
                @test (ip isa SciMLBase.SCCNonlinearProblem) == isempty(opts)
                blocks = isempty(opts) ? ip.probs : (ip,)
                block = only(b for b in blocks if any(isequal(w), unknowns(b.f.sys)))
                i = findfirst(isequal(w), unknowns(block.f.sys))
                guess = block.u0[i]
                @test 0 <= guess < 1
                push!(guesses, guess)
                integrator = init(prob, FBDF(); abstol = 1.0e-9, reltol = 1.0e-9)
                @test integrator[w] ≈ 1.0 atol = 1.0e-8
            end
            @test guesses[1] == guesses[2]
            if identifier !== nothing
                @test guesses[1] == sha_guess("component(t, $identifier)")
            end
        end
    end

    @variables y [irreducible = true]
    for (argument, identifier) in ((π, "@irrational(@symbol(π))"), ("left", "@string(\"left\")"))
        w = component(argument)
        @mtkcompile sys = System(
            [0 ~ exp(w) + w - (exp(1.0) + 1), 0 ~ exp(y) + y - w], nothing, [w, y], []
        )
        prob = SCCNonlinearProblem(sys, [])
        @test prob isa SciMLBase.SCCNonlinearProblem
        block = only(b for b in prob.probs if any(isequal(w), unknowns(b.f.sys)))
        @test 0 <= only(block.u0) < 1
        @test only(block.u0) == sha_guess("component($identifier)")
        sol = solve(prob, NewtonRaphson(); abstol = 1.0e-10, reltol = 1.0e-10)
        @test sol[w] ≈ 1.0 atol = 1.0e-8
    end
end

@testset "Canonical literals and opaque fallback encodings" begin
    @variables a xs[1:2] i::Int
    encode(x) = sprint(write_guess_identifier, Symbolics.unwrap(x))
    malformed = reinterpret(Char, 0xff000000)
    literals = (
        "left" => "@string(\"left\")",
        "a\"b" => "@string(\"a\\\"b\")",
        π => "@irrational(@symbol(π))",
        ℯ => "@irrational(@symbol(ℯ))",
        'a' => "@char(@97)",
        malformed => "@fallback(@symbol(Char), @$(hash(malformed)))",
        :left => "@symbol(left)",
        SU.Const{Symbolics.VartypeT}(1 + 2im) => "@complex(@1, @2)",
        ("left", :left) => "@tuple(@string(\"left\"), @symbol(left))",
    )
    codes = [encode(value) for (value, _) in literals]
    @test codes == collect(last.(literals))
    @test allunique(codes)

    closure = let amount = 2
        x -> x + amount
    end
    opaque = Symbolics.term(closure, Symbolics.unwrap(a); type = Real)
    @test startswith(encode(opaque), "@fallback(")
    @test encode(opaque) == encode(opaque)
    @test encode(xs[i]) == "xs[@index(i)]"
end

@testset "Hashed guesses for declared offset axes" begin
    @variables ox(t)[0:2] om(t)[0:1, 3:4]
    policy = MissingGuessValue.HashedRandom()
    for (var, elements, identifiers) in (
            (ox, [ox[i] for i in 0:2], ["(ox(t))[$i]" for i in 0:2]),
            (
                om,
                vec([om[i, j] for i in 0:1, j in 3:4]),
                vec(["(om(t))[$i, $j]" for i in 0:1, j in 3:4]),
            ),
        )
        @test [sprint(write_guess_identifier, Symbolics.unwrap(x)) for x in elements] == identifiers
        expected = reshape(sha_guess.(identifiers), size(var))
        whole_map = SymmapT()
        whole = only(varmap_to_vars(whole_map, [var]; missing_values = policy))
        stored = SU.unwrap_const(whole_map[Symbolics.unwrap(var)])
        @test size(stored) == size(var)
        @test axes(stored) == map(Base.OneTo, size(var))
        @test whole == stored == expected
        @test varmap_to_vars(whole_map, elements; missing_values = policy) == vec(expected)
        @test varmap_to_vars(Dict(), elements; missing_values = policy) == vec(expected)

        # A supplied element uses the same declared index as the hashed fallback.
        guesses = varmap_to_vars(Dict(first(elements) => 2.0), elements; missing_values = policy)
        @test guesses == [2.0; vec(expected)[2:end]]
    end
end

@testset "Offset-axis initial values and guesses" begin
    @variables x(t)[0:2] downstream(t)
    elements = [x[i] for i in 0:2]
    values = [0.25, 0.5, 0.75]
    equations = [D(w) ~ exp(w) + w - exp(1.0) - 1.0 for w in elements]
    @mtkcompile sys = System(equations, t)
    for op in ([x => values], elements .=> values)
        prob = ODEProblem(sys, op, (0.0, 1.0); build_initializeprob = false)
        @test [prob[w] for w in elements] == values
    end

    @mtkcompile init_sys = System(
        [equations; D(downstream) ~ exp(downstream) + downstream - sum(elements)], t;
        initialization_eqs = [D(w) ~ 0 for w in [elements; downstream]],
        guesses = [downstream => 0.6]
    )
    hashed = [sha_guess("(x(t))[$i]") for i in 0:2]
    for (guesses, expected) in (
                ([x => values], values), (elements .=> values, values), (Pair[], hashed),
            ), use_scc in (true, false)
        prob = ODEProblem(init_sys, [], (0.0, 1.0); guesses, use_scc)
        ip = prob.f.initialization_data.initializeprob
        @test (ip isa SciMLBase.SCCNonlinearProblem) == use_scc
        blocks = use_scc ? ip.probs : (ip,)
        actual = map(elements) do w
            block = only(b for b in blocks if any(isequal(w), unknowns(b.f.sys)))
            return block.u0[findfirst(isequal(w), unknowns(block.f.sys))]
        end
        @test actual == expected
        integrator = init(prob, FBDF(); abstol = 1.0e-9, reltol = 1.0e-9)
        @test [integrator[w] for w in elements] ≈ ones(3) atol = 1.0e-8
    end
end

@testset "Symbolic products retain operand order when it matters" begin
    @variables A[1:2, 1:2] B[1:2, 1:2] a b
    encode(x) = sprint(write_guess_identifier, Symbolics.unwrap(x))
    @test encode(A * B) != encode(B * A)
    @test encode(a * b) == encode(b * a)
end
