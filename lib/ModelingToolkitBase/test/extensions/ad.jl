using ModelingToolkitBase
using ModelingToolkitBase: t_nounits as t, D_nounits as D
using Zygote
using SymbolicIndexingInterface
using SciMLStructures
using OrdinaryDiffEqTsit5
using OrdinaryDiffEqNonlinearSolve
using NonlinearSolve
using SciMLSensitivity
using ForwardDiff
using StableRNGs
using ChainRulesCore
using ChainRulesCore: NoTangent
using ChainRulesTestUtils: test_rrule, rand_tangent

@variables x(t)[1:3] y(t)
@parameters p[1:3, 1:3] q
eqs = [
    D(x) ~ p * x
    D(y) ~ sum(p) + q * y
]
u0 = [
    x => zeros(3),
    y => 1.0,
]
ps = [
    p => zeros(3, 3),
    q => 1.0,
]
tspan = (0.0, 10.0)
@mtkcompile sys = System(eqs, t)
prob = ODEProblem(sys, [u0; ps], tspan)
sol = solve(prob, Tsit5())

mtkparams = parameter_values(prob)
new_p = rand(14)
gs = gradient(new_p) do new_p
    new_params = SciMLStructures.replace(SciMLStructures.Tunable(), mtkparams, new_p)
    new_prob = remake(prob, p = new_params)
    new_sol = solve(new_prob, Tsit5())
    sum(new_sol)
end

@testset "Issue#2997" begin
    pars = @parameters y0 mh Tγ0 Th0 h ργ0
    vars = @variables x(t)
    @named sys = System(
        [D(x) ~ y0],
        t,
        vars,
        pars;
        initial_conditions = [
            y0 => mh * 3.1 / (2.3 * Th0),
            mh => 123.4,
            Th0 => (4 / 11)^(1 / 3) * Tγ0,
            Tγ0 => (15 / π^2 * ργ0 * (2 * h)^2 / 7)^(1 / 4) / 5,
        ]
    )
    sys = mtkcompile(sys)

    function x_at_0(θ)
        prob = ODEProblem(sys, [sys.x => 1.0, sys.ργ0 => θ[1], sys.h => θ[2]], (0.0, 1.0))
        return prob.u0[1]
    end

    @test ForwardDiff.gradient(x_at_0, [0.3, 0.7]) == zeros(2)
end

@parameters a b[1:3] d::Integer e[1:3] f[1:3, 1:3]::Int g::Vector{AbstractFloat} h::String
@discretes c(t)
@named sys = System(
    Equation[], t, [], [a, b, c, d, e, f, g, h],
    continuous_events = [
        ModelingToolkitBase.SymbolicContinuousCallback(
            [a ~ 0] => [c ~ 0], discrete_parameters = c, iv = t
        ),
    ]
)
sys = complete(sys)

ivs = Dict(
    c => 3a, b => ones(3), a => 1.0, d => 4, e => [5.0, 6.0, 7.0],
    f => ones(Int, 3, 3), g => [0.1, 0.2, 0.3], h => "foo"
)

ps = MTKParameters(sys, ivs)

varmap = Dict(
    a => 1.0f0, b => 3ones(Float32, 3), c => 2.0,
    e => Float32[0.4, 0.5, 0.6], g => ones(Float32, 4)
)
get_values = getp(sys, [a, b..., c, e...])
get_g = getp(sys, g)
for (_idxs, vals) in [
        # all portions
        (collect(keys(varmap)), collect(values(varmap))),
        # non-arrays
        (keys(varmap), values(varmap)),
        # tunable only
        ([a], [varmap[a]]),
        ([a, b], (varmap[a], varmap[b])),
        ([a, b[2]], (varmap[a], varmap[b][2])),
    ]
    for idxs in [_idxs, map(i -> parameter_index(sys, i), collect(_idxs))]
        loss = function (p)
            newps = remake_buffer(sys, ps, idxs, p)
            return sum(get_values(newps)) + sum(get_g(newps))
        end

        grad = Zygote.gradient(loss, vals)[1]
        for (val, g) in zip(vals, grad)
            @test eltype(val) == eltype(g)
            if val isa Number
                @test isone(g)
            else
                @test all(isone, g)
            end
        end
    end
end

idxs = (parameter_index(sys, a), parameter_index(sys, b))
vals = (1.0f0, 3ones(Float32, 3))
tangent = rand_tangent(ps)
fwd, back = ChainRulesCore.rrule(remake_buffer, sys, ps, idxs, vals)
@inferred back(tangent)

@testset "Flat cotangent for mixed parameter replacements" begin
    @parameters updated retained constant_param [tunable = false]
    @named mixed_sys = System(Equation[], t, [], [updated, retained, constant_param])
    mixed_sys = complete(mixed_sys)
    oldbuf = MTKParameters(
        mixed_sys, [updated => 2.0, retained => 3.0, constant_param => 5.0]
    )
    original = copy(oldbuf)
    indices = (updated, constant_param)
    replacements = [7.0, 11.0]
    updated_idx = parameter_index(mixed_sys, updated)
    retained_idx = parameter_index(mixed_sys, retained)
    constant_idx = parameter_index(mixed_sys, constant_param)
    @test updated_idx.portion isa SciMLStructures.Tunable
    @test constant_idx.portion isa SciMLStructures.Constants

    newbuf, back = Zygote.pullback(remake_buffer, mixed_sys, oldbuf, indices, replacements)
    @test getp(mixed_sys, [updated, retained, constant_param])(newbuf) == [7.0, 3.0, 11.0]

    # Seed the pullback for the objective 3 * updated - 2 * retained.
    seed = similar(oldbuf.tunable)
    seed[updated_idx.idx] = 3.0
    seed[retained_idx.idx] = -2.0
    original_seed = copy(seed)
    _, oldbuf′, _, replacements′ = back(seed)
    @test oldbuf′.tunable[updated_idx.idx] == 0.0
    @test oldbuf′.tunable[retained_idx.idx] == -2.0
    @test replacements′[1] == 3.0
    @test replacements′[2] === nothing # Zygote's representation of a zero tangent
    _, rule_back = ChainRulesCore.rrule(
        remake_buffer, mixed_sys, oldbuf, indices, replacements
    )
    @test last(rule_back(seed))[2] isa ChainRulesCore.ZeroTangent

    @test !Base.mightalias(oldbuf′.tunable, seed)
    @test oldbuf == original
    @test replacements == [7.0, 11.0]
    @test seed == original_seed
end

@testset "remake_buffer pullback composition" begin
    @parameters updated retained constant_param [tunable = false]
    @named sys = System(Equation[], t, [], [updated, retained, constant_param])
    sys = complete(sys)
    parameters = [updated => 2.0, retained => 3.0, constant_param => 5.0]
    oldbuf = MTKParameters(sys, parameters)
    updated_idx = parameter_index(sys, updated)
    retained_idx = parameter_index(sys, retained)
    seed = zeros(2)
    seed[updated_idx.idx] = 3.0
    seed[retained_idx.idx] = -2.0
    replacements = [7.0, 11.0]
    indices = (updated, constant_param)
    get_updated = getp(sys, updated)
    get_retained = getp(sys, retained)

    @testset "Replacement cotangent accumulation" begin
        function loss(vals)
            newbuf = remake_buffer(sys, oldbuf, indices, vals)
            # Model a consumer whose pullback returns the flat tunable cotangent.
            seeded = Zygote.hook(_ -> seed, newbuf)
            return 3 * get_updated(seeded) - 2 * get_retained(seeded) + sum(vals)
        end
        @test only(Zygote.gradient(loss, replacements)) == [4.0, 1.0]
        @test only(Zygote.gradient(loss, reshape(replacements, 1, 2))) == [4.0 1.0]
    end

    @testset "Static flat seed with $storage primal buffer" for (storage, p_constructor) in (
            ("vector", identity), ("static", x -> ModelingToolkitBase.SVector{length(x)}(x)),
        )
        buf = MTKParameters(sys, parameters; p_constructor)
        before = copy(buf)
        static_seed = ModelingToolkitBase.SVector(seed...)
        newbuf, back = ChainRulesCore.rrule(remake_buffer, sys, buf, indices, replacements)
        @test get_updated(newbuf) == 7.0
        _, _, buf′, _, vals′ = back(static_seed)
        @test buf′.tunable isa typeof(buf.tunable)
        @test buf′.tunable[updated_idx.idx] == 0.0
        @test buf′.tunable[retained_idx.idx] == -2.0
        @test vals′[1] == 3.0
        @test vals′[2] isa ChainRulesCore.ZeroTangent
        @test buf == before
    end

    structured_seed = ChainRulesCore.Tangent{typeof(oldbuf)}(;
        tunable = seed, initials = ZeroTangent(), discrete = ZeroTangent(),
        constant = ZeroTangent(), nonnumeric = ZeroTangent()
    )
    @testset "Repeated parameter index with $kind seed" for (kind, cotangent) in (
            ("flat", seed), ("structured", structured_seed),
        )
        newbuf, back = ChainRulesCore.rrule(
            remake_buffer, sys, oldbuf, (updated_idx, updated_idx), (7.0, 11.0)
        )
        @test get_updated(newbuf) == 11.0
        _, _, buf′, _, vals′ = back(cotangent)
        @test vals′ == (0.0, 3.0)
        @test buf′.tunable[updated_idx.idx] == 0.0
        @test buf′.tunable[retained_idx.idx] == -2.0
    end
end

@testset "Dual type promotion in remake with dummy derivatives" begin # https://github.com/SciML/ModelingToolkit.jl/issues/3336
    # Throw ball straight up into the air
    @variables y(t)
    eqs = [D(D(y)) ~ -9.81]
    initialization_eqs = [y^2 ~ 0] # initialize y = 0 in a way that builds an initialization problem
    @named sys = System(eqs, t; initialization_eqs)
    sys = mtkcompile(sys)

    # Find initial throw velocity that reaches exactly 10 m after 1 s
    dprob0 = ODEProblem(sys, [D(y) => NaN], (0.0, 1.0); guesses = [y => 0.0])
    function f(ics, _)
        dprob = remake(dprob0, u0 = Dict(D(y) => ics[1]))
        dsol = solve(dprob, Tsit5())
        return [dsol[y][end] - 10.0]
    end
    nprob = NonlinearProblem(f, [1.0])
    nsol = solve(nprob, NewtonRaphson())
    @test nsol[1] ≈ 10.0 / 1.0 + 9.81 * 1.0 / 2 # anal free fall solution is y = v0*t - g*t^2/2 -> v0 = y/t + g*t/2
end

@testset "`sys.var` is non-differentiable" begin
    @variables x(t)
    @mtkcompile sys = System(D(x) ~ x, t)
    prob = ODEProblem(sys, [x => 1.0], (0.0, 1.0))

    grad = Zygote.gradient(prob) do prob
        prob[sys.x]
    end
end

@testset "`p` provided to `solve` is respected" begin
    @component function Linear(; name, α = 1.5)
        pars = @parameters begin
            α = α
        end

        systems = @named begin
        end

        vars = @variables begin
            x(t) = 1.0, [description = "Prey"]
        end

        equations = Equation[
            D(x) ~ -α * x,
        ]

        return System(equations, t, vars, pars; name, systems)
    end

    @mtkcompile linear = Linear()
    problem = ODEProblem(linear, [], (0.0, 1.0))
    solution = solve(problem, Tsit5(), saveat = 0.1)
    rng = StableRNG(42)
    data = (;
        t = solution.t,
        # [[y, x], :]
        measurements = Array(solution),
    )
    data.measurements .+= 0.05 * randn(rng, size(data.measurements))

    p0, repack, _ = SciMLStructures.canonicalize(SciMLStructures.Tunable(), problem.p)

    objective = let repack = repack, problem = problem
        (p, data) -> begin
            pnew = repack(p)
            sol = solve(problem, Tsit5(), p = pnew, saveat = data.t)
            sum(abs2, sol .- data.measurements) / size(data.t, 1)
        end
    end

    # Check 0.0031677344878386607
    @test_nowarn objective(p0, data)

    fd = ForwardDiff.gradient(Base.Fix2(objective, data), p0)
    zg = Zygote.gradient(Base.Fix2(objective, data), p0)

    @test fd ≈ zg[1] atol = 1.0e-6
end

@testset "`add_diffcache` buffers get no cotangent through an `MTKParameters` rebuild" begin
    @variables x(t)
    @parameters a
    @named sys = System([D(x) ~ -a * x], t)
    sys, _ = ModelingToolkitBase.add_diffcache(sys, 3)
    prob = ODEProblem(mtkcompile(sys), [x => 1.0, a => 2.0], (0.0, 1.0))
    p = parameter_values(prob)
    _, pullback = ChainRulesCore.rrule(
        MTKParameters, p.tunable, p.initials, p.discrete, p.constant, p.nonnumeric, p.caches
    )
    dt = Tangent{typeof(p)}(; tunable = ones(length(p.tunable)), initials = ones(length(p.initials)), caches = p.caches)
    grads = pullback(dt)
    @test grads[2] == ones(length(p.tunable))
    @test grads[3] == ones(length(p.initials))
    @test grads[end] isa NoTangent
end
