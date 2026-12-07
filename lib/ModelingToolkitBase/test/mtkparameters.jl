using ModelingToolkitBase
using ModelingToolkitBase: t_nounits as t, D_nounits as D, MTKParameters
using SymbolicIndexingInterface, StaticArrays
using LinearAlgebra: Diagonal, I
using SciMLStructures: SciMLStructures, canonicalize, Tunable, Discrete, Constants
using ModelingToolkitStandardLibrary.Electrical, ModelingToolkitStandardLibrary.Blocks
using BlockArrays: BlockedArray, BlockedVector, Block
using OrdinaryDiffEq
using DiffEqBase
using ForwardDiff
using Test

@discretes c(t)
@parameters a b d::Integer e[1:3] f[1:3, 1:3]::Int g::Vector{AbstractFloat} h::String
@named sys = System(
    Equation[], t, [], [a, b, c, d, e, f, g, h];
    continuous_events = [
        ModelingToolkitBase.SymbolicContinuousCallback(
            [a ~ 0] => [c ~ 0], discrete_parameters = c
        ),
    ], bindings = [b => 2a],
    initial_conditions = Dict(a => 0.0)
)
sys = complete(sys)

ivs = Dict(
    c => 3a, d => 4, e => [5.0, 6.0, 7.0],
    f => ones(Int, 3, 3), g => [0.1, 0.2, 0.3], h => "foo"
)

ps = MTKParameters(sys, ivs)
@test_nowarn copy(ps)
ps_copy = copy(ps)
ps_field_equals = map(fieldnames(typeof(ps))) do f
    getfield(ps, f) == getfield(ps_copy, f)
end
@test all(ps_field_equals)
# dependent initialization, also using defaults
@test getp(sys, a)(ps) == getp(sys, b)(ps) == getp(sys, c)(ps) == 0.0
@test getp(sys, d)(ps) isa Int

@testset "`p_constructor`" begin
    ps2 = MTKParameters(sys, ivs; p_constructor = x -> SArray{Tuple{size(x)...}}(x))
    @test ps2.tunable isa SVector
    @test ps2.initials isa SVector
    @test ps2.discrete isa Tuple{<:BlockedVector{Float64, <:SVector}}
    @test all(Base.Fix2(isa, SVector), ps2.constant)
    @test any(Base.Fix2(isa, SVector{1, <:SMatrix}), ps2.constant)
    @test ps2.nonnumeric isa Tuple{<:SVector}
end

ivs[a] = 1.0
ps = MTKParameters(sys, ivs)
for (p, val) in ivs
    if isequal(p, c)
        val = 3ivs[a]
    end
    idx = parameter_index(sys, p)
    # ensure getindex with `ParameterIndex` works
    @test ps[idx] == getp(sys, p)(ps) == val
end

# ensure setindex! with `ParameterIndex` works
ps[parameter_index(sys, a)] = 3.0
@test getp(sys, a)(ps) == 3.0
setp(sys, a)(ps, 1.0)

@test getp(sys, a)(ps) == getp(sys, b)(ps) / 2 == getp(sys, c)(ps) / 3 == 1.0

for (portion, values) in [
        (Tunable(), [1.0, 5.0, 6.0, 7.0])
        (Discrete(), [3.0])
        (Constants(), vcat([0.1, 0.2, 0.3], ones(9), [4.0]))
    ]
    buffer, repack, alias = canonicalize(portion, ps)
    @test alias
    @test sort(collect(buffer)) == values
    @test all(
        isone,
        canonicalize(portion, SciMLStructures.replace(portion, ps, ones(length(buffer))))[1]
    )
    # make sure it is out-of-place
    @test sort(collect(buffer)) == values
    SciMLStructures.replace!(portion, ps, ones(length(buffer)))
    # make sure it is in-place
    @test all(isone, canonicalize(portion, ps)[1])
    global ps = repack(zeros(length(buffer)))
    @test all(iszero, canonicalize(portion, ps)[1])
end

setp(sys, a)(ps, 2.0) # test set_parameter!
@test getp(sys, a)(ps) == 2.0

setp(sys, e)(ps, 5ones(3)) # with an array
@test getp(sys, e)(ps) == 5ones(3)

setp(sys, f[2, 2])(ps, 42) # with a sub-index
@test getp(sys, f[2, 2])(ps) == 42

setp(sys, g)(ps, ones(100)) # with non-fixed-length array
@test getp(sys, g)(ps) == ones(100)

setp(sys, h)(ps, "bar") # with a non-numeric
@test getp(sys, h)(ps) == "bar"

varmap = Dict(
    a => 1.0f0, b => 5.0f0, c => 2.0, d => 0x05, e => Float32[0.4, 0.5, 0.6],
    f => 3ones(UInt, 3, 3), g => ones(Float32, 4), h => "bar"
)
@test_deprecated remake_buffer(sys, ps, varmap)
@test_warn ["Symbolic variable b", "non-dependent", "parameter"] remake_buffer(
    sys, ps, keys(varmap), values(varmap)
)
newps = remake_buffer(sys, ps, keys(varmap), values(varmap))

for fname in (:tunable, :discrete, :constant)
    # ensure same number of sub-buffers
    @test length(getfield(ps, fname)) == length(getfield(newps, fname))
end

@test getp(sys, a)(newps) isa Float32
@test getp(sys, b)(newps) == 2.0f0 # ensure dependent update still happened, despite explicit value
@test getp(sys, c)(newps) isa Float64
@test getp(sys, d)(newps) isa UInt8
@test getp(sys, f)(newps) isa Matrix{UInt}
@test getp(sys, g)(newps) isa Vector{Float32}

@testset "Type-stability of `remake_buffer`" begin
    prob = ODEProblem(sys, ivs, (0.0, 1.0))

    idxs = (a, c, d, e, f, g, h)
    vals = (1.0, 2.0, 3, ones(3), ones(Int, 3, 3), ones(2), "a")

    setter = setsym_oop(prob, idxs)
    @test_nowarn @inferred setter(prob, vals)
    @test_throws ErrorException @inferred setter(prob, collect(vals))

    idxs = (a, c, e...)
    vals = Float16[1.0, 2.0, 3.0, 4.0, 5.0]
    setter = setsym_oop(prob, idxs)
    @test_nowarn @inferred setter(prob, vals)

    idxs = [a, e]
    vals = (Float16(1.0), ForwardDiff.Dual{Nothing, Float16, 0}[1.0, 2.0, 3.0])
    setter = setsym_oop(prob, idxs)
    @test_nowarn @inferred setter(prob, vals)
end

ps = MTKParameters(sys, ivs)
function loss(value, sys, ps)
    @test value isa ForwardDiff.Dual
    ps = remake_buffer(sys, ps, (a,), (value,))
    return getp(sys, a)(ps) + getp(sys, b)(ps)
end

@test ForwardDiff.derivative(x -> loss(x, sys, ps), 1.5) == 3.0

# Issue#2615
@parameters p::Vector{Float64}
@variables X(t)
eq = D(X) ~ p[1] - p[2] * X
@mtkcompile osys = System([eq], t)

u0 = [X => 1.0]
ps = [p => [2.0, 0.1]]
p = MTKParameters(osys, [ps; u0])
@test sort(p.tunable) == [0.1, 2.0]

# Ensure partial update promotes the buffer
@parameters p q r
@named sys = System(Equation[], t, [], [p, q, r])
sys = complete(sys)
ps = MTKParameters(sys, [p => 1.0, q => 2.0, r => 3.0])
newps = remake_buffer(sys, ps, (p,), (1.0f0,))
@test newps.tunable isa Vector{Float32}
@test newps.tunable == [1.0f0, 2.0f0, 3.0f0]

# Issue#2624
@parameters p d
@variables X(t)
eqs = [D(X) ~ p - d * X]
@mtkcompile sys = System(eqs, t)

u0 = [X => 1.0]
tspan = (0.0, 100.0)
ps = [p => 1.0] # Value for `d` is missing

@test_throws "Could not evaluate" ODEProblem(sys, [u0; ps], tspan)
@test_nowarn ODEProblem(sys, [u0; ps; [d => 1.0]], tspan)

# scalar parameters only
function level1()
    @parameters p1 = 0.5 [tunable = true] p2 = 1 [tunable = true] p3 = 3 [tunable = false] p4 = 3 [tunable = true] y0
    @variables x(t) = 2 y(t) = y0
    D = Differential(t)

    eqs = [
        D(x) ~ p1 * x - p2 * x * y
        D(y) ~ -p3 * y + p4 * x * y
    ]

    sys = mtkcompile(
        complete(
            System(
                eqs, t, name = :sys, bindings = [y0 => 2p4]
            )
        )
    )
    return prob = ODEProblem{true, SciMLBase.FullSpecialize}(sys, [], (0.0, 3.0))
end

# scalar and vector parameters
function level2()
    @parameters p1 = 0.5 [tunable = true] (p23[1:2] = [1, 3.0]) [tunable = true] p4 = 3 [tunable = false] y0
    @variables x(t) = 2 y(t) = y0
    D = Differential(t)

    eqs = [
        D(x) ~ p1 * x - p23[1] * x * y
        D(y) ~ -p23[2] * y + p4 * x * y
    ]

    sys = mtkcompile(
        complete(
            System(
                eqs, t, name = :sys, bindings = [y0 => 2p4]
            )
        )
    )
    return prob = ODEProblem{true, SciMLBase.FullSpecialize}(sys, [], (0.0, 3.0))
end

# scalar and vector parameters with different scalar types
function level3()
    @parameters p1 = 0.5 [tunable = true] (p23[1:2] = [1, 3.0]) [tunable = true] p4::Int = 3 [tunable = true] y0::Int
    @variables x(t) = 2 y(t) = y0
    D = Differential(t)

    eqs = [
        D(x) ~ p1 * x - p23[1] * x * y
        D(y) ~ -p23[2] * y + p4 * x * y
    ]

    sys = mtkcompile(
        complete(
            System(
                eqs, t, name = :sys, bindings = [y0 => 2p4]
            )
        )
    )
    return prob = ODEProblem{true, SciMLBase.FullSpecialize}(sys, [], (0.0, 3.0))
end

@testset "level$i" for (i, prob) in enumerate([level1(), level2(), level3()])
    ps = prob.p
    @testset "Type stability of $portion" for portion in [
            Tunable(), Discrete(), Constants(),
        ]
        @inferred canonicalize(portion, ps)

        buffer, repack, alias = canonicalize(portion, ps)

        @inferred SciMLStructures.replace(
            portion, ps, ones(length(buffer))
        )
        @inferred MTKParameters SciMLStructures.replace(portion, ps, ones(length(buffer)))

        @inferred SciMLStructures.replace!(portion, ps, ones(length(buffer)))
    end
end

# Issue#2642
@parameters α β γ δ
@variables x(t) y(t)
eqs = [
    D(x) ~ (α - β * y) * x
    D(y) ~ (δ * x - γ) * y
]
@mtkcompile odesys = System(eqs, t)
odeprob = ODEProblem(
    odesys, [x => 1.0, y => 1.0, α => 1.5, β => 1.0, γ => 3.0, δ => 1.0], (0.0, 10.0)
)
tunables, _... = canonicalize(Tunable(), odeprob.p)
@test tunables isa AbstractVector{Float64}

function loss(x)
    ps = odeprob.p
    newps = SciMLStructures.replace(Tunable(), ps, x)
    newprob = remake(odeprob, p = newps)
    sol = solve(newprob, Tsit5())
    return sum(sol)
end

@test_nowarn ForwardDiff.gradient(loss, collect(tunables))

VDual = Vector{<:ForwardDiff.Dual}
VVDual = Vector{<:Vector{<:ForwardDiff.Dual}}

@testset "A portion with many buffer types is indexed without dynamic dispatch" begin
    # Five element types, so five `Constants` buffers, indexed with a runtime number.
    @parameters i8::Int8 i16::Int16 i32::Int32 i64::Int64 u32::UInt32
    @named manybufs = System(Equation[], t, [], [i8, i16, i32, i64, u32])
    manybufs = complete(manybufs)
    ps = MTKParameters(manybufs, Dict(i8 => 1, i16 => 2, i32 => 3, i64 => 4, u32 => 5))
    @test length(ps.constant) == 5
    idx = parameter_index(manybufs, i32)
    @test parameter_values(ps, idx) === Int32(3)
    # Julia 1.10 widens the union of the five element types to `Any`.
    @test only(Base.return_types(parameter_values, (typeof(ps), typeof(idx)))) !== Any skip = VERSION < v"1.11"
    # Measured inside a function so only `set_parameter!` is counted; dynamic dispatch would box.
    write_allocs(ps, val, idx) = @allocated set_parameter!(ps, val, idx)
    write_allocs(ps, Int32(100_000), idx)
    @test parameter_values(ps, idx) === Int32(100_000)
    @test write_allocs(ps, Int32(200_000), idx) == 0
    @test parameter_values(ps, idx) === Int32(200_000)
end

@testset "Parameter type validation" begin
    abstract type AbstractFooT end
    struct Foo{T} <: AbstractFooT
        x::T
    end

    @parameters a b::Int c::Vector{Float64} d[1:2, 1:2]::Int e::Foo{Int} f::AbstractFooT
    @named sys = System(Equation[], t, [], [a, b, c, d, e, f])
    sys = complete(sys)
    ps = MTKParameters(
        sys,
        Dict(
            a => 1.0, b => 2, c => 3ones(2),
            d => 3ones(Int, 2, 2), e => Foo(1), f => Foo("a")
        )
    )
    @test_nowarn setp(sys, c)(ps, ones(4)) # so this is fixed when SII is fixed
    @test_throws DimensionMismatch set_parameter!(
        ps, 4ones(Int, 3, 2), parameter_index(sys, d)
    )
    @test_throws DimensionMismatch set_parameter!(
        ps, 4ones(Int, 4), parameter_index(sys, d)
    ) # size has to match, not just length
    @test_nowarn setp(sys, f)(ps, Foo(:a)) # can change non-concrete type

    # Same flexibility is afforded to `b::Int` to allow for ForwardDiff
    for sym in [a, b]
        @test_nowarn remake_buffer(sys, ps, (sym,), (1,))
        newps = @test_nowarn remake_buffer(sys, ps, (sym,), (1.0f0,)) # Can change type if it's numeric
        @test getp(sys, sym)(newps) isa Float32
        newps = @test_nowarn remake_buffer(sys, ps, sym, ForwardDiff.Dual(1.0))
        @test getp(sys, sym)(newps) isa ForwardDiff.Dual
        @test_throws TypeError remake_buffer(sys, ps, (sym,), (:a,)) # still has to be numeric
    end

    newps = @test_nowarn remake_buffer(sys, ps, (c,), (view(1.0:4.0, 2:4),)) # can change type of array
    @test getp(sys, c)(newps) == 2.0:4.0
    @test parameter_values(newps, parameter_index(sys, c)) ≈ [2.0, 3.0, 4.0]
    @test_throws TypeError remake_buffer(sys, ps, (c,), ([:a, :b, :c],)) # can't arbitrarily change eltype
    @test_throws TypeError remake_buffer(sys, ps, (c,), (:a,)) # can't arbitrarily change type

    newps = @test_nowarn remake_buffer(sys, ps, (d,), (ForwardDiff.Dual.(ones(2, 2)),)) # can change eltype
    @test_throws TypeError remake_buffer(sys, ps, (d,), ([:a :b; :c :d],)) # eltype still has to be numeric
    @test getp(sys, d)(newps) isa Matrix{<:ForwardDiff.Dual}

    @test_throws TypeError remake_buffer(sys, ps, (e,), (Foo(2.0),)) # need exact same type for nonnumeric
    @test_nowarn remake_buffer(sys, ps, (f,), (Foo(:a),))
end

@testset "Error on missing parameter defaults" begin
    @parameters a b c
    @named sys = System(Equation[], t, [], [a, b]; initial_conditions = Dict(b => 2c))
    sys = complete(sys)
    @test_throws ["Could not evaluate", "b", "Missing", "2c"] MTKParameters(sys, [a => 1.0])
end

@testset "Issue#2804" begin
    @parameters k[1:4]
    @variables (V(t))[1:2]
    eqs = [
        D(V[1]) ~ k[1] - k[2] * V[1],
        D(V[2]) ~ k[3] - k[4] * V[2],
    ]
    @mtkcompile osys_scal = System(eqs, t, [V[1], V[2]], [k[1], k[2], k[3], k[4]])

    u0 = [V => [10.0, 20.0]]
    ps_vec = [k => [2.0, 3.0, 4.0, 5.0]]
    ps_scal = [k[1] => 1.0, k[2] => 2.0, k[3] => 3.0, k[4] => 4.0]
    oprob_scal_scal = ODEProblem(osys_scal, [u0; ps_scal], 1.0)
    newoprob = remake(oprob_scal_scal; p = ps_vec, build_initializeprob = false)
    @test newoprob.ps[k] == [2.0, 3.0, 4.0, 5.0]
end

# Parameter timeseries
ps = MTKParameters(
    [1.0, 1.0], (), (BlockedArray(zeros(4), [2, 2]),),
    (), (), ()
)
ps2 = SciMLStructures.replace(Discrete(), ps, ones(4))
@test typeof(ps2.discrete) == typeof(ps.discrete)
with_updated_parameter_timeseries_values(
    sys, ps, 1 => ModelingToolkitBase.NestedGetIndex(([5.0, 10.0],))
)
@test ps.discrete[1][Block(1)] == [5.0, 10.0]
with_updated_parameter_timeseries_values(
    sys, ps, 1 => ModelingToolkitBase.NestedGetIndex(([3.0, 30.0],)),
    2 => ModelingToolkitBase.NestedGetIndex(([4.0, 40.0],))
)
@test ps.discrete[1][Block(1)] == [3.0, 30.0]
@test ps.discrete[1][Block(2)] == [4.0, 40.0]
@test SciMLBase.get_saveable_values(sys, ps, 1).x == (ps.discrete[1][Block(1)],)

# With multiple types and clocks
ps = MTKParameters(
    (), (),
    (
        BlockedArray([1.0, 2.0, 3.0, 4.0, 5.0, 6.0], [3, 3]),
        BlockedArray(falses(1), [1, 0]),
    ),
    (), (), ()
)
@test SciMLBase.get_saveable_values(sys, ps, 1).x isa Tuple{Vector{Float64}, BitVector}
tsidx1 = 1
tsidx2 = 2
@test length(ps.discrete[1][Block(tsidx1)]) == 3
@test length(ps.discrete[2][Block(tsidx1)]) == 1
@test length(ps.discrete[1][Block(tsidx2)]) == 3
@test length(ps.discrete[2][Block(tsidx2)]) == 0
with_updated_parameter_timeseries_values(
    sys, ps, tsidx1 => ModelingToolkitBase.NestedGetIndex(([10.0, 11.0, 12.0], [false]))
)
@test ps.discrete[1][Block(tsidx1)] == [10.0, 11.0, 12.0]
@test ps.discrete[2][Block(tsidx1)][] == false

@testset "Avoid specialization of nonnumeric parameters on `remake_buffer`" begin
    @variables x(t)
    @parameters p::Any
    @named sys = System(D(x) ~ x, t, [x], [p])
    sys = complete(sys)
    ps = MTKParameters(sys, [p => 1.0])
    @test ps.nonnumeric isa Tuple{Vector{Any}}
    ps2 = remake_buffer(sys, ps, [p], [:a])
    @test ps2.nonnumeric isa Tuple{Vector{Any}}
end

struct ReplaceFoo
    x::Float64
end

@testset "`replace` keeps the types of nonnumeric and cache buffers" begin
    @variables x(t)
    @parameters k h::ReplaceFoo
    @named sys = System(D(x) ~ -k * x, t, [x], [k, h])
    sys, _ = ModelingToolkitBase.add_diffcache(sys, 3)
    sys = complete(sys)
    ps = MTKParameters(sys, [k => 2.0, h => ReplaceFoo(1.0)])
    for portion in (ModelingToolkitBase.NONNUMERIC_PORTION, SciMLStructures.Caches())
        buffer, repack, _ = canonicalize(portion, ps)
        @test typeof(SciMLStructures.replace(portion, ps, deepcopy(buffer))) == typeof(ps)
        @test typeof(repack(buffer)) == typeof(ps)
    end
end

@testset "Issue#4530: `replace` with a `DiffCache` buffer" begin
    @variables x(t) y(t)
    @parameters a = 1.0 b = 2.0
    @named sys = System([D(x) ~ -a * x + y, 0 ~ y^2 - b * x], t)
    sys = mtkcompile(sys)
    # `FullSpecialize` keeps the parameter object passed to `solve` as it is
    prob = ODEProblem{true, SciMLBase.FullSpecialize}(
        sys, [x => 1.0], (0.0, 1.0); guesses = [y => 1.0]
    )
    cache = ModelingToolkitBase.DiffCache(copy(prob.p.tunable))
    setter = setp(sys, a)
    function loss(vals)
        buffer = ModelingToolkitBase.get_tmp(cache, vals)
        copyto!(buffer, prob.p.tunable)
        ps = SciMLStructures.replace(Tunable(), prob.p, buffer)
        setter(ps, vals[1])
        sol = solve(
            remake(prob; p = ps), Rodas5P(); saveat = 0.1, abstol = 1.0e-10, reltol = 1.0e-10
        )
        return sum(abs2, sol[x])
    end

    dual_buffer = ModelingToolkitBase.get_tmp(cache, [ForwardDiff.Dual(1.5, 1.0)])
    @test dual_buffer isa Base.ReinterpretArray
    for portion in (Tunable(), SciMLStructures.Initials())
        len = length(canonicalize(portion, prob.p)[1])
        buffer = reinterpret(eltype(dual_buffer), ones(2len))
        @test buffer isa Base.ReinterpretArray
        ps = SciMLStructures.replace(portion, prob.p, buffer)
        newbuffer = canonicalize(portion, ps)[1]
        @test newbuffer isa Vector{eltype(dual_buffer)}
        @test newbuffer == buffer
    end

    grad = ForwardDiff.gradient(loss, [1.5])
    step = 1.0e-5
    @test grad[1] ≈ (loss([1.5 + step]) - loss([1.5 - step])) / 2step rtol = 1.0e-4
end

if @isdefined(ModelingToolkit)
    @testset "Issue#3925: Autodiff after `subset_tunables`" begin
        function circuit_model()
            @named resistor1 = Resistor(R = 5.0)
            @named resistor2 = Resistor(R = 2.0)
            @named capacitor1 = Capacitor(C = 2.4)
            @named capacitor2 = Capacitor(C = 60.0)
            @named source = Voltage()
            @named input_signal = Sine(frequency = 1.0)
            @named ground = Ground()
            @named ampermeter = CurrentSensor()

            eqs = [
                connect(input_signal.output, source.V)
                connect(source.p, capacitor1.n, capacitor2.n)
                connect(source.n, resistor1.p, resistor2.p, ground.g)
                connect(resistor1.n, capacitor1.p, ampermeter.n)
                connect(resistor2.n, capacitor2.p, ampermeter.p)
            ]

            @named circuit_model = System(
                eqs, t,
                systems = [
                    resistor1, resistor2, capacitor1, capacitor2,
                    source, input_signal, ground, ampermeter,
                ], guesses = [capacitor1.i => 1.0]
            )
        end

        model = circuit_model()
        sys = mtkcompile(model)

        tunable_parameters(sys)

        sub_sys = subset_tunables(sys, [sys.capacitor2.C])

        tunable_parameters(sub_sys)

        prob = ODEProblem(sub_sys, [sys.capacitor2.v => 0.0], (0, 3.0))

        setter = setsym_oop(prob, [sys.capacitor2.C])
        getter = getsym(prob, sys.capacitor2.v)

        function loss(x, ps)
            getter, setter, prob = ps
            u0, p = setter(prob, x)
            new_prob = remake(prob; u0, p)
            sol = solve(new_prob, Rodas5P(); saveat = 0.1, abstol = 1.0e-8, reltol = 1.0e-8)
            @test SciMLBase.successful_retcode(sol)
            sum(getter(sol))
        end

        grad = ForwardDiff.gradient(Base.Fix2(loss, (getter, setter, prob)), [3.0])
        @test grad ≈ [0.07646091541526605] atol = 1.0e-6
    end
end

@testset "MTKParameters can be made `isbits`" begin
    @variables x(t)
    @parameters p
    @named sys = System(D(x) ~ x * p, t)
    sys = complete(sys)
    prob = ODEProblem(sys, SA[x => 1.0, p => 1.0], (0.0, 1.0))
    @test isbits(prob.p)
    @test isbits(prob.f.initialization_data.initializeprob.p)
end

@testset "`anyeltypedual`" begin
    @variables x(t)
    @parameters p
    @named sys = System(D(x) ~ x * p, t)
    sys = complete(sys)
    ps = MTKParameters(sys, [p => 1.0])
    @test !(DiffEqBase.anyeltypedual(ps) <: ForwardDiff.Dual)
    @test !(DiffEqBase.anyeltypedual(typeof(ps)) <: ForwardDiff.Dual)
    buf, reset, alias = canonicalize(Tunable(), ps)
    fps = reset(ForwardDiff.Dual.(buf))
    @test DiffEqBase.anyeltypedual(fps) <: ForwardDiff.Dual
    @test DiffEqBase.anyeltypedual(typeof(fps)) <: ForwardDiff.Dual
end

# Partially specifying an array variable leaves `nothing` holes for the remaining
# elements in the operating point. Substituting these holes into expressions used
# to throw a `TypeError` from `promote_symtype` (or a `MethodError` when folding
# with constants).
@testset "Issue#4607: nothing-holes in partially-specified array values" begin
    @variables r(t)[1:2] z(t)
    @parameters p q
    @named sys = System(
        [D(r[1]) ~ -r[1] * p, D(r[2]) ~ -r[2] * q, z ~ r[1] + r[2]], t
    )
    sys = complete(sys)
    # A parameter value expression referencing the unspecified element `r[2]`
    # used to throw `TypeError` from `promote_symtype` during substitution.
    @test_throws ["Could not evaluate", "p"] MTKParameters(
        sys, Dict(r[1] => 1.0, q => 1.0, p => z * r[2])
    )
    # All-const variant of the same fold used to throw a `MethodError`.
    @test_throws ["Could not evaluate", "p"] MTKParameters(
        sys, Dict(r[1] => 1.0, q => 1.0, p => 2 * r[2])
    )
    # `Initial` values that cannot be evaluated are treated as unfixed.
    ps = MTKParameters(
        sys, Dict(r[1] => 1.0, p => 2.0, q => 1.0, Initial(z) => z * r[2])
    )
    @test ps isa MTKParameters
    # Values referencing only specified elements still evaluate.
    ps = MTKParameters(sys, Dict(r[1] => 1.0, q => 1.0, p => 2 * r[1]))
    @test ps isa MTKParameters
end

@testset "`remake_buffer` keeps untouched constants" begin
    @parameters A[1:2, 1:2]::Float64 [tunable = false] B[1:2, 1:2]::Float64 [tunable = false]
    @parameters s1::Float64 [tunable = false] s2::Float64 [tunable = false]
    @variables x(t)
    @named sys = System([D(x) ~ sum(A) * x + sum(B) + s1 + s2], t)
    sys = complete(sys)
    for val in (1 + eps(Float64), Float64(pi))
        ps = MTKParameters(
            sys, [A => fill(val, 2, 2), B => ones(2, 2), s1 => val, s2 => 1.0, x => 1.0]
        )

        newps = remake_buffer(sys, ps, [B], Any[fill(1.0f0, 2, 2)])
        @test getp(sys, A)(newps) isa Matrix{Float64}
        @test getp(sys, A)(newps) == fill(val, 2, 2)
        @test getp(sys, B)(newps) == fill(1.0f0, 2, 2)
        setp(sys, B)(newps, fill(2, 2, 2))
        @test getp(sys, B)(newps) == fill(2.0, 2, 2)

        newps = remake_buffer(sys, ps, [s2], Any[1.0f0])
        @test getp(sys, s1)(newps) isa Float64
        @test getp(sys, s1)(newps) == val
        @test getp(sys, s2)(newps) == 1.0f0
        setp(sys, s2)(newps, 2)
        @test getp(sys, s2)(newps) == 2.0
    end
    # integer replacements are not promoted into the float type of untouched constants
    ps = MTKParameters(sys, [A => ones(2, 2), B => ones(2, 2), s1 => 1.0, s2 => 1.0, x => 1.0])
    newps = remake_buffer(sys, ps, [s2], Any[2^53 + 1])
    @test getp(sys, s2)(newps) == 2^53 + 1
    # a replacement is not rounded to the active BigFloat precision
    @parameters b1::BigFloat [tunable = false] b2::BigFloat [tunable = false]
    @named bsys = System([D(x) ~ b1 + b2], t)
    bsys = complete(bsys)
    b1_value = 1 + eps(BigFloat)
    ps = MTKParameters(bsys, [b1 => b1_value, b2 => big(3.0), x => 1.0])
    newps = remake_buffer(bsys, ps, [b2], Any[1.0f0])
    @test getp(bsys, b1)(newps) == b1_value
    @test getp(bsys, b2)(newps) == 1.0f0

    replacement = 1 + eps(Float64)
    newps = setprecision(BigFloat, 8) do
        remake_buffer(bsys, ps, [b2], Any[replacement])
    end
    @test getp(bsys, b1)(newps) == b1_value
    @test getp(bsys, b2)(newps) == 1 + eps(Float64)

    newps = setprecision(BigFloat, 8) do
        remake_buffer(bsys, ps, (parameter_index(bsys, b2),), (replacement,))
    end
    @test getp(bsys, b1)(newps) == b1_value
    @test getp(bsys, b2)(newps) == replacement

    old = BigFloat("1.234567890123456789")
    ps = MTKParameters(bsys, [b1 => old, b2 => big(3.0), x => 1.0])
    for new in (2, 9007199254740993, typemin(Int), big(2)^300 + 1, true),
            idx in ([b2], (parameter_index(bsys, b2),))

        newps = setprecision(() -> remake_buffer(bsys, ps, idx, (new,)), BigFloat, 24)
        @test getp(bsys, b1)(newps) == old
        @test getp(bsys, b2)(newps) == new
    end

    @parameters M1[1:2, 1:2]::BigFloat [tunable = false] M2[1:2, 1:2]::BigFloat [tunable = false]
    @named msys = System([D(x) ~ sum(M1) + sum(M2)], t)
    msys = complete(msys)
    old = BigFloat("1.234567890123456789") .* [1 2; 3 4]
    ps = MTKParameters(msys, [M1 => old, M2 => ones(BigFloat, 2, 2), x => 1.0])
    for new in (Float32[1.1 1.2; 1.3 1.4], [1.1 1.2; 1.3 1.4], 2^53 .+ [1 3; 5 7]),
            idx in ([M2], (parameter_index(msys, M2),))

        newps = setprecision(() -> remake_buffer(msys, ps, idx, (new,)), BigFloat, 24)
        @test getp(msys, M1)(newps) isa Matrix{BigFloat}
        @test getp(msys, M1)(newps) == old
        @test getp(msys, M2)(newps) == new
    end
    # different array wrappers are not promoted (that would give an abstract buffer type)
    # Base copies the untouched matrix into the `Diagonal{Float32}` buffer, which needs
    # `convert(Diagonal{Float32}, ::Matrix{Float64})`; Julia 1.10 does not define it.
    diag_convertible = try
        convert(Diagonal{Float32, Vector{Float32}}, Matrix(1.0I, 2, 2))
        true
    catch
        false
    end
    if diag_convertible
        @parameters D1[1:2, 1:2]::Float64 [tunable = false] D2[1:2, 1:2]::Float64 [tunable = false]
        @named dsys = System([D(x) ~ sum(D1) + sum(D2)], t)
        dsys = complete(dsys)
        ps = MTKParameters(dsys, [D1 => Matrix(1.0I, 2, 2), D2 => Matrix(1.0I, 2, 2), x => 1.0])
        newps = remake_buffer(dsys, ps, [D2], Any[Diagonal(ones(Float32, 2))])
        @test all(isconcretetype ∘ eltype, newps.constant)
        @test getp(dsys, D1)(newps) == Matrix(1.0I, 2, 2)
    end
end

@testset "`remake_buffer` keeps dyadic rationals exact next to `BigFloat` constants" begin
    @parameters a::BigFloat [tunable = false] b::BigFloat [tunable = false] c::BigFloat [tunable = false]
    @variables x(t)
    @named sys = System([D(x) ~ a + b + c], t)
    sys = complete(sys)
    old = BigFloat("1.234567890123456789")
    ps = MTKParameters(sys, [a => old, b => big(2.0), c => big(3.0), x => 1.0])
    # each needs more significand bits than the 24-bit working precision below
    for r in (16777217 // 16777216, -(2^40 + 1) // 2^40, (big(2)^300 + 1) // big(2)^300),
            vals in ((r, 1.5), Any[r, 1.5])

        newps = setprecision(() -> remake_buffer(sys, ps, [b, c], vals), BigFloat, 24)
        @test getp(sys, a)(newps) == old
        # comparing a `BigFloat` to a rational rounds at the working precision
        @test setprecision(() -> getp(sys, b)(newps) == r, BigFloat, 400)
        @test getp(sys, c)(newps) == 1.5
    end

    r = 16777217 // 16777216
    for idxs in ([b], (parameter_index(sys, b),))
        newps = setprecision(() -> remake_buffer(sys, ps, idxs, (r,)), BigFloat, 24)
        @test getp(sys, a)(newps) == old
        @test getp(sys, b)(newps) == r
        @test getp(sys, c)(newps) == 3
    end

    # a non-dyadic rational is rounded to the working precision
    for (idxs, vals) in (([b], (1 // 3,)), ([b, c], (1 // 3, 1.5)))
        newps = remake_buffer(sys, ps, idxs, vals)
        @test getp(sys, a)(newps) == old
        @test getp(sys, b)(newps) == BigFloat(1 // 3)
    end
    # an irrational replacement does not widen the buffer to `BigFloat`
    newps = setprecision(() -> remake_buffer(sys, ps, [b, c], (pi, 1.5)), BigFloat, 24)
    @test getp(sys, b)(newps) === Float64(pi)

    @parameters M1[1:2, 1:2]::BigFloat [tunable = false] M2[1:2, 1:2]::BigFloat [tunable = false]
    @parameters M3[1:2, 1:2]::BigFloat [tunable = false]
    @named msys = System([D(x) ~ sum(M1) + sum(M2) + sum(M3)], t)
    msys = complete(msys)
    old = BigFloat("1.234567890123456789") .* [1 2; 3 4]
    ps = MTKParameters(msys, [M1 => old, M2 => ones(BigFloat, 2, 2), M3 => ones(BigFloat, 2, 2), x => 1.0])
    R = fill((2^40 + 1) // 2^40, 2, 2)
    F = [1.1 1.2; 1.3 1.4]
    newps = setprecision(() -> remake_buffer(msys, ps, [M2, M3], (R, F)), BigFloat, 24)
    @test getp(msys, M1)(newps) == old
    @test getp(msys, M2)(newps) == R
    @test getp(msys, M3)(newps) == F
    for idxs in ([M2], (parameter_index(msys, M2),))
        newps = setprecision(() -> remake_buffer(msys, ps, idxs, (R,)), BigFloat, 24)
        @test getp(msys, M1)(newps) == old
        @test getp(msys, M2)(newps) == R
    end
end
