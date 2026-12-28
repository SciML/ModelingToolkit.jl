using ModelingToolkitBase
using ModelingToolkitBase: t_nounits as t, D_nounits as D, MTKParameters
using SymbolicIndexingInterface, StaticArrays
using LinearAlgebra: Diagonal, I
using SciMLStructures: SciMLStructures, canonicalize, Tunable, Discrete, Constants
using ModelingToolkitStandardLibrary.Electrical, ModelingToolkitStandardLibrary.Blocks
using BlockArrays: BlockedArray, BlockedVector, Block
using OrdinaryDiffEq
using DiffEqBase
import OrdinaryDiffEqCore
using SciMLBase
using ForwardDiff
using OffsetArrays: OffsetArray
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

@testset "Out-of-place scalar Real updates reject lossy BigFloat conversion" begin
    mutable struct SampledBigFloatVector <: AbstractVector{BigFloat}
        reads::Int
        replacement::BigFloat
    end
    Base.size(::SampledBigFloatVector) = (1,)
    function Base.getindex(v::SampledBigFloatVector, i::Int)
        @boundscheck checkbounds(v, i)
        v.reads += 1
        return v.reads == 1 ? big"0.5" : v.replacement
    end

    @parameters r::Real [tunable = false] s::Real [tunable = false]
    @parameters wide::BigFloat [tunable = false] typed::Float64 [tunable = false]
    @discretes q(t)::Real
    @variables x(t)
    event = ModelingToolkitBase.SymbolicContinuousCallback(
        [x ~ 0] => [q ~ 0]; discrete_parameters = [q]
    )
    @named sys = System(
        [D(x) ~ r + s + wide + typed + q], t, [x], [r, s, wide, typed, q];
        continuous_events = [event]
    )
    sys = complete(sys)
    ps = MTKParameters(
        sys, Dict{Any, Any}(r => 1.0, s => 0.5, wide => big"2.25", typed => 1.0, q => 1.0);
        floatT = Float64
    )
    replacement = big"1.00000000000000000001"
    for sym in (r, q)
        setter = setp_oop(sys, sym)
        getter = getp(sys, sym)
        @test_throws InexactError setter(ps, replacement)
        @test getter(setter(ps, big"0.5")) === 0.5
        @test getter(setter(ps, BigInt(2))) === 2.0
        @test getter(ps) === 1.0
    end
    batch = setp_oop(sys, (r, r))
    @test_throws InexactError batch(ps, (4.0, replacement))
    @test getp(sys, (r, s))(batch(ps, (replacement, 4.0))) === (4.0, 0.5)
    tuple_setter = setp_oop(sys, (r,))
    @test getp(sys, r)(tuple_setter(ps, OffsetArray([replacement, big"0.5"], 0:1))) === 0.5
    @test_throws InexactError tuple_setter(ps, OffsetArray([big"0.5", replacement], 0:1))
    vector_setter = setp_oop(sys, [r])
    @test getp(sys, r)(vector_setter(ps, OffsetArray([big"0.5", replacement], 0:1))) === 0.5
    @test_throws InexactError vector_setter(ps, OffsetArray([replacement, big"0.5"], 0:1))
    for indices in ((r,), [r])
        values = SampledBigFloatVector(0, replacement)
        @test getp(sys, r)(setp_oop(sys, indices)(ps, values)) === 0.5
        @test values.reads == 1
    end
    @test getp(sys, typed)(setp_oop(sys, typed)(ps, replacement)) === 1.0
    @test getp(sys, r)(remake_buffer(nothing, ps, (parameter_index(sys, r),), (replacement,))) === 1.0

    @testset "Index provider without a cache" begin
        struct CacheFreeParameterProvider{S} <: ModelingToolkitBase.AbstractSystem
            system::S
            name::Symbol
            systems::Vector{ModelingToolkitBase.AbstractSystem}
        end
        function SymbolicIndexingInterface.parameter_index(provider::CacheFreeParameterProvider, sym)
            return parameter_index(getfield(provider, :system), sym)
        end

        provider = CacheFreeParameterProvider(sys, :cache_free, ModelingToolkitBase.AbstractSystem[])
        idx = parameter_index(sys, typed)
        @test !ModelingToolkitBase.has_index_cache(provider)
        @test getp(sys, typed)(setp_oop(provider, typed)(ps, big"0.1")) === 0.1
        @test getp(sys, typed)(setp_oop(provider, idx)(ps, big"0.1")) === 0.1
        @test getp(sys, typed)(remake_buffer(provider, ps, (idx,), (big"0.1",))) === 0.1
        @test getp(sys, typed)(ps) === 1.0
    end

    @testset "Validation visits accepted batches a linear number of times" begin
        n = 24
        typed_params = [only(@parameters $(Symbol(:typed, i))::Float64 [tunable = false]) for i in 1:n]
        real_params = [only(@parameters $(Symbol(:real, i))::Real [tunable = false]) for i in 1:n]
        batch_sys = complete(System(Equation[], t, [], vcat(typed_params, real_params); name = :batch))
        batch_ps = MTKParameters(batch_sys, Dict(p => 1.0 for p in vcat(typed_params, real_params)))
        for (params, values, expected) in (
                (typed_params, fill(big"0.1", n), 0.1),
                (vcat(real_params, real_params), vcat(fill(big"0.1", n), fill(big"0.5", n)), 0.5),
            )
            visits = Ref(0)
            indices = parameter_index.((batch_sys,), params)
            updates = Iterators.map(zip(indices, values)) do pair
                visits[] += 1
                return pair
            end
            ModelingToolkitBase.check_scalar_bigfloat_updates(batch_sys, batch_ps, updates)
            @test 0 < visits[] <= 2 * length(values)
            @test all(v -> v === expected, getp(batch_sys, params)(setp_oop(batch_sys, params)(batch_ps, values)))
            @test all(v -> v === 1.0, getp(batch_sys, params)(batch_ps))
        end

        setter = setp_oop(sys, (r, s, r))
        @test_throws InexactError(:setp_oop, Float64, big"0.2") setter(ps, (big"0.1", big"0.2", big"0.3"))
    end

    @testset "BigFloat views of tunable updates" begin
        tunables = [only(@parameters $(Symbol(:tunable, i))) for i in 1:256]
        @parameters fixed::Real [tunable = false]
        tunable_sys = complete(System(Equation[], t, [], vcat(tunables, fixed); name = :view_updates))
        defaults = Dict{Any, Any}(param => big"1.0" for param in tunables)
        defaults[fixed] = 1.0
        tunable_ps = MTKParameters(tunable_sys, defaults; floatT = Float64)
        values = fill(big"0.5", length(tunables))
        view_values = view(values, :)
        set = setp_oop(tunable_sys, tunables)
        get = getp(tunable_sys, tunables)
        @test get(set(tunable_ps, values)) == get(set(tunable_ps, view_values)) == values
        @test all(isone, get(tunable_ps))

        allocated(setter, buffer, input) = @allocated setter(buffer, input)
        vector_bytes = allocated(set, tunable_ps, values)
        view_bytes = allocated(set, tunable_ps, view_values)
        @test view_bytes <= vector_bytes + 1024

        indices = ModelingToolkitBase.ParameterIndex[
            parameter_index(tunable_sys, first(tunables)), parameter_index(tunable_sys, fixed),
        ]
        mixed_values = view(BigFloat[big"0.5", big"0.1"], :)
        @test_throws InexactError remake_buffer(tunable_sys, tunable_ps, indices, mixed_values)
        @test getp(tunable_sys, fixed)(tunable_ps) === 1.0
    end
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
        # `A` may be shared with `ps`; a copy owns its storage
        copied = copy(newps)
        getp(sys, A)(copied)[1] = 42.0
        @test getp(sys, A)(newps) == fill(val, 2, 2)
        @test getp(sys, A)(ps) == fill(val, 2, 2)

        newps = remake_buffer(sys, ps, [s2], Any[1.0f0])
        @test getp(sys, s1)(newps) isa Float64
        @test getp(sys, s1)(newps) == val
        @test getp(sys, s2)(newps) == 1.0f0
        setp(sys, s2)(newps, 2)
        @test getp(sys, s2)(newps) == 2.0
    end
    # an inexact entry far from the start of a large array
    @parameters L[1:40, 1:40]::Float64 [tunable = false]
    @named lsys = System([D(x) ~ sum(L) + sum(B)], t)
    lsys = complete(lsys)
    table = ones(40, 40)
    table[end] = 1 + eps(Float64)
    ps = MTKParameters(lsys, [L => table, B => ones(2, 2), x => 1.0])
    newps = remake_buffer(lsys, ps, [B], Any[fill(2.0f0, 2, 2)])
    @test getp(lsys, L)(newps) isa Matrix{Float64}
    @test getp(lsys, L)(newps) == table
    # integer replacements are not promoted into the float type of untouched constants
    ps = MTKParameters(sys, [A => ones(2, 2), B => ones(2, 2), s1 => 1.0, s2 => 1.0, x => 1.0])
    newps = remake_buffer(sys, ps, [s2], Any[2^53 + 1])
    @test getp(sys, s2)(newps) == 2^53 + 1
    # a replacement is not rounded to the active BigFloat precision
    @parameters b1::BigFloat [tunable = false] b2::BigFloat [tunable = false]
    @named bsys = System([D(x) ~ b1 + b2], t)
    bsys = complete(bsys)
    ps = MTKParameters(bsys, [b1 => big(2.0), b2 => big(3.0), x => 1.0])
    newps = setprecision(BigFloat, 8) do
        remake_buffer(bsys, ps, [b2], Any[1 + eps(Float64)])
    end
    @test getp(bsys, b2)(newps) == 1 + eps(Float64)
    # different array wrappers are not promoted (that would give an abstract buffer type)
    @parameters D1[1:2, 1:2]::Float64 [tunable = false] D2[1:2, 1:2]::Float64 [tunable = false]
    @named dsys = System([D(x) ~ sum(D1) + sum(D2)], t)
    dsys = complete(dsys)
    ps = MTKParameters(dsys, [D1 => ones(2, 2), D2 => ones(2, 2), x => 1.0])
    ps = remake_buffer(
        dsys, ps, [D1, D2], Any[Diagonal([1.0, 2.0]), Diagonal([3.0, 4.0])]
    )
    @test getp(dsys, D1)(ps) isa Diagonal{Float64}
    newps = remake_buffer(dsys, ps, [D2], Any[Float32[5 6; 7 8]])
    @test all(isconcretetype ∘ eltype, newps.constant)
    @test getp(dsys, D1)(newps) == [1 0; 0 2]
    @test getp(dsys, D2)(newps) isa Matrix{Float32}
    @test getp(dsys, D2)(newps) == Float32[5 6; 7 8]
    # not even when the two wrappers would promote to a concrete type
    inexact = SMatrix{2, 2}(1 + eps(Float64), 0.0, 0.0, 1.0)
    ps = remake_buffer(dsys, ps, [D1, D2], Any[inexact, SMatrix{2, 2}(ones(2, 2))])
    replacement = SMatrix{2, 2, Float32}(5, 6, 7, 8)
    newps = remake_buffer(dsys, ps, [D2], Any[replacement])
    @test getp(dsys, D2)(newps) === replacement
    @test getp(dsys, D1)(newps) === SMatrix{2, 2, Float32}(inexact)
end

@testset "`remake_buffer` with replacements of different ranks and `Union` eltypes" begin
    @parameters a[1:2]::Float64 [tunable = false] b[1:2]::Float64 [tunable = false]
    @parameters c[1:2]::Float64 [tunable = false]
    @variables x(t)
    @named sys = System([D(x) ~ sum(a) + sum(b) + sum(c)], t)
    sys = complete(sys)
    ps = MTKParameters(sys, [a => ones(2), b => ones(2), c => [0.5, 2.0], x => 1.0])
    idxs = [parameter_index(sys, a), parameter_index(sys, b)]
    # `ParameterIndex` writes do not check the rank, so these promote to `Array{Float32}`
    newps = remake_buffer(sys, ps, idxs, Any[ones(Float32, 2), ones(Float32, 2, 1)])
    @test getp(sys, b)(newps) isa Matrix{Float32}
    @test getp(sys, c)(newps) == [0.5, 2.0]
    # untouched `Union` element types are converted as before, without checking each entry
    U = Union{Float32, Float64}
    ps = remake_buffer(
        sys, ps, [idxs; parameter_index(sys, c)],
        Any[U[1 + eps(), 1.0], U[2.0, 2.0], U[3.0, 3.0]]
    )
    newps = remake_buffer(
        sys, ps, [idxs[2], parameter_index(sys, c)], Any[Float32[3, 3], [4, 4]]
    )
    @test getp(sys, a)(newps) == [1, 1]
    @test getp(sys, b)(newps) == [3, 3]
    @test getp(sys, c)(newps) == [4, 4]
end

@testset "`remake_buffer` keeps the replacement width when untouched constants fit" begin
    @parameters A[1:2]::Float64 [tunable = false] B[1:2]::Float64 [tunable = false]
    @parameters M[1:2, 1:2]::Float64 [tunable = false] N[1:2, 1:2]::Float64 [tunable = false]
    @parameters s1::Float64 [tunable = false] s2::Float64 [tunable = false]
    @variables x(t)
    @mtkcompile sys = System([D(x) ~ sum(B) - first(B) + sum(A)], t)
    prob = ODEProblem(sys, [x => 0.0, A => zeros(2), B => ones(2)], (0.0, 1.0))
    newps = remake_buffer(sys, parameter_values(prob), [B], Any[Float32[2^24, 1]])
    @test getp(sys, B)(newps) isa Vector{Float32}
    @test getp(sys, A)(newps) == zeros(2)
    du = [NaN]
    prob.f(du, [0.0], newps, 0.0)
    @test du[1] == 0.0 # computed in Float32, as when only `B` is stored

    @named msys = System([D(x) ~ sum(M) + sum(N) + s1 + s2], t)
    msys = complete(msys)
    ps = MTKParameters(msys, [M => ones(2, 2), N => ones(2, 2), s1 => 1.0, s2 => 1.0, x => 1.0])
    newps = remake_buffer(msys, ps, [N], Any[fill(2.0f0, 2, 2)])
    @test getp(msys, N)(newps) isa Matrix{Float32}
    @test getp(msys, M)(newps) == ones(2, 2)
    newps = remake_buffer(msys, ps, [s2], Any[2.0f0])
    @test getp(msys, s2)(newps) isa Float32
    @test getp(msys, s1)(newps) == 1.0
end

@testset "Mixed indices with whole-array replacements" begin
    @parameters a c[1:3] [tunable = false]
    @variables x(t)
    @named sys = System([D(x) ~ a * sum(c)], t, [x], [a, c])
    sys = complete(sys)
    source = MTKParameters(sys, Dict(a => 1.0, c => [1.0, 2.0, 3.0]))
    read_a, read_c = getp(sys, a), getp(sys, c)
    aidx, cidx, element_idx = map(p -> parameter_index(sys, p), (a, c, c[1]))
    whole = ModelingToolkitBase.ParameterIndex[cidx, aidx]
    mixed = ModelingToolkitBase.ParameterIndex[cidx, aidx, element_idx]
    replacement = [4.0, 5.0, 6.0]

    whole_values = (replacement, 7.0)
    mixed_values = (replacement, 7.0, 8.0)
    result = remake_buffer(sys, source, whole, whole_values)
    @test read_c(result) == replacement
    @test read_a(result) == 7.0
    @test read_c(source) == [1.0, 2.0, 3.0]
    @test read_a(source) == 1.0

    result = remake_buffer(sys, source, mixed, mixed_values)
    @test read_c(result) == [8.0, 5.0, 6.0]
    @test read_a(result) == 7.0
    @test replacement == [4.0, 5.0, 6.0]
    @test read_c(source) == [1.0, 2.0, 3.0]

    push!(whole, cidx)
    resize!(whole, 4)
    result = remake_buffer(sys, source, whole, whole_values)
    @test read_c(result) == [4.0, 5.0, 6.0]
    @test read_a(result) == 7.0

    result = remake_buffer(sys, source, whole, ())
    @test read_c(result) == [1.0, 2.0, 3.0]
    @test read_a(result) == 1.0
end

@testset "Out-of-place writes isolate viewed array parameters" begin
    @parameters c[1:3] [tunable = false] q[1:3] [tunable = false]
    @variables x(t)
    @named sys = System([D(x) ~ sum(c) + sum(q)], t, [x], [c, q])
    sys = mtkcompile(sys)
    read_c, read_q = getp(sys, c), getp(sys, q)

    function view_entries(buf)
        eltype(buf) <: AbstractArray || return buf
        return [view(vcat(entry, 4.0), 1:3) for entry in buf]
    end

    function buffers()
        return MTKParameters(
            sys, Dict(c => [1.0, 2.0, 3.0], q => [7.0, 8.0, 9.0]);
            p_constructor = view_entries
        )
    end

    source = buffers()
    output = @inferred setp_oop(sys, c[1])(source, 9.0)
    @test read_c(source) == [1.0, 2.0, 3.0]
    @test read_c(output) == [9.0, 2.0, 3.0]
    @test typeof(output) === typeof(source)
    @test parent(read_c(output)) !== parent(read_c(source))
    @test read_q(output) === read_q(source)

    source = buffers()
    replacement = view(parent(read_q(source)), 2:4)
    output = setp_oop(sys, (c, c[1]))(source, (replacement, 9.0))
    @test read_c(source) == [1.0, 2.0, 3.0]
    @test read_q(source) == [7.0, 8.0, 9.0]
    @test replacement == [8.0, 9.0, 4.0]
    @test read_c(output) == [9.0, 9.0, 4.0]
    @test read_q(output) === read_q(source)

    for (container, location) in (
            (collect, collect),
            (collect, Iterators.Stateful),
            (identity, idx -> Iterators.filter(Returns(true), idx)),
            (identity, Iterators.Stateful),
            (identity, idx -> length(idx) == 2 ? (idx[1], CartesianIndex(idx[2])) : idx),
        )
        source = buffers()
        indexes = map((c, c[1])) do sym
            index = parameter_index(sys, sym)
            ModelingToolkitBase.ParameterIndex(
                index.portion, location(index.idx), index.validate_size
            )
        end
        output = remake_buffer(sys, source, container(indexes), (read_q(source), 9.0))
        @test read_c(output) == [9.0, 8.0, 9.0]
        @test read_q(source) == [7.0, 8.0, 9.0]
    end

    source = buffers()
    @test_throws MethodError setp_oop(sys, (c[1], c[2]))(source, (8.0, :invalid))
    @test read_c(source) == [1.0, 2.0, 3.0]
end

@testset "BigFloat validation with an array replacement and element write" begin
    @parameters r::Real [tunable = false] c[1:3] [tunable = false]
    @named sys = System(Equation[], t, [], [r, c])
    sys = complete(sys)
    source = MTKParameters(sys, Dict(r => 1.0, c => [1.0, 2.0, 3.0]))
    read_r, read_c = getp(sys, r), getp(sys, c)
    indices = view(
        ModelingToolkitBase.ParameterIndex[
            parameter_index(sys, c), parameter_index(sys, c[1]), parameter_index(sys, r),
        ], :
    )
    replacement = [4.0, 5.0, 6.0]

    @test_throws InexactError remake_buffer(sys, source, indices, (replacement, 8.0, big"0.1"))
    result = remake_buffer(sys, source, indices, (replacement, 8.0, big"0.5"))
    @test read_r(result) === 0.5
    @test read_c(result) == [8.0, 5.0, 6.0]
    @test read_c(source) == [1.0, 2.0, 3.0]
    @test replacement == [4.0, 5.0, 6.0]
end

@testset "Out-of-place writes isolate packed Boolean views" begin
    @parameters b[1:2]::Bool [tunable = false]
    @variables x(t)
    @named sys = System([D(x) ~ 1], t, [x], [b])
    sys = complete(sys)
    view_entries(buf) = eltype(buf) <: AbstractArray ?
        [view(BitVector(entry), :) for entry in buf] : buf
    source = MTKParameters(sys, Dict(b => [false, true]); p_constructor = view_entries)
    output = @inferred setp_oop(sys, b[1])(source, true)
    @test getp(sys, b)(source) == [false, true]
    @test getp(sys, b)(output) == [true, true]
    @test typeof(output) === typeof(source)
end

@testset "Out-of-place copies of constant and discrete views" begin
    @parameters c[1:2] [tunable = false]
    @discretes d(t)[1:2]
    @variables x(t)
    callback = ModelingToolkitBase.SymbolicDiscreteCallback(
        1.0 => [d ~ [1.0, 2.0]]; discrete_parameters = d
    )
    @named sys = System([D(x) ~ sum(c) + sum(d)], t, [x], [c, d]; discrete_events = [callback])
    sys = complete(sys)
    viewify(buf) = eltype(buf) <: AbstractArray ? [view(a, :) for a in buf] : buf
    source = MTKParameters(sys, Dict(c => [1.0, 2.0], d => [3.0, 4.0]); p_constructor = viewify)
    read_c, read_d = getp(sys, c), getp(sys, d)
    from_c, from_d = read_c(source), read_d(source)
    cidx, didx = parameter_index(sys, c), parameter_index(sys, d)
    @test nameof(typeof(cidx.portion)) == :Constants
    @test nameof(typeof(didx.portion)) == :Discrete
    @test cidx.idx == didx.idx
    result = setp_oop(sys, (c, d, c[1], d[2], c[2]))(source, (from_d, from_c, 8.0, 9.0, 7.0))
    @test read_c(source) == [1.0, 2.0]
    @test read_d(source) == [3.0, 4.0]
    @test read_c(result) == [8.0, 7.0]
    @test read_d(result) == [1.0, 9.0]
end

@testset "Out-of-place writes preserve repeated view indices" begin
    @parameters a[1:3] [tunable = false]
    @variables x(t)
    @named sys = System([D(x) ~ sum(a)], t, [x], [a])
    sys = complete(sys)
    view_entries(buf) = eltype(buf) <: AbstractArray ?
        Any[view(entry, [1, 2, 1]) for entry in buf] : buf
    source = MTKParameters(sys, Dict(a => [1.0, 2.0, 3.0]); p_constructor = view_entries)
    read_a = getp(sys, a)
    output = setp_oop(sys, a[1])(source, 9.0)
    @test read_a(source) == [1.0, 2.0, 1.0]
    @test read_a(output) == [9.0, 2.0, 9.0]
    @test typeof(read_a(output)) === typeof(read_a(source))
end

@testset "Discrete parameter timeseries are inferred" begin
    @variables x(t)
    @discretes c(t) d(t)::Bool v(t)[1:2]
    @parameters k[1:2] [tunable = false] n::String
    events = [
        ModelingToolkitBase.SymbolicDiscreteCallback(
            0.25 => [c ~ Pre(c) + 1]; discrete_parameters = [c], iv = t
        ),
        ModelingToolkitBase.SymbolicDiscreteCallback(
            0.5 => [d ~ !Pre(d), v ~ -Pre(v)]; discrete_parameters = [d, v], iv = t
        ),
    ]
    @named sys = System([D(x) ~ c + sum(k) + sum(v)], t, [x], [c, d, v, k, n]; discrete_events = events)
    sys = complete(sys)
    vals = Dict(x => 0.0, c => 1.0, d => false, v => [1.0, 2.0], k => [3.0, 4.0], n => "n")
    ps = MTKParameters(sys, vals)

    ps_copy = @inferred copy(ps)
    @test typeof(ps_copy) === typeof(ps)
    @test all(f -> getfield(ps_copy, f) == getfield(ps, f), fieldnames(typeof(ps)))
    setp(sys, v[1])(ps_copy, 5.0)
    setp(sys, k[1])(ps_copy, 5.0)
    @test getp(sys, v)(ps) == [1.0, 2.0]
    @test getp(sys, k)(ps) == [3.0, 4.0]

    collection = @inferred SciMLBase.create_parameter_timeseries_collection(sys, ps, (0.0, 1.0))
    @test length(collection) == 2
    @test all(partition -> isempty(partition.t) && isempty(partition.u), collection)
    @test allunique(map(partition -> objectid(partition.t), parent(collection)))
    @test parameter_values(collection) !== ps

    prob = ODEProblem(sys, vals, (0.0, 1.0))
    integ = init(prob, Tsit5())
    solve!(integ)
    storage = typeof(integ.sol.discretes)
    @test isconcretetype(storage)
    @test integ.sol[c] == [1.0, 2.0, 3.0, 4.0]
    for (p, val) in (c => 1.0, d => false, v => [1.0, 2.0])
        integ.ps[p] = val
    end
    reinit!(integ; tf = 0.6)
    solve!(integ)
    @test typeof(integ.sol.discretes) === storage
    # Older versions keep the values of the earlier run in the storage.
    if pkgversion(OrdinaryDiffEqCore) >= v"4.22"
        fresh = solve(remake(prob; tspan = (0.0, 0.6)), Tsit5())
        @test map(partition -> partition.t, collect(integ.sol.discretes)) ==
            map(partition -> partition.t, collect(fresh.discretes))
        for p in (c, d, v)
            @test integ.sol[p] == fresh[p]
        end
    end
end
