using ModelingToolkitBase, Test, SparseArrays, DataInterpolations, ComponentArrays
using OffsetArrays: OffsetArray
using ModelingToolkitBase: t_nounits as t, D_nounits as D
import ModelingToolkitBase as MTKB

# A ring of coupled equations: neighbouring outputs share a little work, distant ones none.
function ring_system(n; name = :ring)
    @variables x(t)[1:n]
    @parameters k
    eqs = [
        D(x[i]) ~ k * (x[mod1(i + 1, n)] - 2x[i] + x[mod1(i - 1, n)])^2 / (1 + x[i]^2)
            for i in 1:n
    ]
    return mtkcompile(System(eqs, t; name))
end

function build_rhs(sys, rhss; kwargs...)
    p = MTKB.reorder_parameters(sys)
    args = collect(Any, (MTKB.flat_unknowns(sys), p..., t))
    opts = MTKB.BuildFunctionWrapperOptions(;
        p_start = 2, u_arg = 1, n_param_buffers = length(p), kwargs...
    )
    return MTKB.build_function_wrapper(sys, rhss, args, opts)
end

run_expr(ex, args...) = Base.invokelatest(eval(ex), args...)

expr_isequal(a, b) = a isa Expr ?
    (
        b isa Expr && a.head === b.head && length(a.args) == length(b.args) &&
        all(expr_isequal(x, y) for (x, y) in zip(a.args, b.args))
    ) : isequal(a, b)

# The helper calls of a combined function: the statements of an in-place one, the arguments of
# the `vcat` of an out-of-place one.
is_helper_call(a) = Meta.isexpr(a, :call) && Meta.isexpr(a.args[1], :function)
function count_helpers(ex)
    calls = filter(a -> a isa Expr, ex.args[2].args)
    vcats = filter(a -> Meta.isexpr(a, :call) && a.args[1] === :vcat, calls)
    return count(is_helper_call, calls) + sum(c -> count(is_helper_call, c.args), vcats; init = 0)
end
expect_chunked(ex) = count_helpers(ex) > 1

n = 200
sys = ring_system(n)
rhss = [eq.rhs for eq in equations(sys)]
p = MTKB.MTKParameters(sys, [only(parameters(sys)) => 0.7])
u = rand(n)
reference = zeros(n)
run_expr(build_rhs(sys, rhss; chunk_size = 0)[2], reference, u, p, 0.0)

@testset "explicit chunk_size splits the in-place function and matches" begin
    oop, iip = build_rhs(sys, rhss; chunk_size = 300)
    @test expect_chunked(iip)
    @test count_helpers(oop) == 0
    du = zeros(n)
    run_expr(iip, du, u, p, 0.0)
    @test du == reference
    @test run_expr(oop, u, p, 0.0) == reference
end

@testset "automatic mode leaves small functions alone" begin
    oop, iip = build_rhs(sys, rhss; chunk_size = -1)
    @test count_helpers(iip) == 0
    @test oop == build_rhs(sys, rhss; chunk_size = 0)[1]
    @test count_helpers(oop) == 0
end

@testset "chunking is off by default and with chunk_size = 0" begin
    @test MTKB.BuildFunctionWrapperOptions().chunk_size == 0
    @test count_helpers(build_rhs(sys, rhss)[2]) == 0
    @test count_helpers(build_rhs(sys, rhss; chunk_size = 0)[2]) == 0
    @test count_helpers(build_rhs(sys, rhss; chunk_size = 1)[2]) > 0
end

@testset "functions that cannot be split independently are left whole" begin
    @test count_helpers(build_rhs(sys, rhss; chunk_size = 300, create_bindings = true)[2]) == 0
    @test count_helpers(build_rhs(sys, rhss; chunk_size = 300, extra_assignments = [MTKB.Assignment(:unused, 1)])[2]) == 0
    @test count_helpers(build_rhs(sys, rhss; chunk_size = 300, output_type = Tuple)[2]) == 0
    # scalar (non-vector) results
    @test count_helpers(build_rhs(sys, first(rhss); chunk_size = 1)[2]) == 0
end

@testset "automatic mode declines when helpers would recompute shared work" begin
    # every output reads the same large subexpression, so the helpers would each redo it
    @variables y(t)[1:20]
    @parameters kk
    shared = sum(y[i]^2 * sin(y[i] + kk) for i in 1:20)
    eqs = [D(y[i]) ~ shared * y[i] for i in 1:20]
    sys2 = mtkcompile(System(eqs, t; name = :shared))
    rhss2 = [eq.rhs for eq in equations(sys2)]
    @test expect_chunked(build_rhs(sys2, rhss2; chunk_size = 20)[2])
    ir = MTKB.SU.subset_ir(MTKB.get_irstructure(sys2), rhss2)
    @test MTKB._chunk_ranges(ir, rhss2, -1) === nothing
end

@testset "automatic mode splits a large ODE right-hand side" begin
    nbig = 3000
    bigsys = ring_system(nbig; name = :bigring)
    ubig = rand(nbig)
    pbig = MTKB.MTKParameters(bigsys, [only(parameters(bigsys)) => 0.7])
    ir = MTKB.SU.subset_ir(MTKB.get_irstructure(bigsys), [eq.rhs for eq in equations(bigsys)])
    @test length(ir) > MTKB.DEFAULT_CHUNK_THRESHOLD
    big_rhss = [eq.rhs for eq in equations(bigsys)]
    # generic build_function_wrapper callers are not chunked by default
    @test count_helpers(build_rhs(bigsys, big_rhss)[2]) == 0
    expr_oop, expr_iip = MTKB.generate_rhs(bigsys; expression = Val{true})
    @test count_helpers(expr_iip) > 1
    @test !occursin("_chunk_output_target", string(expr_iip))
    expected = zeros(nbig)
    run_expr(build_rhs(bigsys, big_rhss)[2], expected, ubig, pbig, 0.0)
    du = zeros(nbig)
    run_expr(expr_iip, du, ubig, pbig, 0.0)
    @test du == expected
    prob = ODEProblem(bigsys, [bigsys.x => ubig, only(parameters(bigsys)) => 0.7], (0.0, 1.0))
    du_prob = zeros(nbig)
    prob.f(du_prob, ubig, prob.p, 0.0)
    @test du_prob == expected

    # Disjoint ComponentVector blocks must retain the default direct-write path.
    u_components = ComponentVector(a = ubig[1:1000], b = ubig[1001:2000], c = ubig[2001:3000])
    du_components = similar(u_components)
    f = MTKB.generate_rhs(bigsys; expression = Val{false})[2]
    allocations(f, du, u, p) = @allocated f(du, u, p, 0.0)
    f(du_components, u_components, pbig, 0.0)
    allocations(f, du_components, u_components, pbig)
    @test allocations(f, du_components, u_components, pbig) == 0
    @test du_components ≈ expected
end

@testset "aliased output gives the same result with and without chunking" begin
    @variables y(t)[1:4]
    ring = mtkcompile(System([D(y[i]) ~ y[mod1(i + 1, 4)]^2 for i in 1:4], t; name = :small))
    ring_rhss = [eq.rhs for eq in equations(ring)]
    ring_p = MTKB.MTKParameters(ring, [])
    chunked = build_rhs(ring, ring_rhss; chunk_size = 1)[2]
    @test expect_chunked(chunked)
    for iip in (build_rhs(ring, ring_rhss)[2], build_rhs(ring, ring_rhss; chunk_size = 0)[2], chunked)
        buffer = [1.0, 2.0, 3.0, 4.0]
        @test run_expr(iip, buffer, buffer, ring_p, 0.0) === buffer
        @test buffer == [4.0, 9.0, 16.0, 1.0]
    end
    out = zeros(4)
    @test run_expr(chunked, out, [1.0, 2.0, 3.0, 4.0], ring_p, 0.0) === out
    @test out == [4.0, 9.0, 16.0, 1.0]
end

@testset "chunk sizes are the statements reachable from each slice" begin
    full_ir = MTKB.get_irstructure(sys)
    reachable(r) = length(MTKB.SU.subset_ir(full_ir, rhss[r]))
    total = reachable(1:n)
    for target in (150, 300, 1000)
        ranges = MTKB._chunk_ranges(full_ir, rhss, target)
        @test ranges !== nothing
        @test reduce(vcat, collect.(ranges)) == 1:n
        # a slice is closed as soon as it reaches the target, and not before
        @test all(r -> reachable(r) >= target, ranges[1:(end - 1)])
        @test all(r -> reachable(first(r):(last(r) - 1)) < target, ranges[1:(end - 1)])
    end
    # the unrelated statements of a shared IR do not affect the sizes
    subset_ir = MTKB.SU.subset_ir(full_ir, rhss)
    @test MTKB._chunk_ranges(subset_ir, rhss, 300) == MTKB._chunk_ranges(full_ir, rhss, 300)
    @test MTKB._chunk_ranges(full_ir, rhss, total) === nothing
    @test MTKB._chunk_ranges(full_ir, rhss, 0) === nothing
end

@testset "non-Array output types are not chunked" begin
    # a minimal labelled-vector type whose `vcat` would not reproduce the requested output
    struct LabelledVec <: AbstractVector{Float64}
        data::Vector{Float64}
        labels::Vector{Symbol}
    end
    Base.size(v::LabelledVec) = size(v.data)
    Base.getindex(v::LabelledVec, i::Int) = v.data[i]
    Base.setindex!(v::LabelledVec, x, i::Int) = (v.data[i] = x)
    Base.similar(v::LabelledVec, ::Type{Float64}, dims::Dims{1}) =
        LabelledVec(zeros(dims), v.labels[1:min(end, dims[1])])
    for output_type in (LabelledVec, Vector{Float64}, Array)
        kwargs = (; chunk_size = 1, output_type)
        expected = output_type === LabelledVec ? 0 : 1
        @test (count_helpers(build_rhs(sys, rhss; kwargs...)[2]) > 0) == (expected > 0)
    end
    @test build_rhs(sys, rhss; chunk_size = 1, output_type = LabelledVec) ==
        build_rhs(sys, rhss; chunk_size = 0, output_type = LabelledVec)
end

@testset "unspecified output type keeps the runtime container of the out-of-place function" begin
    # `similar` keeps the wrapper, `vcat` of wrappers does not
    struct LabelledU <: AbstractVector{Float64}
        data::Vector{Float64}
    end
    Base.size(v::LabelledU) = size(v.data)
    Base.getindex(v::LabelledU, i::Int) = v.data[i]
    Base.setindex!(v::LabelledU, x, i::Int) = (v.data[i] = x)
    Base.similar(::LabelledU, ::Type{Float64}, dims::Dims{1}) = LabelledU(zeros(dims))
    MTKB.SU.Code.create_array(::Type{LabelledU}, ::Nothing, ::Val{1}, ::Val, vals...) =
        LabelledU(collect(Float64, vals))
    Base.vcat(a::LabelledU, rest::LabelledU...) = vcat(a.data, (r.data for r in rest)...)

    oop, iip = build_rhs(sys, rhss; chunk_size = 1)
    oop0, iip0 = build_rhs(sys, rhss; chunk_size = 0)
    @test count_helpers(iip) > 1
    @test count_helpers(oop) == 0
    @test oop == oop0
    lu = LabelledU(u)
    result = run_expr(oop, lu, p, 0.0)
    @test result isa LabelledU
    @test typeof(result) === typeof(run_expr(oop0, lu, p, 0.0))
    @test result == reference
    du = zeros(n)
    run_expr(iip, du, lu, p, 0.0)
    @test du == reference
    # an explicit plain Array type is still `vcat`ed
    @test count_helpers(build_rhs(sys, rhss; chunk_size = 1, output_type = Array)[1]) > 1
end

# The helper calls anywhere in `ex`.
count_helpers_nested(ex) = ex isa Expr ? count(is_helper_call, ex.args) + sum(count_helpers_nested, ex.args; init = 0) : 0

# The bytes that a call of a chunked function compiled with RuntimeGeneratedFunctions, with
# `nhelpers` helper calls, may allocate when its inputs need no copy: none, except before
# Julia 1.12, where the helpers are runtime-generated functions of their own and a call of
# one compiled together with its caller may box the arguments that are not arrays, such as
# `MTKParameters` and the time (see `_compile_closed_calls`).
rgf_chunk_allocation_bound(nhelpers) = MTKB._SEPARATE_CLOSED_CALLS ? 128 * nhelpers : 0

@testset "sparse Jacobian" begin
    jac_exprs(; kwargs...) = MTKB.generate_jacobian(sys; sparse = true, expression = Val{true}, kwargs...)
    oop_ref, iip_ref = jac_exprs(; chunk_size = 0)
    @test count_helpers_nested(iip_ref) == 0
    pattern = similar(MTKB.W_sparsity(sys), Float64)
    Jref = copy(pattern)
    fill!(nonzeros(Jref), NaN)
    @test run_expr(iip_ref, Jref, u, p, 0.0) === Jref
    @test !any(isnan, nonzeros(Jref))

    oop, iip = jac_exprs(; chunk_size = 300)
    @test count_helpers_nested(iip) > 1
    J = copy(pattern)
    fill!(nonzeros(J), NaN)
    @test run_expr(iip, J, u, p, 0.0) === J
    @test J == Jref
    @test rowvals(J) == rowvals(Jref) && J.colptr == Jref.colptr
    # The out-of-place function is not chunked.
    # On Julia ≥ 1.13, Expr == compares leaves with ===. SymbolicUtils weak
    # hash-consing makes sharing of embedded sparse prototypes depend on GC.
    @test expr_isequal(oop, oop_ref)
    @test count_helpers_nested(oop) == 0
    @test run_expr(oop, u, p, 0.0) == run_expr(oop_ref, u, p, 0.0)
    @test run_expr(oop, u, p, 0.0) == Jref

    # A Jacobian of this size is not split automatically.
    @test jac_exprs(; chunk_size = -1)[2] == iip_ref

    # The check of the sparsity pattern of the output stays outside of the helpers.
    checked = jac_exprs(; chunk_size = 300, checkbounds = true)[2]
    @test count_helpers_nested(checked) > 1
    J = copy(pattern)
    @test run_expr(checked, J, u, p, 0.0) == Jref
    @test_throws AssertionError run_expr(checked, sparse(ones(n, n)), u, p, 0.0)
    @test_throws AssertionError run_expr(jac_exprs(; chunk_size = 0, checkbounds = true)[2], sparse(ones(n, n)), u, p, 0.0)

    # An empty list of optimization rules splits as no rules do.
    @test expr_isequal(
        jac_exprs(; chunk_size = 300, optimize = Any[])[2], jac_exprs(; chunk_size = 300)[2]
    )

    # A system without an independent variable.
    @variables y[1:n]
    @parameters c
    nlsys = mtkcompile(System([0 ~ c * y[i]^2 + y[mod1(i + 1, n)] - y[mod1(i + 7, n)] * y[i] for i in 1:n]; name = :nl))
    nlp = MTKB.MTKParameters(nlsys, [c => 0.3])
    nlref = MTKB.generate_jacobian(nlsys; sparse = true, expression = Val{true}, chunk_size = 0)
    nlchunked = MTKB.generate_jacobian(nlsys; sparse = true, expression = Val{true}, chunk_size = 300)
    @test count_helpers_nested(nlchunked[2]) > 1 && count_helpers_nested(nlref[2]) == 0
    Jnl = run_expr(nlref[1], u, nlp)
    Jnl2 = copy(Jnl)
    fill!(nonzeros(Jnl2), NaN)
    @test run_expr(nlchunked[2], Jnl2, u, nlp) === Jnl2
    @test Jnl2 == Jnl

    # Asked for only one of the two functions, nothing is split and the other one stays off.
    for config in ((true, false), (false, true))
        chunked = jac_exprs(; chunk_size = 300, iip_config = config)
        unchunked = jac_exprs(; chunk_size = 0, iip_config = config)
        @test all(expr_isequal(a, b) for (a, b) in zip(chunked, unchunked))
    end

    # A dense Jacobian is generated as before.
    dense(; kwargs...) = MTKB.generate_jacobian(sys; expression = Val{true}, kwargs...)
    @test dense(; chunk_size = 300) == dense(; chunk_size = 0)
end

# Array wrappers that do not forward `Base.dataids`. The immutable one is traced through its
# field; the mutable one cannot be traced at all.
struct ImmutableWrapper{V} <: AbstractVector{Float64}
    data::V
end
Base.size(v::ImmutableWrapper) = size(v.data)
Base.getindex(v::ImmutableWrapper, i::Int) = v.data[i]
mutable struct OpaqueVector <: AbstractVector{Float64}
    data::Vector{Float64}
    n::Int
end
Base.size(v::OpaqueVector) = (v.n,)
Base.getindex(v::OpaqueVector, i::Int) = v.data[i]

@testset "automatically chunked sparse Jacobian with inputs aliasing the stored values" begin
    # Helpers write slices of `J.nzval` before later helpers read the state, so with an aliased
    # state the helpers write a copy of the stored values, which is stored back after the last
    # helper, and the result is that of the unchunked function, which reads first.
    nbig = 1500
    bigsys = ring_system(nbig; name = :aliasring)
    pbig = MTKB.MTKParameters(bigsys, [only(parameters(bigsys)) => 0.7])
    # Automatic chunking of a sparse Jacobian is opt-in: by default it is left whole.
    @test count_helpers_nested(
        MTKB.generate_jacobian(bigsys; sparse = true, expression = Val{true})[2]
    ) == 0
    iip_expr = MTKB.generate_jacobian(
        bigsys; sparse = true, expression = Val{true}, chunk_size = -1
    )[2]
    @test count_helpers_nested(iip_expr) > 1
    iip = eval(iip_expr)
    pattern = similar(MTKB.W_sparsity(bigsys), Float64)
    @test nnz(pattern) > nbig
    overlapping = copy(pattern)
    fill!(nonzeros(overlapping), 0.0)
    state = view(nonzeros(overlapping), 1:nbig)
    state .= range(-1.0, 1.0; length = nbig)
    separate = copy(pattern)
    fill!(nonzeros(separate), NaN)
    separate_state = collect(state)
    @test Base.invokelatest(iip, separate, separate_state, pbig, 0.0) === separate
    @test Base.invokelatest(iip, overlapping, state, pbig, 0.0) === overlapping
    @test all(isfinite, nonzeros(separate))
    @test nonzeros(overlapping) == nonzeros(separate)
    @test rowvals(overlapping) == rowvals(separate) && overlapping.colptr == separate.colptr
    # With unaliased arguments the helpers write the stored values directly, without allocating.
    jac_allocations(f, J, u, p) = @allocated f(J, u, p, 0.0)
    Base.invokelatest(jac_allocations, iip, separate, separate_state, pbig)
    @test Base.invokelatest(jac_allocations, iip, separate, separate_state, pbig) == 0

    # A tunable buffer that shares memory with the stored values takes the same copying path,
    # in both chunking modes, while with disjoint parameter buffers the helpers write the
    # stored values directly, without allocating.
    SS = MTKB.SciMLStructures
    ustate = [0.2 * sin(i) for i in 1:nbig]
    scratch_allocations(f, J, s, u, p) = @allocated f(J, s, u, p, 0.0)
    unchunked = MTKB.generate_jacobian(
        bigsys; sparse = true, expression = Val{false}, chunk_size = 0
    )[2]
    unchunked_reference = copy(pattern)
    unchunked(unchunked_reference, ustate, pbig, 0.0)
    @test all(isfinite, nonzeros(unchunked_reference))
    for chunk_sharing in (:recompute, :scratch)
        ex = MTKB.generate_jacobian(
            bigsys; sparse = true, expression = Val{true}, chunk_size = -1, chunk_sharing
        )[2]
        if chunk_sharing === :scratch
            @test MTKB._is_scratch_constructor(ex)
            f = MTKB.eval_or_rgf(ex)
            @test length(f.f.helpers) > 1
        else
            @test count_helpers_nested(ex) > 1
            f = iip
        end
        disjoint = copy(pattern)
        fill!(nonzeros(disjoint), NaN)
        @test Base.invokelatest(f, disjoint, ustate, pbig, 0.0) === disjoint
        @test all(isfinite, nonzeros(disjoint))
        shared = copy(pattern)
        fill!(nonzeros(shared), 0.0)
        nonzeros(shared)[1] = 0.7
        pshared = SS.replace(SS.Tunable(), pbig, view(nonzeros(shared), 1:1))
        @test Base.invokelatest(f, shared, ustate, pshared, 0.0) === shared
        @test nonzeros(shared) == nonzeros(disjoint)
        @test rowvals(shared) == rowvals(disjoint) && shared.colptr == disjoint.colptr
        @test nonzeros(disjoint) == nonzeros(unchunked_reference)

        # Inputs of any type that share memory with the stored values, through the
        # generated-function wrapper: an explicit tuple of parameter buffers, a single
        # parameter buffer (wrapped as `(p, nothing)`), and states wrapped in a
        # `PermutedDimsArray`, in an immutable wrapper, and in a mutable wrapper whose memory
        # neither `Base.dataids` nor a structural walk can see.
        gfw = MTKB.generate_jacobian(
            bigsys; sparse = true, expression = Val{false}, wrap_gfw = Val{true},
            chunk_size = -1, chunk_sharing
        )
        aliasing_inputs = (
            (false, J -> (ustate, (view(nonzeros(J), 1:1), copy(pbig.initials)))),
            (false, J -> (ustate, view(nonzeros(J), 1:1))),
            (true, J -> (PermutedDimsArray(view(nonzeros(J), 1:nbig), (1,)), [0.7])),
            (true, J -> (ImmutableWrapper(view(nonzeros(J), 1:nbig)), [0.7])),
            (true, J -> (OpaqueVector(nonzeros(J), nbig), [0.7])),
        )
        for (state_in_J, make_inputs) in aliasing_inputs
            J = copy(pattern)
            fill!(nonzeros(J), 0.0)
            nonzeros(J)[1] = 0.7
            state_in_J && (nonzeros(J)[1:nbig] .= ustate)
            uarg, parg = make_inputs(J)
            @test Base.invokelatest(gfw, J, uarg, parg, 0.0) === J
            @test nonzeros(J) == nonzeros(unchunked_reference)
        end

        # Common disjoint inputs are written directly, without allocating: plain arrays, views
        # of other arrays, `MTKParameters`, including a tunable view of other memory, and the
        # parameter tuples of the generated-function wrapper.
        pview = SS.replace(SS.Tunable(), pbig, view([0.7], 1:1))
        common_inputs = (
            (ustate, pbig), (ustate, pview), (view(copy(ustate), 1:nbig), pbig),
            (ustate, ([0.7], nothing)), (ustate, ([0.7], copy(pbig.initials))),
        )
        for (uarg, parg) in common_inputs
            if chunk_sharing === :scratch
                T = MTKB._scratch_eltype(f.f, uarg, parg, 0.0)
                s = Vector{T}(undef, MTKB.scratch_length(f))
                Base.invokelatest(scratch_allocations, f, disjoint, s, uarg, parg)
                @test Base.invokelatest(scratch_allocations, f, disjoint, s, uarg, parg) == 0
            else
                Base.invokelatest(jac_allocations, f, disjoint, uarg, parg)
                @test Base.invokelatest(jac_allocations, f, disjoint, uarg, parg) == 0
            end
            @test Base.invokelatest(f, copy(pattern), uarg, parg, 0.0) == disjoint
        end
        if chunk_sharing === :recompute
            # The wrapper's own `(p, nothing)` call does not allocate either, beyond what
            # calls between runtime-generated functions allocate before Julia 1.12.
            Base.invokelatest(jac_allocations, gfw, disjoint, ustate, [0.7])
            @test Base.invokelatest(jac_allocations, gfw, disjoint, ustate, [0.7]) <=
                rgf_chunk_allocation_bound(count_helpers_nested(ex))
        end
    end
end

# A ring whose right-hand side reads array-valued constants (stored as `Vector{Vector{Int}}`
# and `Vector{Vector{Float64}}`) and nonnumeric interpolation and callable parameters, with a
# `DiffCache` in the caches of its parameters.
const RING_INTERPOLATION = LinearInterpolation([1.0, 2.0, 3.0], [0.0, 1.0, 2.0])
function parameter_ring(n)
    @variables x(t)[1:n]
    @parameters k idx[1:2]::Int w[1:3] [tunable = false]
    @parameters (interp::typeof(RING_INTERPOLATION))(..)
    @parameters (callable::typeof(sin))(..)
    eqs = [
        D(x[i]) ~ k * w[1] * idx[1] * interp(t) * callable(t) *
            (x[mod1(i + 1, n)] - 2x[i] + x[mod1(i - 1, n)])^2 / (1 + x[i]^2)
            for i in 1:n
    ]
    sys, _ = MTKB.add_diffcache(System(eqs, t; name = :parameter_ring), 3)
    sys = mtkcompile(sys)
    ps = MTKB.MTKParameters(
        sys, [
            k => 0.7, idx => [2, 3], w => [0.5, 1.0, 2.0],
            interp => RING_INTERPOLATION, callable => sin,
        ]
    )
    return sys, ps
end

@testset "chunked sparse Jacobian with array-valued, interpolation and callable parameters" begin
    nring = 200
    psys, ps = parameter_ring(nring)
    @test any(b -> eltype(b) == Vector{Int}, ps.constant)
    weights_buffer = findfirst(b -> eltype(b) == Vector{Float64}, ps.constant)
    @test weights_buffer !== nothing
    @test any(b -> eltype(b) <: LinearInterpolation, ps.nonnumeric)
    @test any(b -> eltype(b) === typeof(sin), ps.nonnumeric)
    @test any(b -> eltype(b) <: MTKB.DiffCacheAllocatorAPIWrapper, ps.caches)
    pattern = similar(MTKB.W_sparsity(psys), Float64)
    ustate = [0.2 * sin(i) for i in 1:nring]
    unchunked = MTKB.generate_jacobian(
        psys; sparse = true, expression = Val{false}, chunk_size = 0
    )[2]
    reference = copy(pattern)
    unchunked(reference, ustate, ps, 0.0)
    @test all(isfinite, nonzeros(reference))
    @test MTKB._chunk_inputs_disjoint((nonzeros(reference),), (ustate, ps, 0.0))
    jac_allocations(f, J, u, p) = @allocated f(J, u, p, 0.0)
    scratch_allocations(f, J, s, u, p) = @allocated f(J, s, u, p, 0.0)
    jac_allocations(unchunked, reference, ustate, ps)
    @test jac_allocations(unchunked, reference, ustate, ps) == 0
    for chunk_sharing in (:recompute, :scratch)
        f = MTKB.generate_jacobian(
            psys; sparse = true, expression = Val{false}, chunk_size = 300, chunk_sharing
        )[2]
        J = copy(pattern)
        fill!(nonzeros(J), NaN)
        @test f(J, ustate, ps, 0.0) === J
        @test nonzeros(J) == nonzeros(reference)
        if chunk_sharing === :scratch
            @test f isa MTKB._ScratchJacobian && length(f.f.helpers) > 1
            T = MTKB._scratch_eltype(f.f, ustate, ps, 0.0)
            s = Vector{T}(undef, MTKB.scratch_length(f))
            fill!(nonzeros(J), NaN)
            @test f(J, s, ustate, ps, 0.0) === J
            @test nonzeros(J) == nonzeros(reference)
            scratch_allocations(f, J, s, ustate, ps)
            @test scratch_allocations(f, J, s, ustate, ps) == 0
        else
            @test !(f isa MTKB._ScratchJacobian)
            ex = MTKB.generate_jacobian(
                psys; sparse = true, expression = Val{true}, chunk_size = 300, chunk_sharing
            )[2]
            @test count_helpers_nested(ex) > 1
            jac_allocations(f, J, ustate, ps)
            @test jac_allocations(f, J, ustate, ps) <= rgf_chunk_allocation_bound(count_helpers_nested(ex))
        end
        # An array-valued constant whose memory is the stored values takes the copying path.
        J = copy(pattern)
        fill!(nonzeros(J), 0.0)
        GC.@preserve J begin
            stored = only(ps.constant[weights_buffer])
            weights = unsafe_wrap(Array, pointer(nonzeros(J)), length(stored))
            weights .= stored
            constant = Base.setindex(ps.constant, [weights], weights_buffer)
            aliased = MTKB.setproperties(ps, (; constant))
            @test !MTKB._chunk_inputs_disjoint((nonzeros(J),), (ustate, aliased, 0.0))
            @test f(J, ustate, aliased, 0.0) === J
        end
        @test nonzeros(J) == nonzeros(reference)
    end
end

# A callable parameter that holds a lock, whose fields are `@atomic`.
struct LockedScale
    lock::ReentrantLock
    scale::Float64
end
(f::LockedScale)(x) = lock(() -> f.scale * x, f.lock)

@testset "chunked sparse Jacobian with a callable parameter that holds a lock" begin
    nring = 40
    @variables x(t)[1:nring]
    @parameters (locked::LockedScale)(..)
    eqs = [
        D(x[i]) ~ locked(t) * (x[mod1(i + 1, nring)] - x[i])^2 / (1 + x[i]^2)
            for i in 1:nring
    ]
    lsys = mtkcompile(System(eqs, t; name = :locked_ring))
    ps = MTKB.MTKParameters(lsys, [locked => LockedScale(ReentrantLock(), 0.7)])
    ustate = [0.2 * sin(i) for i in 1:nring]
    pattern = similar(MTKB.W_sparsity(lsys), Float64)
    reference = copy(pattern)
    MTKB.generate_jacobian(lsys; sparse = true, expression = Val{false}, chunk_size = 0)[2](
        reference, ustate, ps, 0.0
    )
    @test all(isfinite, nonzeros(reference))
    # The `@atomic` fields of the lock are not read, so the inputs are not proven disjoint.
    @test !MTKB._chunk_inputs_disjoint((nonzeros(reference),), (ustate, ps, 0.0))
    for chunk_sharing in (:recompute, :scratch)
        f = MTKB.generate_jacobian(
            lsys; sparse = true, expression = Val{false}, chunk_size = 10, chunk_sharing
        )[2]
        if chunk_sharing === :scratch
            @test f isa MTKB._ScratchJacobian && length(f.f.helpers) > 1
        end
        J = copy(pattern)
        fill!(nonzeros(J), NaN)
        @test f(J, ustate, ps, 0.0) === J
        @test nonzeros(J) == nonzeros(reference)
    end
end

# A callable parameter that reads one entry of a lookup table.
struct LookupTable
    table::Dict{Symbol, Vector{Float64}}
end
(f::LookupTable)(x) = f.table[:scale][1] * x

@testset "chunked sparse Jacobian with a large reserved lookup table" begin
    nring = 40
    @variables x(t)[1:nring]
    @parameters (lookup::LookupTable)(..)
    eqs = [
        D(x[i]) ~ lookup(t) * (x[mod1(i + 1, nring)] - x[i])^2 / (1 + x[i]^2)
            for i in 1:nring
    ]
    tsys = mtkcompile(System(eqs, t; name = :lookup_ring))
    ustate = [0.2 * sin(i) for i in 1:nring]
    pattern = similar(MTKB.W_sparsity(tsys), Float64)
    unchunked = MTKB.generate_jacobian(
        tsys; sparse = true, expression = Val{false}, chunk_size = 0
    )[2]
    for capacity in (4, 1 << 16)
        table = sizehint!(Dict{Symbol, Vector{Float64}}(), capacity)
        table[:scale] = [0.7]
        ps = MTKB.MTKParameters(tsys, [lookup => LookupTable(table)])
        reference = copy(pattern)
        unchunked(reference, ustate, ps, 0.0)
        @test all(isfinite, nonzeros(reference))
        # Walking the table costs its slots: a small one is walked, a large reserved one
        # with a single entry is declined and the inputs are not proven disjoint.
        @test MTKB._walk_budget((nonzeros(reference),)) == MTKB._MIN_WALK_BUDGET
        @test MTKB._chunk_inputs_disjoint((nonzeros(reference),), (ustate, ps, 0.0)) ==
            (capacity == 4)
        for chunk_sharing in (:recompute, :scratch)
            f = MTKB.generate_jacobian(
                tsys; sparse = true, expression = Val{false}, chunk_size = 10, chunk_sharing
            )[2]
            J = copy(pattern)
            fill!(nonzeros(J), NaN)
            @test f(J, ustate, ps, 0.0) === J
            @test nonzeros(J) == nonzeros(reference)
        end
    end
end

# Values for the structural disjointness proof.
struct Holder{T}
    x::T
end
mutable struct Cycle
    next::Any
end
mutable struct AtomicHolder
    @atomic x::Any
end
mutable struct AtomicCount
    @atomic n::Int
end
mutable struct Partial
    x::Vector{Float64}
    Partial() = new()
end
struct Tree
    left::Tree
    right::Tree
    Tree() = new()
end

@testset "proof that chunk inputs are disjoint from the outputs" begin
    disjoint = MTKB._chunk_inputs_disjoint
    allocations(dests, args) = @allocated disjoint(dests, args)
    d = zeros(10)
    dests = (d,)
    # A `RefValue` inside an immutable: its target is walked.
    @test disjoint(dests, (Holder(Ref(1.0)),))
    @test !disjoint(dests, (Holder(Ref(d)),))
    # A `BitArray` is walked to its chunks.
    @test disjoint(dests, (falses(5),))
    chunks = zeros(UInt64, 1)
    bits = falses(64)
    bits.chunks = chunks
    @test !disjoint((chunks,), (bits,))
    # A `ReinterpretArray` of an aliasing `Array` is caught.
    @test !disjoint(dests, (reinterpret(UInt64, d),))
    @test disjoint(dests, (reinterpret(UInt64, zeros(3)),))
    # An output that is a `SubArray` of a non-`Array` is never proven, and is written through
    # a copy.
    opaque = view(OpaqueVector(zeros(4), 4), 1:3)
    @test !disjoint((opaque,), (zeros(3),))
    @test MTKB._chunk_output_target(opaque, (zeros(3),)) !== opaque
    # Views with a negative stride, as inputs or as the output.
    @test !disjoint(dests, (view(d, 10:-1:1),))
    @test disjoint(dests, (view(zeros(10), 10:-1:1),))
    @test !disjoint((view(d, 10:-1:1),), (d,))
    @test disjoint((view(d, 10:-1:1),), (zeros(10),))
    # Zero-length arrays.
    @test disjoint(dests, (Float64[], Vector{Float64}[]))
    @test disjoint((Float64[],), (zeros(3),))
    # Arrays of arrays: an element that is the output is caught, at any position.
    @test disjoint(dests, ([zeros(2), zeros(3)],))
    @test !disjoint(dests, ([zeros(2), d],))
    GC.@preserve d begin
        @test !disjoint(dests, ([zeros(2), unsafe_wrap(Array, pointer(d, 4), 2)],))
    end
    @test !disjoint(dests, (Vector{Vector{Float64}}(undef, 1),))
    # A sparse matrix whose stored values are the output is caught.
    nzval = zeros(2)
    @test !disjoint((nzval,), (SparseMatrixCSC(2, 2, [1, 2, 3], [1, 2], nzval),))
    @test disjoint((nzval,), (SparseMatrixCSC(2, 2, [1, 2, 3], [1, 2], zeros(2)),))
    # Caches of `MTKParameters`, interpolations and callables.
    cache = MTKB.DiffCacheAllocatorAPIWrapper(MTKB.DiffCache(zeros(3)))
    @test disjoint(dests, (cache,))
    @test !disjoint(dests, (MTKB.DiffCacheAllocatorAPIWrapper(MTKB.DiffCache(d)),))
    nonnumeric = (Function[sin, cos], LinearInterpolation[RING_INTERPOLATION], [RING_INTERPOLATION])
    @test disjoint(dests, nonnumeric)
    @test !disjoint(dests, ([LinearInterpolation(d, collect(1.0:10.0))],))
    @test !disjoint(dests, (Any[sin, d],))
    @test !disjoint(dests, (Vector{Any}(undef, 1),))
    # The output overlapping the scratch.
    @test !disjoint((d, view(d, 3:4)), (1.0,))
    @test disjoint((d, zeros(2)), (1.0,))
    # Cycles and deep nesting are given up on.
    cycle = Cycle(nothing)
    cycle.next = cycle
    @test !disjoint(dests, (cycle,))
    nested = foldl((x, _) -> Holder(Any[x]), 1:20; init = 1.0)
    @test !disjoint(dests, (nested,))
    # Pointers are not followed.
    @test !disjoint(dests, (pointer(zeros(2)),))
    @test !disjoint(dests, (Holder(Ptr{Float64}(0)),))
    # `@atomic` fields that may hold references are not read; pointer-free isbits ones need
    # no read.
    @test !disjoint(dests, (ReentrantLock(),))
    @test !disjoint(dests, (Threads.Condition(),))
    @test !disjoint(dests, (AtomicHolder(zeros(2)),))
    @test disjoint(dests, (AtomicCount(1),))
    # Values without fields that are not isbits cannot be read.
    @test !disjoint(dests, (Core.svec(d),))
    @test !disjoint(dests, (Core.svec(),))
    # A `Dict`: its keys and values are walked, and its storage is checked.
    @test disjoint(dests, (Dict(:a => zeros(2)),))
    @test !disjoint(dests, (Dict(:a => d),))
    @test disjoint(dests, (Dict{Symbol, Any}(:a => zeros(2), :b => sin),))
    isbits_dict = Dict(1 => 1.0, 2 => 2.0)
    vals = getfield(isbits_dict, :vals)
    GC.@preserve isbits_dict begin
        stored_vals = unsafe_wrap(Array, pointer(vals), length(vals))
        @test !disjoint((stored_vals,), (isbits_dict,))
    end
    @test disjoint(dests, (isbits_dict,))
    # A mutable object with an undefined field, and fields of abstract type.
    @test !disjoint(dests, (Partial(),))
    @test disjoint(dests, (Holder{Any}(zeros(2)),))
    @test !disjoint(dests, (Holder{Any}(d),))
    # A closure is walked through its captured values.
    captures_out = let out = d
        () -> out
    end
    captures_other = let other = zeros(2)
        () -> other
    end
    @test !disjoint(dests, (captures_out,))
    @test disjoint(dests, (captures_other,))
    # A recursive type is walked by calls where its type repeats, rather than expanded.
    count_nodes(ex) = ex isa Expr ? 1 + sum(count_nodes, ex.args; init = 0) : 1
    @test count_nodes(MTKB._walk_stmts(Tree, :x, 0, (), Ref(0))) < 200
    @test !disjoint(dests, (Tree(),))
    # The walk gives up beyond a budget of values that grows with the output.
    many = [zeros(3) for _ in 1:1000]
    @test !disjoint(dests, (many,))
    @test disjoint((zeros(2000),), (many,))
    # Elements and entries that need no visit of their own count against it too.
    for values in (
            Any[1.0 for _ in 1:1000], Function[sin for _ in 1:1000], fill("a", 1000),
            Dict{Symbol, Any}(Symbol(:k, i) => float(i) for i in 1:1000),
        )
        @test !disjoint(dests, (values,))
        # A dictionary also costs its slots, empty or not.
        slots = values isa Dict ? length(getfield(values, :slots)) : 0
        @test disjoint((zeros(2500 + slots),), (values,))
    end
    # A large reserved table with one entry costs its slots before its entries are walked,
    # so it gives up under a small budget instead of scanning every empty slot.
    reserved = sizehint!(Dict{Symbol, Vector{Float64}}(), 1 << 16)
    reserved[:a] = zeros(2)
    nslots = length(getfield(reserved, :slots))
    @test nslots >= 1 << 16
    @test !disjoint(dests, (reserved,))
    @test !disjoint((zeros(nslots ÷ 2),), (reserved,))
    @test disjoint((zeros(nslots + 16),), (reserved,))
    # A table whose keys and values hold no references is not iterated, whatever its size.
    @test disjoint(dests, (sizehint!(Dict{Int, Float64}(1 => 1.0), 1 << 16),))
    # The walk of disjoint values allocates nothing.
    for args in (
            (Holder(Ref(1.0)),), (falses(5),), (reinterpret(UInt64, zeros(3)),),
            ([zeros(2), zeros(3)],), (cache,), nonnumeric, (isbits_dict,),
            (Dict{Symbol, Any}(:a => zeros(2), :b => sin),), (captures_other,),
            (AtomicCount(1),), (many,),
        )
        allocations(dests, args)
        @test allocations(dests, args) == 0
    end
end

@testset "chunks stage a view output with the view's type" begin
    # A `SubArray` output and its staging buffer have one type, so helpers compile once.
    out = view(zeros(n + 1), 1:n)
    args = (u, p, 0.0)
    @test only(Base.return_types(MTKB._chunk_output_target, typeof.((out, args)))) ===
        typeof(out)
    @test MTKB._chunk_output_target(out, args) === out
    aliasing = (view(parent(out), 2:(n + 1)), p, 0.0)
    target = MTKB._chunk_output_target(out, aliasing)
    @test target !== out && typeof(target) === typeof(out) && size(target) == size(out)
    # The staging buffer holds only the viewed elements, for the common index types.
    @test length(parent(target)) == n
    v = collect(1.0:10.0)
    M = reshape(collect(1.0:20.0), 4, 5)
    for x in (
            view(v, 2:4), view(M, :, 2), view(M, 2:3, 1:2), view(v, 10:-2:1),
            view(v, [3, 1, 2]), view(M, 2, :), view(v, Base.OneTo(3)),
        )
        c = MTKB._same_type_similar(x)
        @test typeof(c) === typeof(x) && size(c) == size(x)
        @test length(parent(c)) == length(x) && !Base.mightalias(c, x)
    end
    # Other index types keep their indices into a parent of the original size, which is a
    # view itself, of the same type, for a view of a view.
    diagonal = [CartesianIndex(1, 1), CartesianIndex(2, 2), CartesianIndex(3, 3)]
    for x in (
            view(v, Base.IdentityUnitRange(2:3)), view(view(M, 1:3, 1:3), diagonal),
            view(view(view(M, 1:4, 1:4), 1:3, 1:3), diagonal),
        )
        c = MTKB._same_type_similar(x)
        @test typeof(c) === typeof(x) && size(c) == size(x) && size(parent(c)) == size(parent(x))
    end
    copy_allocations(x) = @allocated MTKB._same_type_similar(x)
    small_view = view(zeros(10^6), 1:10)
    copy_allocations(small_view)
    @test copy_allocations(small_view) < 1000
    # A chunked function whose output is the diagonal of a matrix, through a view of a view,
    # and whose state is the first column of that matrix.
    small = ring_system(3; name = :diagonal_ring)
    small_rhss = [eq.rhs for eq in equations(small)]
    small_p = MTKB.MTKParameters(small, [only(parameters(small)) => 0.7])
    state = [0.3, -0.2, 0.5]
    expected = zeros(3)
    run_expr(build_rhs(small, small_rhss; chunk_size = 0)[2], expected, state, small_p, 0.0)
    for chunk_sharing in (:recompute, :scratch)
        ex = build_rhs(small, small_rhss; chunk_size = 1, chunk_sharing)[2]
        if chunk_sharing === :scratch
            @test MTKB._is_scratch_constructor(ex)
        else
            @test count_helpers(ex) > 1
        end
        f = MTKB.eval_or_rgf(ex)
        A = zeros(3, 3)
        A[:, 1] .= state
        du = view(view(A, 1:3, 1:3), diagonal)
        @test Base.invokelatest(f, du, view(A, :, 1), small_p, 0.0) === du
        @test collect(du) == expected
    end
    for chunk_sharing in (:recompute, :scratch)
        f = MTKB.eval_or_rgf(build_rhs(sys, rhss; chunk_size = 50, chunk_sharing)[2])
        du = view(zeros(n + 1), 1:n)
        @test Base.invokelatest(f, du, u, p, 0.0) === du
        @test du == reference
        buffer = zeros(n + 1)
        buffer[2:(n + 1)] .= u
        du = view(buffer, 1:n)
        @test Base.invokelatest(f, du, view(buffer, 2:(n + 1)), p, 0.0) === du
        @test du == reference
    end
end

@testset "scratch sharing in a sparse Jacobian" begin
    @variables z(t)[1:4]
    @parameters gain
    shared = sin(sum(z[i] for i in 1:4))
    model = mtkcompile(System([D(z[i]) ~ gain * z[i] * shared for i in 1:4], t; name = :scratch_shared))
    parameter = only(parameters(model))
    params = MTKB.MTKParameters(model, [parameter => 0.7])
    state = [0.1, 0.3, 0.7, 1.1]
    reference_expr = MTKB.generate_jacobian(
        model; sparse = true, chunk_size = 2,
        chunk_sharing = :recompute
    )[2]
    chunked = MTKB.generate_jacobian(model; sparse = true, chunk_size = 2, chunk_sharing = :scratch)[2]
    @test chunked.args[1] === MTKB._ScratchJacobian
    @test length(chunked.args[2].args[2].args) > 1
    # The derivative's shared cosine appears in exactly one helper.
    count_cos(x) = x isa Expr ? count_cos(x.args) : 0
    count_cos(xs::Vector) = sum(count_cos, xs; init = 0)
    count_cos(x::GlobalRef) = Int(x.name === :cos)
    count_cos(x::typeof(cos)) = 1
    @test count_cos(chunked.args[2].args[2]) == 1

    # Generation and the first call occur in the same world, without eval.
    function generate_and_call(model, out, state, params)
        f = MTKB.generate_jacobian(
            model; sparse = true, chunk_size = 2,
            chunk_sharing = :scratch, expression = Val{false}
        )[2]
        f(out, state, params, 0.0)
        return f
    end
    scratch_allocations(f, out, scratch, state, params) = @allocated f(out, scratch, state, params, 0.0)
    bitwise_equal(a, b) = isbitstype(eltype(a)) ?
        reinterpret(UInt8, a) == reinterpret(UInt8, b) : isequal(a, b)
    bindings = names(MTKB; all = true, imported = true)
    reference = MTKB.eval_or_rgf(reference_expr)
    dualtype = typeof(MTKB.ForwardDiff.Dual(0.0, 1.0))
    for T in (Float64, Float32, BigFloat, dualtype)
        expected = similar(MTKB.W_sparsity(model), T)
        actual = copy(expected)
        reference(expected, state, params, 0.0)
        f = generate_and_call(model, actual, state, params)
        @test f isa MTKB._ScratchJacobian
        @test length(f.f.helpers) > 1
        @test bitwise_equal(nonzeros(actual), nonzeros(expected))
        @test MTKB.scratch_length(f) == MTKB.scratch_length(f.f) > 0
        # Intermediate arithmetic follows the Float64 inputs, independent of output type.
        scratch = Vector{Float64}(undef, MTKB.scratch_length(f))
        @test f(actual, scratch, state, params, 0.0) === actual
        @test bitwise_equal(nonzeros(actual), nonzeros(expected))
        if T === Float64
            scratch_allocations(f, actual, scratch, state, params)
            @test scratch_allocations(f, actual, scratch, state, params) == 0
        end
    end
    dual_state = [MTKB.ForwardDiff.Dual(v, 1.0) for v in state]
    dual_parameter = MTKB.ForwardDiff.Dual(0.7, 0.0)
    for (u, value, T) in (
            (dual_state, 0.7, dualtype),
            (Float32.(state), 0.7, Float32), (state, dual_parameter, dualtype),
        )
        case_params = MTKB.MTKParameters(model, [parameter => value])
        expected = similar(MTKB.W_sparsity(model), T)
        actual = copy(expected)
        reference(expected, u, case_params, 0.0)
        f = generate_and_call(model, actual, u, case_params)
        @test f isa MTKB._ScratchJacobian
        @test length(f.f.helpers) > 1
        @test bitwise_equal(nonzeros(actual), nonzeros(expected))
        storage_type = @inferred MTKB._scratch_eltype(f.f, u, case_params, 0.0)
        @test storage_type !== Any
        @test (@inferred f(actual, u, case_params, 0.0)) === actual
        scratch = Vector{storage_type}(undef, MTKB.scratch_length(f))
        f(actual, scratch, u, case_params, 0.0)
        @test bitwise_equal(nonzeros(actual), nonzeros(expected))
        scratch_allocations(f, actual, scratch, u, case_params)
        @test scratch_allocations(f, actual, scratch, u, case_params) == 0
    end
    # With a state that aliases the stored values or the scratch, the helpers write a copy of
    # the stored values and fresh scratch, and the stored values are written back at the end.
    f = generate_and_call(model, similar(MTKB.W_sparsity(model), Float64), state, params)
    separate = similar(MTKB.W_sparsity(model), Float64)
    reference(separate, state, params, 0.0)
    overlapping = similar(separate)
    aliased_state = view(nonzeros(overlapping), 1:length(state))
    aliased_state .= state
    @test f(overlapping, aliased_state, params, 0.0) === overlapping
    @test nonzeros(overlapping) == nonzeros(separate)
    # On this copying path, scratch that the function allocated itself is reused, so it
    # allocates as much as a call with caller scratch, which needs fresh scratch instead.
    owned_allocations(f, out, state, params) = @allocated f(out, state, params, 0.0)
    caller_scratch = Vector{Float64}(undef, MTKB.scratch_length(f))
    owned_allocations(f, overlapping, aliased_state, params)
    scratch_allocations(f, overlapping, caller_scratch, aliased_state, params)
    @test owned_allocations(f, overlapping, aliased_state, params) ==
        scratch_allocations(f, overlapping, caller_scratch, aliased_state, params) > 0
    nslots = MTKB.scratch_length(f)
    shared = Vector{Float64}(undef, max(nslots, length(state)))
    scratch_state = view(shared, 1:length(state))
    scratch_state .= state
    actual = similar(separate)
    @test f(actual, shared, scratch_state, params, 0.0) === actual
    @test nonzeros(actual) == nonzeros(separate)
    # Scratch that shares memory with the output gives the same values too.
    actual = similar(separate)
    @test f(actual, nonzeros(actual), state, params, 0.0) === actual
    @test nonzeros(actual) == nonzeros(separate)
    oop, iip = MTKB.generate_jacobian(
        model; sparse = true, chunk_size = 2,
        chunk_sharing = :scratch, expression = Val{false}, iip_config = (false, true)
    )
    @test_throws MTKB.Symbolics.FunctionUnimplementedError oop(state, params, 0.0)
    @test iip isa MTKB._ScratchJacobian
    wrapped = (; nzval = zeros(nnz(MTKB.W_sparsity(model))))
    wrapped_reference = (; nzval = similar(wrapped.nzval))
    reference(wrapped_reference, state, params, 0.0)
    @test iip(wrapped, state, params, 0.0) === wrapped
    @test bitwise_equal(wrapped.nzval, wrapped_reference.nzval)
    for (sparse, chunk_size) in (
            (false, 0), (false, 2), (false, -1),
            (true, 0), (true, 2), (true, -1),
        )
        @test_throws ArgumentError MTKB.generate_jacobian(
            model;
            sparse, chunk_size, chunk_sharing = :invalid
        )
    end
    @test_throws ArgumentError MTKB.BuildFunctionWrapperOptions(; chunk_sharing = :invalid)
    @test_throws ArgumentError MTKB.eval_or_rgf(
        chunked; eval_expression = true,
        compiler_options = MTKB.CompilerOptions(; optlevel = 0)
    )
    p = MTKB.reorder_parameters(model)
    args = (MTKB.flat_unknowns(model), p..., t)
    rhss = [eq.rhs for eq in equations(model)]
    keyword_chunks = MTKB.build_function_wrapper(
        model, rhss, args...;
        u_arg = 1, chunk_size = 2, require_chunking = true
    )
    @test expect_chunked(keyword_chunks[2])
    @test MTKB.build_function_wrapper(
        model, rhss, args...;
        u_arg = 1, chunk_size = typemax(Int), require_chunking = true
    ) === nothing
    @test names(MTKB; all = true, imported = true) == bindings
end

# fᵢ = xᵢ₊₁³ + sin(xᵢ) + xᵢ xᵢ₋₁: three stored values per column of the Jacobian.
function cubic_ring(n; name = :cubic_ring)
    @variables x(t)[1:n]
    eqs = [D(x[i]) ~ x[mod1(i + 1, n)]^3 + sin(x[i]) + x[i] * x[mod1(i - 1, n)] for i in 1:n]
    return mtkcompile(System(eqs, t; name))
end

@testset "sparse Jacobian chunks ignore outputidxs like ordinary sparse codegen" begin
    ring8 = cubic_ring(8; name = :outputidxs_ring)
    ring8_p = MTKB.MTKParameters(ring8, [])
    state = [0.2i for i in 1:8]
    outputidxs = reverse(1:24)
    jac(; kwargs...) = MTKB.generate_jacobian(
        ring8; sparse = true, expression = Val{false}, outputidxs, kwargs...
    )
    oop_ref, iip_ref = jac(; chunk_size = 0)
    expected = oop_ref(state, ring8_p, 0.0)
    @test nnz(expected) == 24
    @test nonzeros(expected)[1] ≈ cos(0.2) + 1.6
    for chunk_sharing in (:scratch, :recompute)
        oop, iip = jac(; chunk_size = 2, chunk_sharing)
        if chunk_sharing === :scratch
            @test iip isa MTKB._ScratchJacobian
            @test length(iip.f.helpers) > 1
        else
            @test count_helpers_nested(
                MTKB.generate_jacobian(
                    ring8; sparse = true, expression = Val{true}, outputidxs,
                    chunk_size = 2, chunk_sharing
                )[2]
            ) > 1
        end
        J = similar(MTKB.W_sparsity(ring8), Float64)
        fill!(nonzeros(J), NaN)
        Jref = copy(J)
        iip_ref(Jref, state, ring8_p, 0.0)
        @test iip(J, state, ring8_p, 0.0) === J
        @test nonzeros(J) == nonzeros(Jref) == nonzeros(expected)
        @test rowvals(J) == rowvals(expected) && J.colptr == expected.colptr
        J_oop = oop(state, ring8_p, 0.0)
        @test rowvals(J_oop) == rowvals(expected) && J_oop.colptr == expected.colptr
        @test nonzeros(J_oop) == nonzeros(expected)
    end
end

# Public optimization rules on the whole sparse matrix: `sparse_rule` rewrites it with `f`,
# `map_stored` maps its stored values, `drop_first` removes its first stored entry, and
# `INERT_RULE` matches nothing, as rules for array expressions do on a scalarized Jacobian.
sparse_rule(name, f) = MTKB.SU.Code.OptimizationRule(
    name, (ir, expr) -> expr isa SparseMatrixCSC ? true : nothing,
    (ir, expr, _) -> (ir, f(expr)), 0
)
function map_stored(g)
    return expr -> SparseMatrixCSC(
        size(expr)..., copy(expr.colptr), copy(rowvals(expr)),
        Any[g(i, v) for (i, v) in enumerate(nonzeros(expr))]
    )
end
function drop_first(expr)
    I, J, V = findnz(expr)
    return sparse(I[2:end], J[2:end], V[2:end], size(expr)...)
end
const INERT_RULE = MTKB.SU.Code.OptimizationRule(
    "inert", (ir, expr) -> nothing, (ir, expr, _) -> (ir, expr), 0
)

@testset "optimize rules of a sparse Jacobian see the whole matrix in place and out of place" begin
    ring8 = cubic_ring(8; name = :optimize_ring)
    ring8_p = MTKB.MTKParameters(ring8, [])
    state = [0.2i for i in 1:8]
    # Doubles a sparse matrix, and leaves anything else, such as its stored-value vector, alone.
    detect(ir, expr) = expr isa SparseMatrixCSC ? true : nothing
    function double(ir, expr, _)
        vals = Any[2 * v for v in nonzeros(expr)]
        return ir, SparseMatrixCSC(size(expr)..., copy(expr.colptr), copy(rowvals(expr)), vals)
    end
    rule = MTKB.SU.Code.OptimizationRule("double_sparse", detect, double, 0)
    plain = MTKB.generate_jacobian(ring8; sparse = true, expression = Val{false}, chunk_size = 0)[1]
    expected = 2 .* plain(state, ring8_p, 0.0)
    # The rules see the whole matrix, and its doubled stored values are then split; this
    # Jacobian is too small to be split automatically.
    for chunk_sharing in (:scratch, :recompute), chunk_size in (2, -1)
        kwargs = (; sparse = true, chunk_size, chunk_sharing, optimize = [rule])
        iip_expr = MTKB.generate_jacobian(ring8; expression = Val{true}, kwargs...)[2]
        split = chunk_size == 2
        @test MTKB._is_scratch_constructor(iip_expr) == (split && chunk_sharing === :scratch)
        chunk_sharing === :recompute && @test (count_helpers_nested(iip_expr) > 1) == split
        oop, iip = MTKB.generate_jacobian(ring8; expression = Val{false}, kwargs...)
        J = similar(MTKB.W_sparsity(ring8), Float64)
        fill!(nonzeros(J), NaN)
        @test iip(J, state, ring8_p, 0.0) === J
        @test J == expected
        @test oop(state, ring8_p, 0.0) == expected
    end

    # With `skipzeros`, the zeros a rule makes are not written, as in the unsplit function,
    # also when the state is a view of the stored values and the helpers write a copy.
    zeroing = sparse_rule("zero_even", map_stored((i, v) -> iseven(i) ? v - v : v))
    jac(; kwargs...) = MTKB.generate_jacobian(
        ring8; sparse = true, optimize = [zeroing], skipzeros = true, checkbounds = false,
        kwargs...
    )
    @test count_helpers_nested(jac(; expression = Val{true}, chunk_size = 2)[2]) > 1
    unsplit = jac(; expression = Val{false}, chunk_size = 0)[2]
    split = jac(; expression = Val{false}, chunk_size = 2)[2]
    for aliased in (false, true)
        J, Jref = (fill!(similar(MTKB.W_sparsity(ring8), Float64), -1.0) for _ in 1:2)
        u, uref = aliased ? (view(nonzeros(J), 1:8), view(nonzeros(Jref), 1:8)) :
            (copy(state), copy(state))
        u .= state
        uref .= state
        @test split(J, u, ring8_p, 0.0) === J
        unsplit(Jref, uref, ring8_p, 0.0)
        @test isequal(nonzeros(J), nonzeros(Jref))
        aliased || @test all(==(-1.0), nonzeros(J)[2:2:end])
    end

    # With `checkbounds`, the pattern of `J` is still checked before the helpers run.
    checked_kwargs = (; sparse = true, chunk_size = 2, optimize = [rule], checkbounds = true)
    @test count_helpers_nested(
        MTKB.generate_jacobian(ring8; expression = Val{true}, checked_kwargs...)[2]
    ) > 1
    checked = MTKB.generate_jacobian(ring8; expression = Val{false}, checked_kwargs...)[2]
    J = similar(MTKB.W_sparsity(ring8), Float64)
    @test checked(J, state, ring8_p, 0.0) === J
    @test J == expected
    @test_throws AssertionError checked(sparse(ones(8, 8)), state, ring8_p, 0.0)

    # Values that are not symbolic leave it whole. They are distinct, so the same values as
    # symbolic constants (the control) are split at this chunk size.
    numbered(name, value) = sparse_rule(name, map_stored((i, v) -> value(i)))
    numeric = numbered("numbered", i -> Float64(i))
    symbolic = numbered("numbered_symbolic", i -> MTKB.Symbolics.SConst(Float64(i)))
    numbers = Float64.(1:nnz(MTKB.W_sparsity(ring8)))
    unsplit_numeric = MTKB.generate_jacobian(
        ring8; sparse = true, chunk_size = 0, optimize = [numeric], expression = Val{true}
    )[2]
    for (numbering, splits) in ((symbolic, true), (numeric, false))
        kwargs = (; sparse = true, chunk_size = 2, optimize = [numbering])
        ex = MTKB.generate_jacobian(ring8; expression = Val{true}, kwargs...)[2]
        @test (count_helpers_nested(ex) > 1) == splits
        splits || @test expr_isequal(ex, unsplit_numeric)
        f = MTKB.generate_jacobian(ring8; expression = Val{false}, kwargs...)[2]
        J = similar(MTKB.W_sparsity(ring8), Float64)
        fill!(nonzeros(J), NaN)
        @test f(J, state, ring8_p, 0.0) === J
        @test nonzeros(J) == numbers
    end
end

@testset "scratch chunks decline explicit output indices, keeping the last write" begin
    @variables w[1:2]
    wsys = mtkcompile(System([0 ~ w[1] - 1, 0 ~ w[2] - 2]; name = :repeated_outputs))
    ws = MTKB.unwrap.(collect(w))
    s, c = sin(ws[1]), cos(ws[2])
    function wrapper_iip(exprs, outputidxs; chunk_size = 1)
        return MTKB.build_function_wrapper(
            wsys, exprs, ws; u_arg = 1, wrap_mtkparameters = false, chunk_size,
            chunk_sharing = :scratch, outputidxs
        )[2]
    end
    # Helpers would group the writes by chunk. A root written first and last with another
    # in between, and distinct entries addressing the same element (`1` and
    # `CartesianIndex(1)`), need the order of the writes; distinct ones are declined too.
    cases = (
        ([s, c, s], [1, 1, 1], [0.5, 0.5], [sin(0.5)]),
        ([s, c, s], [1, 2, 1], [0.5, 0.5], [sin(0.5), cos(0.5)]),
        ([s, s, c, s], Any[3, 2, CartesianIndex(1), 1], [0.5, 0.2], fill(sin(0.5), 3)),
        ([s, c, s * c], [3, 1, 2], [0.5, 0.5], [cos(0.5), sin(0.5) * cos(0.5), sin(0.5)]),
    )
    for (exprs, outputidxs, x, expected) in cases
        iip = wrapper_iip(exprs, outputidxs)
        @test !MTKB._is_scratch_constructor(iip)
        out = zeros(length(expected))
        run_expr(iip, out, x)
        @test out == expected
        ordinary = zeros(length(expected))
        run_expr(wrapper_iip(exprs, outputidxs; chunk_size = 0), ordinary, x)
        @test out == ordinary
    end
    # Without explicit indices, the outputs are still written through scratch helpers.
    iip = wrapper_iip([s, c, s * c], nothing)
    @test MTKB._is_scratch_constructor(iip)
    f = eval(iip)
    @test length(f.helpers) > 1
    out = zeros(3)
    Base.invokelatest(f, out, [0.5, 0.5])
    @test out == [sin(0.5), cos(0.5), sin(0.5) * cos(0.5)]
end

# Whether `ex` calls a `RuntimeGeneratedFunction` in place of an anonymous function.
calls_rgf(ex) = ex isa Expr &&
    (Meta.isexpr(ex, :call) && ex.args[1] isa MTKB.RuntimeGeneratedFunction || any(calls_rgf, ex.args))

@testset "runtime-generated functions compile marked helpers separately" begin
    # RuntimeGeneratedFunctions makes closures opaque closures, which Julia 1.10 and 1.11
    # compile for arguments of type `Any`. On those versions, the helpers that chunked code
    # generation marks become runtime-generated functions of their own. Any other closure is
    # compiled as it is, whatever names it reads.
    @test MTKB._SEPARATE_CLOSED_CALLS == (VERSION < v"1.12")
    compile(ex) = MTKB._compile_closed_calls(ex, MTKB, MTKB.CompilerOptions())
    helper = :(
        function (x, y)
            local z = x + y
            z * y
        end
    )
    marked = MTKB._mark_helper(helper)
    @test MTKB._is_marked_helper(marked) && !MTKB._is_marked_helper(helper)
    @test MTKB._unmark_helper(marked) == helper
    closed = :(
        function (x, y)
            $marked(x, 2y)
        end
    )
    @test calls_rgf(compile(closed))
    @test MTKB.eval_or_rgf(closed)(1.0, 2.0) == 20.0
    @test Base.invokelatest(MTKB.eval_or_rgf(closed; eval_expression = true), 1.0, 2.0) == 20.0
    # The same helper without the mark is kept as it is: the very same expression.
    unmarked = :(
        function (x, y)
            $helper(x, 2y)
        end
    )
    @test compile(unmarked) === unmarked
    @test MTKB.eval_or_rgf(unmarked)(1.0, 2.0) == 20.0
    # A closure that reads a local variable only through an interpolation in quoted syntax
    # captures it, and is kept.
    quoted = Expr(
        :function, Expr(:tuple, :x), Expr(
            :block, :(preface_scale = 4.0), Expr(
                :call, Expr(
                    :function, Expr(:tuple, :y),
                    Expr(:block, Expr(:call, :*, Expr(:quote, Expr(:$, :preface_scale)), :y))
                ), :x
            )
        )
    )
    @test compile(quoted) === quoted
    @test MTKB.eval_or_rgf(quoted)(3.0) == 12.0
    # A marked helper inside a closure that is kept is compiled separately too.
    square = MTKB._mark_helper(
        :(
            function (c)
                c * c
            end
        )
    )
    nested = :(
        function (x)
            k = 2x
            (
                function (a)
                    b = a + k
                    $square(b)
                end
            )(x)
        end
    )
    @test calls_rgf(compile(nested))
    @test MTKB.eval_or_rgf(nested)(1.0) == 9.0

    # A system's preface whose helper reads a preface variable through quoted syntax keeps it,
    # and the functions of a system that are not chunked are compiled as generated.
    @variables xp(t)
    scale = MTKB.SSym(:preface_scale; type = Real)
    dummy = MTKB.SSym(:_; type = Any)
    preface_helper = Expr(
        :function, Expr(:tuple, :y),
        Expr(:block, Expr(:call, :*, Expr(:quote, Expr(:$, :preface_scale)), :y))
    )
    preface = [
        MTKB.SymbolicUtils.Code.Assignment(scale, 4.0),
        MTKB.SymbolicUtils.Code.Assignment(dummy, Expr(:call, preface_helper, 1.0)),
    ]
    psys = complete(System([D(xp) ~ xp], t; name = :preface_sys, preface))
    pp = MTKB.MTKParameters(psys, Dict())
    rhs_oop, rhs_iip = MTKB.generate_rhs(psys; expression = Val{true})
    @test compile(rhs_oop) === rhs_oop && compile(rhs_iip) === rhs_iip
    @test MTKB.eval_or_rgf(rhs_oop)([3.0], pp, 0.0) == [3.0]
    @test MTKB.generate_rhs(psys; expression = Val{false})[1]([3.0], pp, 0.0) == [3.0]
    for ex in (
            MTKB.generate_jacobian(sys; sparse = true, expression = Val{true}, chunk_size = 0)[2],
            MTKB.generate_rhs(sys; expression = Val{true})[2],
        )
        @test compile(ex) === ex
    end

    # There, the helpers of a chunked sparse Jacobian become separate runtime-generated
    # functions; later versions keep them as opaque closures.
    f = MTKB.generate_jacobian(sys; sparse = true, expression = Val{false}, chunk_size = 300)[2]
    @test calls_rgf(MTKB.RuntimeGeneratedFunctions.get_expression(f)) == MTKB._SEPARATE_CLOSED_CALLS
    J = similar(MTKB.W_sparsity(sys), Float64)
    reference = copy(J)
    MTKB.generate_jacobian(sys; sparse = true, expression = Val{false}, chunk_size = 0)[2](reference, u, p, 0.0)
    @test f(J, u, p, 0.0) === J
    @test nonzeros(J) == nonzeros(reference)
end

@testset "rebuilding a chunked function gives the same compiled function" begin
    # The generated expressions contain no `gensym`, so rebuilding the same chunked function
    # gives an equal expression and the same `RuntimeGeneratedFunction` type, which is
    # compiled once. (`expr_isequal` compares the literal data in the scratch constructor,
    # such as its index vectors, by value, which `==` of expressions does not on every
    # Julia version.)
    first_rhs = build_rhs(sys, rhss; chunk_size = 50)
    second_rhs = build_rhs(sys, rhss; chunk_size = 50)
    @test count_helpers(first_rhs[2]) > 1
    @test expr_isequal(first_rhs[2], second_rhs[2])
    @test typeof(MTKB.eval_or_rgf(first_rhs[2])) === typeof(MTKB.eval_or_rgf(second_rhs[2]))
    for chunk_sharing in (:recompute, :scratch)
        jac(expression) = MTKB.generate_jacobian(
            sys; sparse = true, expression, chunk_size = 300, chunk_sharing
        )[2]
        first_jac = jac(Val{true})
        @test expr_isequal(first_jac, jac(Val{true}))
        chunk_sharing === :recompute && @test count_helpers_nested(first_jac) > 1
        @test typeof(jac(Val{false})) === typeof(jac(Val{false}))
    end
    # The local name of the chunk target avoids the names of the arguments and helpers.
    plain = :(
        function (out, x)
            out
        end
    )
    @test MTKB._chunk_target_name(:((out, x)), [plain]) === :__mtk_chunk_target
    taken = :(
        function (out, x)
            __mtk_chunk_target = x
            __mtk_chunk_target_1 = x
            out
        end
    )
    @test MTKB._chunk_target_name(:((out, x)), [taken]) === :__mtk_chunk_target_2
    @test MTKB._chunk_target_name(:((__mtk_chunk_target, x)), Expr[]) ===
        :__mtk_chunk_target_1
end

@testset "an undefined output that shares memory with the inputs" begin
    # Nonoverlapping views of one `Vector{BigFloat}`: the output view is undefined and the
    # state view after it is assigned. The proof compares their common parent, so the helpers
    # stage the output, which must neither read its undefined elements nor define
    # those that no helper writes.
    nbig = 3
    ring = ring_system(nbig; name = :bigfloat_ring)
    ring_rhss = Any[eq.rhs for eq in equations(ring)]
    # An exact zero, which `skipzeros` leaves unwritten (as a symbolic constant, since raw
    # numbers among the outputs are not split into helpers).
    push!(ring_rhss, MTKB.Symbolics.SConst(0))
    nout = length(ring_rhss)
    ps = MTKB.MTKParameters(ring, [only(parameters(ring)) => 0.7])
    ustate = BigFloat[0.1, 0.2, 0.3]
    codegen(skipzeros) = MTKB.Symbolics.CodegenFunctionOptions(; skipzeros)
    reference = Vector{BigFloat}(undef, nout)
    run_expr(
        build_rhs(ring, ring_rhss; chunk_size = 0, codegen_function_options = codegen(true))[2],
        reference, ustate, ps, 0.0
    )
    @test !isassigned(reference, nout)
    for chunk_sharing in (:recompute, :scratch), skipzeros in (false, true)
        ex = build_rhs(
            ring, ring_rhss;
            chunk_size = 1, chunk_sharing, codegen_function_options = codegen(skipzeros)
        )[2]
        if chunk_sharing === :scratch
            @test MTKB._is_scratch_constructor(ex)
        else
            @test count_helpers(ex) > 1
        end
        f = MTKB.eval_or_rgf(ex)
        buf = Vector{BigFloat}(undef, nout + nbig)
        buf[(nout + 1):end] .= ustate
        out = view(buf, 1:nout)
        state = view(buf, (nout + 1):(nout + nbig))
        @test !MTKB._chunk_inputs_disjoint((out,), (state, ps, 0.0))
        @test Base.invokelatest(f, out, state, ps, 0.0) === out
        @test out[1:nbig] == reference[1:nbig]
        @test isassigned(out, nout) == !skipzeros
        skipzeros || @test iszero(out[nout])
        @test buf[(nout + 1):end] == ustate
    end
    # Staging never reads even the assigned elements, and commits only defined writes.
    partial = Vector{BigFloat}(undef, 4)
    partial[2] = 2
    copied = MTKB._same_type_similar(view(partial, 1:3))
    @test typeof(copied) === typeof(view(partial, 1:3))
    @test all(i -> !isassigned(copied, i), 1:3)
    copied[2] = 2
    copied[3] = 3
    dest = Vector{BigFloat}(undef, 3)
    @test MTKB._copy_back!(dest, copied, 3, Int[]) === dest
    @test !isassigned(dest, 1) && dest[2] == 2 && dest[3] == 3
end

@testset "scratch chunks keep the last write to a repeated output element" begin
    # Scratch helpers group the writes by the helper that computes each value. An output
    # view that maps several positions to one element is staged and stored in output order,
    # so the last position wins, as in the unchunked function.
    @variables x(t)[1:3]
    rsys = mtkcompile(
        System(
            [D(x[1]) ~ sin(x[1]), D(x[2]) ~ cos(x[2]), D(x[3]) ~ x[3] * cos(x[1])], t;
            name = :repeated_slot
        )
    )
    rp = MTKB.MTKParameters(rsys, Dict())
    ustate = [0.5, 0.2, 0.3]
    pattern = similar(MTKB.W_sparsity(rsys), Float64)
    nvals = nnz(pattern)
    reference = copy(pattern)
    MTKB.generate_jacobian(rsys; sparse = true, expression = Val{false}, chunk_size = 0)[2](
        reference, ustate, rp, 0.0
    )
    @test nvals == 4 && nonzeros(reference)[end] == cos(0.5)
    for chunk_sharing in (:recompute, :scratch)
        f = MTKB.generate_jacobian(
            rsys; sparse = true, expression = Val{false}, chunk_size = 1, chunk_sharing
        )[2]
        if chunk_sharing === :scratch
            @test f isa MTKB._ScratchJacobian && length(f.f.helpers) > 1
        end
        backing = [NaN]
        repeated = (; nzval = view(backing, fill(1, nvals)))
        @test f(repeated, ustate, rp, 0.0) === repeated
        @test backing[1] == cos(0.5)
        # Distinct positions through an index vector are stored as usual.
        backing = fill(NaN, nvals + 1)
        reversed = (; nzval = view(backing, collect(nvals:-1:1)))
        @test f(reversed, ustate, rp, 0.0) === reversed
        @test reversed.nzval == nonzeros(reference) && isnan(backing[end])
    end

    # A skipped zero writes nothing, so the last written position that shares the element
    # wins, and an element only skipped positions map to keeps its value.
    rhss = Any[sin(x[1]), cos(x[2]), x[3] * cos(x[1]), MTKB.Symbolics.SConst(0)]
    rhss = map(MTKB.Symbolics.unwrap, rhss)
    codegen = MTKB.Symbolics.CodegenFunctionOptions(; skipzeros = true)
    unchunked = MTKB.eval_or_rgf(
        build_rhs(rsys, rhss; chunk_size = 0, codegen_function_options = codegen)[2]
    )
    scratch = build_rhs(
        rsys, rhss; chunk_size = 1, chunk_sharing = :scratch, codegen_function_options = codegen
    )[2]
    @test MTKB._is_scratch_constructor(scratch)
    scratch = MTKB.eval_or_rgf(scratch)
    @test scratch.skipped == [4]
    for indices in ([1, 1, 1, 1], [1, 2, 2, 1], [2, 2, 2, 1])
        expected = [-1.0, -2.0]
        Base.invokelatest(unchunked, view(expected, indices), ustate, rp, 0.0)
        actual = [-1.0, -2.0]
        Base.invokelatest(scratch, view(actual, indices), ustate, rp, 0.0)
        @test actual == expected
    end

    # Which outputs are written directly, and how the others are staged.
    @test MTKB._has_distinct_slots(typeof(zeros(3)))
    @test MTKB._has_distinct_slots(typeof(view(zeros(3, 3), 2, 1:2:3)))
    @test MTKB._has_distinct_slots(typeof(view(view(zeros(4), 2:4), :)))
    @test !MTKB._has_distinct_slots(typeof(view(zeros(3), [1, 1])))
    @test !MTKB._has_distinct_slots(typeof(view(zeros(3), CartesianIndex.(1:2))))
    staged = MTKB._staging_buffer(view(zeros(3), [3, 3, 1]))
    @test typeof(staged) === typeof(view(zeros(3), [3, 3, 1])) && parent(staged) isa Vector
    @test length(parent(staged)) == 3 && staged.indices[1] == 1:3
    @test MTKB._staging_buffer(view(zeros(3), CartesianIndex.(1:2))) isa Vector{Float64}
    dest = [0.0, 0.0]
    @test MTKB._commit_outputs!(view(dest, [1, 2, 1]), [1.0, 2.0, 3.0], 3, [3]) == [1.0, 2.0, 1.0]
    @test dest == [1.0, 2.0]
    @test MTKB._commit_outputs!(view(dest, [1, 2, 1]), [4.0, 5.0, 6.0], 3, Int[]) == [6.0, 5.0, 6.0]
end

# A forcing coefficient given as a callable parameter and as a registered function, each
# counting its calls.
mutable struct CountedForcing
    calls::Int
end
function (f::CountedForcing)(x)
    f.calls += 1
    return sin(x) + 2
end
const REGISTERED_FORCING_CALLS = Ref(0)
function registered_forcing(x)
    REGISTERED_FORCING_CALLS[] += 1
    return cos(x) + 2
end
@register_symbolic registered_forcing(x)
# A forcing whose numeric method is a method of the Julia function `Base.atan` on a number
# type of the user, counting its calls. As a `Number`, it takes the symbolic `atan` of Julia
# numbers, so no method of `atan` on symbolic arguments is added for the tests that follow.
struct SampledForcing <: Number
    calls::Base.RefValue{Int}
end
SampledForcing(p::SampledForcing) = p
function Base.atan(p::SampledForcing, x::Real)
    p.calls[] += 1
    return 2 + sum(sin(i * x) / i^2 for i in 1:16)
end

@testset "automatic recompute chunking does not repeat a shared opaque call" begin
    # Every equation of the ring reads one forcing coefficient. Splitting the Jacobian into
    # helpers would evaluate it once per helper, so automatic mode leaves it whole; the
    # arithmetic ring of the same size is still split ("automatically chunked sparse Jacobian
    # with inputs aliasing the stored values").
    nring = 1500
    @variables x(t)[1:nring]
    @parameters k (forcing::CountedForcing)(..) sampled::SampledForcing [tunable = false]
    ustate = [0.2 * sin(i) for i in 1:nring]
    for kind in (:callable, :registered, :base_method)
        c = kind === :callable ? forcing(t) :
            kind === :registered ? registered_forcing(t) : atan(sampled, t)
        eqs = [
            D(x[i]) ~ k * c * (x[mod1(i + 1, nring)] - 2x[i] + x[mod1(i - 1, nring)])^2 /
                (1 + x[i]^2)
                for i in 1:nring
        ]
        fsys = mtkcompile(System(eqs, t; name = :forced_ring))
        counted = CountedForcing(0)
        samples = SampledForcing(Ref(0))
        named(name) = only(filter(p -> MTKB.getname(p) === name, parameters(fsys)))
        ps = MTKB.MTKParameters(
            fsys, kind === :callable ? [named(:k) => 0.7, named(:forcing) => counted] :
                kind === :registered ? [named(:k) => 0.7] :
                [named(:k) => 0.7, named(:sampled) => samples]
        )
        ncalls() = kind === :callable ? counted.calls :
            kind === :registered ? REGISTERED_FORCING_CALLS[] : samples.calls[]
        pattern = similar(MTKB.W_sparsity(fsys), Float64)
        reference = copy(pattern)
        MTKB.generate_jacobian(fsys; sparse = true, expression = Val{false}, chunk_size = 0)[2](
            reference, ustate, ps, 0.3
        )
        @test all(isfinite, nonzeros(reference))
        auto = (; sparse = true, chunk_size = -1)
        ex = MTKB.generate_jacobian(fsys; expression = Val{true}, auto...)[2]
        @test count_helpers_nested(ex) == 0
        f = MTKB.generate_jacobian(fsys; expression = Val{false}, auto...)[2]
        J = copy(pattern)
        f(J, ustate, ps, 0.3)
        before = ncalls()
        f(J, ustate, ps, 0.3)
        @test ncalls() - before == 1
        @test nonzeros(J) == nonzeros(reference)
        # Optimization rules do not lift the check.
        ex = MTKB.generate_jacobian(fsys; expression = Val{true}, optimize = [INERT_RULE], auto...)[2]
        @test count_helpers_nested(ex) == 0
        f = MTKB.generate_jacobian(fsys; expression = Val{false}, optimize = [INERT_RULE], auto...)[2]
        f(J, ustate, ps, 0.3)
        before = ncalls()
        f(J, ustate, ps, 0.3)
        @test ncalls() - before == 1
        @test nonzeros(J) == nonzeros(reference)
        # An explicit chunk size still splits it, recomputing the coefficient in each helper.
        # Scratch sharing evaluates it once: a real coefficient is shared through scratch,
        # while one of the user's number type cannot be, so automatic scratch chunking also
        # leaves the Jacobian whole.
        f = MTKB.generate_jacobian(fsys; sparse = true, expression = Val{false}, chunk_size = 2000)[2]
        f(J, ustate, ps, 0.3)
        before = ncalls()
        f(J, ustate, ps, 0.3)
        @test ncalls() - before > 1
        @test nonzeros(J) == nonzeros(reference)
        f = MTKB.generate_jacobian(
            fsys; expression = Val{false}, chunk_sharing = :scratch, auto...
        )[2]
        @test (f isa MTKB._ScratchJacobian && length(f.f.helpers) > 1) == (kind !== :base_method)
        f(J, ustate, ps, 0.3)
        before = ncalls()
        f(J, ustate, ps, 0.3)
        @test ncalls() - before == 1
        @test nonzeros(J) == nonzeros(reference)
    end

    # Which calls are opaque: any call but one of a pure scalar function on numbers of Julia's
    # own types, so callable parameters, registered functions and Julia functions on a type
    # of the user, but not Julia math or the dependent variables of the system.
    @variables z(t)
    @test MTKB._is_opaque_call(MTKB.unwrap(forcing(t)))
    @test MTKB._is_opaque_call(MTKB.unwrap(registered_forcing(t)))
    @test MTKB._is_opaque_call(MTKB.unwrap(atan(sampled, t)))
    @test !MTKB._is_opaque_call(MTKB.unwrap(atan(z, 2.0)))
    @test !MTKB._is_opaque_call(MTKB.unwrap(sin(z) * z))
    @test !MTKB._is_opaque_call(MTKB.unwrap(exp(z)))
    @test !MTKB._is_opaque_call(MTKB.unwrap(z))
    @test !MTKB._is_opaque_call(MTKB.unwrap(x[1]))
    @test MTKB._is_known_numeric_type(Float64) && MTKB._is_known_numeric_type(Real)
    @test MTKB._is_known_numeric_type(Vector{Real}) && MTKB._is_known_numeric_type(Union{Int, Bool})
    @test !MTKB._is_known_numeric_type(SampledForcing) && !MTKB._is_known_numeric_type(Any)

    # An ordinary model mixing arithmetic, elementary, comparison and indexing calls on its
    # states and on numeric and integer array parameters has no opaque call, so its large
    # sparse Jacobian is still split automatically.
    @variables y(t)[1:nring]
    @parameters kk w[1:3] [tunable = false] idx[1:2]::Int
    mixed = [
        D(y[i]) ~ kk * w[1] * idx[1] * exp(-y[i]) * sqrt(abs(y[i]) + 1) *
            ifelse(y[i] > 0, sin(y[mod1(i + 1, nring)]), log(1 + y[i]^2)) +
            max(y[i], 0) - tanh(y[mod1(i - 1, nring)]) + hypot(y[i], kk) + cbrt(y[i])
            for i in 1:nring
    ]
    msys = mtkcompile(System(mixed, t; name = :mixed_ring))
    seen = Base.IdSet{Any}()
    function has_opaque(e)
        e in seen && return false
        push!(seen, e)
        MTKB._is_opaque_call(e) && return true
        return MTKB.iscall(e) && any(has_opaque, MTKB.arguments(e))
    end
    vals = map(MTKB.unwrap, nonzeros(MTKB.calculate_jacobian(msys; sparse = true)))
    @test !any(has_opaque, vals)
    @test !any(has_opaque, [MTKB.unwrap(eq.rhs) for eq in equations(msys)])
    ex = MTKB.generate_jacobian(msys; sparse = true, expression = Val{true}, chunk_size = -1)[2]
    @test count_helpers_nested(ex) > 1
end

@testset "copied chunk outputs keep the last write over skipped zeros" begin
    # The sparse pattern of the Jacobian holds the diagonal, whose entries are zeros that
    # `skipzeros` does not write, the last one last. All stored values map to one element next to
    # the state in one array, so recompute chunks write a copy of the stored values. Storing
    # it back must not let the unwritten last position overwrite the last written value.
    @variables x(t)[1:3]
    ssys = mtkcompile(System([D(x[i]) ~ sin(x[mod1(i + 1, 3)]) for i in 1:3], t; name = :sinring))
    sp = MTKB.MTKParameters(ssys, Dict())
    pattern = similar(MTKB.W_sparsity(ssys), Float64)
    ustate = [0.5, 0.2, 0.3]
    nvals = nnz(pattern)
    @test nvals == 6
    reference = copy(pattern)
    fill!(nonzeros(reference), 0.0)
    MTKB.generate_jacobian(
        ssys; sparse = true, expression = Val{false}, chunk_size = 0, skipzeros = true,
        checkbounds = false
    )[2](reference, ustate, sp, 0.0)
    # The diagonal zeros are positions 1, 4 and 6.
    @test nonzeros(reference) == [0.0, cos(0.5), cos(0.2), 0.0, cos(0.3), 0.0]
    for chunk_sharing in (:recompute, :scratch), shared in (true, false)
        f = MTKB.generate_jacobian(
            ssys; sparse = true, expression = Val{false}, chunk_size = 1, chunk_sharing,
            skipzeros = true, checkbounds = false
        )[2]
        backing = [-1.0; ustate]
        dest = (; nzval = view(backing, fill(1, nvals)))
        u = shared ? view(backing, 2:4) : copy(ustate)
        @test !shared || !MTKB._chunk_inputs_disjoint((dest.nzval,), (u, sp, 0.0))
        @test f(dest, u, sp, 0.0) === dest
        @test backing[1] == cos(0.3)
        # Distinct positions keep the unwritten zero positions as they were.
        backing = fill(-1.0, nvals)
        dest = (; nzval = view(backing, collect(1:nvals)))
        @test f(dest, copy(ustate), sp, 0.0) === dest
        @test backing[[2, 3, 5]] == nonzeros(reference)[[2, 3, 5]]
        @test backing[[1, 4, 6]] == [-1.0, -1.0, -1.0]
    end
    ex = MTKB.generate_jacobian(
        ssys; sparse = true, expression = Val{true}, chunk_size = 1, skipzeros = true,
        checkbounds = false
    )[2]
    copybacks = Any[]
    walk(e) = e isa Expr && (
        Meta.isexpr(e, :call) && e.args[1] == GlobalRef(MTKB, :_copy_back!) ?
            push!(copybacks, e) : foreach(walk, e.args)
    )
    walk(ex)
    @test length(copybacks) == 1 && only(copybacks).args[end] == [1, 4, 6]

    # The copy back skips the given positions, in order, and leaves undefined ones undefined.
    out = [0.0, 0.0]
    @test MTKB._copy_back!(view(out, [1, 2, 1]), [1.0, 2.0, 3.0], 3, [3]) == [1.0, 2.0, 1.0]
    @test out == [1.0, 2.0]
    @test MTKB._copy_back!(view(out, [1, 2, 1]), [4.0, 5.0, 6.0], 3, Int[]) == [6.0, 5.0, 6.0]
    big = Vector{BigFloat}(undef, 3)
    staged = Vector{BigFloat}(undef, 3)
    staged[1] = 1
    staged[3] = 3
    MTKB._copy_back!(big, staged, 3, [3])
    @test big[1] == 1 && !isassigned(big, 2) && !isassigned(big, 3)
end

@testset "automatic right-hand side chunking still splits around a shared registered call" begin
    # Only the automatically chunked sparse Jacobian, which falls back to its whole
    # evaluator, leaves a function with a shared opaque call whole. A large right-hand side
    # is split as before, with each helper evaluating the shared call, so that it does not
    # compile as one very large function.
    nbig = 3000
    @variables x(t)[1:nbig]
    @parameters k
    eqs = [
        D(x[i]) ~ k * registered_forcing(t) *
            (x[mod1(i + 1, nbig)] - 2x[i] + x[mod1(i - 1, nbig)])^2 / (1 + x[i]^2)
            for i in 1:nbig
    ]
    bigsys = mtkcompile(System(eqs, t; name = :forced_bigring))
    big_rhss = [eq.rhs for eq in equations(bigsys)]
    ir = MTKB.SU.subset_ir(MTKB.get_irstructure(bigsys), big_rhss)
    @test MTKB._chunk_ranges(ir, big_rhss, -1) !== nothing
    @test MTKB._chunk_ranges(ir, big_rhss, -1; opaque_calls_once = true) === nothing
    expr_oop, expr_iip = MTKB.generate_rhs(bigsys, MTKB.GeneratedFunctionOptions(; expression = Val{true}))
    @test expect_chunked(expr_iip)
    pbig = MTKB.MTKParameters(bigsys, [only(parameters(bigsys)) => 0.7])
    ubig = [0.2 * sin(i) for i in 1:nbig]
    expected = zeros(nbig)
    run_expr(build_rhs(bigsys, big_rhss)[2], expected, ubig, pbig, 0.3)
    du = zeros(nbig)
    run_expr(expr_iip, du, ubig, pbig, 0.3)
    @test du == expected
end

@testset "caller scratch whose positions share an element is not written directly" begin
    # Every Jacobian value is exp(s) + cos(s) or exp(s) - cos(s), with s the sum of the
    # states, so the helpers share exp(s) and cos(s) through scratch.
    nrep = 6
    @variables z(t)[1:nrep]
    total = sum(z[i] for i in 1:nrep)
    eqs = [D(z[i]) ~ isodd(i) ? exp(total) + sin(total) : exp(total) - sin(total) for i in 1:nrep]
    model = mtkcompile(System(eqs, t; name = :repeated_scratch))
    # Sums of these states are exact, so the analytic values below are exact too.
    state = [0.03125, 0.0625, 0.125, 0.25, 0.015625, 0.5]
    params = MTKB.MTKParameters(model, [])
    f = MTKB.generate_jacobian(
        model; sparse = true, chunk_size = 2, chunk_sharing = :scratch,
        expression = Val{false}
    )[2]
    @test f isa MTKB._ScratchJacobian
    @test length(f.f.helpers) > 1
    nslots = MTKB.scratch_length(f)
    @test nslots > 1
    whole = MTKB.generate_jacobian(model; sparse = true, chunk_size = 0, expression = Val{false})[2]
    expected = similar(MTKB.W_sparsity(model), Float64)
    whole(expected, state, params, 0.0)
    s = sum(state)
    rows = [findfirst(i -> isequal(unknowns(model)[r], z[i]), 1:nrep) for r in 1:nrep]
    analytic = [isodd(rows[r]) ? exp(s) + cos(s) : exp(s) - cos(s) for r in 1:nrep, c in 1:nrep]
    @test Matrix(expected) == analytic
    plain = similar(expected)
    @test f(plain, Vector{Float64}(undef, nslots), state, params, 0.0) === plain
    @test nonzeros(plain) == nonzeros(expected)
    # All positions of this scratch are the same element.
    repeated = view(zeros(1), ones(Int, nslots))
    actual = similar(expected)
    @test f(actual, repeated, state, params, 0.0) === actual
    @test nonzeros(actual) == nonzeros(plain)
    @test Matrix(actual) == analytic
    @test parent(repeated) == [0.0]
end

@testset "automatically chunked sparse Jacobian with optimize rules" begin
    # Rules are applied to the whole sparse matrix, as in the unchunked and out-of-place
    # functions, and its optimized stored values are then split. One rule doubles the matrix;
    # the other, like rules for array expressions on a scalarized Jacobian, matches nothing.
    nbig = 1500
    bigsys = ring_system(nbig; name = :optimized_ring)
    pbig = MTKB.MTKParameters(bigsys, [only(parameters(bigsys)) => 0.7])
    ustate = [0.2 * sin(i) for i in 1:nbig]
    pattern = similar(MTKB.W_sparsity(bigsys), Float64)
    detect(ir, expr) = expr isa SparseMatrixCSC ? true : nothing
    function double(ir, expr, _)
        vals = Any[2 * v for v in nonzeros(expr)]
        return ir, SparseMatrixCSC(size(expr)..., copy(expr.colptr), copy(rowvals(expr)), vals)
    end
    doubling = MTKB.SU.Code.OptimizationRule("double_sparse", detect, double, 0)
    inert = MTKB.SU.Code.OptimizationRule("inert", (ir, expr) -> nothing, double, 0)
    plain_oop, plain_iip = MTKB.generate_jacobian(
        bigsys; sparse = true, expression = Val{false}, chunk_size = 0
    )
    reference = copy(pattern)
    plain_iip(reference, ustate, pbig, 0.0)
    dual_state = [MTKB.ForwardDiff.Dual(v, 1.0) for v in ustate]
    dual_reference = similar(MTKB.W_sparsity(bigsys), eltype(dual_state))
    plain_iip(dual_reference, dual_state, pbig, 0.0)
    for (rule, factor) in ((doubling, 2), (inert, 1))
        expected = nonzeros(reference) .* factor
        # Opt-in only: by default the Jacobian is left whole.
        whole = MTKB.generate_jacobian(
            bigsys; sparse = true, expression = Val{true}, optimize = [rule]
        )[2]
        @test count_helpers_nested(whole) == 0
        auto = (; sparse = true, chunk_size = -1, optimize = [rule])
        ex = MTKB.generate_jacobian(bigsys; expression = Val{true}, auto...)[2]
        @test count_helpers_nested(ex) > 1
        oop, iip = MTKB.generate_jacobian(bigsys; expression = Val{false}, auto...)
        J = copy(pattern)
        fill!(nonzeros(J), NaN)
        @test iip(J, ustate, pbig, 0.0) === J
        @test nonzeros(J) == expected
        @test rowvals(J) == rowvals(reference) && J.colptr == reference.colptr
        @test nonzeros(oop(ustate, pbig, 0.0)) == expected
        Jd = similar(MTKB.W_sparsity(bigsys), eltype(dual_state))
        @test iip(Jd, dual_state, pbig, 0.0) === Jd
        @test nonzeros(Jd) == nonzeros(dual_reference) .* factor
        # A state that is a view of the stored values gives the same result.
        overlapping = copy(pattern)
        fill!(nonzeros(overlapping), 0.0)
        state = view(nonzeros(overlapping), 1:nbig)
        state .= ustate
        @test iip(overlapping, state, pbig, 0.0) === overlapping
        @test nonzeros(overlapping) == expected
        f = MTKB.generate_jacobian(
            bigsys; expression = Val{false}, chunk_sharing = :scratch, auto...
        )[2]
        @test f isa MTKB._ScratchJacobian && length(f.f.helpers) > 1
        J = copy(pattern)
        @test f(J, ustate, pbig, 0.0) === J
        @test nonzeros(J) == expected
    end

    # Rules that change the sparsity pattern, or give values that are not symbolic, leave the
    # Jacobian whole: it is the unsplit function with the rule, whatever the chunk size.
    dropping = sparse_rule("drop_first", drop_first)
    numeric = sparse_rule("numbered", map_stored((i, v) -> Float64(i)))
    for rule in (dropping, numeric)
        unsplit_expr = MTKB.generate_jacobian(
            bigsys; sparse = true, expression = Val{true}, chunk_size = 0, optimize = [rule]
        )[2]
        unsplit_oop, unsplit = MTKB.generate_jacobian(
            bigsys; sparse = true, expression = Val{false}, chunk_size = 0, optimize = [rule]
        )
        rule_pattern = unsplit_oop(ustate, pbig, 0.0)
        @test nnz(rule_pattern) == nnz(pattern) - (rule === dropping)
        Jref = copy(rule_pattern)
        fill!(nonzeros(Jref), NaN)
        unsplit(Jref, ustate, pbig, 0.0)
        for chunk_size in (-1, 2)
            kwargs = (; sparse = true, chunk_size, optimize = [rule])
            ex = MTKB.generate_jacobian(bigsys; expression = Val{true}, kwargs...)[2]
            @test count_helpers_nested(ex) == 0
            @test expr_isequal(ex, unsplit_expr)
            f = MTKB.generate_jacobian(bigsys; expression = Val{false}, kwargs...)[2]
            J = copy(rule_pattern)
            fill!(nonzeros(J), NaN)
            @test f(J, ustate, pbig, 0.0) === J
            @test isequal(nonzeros(J), nonzeros(Jref))
        end
    end
end
@testset "chunk staging reads only generated output positions" begin
    @variables z(t)[1:3]
    small = mtkcompile(System([D(z[i]) ~ z[i] + 10i for i in 1:3], t; name = :staging))
    args = Any[MTKB.flat_unknowns(small), t]
    expr = [eq.rhs for eq in equations(small)]
    codegen = MTKB.Symbolics.CodegenFunctionOptions(; checkbounds = true)
    build(chunk_size, chunk_sharing, values = expr; skipzeros = false) =
        MTKB.eval_or_rgf(
        MTKB.build_function_wrapper(
            small, values, args, MTKB.BuildFunctionWrapperOptions(;
                chunk_size, chunk_sharing, u_arg = 1, n_param_buffers = 0,
                wrap_mtkparameters = false,
                codegen_function_options = MTKB.setproperties(codegen, (; skipzeros))
            )
        )[2]
    )
    whole = build(0, :recompute)
    for sharing in (:recompute, :scratch)
        f = build(1, sharing)
        for wrap in (transpose, x -> PermutedDimsArray(x, (2, 1)))
            out = wrap(Matrix{BigFloat}(undef, 3, 1))
            reference = wrap(Matrix{BigFloat}(undef, 3, 1))
            state = BigFloat[4, 5, 6]
            @test whole(reference, state, 0.0) === reference
            @test f(out, state, 0.0) === out
            assigned = all(i -> isassigned(out, i), eachindex(out))
            @test assigned
            if assigned
                @test vec(out) == vec(reference) == [14, 25, 36]
            end
            @test state == [4, 5, 6]
        end
        for T in (Float64, BigFloat)
            workspace = T[1, 2, 3, 4, 5, 6]
            reference = copy(workspace)
            out = view(workspace, [1, 2, 3, 1])
            @test whole(view(reference, [1, 2, 3, 1]), view(reference, 4:6), 0.0) isa AbstractVector
            @test f(out, view(workspace, 4:6), 0.0) === out
            @test workspace == reference == [14, 25, 36, 4, 5, 6]
        end
        out = OffsetArray(fill(BigFloat(-1), 5), -1:3)
        reference = copy(out)
        state = BigFloat[4, 5, 6]
        whole(reference, state, 0.0)
        @test f(out, state, 0.0) === out
        @test out == reference
        @test out[1:3] == [14, 25, 36]
        @test out[-1] == out[0] == -1
        workspaces = [BigFloat[1, 2, 3, 4, 5, 6] for _ in 1:4]
        Threads.@threads for workspace in workspaces
            f(view(workspace, [1, 2, 3, 1]), view(workspace, 4:6), 0.0)
        end
        @test all(==([14, 25, 36, 4, 5, 6]), workspaces)
        values = copy(expr)
        values[2] = MTKB.Symbolics.SConst(0)
        fskip = build(1, sharing, values; skipzeros = true)
        wholeskip = build(0, sharing, values; skipzeros = true)
        for initialized in (false, true)
            workspace = Vector{BigFloat}(undef, 7)
            workspace[1:3] .= [1, 2, 3]
            initialized && (workspace[4] = 99)
            workspace[5:7] .= [4, 5, 6]
            out, state = view(workspace, 1:4), view(workspace, 5:7)
            reference = BigFloat[1, 2, 3, 99]
            wholeskip(reference, copy(state), 0.0)
            @test fskip(out, state, 0.0) === out
            @test out[1:3] == reference[1:3] == [14, 2, 36]
            @test isassigned(out, 4) == initialized
            initialized && @test out[4] == reference[4] == 99
            @test state == [4, 5, 6]
        end
    end
end

@testset "sparse chunk staging commits only stored values" begin
    @variables z(t)[1:3]
    small = mtkcompile(System([D(z[i]) ~ z[i]^2 for i in 1:3], t; name = :stored_prefix))
    p = MTKB.MTKParameters(small, [])
    whole = MTKB.generate_jacobian(
        small; sparse = true, expression = Val{false}, chunk_size = 0, checkbounds = false
    )[2]
    for chunk_sharing in (:recompute, :scratch)
        f = MTKB.generate_jacobian(
            small; sparse = true, expression = Val{false}, chunk_size = 1,
            chunk_sharing, checkbounds = false
        )[2]
        for repeated in (false, true)
            workspace = BigFloat[1, 2, 3, 4, 5, 6]
            reference = copy(workspace)
            indices = repeated ? [1, 2, 3, 1] : [1, 2, 3, 4]
            out = (; nzval = view(workspace, indices))
            whole((; nzval = view(reference, indices)), view(reference, 4:6), p, 0.0)
            @test f(out, view(workspace, 4:6), p, 0.0) === out
            @test workspace == reference == [8, 10, 12, 4, 5, 6]
        end
    end
end

@testset "chunk copy-back checks the generated extent before writing" begin
    for T in (Float64, BigFloat), skipped in (Int[], [2])
        out = T[-1, -1]
        @test_throws BoundsError MTKB._copy_back!(out, T[14, 25, 36], 3, skipped)
        @test out == [-1, -1]
        out = T[-1, -1, -1]
        @test_throws BoundsError MTKB._copy_back!(out, T[14, 25], 3, skipped)
        @test out == [-1, -1, -1]
    end
end
