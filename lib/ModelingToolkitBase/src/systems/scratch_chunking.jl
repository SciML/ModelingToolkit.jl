"""
    _ScratchChunkedFunction{N}(helpers, type_probe, scratch_length, skipped = Int[])

In-place generated function with `N` input arguments and shared scalar scratch storage.
Call as `f(out, args...)` to allocate scratch, or `f(out, scratch, args...)` to reuse it.
The result equals that of the unchunked function for any arguments whose memory is
reachable through their fields, even if the inputs, output and scratch share memory. If they
provably do not (see `_chunk_inputs_disjoint`), the helpers write `out` and `scratch`
directly; otherwise they write a staging buffer of the shape of `out` (of its type where
possible) and fresh scratch (unless `f` allocated the scratch itself), and `out` is stored
after every input has been read. An `out` that is not an `Array` or a `SubArray` of one
always takes the staging path, as do inputs with `#undef` array elements or too large to
walk within the budget of `_chunk_inputs_disjoint`. So does an `out` whose type does not
prove that its positions are distinct elements, such as a view whose index vector repeats
an element: the helpers write in the order of the helpers rather than of the outputs, so
the staged positions are stored into `out` in output order, and the last of several
positions that share an element wins, as in the unchunked function. Positions that no
helper writes (zeros skipped by `skipzeros`) are left as they are. Global state, raw addresses held as integers or wrapped by
`unsafe_wrap`, and separate `mmap` views of the same file are not covered. Scratch must have at least
`scratch_length(f)` elements and the element type inferred from the inputs and generated
computation, independently of `eltype(out)`. Caller scratch is used only if its type proves
that its positions are distinct elements, as for `out` (an `Array`, or a view of one by
integers and ranges); otherwise, as for a view whose index vector repeats an element, it is
left untouched and the call allocates scratch of its own. The inference-only `type_probe` is never called.
Homogeneous computations use their concrete scalar type. Mixed computations use a small
union of isbits scalar types, or `Any` when inference cannot provide such a union. Values
retain their exact types across helpers, including the signs of Dual partials.

Explicit scratch arguments are supported on this callable directly; they are not supported
through `GeneratedFunctionWrapper`.
"""
struct _ScratchChunkedFunction{N, F, P}
    helpers::F
    type_probe::P
    scratch_length::Int
    # The output positions, in increasing order, that no helper writes (zeros skipped by
    # `skipzeros`).
    skipped::Vector{Int}
end

function _ScratchChunkedFunction{N}(
        helpers::F, type_probe::P, scratch_length::Int, skipped::Vector{Int} = Int[]
    ) where {N, F, P}
    return _ScratchChunkedFunction{N, F, P}(helpers, type_probe, scratch_length, skipped)
end

"""
    scratch_length(f)

Return the minimum number of elements required by a generated scratch callable or its
sparse-Jacobian adapter. For a `GeneratedFunctionWrapper`, use `scratch_length(f.f_iip)`
and call `f.f_iip(out, scratch, args...)` directly; its wrapper accepts no scratch argument.
The scratch element type depends on the input arguments and computation, rather than the
output element type; the allocating call `f(out, args...)` selects it automatically.
"""
scratch_length(f::_ScratchChunkedFunction) = f.scratch_length

Base.@assume_effects :foldable function _scratch_union_members(T)
    if T isa Union
        n = _scratch_union_members(T.a)
        n > 4 && return n
        return n + _scratch_union_members(T.b)
    end
    return isconcretetype(T) && isbitstype(T) && T <: Real ? 1 : 5
end

Base.@assume_effects :foldable function _scratch_storage_type(T)
    isconcretetype(T) && T <: Real && return T
    return _scratch_union_members(T) <= 4 ? T : Any
end

function _scratch_eltype(f::_ScratchChunkedFunction, args::Vararg{Any, N}) where {N}
    # Infer the exported value types without executing the arithmetic a second time.
    # The selector merges their exact types without promotion.
    T = Base.promote_op(f.type_probe, Int, map(typeof, args)...)
    # Fold this decision without allocating a vector of union members at runtime.
    return _scratch_storage_type(T)
end

@generated function _call_scratch_helpers(helpers::F, out, scratch, args...) where {F <: Tuple}
    body = Expr(:block)
    for i in 1:fieldcount(F)
        call = Expr(:call, Expr(:call, getfield, :helpers, i), :out, :scratch)
        for j in 1:length(args)
            push!(call.args, Expr(:ref, :args, j))
        end
        push!(body.args, call)
    end
    push!(body.args, :out)
    return body
end

# Helpers write `out` and `scratch` before later helpers read the inputs. Like the recompute
# chunks (`_call_chunks`), they write the caller's buffers directly only if the inputs
# provably share no memory with them (`_chunk_inputs_disjoint`); otherwise they write fresh
# buffers and `out` is stored at the end, after every input has been read. Scratch that the
# callable allocated itself (`owned`) cannot alias anything, so it is neither checked nor
# replaced.
#
# The helpers also group the writes by the helper that computes each value, which reorders
# them. That is harmless only if the output positions are distinct elements, so the helpers
# write `out` directly only if its type proves that (`_has_distinct_slots`): an `Array`, or a
# view of one by integers and ranges. Another output, such as a view whose index vector
# repeats an element, is staged (`_staging_buffer`), and the written positions are then
# stored into `out` in increasing order (`_commit_outputs!`), so that, as in the unchunked
# function, the last position that shares an element wins.
function _run_scratch_chunks(
        helpers::Tuple, out, scratch, owned::Bool, skipped::Vector{Int},
        args::Vararg{Any, N}
    ) where {N}
    known = _has_storage_root(typeof(out))
    disjoint = known && (
        owned ? _chunk_inputs_disjoint((out,), args) :
            _chunk_inputs_disjoint((out, scratch), args)
    )
    if disjoint && _has_distinct_slots(typeof(out))
        _call_scratch_helpers(helpers, out, scratch, args...)
    else
        target = _staging_buffer(out)
        fresh = owned || disjoint ? scratch : similar(scratch)
        _call_scratch_helpers(helpers, target, fresh, args...)
        _commit_outputs!(out, target, skipped)
    end
    return out
end

# Whether distinct indices of an output of this type are distinct elements.
_has_distinct_slots(::Type{<:Array}) = true
function _has_distinct_slots(::Type{<:SubArray{T, N, P, I}}) where {T, N, P, I}
    return _has_distinct_slots(P) && all(_distinct_index_type, fieldtypes(I))
end
_has_distinct_slots(::Type) = false
_distinct_index_type(::Type{<:Union{Integer, AbstractUnitRange, StepRange, Base.Slice}}) = true
_distinct_index_type(::Type) = false

# A buffer of the shape of `out` whose positions are distinct elements, for the helpers to
# write instead of `out`. It is not initialized: only the positions the helpers write are
# read back. A view is staged in a view of its type into a new compact parent if its index
# types allow it (`_compact_view`), so the helpers are compiled for the type of `out`;
# otherwise in a `Vector`.
function _staging_buffer(out)
    if out isa Array
        return similar(out)
    elseif out isa SubArray
        y = _compact_view(out)
        y isa typeof(out) && return y
    end
    return Vector{eltype(out)}(undef, length(out))
end

# Store the positions of `target` that the helpers wrote, all but the increasing positions
# `skipped`, into `out` in increasing order. Positions that no helper wrote keep their
# values in `out`, and stay undefined if they are.
function _commit_outputs!(out, target, skipped::Vector{Int})
    isempty(skipped) && return copyto!(out, target)
    next = 1
    for (k, (i, j)) in enumerate(zip(eachindex(out), eachindex(target)))
        if next <= length(skipped) && skipped[next] == k
            next += 1
            continue
        end
        out[i] = target[j]
    end
    return out
end

function (f::_ScratchChunkedFunction{N})(out, args::Vararg{Any, N}) where {N}
    scratch = Vector{_scratch_eltype(f, args...)}(undef, scratch_length(f))
    return _run_scratch_chunks(f.helpers, out, scratch, true, f.skipped, args...)
end

function (f::_ScratchChunkedFunction{N})(out, scratch, args::Vararg{Any, N}) where {N}
    length(scratch) >= scratch_length(f) || throw(
        DimensionMismatch(
            "scratch must have at least $(scratch_length(f)) elements"
        )
    )
    eltype(scratch) === _scratch_eltype(f, args...) || throw(
        ArgumentError(
            "scratch element type must preserve the inferred computation types"
        )
    )
    # Each scratch position holds a different value, so scratch whose type does not prove
    # its positions are distinct elements, such as a view that repeats an index, is not
    # written; the helpers use scratch of their own instead.
    if !_has_distinct_slots(typeof(scratch))
        own = Vector{eltype(scratch)}(undef, scratch_length(f))
        return _run_scratch_chunks(f.helpers, out, own, true, f.skipped, args...)
    end
    return _run_scratch_chunks(f.helpers, out, scratch, false, f.skipped, args...)
end

const _SCRATCH_CHUNK_ARGUMENT = :__mtk_scratch
const _SCRATCH_PROBE_ARGUMENT = :__mtk_scratch_slot

# This primitive is only a codegen-side plan: none of its fields enters generated code.
# In particular, use IR indices rather than rebuilding terms, since optimized IR need
# not be canonical.
struct _ScratchChunkBody <: SU.Code.CodegenPrimitive
    exports::Vector{Int32}
    slots::Vector{Int}
    outputs::Vector{Int32}
    output_indices::Vector{Any}
end

function (cs::SU.Code.CodegenState)(body::_ScratchChunkBody)
    for (idx, slot) in zip(body.exports, body.slots)
        value = SU.Code.codegen_ir!(cs, idx)
        SU.Code.declare!(cs, Expr(:ref, _SCRATCH_CHUNK_ARGUMENT, slot), value)
    end
    out = cs(Symbolics.IIP_OUTSYM)
    for (idx, output_index) in zip(body.outputs, body.output_indices)
        value = SU.Code.codegen_ir!(cs, idx)
        index = cs(output_index)
        SU.Code.declare!(cs, Expr(:ref, out, index), value)
    end
    return SU.Code.declare!(cs, SU.Code.get_misc_identifier(cs), out)
end

# Probe the unpartitioned IR so inference sees both the input loads and the arithmetic
# before scratch conversion. No output argument or output allocator participates.
struct _ScratchTypeProbeBody <: SU.Code.CodegenPrimitive
    values::Vector{Int32}
end

function (cs::SU.Code.CodegenState)(body::_ScratchTypeProbeBody)
    isempty(body.values) && return cs(nothing)
    selector = cs(_SCRATCH_PROBE_ARGUMENT)
    for (slot, idx) in enumerate(body.values)
        value = SU.Code.codegen_ir!(cs, idx)
        slot == length(body.values) && return value
        push!(
            cs.block.args, Expr(
                :if,
                Expr(:call, GlobalRef(Core, :(===)), selector, slot), Expr(:return, value)
            )
        )
    end
    return
end

# Mirrors the rewrite block in Symbolics src/codegen_fn.jl:
# codegen_function(::IRStructure, ::AbstractArray, ::Vector, ::CodegenFunctionOptions).
function _scratch_chunk_rewrites(opts)
    rewrites = Dict{Any, Any}()
    opts.nanmath && (rewrites[:nanmath] = true)
    rewrites[:sort_addmul] = opts.sort_addmul
    rewrites[:scalarize_single_element_regions] = opts.scalarize_single_element_regions
    # Symbolics 7.47 does not yet expose fusion or literal-power options.
    if hasproperty(opts, :fuse_broadcasts)
        rewrites[SU.Code.FUSE_BROADCASTS_KEY] = opts.fuse_broadcasts
    end
    if hasproperty(opts, :fuse_unalias)
        rewrites[SU.Code.FUSE_UNALIAS_KEY] = opts.fuse_unalias
    end
    if hasproperty(opts, :fuse_output_eltype)
        rewrites[SU.Code.FUSE_OUTPUT_ELTYPE_KEY] = opts.fuse_output_eltype
    end
    if hasproperty(opts, :use_literal_pow)
        rewrites[SU.Code.USE_LITERAL_POW_KEY] = opts.use_literal_pow
    end
    return rewrites
end

# Do not hoist a lazy branch, a loop body, or an expression with local binders into an
# earlier helper. Array operations may contain such binders even with a scalar result.
function _scratch_chunk_node_supported(node)
    return Moshi.Match.@match node begin
        BSImpl.Const(; val) => !(val isa SU.Code.CodegenPrimitive)
        BSImpl.Sym() => nameof(node) ∉ (_SCRATCH_CHUNK_ARGUMENT, _SCRATCH_PROBE_ARGUMENT)
        BSImpl.AddMul() => true
        BSImpl.Div() => true
        BSImpl.Term(; f) => !(
            f === ifelse || f === SU.ifelse_branching ||
                f === SU.Code.Let || f === SU.Code.Func ||
                f === SU.Code.Assignment || f === SU.Code.ForLoop
        )
        _ => false
    end
end

function _scratch_chunk_storable(node)
    type = SU.symtype(node)
    # Argument loads count as atomic, so they are reloaded instead of stored in scratch.
    # Their dependencies still participate in last-use propagation.
    return iscall(node) && !SU.default_is_atomic(node) &&
        !SU.is_array_shape(SU.shape(node)) && type <: Real && !(type <: Integer)
end

function _scratch_chunk_assigns_argument(expr)
    expr isa Expr || return false
    if (expr.head === :(=) || expr.head === :kw) &&
            first(expr.args) === _SCRATCH_CHUNK_ARGUMENT
        return true
    end
    return any(_scratch_chunk_assigns_argument, expr.args)
end

function _scratch_signature_valid(fn, nargs)
    Meta.isexpr(fn, :function) || return false
    signature = fn.args[1]
    return Meta.isexpr(signature, :tuple) && length(signature.args) == nargs &&
        all(arg -> arg isa Symbol, signature.args)
end

"""
    _build_scratch_chunked(ir, expr, args, codegen_options, chunk_size)

Return ordinary out-of-place source and a constructor expression for an in-place
`_ScratchChunkedFunction`, or `nothing` when chunking is inapplicable. Its two call
signatures are `(out, args...)` and `(out, scratch, args...)`; the former allocates a
vector whose element type is inferred from the inputs and computation. Shared memory between
inputs, output and scratch is handled by the callable (see `_ScratchChunkedFunction`).
Explicit `outputidxs` are not supported and also lead to `nothing`.

Only real, non-integer scalar intermediates cross helper boundaries through scratch.
Other intermediates are recomputed, preserving integer indices, booleans, and objects.
The constructor expression contains ordinary, noncapturing `@noinline` functions and a
separate inference-only type probe. Its function expressions can be compiled individually
with `RuntimeGeneratedFunction` before constructing the callable.
"""
function _build_scratch_chunked(ir, expr, args, codegen_options, chunk_size)
    automatic = chunk_size < 0
    chunk_size = automatic ? DEFAULT_CHUNK_SIZE : chunk_size
    codegen_options.iip_config[2] || return nothing
    # Sparse callers pass their stored-value vector. Symbolic arrays and nested outputs
    # need allocator-aware codegen and are deliberately left to the ordinary path.
    expr isa Array || return nothing
    any(x -> x isa AbstractArray || x isa Tuple, expr) && return nothing
    # Helpers group the writes by chunk, which reorders them. Explicit indices can address
    # one element more than once, even when they differ (`1` and `CartesianIndex(1)`), so
    # only the distinct storage-order destinations are supported. The sparse Jacobian
    # adapter passes `nothing`.
    codegen_options.outputidxs === nothing || return nothing

    # The caller optimizes the complete DAG before choosing helper boundaries.
    # Helpers consume the optimized indices directly, without rebuilding terms.
    roots = Int32[]
    for x in expr
        node = x isa BasicSymbolic ? x : Symbolics.SConst(x)
        push!(roots, SU.populate_ir!(ir, node))
    end
    order = Int32[]
    visited = falses(length(ir))
    for root in roots
        visited[root] && continue
        SU.get_reachability!(order, ir, root; visited)
        push!(order, root)
    end
    length(order) > (automatic ? DEFAULT_CHUNK_THRESHOLD : chunk_size) || return nothing
    all(idx -> _scratch_chunk_node_supported(ir[idx]), order) || return nothing

    chunks = zeros(Int, length(ir))
    storable = falses(length(ir))
    for (i, idx) in enumerate(order)
        chunks[idx] = cld(i, chunk_size)
        storable[idx] = _scratch_chunk_storable(ir[idx])
    end
    nchunks = cld(length(order), chunk_size)

    # Propagate a later consumer through values that cannot be stored. For example,
    # an integer index is recomputed in its consumer, but its real-valued dependencies
    # should still be loaded from scratch instead of recomputing a large subgraph.
    last_use = copy(chunks)
    for idx in Iterators.reverse(order)
        consumer = storable[idx] ? chunks[idx] : last_use[idx]
        for dep in Graphs.outneighbors(ir.dependency_graph, idx)
            last_use[dep] = max(last_use[dep], consumer)
        end
    end
    # A value that cannot be stored is recomputed in each later helper that uses it. As in
    # automatic recompute chunking (`_chunk_ranges`), the function is left whole rather than
    # evaluating a call of unknown cost again (`_is_opaque_call`).
    automatic && any(
        idx -> !storable[idx] && last_use[idx] > chunks[idx] && _is_opaque_call(ir[idx]),
        order
    ) && return nothing
    exports = [Int32[] for _ in 1:nchunks]
    export_slots = [Int[] for _ in 1:nchunks]
    slots = zeros(Int, length(ir))
    nslots = 0
    for idx in order
        storable[idx] && last_use[idx] > chunks[idx] || continue
        nslots += 1
        slots[idx] = nslots
        push!(exports[chunks[idx]], idx)
        push!(export_slots[chunks[idx]], nslots)
    end

    outputs = [Int32[] for _ in 1:nchunks]
    output_indices = [Any[] for _ in 1:nchunks]
    skipped = Int[]
    # Writes are grouped by the helper that computes their root, which reorders them. The
    # indices `eachindex(expr)` are distinct (explicit `outputidxs` were declined above); an
    # output whose distinct indices may share an element is staged by the callable and
    # stored in order (`_run_scratch_chunks`), which needs the positions no helper writes.
    for (i, output_index) in enumerate(eachindex(expr))
        if codegen_options.skipzeros && _iszero(expr[i])
            push!(skipped, i)
            continue
        end
        root = roots[i]
        push!(outputs[chunks[root]], root)
        push!(output_indices[chunks[root]], output_index)
    end

    # Apply the caller's wrapper before inserting our private argument, so wrappers
    # inspecting the original argument positions see the usual Symbolics signature.
    args = Symbolics.canonicalize_args(args, !codegen_options.checkbounds)
    helpers = Expr(:tuple)
    live_rewrites = _scratch_chunk_rewrites(codegen_options)
    probe_values = Int32[]
    for idx in order
        slots[idx] > 0 && push!(probe_values, idx)
    end
    probe_fn = codegen_options.wrap_code[1](
        Func(args, Assignment[], _ScratchTypeProbeBody(probe_values))
    )
    probe_fn isa Func || return nothing
    isempty(probe_fn.kwargs) || return nothing
    probe_args = copy(probe_fn.args)
    insert!(probe_args, 1, _SCRATCH_PROBE_ARGUMENT)
    probe_fn = Func(probe_args, probe_fn.kwargs, probe_fn.body, probe_fn.pre)
    type_probe = SU.Code.fast_toexpr(probe_fn, ir, copy(live_rewrites))
    _scratch_signature_valid(type_probe, length(args) + 1) || return nothing
    if !codegen_options.checkbounds
        type_probe.args[2] = Expr(
            :macrocall, GlobalRef(Base, nameof(var"@inbounds")), LineNumberNode(0),
            Expr(:block, type_probe.args[2])
        )
    end
    type_probe.args[2] = Expr(:block, type_probe.args[2])
    type_probe = Expr(
        :macrocall, GlobalRef(Base, nameof(var"@noinline")), LineNumberNode(0), type_probe
    )
    for chunk in 1:nchunks
        isempty(exports[chunk]) && isempty(outputs[chunk]) && continue
        body = _ScratchChunkBody(
            exports[chunk], export_slots[chunk], outputs[chunk], output_indices[chunk]
        )
        helper_args = Any[Symbolics.IIP_OUTSYM]
        append!(helper_args, args)
        fn = codegen_options.wrap_code[2](Func(helper_args, Assignment[], body))
        fn isa Func || return nothing
        isempty(fn.kwargs) || return nothing
        helper_args = copy(fn.args)
        insert!(helper_args, 2, _SCRATCH_CHUNK_ARGUMENT)
        fn = Func(helper_args, fn.kwargs, fn.body, fn.pre)
        helper = SU.Code.fast_toexpr(fn, ir, copy(live_rewrites))
        _scratch_signature_valid(helper, length(args) + 2) || return nothing
        signature = helper.args[1]
        count(==(_SCRATCH_CHUNK_ARGUMENT), signature.args) == 1 || return nothing
        _scratch_chunk_assigns_argument(helper.args[2]) && return nothing
        if !codegen_options.checkbounds
            helper.args[2] = Expr(
                :macrocall, GlobalRef(Base, nameof(var"@inbounds")), LineNumberNode(0),
                helper.args[2]
            )
        end
        helper.args[2] = Expr(:block, helper.args[2])
        push!(
            helpers.args, Expr(
                :macrocall, GlobalRef(Base, nameof(var"@noinline")), LineNumberNode(0), helper
            )
        )
        for idx in exports[chunk]
            live_rewrites[ir[idx]] = Expr(:ref, _SCRATCH_CHUNK_ARGUMENT, slots[idx])
        end
    end
    length(helpers.args) > 1 || return nothing

    oop = if codegen_options.iip_config[1]
        options = setproperties(
            codegen_options, (; optimize = nothing, iip_config = (true, false))
        )
        Symbolics.codegen_function(ir, expr, args, options)[1]
    else
        Symbolics.get_unimplemented_fn(length(args), "out-of-place")
    end
    constructor = Expr(:curly, GlobalRef(@__MODULE__, :_ScratchChunkedFunction), length(args))
    iip = Expr(:call, constructor, helpers, type_probe, nslots, skipped)
    return oop, iip
end

# Constructor expressions contain ordinary helper source, rather than an RGF body.
function _is_scratch_constructor(expr::Expr)
    Meta.isexpr(expr, :call) || return false
    callee = expr.args[1]
    callee === _ScratchJacobian && return true
    return Meta.isexpr(callee, :curly) &&
        callee.args[1] == GlobalRef(@__MODULE__, :_ScratchChunkedFunction)
end
