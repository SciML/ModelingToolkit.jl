# The helpers are ordinary anonymous functions in the returned source expression. Keeping
# them in a tuple gives each call a concrete callee without capturing a scratch buffer.
struct _ScratchChunkedFunction{N, F}
    helpers::F
    scratch_length::Int
end

function _ScratchChunkedFunction{N}(helpers::F, scratch_length::Int) where {N, F}
    return _ScratchChunkedFunction{N, F}(helpers, scratch_length)
end

@generated function _run_scratch_chunks(helpers::F, out, scratch, args...) where {F <: Tuple}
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

function (f::_ScratchChunkedFunction{N})(out, args::Vararg{Any, N}) where {N}
    scratch = Vector{eltype(out)}(undef, f.scratch_length)
    return _run_scratch_chunks(f.helpers, out, scratch, args...)
end

function (f::_ScratchChunkedFunction{N})(out, scratch, args::Vararg{Any, N}) where {N}
    length(scratch) >= f.scratch_length || throw(DimensionMismatch(
        "scratch must have at least $(f.scratch_length) elements"
    ))
    eltype(scratch) === eltype(out) || throw(ArgumentError(
        "scratch and output must have the same element type"
    ))
    return _run_scratch_chunks(f.helpers, out, scratch, args...)
end

const _SCRATCH_CHUNK_ARGUMENT = :__mtk_scratch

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

function _scratch_chunk_rewrites(opts)
    rewrites = Dict{Any, Any}()
    opts.nanmath && (rewrites[:nanmath] = true)
    rewrites[:sort_addmul] = opts.sort_addmul
    rewrites[:scalarize_single_element_regions] = opts.scalarize_single_element_regions
    rewrites[SU.Code.FUSE_BROADCASTS_KEY] = opts.fuse_broadcasts
    rewrites[SU.Code.FUSE_UNALIAS_KEY] = opts.fuse_unalias
    rewrites[SU.Code.FUSE_OUTPUT_ELTYPE_KEY] = opts.fuse_output_eltype
    rewrites[SU.Code.USE_LITERAL_POW_KEY] = opts.use_literal_pow
    return rewrites
end

# Do not hoist a lazy branch, a loop body, or an expression with local binders into an
# earlier helper. Array operations may contain such binders even with a scalar result.
function _scratch_chunk_node_supported(node)
    return Moshi.Match.@match node begin
        BSImpl.Const(; val) => !(val isa SU.Code.CodegenPrimitive)
        BSImpl.Sym(;) => string(node) != string(_SCRATCH_CHUNK_ARGUMENT)
        BSImpl.AddMul(;) => true
        BSImpl.Div(;) => true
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
    return iscall(node) && !SU.is_array_shape(SU.shape(node)) &&
        type <: Real && !(type <: Integer)
end

function _scratch_chunk_assigns_argument(expr)
    expr isa Expr || return false
    if (expr.head === :(=) || expr.head === :kw) &&
            first(expr.args) === _SCRATCH_CHUNK_ARGUMENT
        return true
    end
    return any(_scratch_chunk_assigns_argument, expr.args)
end

"""
    _build_scratch_chunked(ir, expr, args, codegen_options, chunk_size)

Return ordinary out-of-place source and a constructor expression for an in-place
`_ScratchChunkedFunction`, or `nothing` when chunking is inapplicable. Its two call
signatures are `(out, args...)` and `(out, scratch, args...)`; the former allocates a
`Vector{eltype(out)}`. The caller must ensure that the output and scratch do not alias
the inputs or each other.

Only real, non-integer scalar intermediates cross helper boundaries through scratch.
Other intermediates are recomputed, preserving integer indices, booleans, and objects.
The constructor expression contains ordinary, noncapturing `@noinline` functions and
must be evaluated as source rather than passed to `RuntimeGeneratedFunction`.
"""
function _build_scratch_chunked(ir, expr, args, codegen_options, chunk_size)
    chunk_size == 0 && return nothing
    automatic = chunk_size < 0
    chunk_size = automatic ? DEFAULT_CHUNK_SIZE : chunk_size
    codegen_options.iip_config[2] || return nothing
    # Sparse callers pass their stored-value vector. Symbolic arrays and nested outputs
    # need allocator-aware codegen and are deliberately left to the ordinary path.
    expr isa Array || return nothing
    isempty(expr) && return nothing
    expr = Symbolics._recursive_unwrap(expr)
    any(x -> x isa AbstractArray || x isa Tuple, expr) && return nothing

    # The caller optimizes the complete DAG before choosing helper boundaries.
    # Helpers consume the optimized indices directly, without rebuilding terms.
    expr isa Array || return nothing
    roots = Int32[]
    for x in expr
        x isa AbstractArray && return nothing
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
    indices = codegen_options.outputidxs
    indices === nothing && (indices = eachindex(expr))
    length(indices) <= length(roots) || return nothing
    for (i, output_index) in enumerate(indices)
        codegen_options.skipzeros && _iszero(expr[i]) && continue
        root = roots[i]
        push!(outputs[chunks[root]], root)
        push!(output_indices[chunks[root]], output_index)
    end

    # Apply the caller's wrapper before inserting our private argument, so wrappers
    # inspecting the original argument positions see the usual Symbolics signature.
    args = Symbolics.canonicalize_args(args, !codegen_options.checkbounds)
    helpers = Expr(:tuple)
    live_rewrites = _scratch_chunk_rewrites(codegen_options)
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
        Meta.isexpr(helper, :function) || return nothing
        signature = helper.args[1]
        Meta.isexpr(signature, :tuple) || return nothing
        length(signature.args) == length(args) + 2 || return nothing
        all(arg -> arg isa Symbol, signature.args) || return nothing
        count(==(_SCRATCH_CHUNK_ARGUMENT), signature.args) == 1 || return nothing
        _scratch_chunk_assigns_argument(helper.args[2]) && return nothing
        if !codegen_options.checkbounds
            helper.args[2] = Expr(
                :macrocall, GlobalRef(Base, Symbol("@inbounds")), LineNumberNode(0),
                helper.args[2]
            )
        end
        helper.args[2] = Expr(:block, helper.args[2])
        push!(helpers.args, Expr(
            :macrocall, GlobalRef(Base, Symbol("@noinline")), LineNumberNode(0), helper
        ))
        for idx in exports[chunk]
            live_rewrites[ir[idx]] = Expr(:ref, _SCRATCH_CHUNK_ARGUMENT, slots[idx])
        end
    end
    length(helpers.args) > 1 || return nothing

    options = setproperties(
        codegen_options,
        (; optimize = nothing, iip_config = (codegen_options.iip_config[1], false))
    )
    oop = Symbolics.codegen_function(ir, expr, args, options)[1]
    constructor = Expr(:curly, GlobalRef(@__MODULE__, :_ScratchChunkedFunction), length(args))
    iip = Expr(:call, constructor, helpers, nslots)
    return oop, iip
end

# Constructor expressions contain ordinary helper source, rather than an RGF body.
function _is_scratch_constructor(expr::Expr)
    Meta.isexpr(expr, :call) || return false
    callee = expr.args[1]
    callee === ScratchJacobian && return true
    return Meta.isexpr(callee, :curly) &&
        callee.args[1] == GlobalRef(@__MODULE__, :_ScratchChunkedFunction)
end
