const GENERATE_X_KWARGS = """
- `expression`: `Val{true}` if this should return an `Expr` (or tuple of `Expr`s) of the
  generated code. `Val{false}` otherwise.
- `wrap_gfw`: `Val{true}` if the returned functions should be wrapped in a callable
  struct to make them callable using the expected syntax. The callable struct itself is
  internal API. If `expression == Val{true}`, the returned expression will construct the
  callable struct. If this function returns a tuple of functions/expressions, both will
  be identical if `wrap_gfw == Val{true}`.
$EVAL_EXPR_MOD_KWARGS
"""

const EXPERIMENTAL_WARNING = """
!!! warning

    This API is experimental and may change in a future non-breaking release.
"""

"""
    $(TYPEDSIGNATURES)

Rewrite derivatives of array-valued expressions, such as `D(u[2:4])`, into arrays of the
corresponding scalar derivatives, in place. Implicit-DAE codegen binds scalar `D(uᵢ)` terms
to elements of the `du` argument, and a derivative of a slice matches none of them.

Takes every residual at once, and works in the system's `ir`, so the search and
substitution caches are shared and the rewritten residuals are already populated for
codegen.
"""
function expand_array_derivatives!(rhss::Union{Vector{SymbolicT}, Vector{Equation}}, ir::IRStructure{VartypeT})
    terms = Set{SymbolicT}()
    buffer = SU.IRStructureSearchBuffer(ir, terms)
    for rhs in rhss
        SU.search_variables!(buffer, rhs; is_atomic = array_derivative_is_atomic)
    end
    isempty(terms) && return rhss

    subber = SU.IRSubstituter{false}(ir, array_derivative_expansion_map(terms))
    map!(subber, rhss, rhss)
    return rhss
end

"""
    $(TYPEDSIGNATURES)

Bind contiguous array derivatives to reshaped `view`s of the implicit-DAE `du`
argument, in place, and return `(du_symbol, substituter)`.

Unlike [`expand_array_derivatives!`](@ref), which rebuilds each array derivative as an
`array_literal` of scalar `D(uᵢ)` terms, this keeps a contiguous block of `du` as one
expression so residual codegen size stays independent of the block length. Observed
expressions and assertions that mention the same derivatives are included via
`extra_expressions` / `reserved_symbols`. Noncontiguous layouts fall back to the
scalar expansion.
"""
function array_derivative_arguments!(rhss::Vector{SymbolicT}, dvs, D, ir::IRStructure{VartypeT}; extra_expressions = SymbolicT[], reserved_symbols = dvs)
    terms = Set{SymbolicT}()
    buffer = SU.IRStructureSearchBuffer(ir, terms)
    for expressions in (rhss, extra_expressions), rhs in expressions
        Symbolics.get_variables!(buffer, rhs; is_atomic = array_derivative_is_atomic)
    end
    # No array derivatives in the residuals / extras: keep the scalar `du` binding path.
    if isempty(terms)
        expand_array_derivatives!(rhss, ir)
        return map(D, dvs), identity
    end

    # A fixed sentinel keeps the generated Expr hash-stable across processes; reject a
    # collision so a user symbol cannot silently shadow the `du` argument binding.
    du_name = :__mtk_dae_du
    for v in reserved_symbols
        parent, _ = split_indexed_var(v)
        if hasname(parent) && getname(parent) === du_name
            throw(ArgumentError("the array derivative sentinel `$du_name` collides with a symbol of the system; this name is reserved for internal use."))
        end
    end
    du = unwrap(only(@variables $du_name[1:length(dvs)]))
    subs = Dict{SymbolicT, SymbolicT}(D(v) => du[i] for (i, v) in enumerate(dvs))
    groups = Dict{SymbolicT, Vector{Int}}()
    for (i, v) in enumerate(dvs)
        parent, indexed = split_indexed_var(v)
        indexed && push!(get!(Vector{Int}, groups, parent), i)
    end
    arrays = Dict{SymbolicT, SymbolicT}()
    for (parent, positions) in groups
        indices = SU.stable_eachindex(parent)
        # Contiguous state blocks share one segment of `du`; a view+reshape keeps the
        # parent shape without copying or emitting one scalar read per element.
        if length(positions) == length(indices) &&
                positions == collect(first(positions):last(positions)) &&
                all(isequal(dvs[i], parent[j]) for (i, j) in zip(positions, indices))
            a, b = first(positions), last(positions)
            du_view = Symbolics.STerm(
                view,
                Symbolics.SArgsT((du, a:b));
                type = Any, shape = SU.ShapeVecT((1:(b - a + 1),))
            )
            arrays[parent] = Symbolics.STerm(
                reshape,
                Symbolics.SArgsT((du_view, size(parent)));
                type = symtype(parent), shape = SU.shape(parent)
            )
        end
    end
    parent_subs = Dict{SymbolicT, SymbolicT}()
    for term in terms
        op = operation(term)
        arg = only(arguments(term))
        parent, _ = split_indexed_var(arg)
        if isequal(op, D)::Bool && haskey(arrays, parent)
            empty!(parent_subs)
            parent_subs[parent] = arrays[parent]
            subs[term] = SU.IRSubstituter{false}(ir, parent_subs)(arg)
        else
            # Noncontiguous or interleaved layouts cannot share a single `du` view.
            expanded = SymbolicT[term]
            expand_array_derivatives!(expanded, ir)
            subs[term] = SU.IRSubstituter{false}(ir, subs)(only(expanded))
        end
    end
    subber = SU.IRSubstituter{false}(ir, subs)
    map!(subber, rhss, rhss)
    return du, subber
end

"""
    $(TYPEDSIGNATURES)

Assemble residuals into a single array expression, where each residual writes to a
contiguous region of the output. An array-valued residual stands for one output row per
element, and writing it as a region keeps the array computation intact instead of
scalarizing it into one expression per row.

Returns `rhss` unchanged when every residual is scalar.
"""
function array_residual_maker(rhss::Vector{SymbolicT})
    any(rhs -> SU.is_array_shape(SU.shape(rhs)), rhss) || return rhss

    regions = Vector{Vector{UnitRange{Int}}}(undef, length(rhss))
    values = similar(rhss)
    offset = 0
    for (i, rhs) in enumerate(rhss)
        sh = SU.shape(rhs)::SU.ShapeVecT
        if SU.is_array_shape(sh)
            n = prod(length, sh)
            # Elements become consecutive output rows, so a rank > 1 residual is flattened
            # rather than given a multidimensional region. `vec` here stays symbolic.
            values[i] = length(sh) == 1 ? rhs : vec(rhs)
        else
            n = 1
            # `ArrayMaker` regions only accept array-valued entries.
            values[i] = SU.Const{VartypeT}([rhs])
        end
        regions[i] = [(offset + 1):(offset + n)]
        offset += n
    end
    return SU.ArrayMaker{VartypeT}(regions, values)
end

"""
    residual_eltype(x)

Return the numeric element type contributed by `x`, or `Union{}`.
"""
function residual_eltype(x)
    x = SciMLBase.unwrap_parameters(x)
    if x isa Number
        return typeof(x)
    elseif x isa AbstractArray
        T = eltype(x)
        return T === Any ? Union{} : T
    elseif SciMLStructures.isscimlstructure(x)
        tun = first(SciMLStructures.canonicalize(SciMLStructures.Tunable(), x))
        return residual_eltype(tun)
    else
        return Union{}
    end
end

"""
    similar_for_residual(prototype, extras...)

Return an allocator using `prototype` and the promoted runtime element type.
"""
function similar_for_residual(prototype, extras...)
    T = residual_eltype(prototype)
    T === Union{} && (T = Float64)
    for x in extras
        T = promote_type(T, residual_eltype(x))
    end
    return let prototype = prototype, T = T
        function __similar_for_residual(sz)
            return similar(prototype, T, sz)
        end
    end
end

function residual_allocator_arg(arg)
    name = arg isa DestructuredArgs ? arg.name : arg
    name isa SymbolicT && return name
    name isa Symbol || throw(
        ArgumentError(
            "Cannot form a residual allocator argument from $(typeof(arg))."
        )
    )
    return SSym(name; type = Any, shape = SU.ShapeVecT())
end

function residual_allocator_term(args)
    return STerm(
        similar_for_residual, map(residual_allocator_arg, args);
        type = SU.FnType{Tuple, Any, Any},
        shape = SU.ShapeVecT(),
    )
end

function inject_similar_for_residual(body, alloc_term)
    if body isa Let
        return Let(
            body.pairs, inject_similar_for_residual(body.body, alloc_term),
            body.let_block
        )
    elseif body isa SymbolicT && Code.supports_with_allocator(body)
        return Code.with_allocator(alloc_term, body)
    else
        return body
    end
end

function wrap_oop_similar_for_residual(fn)
    fn isa Func || return fn
    isempty(fn.args) && return fn
    alloc_term = residual_allocator_term(fn.args)
    return Func(
        fn.args, fn.kwargs, inject_similar_for_residual(fn.body, alloc_term),
        fn.pre
    )
end

function generate_empty_nonlinear_function(sys::System, opts::GeneratedFunctionOptions, dims)
    (; eval_expression, eval_module, compiler_options) = opts
    oop = :((u, p) -> u === nothing ? zeros($dims) : similar(u, $dims))
    iip = :((out, u, p) -> nothing)
    return maybe_compile_function(
        expression_val(opts), wrap_gfw_val(opts), (2, 2, is_split(sys)), (oop, iip);
        compiler_options, eval_expression, eval_module
    )
end

"""
    $(TYPEDSIGNATURES)

Generate the RHS function for the [`equations`](@ref) of a [`System`](@ref).

# Keyword Arguments

$GENERATE_X_KWARGS
- `implicit_dae`: Whether the generated function should be in the implicit form. Applicable
  only for ODEs/DAEs or discrete systems. Instead of `f(u, p, t)` (`f(du, u, p, t)` for the
  in-place form) the function is `f(du, u, p, t)` (respectively `f(resid, du, u, p, t)`).
- `override_discrete`: Whether to assume the system is discrete regardless of
  `is_discrete_system(sys)`.
- `scalar`: Whether to generate a single-out-of-place function that returns a scalar for
  the only equation in the system.
- `extra_args`: Extra trailing symbolic arguments appended after all standard arguments and
  kept out of the `MTKParameters` collapse, so they stay live scalar arguments of the
  generated function (e.g. the homotopy continuation `λ`, threaded as the "t slot"). Empty
  by default, which leaves the standard codegen path byte-identical.

All other keyword arguments are forwarded to [`build_function_wrapper`](@ref).

An array equation is kept as one equation whose value fills a contiguous block of the
output. Out of place, such a residual is allocated with the element type promoted from
the function arguments, so that `Dual` inputs propagate.
"""
function generate_rhs(
        sys::System, opts::GeneratedFunctionOptions;
        implicit_dae::Bool = false, scalar::Bool = false,
        override_discrete::Bool = false, cachesyms = nothing, extra_args::Tuple = ()
    )
    (; eval_expression, eval_module, compiler_options) = opts
    expression = expression_val(opts)
    wrap_gfw = wrap_gfw_val(opts)
    dvs = flat_unknowns(sys)
    eqs = equations(sys)
    # Empty-SCC / fully-eliminated nonlinear residual: skip when scalar,
    # implicit_dae, or cachesyms would need a different signature/body.
    if !is_time_dependent(sys) && isempty(dvs) && isempty(eqs) && isempty(extra_args) &&
            !scalar && !implicit_dae && cachesyms === nothing
        return generate_empty_nonlinear_function(sys, opts, (0,))
    end
    obs = observed(sys)
    u = dvs
    p = reorder_parameters(sys) # 1 arg to use the cached version
    n_param_buffers = length(p)  # # of parameter buffers, BEFORE any cachesyms are appended
    if cachesyms isa Vector{Vector{SymbolicT}}
        append!(p, cachesyms)
    end
    t = get_iv(sys)
    ddvs = nothing
    extra_assignments = Assignment[]
    assemble_residuals = false
    derivative_subber = identity
    assertion_expr = isempty(assertions(sys)) ? nothing : unwrap(get_assertions_expr(sys))

    # used for DAEProblem and ImplicitDiscreteProblem
    if implicit_dae
        if override_discrete || is_discrete_system(sys)
            # ImplicitDiscrete case
            D = Shift(t, 1)
            rhss = map(eqs) do eq
                # Algebraic equations get shifted forward 1, to match with differential
                # equations
                _iszero(eq.lhs) ? distribute_shift(D(eq.rhs)) : (eq.rhs - eq.lhs)
            end
            # Handle observables in algebraic equations, since they are shifted
            shifted_obs = Equation[distribute_shift(D(eq)) for eq in obs]
            obsidxs = observed_equations_used_by(sys, rhss; obs = shifted_obs)
            ddvs = map(D, dvs)

            append!(
                extra_assignments,
                [
                    Assignment(shifted_obs[i].lhs, shifted_obs[i].rhs)
                        for i in obsidxs
                ]
            )
        else
            D = Differential(t)
            ddvs = map(D, dvs)
            rhss = SymbolicT[_iszero(eq.lhs) ? eq.rhs : eq.rhs - eq.lhs for eq in eqs]
            extra_expressions = SymbolicT[unwrap(eq.rhs) for eq in obs]
            assertion_expr === nothing || push!(extra_expressions, assertion_expr)
            reserved_symbols = Iterators.flatten((dvs, parameters(sys; initial_parameters = true), (eq.lhs for eq in obs)))
            ddvs, derivative_subber = array_derivative_arguments!(rhss, dvs, D, get_irstructure(sys); extra_expressions, reserved_symbols)
            if derivative_subber !== identity && !isempty(obs)
                @reset sys.observed = [eq.lhs ~ derivative_subber(unwrap(eq.rhs)) for eq in obs]
            end
            assemble_residuals = true
        end
    elseif !is_time_dependent(sys)
        rhss = SymbolicT[_iszero(eq.lhs) ? eq.rhs : eq.rhs - eq.lhs for eq in eqs]
        assemble_residuals = true
    else
        if !override_discrete && !is_discrete_system(sys)
            # An array differential equation `D(u[2:4]) ~ f` stays one equation: its
            # right-hand side is written to a contiguous block of `du` below, the same
            # way implicit-DAE residuals are packed.
            check_operator_variables(eqs, Differential)
            check_lhs(eqs, Differential, Set(dvs))
            assemble_residuals = any(is_array_equation, eqs)
        end
        rhss = [eq.rhs for eq in eqs]
    end

    if !isempty(assertions(sys)) && !isempty(rhss)
        assertion_expr = derivative_subber(assertion_expr)
        # An array-valued residual stands for several output rows, and `+` is not defined
        # between a symbolic array and a scalar, so add the assertion to each of its rows.
        rhss[end] = if SU.is_array_shape(SU.shape(rhss[end]))
            unwrap(wrap(rhss[end]) .+ assertion_expr)
        else
            rhss[end] + assertion_expr
        end
    end

    if assemble_residuals
        rhss = array_residual_maker(rhss)
    end

    # TODO: add an optional check on the ordering of observed equations
    if scalar
        rhss = only(rhss)
        u = only(u)
    end

    args = (u, p...)
    p_start = 2
    if t !== nothing
        args = (args..., t)
    end
    if implicit_dae
        args = (ddvs, args...)
        p_start += 1
    end
    # Extra trailing symbolic arguments (e.g. the homotopy continuation `λ`),
    # appended after all standard arguments and kept out of the `MTKParameters`
    # collapse via `p_end`. Empty by default, so every standard caller is
    # byte-identical: `p_end` is only forwarded when `extra_args` is non-empty,
    # and `nargs` already counts the extra arguments through `length(args)`.
    args = (args..., extra_args...)
    p_end_kw = isempty(extra_args) ? (;) :
        (; p_end = (t === nothing ? length(args) : length(args) - 1) - length(extra_args))

    u_arg = scalar ? -1 : (implicit_dae ? 2 : 1)
    codegen_opts = opts.codegen
    if !implicit_dae && assemble_residuals && rhss isa SymbolicT &&
            Code.supports_with_allocator(rhss)
        # `ArrayMaker` otherwise allocates a `Float64` buffer out of place.
        oop_wrap, iip_wrap = codegen_opts.wrap_code
        codegen_opts = setproperties(
            codegen_opts,
            (; wrap_code = (wrap_oop_similar_for_residual ∘ oop_wrap, iip_wrap))
        )
    end
    if implicit_dae && assemble_residuals &&
            hasfield(typeof(codegen_opts), :scalarize_single_element_regions)
        # Write a one-element slice equation through a view of the output rather than
        # scalarizing it, so the residual works on arrays that disallow scalar indexing.
        # Older Symbolics versions lack the option and keep the scalarized form.
        codegen_opts = setproperties(codegen_opts, (; scalarize_single_element_regions = false))
    end
    # Very large right-hand sides are chunked automatically. This is sound because in-place
    # SciML functions are called with an `out` (`du`) that is distinct from `u` and `p`, as the
    # SciMLBase in-place function documentation states for `f(du, u, p, t)`.
    res = build_function_wrapper(
        sys, rhss, collect(Any, args), BuildFunctionWrapperOptions(;
            p_start, extra_assignments, u_arg, n_param_buffers, p_end_kw...,
            chunk_size = -1, codegen_function_options = codegen_opts
        )
    )
    nargs = length(args) - length(p) + 1
    if is_dde(sys)
        p_start += 1
        nargs += 1
    end
    return maybe_compile_function(
        expression, wrap_gfw, (p_start, nargs, is_split(sys)),
        res; compiler_options, eval_expression, eval_module
    )
end

"""
    $(TYPEDSIGNATURES)

Generate the diffusion function for the noise equations of a [`System`](@ref).

# Keyword Arguments

$GENERATE_X_KWARGS

All other keyword arguments are forwarded to [`build_function_wrapper`](@ref).
"""
function generate_diffusion_function(sys::System, opts::GeneratedFunctionOptions)
    (; eval_expression, eval_module) = opts
    expression = expression_val(opts)
    wrap_gfw = wrap_gfw_val(opts)
    dvs = flat_unknowns(sys)
    ps = parameters(sys; initial_parameters = true)
    eqs = get_noise_eqs(sys)
    if ndims(eqs) == 2 && size(eqs, 2) == 1
        # scalar noise
        eqs = vec(eqs)
    end
    p = reorder_parameters(sys, ps)
    res = build_function_wrapper(sys, eqs, [Any[dvs]; p; Any[get_iv(sys)]], BuildFunctionWrapperOptions(; u_arg = 1, codegen_function_options = opts.codegen))
    if expression == Val{true}
        return res
    end
    f_oop, f_iip = eval_or_rgf.(res; eval_expression, eval_module)
    p_start = 2
    nargs = 3
    if is_dde(sys)
        p_start += 1
        nargs += 1
    end
    return maybe_compile_function(
        expression, wrap_gfw, (p_start, nargs, is_split(sys)), res; eval_expression, eval_module
    )
end

"""
    $(TYPEDSIGNATURES)

Calculate the gradient of the equations of `sys` with respect to the independent variable.
`simplify` is forwarded to `Symbolics.expand_derivatives`.
"""
function calculate_tgrad(sys::System; simplify = false)
    check_symbolic_ad_allowed(sys)
    # We need to remove explicit time dependence on the unknown because when we
    # have `u(t) * t` we want to have the tgrad to be `u(t)` instead of `u'(t) *
    # t + u(t)`.
    rhs = [detime_dvs(eq.rhs) for eq in full_equations(sys)]
    iv = get_iv(sys)
    xs = flat_unknowns(sys)
    rule = Dict(map((x, xt) -> xt => x, detime_dvs.(xs), xs))
    rhs = substitute.(rhs, Ref(rule))
    tgrad = [expand_derivatives(Differential(iv)(r), simplify) for r in rhs]
    reverse_rule = Dict(map((x, xt) -> x => xt, detime_dvs.(xs), xs))
    tgrad = Num.(substitute.(tgrad, Ref(reverse_rule)))
    return tgrad
end

"""
    $(TYPEDSIGNATURES)

Calculate the jacobian of the equations of `sys`.

# Keyword arguments

- `simplify`, `sparse`: Forwarded to `Symbolics.jacobian`.
- `dvs`: The variables with respect to which the jacobian should be computed.
"""
function calculate_jacobian(
        sys::System;
        sparse = false, simplify = false, dvs = flat_unknowns(sys)
    )
    check_symbolic_ad_allowed(sys)
    eqs = full_equations(sys)
    rhs = SymbolicT[]
    sizehint!(rhs, length(eqs))
    for eq in eqs
        push!(rhs, eq.rhs - eq.lhs)
    end

    if sparse
        jac = sparsejacobian(rhs, dvs; simplify)
        if get_iv(sys) !== nothing
            # Add nonzeros of W as non-structural zeros of the Jacobian
            # (to ensure equal results for oop and iip Jacobian)
            JIs, JJs, JVs = findnz(jac)
            # The iip Jacobian writes into `jac_prototype.nzval` (the pattern of `W_sparsity`),
            # so drop stored zeros that could push this pattern past it.
            keep = findall(v -> !_iszero(unwrap(v)), JVs)
            JIs, JJs, JVs = JIs[keep], JJs[keep], JVs[keep]
            WIs, WJs, _ = findnz(W_sparsity(sys))
            append!(JIs, WIs) # explicitly put all W's indices also in J,
            append!(JJs, WJs) # even if it duplicates some indices
            append!(JVs, zeros(eltype(JVs), length(WIs))) # add zero
            jac = SparseArrays.sparse(JIs, JJs, JVs, size(jac)...) # values at duplicate indices are summed; not overwritten
        end
    else
        jac = jacobian(rhs, dvs; simplify)
    end

    return jac
end

"""
    $(TYPEDSIGNATURES)

Generate the jacobian function for the equations of a [`System`](@ref).

# Keyword Arguments

$GENERATE_X_KWARGS
- `simplify`, `sparse`: Forwarded to [`calculate_jacobian`](@ref).
- `chunk_size`: If `sparse`, how the in-place function is split into helper functions that
  each fill a slice of the stored values. The default, `-1`, splits very large Jacobians
  automatically. `0` never splits. A positive value is the number of symbolic statements
  to aim for in each helper.

The in-place function of a large Jacobian may be split into functions that each write some
of the entries, or write entries before all of them were computed. If the Jacobian it
writes to may share memory with one of its other arguments, it is filled into a copy.
- `checkbounds`: Whether to check correctness of indices at runtime if `sparse`.
  Also forwarded to `build_function_wrapper`.

All other keyword arguments are forwarded to [`build_function_wrapper`](@ref).
"""
function generate_jacobian(
        sys::System, opts::GeneratedFunctionOptions;
        simplify::Bool = false, sparse::Bool = false, chunk_size::Integer = -1
    )
    (; eval_expression, eval_module, compiler_options) = opts
    expression = expression_val(opts)
    wrap_gfw = wrap_gfw_val(opts)
    dvs = flat_unknowns(sys)
    # Empty-SCC / fully-eliminated dense Jacobian; sparse needs the normal path.
    if !is_time_dependent(sys) && isempty(dvs) && isempty(equations(sys)) && !sparse
        return generate_empty_nonlinear_function(sys, opts, (0, 0))
    end
    jac = calculate_jacobian(sys; simplify, sparse, dvs)
    p = reorder_parameters(sys)
    t = get_iv(sys)
    args = (dvs, p...)
    nargs = 2
    if is_time_dependent(sys)
        args = (args..., t)
        nargs = 3
    end
    # A large in-place Jacobian is generated from an `ArrayMaker` if Symbolics can write its
    # entries as they are computed, and a sparse one in chunks otherwise.
    eager_writes = hasfield(typeof(opts.codegen), :eager_scalar_writes)
    res = nothing
    if jac isa SparseMatrixCSC && !eager_writes
        res = chunked_sparse_jacobian(sys, jac, collect(Any, args), opts, chunk_size)
    end
    if res === nothing
        if t !== nothing && sparse && opts.codegen.checkbounds
            wrap_code = assert_jac_length_header(sys) # checking sparse J indices at runtime is expensive for large systems
        else
            wrap_code = (identity, identity)
        end
        res = build_function_wrapper(
            sys, jac, collect(Any, args), BuildFunctionWrapperOptions(;
                u_arg = 1,
                codegen_function_options = setproperties(opts.codegen, (; wrap_code))
            )
        )
        iip = arraymaker_jacobian_iip(sys, jac, collect(Any, args), opts, res[2])
        if iip !== nothing
            res = (res[1], iip)
        elseif jac isa SparseMatrixCSC && eager_writes
            chunked = chunked_sparse_jacobian(sys, jac, collect(Any, args), opts, chunk_size)
            chunked === nothing || (res = chunked)
        end
    end
    return maybe_compile_function(
        expression, wrap_gfw, (2, nargs, is_split(sys)), res;
        compiler_options, eval_expression, eval_module
    )
end

"""
    $(TYPEDSIGNATURES)

The in-place function of a sparse Jacobian, given `fill_vals`, the in-place function that
fills a vector with its stored values in the order they are stored. It has the signature
of `fill_vals`, checks the sparsity pattern of its output if `checkbounds`, calls
`fill_vals` on the stored values of the output, or on a copy of them that is copied back if
they may share memory with an argument, and returns the output. Returns `nothing`
if the signature of `fill_vals` is not a list of names.
"""
function sparse_jacobian_iip(sys::System, fill_vals::Expr, opts::GeneratedFunctionOptions)
    signature = fill_vals.args[1]
    all(arg -> arg isa Symbol, signature.args) || return nothing
    out = signature.args[1]::Symbol

    body = Expr(:block)
    if get_iv(sys) !== nothing && opts.codegen.checkbounds
        # checking the indices of a sparse `J` at runtime is expensive for large systems
        I, J, _ = findnz(W_sparsity(sys))
        push!(body.args, Expr(:call, assert_jac_length, out, I, J))
    end
    # The helpers are called one after the other, each reading the arguments again, so the
    # stored values must not be written while an argument that shares memory with them is
    # still to be read.
    nzval = Expr(:., out, QuoteNode(:nzval))
    dest = gensym(:nzval)
    dest_call = Expr(:call, chunked_jacobian_destination, nzval)
    append!(dest_call.args, @view signature.args[2:end])
    call = Expr(:call, fill_vals, dest)
    append!(call.args, @view signature.args[2:end])
    push!(body.args, Expr(:(=), dest, dest_call), call)
    push!(body.args, Expr(:||, Expr(:call, :(===), dest, nzval), Expr(:call, copyto!, nzval, dest)))
    push!(body.args, out)
    return Expr(:function, signature, body)
end

"""
Fewest entries an in-place Jacobian has to write for it to be generated as an `ArrayMaker`
by [`arraymaker_jacobian_iip`](@ref). Below this the two forms take the same time to
compile. A `Ref` so that the tests can lower it.
"""
const JACOBIAN_ARRAYMAKER_MIN = Ref(1000)

"""
    $(TYPEDEF)

A function that is kept as the expression it was generated as, and only compiled when it
is called. For a function that generated code refers to but normally does not call.

Two of them are equal, and have the same hash, if their expressions are: the expression
that one is embedded in must not depend on which object it is, since
`RuntimeGeneratedFunctions` caches by the hash of the expression.
"""
mutable struct LazyGeneratedFunction
    const expr::Expr
    const eval_expression::Bool
    const eval_module::Module
    const compiler_options::CompilerOptions
    const lock::ReentrantLock
    @atomic f::Any
end

function LazyGeneratedFunction(expr::Expr, opts::GeneratedFunctionOptions)
    return LazyGeneratedFunction(
        expr, opts.eval_expression, opts.eval_module, opts.compiler_options,
        ReentrantLock(), nothing
    )
end

Base.hash(lf::LazyGeneratedFunction, h::UInt) = hash(lf.expr, hash(LazyGeneratedFunction, h))
Base.:(==)(a::LazyGeneratedFunction, b::LazyGeneratedFunction) = a.expr == b.expr

function (lf::LazyGeneratedFunction)(args...)
    f = @atomic lf.f
    if f === nothing
        # only the first of concurrent callers generates the function
        f = @lock lf.lock begin
            f = @atomic lf.f
            if f === nothing
                (; eval_expression, eval_module, compiler_options) = lf
                f = eval_or_rgf(lf.expr; eval_expression, eval_module, compiler_options)
                @atomic lf.f = f
            end
            f
        end
    end
    return Base.invokelatest(f, args...)
end

# Whether the writes of a dense Jacobian generated as an `ArrayMaker` are right for the
# output `out`: they are not checked, convert to its element type and start with zeros,
# which an element type with units, for one, does not convert from.
function jacobian_output_matches(out, sz::NTuple{2, Int})
    return out isa Array{<:Union{Real, Complex}} && size(out) == sz
end

# The writes of a sparse Jacobian generated as an `ArrayMaker` are not checked.
function assert_nzval_length(nzval, nvals::Int)
    length(nzval) == nvals || throw(
        DimensionMismatch(
            lazy"The Jacobian has $nvals stored values, but the matrix it is written to has $(length(nzval))."
        )
    )
    return nothing
end

"""
    $(TYPEDSIGNATURES)

The in-place function of the Jacobian `jac` generated from an `ArrayMaker` in which every
entry is a region of one element, or `nothing` if it is not to be generated that way.
`matrix_iip` is the in-place function generated from the matrix of expressions.

Code generation writes the entries of such an `ArrayMaker` that are constants from tables,
and the others in batches, as soon as their values are computed
(`eager_scalar_writes`). For a matrix of expressions it generates a statement per entry
instead, structural zeros included, after all of the values were computed, which takes
much longer to compile for a large Jacobian. A dense Jacobian is a region of zeros followed
by one region per other entry, and a sparse one is the vector of its stored values, which
are written to the stored values of the output.

Those writes are not checked, convert to the element type of the output, and for a dense
Jacobian write zeros before the other entries. So for a dense Jacobian the function that
is returned only does this for an output that is an `Array` of real or complex numbers
of the size of the Jacobian,
and calls `matrix_iip` for any other, which is only compiled then. A sparse Jacobian is written to the `nzval` of its
output either way, so there the function only checks that it has the right length.

The entries are written as they are computed, so if the Jacobian that is written to may
share memory with one of the other arguments, they are written to a copy that is copied
back at the end.

This needs a version of Symbolics with the `eager_scalar_writes` option. It is not done
for a Jacobian with fewer than `JACOBIAN_ARRAYMAKER_MIN[]` entries to write, nor if the
options ask for something that only the matrix of expressions is generated with: bounds
checks of the writes, `skipzeros`, `outputidxs`, wrappers of the generated code or
optimization rules.
"""
function arraymaker_jacobian_iip(
        sys::System, jac::AbstractMatrix, args::Vector{Any},
        opts::GeneratedFunctionOptions, matrix_iip::Expr
    )
    codegen = opts.codegen
    hasfield(typeof(codegen), :eager_scalar_writes) || return nothing
    codegen.iip_config == (true, true) || return nothing
    codegen.optimize === nothing && codegen.outputidxs === nothing && !codegen.skipzeros || return nothing
    all(==(identity), codegen.wrap_code) || return nothing
    signature = matrix_iip.args[1]
    all(arg -> arg isa Symbol, signature.args) || return nothing
    out = signature.args[1]::Symbol

    regions = Vector{UnitRange{Int}}[]
    values = SymbolicT[]
    body = Expr(:block)
    if jac isa SparseMatrixCSC
        # The writes are not checked, so with `checkbounds` the pattern of the output has to be.
        codegen.checkbounds && get_iv(sys) === nothing && return nothing
        for (k, val) in enumerate(nonzeros(jac))
            push!(regions, [k:k])
            push!(values, SU.Const{VartypeT}(SymbolicT[unwrap(val)]))
        end
        length(values) >= JACOBIAN_ARRAYMAKER_MIN[] || return nothing
        target = Expr(:., out, QuoteNode(:nzval))
        if codegen.checkbounds
            # checking the indices of a sparse `J` at runtime is expensive for large systems
            I, J, _ = findnz(W_sparsity(sys))
            push!(body.args, Expr(:call, assert_jac_length, out, I, J))
        end
        push!(body.args, Expr(:call, assert_nzval_length, target, length(values)))
    elseif jac isa Matrix
        codegen.checkbounds && return nothing
        n, m = size(jac)
        push!(regions, [1:n, 1:m])
        push!(values, SU.Fill(SU.ShapeVecT((1:n, 1:m)))(SU.Const{VartypeT}(0)))
        for j in 1:m, i in 1:n
            val = unwrap(jac[i, j])
            SU._iszero(val) && continue
            push!(regions, [i:i, j:j])
            push!(values, SU.Const{VartypeT}(reshape(SymbolicT[val], 1, 1)))
        end
        length(values) > JACOBIAN_ARRAYMAKER_MIN[] || return nothing
        target = out
    else
        return nothing
    end
    fill_entries = build_function_wrapper(
        sys, SU.ArrayMaker{VartypeT}(regions, values), copy(args),
        BuildFunctionWrapperOptions(;
            u_arg = 1,
            codegen_function_options = setproperties(codegen, (; eager_scalar_writes = true))
        )
    )[2]

    # The entries are written while others are still to be computed, so the output must not
    # be written while an argument that shares memory with it is still to be read.
    dest = gensym(:dest)
    dest_call = Expr(:call, chunked_jacobian_destination, target)
    append!(dest_call.args, @view signature.args[2:end])
    fill_call = Expr(:call, fill_entries, dest)
    append!(fill_call.args, @view signature.args[2:end])
    fast = Expr(
        :block, Expr(:(=), dest, dest_call), fill_call,
        Expr(:||, Expr(:call, :(===), dest, target), Expr(:call, copyto!, target, dest))
    )
    if jac isa SparseMatrixCSC
        push!(body.args, fast)
    else
        # `matrix_iip` is only lowered and compiled if it is called.
        slow = Expr(:call, LazyGeneratedFunction(matrix_iip, opts))
        append!(slow.args, signature.args)
        matches = Expr(:call, jacobian_output_matches, out, (n, m))
        push!(body.args, Expr(:if, matches, fast, slow))
    end
    push!(body.args, out)
    return Expr(:function, signature, body)
end

"""
    $(TYPEDSIGNATURES)

The out-of-place and in-place functions of the sparse Jacobian `jac`, with the in-place one
chunked, or `nothing` if it is not to be chunked (see the `chunk_size` option of
[`BuildFunctionWrapperOptions`](@ref)).

Chunking splits a vector of expressions, so what is generated in chunks is the function
that fills the stored values of the Jacobian, in the order they are stored. The in-place
function of the Jacobian calls it on the stored values of its output, or on a copy of
them that is copied back if they may share memory with an argument. The out-of-place
function is the ordinary one: it is only compiled if it is called.
"""
function chunked_sparse_jacobian(
        sys::System, jac::SparseMatrixCSC, args::Vector{Any},
        opts::GeneratedFunctionOptions, chunk_size::Integer
    )
    chunk_size == 0 && return nothing
    # Optimization rules given by the caller are written for the sparse matrix.
    opts.codegen.optimize === nothing || return nothing
    # Only one of the two functions was asked for.
    opts.codegen.iip_config == (true, true) || return nothing
    vals = SymbolicT[unwrap(val) for val in nonzeros(jac)]
    chunked = build_function_wrapper(
        sys, vals, copy(args), BuildFunctionWrapperOptions(;
            u_arg = 1, chunk_size, require_chunking = true,
            codegen_function_options = opts.codegen
        )
    )
    chunked === nothing && return nothing
    iip = sparse_jacobian_iip(sys, chunked[2], opts)
    iip === nothing && return nothing

    oop = build_function_wrapper(
        sys, jac, copy(args), BuildFunctionWrapperOptions(;
            u_arg = 1,
            codegen_function_options = setproperties(opts.codegen, (; iip_config = (true, false)))
        )
    )[1]
    return oop, iip
end

"""
    $(TYPEDSIGNATURES)

Where the functions that fill a Jacobian in several steps write: `nzval` itself (the stored
values of a sparse Jacobian, or a dense one), or a copy of it if it may share memory with one
of the arguments `args` of the Jacobian.
"""
function chunked_jacobian_destination(nzval::AbstractArray, args::Vararg{Any, N}) where {N}
    return any_may_share_memory(nzval, args...) ? copy(nzval) : nzval
end

# Written without closures: `any` with one allocates on Julia 1.10.
any_may_share_memory(dest::AbstractArray) = false
function any_may_share_memory(dest::AbstractArray, x, rest::Vararg{Any, N}) where {N}
    return may_share_memory(dest, x) || any_may_share_memory(dest, rest...)
end

may_share_memory(dest::AbstractArray, x::AbstractArray) = Base.mightalias(dest, x)
function may_share_memory(dest::AbstractArray, x::AbstractArray{<:AbstractArray})
    for el in x
        may_share_memory(dest, el) && return true
    end
    return false
end
may_share_memory(dest::AbstractArray, x::Tuple) = any_may_share_memory(dest, x...)
function may_share_memory(dest::AbstractArray, p::MTKParameters)
    return may_share_memory(dest, p.tunable) || may_share_memory(dest, p.initials) ||
        may_share_memory(dest, p.discrete) || may_share_memory(dest, p.constant)
end
may_share_memory(dest::AbstractArray, x) = false

function assert_jac_length(arr::SparseMatrixCSC, I::Vector{<:Integer}, J::Vector{<:Integer})
    return @assert findnz(arr)[1:2] == (I, J)
end

function assert_jac_length_header(sys)
    W = W_sparsity(sys)
    return identity,
        function add_header(expr)
            body = Let([Assignment(:_, term(assert_jac_length, expr.args[1], findnz(W)[1:2]...))], expr.body, true)
            return Func(expr.args, [], body)
    end
end

"""
    $(TYPEDSIGNATURES)

Generate the tgrad function for the equations of a [`System`](@ref).

# Keyword Arguments

$GENERATE_X_KWARGS
- `simplify`: Forwarded to [`calculate_tgrad`](@ref).

All other keyword arguments are forwarded to [`build_function_wrapper`](@ref).
"""
function generate_tgrad(
        sys::System, opts::GeneratedFunctionOptions; simplify::Bool = false
    )
    (; eval_expression, eval_module, compiler_options) = opts
    expression = expression_val(opts)
    wrap_gfw = wrap_gfw_val(opts)
    dvs = flat_unknowns(sys)
    ps = parameters(sys; initial_parameters = true)
    tgrad = calculate_tgrad(sys, simplify = simplify)
    p = reorder_parameters(sys, ps)
    res = build_function_wrapper(
        sys, tgrad,
        [Any[dvs]; p; Any[get_iv(sys)]],
        BuildFunctionWrapperOptions(;
            u_arg = 1,
            codegen_function_options = opts.codegen
        )
    )

    return maybe_compile_function(
        expression, wrap_gfw, (2, 3, is_split(sys)), res;
        compiler_options, eval_expression, eval_module
    )
end

"""
    $(TYPEDSIGNATURES)

Return an array of symbolic hessians corresponding to the equations of the system.

# Keyword Arguments

- `sparse`: Controls whether the symbolic hessians are sparse matrices
- `simplify`: Forwarded to `Symbolics.hessian`
"""
function calculate_hessian(sys::System; simplify = false, sparse = false)
    rhs = [eq.rhs - eq.lhs for eq in full_equations(sys)]
    dvs = flat_unknowns(sys)
    if sparse
        hess = map(rhs) do expr
            Symbolics.sparsehessian(expr, dvs; simplify)::AbstractSparseArray
        end
    else
        hess = [Symbolics.hessian(expr, dvs; simplify) for expr in rhs]
    end

    return hess
end

"""
    $(TYPEDSIGNATURES)

Return the sparsity pattern of the hessian of the equations of `sys`.
"""
function Symbolics.hessian_sparsity(sys::System)
    hess = calculate_hessian(sys; sparse = true)
    return similar.(hess, Float64)
end

const W_GAMMA = only(@variables ˍ₋gamma)

"""
    $(TYPEDSIGNATURES)

Generate the `W = γ * M + J` function for the equations of a [`System`](@ref).

# Keyword Arguments

$GENERATE_X_KWARGS
- `simplify`, `sparse`: Forwarded to [`calculate_jacobian`](@ref).
- `checkbounds`: Whether to check correctness of indices at runtime if `sparse`.
  Also forwarded to `build_function_wrapper`.

All other keyword arguments are forwarded to [`build_function_wrapper`](@ref).
"""
function generate_W(
        sys::System, opts::GeneratedFunctionOptions;
        simplify::Bool = false, sparse::Bool = false
    )
    (; eval_expression, eval_module) = opts
    expression = expression_val(opts)
    wrap_gfw = wrap_gfw_val(opts)
    dvs = flat_unknowns(sys)
    ps = parameters(sys; initial_parameters = true)
    M = calculate_massmatrix(sys; simplify)
    if sparse
        M = SparseArrays.sparse(M)
    end
    J = calculate_jacobian(sys; simplify, sparse, dvs)
    W = W_GAMMA * M + J
    t = get_iv(sys)
    if t !== nothing && sparse && opts.codegen.checkbounds
        wrap_code = assert_jac_length_header(sys)
    else
        wrap_code = (identity, identity)
    end

    p = reorder_parameters(sys, ps)
    res = build_function_wrapper(
        sys, W, [Any[dvs]; p; Any[W_GAMMA, t]], BuildFunctionWrapperOptions(;
            u_arg = 1, p_end = 1 + length(p),
            codegen_function_options = setproperties(opts.codegen, (; wrap_code))
        )
    )
    return maybe_compile_function(
        expression, wrap_gfw, (2, 4, is_split(sys)), res; eval_expression, eval_module
    )
end

"""
    $(TYPEDSIGNATURES)

Generate the DAE jacobian `γ * J′ + J` function for the equations of a [`System`](@ref).
`J′` is the jacobian of the equations with respect to the `du` vector, and `J` is the
standard jacobian.

# Keyword Arguments

$GENERATE_X_KWARGS
- `simplify`, `sparse`: Forwarded to [`calculate_jacobian`](@ref).

All other keyword arguments are forwarded to [`build_function_wrapper`](@ref).
"""
function generate_dae_jacobian(
        sys::System, opts::GeneratedFunctionOptions;
        simplify::Bool = false, sparse::Bool = false
    )
    (; eval_expression, eval_module, compiler_options) = opts
    expression = expression_val(opts)
    wrap_gfw = wrap_gfw_val(opts)
    dvs = flat_unknowns(sys)
    ps = parameters(sys; initial_parameters = true)
    jac_u = calculate_jacobian(sys; simplify = simplify, sparse = sparse)
    t = get_iv(sys)
    derivatives = Differential(t).(flat_unknowns(sys))
    jac_du = calculate_jacobian(
        sys; simplify = simplify, sparse = sparse,
        dvs = derivatives
    )
    dvs = flat_unknowns(sys)
    jac = W_GAMMA * jac_du + jac_u
    p = reorder_parameters(sys, ps)
    res = build_function_wrapper(
        sys, jac, [Any[derivatives, dvs]; p; Any[W_GAMMA, t]],
        BuildFunctionWrapperOptions(;
            u_arg = 2, p_start = 3, p_end = 2 + length(p),
            codegen_function_options = opts.codegen
        )
    )
    return maybe_compile_function(
        expression, wrap_gfw, (3, 5, is_split(sys)), res;
        compiler_options, eval_expression, eval_module
    )
end

"""
    $(TYPEDSIGNATURES)

Generate the history function for a [`System`](@ref), given a symbolic representation of
the `u0` vector prior to the initial time.

# Keyword Arguments

$GENERATE_X_KWARGS

All other keyword arguments are forwarded to [`build_function_wrapper`](@ref).
"""
function generate_history(sys::System, u0, opts::GeneratedFunctionOptions)
    (; eval_expression, eval_module) = opts
    expression = expression_val(opts)
    wrap_gfw = wrap_gfw_val(opts)
    p = reorder_parameters(sys)
    res = build_function_wrapper(
        sys, u0, [p; Any[get_iv(sys)]], BuildFunctionWrapperOptions(;
            p_start = 1, p_end = length(p), wrap_delays = false,
            codegen_function_options = setproperties(opts.codegen, (; similarto = typeof(u0)))
        )
    )
    return maybe_compile_function(
        expression, wrap_gfw, (1, 2, is_split(sys)), res; eval_expression, eval_module
    )
end

"""
    $(TYPEDSIGNATURES)

Generate a function `f(p, t)` which evaluates the symbolic expression `expr` at time `t`
with the parameter object `p`. `expr` may involve the independent variable, parameters,
observed variables and bound parameters of `sys` (the latter two are inlined
symbolically), but not its unknowns. The `f(p, t)` signature matches the initial guess
function convention used across the SciML ecosystem, e.g. by `BVProblem`.

# Keyword Arguments

$GENERATE_X_KWARGS
"""
function generate_trajectory(sys::System, expr, opts::GeneratedFunctionOptions)
    (; eval_expression, eval_module, compiler_options) = opts
    expression = expression_val(opts)
    wrap_gfw = wrap_gfw_val(opts)
    p = reorder_parameters(sys)
    res = build_function_wrapper(
        sys, expr, [p; Any[get_iv(sys)]], BuildFunctionWrapperOptions(;
            p_start = 1, p_end = length(p), wrap_delays = false,
            codegen_function_options = opts.codegen
        )
    )
    if !(expr isa AbstractArray || symbolic_type(expr) == ArraySymbolic())
        res = res[1]
    end
    return maybe_compile_function(
        expression, wrap_gfw, (1, 2, is_split(sys)), res;
        compiler_options, eval_expression, eval_module
    )
end

"""
    $(TYPEDSIGNATURES)

Calculate the mass matrix of `sys`. `simplify` controls whether `Symbolics.simplify` is
applied to the symbolic mass matrix. Returns a `Diagonal` or `LinearAlgebra.I` wherever
possible.
"""
function calculate_massmatrix(sys::System; simplify = false)
    eqs = equations(sys)
    # An array equation stands for one row per element, laid out as `generate_rhs`
    # packs them: the rows of consecutive equations follow each other.
    n = count_equation_rows(eqs)
    M = zeros(n, n)
    i = 0
    for eq in eqs
        if iscall(eq.lhs) && operation(eq.lhs) isa Differential
            x = only(arguments(eq.lhs))
            if SU.is_array_shape(SU.shape(x))
                for idx in SU.stable_eachindex(x)
                    i += 1
                    M[i, variable_index(sys, x[idx])] = 1
                end
            else
                st = var_from_nested_derivative(eq.lhs)[1]
                i += 1
                M[i, variable_index(sys, st)] = 1
            end
        else
            _iszero(eq.lhs) ||
                error("Only semi-explicit constant mass matrices are currently supported. Faulty equation: $eq.")
            i += equation_row_count(eq)
        end
    end
    M = simplify ? Symbolics.simplify.(M) : M
    if isdiag(M)
        M = Diagonal(M)
    end
    # M should only contain concrete numbers
    return M == I ? I : M
end

"""
    $(TYPEDSIGNATURES)

Return a modified version of mass matrix `M` which is of a similar type to `u0`. `sparse`
controls whether the mass matrix should be a sparse matrix.
"""
function concrete_massmatrix(M; sparse = false, u0 = nothing)
    return if sparse && !(u0 === nothing || M === I)
        SparseArrays.sparse(M)
    elseif u0 === nothing || M === I
        M
    elseif M isa Diagonal
        Diagonal(ArrayInterface.restructure(u0, diag(M)))
    else
        ArrayInterface.restructure(u0 .* u0', M)
    end
end

"""
    $TYPEDSIGNATURES

Obtain the jacobian sparsity pattern from a torn system. Returns `nothing` by default.
"""
torn_system_jacobian_sparsity(sys::AbstractSystem) = nothing

"""
    $(TYPEDSIGNATURES)

Return the sparsity pattern of the jacobian of `sys` as a matrix.
"""
function jacobian_sparsity(sys::System)
    sparsity = torn_system_jacobian_sparsity(sys)
    sparsity === nothing || return sparsity

    return Symbolics.jacobian_sparsity(
        [eq.rhs for eq in full_equations(sys)],
        [dv for dv in flat_unknowns(sys)]
    )
end

"""
    $(TYPEDSIGNATURES)

Return the sparsity pattern of the DAE jacobian of `sys` as a matrix.

The residual of each equation is `rhs - lhs`, so the pattern includes the
dependence of the left-hand side on the unknowns and on their derivatives.
A differential equation `D(x) ~ f` contributes the `dF/d(D(x))` entry even
when `f` does not depend on `x`.

See also: [`generate_dae_jacobian`](@ref).
"""
function jacobian_dae_sparsity(sys::System)
    residuals = [eq.rhs - eq.lhs for eq in full_equations(sys)]
    dvs = flat_unknowns(sys)
    J1 = jacobian_sparsity(residuals, dvs)
    derivatives = Differential(get_iv(sys)).(dvs)
    J2 = jacobian_sparsity(residuals, derivatives)
    return J1 + J2
end

"""
    $(TYPEDSIGNATURES)

Return the sparsity pattern of the `W` matrix of `sys`.

See also: [`generate_W`](@ref).
"""
function W_sparsity(sys::System)
    jac_sparsity = jacobian_sparsity(sys)
    (n, n) = size(jac_sparsity)
    M = calculate_massmatrix(sys)
    M_sparsity = M isa UniformScaling ? sparse(I(n)) :
        SparseMatrixCSC{Bool, Int}((!iszero).(M))
    return jac_sparsity .| M_sparsity
end

"""
    $(TYPEDSIGNATURES)

Return the matrix to use as the jacobian prototype given the W-sparsity matrix of the
system. This is not the same as the jacobian sparsity pattern.

# Keyword arguments

- `u0`: The `u0` vector for the problem.
- `sparse`: The prototype is `nothing` for non-sparse matrices.
"""
function calculate_W_prototype(W_sparsity; u0 = nothing, sparse = false)
    sparse || return nothing
    uElType = u0 === nothing ? Float64 : eltype(u0)
    return similar(W_sparsity, uElType)
end

function isautonomous(sys::System)
    tgrad = calculate_tgrad(sys; simplify = true)
    return all(iszero, tgrad)
end

function get_bv_solution_symbol(ns)
    return only(@variables BV_SOLUTION(..)[1:ns])
end

function get_constraint_unknown_subs!(subs::Dict, cons::Vector, stidxmap::Dict, iv, sol)
    vs = SU.search_variables(cons)
    for v in vs
        iscall(v) || continue
        op = operation(v)
        args = arguments(v)
        issym(op) && length(args) == 1 || continue
        newv = op(iv)
        haskey(stidxmap, newv) || continue
        subs[v] = sol(args[1])[stidxmap[newv]]
    end
    return
end

"""
    $(TYPEDSIGNATURES)

Generate the boundary condition function for a [`System`](@ref) given the state vector `u0`,
the indexes of `u0` to consider as hard constraints `u0_idxs` and the initial time `t0`.

# Keyword Arguments

$GENERATE_X_KWARGS

All other keyword arguments are forwarded to [`build_function_wrapper`](@ref).
"""
function generate_boundary_conditions(
        sys::System, u0, u0_idxs, t0, opts::GeneratedFunctionOptions
    )
    (; eval_expression, eval_module) = opts
    expression = expression_val(opts)
    wrap_gfw = wrap_gfw_val(opts)
    iv = get_iv(sys)
    sts = flat_unknowns(sys)
    ps = parameters(sys)
    np = length(ps)
    ns = length(sts)
    stidxmap = Dict([v => i for (i, v) in enumerate(sts)])
    pidxmap = Dict([v => i for (i, v) in enumerate(ps)])

    # sol = get_bv_solution_symbol(ns)

    cons = [con.lhs - con.rhs for con in constraints(sys)]
    conssubs = Dict{SymbolicT, SymbolicT}()
    get_constraint_unknown_subs!(conssubs, cons, stidxmap, iv, BVP_SOLUTION)
    substituter = SU.Substituter{false}(conssubs)
    cons = map(substituter, cons)

    init_conds = SymbolicT[]
    for i in u0_idxs
        expr = BVP_SOLUTION(t0)[i] - u0[i]
        push!(init_conds, expr)
    end

    exprs = vcat(init_conds, cons)
    _p = reorder_parameters(sys, ps)

    res = build_function_wrapper(
        sys, exprs, [_p; Any[iv]], BuildFunctionWrapperOptions(;
            output_type = Array,
            p_start = 1, histfn = (p, t) -> BVP_SOLUTION(t),
            histfn_symbolic = BVP_SOLUTION, wrap_delays = true,
            codegen_function_options = opts.codegen
        )
    )
    return maybe_compile_function(
        expression, wrap_gfw, (2, 3, is_split(sys)), res; eval_expression, eval_module
    )
end

"""
    $(TYPEDSIGNATURES)

Generate the cost function for a [`System`](@ref).

# Keyword Arguments

$GENERATE_X_KWARGS

All other keyword arguments are forwarded to [`build_function_wrapper`](@ref).
"""
function generate_cost(sys::System, opts::GeneratedFunctionOptions)
    (; eval_expression, eval_module) = opts
    expression = expression_val(opts)
    wrap_gfw = wrap_gfw_val(opts)
    obj = cost(sys)
    dvs = flat_unknowns(sys)
    ps = reorder_parameters(sys)

    if is_time_dependent(sys)
        wrap_delays = true
        p_start = 1
        p_end = length(ps)
        args = (ps..., get_iv(sys))
        nargs = 3
    else
        wrap_delays = false
        p_start = 2
        p_end = length(ps) + 1
        args = (dvs, ps...)
        nargs = 2
    end
    u_arg = is_time_dependent(sys) ? -1 : 1
    res = build_function_wrapper(
        sys, obj, collect(Any, args), BuildFunctionWrapperOptions(;
            p_start, p_end, wrap_delays, u_arg,
            histfn = (p, t) -> BVP_SOLUTION(t), histfn_symbolic = BVP_SOLUTION,
            codegen_function_options = opts.codegen
        )
    )[1]
    if expression == Val{true}
        return res
    end
    return maybe_compile_function(
        expression, wrap_gfw, (2, nargs, is_split(sys)), res; eval_expression, eval_module
    )
end

"""
    $(TYPEDSIGNATURES)

Generate the cost function for a BVP [`System`](@ref). The generated function has the
signature `cost(sol, p)` where `sol` is a solution interpolation object (callable as
`sol(t)` to get state at time `t`) and `p` is the parameter object.

# Keyword Arguments

$GENERATE_X_KWARGS

All other keyword arguments are forwarded to [`build_function_wrapper`](@ref).
"""
function generate_bvp_cost(sys::System, opts::GeneratedFunctionOptions)
    (; eval_expression, eval_module) = opts
    expression = expression_val(opts)
    wrap_gfw = wrap_gfw_val(opts)
    obj = cost(sys)
    _iszero(obj) && return nothing

    iv = get_iv(sys)
    sts = flat_unknowns(sys)
    ps = reorder_parameters(sys)
    stidxmap = Dict([v => i for (i, v) in enumerate(sts)])

    # Substitute x(t_val) -> BVP_SOLUTION(t_val)[idx] for all state evaluations
    costsubs = Dict()
    get_constraint_unknown_subs!(costsubs, [obj], stidxmap, iv, BVP_SOLUTION)
    obj = substitute(obj, costsubs)

    # Build function with signature (sol, p) where sol = BVP_SOLUTION
    # The histfn mechanism replaces BVP_SOLUTION with the sol argument
    res = build_function_wrapper(
        sys, obj, Vector{Any}(ps),
        BuildFunctionWrapperOptions(;
            p_start = 1,  # sol goes before parameters
            p_end = length(ps),
            wrap_delays = true,
            histfn = (p, t) -> BVP_SOLUTION(t),
            histfn_symbolic = BVP_SOLUTION,
            codegen_function_options = opts.codegen
        )
    )[1]

    # (2, 2, is_split) means: 2 args out-of-place, 2 original args, split status
    return maybe_compile_function(
        expression, wrap_gfw, (2, 2, is_split(sys)), res; eval_expression, eval_module
    )
end

"""
    $(TYPEDSIGNATURES)

Calculate the gradient of the consolidated cost of `sys` with respect to the unknowns.
`simplify` is forwarded to `Symbolics.gradient`.
"""
function calculate_cost_gradient(sys::System; simplify = false)
    obj = cost(sys)
    dvs = flat_unknowns(sys)
    return Symbolics.gradient(obj, dvs; simplify)
end

"""
    $(TYPEDSIGNATURES)

Generate the gradient of the cost function with respect to unknowns for a [`System`](@ref).

# Keyword Arguments

$GENERATE_X_KWARGS
- `simplify`: Forwarded to [`calculate_cost_gradient`](@ref).

All other keyword arguments are forwarded to [`build_function_wrapper`](@ref).
"""
function generate_cost_gradient(
        sys::System, opts::GeneratedFunctionOptions; simplify::Bool = false
    )
    (; eval_expression, eval_module) = opts
    expression = expression_val(opts)
    wrap_gfw = wrap_gfw_val(opts)
    obj = cost(sys)
    dvs = flat_unknowns(sys)
    ps = reorder_parameters(sys)
    exprs = calculate_cost_gradient(sys; simplify)
    res = build_function_wrapper(sys, exprs, [Any[dvs]; ps], BuildFunctionWrapperOptions(; u_arg = 1, codegen_function_options = opts.codegen))
    return maybe_compile_function(
        expression, wrap_gfw, (2, 2, is_split(sys)), res; eval_expression, eval_module
    )
end

"""
    $(TYPEDSIGNATURES)

Calculate the hessian of the consolidated cost of `sys` with respect to the unknowns.
`simplify` is forwarded to `Symbolics.hessian`. `sparse` controls whether a sparse
matrix is returned.
"""
function calculate_cost_hessian(sys::System; sparse = false, simplify = false)
    obj = cost(sys)
    dvs = flat_unknowns(sys)
    if sparse
        return Symbolics.sparsehessian(obj, dvs; simplify)::AbstractSparseArray
    else
        return Symbolics.hessian(obj, dvs; simplify)
    end
end

"""
    $(TYPEDSIGNATURES)

Return the sparsity pattern for the hessian of the cost function of `sys`.
"""
function cost_hessian_sparsity(sys::System)
    return similar(calculate_cost_hessian(sys; sparse = true), Float64)
end

"""
    $(TYPEDSIGNATURES)

Generate the hessian of the cost function for a [`System`](@ref).

# Keyword Arguments

$GENERATE_X_KWARGS
- `simplify`, `sparse`: Forwarded to [`calculate_cost_hessian`](@ref).
- `return_sparsity`: Whether to also return the sparsity pattern of the hessian as the
  second return value.

All other keyword arguments are forwarded to [`build_function_wrapper`](@ref).
"""
function generate_cost_hessian(
        sys::System, opts::GeneratedFunctionOptions;
        simplify::Bool = false, sparse::Bool = false, return_sparsity::Bool = false
    )
    (; eval_expression, eval_module) = opts
    expression = expression_val(opts)
    wrap_gfw = wrap_gfw_val(opts)
    obj = cost(sys)
    dvs = flat_unknowns(sys)
    ps = reorder_parameters(sys)
    sparsity = nothing
    exprs = calculate_cost_hessian(sys; sparse, simplify)
    if sparse
        sparsity = similar(exprs, Float64)
    end
    res = build_function_wrapper(sys, exprs, [Any[dvs]; ps], BuildFunctionWrapperOptions(; u_arg = 1, codegen_function_options = opts.codegen))
    fn = maybe_compile_function(
        expression, wrap_gfw, (2, 2, is_split(sys)), res; eval_expression, eval_module
    )

    return return_sparsity ? (fn, sparsity) : fn
end

"""
    $(TYPEDSIGNATURES)

The residual `r` of the constraint `cstr` such that the constraint reads `r ~ 0` for an
`Equation` and `r ≲ 0` for an `Inequality`. For an array-valued constraint `r` is the
array residual; a scalar side of the constraint is broadcast against the array side.
"""
function constraint_residual(cstr::Union{Equation, Inequality})
    lhs = unwrap(cstr.lhs)
    rhs = unwrap(cstr.rhs)
    lsh = SU.shape(lhs)
    rsh = SU.shape(rhs)
    if !SU.is_array_shape(lsh) && !SU.is_array_shape(rsh)
        return unwrap(Symbolics.canonical_form(cstr).lhs)::SymbolicT
    end
    if SU.is_array_shape(lsh) && SU.is_array_shape(rsh) && size(lhs) != size(rhs)
        throw(
            ArgumentError(
                "The two sides of the constraint `$cstr` have different sizes \
                $(size(lhs)) and $(size(rhs))."
            )
        )
    end
    if cstr isa Inequality && cstr.relational_op != Symbolics.leq
        lhs, rhs = rhs, lhs
    end
    res = unwrap(broadcast(-, Symbolics.wrap(lhs), Symbolics.wrap(rhs)))::SymbolicT
    SU.shape(res) isa SU.Unknown &&
        throw(ArgumentError("Cannot lower the constraint `$cstr` of unknown size."))
    return res
end

"""
    $(TYPEDSIGNATURES)

The number of rows the constraint `cstr` contributes to the constraint function: `1` for
a scalar constraint and the number of elements for an array-valued one.
"""
function constraint_length(cstr::Union{Equation, Inequality})
    sh = SU.shape(constraint_residual(cstr))::SU.ShapeVecT
    return SU.is_array_shape(sh) ? prod(length, sh; init = 1) : 1
end

"""
    $(TYPEDSIGNATURES)

The residuals of the constraints of `sys` (see [`constraint_residual`](@ref)), one per
row of the constraint function. An array-valued constraint contributes one row per
element in column-major order, and the rows of all constraints follow the order of
`constraints(sys)`.

If `scalarize` is `true` the row of an array element is its scalarized expression, as
needed for symbolic differentiation and for the expression graph `cons_expr`, with
reductions over `dims` expanded by `expand_dims_reductions`. Otherwise it is the
unexpanded `r[i]` of the array residual `r`, so that generated code evaluates `r` once with
its array operations intact.
"""
function canonical_constraints(sys::System; scalarize::Bool = true)
    rows = SymbolicT[]
    for cstr in constraints(sys)
        res = constraint_residual(cstr)
        sh = SU.shape(res)
        if !SU.is_array_shape(sh)
            push!(rows, scalarize ? expand_dims_reductions(res) : res)
        elseif scalarize
            append!(rows, vec(collect(expand_dims_reductions(res))::Array{SymbolicT}))
        else
            for idxs in Iterators.product(sh...)
                args = SArgsT()
                push!(args, res)
                for i in idxs
                    push!(args, SConst(i))
                end
                push!(
                    rows, BSImpl.Term{VartypeT}(
                        getindex, args; type = eltype(symtype(res)), shape = SU.ShapeVecT()
                    )
                )
            end
        end
    end
    return rows
end

function collect_dims_reductions!(reductions::Vector{SymbolicT}, ex::SymbolicT)
    iscall(ex) || return reductions
    for arg in arguments(ex)
        collect_dims_reductions!(reductions, arg)
    end
    op = operation(ex)
    if op isa SU.Mapreducer && op.dims isa Int && !any(isequal(ex), reductions)
        push!(reductions, ex)
    end
    return reductions
end

function scalarized_dims_reduction(ex::SymbolicT)
    op = operation(ex)::SU.Mapreducer
    d = op.dims::Int
    xs = map(arguments(ex)) do arg
        SU.is_array_shape(SU.shape(arg)) ? collect(arg)::Array{SymbolicT} : arg
    end
    mapped_axes = axes(first(x for x in xs if x isa Array))
    nd = length(mapped_axes)
    # like Julia, `dims > ndims` reduces over a trailing singleton axis
    reduced_axis = d <= nd ? mapped_axes[d] : Base.OneTo(1)
    elements = Array{SymbolicT}(undef, Tuple(length.(SU.shape(ex)::SU.ShapeVecT)))
    for I in CartesianIndices(elements)
        acc = op.init
        for j in reduced_axis
            J = CartesianIndex(
                ntuple(nd) do i
                    i == d ? j : first(mapped_axes[i]) + I[i] - 1
                end
            )
            v = op.f((x isa Array ? x[J] : x for x in xs)...)
            acc = acc === nothing ? v : op.reduce(acc, v)
        end
        elements[I] = unwrap(acc)
    end
    return SConst(elements)
end

"""
    $(TYPEDSIGNATURES)

The residual `res` of a constraint (see [`constraint_residual`](@ref)) with every
reduction over `dims` (`mapreduce`, `sum`, `prod`, ... with `dims = d`) replaced by the
array of its reduced elements. Scalarizing the result gives the correct element
expressions; SymbolicUtils' own scalarization of such a reduction currently reduces over
every axis, which would silently corrupt the scalarized rows and their derivatives. This is
a workaround for https://github.com/JuliaSymbolics/SymbolicUtils.jl/issues/1093 and can be
removed once that is fixed.
"""
function expand_dims_reductions(res::SymbolicT)
    reductions = collect_dims_reductions!(SymbolicT[], res)
    isempty(reductions) && return res
    subs = Dict{SymbolicT, SymbolicT}()
    # `reductions` is innermost-first, so nested reductions are replaced before their parent
    for red in reductions
        subs[red] = scalarized_dims_reduction(substitute(red, subs))
    end
    return substitute(res, subs)
end

"""
    $(TYPEDSIGNATURES)

Generate the constraint function for a [`System`](@ref). It returns one row per scalar
constraint and one row per element of each array-valued constraint, in the order given by
[`canonical_constraints`](@ref).

# Keyword Arguments

$GENERATE_X_KWARGS

All other keyword arguments are forwarded to [`build_function_wrapper`](@ref).
"""
function generate_cons(sys::System, opts::GeneratedFunctionOptions)
    (; eval_expression, eval_module) = opts
    expression = expression_val(opts)
    wrap_gfw = wrap_gfw_val(opts)
    cons = canonical_constraints(sys; scalarize = false)
    dvs = flat_unknowns(sys)
    ps = reorder_parameters(sys)
    res = build_function_wrapper(sys, cons, [Any[dvs]; ps], BuildFunctionWrapperOptions(; u_arg = 1, codegen_function_options = opts.codegen))
    return maybe_compile_function(
        expression, wrap_gfw, (2, 2, is_split(sys)), res; eval_expression, eval_module
    )
end

"""
    $(TYPEDSIGNATURES)

Return the jacobian of the constraints of `sys` with respect to unknowns, with one row per
row of the constraint function (see [`canonical_constraints`](@ref)).

# Keyword arguments

- `simplify`, `sparse`: Forwarded to `Symbolics.jacobian`.
- `return_sparsity`: Whether to also return the sparsity pattern of the jacobian.
"""
function calculate_constraint_jacobian(
        sys::System; simplify = false, sparse = false,
        return_sparsity = false
    )
    cons = canonical_constraints(sys)
    dvs = flat_unknowns(sys)
    sparsity = nothing
    if sparse
        jac = Symbolics.sparsejacobian(cons, dvs; simplify)::AbstractSparseArray
        sparsity = similar(jac, Float64)
    else
        jac = Symbolics.jacobian(cons, dvs; simplify)
    end
    return return_sparsity ? (jac, sparsity) : jac
end

"""
    $(TYPEDSIGNATURES)

Generate the jacobian of the constraint function for a [`System`](@ref).

# Keyword Arguments

$GENERATE_X_KWARGS
- `simplify`, `sparse`: Forwarded to [`calculate_constraint_jacobian`](@ref).
- `return_sparsity`: Whether to also return the sparsity pattern of the jacobian as the
  second return value.

All other keyword arguments are forwarded to [`build_function_wrapper`](@ref).
"""
function generate_constraint_jacobian(
        sys::System, opts::GeneratedFunctionOptions;
        return_sparsity::Bool = false, simplify::Bool = false, sparse::Bool = false
    )
    (; eval_expression, eval_module) = opts
    expression = expression_val(opts)
    wrap_gfw = wrap_gfw_val(opts)
    dvs = flat_unknowns(sys)
    ps = reorder_parameters(sys)
    jac,
        sparsity = calculate_constraint_jacobian(
        sys; simplify, sparse, return_sparsity = true
    )
    res = build_function_wrapper(sys, jac, [Any[dvs]; ps], BuildFunctionWrapperOptions(; u_arg = 1, codegen_function_options = opts.codegen))
    fn = maybe_compile_function(
        expression, wrap_gfw, (2, 2, is_split(sys)), res; eval_expression, eval_module
    )
    return return_sparsity ? (fn, sparsity) : fn
end

"""
    $(TYPEDSIGNATURES)

Return the hessian of the constraints of `sys` with respect to unknowns.

# Keyword arguments

- `simplify`, `sparse`: Forwarded to `Symbolics.hessian`.
- `return_sparsity`: Whether to also return the sparsity pattern of the hessian.
"""
function calculate_constraint_hessian(
        sys::System; simplify = false, sparse = false, return_sparsity = false
    )
    cons = canonical_constraints(sys)
    dvs = flat_unknowns(sys)
    sparsity = nothing
    if sparse
        hess = map(cons) do cstr
            Symbolics.sparsehessian(cstr, dvs; simplify)::AbstractSparseArray
        end
        sparsity = similar.(hess, Float64)
    else
        hess = [Symbolics.hessian(cstr, dvs; simplify) for cstr in cons]
    end
    return return_sparsity ? (hess, sparsity) : hess
end

"""
    $(TYPEDSIGNATURES)

Generate the hessian of the constraint function for a [`System`](@ref).

# Keyword Arguments

$GENERATE_X_KWARGS
- `simplify`, `sparse`: Forwarded to [`calculate_constraint_hessian`](@ref).
- `return_sparsity`: Whether to also return the sparsity pattern of the hessian as the
  second return value.

All other keyword arguments are forwarded to [`build_function_wrapper`](@ref).
"""
function generate_constraint_hessian(
        sys::System, opts::GeneratedFunctionOptions;
        return_sparsity::Bool = false, simplify::Bool = false, sparse::Bool = false
    )
    (; eval_expression, eval_module) = opts
    expression = expression_val(opts)
    wrap_gfw = wrap_gfw_val(opts)
    dvs = flat_unknowns(sys)
    ps = reorder_parameters(sys)
    hess,
        sparsity = calculate_constraint_hessian(
        sys; simplify, sparse, return_sparsity = true
    )
    res = build_function_wrapper(sys, hess, [Any[dvs]; ps], BuildFunctionWrapperOptions(; u_arg = 1, codegen_function_options = opts.codegen))
    fn = maybe_compile_function(
        expression, wrap_gfw, (2, 2, is_split(sys)), res; eval_expression, eval_module
    )
    return return_sparsity ? (fn, sparsity) : fn
end

"""
    $(TYPEDSIGNATURES)

Generate the vector-valued objective function of a [`System`](@ref) for
`SciMLBase.MultiObjectiveOptimizationFunction`: it returns [`costs`](@ref) elementwise
instead of the scalar `consolidate`d [`cost`](@ref).

# Keyword Arguments

$GENERATE_X_KWARGS

All other keyword arguments are forwarded to [`build_function_wrapper`](@ref).
"""
function generate_multiobjective_cost(sys::System, opts::GeneratedFunctionOptions)
    (; eval_expression, eval_module) = opts
    expression = expression_val(opts)
    wrap_gfw = wrap_gfw_val(opts)
    objs = costs(sys)
    dvs = flat_unknowns(sys)
    ps = reorder_parameters(sys)
    res = build_function_wrapper(sys, objs, [Any[dvs]; ps], BuildFunctionWrapperOptions(; u_arg = 1, codegen_function_options = opts.codegen))
    return maybe_compile_function(
        expression, wrap_gfw, (2, 2, is_split(sys)), res; eval_expression, eval_module
    )
end

"""
    $(TYPEDSIGNATURES)

Return the jacobian of the objective vector of `sys` with respect to unknowns.

# Keyword arguments

- `simplify`, `sparse`: Forwarded to `Symbolics.jacobian`.
- `return_sparsity`: Whether to also return the sparsity pattern of the jacobian.
"""
function calculate_multiobjective_jacobian(
        sys::System; simplify = false, sparse = false,
        return_sparsity = false
    )
    objs = costs(sys)
    dvs = flat_unknowns(sys)
    sparsity = nothing
    if sparse
        jac = Symbolics.sparsejacobian(objs, dvs; simplify)::AbstractSparseArray
        sparsity = similar(jac, Float64)
    else
        jac = Symbolics.jacobian(objs, dvs; simplify)
    end
    return return_sparsity ? (jac, sparsity) : jac
end

"""
    $(TYPEDSIGNATURES)

Generate the jacobian function of the objective vector of `sys`, for the `jac` field of
`SciMLBase.MultiObjectiveOptimizationFunction`.

# Keyword Arguments

$GENERATE_X_KWARGS
- `simplify`, `sparse`: Forwarded to [`calculate_multiobjective_jacobian`](@ref).
- `return_sparsity`: Whether to also return the sparsity pattern of the jacobian as the
  second return value.

All other keyword arguments are forwarded to [`build_function_wrapper`](@ref).
"""
function generate_multiobjective_jacobian(
        sys::System, opts::GeneratedFunctionOptions;
        return_sparsity::Bool = false, simplify::Bool = false, sparse::Bool = false
    )
    (; eval_expression, eval_module) = opts
    expression = expression_val(opts)
    wrap_gfw = wrap_gfw_val(opts)
    dvs = flat_unknowns(sys)
    ps = reorder_parameters(sys)
    jac,
        sparsity = calculate_multiobjective_jacobian(
        sys; simplify, sparse, return_sparsity = true
    )
    res = build_function_wrapper(sys, jac, [Any[dvs]; ps], BuildFunctionWrapperOptions(; u_arg = 1, codegen_function_options = opts.codegen))
    fn = maybe_compile_function(
        expression, wrap_gfw, (2, 2, is_split(sys)), res; eval_expression, eval_module
    )
    return return_sparsity ? (fn, sparsity) : fn
end

"""
    $(TYPEDSIGNATURES)

Return the hessian of each objective of `sys` with respect to unknowns, as a vector of
hessian matrices.

# Keyword arguments

- `simplify`, `sparse`: Forwarded to `Symbolics.hessian`.
- `return_sparsity`: Whether to also return the sparsity pattern of each hessian.
"""
function calculate_multiobjective_hessian(
        sys::System; simplify = false, sparse = false, return_sparsity = false
    )
    objs = costs(sys)
    dvs = flat_unknowns(sys)
    sparsity = nothing
    if sparse
        hess = map(objs) do obj
            Symbolics.sparsehessian(obj, dvs; simplify)::AbstractSparseArray
        end
        sparsity = similar.(hess, Float64)
    else
        hess = [Symbolics.hessian(obj, dvs; simplify) for obj in objs]
    end
    return return_sparsity ? (hess, sparsity) : hess
end

"""
    $(TYPEDSIGNATURES)

Generate the hessian functions of the objectives of `sys`, for the `hess` field of
`SciMLBase.MultiObjectiveOptimizationFunction`: one generated function per objective,
in the order of [`costs`](@ref). In expression mode, a `vect` expression of them.

# Keyword Arguments

$GENERATE_X_KWARGS
- `simplify`, `sparse`: Forwarded to [`calculate_multiobjective_hessian`](@ref).
- `return_sparsity`: Whether to also return the sparsity pattern of each hessian as the
  second return value.

All other keyword arguments are forwarded to [`build_function_wrapper`](@ref).
"""
function generate_multiobjective_hessian(
        sys::System, opts::GeneratedFunctionOptions;
        return_sparsity::Bool = false, simplify::Bool = false, sparse::Bool = false
    )
    (; eval_expression, eval_module) = opts
    expression = expression_val(opts)
    wrap_gfw = wrap_gfw_val(opts)
    dvs = flat_unknowns(sys)
    ps = reorder_parameters(sys)
    hess,
        sparsity = calculate_multiobjective_hessian(
        sys; simplify, sparse, return_sparsity = true
    )
    fns = map(hess) do H
        res = build_function_wrapper(sys, H, [Any[dvs]; ps], BuildFunctionWrapperOptions(; u_arg = 1, codegen_function_options = opts.codegen))
        maybe_compile_function(
            expression, wrap_gfw, (2, 2, is_split(sys)), res; eval_expression, eval_module
        )
    end
    fn = expression == Val{true} ? Expr(:vect, fns...) : fns
    return return_sparsity ? (fn, sparsity) : fn
end

"""
    $(TYPEDSIGNATURES)

Calculate the jacobian of the equations of `sys` with respect to the inputs.

# Keyword arguments

- `simplify`, `sparse`: Forwarded to `Symbolics.jacobian`.
"""
function calculate_control_jacobian(
        sys::AbstractSystem;
        sparse = false, simplify = false
    )
    rhs = [eq.rhs for eq in full_equations(sys)]
    ctrls = default_codegen_inputs(sys)

    if sparse
        jac = sparsejacobian(rhs, ctrls, simplify = simplify)
    else
        jac = jacobian(rhs, ctrls, simplify = simplify)
    end

    return jac
end

"""
    $(TYPEDSIGNATURES)

Generate the jacobian function of the equations of `sys` with respect to the inputs.

# Keyword arguments

$GENERATE_X_KWARGS
- `simplify`, `sparse`: Forwarded to [`calculate_constraint_hessian`](@ref).

All other keyword arguments are forwarded to [`build_function_wrapper`](@ref).
"""
function generate_control_jacobian(
        sys::AbstractSystem, opts::GeneratedFunctionOptions;
        simplify::Bool = false, sparse::Bool = false
    )
    (; eval_expression, eval_module) = opts
    expression = expression_val(opts)
    wrap_gfw = wrap_gfw_val(opts)
    dvs = flat_unknowns(sys)
    ps = parameters(sys; initial_parameters = true)
    jac = calculate_control_jacobian(sys; simplify = simplify, sparse = sparse)
    p = reorder_parameters(sys, ps)
    res = build_function_wrapper(sys, jac, [Any[dvs]; p; Any[get_iv(sys)]], BuildFunctionWrapperOptions(; u_arg = 1, codegen_function_options = opts.codegen))
    return maybe_compile_function(
        expression, wrap_gfw, (2, 3, is_split(sys)), res; eval_expression, eval_module
    )
end

"""
Assert that the buffer handed to a sparse in-place parameter jacobian has exactly the
sparsity pattern the function was generated for, mirroring [`assert_jac_length_header`](@ref).
"""
function assert_paramjac_length_header(pjac::AbstractSparseArray)
    return identity,
        function add_header(expr)
            body = Let([Assignment(:_, term(assert_jac_length, expr.args[1], findnz(pjac)[1:2]...))], expr.body, true)
            return Func(expr.args, [], body)
    end
end

"""
    $(TYPEDSIGNATURES)

The parameters with respect to which [`calculate_paramjac`](@ref) differentiates, in the
order they index the columns of the result.

For a split system this is the tunable portion of `MTKParameters`, scalarized. For a
non-split system it is every parameter of `sys`, since the parameter object is then a flat
vector containing all of them.
"""
function paramjac_parameters(sys::AbstractSystem)
    ps = parameters(sys; initial_parameters = true)
    # `flatten = false` keeps the tunable buffer in slot 1 even when it is empty. With the
    # default `flatten = true` an empty tunable buffer is dropped and slot 1 would silently
    # be the initials buffer instead. `reorder_parameters` returns no buffers at all for an
    # empty `ps`, so that case is guarded rather than indexed.
    cols = isempty(ps) ? SymbolicT[] : reorder_parameters(sys, ps; flatten = false)[1]
    pvars = SymbolicT[]
    for p in cols
        if symbolic_type(p) == ArraySymbolic()
            append!(pvars, vec(collect(Symbolics.scalarize(p))))
        else
            push!(pvars, p)
        end
    end
    return pvars
end

"""
    $(TYPEDSIGNATURES)

Calculate the jacobian of the equations of `sys` with respect to its parameters, `df/dp`.

`pJ[i, j]` is the derivative of equation `i` of `full_equations(sys)` with respect to entry
`j` of `SciMLStructures.canonicalize(SciMLStructures.Tunable(), p)[1]`, where `p` is the
parameter object of a problem built from `sys`. For `split = true` (the default) that array
is the tunable portion of `MTKParameters`, already flattened, so parameters outside the
tunable portion (`tunable = false`, integer-valued, nonnumeric, discrete and `Initial(...)`
parameters) have no column, and array parameters occupy consecutive column-major columns.
For `split = false` there is no index cache and `p` is a plain vector, so the columns are
every parameter in `parameters(sys; initial_parameters = true)` order, including
non-tunable and `Initial(...)` parameters. Array parameters are scalarized into one column
each, so that correspondence is exact only for a system whose parameters are all scalars;
a non-split system with array parameters cannot currently be turned into a problem anyway.

The column order is the parameter-buffer order, which is not the order in which the
parameters were declared. Use [`reorder_dimension_by_tunables`](@ref) with `dim = 2` to
permute the columns into a chosen order, e.g.
`reorder_dimension_by_tunables(sys, pJ, [a, b, c]; dim = 2)`.

# Keyword arguments

- `simplify`, `sparse`: Forwarded to `Symbolics.jacobian`/`Symbolics.sparsejacobian`.
- `ps`: The parameters with respect to which the jacobian should be computed.

A parameter that is only reached through a registered function with no derivative rule
leaves an unexpanded `Differential` in the result, which generates a function returning
`Num` rather than a number. `calculate_jacobian` has the same limitation for a registered
function of an unknown.
"""
function calculate_paramjac(
        sys::AbstractSystem;
        sparse = false, simplify = false, ps = paramjac_parameters(sys)
    )
    check_symbolic_ad_allowed(sys)
    # `Symbolics.jacobian` treats a delayed unknown `x(t - τ)` as opaque, so the column of
    # a delay parameter would come out zero instead of `∂f/∂τ`. That is the right answer
    # for `calculate_jacobian`, which holds the history fixed, but not here.
    if is_dde(sys)
        throw(
            ArgumentError(
                "`calculate_paramjac` does not support systems with delays, since the \
                column of a delay parameter would silently be zero."
            )
        )
    end
    rhs = SymbolicT[eq.rhs for eq in full_equations(sys)]

    if sparse
        return sparsejacobian(rhs, ps; simplify)
    else
        return jacobian(rhs, ps; simplify)
    end
end

"""
    $(TYPEDSIGNATURES)

Generate the parameter-jacobian function for the equations of `sys`. The generated function
has the signature `pJ = f(u, p, t)` (out-of-place) and `f(pJ, u, p, t)` (in-place),
matching the `paramjac` field of a `SciMLBase.ODEFunction`. For a time-independent system
the `t` argument is omitted.

See [`calculate_paramjac`](@ref) for the meaning of the columns of `pJ`.

# Keyword Arguments

$GENERATE_X_KWARGS
- `simplify`, `sparse`: Forwarded to [`calculate_paramjac`](@ref). A `sparse` in-place
  function writes into the `nzval` of its output and therefore requires a
  `SparseMatrixCSC` buffer with exactly the generated sparsity pattern. Pass
  `checkbounds = true` to assert that at runtime.
- `checkbounds`: Whether to check the sparsity pattern of the output buffer at runtime if
  `sparse`. Also forwarded to `build_function_wrapper`.

All other keyword arguments are forwarded to [`build_function_wrapper`](@ref).
"""
function generate_paramjac(
        sys::AbstractSystem, opts::GeneratedFunctionOptions;
        simplify::Bool = false, sparse::Bool = false
    )
    (; eval_expression, eval_module, compiler_options) = opts
    expression = expression_val(opts)
    wrap_gfw = wrap_gfw_val(opts)
    pvars = paramjac_parameters(sys)
    if isempty(pvars)
        throw(
            ArgumentError(
                "Cannot generate a parameter jacobian for a system with no tunable \
                parameters. `calculate_paramjac` returns an empty matrix for such a \
                system, which cannot be compiled into an out-of-place function."
            )
        )
    end
    dvs = flat_unknowns(sys)
    pjac = calculate_paramjac(sys; simplify, sparse, ps = pvars)
    p = reorder_parameters(sys)
    if sparse && opts.codegen.checkbounds
        # the in-place function writes into `nzval` positionally, so a buffer with a
        # different pattern is filled with values in the wrong cells
        wrap_code = assert_paramjac_length_header(pjac)
    else
        wrap_code = (identity, identity)
    end
    args = Any[dvs]
    append!(args, p)
    nargs = 2
    if is_time_dependent(sys)
        push!(args, get_iv(sys))
        nargs = 3
    end
    res = build_function_wrapper(
        sys, pjac, args, BuildFunctionWrapperOptions(;
            u_arg = 1,
            codegen_function_options = setproperties(opts.codegen, (; wrap_code))
        )
    )
    return maybe_compile_function(
        expression, wrap_gfw, (2, nargs, is_split(sys)), res;
        compiler_options, eval_expression, eval_module
    )
end

function generate_rate_function(js::System, rate)
    p = reorder_parameters(js)
    return build_function_wrapper(
        js, rate, [Any[flat_unknowns(js)]; p; Any[get_iv(js)]],
        BuildFunctionWrapperOptions(;
            u_arg = 1,
            codegen_function_options = Symbolics.CodegenFunctionOptions(;
                expression = Val{true},
                iip_config = (true, false)
            )
        )
    )[1]
end

function generate_affect_function(js::System, affect; kwargs...)
    return compile_equational_affect(affect, js; checkvars = false, kwargs...)
end

function assemble_vrj(
        js, vrj, unknowntoid; eval_expression = false, eval_module = @__MODULE__
    )
    rate = eval_or_rgf(generate_rate_function(js, vrj.rate); eval_expression, eval_module)
    rate = GeneratedFunctionWrapper{(2, 3, is_split(js))}(rate, nothing)
    outputvars = (value(affect.lhs) for affect in vrj.affect!)
    outputidxs = [unknowntoid[var] for var in outputvars]
    affect = generate_affect_function(js, vrj.affect!; eval_expression, eval_module)
    return VariableRateJump(rate, affect; save_positions = vrj.save_positions)
end

function assemble_crj(
        js, crj, unknowntoid; eval_expression = false, eval_module = @__MODULE__
    )
    rate = eval_or_rgf(generate_rate_function(js, crj.rate); eval_expression, eval_module)
    rate = GeneratedFunctionWrapper{(2, 3, is_split(js))}(rate, nothing)
    outputvars = (value(affect.lhs) for affect in crj.affect!)
    outputidxs = [unknowntoid[var] for var in outputvars]
    affect = generate_affect_function(js, crj.affect!; eval_expression, eval_module)
    return ConstantRateJump(rate, affect)
end

# assemble a numeric MassActionJump from a MT symbolics MassActionJumps
function assemble_maj(majv::Vector{U}, unknowntoid, pmapper) where {U <: MassActionJump}
    rs = [numericrstoich(maj.reactant_stoch, unknowntoid) for maj in majv]
    ns = [numericnstoich(maj.net_stoch, unknowntoid) for maj in majv]
    return MassActionJump(
        rs, ns; param_mapper = pmapper, nocopy = true,
        scale_rates = false, rescale_rates_on_update = false
    )
end

function numericrstoich(mtrs::Vector{Pair{V, W}}, unknowntoid) where {V, W}
    rs = Vector{Pair{Int, W}}()
    for (wspec, stoich) in mtrs
        spec = value(wspec)
        if !iscall(spec) && _iszero(spec)
            push!(rs, 0 => stoich)
        else
            push!(rs, unknowntoid[spec] => stoich)
        end
    end
    sort!(rs)
    return rs
end

function numericnstoich(mtrs::Vector{Pair{V, W}}, unknowntoid) where {V, W}
    ns = Vector{Pair{Int, W}}()
    for (wspec, stoich) in mtrs
        spec = value(wspec)
        !iscall(spec) && _iszero(spec) &&
            error("Net stoichiometry can not have a species labelled 0.")
        push!(ns, unknowntoid[spec] => stoich)
    end
    return sort!(ns)
end

function is_atomic_inside_indexed(x::SymbolicT)
    return SU.default_is_atomic(x) && isequal(split_indexed_var(x)[1], x)
end

struct CheckInvalidAndTrackNamespaced
    simplevars::AtomicArraySet{Dict{SymbolicT, Nothing}}
    dervars::Set{SymbolicT}
    ns_map::Dict{SymbolicT, SymbolicT}
    namespace_subs::Dict{SymbolicT, SymbolicT}
    present_dervars::Set{SymbolicT}
    iv::Union{SymbolicT, Nothing}
    throw::Bool
end

function (pred::CheckInvalidAndTrackNamespaced)(x::SymbolicT)
    isatomic1 = SU.default_is_atomic(x) || is_symstruct_field(x)
    isatomic1 || return false

    newx = get(pred.ns_map, x, nothing)
    if newx !== nothing
        pred.namespace_subs[x] = newx
        x = newx
    end
    arrx, _ = split_indexed_var(x)
    iv = pred.iv
    if iv isa SymbolicT
        Moshi.Match.@match arrx begin
            BSImpl.Term(f, args) && if f isa SymbolicT && iscall(args[1]) end => begin
                arrx = f(iv)
            end
            _ => nothing
        end
    end
    arrx in pred.simplevars && return true
    # `simplevars` keys struct variables on the whole record, so also try the record.
    split_field_access(arrx)[1] in pred.simplevars && return true
    # A record is present when all of its leaves are, as an array is when its elements
    # are. Codegen rebuilds it from them.
    if Symbolics.issymstruct(arrx) && all(in(pred.simplevars), record_leaves(arrx))
        return true
    end
    if x in pred.dervars
        push!(pred.present_dervars, x)
        return true
    end
    if pred.throw
        Base.throw(ArgumentError("Symbol $x is not present in the system."))
    end
    return false
end

struct NamespaceMap
    value::Dict{SymbolicT, SymbolicT}
end

function should_invalidate_mutable_cache_entry(::Type{NamespaceMap}, patch::NamedTuple)
    return haskey(patch, :name) || haskey(patch, :observed) || haskey(patch, :unknowns) ||
        haskey(patch, :ps) || haskey(patch, :systems)
end

function _build_namespace_map(sys)
    ns_map = Dict{SymbolicT, SymbolicT}(renamespace(sys, eq.lhs) => eq.lhs for eq in observed(sys))
    for sym in unknowns(sys)
        ns_map[renamespace(sys, sym)] = sym
        if iscall(sym) && operation(sym) === getindex
            ns_map[renamespace(sys, arguments(sym)[1])] = arguments(sym)[1]
        end
    end
    for sym in parameters(sys; initial_parameters = true)
        ns_map[renamespace(sys, sym)] = sym
        if iscall(sym) && operation(sym) === getindex
            ns_map[renamespace(sys, arguments(sym)[1])] = arguments(sym)[1]
        end
    end
    return ns_map
end

function get_namespace_map(sys)
    if sys isa System && iscomplete(sys)
        cached = check_mutable_cache(sys, NamespaceMap, NamespaceMap, nothing)
        cached isa NamespaceMap && return cached.value
        m = _build_namespace_map(sys)
        store_to_mutable_cache!(sys, NamespaceMap, NamespaceMap(m))
        return m
    end
    return _build_namespace_map(sys)
end

"""
    build_explicit_observed_function(sys, ts; kwargs...) -> Function(s)

Generates a function that computes the observed value(s) `ts` in the system `sys`, while making the assumption that there are no cycles in the equations.

## Arguments
- `sys`: The system for which to generate the function
- `ts`: The symbolic observed values whose value should be computed

## Keywords
- `return_inplace = Val(false)`: If true and the observed value is a vector, then return both the in place and out of place methods. Can take boolean `true` or `false` values, but `Val(true)` or `Val(false)` is preferred.
- `expression = false`: Generates a Julia `Expr`` computing the observed value if `expression` is true
- `eval_expression = false`: If true and `expression = false`, evaluates the returned function in the module `eval_module`
- `output_type = Array` the type of the array generated by a out-of-place vector-valued function
- `param_only = false` if true, only allow the generated function to access system parameters
- `inputs = nothing` additinoal symbolic variables that should be provided to the generated function
- `disturbance_inputs = nothing` symbolic variables representing unknown disturbance inputs (removed from parameters, not added as function arguments)
- `known_disturbance_inputs = nothing` symbolic variables representing known disturbance inputs (removed from parameters, added as function arguments)
- `checkbounds`: whether to check bounds when destructuring parameters (defaults to
  `false`, i.e. generated code is wrapped in `@inbounds`)
- `throw = true` if true, throw an error when generating a function for `ts` that reference variables that do not exist.
- `wrap_delays = is_dde(sys)`: Whether to add an argument for the history function and use
  it to calculate all delayed variables.

## Returns

The return value will be either:
* a single function `f_oop` if the input is a scalar or if the input is a Vector but `return_inplace` is false
* the out of place and in-place functions `(f_ip, f_oop)` if `return_inplace` is true and the input is a `Vector`

The function(s) `f_oop` (and potentially `f_ip`) will be:
* `RuntimeGeneratedFunction`s by default,
* A Julia `Expr` if `expression` is true,
* A directly evaluated Julia function in the module `eval_module` if `eval_expression` is true and `expression` is false.

The signatures will be of the form `g(...)` with arguments:

- `output` for in-place functions
- `unknowns` if `param_only` is `false`
- `inputs` if `inputs` is an array of symbolic inputs that should be available in `ts`
- `p...` unconditionally; note that in the case of `MTKParameters` more than one parameters argument may be present, so it must be splatted
- `t` if the system is time-dependent; for example systems of nonlinear equations will not have `t`
- `known_disturbance_inputs` if provided; these are disturbance inputs that are known and provided as arguments

For example, a function `g(op, unknowns, p..., inputs, t, known_disturbances)` will be the in-place function generated if `return_inplace` is true, `ts` is a vector,
an array of inputs `inputs` is given, `known_disturbance_inputs` is provided, and `param_only` is false for a time-dependent system.
"""
Base.@nospecializeinfer function build_explicit_observed_function(
        sys, @nospecialize(ts), opts::GeneratedFunctionOptions;
        inputs = nothing,
        disturbance_inputs = nothing,
        known_disturbance_inputs = nothing,
        disturbance_argument = false,
        output_type = Array,
        ps = parameters(sys; initial_parameters = true),
        return_inplace = Val(false),
        param_only = false,
        throw = true,
        wrap_delays = is_dde(sys) && !param_only,
        force_time_independent = false
    )
    (; eval_expression, eval_module, compiler_options) = opts
    expression = expression_val(opts)
    if inputs === nothing
        inputs = ()
    else
        inputs = vec(unwrap_vars(inputs))
    end
    if disturbance_inputs === nothing
        disturbance_inputs = ()
    else
        disturbance_inputs = vec(unwrap_vars(disturbance_inputs))
    end
    if known_disturbance_inputs === nothing
        known_disturbance_inputs = ()
    else
        known_disturbance_inputs = vec(unwrap_vars(known_disturbance_inputs))
    end
    ps::Vector{SymbolicT} = vec(unwrap_vars(ps))
    # TODO: cleanup
    is_tuple = ts isa Tuple
    if is_tuple
        ts = collect(ts)
        output_type = Tuple
    end

    ts = unwrap(ts)
    if !(ts isa Union{SymbolicT, Symbol})
        ts = unwrap_vars(ts)
    end

    allsyms = all_symbols(sys)
    if symbolic_type(ts) == NotSymbolic() && ts isa AbstractArray
        ts = map(x -> symbol_to_symbolic(sys, x; allsyms), ts)
    else
        ts = symbol_to_symbolic(sys, ts; allsyms)
    end

    namespace_subs = Dict{SymbolicT, SymbolicT}()
    ns_map = get_namespace_map(sys)
    allsyms = as_atomic_array_set(unknowns(sys))
    foreach(Base.Fix1(push_as_atomic_array!, allsyms), observables(sys))
    foreach(Base.Fix1(push_as_atomic_array!, allsyms), parameters(sys; initial_parameters = true))
    foreach(Base.Fix1(push_as_atomic_array!, allsyms), bound_parameters(sys))
    union!(allsyms, independent_variables(sys))
    dervars = Set{SymbolicT}()
    if isscheduled(sys)
        sched::Schedule = get_schedule(sys)
        for (k, _) in sched.dummy_sub
            push!(dervars, default_toterm(k))
        end
    else
        for eq in equations(sys)
            isdiffeq(eq) || continue
            x = only(arguments(eq.lhs))
            if SU.is_array_shape(SU.shape(x))
                # `D(u[2:4])` has no single `toterm` name; the derivatives that can be
                # requested are those of its elements.
                dop = operation(eq.lhs)::Union{Differential, Shift}
                for idx in SU.stable_eachindex(x)
                    push!(dervars, default_toterm(dop(x[idx])))
                end
            else
                push!(dervars, default_toterm(eq.lhs))
            end
        end
    end
    pred = CheckInvalidAndTrackNamespaced(
        allsyms, dervars, ns_map, namespace_subs,
        Set{SymbolicT}(), get_iv(sys), throw
    )
    iv = has_iv(sys) ? get_iv(sys) : nothing
    if ts isa SymbolicT
        SU.query(pred, ts)
    else
        for x in ts
            SU.query(pred, x)
        end
    end
    ts = substitute(ts, namespace_subs)

    dvs = if param_only
        ()
    else
        (flat_unknowns(sys),)
    end
    if inputs isa Vector{SymbolicT}
        ps = setdiff(ps, inputs) # Inputs have been converted to parameters by io_preprocessing, remove those from the parameter list
        inputs = (inputs,)
    end
    # Handle backward compatibility for disturbance_argument
    if disturbance_argument
        Base.depwarn(
            "The `disturbance_argument` keyword argument is deprecated. Use `known_disturbance_inputs` instead. " *
                "For `disturbance_argument=true`, pass `known_disturbance_inputs=disturbance_inputs, disturbance_inputs=nothing`. " *
                "For `disturbance_argument=false`, use `disturbance_inputs` as before.",
            :build_explicit_observed_function
        )
        if known_disturbance_inputs !== ()
            error("Cannot specify both `disturbance_argument=true` and `known_disturbance_inputs`")
        end
        known_disturbance_inputs = disturbance_inputs
        disturbance_inputs = nothing
    end

    # Remove disturbance inputs from parameters (both known and unknown)
    if disturbance_inputs isa Vector{SymbolicT}
        # Disturbance inputs may or may not be included as inputs, depending on disturbance_argument
        ps = setdiff(ps, disturbance_inputs)
    end
    if known_disturbance_inputs isa Vector{SymbolicT}
        ps = setdiff(ps, known_disturbance_inputs)
        known_disturbance_inputs = (known_disturbance_inputs,)
    end
    rps::ReorderedParametersT = reorder_parameters(sys, ps)
    iv = if is_time_dependent(sys) && !force_time_independent
        (get_iv(sys),)
    else
        ()
    end
    args = (dvs..., inputs..., rps..., iv..., known_disturbance_inputs...)
    p_start = length(dvs) + length(inputs) + 1
    p_end = length(dvs) + length(inputs) + length(rps)
    fns = build_function_wrapper(
        sys, ts, collect(Any, args), BuildFunctionWrapperOptions(;
            p_start, p_end,
            output_type, wrap_delays, codegen_function_options = opts.codegen
        )
    )::NTuple{2, Expr}
    if expression === Val{true}
        return (return_inplace isa Val{true} || return_inplace isa Bool && return_inplace) ? fns : fns[1]
    end

    oop = eval_or_rgf(fns[1]; eval_expression, eval_module, compiler_options)
    iip = eval_or_rgf(fns[2]; eval_expression, eval_module, compiler_options)
    f = GeneratedFunctionWrapper{
        (
            p_start + wrap_delays, length(args) - length(rps) + 1 + wrap_delays, is_split(sys),
        ),
    }(
        oop, iip
    )
    return (return_inplace isa Val{true} || return_inplace isa Bool && return_inplace) ? (f, f) : f
end

struct CachedLinearAb
    A::SparseMatrixCSC{SymbolicT, Int}
    b::Vector{SymbolicT}
end

function should_invalidate_mutable_cache_entry(::Type{CachedLinearAb}, patch::NamedTuple)
    return haskey(patch, :eqs) || haskey(patch, :observed) || haskey(patch, :unknowns)
end

struct NotAffineError <: Exception
    rhs::SymbolicT
    var::SymbolicT
end

function Base.showerror(io::IO, err::NotAffineError)
    return print(
        io, """
        System is not linear. Equation $(0 ~ err.rhs) is not linear in unknown \
        $(err.var).
        """
    )
end

"""
    $(TYPEDSIGNATURES)

Return matrix `A` and vector `b` such that the system `sys` can be represented as
`A * x = b` where `x` is `unknowns(sys)`.

# Keyword arguments

- `sparse`: return a sparse `A`.
- `throw`: whether to throw an error if the system is not affine.
"""
function calculate_A_b(sys::System; sparse = false, throw = true)
    cached_ab = check_mutable_cache(sys, CachedLinearAb, Union{CachedLinearAb, NotAffineError}, nothing)
    if cached_ab isa CachedLinearAb
        return sparse ? cached_ab.A : collect(cached_ab.A), cached_ab.b
    elseif cached_ab isa NotAffineError
        throw || return nothing
        Base.throw(cached_ab)
    end
    fulleqs = full_equations(sys)
    rhss = SymbolicT[]
    sizehint!(rhss, length(fulleqs))
    for eq in fulleqs
        # mtkcompile makes this `0 ~ rhs` which typically ends up giving
        # unknowns negative coefficients. If given the equations `A * x ~ b`
        # it will simplify to `0 ~ b - A * x`. Thus this negation usually leads
        # to more comprehensible user API.
        push!(rhss, -eq.rhs)
    end
    dvs = flat_unknowns(sys)
    I = Int[]
    J = Int[]
    V = SymbolicT[]
    b = Vector{SymbolicT}(undef, length(rhss))
    query_predicate = in(Set{SymbolicT}(dvs))
    ir = get_irstructure(sys)
    # `linear_expansion` caches values based on `var`. This loop ordering helps
    # avoid invalidating the cache frequently.
    for (j, var) in enumerate(dvs)
        lex = get_linear_expander_for!(sys, var, true)
        for (i, resid) in enumerate(rhss)
            p, q, islinear = lex(resid)
            # An equation such as `0 ~ 1 + x * y` will return `(x, 1, true)` for `y`.
            # Check that `p` doesn't contain unknowns to avoid this.
            SU.populate_ir!(ir, p)
            if !islinear || SU.query(query_predicate, ir, p)
                err = NotAffineError(fulleqs[i].rhs, var)
                store_to_mutable_cache!(sys, CachedLinearAb, err)
                throw || return nothing
                Base.throw(err)
            end
            if !SU._iszero(p)
                push!(I, i)
                push!(J, j)
                push!(V, p)
            end
            rhss[i] = q
        end
    end
    for i in eachindex(rhss)
        # negate because `resid` is the residual on the LHS
        b[i] = -rhss[i]
    end

    A = SparseArrays.sparse(I, J, V, length(rhss), length(dvs))

    store_to_mutable_cache!(sys, CachedLinearAb, CachedLinearAb(A, b))
    if !sparse
        A = collect(A)
    end
    return A, b
end

"""
    $(TYPEDSIGNATURES)

Given a system `sys` and the `A` from [`calculate_A_b`](@ref) generate the function that
updates `A` given the parameter object.

# Keyword arguments

$GENERATE_X_KWARGS

All other keyword arguments are forwarded to [`build_function_wrapper`](@ref).
"""
function generate_update_A(
        sys::System, A::AbstractMatrix, opts::GeneratedFunctionOptions; cachesyms = ()
    )
    (; eval_expression, eval_module, compiler_options) = opts
    expression = expression_val(opts)
    wrap_gfw = wrap_gfw_val(opts)
    ps = reorder_parameters(sys)

    regions = SU.RegionsT()
    values = Symbolics.SArgsT()
    N = size(A, 1)
    push!(regions, SU.ShapeVecT((1:N, 1:size(A, 2))))
    push!(values, SU.Fill(last(regions))(Symbolics.COMMON_ZERO))
    for i in axes(A, 1), j in axes(A, 2)
        v = A[i, j]
        SU._iszero(v) && continue
        push!(regions, SU.ShapeVecT((i:i, j:j)))
        push!(values, Symbolics.SConst([v;;]))
    end
    A = SU.ArrayMaker{VartypeT}(regions, values; shape = first(regions))

    res = build_function_wrapper(
        sys, A, [Any[]; ps; collect(cachesyms)], BuildFunctionWrapperOptions(;
            p_start = 1, n_param_buffers = length(ps),
            codegen_function_options = setproperties(opts.codegen, (; similarto = typeof(A)))
        )
    )
    return maybe_compile_function(
        expression, wrap_gfw, (1, 1, is_split(sys)), res;
        compiler_options, eval_expression, eval_module
    )
end

struct DiagonalAMatrixWrapper{O, F <: GeneratedFunctionWrapper}
    f::F

    function DiagonalAMatrixWrapper(f::GeneratedFunctionWrapper{Tuple{P1, P2, P3}}) where {P1, P2, P3}
        return new{P2, typeof(f)}(f)
    end
end

function DiagonalAMatrixWrapper(f::Expr)
    return Expr(:call, DiagonalAMatrixWrapper, f)
end

function (f::DiagonalAMatrixWrapper{OOPArgs})(out::Diagonal, args::Vararg{Any, OOPArgs}) where {OOPArgs}
    f.f(parent(out), args...)
    return nothing
end
function (f::DiagonalAMatrixWrapper{OOPArgs})(args::Vararg{Any, OOPArgs}) where {OOPArgs}
    return Diagonal(f.f(args...))
end

function generate_update_A(
        sys::System, A::Diagonal{SymbolicT, Vector{SymbolicT}},
        opts::GeneratedFunctionOptions; cachesyms = ()
    )
    (; eval_expression, eval_module, compiler_options) = opts
    expression = expression_val(opts)
    wrap_gfw = wrap_gfw_val(opts)
    ps = reorder_parameters(sys)

    res = build_function_wrapper(
        sys, parent(A), [Any[]; ps; collect(cachesyms)], BuildFunctionWrapperOptions(;
            p_start = 1, n_param_buffers = length(ps),
            codegen_function_options = setproperties(opts.codegen, (; similarto = Vector{SymbolicT}))
        )
    )
    return DiagonalAMatrixWrapper(
        maybe_compile_function(
            expression, wrap_gfw, (1, 1, is_split(sys)), res;
            compiler_options, eval_expression, eval_module
        )
    )
end

struct BandedAMatrixWrapper{O, F <: GeneratedFunctionWrapper}
    f::F
    nrows::Int
    bands::NTuple{2, Int}

    function BandedAMatrixWrapper(f::GeneratedFunctionWrapper{Tuple{P1, P2, P3}}, nr, bands) where {P1, P2, P3}
        return new{P2, typeof(f)}(f, nr, bands)
    end
end

function BandedAMatrixWrapper(f::Expr, nr::Int, bands::NTuple{2, Int})
    return Expr(:call, BandedAMatrixWrapper, f, nr, bands)
end

function (f::BandedAMatrixWrapper{OOPArgs})(out::BandedMatrix, args::Vararg{Any, OOPArgs}) where {OOPArgs}
    f.f(parent(out), args...)
    return nothing
end
function (f::BandedAMatrixWrapper{OOPArgs})(args::Vararg{Any, OOPArgs}) where {OOPArgs}
    return BandedMatrices._BandedMatrix(f.f(args...), f.nrows, f.bands...)
end

function generate_update_A(
        sys::System, A::BandedMatrix{SymbolicT, Matrix{SymbolicT}},
        opts::GeneratedFunctionOptions; cachesyms = ()
    )
    (; eval_expression, eval_module, compiler_options) = opts
    expression = expression_val(opts)
    wrap_gfw = wrap_gfw_val(opts)
    ps = reorder_parameters(sys)

    parA = parent(A)
    for i in eachindex(parA)
        isassigned(parA, i) && continue
        parA[i] = Symbolics.COMMON_ZERO
    end
    res = build_function_wrapper(
        sys, parA, [Any[]; ps; collect(cachesyms)], BuildFunctionWrapperOptions(;
            p_start = 1, n_param_buffers = length(ps),
            codegen_function_options = setproperties(opts.codegen, (; similarto = Matrix{SymbolicT}))
        )
    )
    return BandedAMatrixWrapper(
        maybe_compile_function(
            expression, wrap_gfw, (1, 1, is_split(sys)), res;
            compiler_options, eval_expression, eval_module
        ), size(A, 1), BandedMatrices.bandwidths(A)
    )
end

"""
    $(TYPEDSIGNATURES)

Given a system `sys` and the `b` from [`calculate_A_b`](@ref) generate the function that
updates `b` given the parameter object.

# Keyword arguments

$GENERATE_X_KWARGS

All other keyword arguments are forwarded to [`build_function_wrapper`](@ref).
"""
function generate_update_b(
        sys::System, b::AbstractVector, opts::GeneratedFunctionOptions; cachesyms = ()
    )
    (; eval_expression, eval_module, compiler_options) = opts
    expression = expression_val(opts)
    wrap_gfw = wrap_gfw_val(opts)
    ps = reorder_parameters(sys)

    regions = SU.RegionsT()
    values = Symbolics.SArgsT()
    N = length(b)
    push!(regions, SU.ShapeVecT((1:N,)))
    push!(values, SU.Fill(last(regions))(Symbolics.COMMON_ZERO))
    for i in axes(b, 1)
        v = b[i]
        SU._iszero(v) && continue
        push!(regions, SU.ShapeVecT((i:i,)))
        push!(values, Symbolics.SConst([v]))
    end
    b = SU.ArrayMaker{VartypeT}(regions, values; shape = first(regions))

    res = build_function_wrapper(
        sys, b, [Any[]; ps; collect(cachesyms)], BuildFunctionWrapperOptions(;
            p_start = 1, n_param_buffers = length(ps),
            codegen_function_options = setproperties(opts.codegen, (; similarto = typeof(b)))
        )
    )
    return maybe_compile_function(
        expression, wrap_gfw, (1, 1, is_split(sys)), res;
        compiler_options, eval_expression, eval_module
    )
end
"""
    generate_custom_function(
        sys::AbstractSystem, exprs, dvs = flat_unknowns(sys), ps = parameters(sys); kwargs...
    )

Generate a function to evaluate `exprs`. `exprs` is a symbolic expression or
array of symbolic expressions involving symbolic variables in `sys`. If `split = true` was
passed to [`complete`](@ref), [`mtkcompile`](@ref), or [`@mtkcompile`](@ref), `p` is an
`MTKParameters` object.

# Arguments

- `sys::AbstractSystem`: A completed system that owns the symbolic variables.
- `exprs`: A symbolic expression or array of expressions to evaluate.
- `dvs = flat_unknowns(sys)`: State variables supplied as `u`.
- `ps = parameters(sys)`: Parameters supplied as `p`.

# Keywords

- `expression = Val{true}`: Return generated expression(s) when `Val{true}`, or callable
  function(s) when `Val{false}`.
- `eval_expression = false`: Evaluate generated expressions in `eval_module` rather than
  using `RuntimeGeneratedFunctions`.
- `eval_module = @__MODULE__`: Module in which expressions are evaluated when
  `eval_expression = true`.
- `cachesyms = ()`: Symbols supplied as cache arguments to the generated function.
- `kwargs...`: Code-generation options forwarded to `Symbolics.CodegenFunctionOptions`.

# Returns

- Generated expression(s) or callable function(s). Time-dependent functions accept
  `f(u, p, t)` or `f(du, u, p, t)`; time-independent functions omit `t`.

# Examples

```julia
using ModelingToolkitBase

@independent_variables t
@variables x(t)
sys = complete(System(Equation[], t, [x], []; name = :sys))
f = generate_custom_function(sys, x; expression = Val(false))
f([1.0], MTKParameters(sys, []), 0.0)
```
"""
function generate_custom_function(
        sys::AbstractSystem, exprs, dvs, ps, opts::GeneratedFunctionOptions;
        cachesyms::Tuple = ()
    )
    (; eval_expression, eval_module) = opts
    expression = expression_val(opts)
    if !iscomplete(sys)
        error("A completed system is required. Call `complete` or `mtkcompile` on the system.")
    end
    p = reorder_parameters(sys, unwrap.(ps))
    isscalar = !(exprs isa AbstractArray)
    fnexpr = if is_time_dependent(sys)
        build_function_wrapper(
            sys, exprs,
            [Any[dvs]; p; collect(cachesyms); Any[get_iv(sys)]],
            BuildFunctionWrapperOptions(;
                u_arg = 1, n_param_buffers = length(p),
                codegen_function_options = opts.codegen
            )
        )
    else
        build_function_wrapper(
            sys, exprs,
            [Any[dvs]; p],
            BuildFunctionWrapperOptions(;
                u_arg = 1,
                codegen_function_options = opts.codegen
            )
        )
    end
    if expression == Val{true}
        return fnexpr
    end
    if SU.is_array_shape(SU.shape(unwrap(exprs)))
        return eval_or_rgf.(fnexpr; eval_expression, eval_module)
    else
        return eval_or_rgf(fnexpr[1]; eval_expression, eval_module)
    end
end
