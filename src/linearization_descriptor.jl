"""
    $(TYPEDEF)

The counterpart of [`PreparedJacobian`](@ref) that `linearization_function` uses for
`descriptor = true`. It is called with the same arguments and returns the jacobian as a
`SparseMatrixCSC`. The coefficients of the rows that are affine in the unknowns and inputs
are generated from their symbolic form; the other rows are differentiated with AD, only with
respect to the variables they contain.

# Fields

$(TYPEDFIELDS)
"""
struct SymbolicJacobian{T, F, J}
    """
    The sparsity pattern, holding the index of each nonzero in `[coefficients; vec(jacobian)]`.
    """
    pattern::SparseMatrixCSC{Int, Int}
    """
    Function `(p, t) -> coefficients` of the affine rows.
    """
    coefficients::F
    """
    `PreparedJacobian` of the [`RestrictedFunction`](@ref) of the other rows, or `nothing`.
    """
    jac::J
end

function (sj::SymbolicJacobian{T})(x, args...) where {T}
    coeffs = sj.coefficients(args[end - 1].data, args[end].data)
    jac = sj.jac === nothing ? T[] : sj.jac(x[sj.jac.f.cols], DI.Constant(x), args...)
    nc = length(coeffs)
    (; m, n, colptr, rowval, nzval) = sj.pattern
    # `jac` may be sparse and is only indexed at the nonzeros
    vals = T[k <= nc ? coeffs[k] : jac[k - nc] for k in nzval]
    return SparseMatrixCSC(m, n, copy(colptr), copy(rowval), vals)
end

_matrix_type(::SymbolicJacobian, ::Type{T}) where {T} = SparseMatrixCSC{T, Int}

_num_rows(pj::PreparedJacobian) = length(pj.buf)
_num_rows(sj::SymbolicJacobian) = size(sj.pattern, 1)

"""
    $(TYPEDEF)

The in-place function `fn` as a function of the elements `cols` of its first argument. The
full first argument is passed after them.

# Fields

$(TYPEDFIELDS)
"""
struct RestrictedFunction{F}
    fn::F
    cols::Vector{Int}
end

function (rf::RestrictedFunction)(du, v, x, args...)
    xv = copyto!(similar(v, length(x)), x)
    xv[rf.cols] = v
    rf.fn(du, xv, args...)
    return du
end

# `entries` are the `(row, column, coefficient)`s of the affine rows, and `reads` the
# `(row, column)`s of the variables in the other rows `rows`, which `fn(du, x, args...)`
# evaluates.
function SymbolicJacobian{T}(sys, entries, reads, dims, fn, rows, autodiff, x, args...) where {T}
    cols = sort!(unique(last.(reads)))
    jac = if isempty(reads)
        nothing
    else
        rf = RestrictedFunction(fn, cols)
        PreparedJacobian{true}(rf, Vector{T}(undef, length(rows)), autodiff, x[cols], DI.Constant(x), args...)
    end
    inds = LinearIndices((length(rows), length(cols)))
    readinds = [length(entries) + inds[searchsortedfirst(rows, i), searchsortedfirst(cols, j)] for (i, j) in reads]
    pattern = sparse(
        Int[getindex.(entries, 1); first.(reads)], Int[getindex.(entries, 2); last.(reads)],
        Int[eachindex(entries); readinds], dims...
    )
    coefficients = _parameter_function(sys, SymbolicT[e[3] for e in entries])
    return SymbolicJacobian{T, typeof(coefficients), typeof(jac)}(pattern, coefficients, jac)
end

# `(p, t) -> values of exprs`. The out-of-place function of `build_function_wrapper` is not
# chunked, and its compile time grows faster than its length, so long lists are generated in
# chunks. Each chunk unpacks only the parameters it reads, directly or through a binding:
# unpacking all of them in every chunk is quadratic in the size of the system. The parameters
# of a system completed with `split = false` are positional, so there all of them are passed.
const PARAMETER_FUNCTION_CHUNK = 500

function _parameter_function(sys, exprs)
    isempty(exprs) && return Returns(Float64[])
    binds = bindings(sys)
    ps = parameters(sys; initial_parameters = true)
    issplit = get_index_cache(sys) !== nothing
    fs = map(Iterators.partition(exprs, PARAMETER_FUNCTION_CHUNK)) do chunk
        used = Set{SymbolicT}()
        todo = reduce(vcat, map(collect ∘ _symbols_of, chunk))
        while !isempty(todo)
            v = split_indexed_var(pop!(todo))[1]
            v in used && continue
            push!(used, v)
            haskey(binds, v) && append!(todo, _symbols_of(binds[v]))
        end
        chunkps = issplit ? filter(in(used), ps) : ps
        generate_custom_function(sys, collect(chunk), SymbolicT[], chunkps; expression = Val{false})[1]
    end
    return (p, t) -> reduce(vcat, [f(Float64[], p, t) for f in fs])
end

# The variables of `ex`, with operator terms such as `Pre(x)` kept whole, and those of
# symbolic array indices, such as `i` in `a[i]`.
function _symbols_of(ex)
    vs = Set{SymbolicT}()
    SU.search_variables!(vs, ex; is_atomic = OperatorIsAtomic{SU.Operator}())
    for v in collect(vs)
        SU.iscall(v) && SU.operation(v) === getindex &&
            foreach(i -> union!(vs, _symbols_of(i)), SU.arguments(v)[2:end])
    end
    return vs
end

# The coefficients of `ex` in the variables `keys(cols)` and the remainder if `ex` is affine
# in them, else `nothing`. The expression is taken term by term: expanding a long sum whole,
# such as the current balance of a node with many branches, costs its length per variable.
# A derivative free of the variables does not show affinity (that of `sign(x)` is zero).
function _affine_coefficients(sys, ex, cols)
    coeffs = Dict{SymbolicT, SymbolicT}()
    remainder = Symbolics.COMMON_ZERO
    for term in (SU.isadd(ex) ? SymbolicT[a for a in SU.arguments(ex)] : SymbolicT[ex])
        for v in _symbols_of(term)
            haskey(cols, v) || continue
            a, term, islinear = get_linear_expander_for!(sys, v, true)(term)
            islinear && !any(in(keys(cols)), _symbols_of(a)) || return nothing
            coeffs[v] = haskey(coeffs, v) ? unwrap(coeffs[v] + a) : a
        end
        any(in(keys(cols)), _symbols_of(term)) && return nothing
        remainder = unwrap(remainder + term)
    end
    return filter!(!SU._iszero ∘ last, coeffs), remainder
end

"""
    $(TYPEDSIGNATURES)

Return the [`SymbolicJacobian`](@ref)s of the rows `exprs` with respect to the unknowns of
`sys` and to `inputs`, and the pair of the indices of the affine rows and the function
`(p, t) -> values` of their remainders. `wrap` is whether to call the function of the rows
that are not affine through function wrappers.
"""
function _symbolic_jacobians(sys, exprs, inputs, wrap, autodiff, u::Vector{T}, inputvals, p, t) where {T}
    nx = length(u)
    vars = SymbolicT[unknowns(sys); inputs]
    cols = Dict{SymbolicT, Int}(v => j for (j, v) in enumerate(vars))
    elements = Dict{SymbolicT, Vector{Int}}()
    for (v, j) in cols
        push!(get!(() -> Int[], elements, split_indexed_var(v)[1]), j)
    end
    binds = bindings(sys)
    known = Set{SymbolicT}(parameters(sys; initial_parameters = true))
    push!(known, get_iv(sys))
    everything = collect(eachindex(vars))
    # The columns that the array, parameter or other symbol `v`, which is not in `vars`, may
    # depend on. An array depends on its elements if all of them are in `vars`; a symbol that
    # is not resolved may depend on everything.
    dependencies = Dict{SymbolicT, Vector{Int}}()
    function hidden_columns(v)
        v = split_indexed_var(v)[1]
        haskey(dependencies, v) && return dependencies[v]
        return dependencies[v] = if haskey(elements, v)
            sh = SU.shape(v)
            complete = !(sh isa SU.Unknown) && prod(length, sh; init = 1) == length(elements[v])
            complete ? elements[v] : everything
        elseif haskey(binds, v)
            unique(Iterators.flatten(columns(b) for b in _symbols_of(binds[v])))
        else
            v in known ? Int[] : everything
        end
    end
    columns(v) = haskey(cols, v) ? [cols[v]] : hidden_columns(v)

    entries = (Tuple{Int, Int, SymbolicT}[], Tuple{Int, Int, SymbolicT}[])
    reads = (Tuple{Int, Int}[], Tuple{Int, Int}[])
    affine_rows = Int[]
    remainders = SymbolicT[]
    for (i, ex) in enumerate(exprs)
        syms = _symbols_of(ex)
        hidden = any(v -> !haskey(cols, v) && !isempty(hidden_columns(v)), syms)
        affine = hidden ? nothing : _affine_coefficients(sys, ex, cols)
        if affine === nothing
            for j in unique(Iterators.flatten(columns(v) for v in syms))
                j <= nx ? push!(reads[1], (i, j)) : push!(reads[2], (i, j - nx))
            end
        else
            coeffs, remainder = affine
            for (v, c) in coeffs
                j = cols[v]
                j <= nx ? push!(entries[1], (i, j, c)) : push!(entries[2], (i, j - nx, c))
            end
            push!(affine_rows, i)
            push!(remainders, remainder)
        end
    end
    # Only the rows that are not affine are evaluated with dual numbers.
    rows = setdiff(eachindex(exprs), affine_rows)
    fn = if isempty(rows)
        nothing
    else
        opts = GeneratedFunctionOptions(; expression = Val{false})
        observed_fn = build_explicit_observed_function(sys, exprs[rows], opts)
        wrap ? SciMLBase.wrapfun_iip(SciMLBase.Void{Any}(observed_fn), (u, u, p, t)) : SciMLBase.Void(observed_fn)
    end
    m = length(exprs)
    cu, cp, ct = DI.Constant(u), DI.Constant(p), DI.Constant(t)
    u_jac = SymbolicJacobian{T}(sys, entries[1], reads[1], (m, nx), fn, rows, autodiff, u, cp, ct)
    p_jac = SymbolicJacobian{T}(
        sys, entries[2], reads[2], (m, length(inputs)), HPFun(fn, setp_oop(sys, inputs)), rows,
        autodiff, inputvals, cu, cp, ct
    )
    return u_jac, p_jac, (affine_rows, _parameter_function(sys, remainders))
end

# The unreduced system of the blocks `lin` returned by `linfun`. `g` and `h` are the Taylor
# constants of the equations and outputs at the operating point, taken from the exact
# remainders in the rows known to be affine.
function _descriptor_system(linfun, lin)
    (; f_x, f_z, g_x, g_z, f_u, g_u, h_x, h_z, x, p, t) = lin
    A = [f_x f_z; g_x g_z]
    B = [f_u; g_u]
    C = [h_x h_z]
    D = lin.h_u
    isdifferential = LinearAlgebra.Diagonal(eltype(A)[ones(size(f_x, 1)); zeros(size(g_z, 1))])
    E = convert(typeof(A), isdifferential)

    g = zeros(eltype(A), size(A, 1))
    x === nothing || linfun.prob.f(g, x, p, t)
    h = zeros(eltype(D), size(D, 1))
    linfun.h(h, x, p, t)
    order = [linfun.diff_idxs; linfun.alge_idxs]
    if x !== nothing
        g[order] -= A * x[order]
        h -= C * x[order]
    end
    input_vals = _linearization_input_vals(linfun, p)
    if input_vals !== nothing
        g[order] -= B * input_vals
        h -= D * input_vals
    end
    if linfun.affine_constants !== nothing
        for (constants, (rows, remainders)) in zip((g, h), linfun.affine_constants)
            constants[rows] = remainders(p, t)
        end
    end
    return (; E, A, B, C, D, g = g[order], h)
end
