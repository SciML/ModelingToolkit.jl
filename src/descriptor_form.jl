"""
    $(TYPEDEF)

The sparse descriptor form of (part of) a system, built by
`DescriptorForm(sys, inputs, outputs; ...)`. `E, A, B, C, D = ds(p)` returns the matrices as `SparseMatrixCSC`s for the parameter values
`p` (an `MTKParameters`, a map of parameter values, or nothing for the values `ds` was built
with), and `ds.g(t, p)` the forcing vector. Only the nonzero values are recomputed, so a
parameter change needs no rebuild.

# Fields

$(TYPEDFIELDS)
"""
struct DescriptorForm{S, P, W, F, G}
    """The system the form was extracted from."""
    system::S
    """The state `x`: the columns of `E`, `A` and `C`."""
    unknowns::Vector{SymbolicT}
    """The inputs `u`: the columns of `B` and `D`."""
    inputs::Vector{SymbolicT}
    """The outputs `y`: the rows of `C` and `D`."""
    outputs::Vector{SymbolicT}
    """The equations of the rows of `E`, `A`, `B` and `g`."""
    equations::Vector{Equation}
    """Indices of the rows that are not affine and were linearised at the operating point."""
    linearized::Vector{Int}
    """The parameter object used when no parameters are passed."""
    p::P
    """The values of `[x; u]` at the operating point (zero without one)."""
    op::W
    """The forcing vector, called as `g(t)` or `g(t, p)`."""
    g::G
    # the patterns of E, A, B, C, D, holding the index of each nonzero in the values of `f`
    patterns::NTuple{5, SparseMatrixCSC{Int, Int}}
    f::F
end

"""
    $(TYPEDEF)

The forcing vector `g` of a [`DescriptorForm`](@ref), called as `g(t)` or `g(t, p)`.
"""
struct DescriptorForcing{S, P, W, F}
    system::S
    p::P
    op::W
    rows::Vector{Int}
    nrows::Int
    f::F
end

# `v`, refused if it holds an integer that its float type would round.
function exact_integer(v)
    v isa AbstractArray && return map(exact_integer, v)
    v isa Integer && !(v isa Bool) && float(v) != v &&
        throw(ArgumentError(lazy"The integer $v is not exactly representable as $(typeof(float(v))); pass it as a wider number."))
    return v
end

function descriptor_parameters(sys, p0, p)
    p === nothing && return p0
    p isa MTKParameters && return p
    return SymbolicIndexingInterface.remake_buffer(sys, p0, [k for (k, _) in p], [exact_integer(v) for (_, v) in p])
end

function (g::DescriptorForcing)(t, p = nothing)
    vals = g.f(g.op, descriptor_parameters(g.system, g.p, p), t)
    gvec = zeros(float(eltype(vals)), g.nrows)
    gvec[g.rows] .= vals
    return gvec
end

function (ds::DescriptorForm)(p = nothing)
    vals = ds.f(ds.op, descriptor_parameters(ds.system, ds.p, p), false)
    T = float(eltype(vals))
    return map(S -> SparseMatrixCSC(size(S)..., copy(S.colptr), copy(S.rowval), T.(vals[S.nzval])), ds.patterns)
end

# `(w, p, t) -> exprs`. The out-of-place function of `build_function_wrapper` is not chunked,
# and its compile time grows faster than its length, so long lists are generated in chunks.
const DESCRIPTOR_CHUNK = 500

function descriptor_function(sys, exprs, dvs, ps)
    isempty(exprs) && return Returns(Float64[])
    binds = bindings(sys)
    psset = Set{SymbolicT}(ps)
    fs = map(Iterators.partition(exprs, DESCRIPTOR_CHUNK)) do chunk
        # Each chunk takes only the parameters it reads, directly, as an array element or
        # through a binding: unpacking every parameter in every chunk is quadratic in size.
        used = Set{SymbolicT}()
        todo = reduce(vcat, map(collect ∘ symbols_of, chunk))
        while !isempty(todo)
            v = split_indexed_var(pop!(todo))[1]
            v in used && continue
            push!(used, v)
            haskey(binds, v) && append!(todo, symbols_of(binds[v]))
        end
        chunkps = SymbolicT[p for p in used if p in psset]
        generate_custom_function(sys, collect(chunk), dvs, chunkps; expression = Val{false})[1]
    end
    return (w, p, t) -> reduce(vcat, [f(w, p, t) for f in fs])
end

# The variables of `ex`, with operator terms such as `D(x)` or `Pre(x)` kept whole, and
# those of symbolic array indices, such as `i` in `a[i]`.
function symbols_of(ex)
    vs = Set{SymbolicT}()
    SU.search_variables!(vs, ex; is_atomic = OperatorIsAtomic{SU.Operator}())
    for v in collect(vs)
        SU.iscall(v) && SU.operation(v) === getindex &&
            foreach(i -> union!(vs, symbols_of(i)), SU.arguments(v)[2:end])
    end
    return vs
end

function undeclared(ex, allowed)
    return [v for v in symbols_of(ex) if !(v in allowed || split_indexed_var(v)[1] in allowed)]
end

# The nonzero derivatives of `r` with respect to the variables in `varset`, taken term by
# term: differentiating a long sum whole, such as the current balance of a node with many
# branches, costs its length for every variable, as in `Symbolics.sparsejacobian`.
function row_jacobian(r, varset)
    jac = Dict{SymbolicT, SymbolicT}()
    terms = SU.isadd(r) ? SymbolicT[a for a in SU.arguments(r)] : SymbolicT[r]
    for term in terms, v in symbols_of(term)
        v in varset || continue
        c = unwrap(expand_derivatives(Differential(v)(term), false; throw_no_derivative = true))
        jac[v] = haskey(jac, v) ? unwrap(jac[v] + c) : c
    end
    return filter!(!SU._iszero ∘ last, jac)
end

# The coefficients of `r` in the variables of `varset` if `r` is affine in them, else
# `nothing`, peeled term by term with the cached `LinearExpander`s; a constant derivative
# alone does not show affinity (`sign(x)` differentiates to zero).
function affine_coefficients(sys, r, varset)
    jac = Dict{SymbolicT, SymbolicT}()
    for term in (SU.isadd(r) ? SymbolicT[a for a in SU.arguments(r)] : SymbolicT[r])
        for v in symbols_of(term)
            v in varset || continue
            a, term, islinear = get_linear_expander_for!(sys, v, true)(term)
            islinear && !any(in(varset), symbols_of(a)) || return nothing
            jac[v] = haskey(jac, v) ? unwrap(jac[v] + a) : a
        end
        any(in(varset), symbols_of(term)) && return nothing
    end
    return filter!(!SU._iszero ∘ last, jac)
end

zero_map(vs) = Dict{SymbolicT, SymbolicT}(v => COMMON_ZERO for v in vs)

function scalars(v)
    v = unwrap(v)
    return SU.is_array_shape(SU.shape(v)) ? SymbolicT[v[i] for i in SU.stable_eachindex(v)] : SymbolicT[v]
end

"""
    DescriptorForm(sys, inputs, outputs; unknowns = nothing, op = nothing, check_compatibility = true)

Extract the sparse descriptor form

```math
E x' = A x + B u + g(t, p), \\qquad y = C x + D u
```

of the time-dependent system `sys`, with `E`, `A`, `B`, `C` and `D` free of the independent
variable and of `x` (they may depend on parameters). `sys` is either compiled with
`mtkcompile` (possibly `mtkcompile(sys; inputs, outputs)`) or only completed with
`complete(sys)`, in which case its equations may be in any user form. The rows follow
`full_equations(sys)`: `E`, `A` and `B` are the sparse Jacobians of the residuals
`rhs - lhs` with respect to `x'`, `x` and `u` (`E` negated), and `g` is the remainder. No
dense matrix is formed and `E` is returned as is: it is singular when the system has
algebraic equations.

Returns `ds` with `E, A, B, C, D = ds(p)` and `g = ds.g(t, p)`. [`descriptor_form`](@ref) is
the same function.

# Arguments

- `inputs`: the inputs `u`, scalar unknowns of `sys` or inputs that
  `mtkcompile(sys; inputs)` turned into parameters. They are excluded from `x`.
- `outputs`: the outputs `y`, affine in `x` and `u` once the observed equations are
  substituted. Array outputs are scalarized.

# Keyword arguments

- `unknowns = nothing`: the unknowns of the block, a subset of the unknowns of `sys`;
  `nothing` means all of them. Only the equations whose unknowns all lie in the block form
  rows, so the block may have fewer rows than unknowns.
- `op = nothing`: an operating point, a map from unknowns (and optionally inputs and
  parameters) to values. If given, an equation that is not affine is linearised at `op`
  and `x' = 0`: `E`, `A` and `B` hold its Jacobian there and `g` its Taylor constant.
  Unknowns missing from `op` take their initial values, inputs zero. Parameters in `op`
  become the default parameter values.
- `check_compatibility = true`: refuse systems with jumps, noise, poissonians or events.

The matrices take the number type of the parameters and of `op`.

# Limits

These are refused with an error naming the offending equation, output or input:

- systems with jumps (including Poisson processes that `mtkcompile` converts to jumps),
  noise, poissonians or events, systems without an independent variable, and systems
  completed with `split = false`;
- inputs that are arrays or array elements, given twice, or neither unknowns of `sys` nor
  inputs that `mtkcompile` turned into parameters;
- any operator other than a first derivative of an unknown (input derivatives, higher
  derivatives, shifts, `Pre`), and any symbol that is not an unknown, input or parameter
  (such as a delayed state or a brownian);
- coefficients depending on the independent variable, or (without `op`) on `x`, `u` or
  `x'`; with `op`, equations not affine in `x'` with coefficients free of `x'`, and
  derivatives in `op`; a function without a derivative rule throws when linearised;
- integer parameter or operating values that their float type would round;
- outputs that are not of the form `C x + D u`.

# Examples

```julia
using ModelingToolkit
using ModelingToolkit: t_nounits as t, D_nounits as D

@parameters R = 1.0 C = 1.0
@variables v(t) = 0.0 u(t) [input = true] y(t) [output = true]
@named rc = System([C * D(v) ~ (u - v) / R, y ~ v], t)
ds = DescriptorForm(mtkcompile(rc; inputs = [u], outputs = [y]), [u], [y])
E, A, B, Cy, Dy = ds()
```
"""
function DescriptorForm(
        sys::AbstractSystem, inputs, outputs; unknowns = nothing, op = nothing,
        check_compatibility = true
    )
    iscomplete(sys) || throw(ArgumentError("`DescriptorForm` requires a completed system: call `complete` or `mtkcompile` on it."))
    get_index_cache(sys) === nothing && throw(ArgumentError("`DescriptorForm` requires a system completed with `split = true` (the default)."))
    if check_compatibility
        for check in (check_time_dependent, check_no_jumps, check_no_noise, check_no_poissonians)
            check(sys, DescriptorForm)
        end
        isempty(continuous_events(sys)) && isempty(discrete_events(sys)) ||
            throw(SystemCompatibilityError("`DescriptorForm` cannot represent the events of the system."))
    end
    iv = get_iv(sys)
    inputs = SymbolicT[unwrap(u) for u in inputs]
    flat = unique(flat_unknowns(sys))
    flatset = Set{SymbolicT}(flat)
    compiled_inputs = Set{SymbolicT}(unwrap.(get_inputs(sys)))
    badinputs = filter(inputs) do u
        SU.is_array_shape(SU.shape(u)) || split_indexed_var(u)[2] || count(isequal(u), inputs) > 1 ||
            !(u in flatset || is_parameter(sys, u) && u in compiled_inputs)
    end
    isempty(badinputs) || throw(ArgumentError(lazy"The inputs must be distinct scalar unknowns of the system, or inputs that `mtkcompile(sys; inputs)` turned into parameters; refused: $(join(unique(badinputs), \", \"))."))

    inputset = Set{SymbolicT}(inputs)
    allx = SymbolicT[x for x in flat if !(x in inputset)]
    xs = allx
    if unknowns !== nothing
        block = Set{SymbolicT}(mapreduce(scalars, vcat, unknowns; init = SymbolicT[]))
        issubset(block, flatset) || throw(ArgumentError(lazy"`unknowns` must be unknowns of the system; not found: $(join(setdiff(block, flatset), \", \"))."))
        xs = filter(in(block), allx)
    end
    dxs = Differential(iv).(allx)
    vars = [dxs; allx; inputs]
    varset = Set{SymbolicT}(vars)
    dxset = Set{SymbolicT}(dxs)
    # matrix (1 to 3 for E, A, B) and column of each variable; out-of-block unknowns have none
    cols = Dict{SymbolicT, Tuple{Int, Int}}(u => (3, k) for (k, u) in enumerate(inputs))
    for (k, x) in enumerate(xs)
        cols[x] = (2, k)
        cols[Differential(iv)(x)] = (1, k)
    end
    ps = SymbolicT[p for p in parameters(sys; initial_parameters = true) if !(p in inputset)]
    allowed = union(varset, ps, keys(bindings(sys)), (iv,))

    eqs = full_equations(sys)
    resids = SymbolicT[unwrap(eq.rhs - eq.lhs) for eq in eqs]
    refused = String[]
    for (eq, r) in zip(eqs, resids)
        bad = undeclared(r, allowed)
        isempty(bad) || push!(refused, "$eq (contains $(join(bad, ", ")))")
    end
    isempty(refused) || throw(ArgumentError(LazyString("Of the operators, only first derivatives of unknowns are supported, and every other symbol must be an unknown, input or parameter of the system:\n  ", join(refused, "\n  "))))

    # entries[k]: (row, column, value) of the nonzeros of E, A, B, C, D
    entries = ntuple(_ -> Tuple{Int, Int, SymbolicT}[], Val(5))
    rows = Int[]
    linearized = Int[]
    gexprs = Tuple{Int, SymbolicT}[]
    for i in eachindex(eqs)
        rowvars = filter(in(varset), collect(symbols_of(resids[i])))
        all(in(keys(cols)), rowvars) || continue
        push!(rows, i)
        row = length(rows)
        jac = affine_coefficients(sys, resids[i], varset)
        lin = jac === nothing
        if lin && op === nothing
            push!(refused, "$(eqs[i]) is not affine in the unknowns, inputs and derivatives")
            continue
        end
        if lin && affine_coefficients(sys, resids[i], dxset) === nothing
            push!(refused, "$(eqs[i]) is not affine in the derivatives, which linearisation at x' = 0 requires")
            continue
        end
        lin && (push!(linearized, row); jac = row_jacobian(resids[i], varset))
        dxzero = zero_map(filter(in(dxset), rowvars))
        gex = resids[i]
        for (v, c) in jac
            k, col = cols[v]
            if lin
                c = unwrap(substitute(c, dxzero))
                k == 1 || (gex -= c * v)
            end
            iv in symbols_of(c) && push!(refused, "$(eqs[i]) (the coefficient $c of $v depends on $iv)")
            push!(entries[k], (row, col, k == 1 ? -c : c))
        end
        gex = unwrap(substitute(gex, lin ? dxzero : zero_map(rowvars)))
        SU._iszero(gex) || push!(gexprs, (row, gex))
    end

    outputs = mapreduce(scalars, vcat, outputs; init = SymbolicT[])
    ys = SymbolicT[unwrap(substitute_observed(sys, y)) for y in outputs]
    for (k, y) in enumerate(ys)
        bad = [undeclared(y, allowed); filter(in(dxset), collect(symbols_of(y)))]
        rem = unwrap(substitute(y, zero_map(filter(in(varset), symbols_of(y)))))
        if !isempty(bad)
            push!(refused, "output $(outputs[k]) = $y (contains $(join(bad, ", ")))")
            continue
        end
        SU._iszero(rem) || push!(refused, "output $(outputs[k]) = $y has the remainder $rem")
        jac = affine_coefficients(sys, y, varset)
        jac === nothing && (push!(refused, "output $(outputs[k]) = $y is not affine in the unknowns and inputs"); continue)
        for (v, c) in jac
            if haskey(cols, v) && !any(w -> w in varset || isequal(w, iv), symbols_of(c))
                m, col = cols[v]
                push!(entries[m + 2], (k, col, c))
            else
                push!(refused, "output $(outputs[k]) = $y (the coefficient $c of $v)")
            end
        end
    end
    isempty(refused) || throw(ArgumentError(LazyString("Not of the descriptor form E * x' = A * x + B * u + g(", iv, ", p), y = C * x + D * u, with E, A, B, C, D free of ", iv, " and the unknowns:\n  ", join(unique(refused), "\n  "))))

    # the variables the linearised rows are evaluated at, and their values
    wvars = SymbolicT[]
    w0 = Float64[]
    # inputs are zero unless `op` says otherwise (`mtkcompile` binds input parameters to `missing`)
    pmap = SymmapT()
    foreach(u -> pmap[u] = convert(SymbolicT, 0), inputs)
    if op !== nothing
        derivs = [k for (k, _) in op if isdifferential(unwrap(k))]
        isempty(derivs) || throw(ArgumentError(lazy"The operating point `op` takes no derivatives (equations are linearised at x' = 0); refused: $(join(derivs, \", \"))."))
        for (k, v) in op
            write_possibly_indexed_array!(pmap, unwrap(k), convert(SymbolicT, unwrap(exact_integer(v))), COMMON_NOTHING)
        end
        needed = Set{SymbolicT}()
        for ex in Iterators.flatten(([c for (_, _, c) in entries[k]] for k in 1:3))
            union!(needed, symbols_of(ex))
        end
        foreach(((_, ex),) -> union!(needed, symbols_of(ex)), gexprs)
        wvars = filter(in(needed), [xs; inputs])
        opmap = build_operating_point(sys, pmap)
        evaluate_varmap!(get_irstructure(sys), AADSubWrapper(opmap), wvars; allow_symbolic = true)
        w0 = map(wvars) do v
            val = SU.unwrap_const(get_possibly_indexed(opmap, v, COMMON_NOTHING))
            val isa Number || throw(ArgumentError(lazy"The operating point `op` needs one numeric value for $v, found $val."))
            # integer arithmetic in the generated functions would overflow
            val isa Integer ? float(val) : val
        end
    end
    sizes = (
        (length(rows), length(xs)), (length(rows), length(xs)), (length(rows), length(inputs)),
        (length(ys), length(xs)), (length(ys), length(inputs)),
    )
    offsets = cumsum((0, map(length, entries)...))
    patterns = ntuple(5) do k
        sparse(Int[e[1] for e in entries[k]], Int[e[2] for e in entries[k]], offsets[k] .+ eachindex(entries[k]), sizes[k]...)
    end
    f = descriptor_function(sys, reduce(vcat, [last.(e) for e in entries]), wvars, ps)
    p0 = MTKParameters(sys, pmap)
    g = DescriptorForcing(sys, p0, w0, first.(gexprs), length(rows), descriptor_function(sys, last.(gexprs), wvars, ps))
    return DescriptorForm(sys, xs, inputs, outputs, eqs[rows], linearized, p0, w0, g, patterns, f)
end

"""
    descriptor_form(sys, inputs, outputs; unknowns = nothing, op = nothing, check_compatibility = true)

The same as [`DescriptorForm(sys, inputs, outputs; ...)`](@ref DescriptorForm).
"""
descriptor_form(sys::AbstractSystem, inputs, outputs; kwargs...) = DescriptorForm(sys, inputs, outputs; kwargs...)

# The largest number of unknowns for which `method = :auto` reduces a sparse `A` to Hessenberg form.
const HESSENBERG_MAX = 100

"""
    $(TYPEDEF)

The transfer function `G(s) = C (sE - A)^{-1} B + D` of a [`DescriptorForm`](@ref), built by
`G = DescriptorTransfer(ds, p = nothing; method = :auto)` for the parameter values `p` (as
for `ds(p)`) and evaluated at a complex `s` as `G(s)`, a matrix of size outputs by inputs.

- `method = :sparse` factorizes the sparse `sE - A` at every `s`.
- `method = :hessenberg` reduces `A` once, densely, to the upper Hessenberg `H = Q' A Q`
  with `LinearAlgebra.hessenberg`, so that every `G(s)` is a Hessenberg solve, O(n^2) for
  `n` unknowns. The reduction costs O(n^2) memory and O(n^3) time, since the Hessenberg
  form of a sparse `A` is dense: it pays off for many frequencies and a modest `n`. It
  needs `E = I` and LAPACK number types; a general `E` would need the Hessenberg-triangular reduction of LAPACK
  `gghrd`, which `LinearAlgebra` does not wrap, and is refused.
- `method = :auto` takes the Hessenberg path when it can and either `n ≤ $HESSENBERG_MAX`
  or at least half of `A` is nonzero, and the sparse path otherwise. Measured on Julia
  1.12, the Hessenberg path is faster from about 10 frequencies on for a sparse `A` of 100
  unknowns, slower at any count for an RLC ladder of 500 or more, and faster at every count
  (including one) for a dense `A` of 10 to 2000 unknowns. Build `G` once and reuse it.

The fields `E`, `A`, `B`, `C` and `D` hold the form `G` evaluates: for the Hessenberg path
`E = I`, `A = H`, `B = Q' B` and `C = C Q`.
"""
struct DescriptorTransfer{EM, AM, BM, CM, DM}
    E::EM
    A::AM
    B::BM
    C::CM
    D::DM
end

function DescriptorTransfer(ds::DescriptorForm, p = nothing; method = :auto)
    return descriptor_transfer(ds(p)..., method)
end

function descriptor_transfer(E, A, B, C, D, method)
    method in (:auto, :sparse, :hessenberg) || throw(ArgumentError(lazy"`method` must be `:auto`, `:sparse` or `:hessenberg`, got $method."))
    n = size(A, 2)
    size(E) == size(A) == (n, n) || throw(ArgumentError(lazy"The transfer function needs as many equations as unknowns; the block has $(size(A, 1)) equations and $n unknowns."))
    blas = eltype(A) <: Union{Float32, Float64, ComplexF32, ComplexF64}
    if method === :auto
        method = E == I && blas && (n <= HESSENBERG_MAX || 2 * nnz(A) >= n^2) ? :hessenberg : :sparse
    end
    # with no unknowns G(s) = D, which the sparse path returns
    (method === :sparse || n == 0) && return DescriptorTransfer(E, A, Matrix(B), C, Matrix(D))
    E == I || throw(ArgumentError("`method = :hessenberg` requires E = I: the Hessenberg-triangular reduction of a general E needs LAPACK `gghrd`, which `LinearAlgebra` does not wrap; use `method = :sparse`."))
    blas || throw(ArgumentError(lazy"`method = :hessenberg` supports Float32, Float64, ComplexF32 and ComplexF64 coefficients, not $(eltype(A)); use `method = :sparse`."))
    F = hessenberg(Matrix(A))
    return DescriptorTransfer(I, F.H, F.Q' * Matrix(B), Matrix(C) * F.Q, Matrix(D))
end

# (sE - A) \ B; with E = I and A upper Hessenberg, (A - sI) X = -B in O(n^2) per column
pencil_solve(E, A, B, s) = (s * E - A) \ B
pencil_solve(::UniformScaling, A::UpperHessenberg, B, s) = ldiv!(A, -one(s) .* B; shift = -s)

# `float` keeps an integer `s`, such as an unsigned one, from wrapping in the shift `-s`
(G::DescriptorTransfer)(s) = G.C * pencil_solve(G.E, G.A, G.B, float(s)) + G.D

"""
    descriptor_system(ds::DescriptorForm, p = nothing)

The descriptor system `(A - sE, B, C, D)` of `ds` with the parameter values `p` (as for
`ds(p)`), as a sparse `DescriptorSystems.dss` model: requires `using DescriptorSystems`.
Its `evalfr`, `freqresp` and other analyses then apply, also with a singular `E`. On the
dense model `dss2full(sys)`, `freqresp` first reduces the pencil to Hessenberg-triangular
form (`chess`), the reduction [`DescriptorTransfer`](@ref) lacks for `E ≠ I`. A block with
fewer equations than unknowns is refused, as by `DescriptorTransfer`.
"""
function descriptor_system end
