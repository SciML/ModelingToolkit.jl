module MTKLinearSolveExt

using ModelingToolkitBase: AbstractSystem, MTKParameters, OperatorIsAtomic, bindings,
    flat_unknowns, full_equations, generate_custom_function, get_index_cache, get_iv, iscomplete,
    isdifferential, parameters, substitute_observed
import ModelingToolkit: descriptor_form
using DocStringExtensions: TYPEDEF, TYPEDFIELDS, TYPEDSIGNATURES
using OrderedCollections: OrderedSet
using SparseArrays: SparseMatrixCSC, nnz, sparse
using SymbolicIndexingInterface: is_parameter, is_time_dependent, setp
using Symbolics: Symbolics, Differential, Equation, SymbolicT, expand_derivatives, substitute,
    unwrap
import SymbolicUtils as SU

"""
    $(TYPEDEF)

The sparse descriptor form of (part of) a system, returned by [`descriptor_form`](@ref):

```math
E x' = A x + B u + g(t, p), \\qquad y = C x + D u
```

Calling it with parameter values returns the five matrices, in this order, as
`SparseMatrixCSC`s:

```julia
E, A, B, C, D = ds()      # the parameter values `ds` was built with
E, A, B, C, D = ds(p)     # `p` is an `MTKParameters` or a map of parameter values
g = ds.g(t)               # the forcing vector at time `t`, or `ds.g(t, p)`
```

The sparsity patterns are fixed when the form is built, and only the nonzero values are
recomputed by a generated function, so a parameter change needs no rebuild.

# Fields

$(TYPEDFIELDS)
"""
struct DescriptorForm{S, F, G, P}
    """The system the form was extracted from."""
    system::S
    """The state `x`: the columns of `E`, `A` and `C`."""
    unknowns::Vector{SymbolicT}
    """The inputs `u`: the columns of `B` and `D`."""
    inputs::Vector{SymbolicT}
    """The outputs `y`: the rows of `C` and `D`."""
    outputs::Vector{SymbolicT}
    """The equations of the rows of `E`, `A`, `B` and `g`, as they appear in the system."""
    equations::Vector{Equation}
    """
    Unknowns eliminated as forcing, as `v ~ value`: each is fixed by an equation that
    contains no other unknown, and its value is substituted into the other equations.
    """
    forcing::Vector{Equation}
    """Indices of the rows that are not affine and were linearised at the operating point."""
    linearized::Vector{Int}
    """The operating point `[x; x'; u]` values the generated functions are evaluated at."""
    op_values::Vector{Float64}
    """The parameter object used when `ds` is called without arguments."""
    p::P
    """The forcing vector `g`, called as `g(t)` or `g(t, p)`."""
    g::G
    # patterns of E, A, B, C, D with the constant nonzeros filled in
    patterns::NTuple{5, SparseMatrixCSC{Float64, Int}}
    # for each generated value: (matrix number, index into that matrix's `nzval`)
    slots::Vector{Tuple{Int, Int}}
    # generated `(op_values, p..., t) -> values` for `slots`
    f::F
end

function Base.show(io::IO, ds::DescriptorForm)
    E = ds.patterns[1]
    return print(
        io, "DescriptorForm with ", size(E, 1), " equations, ", length(ds.unknowns),
        " unknowns, ", length(ds.inputs), " inputs and ", length(ds.outputs),
        " outputs (", length(ds.forcing), " forcing unknowns eliminated, ",
        length(ds.linearized), " rows linearised)"
    )
end

"""
    $(TYPEDSIGNATURES)

The parameter object for `p`: `p0` if `p === nothing`, `p` itself if it is an
`MTKParameters`, and otherwise a copy of `p0` with the values of the map `p` set.
"""
function descriptor_parameters(sys, p0, p)
    p === nothing && return p0
    p isa MTKParameters && return p
    newp = copy(p0)
    for (k, v) in p
        setp(sys, k)(newp, v)
    end
    return newp
end

function default_descriptor_parameters(sys, inputs, op)
    # Inputs that `mtkcompile` turned into parameters never enter the matrices.
    pmap = Dict{SymbolicT, Any}(u => 0.0 for u in inputs if is_parameter(sys, u))
    for (k, v) in op
        k = unwrap(k)
        is_parameter(sys, k) && (pmap[k] = v)
    end
    return MTKParameters(sys, pmap)
end

function (ds::DescriptorForm)(p = nothing)
    p = descriptor_parameters(ds.system, ds.p, p)
    vals = ds.f(ds.op_values, p, 0.0)
    T = promote_type(Float64, eltype(vals))
    mats = map(ds.patterns) do P
        SparseMatrixCSC(size(P)..., copy(P.colptr), copy(P.rowval), Vector{T}(P.nzval))
    end
    for (v, (k, idx)) in zip(vals, ds.slots)
        mats[k].nzval[idx] = v
    end
    return mats
end

function descriptor_form(
        sys::AbstractSystem, inputs, outputs; unknowns = nothing, op = nothing
    )
    iscomplete(sys) || throw(ArgumentError("`descriptor_form` requires a completed system: call `complete` or `mtkcompile` on it."))
    get_index_cache(sys) === nothing && throw(ArgumentError("`descriptor_form` requires a system completed with `split = true` (the default), whose parameters form an `MTKParameters`."))
    is_time_dependent(sys) || throw(ArgumentError("`descriptor_form` requires a time-dependent system."))
    iv = get_iv(sys)
    if op !== nothing
        # `op` may be any collection of pairs: a dictionary, a vector or a tuple.
        op = Dict{SymbolicT, Any}(unwrap(k) => v for (k, v) in op)
        opgiven = copy(op)
        # A whole-array value also gives the values of the elements, which are what the
        # scalarized equations contain.
        for (k, v) in collect(op)
            ks = scalars(k)
            v isa AbstractArray && !isequal(ks, SymbolicT[k]) && length(v) == length(ks) || continue
            for (kk, vv) in zip(ks, vec(collect(v)))
                get!(op, kk, vv)
            end
        end
        opderivs = [k for k in keys(op) if isdifferential(k)]
        isempty(opderivs) || throw(ArgumentError("The operating point `op` gives values for $opderivs: equations are linearised at x' = 0, so `op` takes no derivatives."))
    end
    inputs = reduce(vcat, map(scalars, inputs); init = SymbolicT[])
    outputs = reduce(vcat, map(scalars, outputs); init = SymbolicT[])
    inputset = Set{SymbolicT}(inputs)

    eqs = full_equations(sys)
    # `unique`: a variable used both in a subsystem and at the top level is listed twice.
    allunknowns = unique(SymbolicT[x for x in flat_unknowns(sys) if !(x in inputset)])
    unknownset = Set{SymbolicT}(allunknowns)
    block = unknowns === nothing ? unknownset : Set{SymbolicT}(reduce(vcat, map(scalars, unknowns); init = SymbolicT[]))
    named_block = unknowns !== nothing
    issubset(block, union(unknownset, inputset)) || throw(ArgumentError("`unknowns` must be a subset of the unknowns of the system; not found: $(setdiff(block, unknownset))."))

    resids = SymbolicT[unwrap(eq.lhs - eq.rhs) for eq in eqs]
    # The unknowns and inputs that a residual contains, and the operator terms such as
    # derivatives, shifts or `Pre` applied to anything.
    varsof = function (r)
        vs = Set{SymbolicT}()
        SU.search_variables!(vs, r; is_atomic = OperatorIsAtomic{SU.Operator}())
        return filter!(v -> v in unknownset || v in inputset || isoperator(v), vs)
    end
    # Only first derivatives of unknowns can be columns of E.
    isbadderiv = v -> isoperator(v) && !(
        isdifferential(v) && SU.operation(v).order == 1 && only(SU.arguments(v)) in unknownset
    )
    eqvars = map(varsof, resids)
    # Before any filtering, so that no equation with an unsupported operator is dropped.
    badeqs = [
        "$(eqs[i]) (contains $(join(filter(isbadderiv, vs), ", ")))"
            for (i, vs) in enumerate(eqvars) if any(isbadderiv, vs)
    ]
    isempty(badeqs) || throw(ArgumentError("Of the operators, only first derivatives of unknowns are supported:\n  " * join(badeqs, "\n  ")))
    forcing, consumed = eliminate_forcing!(resids, eqvars, varsof, unknownset, iv)
    forced = Set{SymbolicT}(eq.lhs for eq in forcing)

    if op === nothing
        xs = SymbolicT[x for x in allunknowns if x in block && !(x in forced)]
        rows = [
            i for i in eachindex(eqs)
                if !consumed[i] && !isempty(eqvars[i]) && all(v -> base_variable(v) in block || base_variable(v) in inputset, eqvars[i])
        ]
    else
        xs = SymbolicT[x for x in allunknowns if !(x in forced)]
        rows = [i for i in eachindex(eqs) if !consumed[i] && !isempty(eqvars[i])]
    end
    for i in eachindex(eqs)
        consumed[i] || !isempty(eqvars[i]) || SU._iszero(resids[i]) ||
            throw(ArgumentError("Equation $(eqs[i]) contains no unknown after eliminating the forcing unknowns, and does not hold: $(resids[i]) ≠ 0."))
    end

    xidx = Dict{SymbolicT, Int}(x => j for (j, x) in enumerate(xs))
    dxidx = Dict{SymbolicT, Int}(Differential(iv)(x) => j for (j, x) in enumerate(xs))
    uidx = Dict{SymbolicT, Int}(u => k for (k, u) in enumerate(inputs))
    isvar = v -> haskey(xidx, v) || haskey(dxidx, v) || haskey(uidx, v) ||
        v in unknownset || (isdifferential(v) && only(SU.arguments(v)) in unknownset) || v in inputset

    # entries: (matrix number, row, column, value)
    entries = Tuple{Int, Int, Int, SymbolicT}[]
    gexprs = Tuple{Int, SymbolicT}[]
    linearized = Int[]
    refused = String[]
    expanders = Dict{SymbolicT, Symbolics.LinearExpander}()
    opvars = OrderedSet{SymbolicT}()
    # Everything code generation may meet besides the operating point.
    declared = Set{SymbolicT}(parameters(sys; initial_parameters = true))
    union!(declared, keys(bindings(sys)))
    push!(declared, iv)
    strays = function (exprs, opvs)
        vs = Set{SymbolicT}()
        foreach(ex -> SU.search_variables!(vs, ex; is_atomic = OperatorIsAtomic{SU.Operator}()), exprs)
        return filter!(v -> !(v in declared || v in opvs || base_parent(v) in declared), collect(vs))
    end
    for (row, i) in enumerate(rows)
        coeffs = affine_coefficients!(expanders, resids[i], eqvars[i], isvar)
        opvs = ()
        if coeffs === nothing
            inblock = all(v -> base_variable(v) in block || base_variable(v) in inputset, eqvars[i])
            if op === nothing || (named_block && inblock)
                push!(refused, string(eqs[i]))
                continue
            end
            lin = jacobian_coefficients(resids[i], eqvars[i])
            if lin === nothing
                push!(refused, "$(eqs[i]) (not affine in the derivatives, which linearisation at x' = 0 requires)")
                continue
            end
            coeffs, gexpr = lin
            push!(linearized, row)
            opvs = Set{SymbolicT}(Iterators.filter(!isdifferential, eqvars[i]))
            union!(opvars, opvs)
        else
            coeffs, gexpr = coeffs
        end
        bad = strays([last.(coeffs); gexpr], opvs)
        if !isempty(bad)
            push!(refused, "$(eqs[i]) (contains $(join(bad, ", ")), which are not unknowns, inputs or parameters of the system, or are derivatives the linearisation cannot evaluate)")
            continue
        end
        for (v, c) in coeffs
            if depends_on(c, iv)
                push!(refused, "$(eqs[i]) (the coefficient $c of $v depends on $iv)")
                continue
            end
            if haskey(dxidx, v)
                push!(entries, (1, row, dxidx[v], c))
            elseif haskey(xidx, v)
                push!(entries, (2, row, xidx[v], -c))
            elseif haskey(uidx, v)
                push!(entries, (3, row, uidx[v], -c))
            else
                push!(refused, "$(eqs[i]) (contains $v, which is outside the block)")
            end
        end
        SU._iszero(gexpr) || push!(gexprs, (row, gexpr))
    end
    nrows = length(rows)

    obs_outputs = SymbolicT[unwrap(substitute_observed(sys, y)) for y in outputs]
    forcingsubs = Dict{SymbolicT, SymbolicT}(eq.lhs => eq.rhs for eq in forcing)
    for (k, y) in enumerate(obs_outputs)
        y = isempty(forcingsubs) ? y : unwrap(substitute(y, forcingsubs))
        vs = varsof(y)
        derivs = filter(isoperator, vs)
        if !isempty(derivs)
            push!(refused, "output $(outputs[k]) = $y (contains $(join(derivs, ", ")): outputs must be of the form C * x + D * u)")
            continue
        end
        coeffs = affine_coefficients!(expanders, y, vs, isvar)
        if coeffs === nothing
            if op === nothing
                push!(refused, "output $(outputs[k]) = $y is not affine in the unknowns and inputs")
                continue
            end
            coeffs, _ = jacobian_coefficients(y, vs)
            union!(opvars, vs)
            bad = strays(last.(coeffs), vs)
        else
            coeffs, rem = coeffs
            SU._iszero(rem) || push!(refused, "output $(outputs[k]) = $y has the remainder $(-rem), which is not of the form C * x + D * u")
            bad = strays(last.(coeffs), ())
        end
        if !isempty(bad)
            push!(refused, "output $(outputs[k]) = $y (contains $(join(bad, ", ")), which are not unknowns, inputs or parameters of the system, or are derivatives the linearisation cannot evaluate)")
            continue
        end
        for (v, c) in coeffs
            if depends_on(c, iv)
                push!(refused, "output $(outputs[k]) = $y (the coefficient $c of $v depends on $iv)")
            elseif haskey(xidx, v)
                push!(entries, (4, k, xidx[v], c))
            elseif haskey(uidx, v)
                push!(entries, (5, k, uidx[v], c))
            else
                push!(refused, "output $(outputs[k]) = $y (contains $v, which is not in x or u)")
            end
        end
    end
    isempty(refused) || throw(
        ArgumentError(
            "The following equations are not of the descriptor form E * x' = A * x + B * u + g($iv, p), y = C * x + D * u, with E, A, B, C, D free of $iv and the unknowns:\n  " *
                join(refused, "\n  ")
        )
    )

    # operating point: only the variables that remain in the generated expressions
    remaining = Set{SymbolicT}()
    for ex in Iterators.flatten((last.(entries), last.(gexprs)))
        SU.search_variables!(remaining, ex; is_atomic = OperatorIsAtomic{SU.Operator}())
    end
    opvars = SymbolicT[v for v in opvars if v in remaining]
    # An input that is bound, or that the used parameters reach through their bindings
    # (transitively), would be compiled as a parameter, not a column of B.
    # `mtkcompile` binds the inputs it turns into parameters to `missing`: no real binding.
    binds = Dict{SymbolicT, SymbolicT}(
        k => b for (k, b) in bindings(sys) if !(SU.isconst(b) && ismissing(SU.unwrap_const(b)))
    )
    viabind = Set{SymbolicT}()
    todo = SymbolicT[base_parent(v) for v in remaining if haskey(binds, base_parent(v))]
    seen = Set{SymbolicT}()
    while !isempty(todo)
        v = pop!(todo)
        v in seen && continue
        push!(seen, v)
        ws = Set{SymbolicT}()
        SU.search_variables!(ws, binds[v])
        for w in ws
            w = base_parent(w)
            push!(viabind, w)
            haskey(binds, w) && push!(todo, w)
        end
    end
    badinputs = [u for u in inputs if haskey(binds, base_parent(u)) || base_parent(u) in viabind]
    isempty(badinputs) || throw(ArgumentError("The inputs $(join(badinputs, ", ")) are parameters that are bound, or that enter the equations only through the bindings of other parameters (the bound parameters used: $(join(seen, ", "))). `descriptor_form` cannot treat them as inputs: declare each input as a variable (`@variables u(t) [input = true]`), or as a parameter without bindings."))
    op_values = Float64[]
    if op !== nothing
        missingvars = SymbolicT[]
        for v in opvars
            val = get(op, v, nothing)
            if val === nothing
                if v in inputset
                    val = 0.0
                else
                    push!(missingvars, v)
                    continue
                end
            end
            push!(op_values, val)
        end
        isempty(missingvars) || throw(ArgumentError("The operating point `op` has no value for $(missingvars), needed to linearise the equations that are not affine."))
    end

    sizes = (
        (nrows, length(xs)), (nrows, length(xs)), (nrows, length(inputs)),
        (length(outputs), length(xs)), (length(outputs), length(inputs)),
    )
    patterns, slots, dynamic = descriptor_patterns(entries, sizes)
    ps = SymbolicT[p for p in parameters(sys; initial_parameters = true) if !(p in inputset)]
    f = descriptor_function(sys, dynamic, opvars, ps)
    gf = descriptor_function(sys, SymbolicT[x for (_, x) in gexprs], opvars, ps)
    grows = first.(gexprs)
    p0 = default_descriptor_parameters(sys, inputs, op === nothing ? () : opgiven)
    gfun = let gf = gf, grows = grows, op_values = op_values, p0 = p0, sys = sys
        function (t, p = nothing)
            vals = gf(op_values, descriptor_parameters(sys, p0, p), t)
            g = zeros(promote_type(Float64, eltype(vals)), nrows)
            g[grows] .= vals
            return g
        end
    end
    return DescriptorForm(
        sys, xs, inputs, outputs, eqs[rows], forcing, linearized, op_values, p0, gfun,
        patterns, slots, f
    )
end

"""
    $(TYPEDSIGNATURES)

Whether `ex` contains the variable `v` other than as the argument of a dependent variable
such as `x(t)`.
"""
function depends_on(ex, v)
    vs = Set{SymbolicT}()
    SU.search_variables!(vs, ex; is_atomic = OperatorIsAtomic{Differential}())
    return v in vs
end

# Compile time of a generated function grows faster than linearly in its length, so a long
# list of values is generated in chunks of this many.
const DESCRIPTOR_CHUNK = 500

"""
    $(TYPEDSIGNATURES)

The variable under all the operators, such as derivatives, of `v`.
"""
base_variable(v) = isoperator(v) ? base_variable(first(SU.arguments(v))) : v

isoperator(v) = SU.iscall(v) && SU.operation(v) isa SU.Operator

# An element `a[1]` of an array variable stands for the whole array `a`.
base_parent(v) = SU.iscall(v) && SU.operation(v) === getindex ? first(SU.arguments(v)) : v

function scalars(v)
    v = Symbolics.scalarize(unwrap(v))
    return v isa AbstractArray ? SymbolicT[unwrap(x) for x in vec(v)] : SymbolicT[v]
end

"""
    $(TYPEDSIGNATURES)

Generate `(op_values, p, t) -> values of exprs`, in chunks of `DESCRIPTOR_CHUNK` that each
take only the parameters they use.
"""
function descriptor_function(sys, exprs, opsyms, ps)
    isempty(exprs) && return Returns(Float64[])
    psset = Set{SymbolicT}(ps)
    binds = bindings(sys)
    fs = map(Iterators.partition(exprs, DESCRIPTOR_CHUNK)) do chunk
        found = Set{SymbolicT}()
        foreach(ex -> SU.search_variables!(found, ex), chunk)
        # An element `a[1]` of an array parameter is passed as the whole array `a`, and a
        # bound parameter needs the parameters of its binding.
        used = Set{SymbolicT}()
        todo = collect(found)
        while !isempty(todo)
            v = pop!(todo)
            v = SU.iscall(v) && SU.operation(v) === getindex ? first(SU.arguments(v)) : v
            v in used && continue
            push!(used, v)
            b = get(binds, v, nothing)
            b === nothing || SU.search_variables!(todo, b)
        end
        chunkps = SymbolicT[p for p in used if p in psset]
        generate_custom_function(sys, collect(chunk), opsyms, chunkps; expression = Val{false})[1]
    end
    length(fs) == 1 && return only(fs)
    return (w, p, t) -> reduce(vcat, [f(w, p, t) for f in fs])
end

"""
    $(TYPEDSIGNATURES)

Eliminate the unknowns fixed by an equation that contains no other unknown, no input and
no derivative, with a nonzero numeric coefficient, substituting their values into the other
equations until none is left.
Returns the eliminated `v ~ value` equations and which equations were used up.
"""
function eliminate_forcing!(resids, eqvars, varsof, unknownset, iv)
    occurrences = Dict{SymbolicT, Vector{Int}}()
    for (i, vs) in enumerate(eqvars), v in vs
        push!(get!(() -> Int[], occurrences, base_variable(v)), i)
    end
    consumed = falses(length(resids))
    forcing = Equation[]
    candidate(i) = !consumed[i] && length(eqvars[i]) == 1 && begin
        v = only(eqvars[i])
        v in unknownset && !isdifferential(v)
    end
    queue = [i for i in eachindex(resids) if candidate(i)]
    D = Differential(iv)
    while !isempty(queue)
        i = pop!(queue)
        candidate(i) || continue
        v = only(eqvars[i])
        a, b, islinear = Symbolics.LinearExpander(v; strict = true)(resids[i])
        # A pivot that depends on parameters could vanish for other parameter values.
        (islinear && SU.isconst(a) && !SU._iszero(a)) || continue
        value = unwrap(-b / a)
        consumed[i] = true
        push!(forcing, v ~ value)
        subs = Dict{SymbolicT, SymbolicT}(v => value, D(v) => unwrap(expand_derivatives(D(value))))
        for j in occurrences[v]
            consumed[j] && continue
            resids[j] = unwrap(substitute(resids[j], subs))
            # the substitution may cancel other variables too, as in `z * y` with `z = 0`
            eqvars[j] = varsof(resids[j])
            candidate(j) && push!(queue, j)
        end
    end
    return forcing, consumed
end

"""
    $(TYPEDSIGNATURES)

Peel the variables `vs` off the residual `r` with `Symbolics.LinearExpander`. Return
`(coefficients, g)` where `r == sum(c * v) - g`, or `nothing` if `r` is not affine in
`vs` with coefficients free of the variables (`isvar`).
"""
function affine_coefficients!(expanders, r, vs, isvar)
    coeffs = Dict{SymbolicT, SymbolicT}()
    g = SymbolicT[]
    # Peeling a variable off a sum rebuilds the sum, which is quadratic for a long sum such as
    # the current balance of a node with many branches: peel each term on its own instead.
    for term in (SU.isadd(r) ? SU.arguments(r) : (r,))
        termvars = Set{SymbolicT}()
        SU.search_variables!(termvars, term; is_atomic = OperatorIsAtomic{Differential}())
        for v in termvars
            v in vs || continue
            lex = get!(() -> Symbolics.LinearExpander(v; strict = true), expanders, v)
            a, term, islinear = lex(term)
            (islinear && !SU.query(isvar, a)) || return nothing
            coeffs[v] = haskey(coeffs, v) ? coeffs[v] + a : a
        end
        SU.query(isvar, term) && return nothing
        SU._iszero(term) || push!(g, -term)
    end
    return [v => a for (v, a) in coeffs if !SU._iszero(a)],
        isempty(g) ? Symbolics.COMMON_ZERO : unwrap(sum(g))
end

"""
    $(TYPEDSIGNATURES)

Linearise the residual `r` in the variables `vs` at `x' = 0`. The derivatives must enter
affinely, with coefficients free of derivatives (they may depend on `x` and `u`); the other
variables are differentiated symbolically. Return the coefficients and the Taylor constant
`g = J * w - r` (with `w = [x; u]`), both to be evaluated at the operating point, or
`nothing` if `r` is not affine in the derivatives.
"""
function jacobian_coefficients(r, vs)
    coeffs = Pair{SymbolicT, SymbolicT}[]
    for v in vs
        isdifferential(v) || continue
        a, r, islinear = Symbolics.LinearExpander(v; strict = true)(r)
        (islinear && !SU.query(isdifferential, a)) || return nothing
        SU._iszero(a) || push!(coeffs, v => a)
    end
    SU.query(isdifferential, r) && return nothing
    g = -r
    for v in vs
        isdifferential(v) && continue
        c = unwrap(expand_derivatives(Symbolics.derivative(r, v)))
        SU._iszero(c) && continue
        push!(coeffs, v => c)
        g += c * v
    end
    return coeffs, unwrap(g)
end

"""
    $(TYPEDSIGNATURES)

Build the fixed sparsity patterns of the five matrices from `entries`, storing constant
values in the patterns and returning the symbolic ones with their `(matrix, nzval index)`
slots.
"""
function descriptor_patterns(entries, sizes)
    patterns = ntuple(5) do k
        mine = [e for e in entries if e[1] == k]
        S = sparse(
            Int[e[2] for e in mine], Int[e[3] for e in mine], collect(1:length(mine)),
            sizes[k]...
        )
        (S, mine)
    end
    slots = Tuple{Int, Int}[]
    dynamic = SymbolicT[]
    mats = map(enumerate(patterns)) do (k, (S, mine))
        nzval = zeros(Float64, nnz(S))
        for (idx, e) in enumerate(S.nzval)
            c = mine[e][4]
            if SU.isconst(c) && SU.unwrap_const(c) isa Real
                nzval[idx] = SU.unwrap_const(c)
            else
                push!(slots, (k, idx))
                push!(dynamic, c)
            end
        end
        SparseMatrixCSC(sizes[k]..., S.colptr, S.rowval, nzval)
    end
    return Tuple(mats), slots, dynamic
end

end # module
