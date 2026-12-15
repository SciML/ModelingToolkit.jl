module MTKLinearSolveExt

using ModelingToolkitBase: AbstractSystem, MTKParameters, OperatorIsAtomic, bindings,
    brownians, flat_unknowns, full_equations, generate_custom_function, get_index_cache, get_iv,
    get_noise_eqs, iscomplete, isdifferential, parameters, poissonians, substitute_observed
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
        all(x -> !(x isa Number) || isfloat64(x), v isa AbstractArray ? v : (v,)) ||
            throw(ArgumentError("The parameter value $k => $v is not exactly representable as Float64."))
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

# A value that converts to Float64 without loss of range, and without loss of precision
# for an integer.
isfloat64(v) = v isa Real && promote_type(Float64, typeof(v)) === Float64 && (!(v isa Integer) || Float64(v) == v)

function float64_values(vals)
    bad = findfirst(!isfloat64, vals)
    bad === nothing || throw(ArgumentError("The parameter values give the coefficient $(vals[bad]) of type $(typeof(vals[bad])): `descriptor_form` supports only Float64 coefficients."))
    return vals
end

function (ds::DescriptorForm)(p = nothing)
    p = descriptor_parameters(ds.system, ds.p, p)
    vals = float64_values(ds.f(ds.op_values, p, 0.0))
    mats = map(copy, ds.patterns)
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
    get_noise_eqs(sys) === nothing && isempty(brownians(sys)) && isempty(poissonians(sys)) ||
        throw(ArgumentError("`descriptor_form` does not support stochastic systems: `sys` has noise equations, brownians or poissonians."))
    iv = get_iv(sys)
    if op !== nothing
        # `op` may be any collection of pairs: a dictionary, a vector or a tuple.
        op = Dict{SymbolicT, Any}(unwrap(k) => v for (k, v) in op)
        badop = [k => v for (k, v) in op if isdifferential(k) || !isfloat64(v)]
        isempty(badop) || throw(ArgumentError("The operating point `op` takes one Float64 value per scalar variable, such as `x[1] => 1.0`, and no derivative (equations are linearised at x' = 0); refused: $(join(badop, ", "))."))
    end
    inputs = SymbolicT[unwrap(u) for u in inputs]
    dupinputs = unique(u for u in inputs if count(isequal(u), inputs) > 1)
    isempty(dupinputs) || throw(ArgumentError("The inputs $(join(dupinputs, ", ")) are given more than once."))
    outputs = reduce(vcat, map(scalars, outputs); init = SymbolicT[])
    inputset = Set{SymbolicT}(inputs)
    binds = bindings(sys)
    flat = flat_unknowns(sys)
    flatset = Set{SymbolicT}(flat)
    # `mtkcompile(sys; inputs)` turns its inputs into parameters bound to `missing`.
    compiledinput = u -> (b = get(binds, u, nothing); b !== nothing && SU.isconst(b) && ismissing(SU.unwrap_const(b)))
    badinputs = map(inputs) do u
        SU.symtype(u) <: AbstractArray || base_parent(u) !== u ? "$u is an array or an array element" :
            is_parameter(sys, u) ? (compiledinput(u) ? "" : "$u is a parameter") :
            u in flatset ? "" : "$u is not an unknown of the system"
    end
    filter!(!isempty, badinputs)
    isempty(badinputs) || throw(ArgumentError("The inputs must be scalar unknowns of the system, or inputs that `mtkcompile(sys; inputs)` turned into parameters:\n  " * join(badinputs, "\n  ")))

    eqs = full_equations(sys)
    # `unique`: a variable used both in a subsystem and at the top level is listed twice.
    allunknowns = unique(SymbolicT[x for x in flat if !(x in inputset)])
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
    declared = Set{SymbolicT}(parameters(sys; initial_parameters = true))
    union!(declared, keys(binds), unknownset, inputset)
    push!(declared, iv)
    isdeclared = v -> v in declared || base_parent(v) in declared ||
        isoperator(v) && base_variable(v) in unknownset
    # What code generation would meet but `descriptor_form` does not support.
    unsupported = function (ex)
        vs = Set{SymbolicT}()
        SU.search_variables!(vs, ex; is_atomic = OperatorIsAtomic{SU.Operator}())
        return [
            unsupported_terms!(String[], ex);
            ["$v, which is not an unknown, input or parameter of the system" for v in vs if !isdeclared(v)]
        ]
    end
    # Before any filtering, so that no equation with an unsupported operator is dropped.
    badeqs = String[]
    for (i, vs) in enumerate(eqvars)
        bad = string.(filter(isbadderiv, vs))
        isempty(bad) && (bad = unsupported(resids[i]))
        isempty(bad) || push!(badeqs, "$(eqs[i]) (contains $(join(bad, ", ")))")
    end
    isempty(badeqs) || throw(ArgumentError("Of the operators, only first derivatives of unknowns are supported; every other symbol must be an unknown, input or parameter of the system, every array index an integer literal and every number a Float64:\n  " * join(badeqs, "\n  ")))
    forcing, consumed = eliminate_forcing!(resids, eqvars, varsof, unknownset, iv)
    # Substituting a forcing value can bring in a derivative, such as of a registered function.
    badeqs = [
        "$(eqs[i]) (contains $(join(filter(isbadderiv, eqvars[i]), ", ")) after substituting the forcing unknowns)"
            for i in eachindex(eqs) if !consumed[i] && any(isbadderiv, eqvars[i])
    ]
    isempty(badeqs) || throw(ArgumentError("Of the operators, only first derivatives of unknowns are supported:\n  " * join(badeqs, "\n  ")))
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
    for (row, i) in enumerate(rows)
        coeffs = affine_coefficients!(expanders, resids[i], eqvars[i], isvar)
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
            # The Jacobian may contain derivatives it cannot evaluate, as of a callable parameter.
            bad = reduce(vcat, map(unsupported, [last.(coeffs); gexpr]))
            if !isempty(bad)
                push!(refused, "$(eqs[i]) (its linearisation contains $(join(bad, ", ")))")
                continue
            end
            push!(linearized, row)
            union!(opvars, Iterators.filter(!isdifferential, eqvars[i]))
        else
            coeffs, gexpr = coeffs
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
        bad = string.(filter(isoperator, vs))
        isempty(bad) && (bad = unsupported(y))
        if !isempty(bad)
            push!(refused, "output $(outputs[k]) = $y (contains $(join(bad, ", ")): outputs must be of the form C * x + D * u)")
            continue
        end
        coeffs = affine_coefficients!(expanders, y, vs, isvar)
        if coeffs === nothing
            push!(refused, "output $(outputs[k]) = $y is not affine in the unknowns and inputs")
            continue
        end
        coeffs, rem = coeffs
        SU._iszero(rem) || push!(refused, "output $(outputs[k]) = $y has the remainder $(-rem), which is not of the form C * x + D * u")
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
    op_values = Float64[]
    if op !== nothing
        # missing inputs default to zero
        op_values = Float64[get(op, v, v in inputset ? 0.0 : NaN) for v in opvars]
        missingvars = [v for v in opvars if !haskey(op, v) && !(v in inputset)]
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
    p0 = default_descriptor_parameters(sys, inputs, op === nothing ? () : op)
    gfun = let gf = gf, grows = grows, op_values = op_values, p0 = p0, sys = sys
        function (t, p = nothing)
            g = zeros(nrows)
            g[grows] .= float64_values(gf(op_values, descriptor_parameters(sys, p0, p), t))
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

isliteralindex(i) = i isa Integer || SU.isconst(i) && SU.unwrap_const(i) isa Integer

# Push onto `out` every number in `ex` that is not a Float64 and every array index that is
# not an integer literal.
function unsupported_terms!(out, ex)
    if SU.isconst(ex)
        v = SU.unwrap_const(ex)
        v isa Number && !isfloat64(v) && push!(out, "the number $v of type $(typeof(v))")
    elseif SU.iscall(ex)
        args = SU.arguments(ex)
        SU.operation(ex) === getindex && !all(isliteralindex, args[2:end]) &&
            push!(out, "the array index in $ex")
        foreach(a -> unsupported_terms!(out, a), args)
    end
    return out
end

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
