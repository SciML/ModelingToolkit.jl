"""
    $TYPEDSIGNATURES

Total, allocation-light "canonical name" for any expression that may appear as a
variable/parameter: the name for named variables (`Sym` / call-variable / `getindex`),
the operation's name for operator/function applications, and a fixed sentinel symbol for
the remaining structural variants.
"""
function canonical_name(x::SymbolicT)
    return Moshi.Match.@match x begin
        BSImpl.Sym(; name) => name
        BSImpl.Term(; f, args) && if f === getindex end => canonical_name(args[1])
        BSImpl.Term(; f) => canonical_opname(f)
        BSImpl.AddMul(; variant) => variant === SU.AddMulVariant.ADD ? :+ : :*
        BSImpl.Div() => :/
        BSImpl.ArrayOp() => Symbol("#arrayop")
        BSImpl.Const() => Symbol("#const")
        _ => Symbol("#expr")
    end
end

function canonical_opname(@nospecialize(f))
    f isa SymbolicT && return canonical_name(f)
    f isa Function && return nameof(f)::Symbol
    return nameof(typeof(f))::Symbol
end

"""
    $TYPEDSIGNATURES

Structured, hash-independent sort key for a symbolic variable/parameter: a tuple
`(name, indices, opsig)` where `name` is the [`canonical_name`](@ref) of the underlying
(array) variable, `indices` are the integer indices when `v` is a scalarized array element
(empty otherwise) and `opsig` encodes the operator chain wrapping the variable
(`Differential` → `1`; `Shift` → `2` followed by its step count; any other single-argument
operator → `3`). Distinct expressions may share a key; [`canonical_sort`](@ref) orders
those by their printed form.
"""
function canonical_sort_key(v::SymbolicT)
    # `Vector{Int}` rather than growing tuples keeps the key type concrete
    opsig = Int[]
    x = v
    while true
        stripped = Moshi.Match.@match x begin
            BSImpl.Term(; f, args) && if f isa Differential end => begin
                push!(opsig, 1)
                args[1]
            end
            BSImpl.Term(; f, args) && if f isa Shift end => begin
                push!(opsig, 2, Int(f.steps))
                args[1]
            end
            BSImpl.Term(; f, args) && if f isa SU.Operator && length(args) == 1 end => begin
                push!(opsig, 3)
                args[1]
            end
            _ => nothing
        end
        stripped === nothing && break
        x = stripped
    end
    idxs = Int[]
    Moshi.Match.@match x begin
        BSImpl.Term(; f, args) && if f === getindex end => begin
            for i in Iterators.drop(args, 1)
                ival = SU.isconst(i) ? unwrap_const(i) : nothing
                push!(idxs, ival isa Integer ? Int(ival) : typemin(Int))
            end
            x = args[1]
        end
        _ => nothing
    end
    return (canonical_name(x), idxs, opsig)
end

"""
    $TYPEDSIGNATURES

Return the permutation ordering the symbolic quantities `xs` by [`canonical_sort_key`](@ref),
then by printed form. The order is independent of `hash`, `objectid` and the order of `xs`.
"""
function canonical_sortperm(xs::AbstractVector)
    ks = map(canonical_sort_key, xs)
    # Printing is comparatively expensive, so it only happens for colliding keys.
    return sort!(
        collect(eachindex(xs));
        lt = (i, j) -> isequal(ks[i], ks[j]) ? string(xs[i]) < string(xs[j]) :
            isless(ks[i], ks[j])
    )
end

"""
    $TYPEDSIGNATURES

Return a new vector containing the symbolic quantities `xs` in [`canonical_sortperm`](@ref)
order. Use it wherever the iteration order of a `Dict` or `Set` of symbolic quantities would
otherwise reach observable output.
"""
function canonical_sort(xs)
    vals = collect(xs)
    return vals[canonical_sortperm(vals)]
end
