const TypeT = Union{DataType, UnionAll, Union}

const DeclaredRangesT = Tuple{Vararg{UnitRange{Int}}}

struct BufferTemplate
    type::TypeT
    length::Int
    # Declared ranges of each entry in a buffer of parameters created by `shaped_parameter`,
    # empty for every other buffer.
    shapes::Vector{DeclaredRangesT}
end

BufferTemplate(type, length) = BufferTemplate(type, length, DeclaredRangesT[])

struct Nonnumeric <: SciMLStructures.AbstractPortion end
const NONNUMERIC_PORTION = Nonnumeric()

struct ParameterIndex{P, I, S}
    portion::P
    idx::I
    validate_size::Bool
    # Declared ranges (a tuple of `UnitRange{Int}`) of a whole parameter created by
    # `shaped_parameter`, `nothing` otherwise and for indices addressing an element. It is a type
    # parameter so that a `ParameterIndex` stays `isbits`.
    shape::S
end

ParameterIndex(portion, idx, validate_size::Bool) = ParameterIndex(portion, idx, validate_size, nothing)
ParameterIndex(portion, idx) = ParameterIndex(portion, idx, false)
ParameterIndex(p::ParameterIndex) = ParameterIndex(p.portion, p.idx, false)

struct DiscreteIndex
    # of all buffers corresponding to types, which one
    buffer_idx::Int
    # Index in the above buffer
    idx_in_buffer::Int
    # Which clock (corresponds to Block of BlockedArray)
    clock_idx::Int
    # Which index in `buffer[Block(clockidx)]`
    idx_in_clock::Int
end

"""
    $(TYPEDEF)

The index of a record unknown: its leaves' indices in [`record_leaves`](@ref) order, plus
the root they belong to. Indexing a state vector with it assembles the record, assigning
scatters the fields back over the leaves. A record is thus an ordinary variable whose
index knows how to rebuild it, the way an array variable's index is a range.
"""
struct RecordIndex
    root::SymbolicT
    idxs::Vector{Int}
end

Base.hash(ri::RecordIndex, h::UInt) = hash(ri.idxs, hash(ri.root, h))
Base.isequal(a::RecordIndex, b::RecordIndex) = isequal(a.root, b.root) && a.idxs == b.idxs
Base.:(==)(a::RecordIndex, b::RecordIndex) = isequal(a, b)

"""
    RecordStateVector

The vector types that hold a system's unknowns and can be indexed by a [`RecordIndex`](@ref).
They are listed because a method on `AbstractVector` is ambiguous with every vector type
that leaves the index arguments of its own `getindex` or `setindex!` untyped.
"""
const RecordStateVector = Union{
    DenseVector, SubArray{<:Any, 1}, Base.ReshapedArray{<:Any, 1},
    Base.ReinterpretArray{<:Any, 1}, StaticVector, AbstractSparseArray{<:Any, <:Any, 1},
    ArrayPartition, NamedArrayPartition, ExtendedJumpArray,
}

Base.getindex(u::RecordStateVector, ri::RecordIndex) = get_record(u, ri)
# Since Julia 1.14 sparse vectors leave their own indices untyped, so they need an exact method.
Base.getindex(u::AbstractSparseArray{<:Any, <:Any, 1}, ri::RecordIndex) = get_record(u, ri)

"Assemble the record that `ri` refers to from the entries of `u`."
function get_record(u::AbstractVector, ri::RecordIndex)
    # A plain vector, since `u[ri.idxs]` depends on how `u` allocates a slice of itself.
    leaves = eltype(u)[u[i] for i in ri.idxs]
    return record_node_value(ri.root, ri.root, leaves)
end

Base.setindex!(u::RecordStateVector, val, ri::RecordIndex) = set_record!(u, val, ri)
# `ExtendedJumpArray` leaves its own indices untyped, so it needs an exact method.
Base.setindex!(u::ExtendedJumpArray, val, ri::RecordIndex) = set_record!(u, val, ri)

"Scatter the fields of the record `val` over the entries of `u` that `ri` refers to."
function set_record!(u::AbstractVector, val, ri::RecordIndex)
    cval = BSImpl.Const{VartypeT}(val)
    for (i, leaf) in enumerate(record_leaves(ri.root))
        u[ri.idxs[i]] = unwrap_const(record_leaf_entry(leaf, ri.root, cval))
    end
    return val
end

const MaybeUnknownArrayIndexT = Union{Int, UnitRange{Int}, AbstractArray{Int}, RecordIndex}
const MaybeArrayIndexT = Union{Int, UnitRange{Int}, Base.ReshapedArray{Int, N, UnitRange{Int}} where {N}}
const ParamIndexMap = Dict{SymbolicT, Tuple{Int, Int}}
const NonnumericMap = Dict{SymbolicT, Tuple{Int, Int}}
const UnknownIndexMap = Dict{SymbolicT, MaybeUnknownArrayIndexT}
const TunableIndexMap = Dict{SymbolicT, MaybeArrayIndexT}
const TimeseriesSetType = Set{Union{ContinuousTimeseries, Int}}

const SymbolicParam = SymbolicT

struct IndexCache
    unknown_idx::UnknownIndexMap
    # sym => (bufferidx, idx_in_buffer)
    discrete_idx::Dict{SymbolicParam, DiscreteIndex}
    # sym => (clockidx, idx_in_clockbuffer)
    callback_to_clocks::Dict{Any, Vector{Int}}
    tunable_idx::TunableIndexMap
    initials_idx::TunableIndexMap
    constant_idx::ParamIndexMap
    nonnumeric_idx::NonnumericMap
    # `DiffCache` scratch buffers added via `add_diffcache`. They live in the `caches`
    # portion of `MTKParameters`, ahead of any SCC cache buffers appended later.
    caches_idx::ParamIndexMap
    observed_syms_to_timeseries::Dict{SymbolicT, TimeseriesSetType}
    dependent_pars_to_timeseries::Dict{SymbolicT, TimeseriesSetType}
    discrete_buffer_sizes::Vector{Vector{BufferTemplate}}
    tunable_buffer_size::BufferTemplate
    initials_buffer_size::BufferTemplate
    constant_buffer_sizes::Vector{BufferTemplate}
    nonnumeric_buffer_sizes::Vector{BufferTemplate}
    caches_buffer_sizes::Vector{BufferTemplate}
    symbol_to_variable::Dict{Symbol, SymbolicParam}
end

function Base.copy(ic::IndexCache)
    return IndexCache(
        copy(ic.unknown_idx), copy(ic.discrete_idx), copy(ic.callback_to_clocks),
        copy(ic.tunable_idx), copy(ic.initials_idx), copy(ic.constant_idx),
        copy(ic.nonnumeric_idx), copy(ic.caches_idx), copy(ic.observed_syms_to_timeseries),
        copy(ic.dependent_pars_to_timeseries), copy(ic.discrete_buffer_sizes),
        ic.tunable_buffer_size, ic.initials_buffer_size,
        copy(ic.constant_buffer_sizes), copy(ic.nonnumeric_buffer_sizes),
        copy(ic.caches_buffer_sizes), copy(ic.symbol_to_variable)
    )
end

function IndexCache(sys::AbstractSystem)
    unks = unknowns(sys)
    unk_idxs = UnknownIndexMap()
    symbol_to_variable = Dict{Symbol, SymbolicParam}()

    let idx = 1
        for sym in unks
            rsym = renamespace(sys, sym)
            sym_idx::MaybeUnknownArrayIndexT = if Symbolics.isarraysymbolic(sym)
                reshape(idx:(idx + length(sym) - 1), size(sym))
            else
                idx
            end
            unk_idxs[sym] = sym_idx
            unk_idxs[rsym] = sym_idx
            idx += length(sym)
        end
        found_array_syms = Set{SymbolicT}()
        for sym in unks
            iscall(sym) && operation(sym) === getindex || continue
            arrsym = arguments(sym)[1]
            arrsym in found_array_syms && continue
            idxs = Int[]
            valid_arrsym = true
            for i in eachindex(arrsym)
                idxsym = arrsym[i]
                idx = get(unk_idxs, idxsym, nothing)::Union{Int, Nothing}
                valid_arrsym = idx !== nothing
                valid_arrsym || break
                push!(idxs, idx::Int)
            end
            push!(found_array_syms, arrsym)
            valid_arrsym || break
            if idxs == idxs[begin]:idxs[end]
                idxs = reshape(idxs[begin]:idxs[end], size(arrsym))::AbstractArray{Int}
            else
                idxs = reshape(idxs, size(arrsym))::AbstractArray{Int}
            end
            rsym = renamespace(sys, arrsym)
            unk_idxs[arrsym] = idxs
            unk_idxs[rsym] = idxs
        end
        # A record whose leaves are all unknowns gets a `RecordIndex`, so it indexes and
        # assigns as one value. Every ancestor is registered, so nested fields work too.
        found_record_syms = Set{SymbolicT}()
        for sym in unks
            is_symstruct_field(sym) || continue
            node = sym
            while true
                base = Moshi.Match.@match node begin
                    BSImpl.Term(; f, args) && if f isa Symbolics.SymbolicGetproperty ||
                            f === getindex
                    end => args[1]::SymbolicT
                    _ => nothing
                end
                base === nothing && break
                node = base
                Symbolics.issymstruct(node) || continue
                node in found_record_syms && continue
                push!(found_record_syms, node)

                leaves = record_leaves(node)
                idxs = Vector{Int}(undef, length(leaves))
                valid_record = true
                for (i, leaf) in enumerate(leaves)
                    leafidx = get(unk_idxs, leaf, nothing)
                    if !(leafidx isa Int)
                        valid_record = false
                        break
                    end
                    idxs[i] = leafidx
                end
                valid_record || continue
                ridx = RecordIndex(node, idxs)
                unk_idxs[node] = ridx
                unk_idxs[renamespace(sys, node)] = ridx
            end
        end
    end

    tunable_pars = SymbolicT[]
    initial_pars = SymbolicT[]
    constant_buffers = Dict{TypeT, Set{SymbolicT}}()
    nonnumeric_buffers = Dict{TypeT, Set{SymbolicT}}()

    disc_param_callbacks = Dict{SymbolicParam, BitSet}()
    cevs = continuous_events(sys)
    devs = discrete_events(sys)
    events = Union{SymbolicContinuousCallback, SymbolicDiscreteCallback}[cevs; devs]
    parse_callbacks_for_discretes!(sys, cevs, disc_param_callbacks, constant_buffers, nonnumeric_buffers, 0)
    parse_callbacks_for_discretes!(sys, devs, disc_param_callbacks, constant_buffers, nonnumeric_buffers, length(cevs))
    clock_partitions = unique(collect(values(disc_param_callbacks)))::Vector{BitSet}
    disc_symtypes = Set{TypeT}()
    for x in keys(disc_param_callbacks)
        push!(disc_symtypes, symtype(x))
    end
    disc_symtypes = collect(disc_symtypes)::Vector{TypeT}
    disc_symtype_idx = Dict{TypeT, Int}(zip(disc_symtypes, eachindex(disc_symtypes)))
    disc_syms_by_symtype = [SymbolicParam[] for _ in disc_symtypes]
    for sym in keys(disc_param_callbacks)
        push!(disc_syms_by_symtype[disc_symtype_idx[symtype(sym)]], sym)
    end
    disc_syms_by_symtype_by_partition = [Vector{SymbolicParam}[] for _ in disc_symtypes]
    for (i, buffer) in enumerate(disc_syms_by_symtype)
        for partition in clock_partitions
            push!(disc_syms_by_symtype_by_partition[i], filter(==(partition) ∘ Base.Fix1(getindex, disc_param_callbacks), buffer))
        end
    end
    disc_idxs = Dict{SymbolicParam, DiscreteIndex}()
    callback_to_clocks = Dict{
        Union{SymbolicContinuousCallback, SymbolicDiscreteCallback}, BitSet,
    }()
    for (typei, disc_syms_by_partition) in enumerate(disc_syms_by_symtype_by_partition)
        symi = 0
        for (parti, disc_syms) in enumerate(disc_syms_by_partition)
            for clockidx in clock_partitions[parti]
                buffer = get!(() -> Set{Int}(), callback_to_clocks, events[clockidx])
                push!(buffer, parti)
            end
            clocki = 0
            for sym in disc_syms
                symi += 1
                clocki += 1
                ttsym = default_toterm(sym)
                for cursym in (sym, ttsym)
                    disc_idxs[cursym] = DiscreteIndex(typei, symi, parti, clocki)
                end
            end
        end
    end
    callback_to_clocks = Dict{
        Union{SymbolicContinuousCallback, SymbolicDiscreteCallback}, Vector{Int},
    }(
        k => collect(v)
            for (k, v) in callback_to_clocks
    )

    disc_buffer_templates = Vector{BufferTemplate}[]
    for (symtype, disc_syms_by_partition) in zip(
            disc_symtypes, disc_syms_by_symtype_by_partition
        )
        push!(disc_buffer_templates, map(Base.Fix1(BufferTemplate, symtype) ∘ length, disc_syms_by_partition))
    end

    diffcache_params = SU.getmetadata(sys, DiffCacheParams, Dict{SymbolicT, Int}())::Dict{SymbolicT, Int}
    # Diffcache params added via `add_diffcache` are special: they are scratch space the
    # generated code writes active intermediates into, so they go in the `caches` portion
    # (which AD shadows) rather than `nonnumeric` (which is declared inactive).
    caches_buffers = Dict{TypeT, Set{SymbolicT}}()
    for p in keys(diffcache_params)
        buffer = get!(Set{SymbolicT}, caches_buffers, DiffCacheAllocatorAPIWrapper{Number})
        push!(buffer, p)
    end

    for p in parameters(sys; initial_parameters = true)
        haskey(diffcache_params, p) && continue
        ctype = symtype(p)
        if ctype <: FnType
            ctype = fntype_to_function_type(ctype)::TypeT
        end
        haskey(disc_idxs, p) && continue
        haskey(constant_buffers, ctype) && p in constant_buffers[ctype] && continue
        haskey(nonnumeric_buffers, ctype) && p in nonnumeric_buffers[ctype] && continue
        insert_by_type!(
            if ctype <: Number || ctype <: AbstractArray{<:Number}
                if istunable(p, true) && symbolic_has_known_size(p) &&
                        (
                        ctype == Real || ctype == Number || ctype == Complex ||
                            ctype <: AbstractFloat || ctype <: Complex ||
                            ctype <: AbstractArray{Real} || ctype <: AbstractArray{Number} ||
                            ctype <: AbstractArray{Complex} ||
                            ctype <: AbstractArray{<:AbstractFloat} ||
                            ctype <: AbstractArray{<:Complex}
                    )
                    if iscall(p) && operation(p) === Initial()
                        initial_pars
                    else
                        tunable_pars
                    end
                else
                    constant_buffers
                end
            else
                nonnumeric_buffers
            end,
            p,
            ctype
        )
    end

    const_idxs,
        const_buffer_sizes = get_buffer_sizes_and_idxs(ParamIndexMap, sys, constant_buffers)
    nonnumeric_idxs,
        nonnumeric_buffer_sizes = get_buffer_sizes_and_idxs(NonnumericMap, sys, nonnumeric_buffers)
    caches_idxs,
        caches_buffer_sizes = get_buffer_sizes_and_idxs(ParamIndexMap, sys, caches_buffers)

    tunable_idxs = TunableIndexMap()
    tunable_buffer_size = 0
    if is_initializesystem(sys)
        append!(tunable_pars, initial_pars)
        empty!(initial_pars)
    end
    for p in tunable_pars
        sh = SU.shape(p)
        idx = if !SU.is_array_shape(sh)
            tunable_buffer_size + 1
        else
            reshape(
                (tunable_buffer_size + 1):(tunable_buffer_size + length(p)), size(p)
            )
        end
        tunable_buffer_size += length(p)
        tunable_idxs[p] = idx
        tunable_idxs[default_toterm(p)] = idx
        if hasname(p) && (!iscall(p) || operation(p) !== getindex)
            symbol_to_variable[getname(p)] = p
            symbol_to_variable[getname(default_toterm(p))] = p
        end
    end
    found_array_syms = Set{SymbolicT}()
    for p in tunable_pars
        arrsym, isarr = split_indexed_var(p)
        isarr || continue
        arrsym in found_array_syms && continue
        symbolic_has_known_size(arrsym) || continue
        idxs = Int[]
        valid_arrsym = true
        for i in eachindex(arrsym)
            idxsym = arrsym[i]
            idx = get(tunable_idxs, idxsym, nothing)::Union{Int, Nothing}
            valid_arrsym = idx !== nothing
            valid_arrsym || break
            push!(idxs, idx::Int)
        end
        push!(found_array_syms, arrsym)
        valid_arrsym || break
        if idxs == idxs[begin]:idxs[end]
            idxs = reshape(idxs[begin]:idxs[end], size(arrsym))::AbstractArray{Int}
        else
            idxs = reshape(idxs, size(arrsym))::AbstractArray{Int}
        end
        rsym = renamespace(sys, arrsym)
        tunable_idxs[arrsym] = idxs
        tunable_idxs[rsym] = idxs
    end

    initials_idxs = TunableIndexMap()
    initials_buffer_size = 0
    for p in initial_pars
        sh = SU.shape(p)
        idx = if !SU.is_array_shape(sh)
            initials_buffer_size + 1
        else
            reshape(
                (initials_buffer_size + 1):(initials_buffer_size + length(p)), size(p)
            )
        end
        initials_buffer_size += length(p)
        initials_idxs[p] = idx
        initials_idxs[default_toterm(p)] = idx
        if hasname(p) && (!iscall(p) || operation(p) !== getindex)
            symbol_to_variable[getname(p)] = p
            symbol_to_variable[getname(default_toterm(p))] = p
        end
    end

    for k in collect(keys(tunable_idxs))
        v = tunable_idxs[k]
        v isa AbstractArray || continue
        v = v::Union{UnitRange{Int}, Base.ReshapedArray{Int, N, UnitRange{Int}} where {N}}
        iter = vec(collect(k)::Array{SymbolicT})::Vector{SymbolicT}
        for (kk::SymbolicT, vv) in zip(iter, v)
            tunable_idxs[kk] = vv
        end
    end
    for k in collect(keys(initials_idxs))
        v = initials_idxs[k]
        v isa AbstractArray || continue
        v = v::Union{UnitRange{Int}, Base.ReshapedArray{Int, N, UnitRange{Int}} where {N}}
        iter = vec(collect(k)::Array{SymbolicT})::Vector{SymbolicT}
        for (kk, vv) in zip(iter, v)
            initials_idxs[kk] = vv
        end
    end

    observed_syms_to_timeseries, dependent_pars_to_timeseries = get_observed_and_dependent_to_timeseries(
        sys, disc_idxs, unk_idxs
    )

    populate_symbol_to_var!(symbol_to_variable, keys(unk_idxs))
    populate_symbol_to_var!(symbol_to_variable, keys(disc_idxs))
    populate_symbol_to_var!(symbol_to_variable, keys(tunable_idxs))
    populate_symbol_to_var!(symbol_to_variable, keys(const_idxs))
    populate_symbol_to_var!(symbol_to_variable, keys(nonnumeric_idxs))
    populate_symbol_to_var!(symbol_to_variable, independent_variable_symbols(sys))
    populate_symbol_to_var!(symbol_to_variable, observables(sys))
    pbg = get_parameter_bindings_graph(sys)
    if pbg isa ParameterBindingsGraph
        populate_symbol_to_var!(symbol_to_variable, pbg.bound_ps)
    end

    return IndexCache(
        unk_idxs,
        disc_idxs,
        callback_to_clocks,
        tunable_idxs,
        initials_idxs,
        const_idxs,
        nonnumeric_idxs,
        caches_idxs,
        observed_syms_to_timeseries,
        dependent_pars_to_timeseries,
        disc_buffer_templates,
        BufferTemplate(Number, tunable_buffer_size),
        BufferTemplate(Number, initials_buffer_size),
        const_buffer_sizes,
        nonnumeric_buffer_sizes,
        caches_buffer_sizes,
        symbol_to_variable
    )
end

function get_observed_and_dependent_to_timeseries(
        sys::AbstractSystem,
        disc_idxs::Dict{SymbolicParam, DiscreteIndex}, unk_idxs::UnknownIndexMap
    )
    dependent_pars_to_timeseries = Dict{SymbolicT, TimeseriesSetType}()
    observed_syms_to_timeseries = Dict{SymbolicT, TimeseriesSetType}()
    if !is_time_dependent(sys)
        for eq in observed(sys)
            sym = eq.lhs
            ttsym = default_toterm(sym)
            rsym = renamespace(sys, sym)
            rttsym = renamespace(sys, ttsym)
            for s in (sym, ttsym, rsym, rttsym)
                observed_syms_to_timeseries[s] = TimeseriesSetType()
            end
        end
        return observed_syms_to_timeseries, dependent_pars_to_timeseries
    end

    ir = get_irstructure(sys)
    varsbuf = SU.IRStructureSearchBuffer(ir, Set{SymbolicT}())
    for eq in observed(sys)
        sym = eq.lhs
        empty!(varsbuf)
        SU.search_variables!(varsbuf, eq.rhs)
        timeseries = TimeseriesSetType()
        for v in varsbuf
            arrv, _ = split_indexed_var(v)
            if isequal(v, get_iv(sys)::SymbolicT)
                push!(timeseries, ContinuousTimeseries())
            elseif (idx = get(disc_idxs, v, nothing)) !== nothing
                push!(timeseries, idx.clock_idx)
            elseif (idx = get(disc_idxs, arrv, nothing)) !== nothing
                push!(timeseries, idx.clock_idx)
            elseif haskey(observed_syms_to_timeseries, v)
                union!(timeseries, observed_syms_to_timeseries[v])
            elseif haskey(dependent_pars_to_timeseries, v)
                union!(timeseries, dependent_pars_to_timeseries[v])
            elseif haskey(unk_idxs, v) || haskey(unk_idxs, arrv)
                push!(timeseries, ContinuousTimeseries())
            end
        end
        if isempty(timeseries)
            push!(timeseries, ContinuousTimeseries())
        end
        ttsym = default_toterm(sym)
        rsym = renamespace(sys, sym)
        rttsym = renamespace(sys, ttsym)
        for s in (sym, ttsym, rsym, rttsym)
            observed_syms_to_timeseries[s] = timeseries
        end
    end

    return observed_syms_to_timeseries, dependent_pars_to_timeseries
end

function populate_symbol_to_var!(symbol_to_variable::Dict{Symbol, SymbolicT}, vars)
    for sym::SymbolicT in vars
        if hasname(sym) && (!iscall(sym) || operation(sym) !== getindex)
            symbol_to_variable[getname(sym)] = sym
        end
    end
    return
end

"""
    $TYPEDSIGNATURES

Utility function for the `IndexCache` constructor.
"""
function insert_by_type!(buffers::Dict{TypeT, Set{SymbolicT}}, sym::SymbolicT, ctype::TypeT)
    buf = get!(Set{SymbolicT}, buffers, ctype)
    return push!(buf, sym)
end
function insert_by_type!(buffers::Vector{SymbolicT}, sym::SymbolicT, ::TypeT)
    return push!(buffers, sym)
end

"""
    $TYPEDSIGNATURES

Check if a variable `sym` is of the form `foo(iv)`.
"""
function is_variable_like_symbolic(sym::SymbolicT, iv::SymbolicT)
    # A struct projection is variable-like exactly when the record it projects out of is.
    # Array elements are collapsed to their parent before reaching here, so this only
    # needs to handle field accesses (and indices interleaved with them).
    if is_symstruct_field(sym)
        return is_variable_like_symbolic(split_field_access(sym)[1], iv)
    end
    return Moshi.Match.@match sym begin
        BSImpl.Term(; f, args) => begin
            return f isa SymbolicT && !SU.is_function_symbolic(f) &&
                length(args) == 1 && isequal(args[1], iv)
        end
        _ => false
    end
end

function parse_callbacks_for_discretes!(sys::AbstractSystem, events::Vector, disc_param_callbacks::Dict{SymbolicT, BitSet}, constant_buffers::Dict{TypeT, Set{SymbolicT}}, nonnumeric_buffers::Dict{TypeT, Set{SymbolicT}}, offset::Int)
    discs = Set{SymbolicParam}()
    affects = Union{AffectSystem, ImperativeAffect, Nothing}[]
    for (i, event) in enumerate(events)
        empty!(discs)
        empty!(affects)
        if event isa SymbolicContinuousCallback
            push!(affects, event.affect)
            push!(affects, event.affect_neg)
        else
            push!(affects, event.affect)
        end
        for affect in affects
            if affect isa AffectSystem
                union!(discs, discretes(affect))
            elseif affect isa ImperativeAffect
                syms = SymbolicT[]
                for sym in modified(affect)
                    sym = unwrap(sym)
                    if sym isa SymbolicT
                        push!(syms, sym)
                    elseif sym isa AbstractArray
                        append!(syms, Iterators.map(unwrap, sym))
                    else
                        error("Unhandled case in `ImperativeAffect`. Please open an issue in ModelingToolkit.jl")
                    end
                end
                for sym in syms
                    if is_parameter(sys, sym)
                        push!(discs, sym)
                    else
                        arr, isarr = split_indexed_var(sym)
                        if isarr && is_parameter(sys, arr)
                            push!(discs, arr)
                        end
                    end
                end
            end
        end

        for sym in discs
            if !is_parameter(sys, sym)
                if iscall(sym) && operation(sym) === getindex &&
                        is_parameter(sys, arguments(sym)[1])
                    sym = arguments(sym)[1]
                else
                    error("Expected discrete variable $sym in callback to be a parameter")
                end
            end

            # Only `foo(t)`-esque parameters can be saved
            if is_variable_like_symbolic(sym, get_iv(sys)::SymbolicT) ||
                    iscall(sym) && operation(sym) isa Hold
                clocks = get!(BitSet, disc_param_callbacks, sym)
                push!(clocks, i + offset)
            elseif is_variable_floatingpoint(sym)
                insert_by_type!(constant_buffers, sym, symtype(sym))
            else
                stype = symtype(sym)
                if stype <: FnType
                    stype = fntype_to_function_type(stype)::TypeT
                end
                insert_by_type!(nonnumeric_buffers, sym, stype)
            end
        end
    end
    return
end

function get_buffer_sizes_and_idxs(::Type{BufT}, sys::AbstractSystem, buffers::Dict) where {BufT}
    idxs = BufT()
    buffer_sizes = BufferTemplate[]
    # Read from the declarations, since a callback may contribute an equal symbol without metadata.
    shapes = Dict{SymbolicT, DeclaredRangesT}(
        p => Tuple(UnitRange{Int}(r) for r in SU.shape(p))
            for p in parameters(sys) if is_shaped_parameter(p)
    )
    # Shaped parameters do not share a buffer with other parameters of the same type: replacing
    # one of those may change the element type of its buffer, and with it the declared type.
    for (T, allps) in buffers, shaped in (false, true)
        buf = filter(p -> haskey(shapes, p) == shaped, collect(allps))
        isempty(buf) && continue
        i = length(buffer_sizes) + 1
        for (j, p) in enumerate(buf)
            ttp = default_toterm(p)
            rp = renamespace(sys, p)
            rttp = renamespace(sys, ttp)
            idxs[p] = (i, j)
            idxs[ttp] = (i, j)
            idxs[rp] = (i, j)
            idxs[rttp] = (i, j)
        end
        if T <: SU.FnType
            T = Any
        end
        bufshapes = shaped ? DeclaredRangesT[shapes[p] for p in buf] : DeclaredRangesT[]
        push!(buffer_sizes, BufferTemplate(T, length(buf), bufshapes))
    end
    return idxs, buffer_sizes
end

function SymbolicIndexingInterface.is_variable(ic::IndexCache, sym)
    return variable_index(ic, sym) !== nothing
end

function SymbolicIndexingInterface.variable_index(ic::IndexCache, sym::Union{Num, Symbolics.Arr, Symbolics.CallAndWrap})
    return variable_index(ic, unwrap(sym))
end
function SymbolicIndexingInterface.variable_index(ic::IndexCache, sym::Symbol)
    sym = get(ic.symbol_to_variable, sym, nothing)
    sym === nothing && return nothing
    return variable_index(ic, sym)
end
function SymbolicIndexingInterface.variable_index(ic::IndexCache, sym::SymbolicT)
    idx = check_index_map(ic.unknown_idx, sym)
    idx === nothing || return idx
    iscall(sym) && operation(sym) == getindex || return nothing
    args = arguments(sym)
    idx = variable_index(ic, args[1])
    idx === nothing && return nothing
    return idx[unwrap_const.(args[2:end])...]
end
SymbolicIndexingInterface.variable_index(ic::IndexCache, sym) = false

function SymbolicIndexingInterface.is_parameter(ic::IndexCache, sym)
    return parameter_index(ic, sym) !== nothing
end

function SymbolicIndexingInterface.parameter_index(ic::IndexCache, sym::Union{Num, Symbolics.Arr, Symbolics.CallAndWrap})
    return parameter_index(ic, unwrap(sym))
end
function SymbolicIndexingInterface.parameter_index(ic::IndexCache, sym::Symbol)
    sym = get(ic.symbol_to_variable, sym, nothing)
    sym === nothing && return nothing
    return parameter_index(ic, sym)
end

# Read from the storage slot, so that every symbol equal to the declared one gets the same index.
function declared_ranges(templates::Vector{BufferTemplate}, (i, j)::Tuple{Int, Int})
    shapes = templates[i].shapes
    return isempty(shapes) ? nothing : shapes[j]
end

function SymbolicIndexingInterface.parameter_index(ic::IndexCache, sym::SymbolicT)
    validate_size = Symbolics.isarraysymbolic(sym) && symbolic_has_known_size(sym)
    return if (idx = check_index_map(ic.tunable_idx, sym)) !== nothing
        ParameterIndex(SciMLStructures.Tunable(), idx, validate_size)
    elseif (idx = check_index_map(ic.initials_idx, sym)) !== nothing
        ParameterIndex(SciMLStructures.Initials(), idx, validate_size)
    elseif (idx = check_index_map(ic.discrete_idx, sym)) !== nothing
        ParameterIndex(
            SciMLStructures.Discrete(), (idx.buffer_idx, idx.idx_in_buffer), validate_size
        )
    elseif (idx = check_index_map(ic.constant_idx, sym)) !== nothing
        shape = declared_ranges(ic.constant_buffer_sizes, idx)
        ParameterIndex(SciMLStructures.Constants(), idx, validate_size, shape)
    elseif (idx = check_index_map(ic.nonnumeric_idx, sym)) !== nothing
        shape = declared_ranges(ic.nonnumeric_buffer_sizes, idx)
        ParameterIndex(NONNUMERIC_PORTION, idx, validate_size, shape)
    elseif (idx = check_index_map(ic.caches_idx, sym)) !== nothing
        ParameterIndex(SciMLStructures.Caches(), idx, validate_size)
    elseif (elem = split_indexed_var_indices(sym)) !== nothing
        # `p[i]` or an operator-wrapped element such as `Sample(clk)(x[i])`
        arr, idxs = elem
        pidx = parameter_index(ic, arr)
        pidx === nothing && return nothing
        if pidx.portion == SciMLStructures.Tunable()
            ParameterIndex(
                pidx.portion,
                Origin(first.(axes(arr)))(reshape(pidx.idx, size(arr)))[value.(idxs)...],
                pidx.validate_size
            )
        else
            ParameterIndex(pidx.portion, (pidx.idx..., value.(idxs)...), pidx.validate_size)
        end
    end
end

function SymbolicIndexingInterface.is_timeseries_parameter(ic::IndexCache, sym)
    return timeseries_parameter_index(ic, sym) !== nothing
end

function SymbolicIndexingInterface.timeseries_parameter_index(ic::IndexCache, sym::Union{Num, Symbolics.Arr, Symbolics.CallAndWrap})
    return timeseries_parameter_index(ic, unwrap(sym))
end
function SymbolicIndexingInterface.timeseries_parameter_index(ic::IndexCache, sym::Symbol)
    sym = get(ic.symbol_to_variable, sym, nothing)
    sym === nothing && return nothing
    return timeseries_parameter_index(ic, sym)
end
function SymbolicIndexingInterface.timeseries_parameter_index(ic::IndexCache, sym)
    idx = check_index_map(ic.discrete_idx, sym)
    idx === nothing ||
        return ParameterTimeseriesIndex(idx.clock_idx, (idx.buffer_idx, idx.idx_in_clock))
    sym isa SymbolicT || return nothing
    elem = split_indexed_var_indices(sym)
    elem === nothing && return nothing
    arr, idxs = elem
    idx = timeseries_parameter_index(ic, arr)
    idx === nothing && return nothing
    return ParameterTimeseriesIndex(
        idx.timeseries_idx, (idx.parameter_idx..., value.(idxs)...)
    )
end

function check_index_map(idxmap::Dict{SymbolicT, V}, sym::SymbolicT)::Union{V, Nothing} where {V}
    idx = get(idxmap, sym, nothing)
    idx === nothing || return idx
    dsym = default_toterm(sym)
    isequal(sym, dsym) && return nothing
    idx = get(idxmap, dsym, nothing)
    idx === nothing || return idx
    return nothing
end

const ReorderedParametersT = Vector{Union{Vector{SymbolicT}, Vector{Vector{SymbolicT}}}}

struct ReorderedDefaultParameters
    value::ReorderedParametersT
end

function should_invalidate_mutable_cache_entry(::Type{ReorderedDefaultParameters}, patch::NamedTuple)
    return haskey(patch, :ps) || haskey(patch, :index_cache)
end

function _copy_reordered(v::ReorderedParametersT)
    return ReorderedParametersT(
        map(v) do inner
            inner isa Vector{SymbolicT} ? copy(inner) : map(copy, inner)
        end
    )
end

function reorder_parameters(sys::AbstractSystem; kwargs...)
    if isempty(kwargs) && sys isa System && has_index_cache(sys) && get_index_cache(sys) !== nothing
        cached = check_mutable_cache(sys, ReorderedDefaultParameters, ReorderedDefaultParameters, nothing)
        if cached isa ReorderedDefaultParameters
            return _copy_reordered(cached.value)
        end
        val = reorder_parameters(
            get_index_cache(sys)::IndexCache, parameters(sys; initial_parameters = true)
        )
        store_to_mutable_cache!(sys, ReorderedDefaultParameters, ReorderedDefaultParameters(val))
        return _copy_reordered(val)
    end
    return reorder_parameters(sys, parameters(sys; initial_parameters = true); kwargs...)
end

function reorder_parameters(sys::AbstractSystem, ps; kwargs...)
    if has_index_cache(sys) && get_index_cache(sys) !== nothing
        return reorder_parameters(get_index_cache(sys)::IndexCache, ps; kwargs...)
    elseif ps isa Tuple
        return ReorderedParametersT(collect(ps))
    else
        return eltype(ReorderedParametersT)[ps]
    end
end

const COMMON_DEFAULT_VAR = unwrap(only(@variables __DEF__))

function reorder_parameters(ic::IndexCache, ps::Vector{SymbolicT}; drop_missing = false, flatten = true)
    result = ReorderedParametersT()
    isempty(ps) && return result
    param_buf = fill(COMMON_DEFAULT_VAR, ic.tunable_buffer_size.length)
    if !isempty(param_buf) || !flatten
        push!(result, param_buf)
    end
    initials_buf = fill(COMMON_DEFAULT_VAR, ic.initials_buffer_size.length)
    if !isempty(initials_buf) || !flatten
        push!(result, initials_buf)
    end

    disc_buf = Vector{SymbolicT}[]
    for bufszs in ic.discrete_buffer_sizes
        push!(disc_buf, fill(COMMON_DEFAULT_VAR, sum(x -> x.length, bufszs)))
    end
    const_buf = Vector{SymbolicT}[]
    for bufsz in ic.constant_buffer_sizes
        push!(const_buf, fill(COMMON_DEFAULT_VAR, bufsz.length))
    end
    nonnumeric_buf = Vector{SymbolicT}[]
    for bufsz in ic.nonnumeric_buffer_sizes
        push!(nonnumeric_buf, fill(COMMON_DEFAULT_VAR, bufsz.length))
    end
    caches_buf = Vector{SymbolicT}[]
    for bufsz in ic.caches_buffer_sizes
        push!(caches_buf, fill(COMMON_DEFAULT_VAR, bufsz.length))
    end
    if flatten
        append!(result, disc_buf)
        append!(result, const_buf)
        append!(result, nonnumeric_buf)
        append!(result, caches_buf)
    else
        push!(result, disc_buf)
        push!(result, const_buf)
        push!(result, nonnumeric_buf)
        push!(result, caches_buf)
    end
    for p in ps
        if (idx = get(ic.discrete_idx, p, nothing)) !== nothing
            disc_buf[idx.buffer_idx][idx.idx_in_buffer] = p
        elseif (i = get(ic.tunable_idx, p, nothing)) !== nothing
            if i isa Int
                param_buf[i] = p
            else
                i = (first(i)::Int):(last(i)::Int)
                for (buf_i, p_i) in zip(i, SU.stable_eachindex(p))
                    param_buf[buf_i] = p[p_i]
                end
            end
        elseif (i = get(ic.initials_idx, p, nothing)) !== nothing
            if i isa Int
                initials_buf[i] = p
            else
                i = (first(i)::Int):(last(i)::Int)
                for (buf_i, p_i) in zip(i, SU.stable_eachindex(p))
                    initials_buf[buf_i] = p[p_i]
                end
            end
        elseif (ij = get(ic.constant_idx, p, nothing)) !== nothing
            i, j = ij
            const_buf[i][j] = p
        elseif (ij = get(ic.nonnumeric_idx, p, nothing)) !== nothing
            i, j = ij
            nonnumeric_buf[i][j] = p
        elseif (ij = get(ic.caches_idx, p, nothing)) !== nothing
            i, j = ij
            caches_buf[i][j] = p
        else
            error("Invalid parameter $p")
        end
    end

    if drop_missing
        filterer = !isequal(COMMON_DEFAULT_VAR)
        for inner in result
            if inner isa Vector{SymbolicT}
                filter!(filterer, inner)
            elseif inner isa Vector{Vector{SymbolicT}}
                for buf in inner
                    filter!(filterer, buf)
                end
            end
        end
    end

    return result
end

# Given a parameter index, find the index of the buffer it is in when
# `MTKParameters` is iterated
function iterated_buffer_index(ic::IndexCache, ind::ParameterIndex)
    idx = 0
    if ind.portion isa SciMLStructures.Tunable
        return idx + 1
    elseif ic.tunable_buffer_size.length > 0
        idx += 1
    end
    if ind.portion isa SciMLStructures.Initials
        return idx + 1
    elseif ic.initials_buffer_size.length > 0
        idx += 1
    end
    if ind.portion isa SciMLStructures.Discrete
        return idx + ind.idx[1]
    elseif !isempty(ic.discrete_buffer_sizes)
        idx += length(ic.discrete_buffer_sizes)
    end
    if ind.portion isa SciMLStructures.Constants
        return idx + ind.idx[1]
    elseif !isempty(ic.constant_buffer_sizes)
        idx += length(ic.constant_buffer_sizes)
    end
    if ind.portion == NONNUMERIC_PORTION
        return idx + ind.idx[1]
    elseif !isempty(ic.nonnumeric_buffer_sizes)
        idx += length(ic.nonnumeric_buffer_sizes)
    end
    if ind.portion isa SciMLStructures.Caches
        return idx + ind.idx[1]
    end
    error("Unhandled portion $(ind.portion)")
end

function get_buffer_template(ic::IndexCache, pidx::ParameterIndex)
    (; portion, idx) = pidx

    if portion isa SciMLStructures.Tunable
        return ic.tunable_buffer_size
    elseif portion isa SciMLStructures.Initials
        return ic.initials_buffer_size
    elseif portion isa SciMLStructures.Discrete
        return ic.discrete_buffer_sizes[idx[1]][1]
    elseif portion isa SciMLStructures.Constants
        return ic.constant_buffer_sizes[idx[1]]
    elseif portion isa Nonnumeric
        return ic.nonnumeric_buffer_sizes[idx[1]]
    elseif portion isa SciMLStructures.Caches
        return ic.caches_buffer_sizes[idx[1]]
    else
        error("Unhandled portion $portion")
    end
end

fntype_to_function_type(::Type{FnType{A, R, T}}) where {A, R, T} = T
fntype_to_function_type(::Type{FnType{A, R, Nothing}}) where {A, R} = FunctionWrapper{R, A}
fntype_to_function_type(::Type{FnType{A, R}}) where {A, R} = FunctionWrapper{R, A}

"""
    reorder_dimension_by_tunables!(dest::AbstractArray, sys::AbstractSystem, arr::AbstractArray, syms; dim = 1)

Assuming the order of values in dimension `dim` of `arr` correspond to the order of tunable
parameters in the system, reorder them according to the order described in `syms`. `syms` must
be a permutation of `tunable_parameters(sys)`. The result is written to `dest`. The `size` of `dest` and
`arr` must be equal. Return `dest`.

See also: [`MTKParameters`](@ref), [`tunable_parameters`](@ref), [`reorder_dimension_by_tunables`](@ref).
"""
function reorder_dimension_by_tunables!(
        dest::AbstractArray, sys::AbstractSystem, arr::AbstractArray, syms; dim = 1
    )
    if !iscomplete(sys)
        throw(ArgumentError("A completed system is required. Call `complete` or `mtkcompile` on the system."))
    end
    if !has_index_cache(sys) || (ic = get_index_cache(sys)) === nothing
        throw(ArgumentError("The system does not have an index cache. Call `complete` or `mtkcompile` on the system with `split = true`."))
    end
    if size(dest) != size(arr)
        throw(ArgumentError("Source and destination arrays must have the same size. Got source array with size $(size(arr)) and destination with size $(size(dest))."))
    end

    dsti = 1
    for sym in syms
        idx = parameter_index(ic, sym)
        if !(idx.portion isa SciMLStructures.Tunable)
            throw(ArgumentError("`syms` must be a permutation of `tunable_parameters(sys)`. Found $sym which is not a tunable parameter."))
        end

        dstrange = dsti:(dsti + length(sym) - 1)
        dstidx = ntuple(i -> i == dim ? dstrange : (:), Val(ndims(arr)))
        destv = @view dest[dstidx...]
        dsti += length(sym)
        arridx = ntuple(i -> i == dim ? (idx.idx) : (:), Val(ndims(arr)))
        srcv = @view arr[arridx...]
        copyto!(destv, srcv)
    end
    return dest
end

"""
    reorder_dimension_by_tunables(sys::AbstractSystem, arr::AbstractArray, syms; dim = 1)

Out-of-place version of [`reorder_dimension_by_tunables!`](@ref).
"""
function reorder_dimension_by_tunables(
        sys::AbstractSystem, arr::AbstractArray, syms; dim = 1
    )
    buffer = similar(arr)
    reorder_dimension_by_tunables!(buffer, sys, arr, syms; dim)
    return buffer
end

function subset_unknowns_observed(
        ic::IndexCache, sys::AbstractSystem, newunknowns, newobsvars
    )
    unknown_idx = copy(ic.unknown_idx)
    empty!(unknown_idx)
    for (i, sym) in enumerate(newunknowns)
        ttsym = default_toterm(sym)
        rsym = renamespace(sys, sym)
        rttsym = renamespace(sys, ttsym)
        unknown_idx[sym] = unknown_idx[ttsym] = unknown_idx[rsym] = unknown_idx[rttsym] = i
    end
    observed_syms_to_timeseries = copy(ic.observed_syms_to_timeseries)
    empty!(observed_syms_to_timeseries)
    for sym in newobsvars
        ttsym = default_toterm(sym)
        rsym = renamespace(sys, sym)
        rttsym = renamespace(sys, ttsym)
        for s in (sym, ttsym, rsym, rttsym)
            observed_syms_to_timeseries[s] = ic.observed_syms_to_timeseries[sym]
        end
    end
    ic = @set ic.unknown_idx = unknown_idx
    @reset ic.observed_syms_to_timeseries = observed_syms_to_timeseries
    return ic
end

function with_additional_constant_parameter(sys::AbstractSystem, par)
    par = unwrap(par)
    ps = copy(get_ps(sys))
    push!(ps, par)
    @reset sys.ps = ps
    is_split(sys) || return sys

    ic = copy(get_index_cache(sys))
    T = symtype(par)
    bufidx = findfirst(buft -> buft.type == T && isempty(buft.shapes), ic.constant_buffer_sizes)
    if bufidx === nothing
        push!(ic.constant_buffer_sizes, BufferTemplate(T, 1))
        bufidx = length(ic.constant_buffer_sizes)
        idx_in_buf = 1
    else
        buft = ic.constant_buffer_sizes[bufidx]
        ic.constant_buffer_sizes[bufidx] = BufferTemplate(T, buft.length + 1)
        idx_in_buf = buft.length + 1
    end

    ic.constant_idx[par] = ic.constant_idx[renamespace(sys, par)] = (bufidx, idx_in_buf)
    @reset sys.index_cache = ic

    return sys
end

function with_additional_nonnumeric_parameter(sys::AbstractSystem, par)
    par = unwrap(par)
    ps = copy(get_ps(sys))
    push!(ps, par)
    @reset sys.ps = ps
    is_split(sys) || return sys

    ic = copy(get_index_cache(sys))
    T = symtype(par)
    bufidx = findfirst(buft -> buft.type == T && isempty(buft.shapes), ic.nonnumeric_buffer_sizes)
    if bufidx === nothing
        push!(ic.nonnumeric_buffer_sizes, BufferTemplate(T, 1))
        bufidx = length(ic.nonnumeric_buffer_sizes)
        idx_in_buf = 1
    else
        buft = ic.nonnumeric_buffer_sizes[bufidx]
        ic.nonnumeric_buffer_sizes[bufidx] = BufferTemplate(T, buft.length + 1)
        idx_in_buf = buft.length + 1
    end

    ic.nonnumeric_idx[par] = ic.nonnumeric_idx[renamespace(sys, par)] = (bufidx, idx_in_buf)
    @reset sys.index_cache = ic

    return sys
end
