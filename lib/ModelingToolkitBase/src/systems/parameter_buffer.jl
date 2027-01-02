symconvert(::Type{T}, ::Type{F}, x::V) where {T, F, V} = convert(promote_type(T, V), x)
symconvert(::Type{T}, ::Type{F}, x::V) where {T <: Real, F, V} = convert(T, x)
symconvert(::Type{Real}, ::Type{F}, x::Integer) where {F} = convert(F, x)
symconvert(::Type{V}, ::Type{F}, x) where {V <: AbstractArray, F} = symconvert.(eltype(V), F, x)

struct MTKParameters{T, I, D, C, N, H}
    tunable::T
    initials::I
    discrete::D
    constant::C
    nonnumeric::N
    caches::H

    function MTKParameters{T, I, D, C, N, H}(
            tunables::T, initials::I, discrete::D,
            constant::C, nonnumeric::N,
            caches::H
        ) where {T, I, D, C, N, H}
        if tunables isa StaticVector{0}
            tunables = SVector{0, eltype(tunables)}()
        end
        if initials isa StaticVector{0}
            initials = SVector{0, eltype(initials)}()
        end
        return new{typeof(tunables), typeof(initials), D, C, N, H}(
            tunables, initials,
            discrete, constant,
            nonnumeric, caches
        )
    end
    function MTKParameters(
            tunables::T, initials::I, discrete::D,
            constant::C, nonnumeric::N,
            caches::H
        ) where {T, I, D, C, N, H}
        return MTKParameters{T, I, D, C, N, H}(
            tunables, initials, discrete, constant,
            nonnumeric, caches
        )
    end
end

_unwrap_mtk_parameters(params) = SciMLBase.unwrap_parameters(params)

"""
    function MTKParameters(sys::AbstractSystem, p, u0 = Dict(); t0 = nothing)

Create an `MTKParameters` object for the system `sys`. `p` (`u0`) are symbolic maps from
parameters (unknowns) to their values. The values can also be symbolic expressions, which
are evaluated given the values of other parameters/unknowns. `u0` is only required if
the values of parameters depend on the unknowns. `t0` is the initial time, for time-
dependent systems. It is only required if the symbolic expressions also use the independent
variable of the system.

This requires that `complete` has been called on the system (usually via
`mtkcompile` or `@mtkcompile`) and the keyword `split = true` was passed (which is
the default behavior).
"""
function MTKParameters(
        sys::AbstractSystem, op; tofloat = false,
        t0 = nothing, substitution_limit = 1000, floatT = nothing,
        p_constructor = identity, fast_path = false
    )
    ic = if has_index_cache(sys) && get_index_cache(sys) !== nothing
        get_index_cache(sys)
    else
        error("Cannot create MTKParameters if system does not have index_cache")
    end
    all_ps = Set(get_ps(sys))
    diffcache_params = SU.getmetadata(sys, DiffCacheParams, Dict{SymbolicT, Int}())::Dict{SymbolicT, Int}
    if !fast_path
        op = operating_point_preprocess(sys, op)
        if floatT === nothing
            floatT = float(float_type_from_varmap(op))
        end
        op = build_operating_point(sys, op; fast_path = true)
        bound_ps = bound_parameters(sys)
        bound_ics = intersect(bound_ps, keys(op))
        isempty(bound_ics) || throw(BoundInitialConditionsError(collect(bound_ics)))
        binds = filter(!Base.Fix2(===, COMMON_MISSING) ∘ last, parent(bindings(sys)))
        no_override_merge!(op, binds)
        missing_ps = setdiff(all_ps, keys(op))
        to_rm = Set{SymbolicT}()
        for p in missing_ps
            Moshi.Match.@match p begin
                BSImpl.Term(; f, args) && if f isa Initial end => begin
                    op[p] = args[1]
                    continue
                end
                _ => nothing
            end
            arr, isarr = split_indexed_var(p)
            isarr || continue
            haskey(op, arr) || continue
            push!(to_rm, p)
        end
        setdiff!(missing_ps, keys(op), to_rm, keys(diffcache_params))
        isempty(missing_ps) || throw(MissingParametersError(collect(missing_ps)))
    end

    if floatT === nothing
        floatT = float(float_type_from_varmap(op))
    end

    if t0 !== nothing
        op[get_iv(sys)] = t0
    end

    # Substitute through `AADSubWrapper` so that `COMMON_NOTHING` holes in partially
    # specified array values are never substituted into expressions (issue #4607).
    wrapped_op = AADSubWrapper(op)
    ir = get_irstructure(sys)
    evaluate_varmap!(ir, wrapped_op, all_ps; limit = substitution_limit, allow_symbolic = true)

    tunable_buffer = Vector{ic.tunable_buffer_size.type}(
        undef, ic.tunable_buffer_size.length
    )
    initials_buffer = Vector{ic.initials_buffer_size.type}(
        undef, ic.initials_buffer_size.length
    )
    disc_buffer = Tuple(
        BlockedArray(
            Vector{subbuffer_sizes[1].type}(
                undef, sum(x -> x.length, subbuffer_sizes)
            ),
            map(x -> x.length, subbuffer_sizes)
        )
            for subbuffer_sizes in ic.discrete_buffer_sizes
    )
    const_buffer = Tuple(
        Vector{temp.type}(undef, temp.length)
            for temp in ic.constant_buffer_sizes
    )
    nonnumeric_buffer = Tuple(
        Vector{temp.type}(undef, temp.length)
            for temp in ic.nonnumeric_buffer_sizes
    )
    caches_buffer = Tuple(
        Vector{temp.type}(undef, temp.length)
            for temp in ic.caches_buffer_sizes
    )
    function set_value(sym, val)
        done = true
        if haskey(ic.tunable_idx, sym)
            idx = ic.tunable_idx[sym]
            tunable_buffer[idx] = val
        elseif haskey(ic.initials_idx, sym)
            idx = ic.initials_idx[sym]
            initials_buffer[idx] = val
        elseif haskey(ic.discrete_idx, sym)
            idx = ic.discrete_idx[sym]
            disc_buffer[idx.buffer_idx][idx.idx_in_buffer] = val
        elseif haskey(ic.constant_idx, sym)
            i, j = ic.constant_idx[sym]
            const_buffer[i][j] = val
        elseif haskey(ic.nonnumeric_idx, sym)
            i, j = ic.nonnumeric_idx[sym]
            nonnumeric_buffer[i][j] = val
        elseif !isequal(default_toterm(sym), sym)
            done = set_value(default_toterm(sym), val)
        else
            done = false
        end
        return done
    end

    diffcaches_buffer_idx = 0
    diffcache_sizes = zeros(Int, length(diffcache_params))
    if !isempty(diffcache_params)
        representative = first(keys(diffcache_params))
        diffcaches_buffer_idx, _ = ic.caches_idx[representative]
        for (param, len) in diffcache_params
            _, j = ic.caches_idx[param]
            diffcache_sizes[j] = len
        end
    end

    for sym in all_ps
        haskey(diffcache_params, sym) && continue
        _sym = Moshi.Match.@match sym begin
            BSImpl.Term(; f, args) && if f isa Pre end => args[1]
            _ => sym
        end
        val = @something get(wrapped_op, sym, nothing) get(wrapped_op, _sym, sym)
        ctype = symtype(sym)
        if !SU.isconst(val) && isinitial(sym)
            # The value of an `Initial` parameter that cannot be fully evaluated
            # refers to variables not fixed by the operating point. Treat such
            # (elements of) the value as unfixed, mirroring the `COMMON_NOTHING`
            # handling below.
            if SU.is_array_shape(SU.shape(val))
                val = BSImpl.Const{VartypeT}(
                    map(SU.stable_eachindex(val)) do i
                        el = val[i]
                        SU.isconst(el) ? unwrap_const(el) : false
                    end
                )
            else
                val = BSImpl.Const{VartypeT}(false)
            end
        end
        if !SU.isconst(val)
            unspecified, unevaluated = unresolved_array_elements(op, sym)
            if !isempty(unspecified)
                msg = "Could not evaluate value of parameter $sym. Missing values for elements $(join(unspecified, ", "))."
                if !isempty(unevaluated)
                    msg *= " Missing values for variables in the values of elements $(join(unevaluated, ", "))."
                end
                error(msg)
            end
            error(lazy"Could not evaluate value of parameter $sym. Missing values for variables in expression $val.")
        end
        if ctype <: FnType
            ctype = fntype_to_function_type(ctype)
        end
        if ctype == Real && floatT !== nothing
            ctype = floatT
        end
        if isinitial(sym)
            if val === COMMON_NOTHING
                val = COMMON_FALSE
            elseif SU.is_array_shape(SU.shape(val)) && any(Base.Fix2(===, COMMON_NOTHING) ∘ Base.Fix1(getindex, val), SU.stable_eachindex(val))
                val = map(x -> x === COMMON_NOTHING ? false : unwrap_const(x), collect(val))
            end
        end
        val = symconvert(ctype, floatT, unwrap_const(val))
        set_value(sym, val)
    end
    tunable_buffer = narrow_buffer_type(tunable_buffer; p_constructor)
    if isempty(tunable_buffer)
        tunable_buffer = SVector{0, Float64}()
    end
    initials_buffer = narrow_buffer_type(initials_buffer; p_constructor)
    if isempty(initials_buffer)
        initials_buffer = SVector{0, Float64}()
    end
    disc_buffer = narrow_buffer_type.(disc_buffer; p_constructor)
    const_buffer = narrow_buffer_type.(const_buffer; p_constructor)

    if !iszero(diffcaches_buffer_idx)
        cache_elT = eltype(initials_buffer)
        diffcaches_elT = DiffCacheAllocatorAPIWrapper{cache_elT}
        @reset caches_buffer[diffcaches_buffer_idx] = Vector{diffcaches_elT}(caches_buffer[diffcaches_buffer_idx])
        for (i, len) in enumerate(diffcache_sizes)
            caches_buffer[diffcaches_buffer_idx][i] = DiffCacheAllocatorAPIWrapper(DiffCache(zeros(cache_elT, len)))
        end
    end
    # Don't narrow nonnumeric types
    if !isempty(nonnumeric_buffer)
        nonnumeric_buffer = map(p_constructor, nonnumeric_buffer)
    end

    mtkps = MTKParameters{
        typeof(tunable_buffer), typeof(initials_buffer), typeof(disc_buffer),
        typeof(const_buffer), typeof(nonnumeric_buffer), typeof(caches_buffer),
    }(
        tunable_buffer,
        initials_buffer, disc_buffer, const_buffer, nonnumeric_buffer, caches_buffer
    )
    return mtkps
end

"""
    $(TYPEDSIGNATURES)

Append freshly allocated cache buffers described by `cache_templates` to the `caches`
portion of `p`. The leading `length(ic.caches_buffer_sizes)` buffers are the persistent
`DiffCache` buffers registered in the index cache and are kept; anything appended by an
earlier call is dropped.
"""
function rebuild_with_caches(ic::IndexCache, p::MTKParameters, cache_templates::BufferTemplate...)
    return _rebuild_with_caches(p, length(ic.caches_buffer_sizes), cache_templates)
end

# Compatibility method for callers that predate the `IndexCache` argument. The
# persistent `DiffCache` buffers are recognised by their element type.
function rebuild_with_caches(p::MTKParameters, cache_templates::BufferTemplate...)
    npersistent = 0
    for buf in p.caches
        eltype(buf) <: DiffCacheAllocatorAPIWrapper || break
        npersistent += 1
    end
    return _rebuild_with_caches(p, npersistent, cache_templates)
end

# Zeroed because `remake` reads these before any `CacheWriter` runs, and leftover NaNs
# leak into reverse-mode gradients. Singletons (e.g. a cached `π`) have no `zero`.
_new_cache_buffer(::Type{T}, n::Int) where {T <: Number} =
    Base.issingletontype(T) ? Vector{T}(undef, n) : zeros(T, n)
# Non-numeric buffers stay `undef`, so an early read throws.
_new_cache_buffer(::Type{T}, n::Int) where {T} = Vector{T}(undef, n)

function _rebuild_with_caches(p::MTKParameters, npersistent::Int, cache_templates)
    buffers = map(cache_templates) do template
        _new_cache_buffer(template.type, template.length)
    end
    persistent = ntuple(Base.Fix1(getindex, p.caches), npersistent)
    return @set p.caches = (persistent..., buffers...)
end

function narrow_buffer_type(buffer::AbstractArray; p_constructor = identity)
    type = Union{}
    for x in buffer
        type = promote_type(type, typeof(x))
    end
    return p_constructor(type.(buffer))
end

function narrow_buffer_type(
        buffer::AbstractArray{<:AbstractArray}; p_constructor = identity
    )
    type = Union{}
    for arr in buffer
        if !isempty(arr) && isconcretetype(eltype(arr))
            type = promote_type(type, eltype(arr))
            continue
        end
        for x in arr
            type = promote_type(type, typeof(x))
        end
    end
    buffer = map(buffer) do buf
        p_constructor(type.(buf))
    end
    return p_constructor(buffer)
end

function narrow_buffer_type(buffer::BlockedArray; p_constructor = identity)
    narrowed = if eltype(buffer) <: AbstractArray
        narrow_buffer_type.(buffer; p_constructor)
    else
        buffer
    end
    type = Union{}
    for x in narrowed
        type = promote_type(type, typeof(x))
    end
    tmp = p_constructor(type.(narrowed))
    blocks = ntuple(Val(ndims(narrowed))) do i
        bsizes = blocksizes(narrowed, i)
        p_constructor(Int.(bsizes))
    end
    return BlockedArray(tmp, blocks...)
end

function buffer_to_arraypartition(buf)
    return ArrayPartition(ntuple(i -> _buffer_to_arrp_helper(buf[i]), Val(length(buf))))
end

_buffer_to_arrp_helper(v::T) where {T} = _buffer_to_arrp_helper(eltype(T), v)
_buffer_to_arrp_helper(::Type{<:AbstractArray}, v) = buffer_to_arraypartition(v)
_buffer_to_arrp_helper(::Any, v) = v

function _split_helper(buf_v::T, recurse, raw, idx) where {T}
    return _split_helper(eltype(T), buf_v, recurse, raw, idx)
end

function _split_helper(::Type{<:AbstractArray}, buf_v, ::Val{N}, raw, idx) where {N}
    iszero(N) && return _split_helper((), buf_v, (), raw, idx)
    return map(b -> _split_helper(eltype(b), b, Val(N - 1), raw, idx), buf_v)
end

function _split_helper(
        ::Type{<:AbstractArray}, buf_v::BlockedArray, ::Val{N}, raw, idx
    ) where {N}
    iszero(N) && return _split_helper((), buf_v, (), raw, idx)
    return BlockedArray(
        map(b -> _split_helper(eltype(b), b, Val(N - 1), raw, idx), buf_v),
        blocksizes(buf_v, 1)
    )
end

function _split_helper(::Type{<:AbstractArray}, buf_v::Tuple, ::Val{N}, raw, idx) where {N}
    iszero(N) && return _split_helper((), buf_v, (), raw, idx)
    return ntuple(
        i -> _split_helper(eltype(buf_v[i]), buf_v[i], Val(N - 1), raw, idx),
        Val(length(buf_v))
    )
end

function _split_helper(_, buf_v, _, raw, idx)
    res = reshape(raw[idx[]:(idx[] + length(buf_v) - 1)], size(buf_v))
    idx[] += length(buf_v)
    # The canonical vector of a nonnumeric or cache portion is untyped, so the slice takes the
    # buffer's type, which its values have to match.
    return isconcretetype(eltype(raw)) ? res : copyto!(similar(buf_v), res)
end

function _split_helper(_, buf_v::BlockedArray, _, raw, idx)
    res = BlockedArray(
        reshape(raw[idx[]:(idx[] + length(buf_v) - 1)], size(buf_v)), blocksizes(buf_v, 1)
    )
    idx[] += length(buf_v)
    return res
end

function split_into_buffers(raw::AbstractArray, buf, recurse = Val(1))
    idx = Ref(1)
    return ntuple(i -> _split_helper(buf[i], recurse, raw, idx), Val(length(buf)))
end

function _update_tuple_helper(buf_v::T, raw, idx) where {T}
    return _update_tuple_helper(eltype(T), buf_v, raw, idx)
end

function _update_tuple_helper(::Type{<:AbstractArray}, buf_v, raw, idx)
    return ntuple(i -> _update_tuple_helper(buf_v[i], raw, idx), length(buf_v))
end

function _update_tuple_helper(::Any, buf_v, raw, idx)
    copyto!(buf_v, view(raw, idx[]:(idx[] + length(buf_v) - 1)))
    idx[] += length(buf_v)
    return nothing
end

function update_tuple_of_buffers(raw::AbstractArray, buf)
    idx = Ref(1)
    return ntuple(i -> _update_tuple_helper(buf[i], raw, idx), Val(length(buf)))
end

SciMLStructures.isscimlstructure(::MTKParameters) = true

SciMLStructures.ismutablescimlstructure(::MTKParameters) = true

function SciMLStructures.canonicalize(::SciMLStructures.Tunable, p::MTKParameters)
    arr = p.tunable
    repack = let p = p
        function (new_val)
            return SciMLStructures.replace(SciMLStructures.Tunable(), p, new_val)
        end
    end
    return arr, repack, true
end

"""
    $(TYPEDSIGNATURES)

Return `buffer` in a form that can be stored in the `tunable` or `initials` portion of
`MTKParameters`. A `Base.ReinterpretArray`, which is what `PreallocationTools.get_tmp`
returns for dual numbers, is copied into an `Array`: code that rebuilds the parameter
object (such as the initialization parameter map) returns `Array`s, and the result has to
be assignable to an integrator typed on the original parameter object.

Because of this copy, the parameter object returned by `SciMLStructures.replace` does not
always alias the buffer passed to it. Update values through the returned parameter object
(for example with a `setp` setter), not by writing to the buffer afterwards.
"""
storable_numeric_buffer(buffer) = buffer
storable_numeric_buffer(buffer::Base.ReinterpretArray) = collect(buffer)

function SciMLStructures.replace(::SciMLStructures.Tunable, p::MTKParameters, newvals)
    @reset p.tunable = storable_numeric_buffer(newvals)
    return p
end

function SciMLStructures.replace!(::SciMLStructures.Tunable, p::MTKParameters, newvals)
    copyto!(p.tunable, newvals)
    return nothing
end

function SciMLStructures.canonicalize(::SciMLStructures.Initials, p::MTKParameters)
    arr = p.initials
    repack = let p = p
        function (new_val)
            return SciMLStructures.replace(SciMLStructures.Initials(), p, new_val)
        end
    end
    return arr, repack, true
end

function SciMLStructures.replace(::SciMLStructures.Initials, p::MTKParameters, newvals)
    @reset p.initials = storable_numeric_buffer(newvals)
    return p
end

function SciMLStructures.replace!(::SciMLStructures.Initials, p::MTKParameters, newvals)
    copyto!(p.initials, newvals)
    return nothing
end

for (Portion, field, recurse) in [
        (SciMLStructures.Discrete, :discrete, 1)
        (SciMLStructures.Constants, :constant, 1)
        (Nonnumeric, :nonnumeric, 1)
        (SciMLStructures.Caches, :caches, 1)
    ]
    @eval function SciMLStructures.canonicalize(::$Portion, p::MTKParameters)
        as_vector = buffer_to_arraypartition(p.$field)
        repack = let p = p
            function (new_val)
                return SciMLStructures.replace(($Portion)(), p, new_val)
            end
        end
        return as_vector, repack, true
    end

    @eval function SciMLStructures.replace(::$Portion, p::MTKParameters, newvals)
        @reset p.$field = split_into_buffers(newvals, p.$field, Val($recurse))
        return p
    end

    @eval function SciMLStructures.replace!(::$Portion, p::MTKParameters, newvals)
        update_tuple_of_buffers(newvals, p.$field)
        return nothing
    end
end

_copy_buffer(buf) = eltype(buf) <: Real ? copy(buf) : copy.(buf)

function Base.copy(p::MTKParameters)
    tunable = copy(p.tunable)
    initials = copy(p.initials)
    # `map` over the tuple keeps the type of every buffer; a `Tuple` of a generator is only
    # inferred as `Tuple`.
    discrete = map(_copy_buffer, p.discrete)
    constant = map(_copy_buffer, p.constant)
    nonnumeric = isempty(p.nonnumeric) ? p.nonnumeric : copy.(p.nonnumeric)
    caches = isempty(p.caches) ? p.caches : copy.(p.caches)
    return MTKParameters(
        tunable,
        initials,
        discrete,
        constant,
        nonnumeric,
        caches
    )
end

function ArrayInterface.ismutable(
        ::Type{
            MTKParameters{
                T, I, D, C, N, H,
            },
        }
    ) where {T, I, D, C, N, H}
    return ArrayInterface.ismutable(T) || ArrayInterface.ismutable(I) ||
        any(ArrayInterface.ismutable, fieldtypes(D)) ||
        any(ArrayInterface.ismutable, fieldtypes(C)) ||
        any(ArrayInterface.ismutable, fieldtypes(N))
end

function SymbolicIndexingInterface.parameter_values(p::MTKParameters, pind::ParameterIndex)
    return _ducktyped_parameter_values(p, pind)
end

# Indexing a buffer tuple with a runtime `i` is type-unstable once it holds four or more types,
# which is a dynamic dispatch that `juliac --trim` rejects. Walking the tuple narrows each access.
@inline function _buffer_getindex(bufs::Tuple{}, i::Int, j, k)
    throw(BoundsError(bufs, i))
end
@inline function _buffer_getindex(bufs::Tuple, i::Int, j, k)
    if i === 1
        buf = first(bufs)
        return isempty(k) ? buf[j] : buf[j][k...]
    end
    return _buffer_getindex(Base.tail(bufs), i - 1, j, k)
end
@inline _buffer_getindex(bufs, i::Int, j, k) = isempty(k) ? bufs[i][j] : bufs[i][j][k...]

@inline function _buffer_setindex!(bufs::Tuple{}, val, i::Int, j, k, validate_size::Bool)
    throw(BoundsError(bufs, i))
end
@inline function _buffer_setindex!(bufs::Tuple, val, i::Int, j, k, validate_size::Bool)
    if i === 1
        buf = first(bufs)
        if isempty(k)
            if validate_size && size(val) !== size(buf[j])
                throw(InvalidParameterSizeException(size(buf[j]), size(val)))
            end
            buf[j] = val
        else
            buf[j][k...] = val
        end
        return nothing
    end
    return _buffer_setindex!(Base.tail(bufs), val, i - 1, j, k, validate_size)
end

function _ducktyped_parameter_values(p, pind::ParameterIndex)
    @unpack portion, idx = pind
    if portion isa SciMLStructures.Tunable
        return idx isa Int ? p.tunable[idx] : view(p.tunable, idx)
    end
    if portion isa SciMLStructures.Initials
        return idx isa Int ? p.initials[idx] : view(p.initials, idx)
    end
    i, j, k... = idx
    if portion isa SciMLStructures.Discrete
        return _buffer_getindex(p.discrete, i, j, k)
    elseif portion isa SciMLStructures.Constants
        return _buffer_getindex(p.constant, i, j, k)
    elseif portion === NONNUMERIC_PORTION
        return _buffer_getindex(p.nonnumeric, i, j, k)
    elseif portion isa SciMLStructures.Caches
        return _buffer_getindex(p.caches, i, j, k)
    else
        error("Unhandled portion $portion")
    end
end

function SymbolicIndexingInterface.set_parameter!(
        p::MTKParameters, val, pidx::ParameterIndex
    )
    @unpack portion, idx, validate_size = pidx
    if portion isa SciMLStructures.Tunable
        if validate_size && size(val) !== size(idx)
            throw(InvalidParameterSizeException(size(idx), size(val)))
        end
        p.tunable[idx] = val
    elseif portion isa SciMLStructures.Initials
        if validate_size && size(val) !== size(idx)
            throw(InvalidParameterSizeException(size(idx), size(val)))
        end
        p.initials[idx] = val
    else
        i, j, k... = idx
        if portion isa SciMLStructures.Discrete
            _buffer_setindex!(p.discrete, val, i, j, k, validate_size)
        elseif portion isa SciMLStructures.Constants
            _buffer_setindex!(p.constant, val, i, j, k, validate_size)
        elseif portion === NONNUMERIC_PORTION
            # Nonnumeric elements and caches have no `size`.
            _buffer_setindex!(p.nonnumeric, val, i, j, k, false)
        elseif portion isa SciMLStructures.Caches
            _buffer_setindex!(p.caches, val, i, j, k, false)
        else
            error("Unhandled portion $portion")
        end
    end
    return nothing
end

function restore_static_buffers(oldbufs::Tuple, newbufs::Tuple)
    return ntuple(Val(length(newbufs))) do i
        similar_type.(oldbufs[i], eltype(newbufs[i]))(newbufs[i])
    end
end

function narrow_buffer_type_and_fallback_undefs(
        oldbuf::AbstractVector, newbuf::AbstractVector
    )
    type = Union{}
    for i in eachindex(newbuf)
        isassigned(newbuf, i) || continue
        type = promote_type(type, typeof(newbuf[i]))
    end
    if type == Union{}
        type = eltype(oldbuf)
    end
    newerbuf = similar(newbuf, type)
    for i in eachindex(newbuf)
        if isassigned(newbuf, i)
            newerbuf[i] = newbuf[i]
        else
            newerbuf[i] = oldbuf[i]
        end
    end
    return newerbuf
end

function validate_parameter_type(ic::IndexCache, p, idx::ParameterIndex, val)
    p = unwrap(p)
    if p isa Symbol
        p = get(ic.symbol_to_variable, p, nothing)
        p === nothing && return validate_parameter_type(ic, idx, val)
    end
    stype = symtype(p)
    sz = if stype <: AbstractArray
        size(p)
    elseif stype <: Number
        size(p)
    else
        SU.Unknown(-1)
    end
    return validate_parameter_type(ic, stype, sz, p, idx, val)
end

function validate_parameter_type(ic::IndexCache, idx::ParameterIndex, val)
    stype = get_buffer_template(ic, idx).type
    if (
            idx.portion == SciMLStructures.Tunable() ||
                idx.portion == SciMLStructures.Initials()
        ) && !(idx.idx isa Int)
        stype = AbstractArray{<:stype}
    end
    return validate_parameter_type(
        ic, stype, SU.Unknown(-1), nothing, idx, val
    )
end

function validate_parameter_type(ic::IndexCache, stype, sz, sym, index, val)
    (; portion) = index
    if stype <: FnType
        stype = fntype_to_function_type(stype)
    end
    # Nonnumeric and cache parameters have to match the type
    if portion === NONNUMERIC_PORTION || portion isa SciMLStructures.Caches
        val isa stype && return nothing
        throw(
            ParameterTypeException(
                :validate_parameter_type, sym === nothing ? index : sym, stype, val
            )
        )
    end
    # Array parameters need array values...
    if stype <: AbstractArray && !isa(val, AbstractArray)
        throw(
            ParameterTypeException(
                :validate_parameter_type, sym === nothing ? index : sym, stype, val
            )
        )
    end
    # ... and must match sizes
    if stype <: AbstractArray && !(sz isa SU.Unknown) && size(val) != sz
        throw(InvalidParameterSizeException(sym, val))
    end
    # Early exit
    val isa stype && return nothing
    return if stype <: AbstractArray
        # Arrays need handling when eltype is `Real` (accept any real array)
        etype = eltype(stype)
        if etype <: Real
            etype = Real
        end
        # This is for duals and other complicated number types
        etype = SciMLBase.parameterless_type(etype)
        eltype(val) <: etype || throw(
            ParameterTypeException(
                :validate_parameter_type, sym === nothing ? index : sym, AbstractArray{etype}, val
            )
        )
    else
        # Real check
        if stype <: Real
            stype = Real
        end
        stype = SciMLBase.parameterless_type(stype)
        val isa stype ||
            throw(
            ParameterTypeException(
                :validate_parameter_type, sym === nothing ? index : sym, stype, val
            )
        )
    end
end

function indp_to_system(indp)
    while hasmethod(symbolic_container, Tuple{typeof(indp)})
        indp = symbolic_container(indp)
    end
    return indp
end

function SymbolicIndexingInterface.remake_buffer(indp, oldbuf::MTKParameters, idxs, vals)
    return _remake_buffer(indp, oldbuf, idxs, vals)
end

function _remake_buffer(indp, oldbuf::MTKParameters, idxs, vals; validate = true)
    return __remake_buffer(indp, oldbuf, idxs, vals; validate)
end

function __remake_buffer(indp, oldbuf::MTKParameters, idxs, vals; validate = true)
    newbuf = @set oldbuf.tunable = similar(oldbuf.tunable, Any)
    @reset newbuf.initials = similar(oldbuf.initials, Any)
    @reset newbuf.discrete = Tuple(similar(buf, Any) for buf in newbuf.discrete)
    @reset newbuf.constant = Tuple(similar(buf, Any) for buf in newbuf.constant)
    @reset newbuf.nonnumeric = Tuple(similar(buf, Any) for buf in newbuf.nonnumeric)

    function handle_parameter(ic, sym, idx, val)
        if validate
            if sym === nothing
                validate_parameter_type(ic, idx, val)
            else
                validate_parameter_type(ic, sym, idx, val)
            end
        end
        # `ParameterIndex(idx)` turns off size validation since it relies on there
        # being an existing value
        return set_parameter!(newbuf, val, ParameterIndex(idx))
    end

    handled_idxs = Set{ParameterIndex}()
    # If the parameter buffer is an `MTKParameters` object, `indp` must eventually drill
    # down to an `AbstractSystem` using `symbolic_container`. We leverage this to get
    # the index cache.
    sys = indp_to_system(indp)
    ic = get_index_cache(sys)
    for (idx, val) in zip(idxs, vals)
        sym = nothing
        if val === missing
            val = get_temporary_value(idx)
        end
        if symbolic_type(idx) == ScalarSymbolic()
            sym = idx
            idx = parameter_index(ic, sym)
            if idx === nothing
                @SciMLMessage(
                    "Symbolic variable $sym is not a (non-dependent) parameter in the system",
                    _system_verbosity(sys), :parameter_not_in_system
                )
                continue
            end
            idx in handled_idxs && continue
            handle_parameter(ic, sym, idx, val)
            push!(handled_idxs, idx)
        elseif symbolic_type(idx) == ArraySymbolic()
            sym = idx
            idx = parameter_index(ic, sym)
            if idx === nothing
                symbolic_has_known_size(sym) ||
                    throw(ParameterNotInSystem(sym))
                size(sym) == size(val) || throw(InvalidParameterSizeException(sym, val))

                for (i, vali) in zip(eachindex(sym), eachindex(val))
                    idx = parameter_index(ic, sym[i])
                    if idx === nothing
                        @SciMLMessage(
                            "Symbolic variable $sym is not a (non-dependent) parameter in the system",
                            _system_verbosity(sys), :parameter_not_in_system
                        )
                        continue
                    end
                    # Intentionally don't check handled_idxs here because array variables always take priority
                    # See Issue#2804
                    handle_parameter(ic, sym[i], idx, val[vali])
                    push!(handled_idxs, idx)
                end
            else
                idx in handled_idxs && continue
                handle_parameter(ic, sym, idx, val)
                push!(handled_idxs, idx)
            end
        else # NotSymbolic
            if !(idx isa ParameterIndex)
                throw(ArgumentError("Expected index for parameter to be a symbolic variable or `ParameterIndex`, got $idx"))
            end
            handle_parameter(ic, nothing, idx, val)
        end
    end

    @reset newbuf.tunable = narrow_buffer_type_and_fallback_undefs(
        oldbuf.tunable, newbuf.tunable
    )
    if eltype(newbuf.tunable) <: Integer
        T = promote_type(eltype(newbuf.tunable), Float64)
        @reset newbuf.tunable = T.(newbuf.tunable)
    end
    @reset newbuf.initials = narrow_buffer_type_and_fallback_undefs(
        oldbuf.initials, newbuf.initials
    )
    if eltype(newbuf.initials) <: Integer
        T = promote_type(eltype(newbuf.initials), Float64)
        @reset newbuf.initials = T.(newbuf.initials)
    end
    @reset newbuf.discrete = narrow_buffer_type_and_fallback_undefs.(
        oldbuf.discrete, newbuf.discrete
    )
    @reset newbuf.constant = narrow_buffer_type_and_fallback_undefs.(
        oldbuf.constant, newbuf.constant
    )
    for (oldv, newv) in zip(oldbuf.nonnumeric, newbuf.nonnumeric)
        for i in eachindex(oldv)
            isassigned(newv, i) && continue
            newv[i] = oldv[i]
        end
    end
    @reset newbuf.nonnumeric = Tuple(
        typeof(oldv)(newv) for (oldv, newv) in zip(oldbuf.nonnumeric, newbuf.nonnumeric)
    )
    if !ArrayInterface.ismutable(oldbuf)
        @reset newbuf.tunable = similar_type(oldbuf.tunable, eltype(newbuf.tunable))(newbuf.tunable)
        @reset newbuf.initials = similar_type(oldbuf.initials, eltype(newbuf.initials))(newbuf.initials)
        @reset newbuf.discrete = restore_static_buffers(oldbuf.discrete, newbuf.discrete)
        @reset newbuf.constant = restore_static_buffers(oldbuf.constant, newbuf.constant)
        @reset newbuf.nonnumeric = restore_static_buffers(oldbuf.nonnumeric, newbuf.nonnumeric)
    end
    return newbuf
end

# Tuple setters read by position. Array setters pair values by iteration.
parameter_update_pairs(idxs::Tuple, vals) = ((idxs[i], vals[i]) for i in eachindex(idxs))
parameter_update_pairs(idxs::AbstractArray, vals) = zip(idxs, vals)

function check_scalar_bigfloat_updates(indp::AbstractSystem, oldbuf::MTKParameters, updates)
    has_index_cache(indp) || return nothing
    ic = get_index_cache(indp)
    ic isa IndexCache || return nothing

    lossy = nothing
    for (idx, val) in updates
        (val isa BigFloat || lossy !== nothing) && idx.idx isa Tuple{Int, Int} || continue
        discrete = idx.portion isa SciMLStructures.Discrete
        discrete || idx.portion isa SciMLStructures.Constants || continue
        buffer, slot = idx.idx
        key = (discrete, buffer, slot)
        # Any later write supersedes the earlier one, even when it is not a BigFloat.
        lossy === nothing || delete!(lossy, key)
        val isa BigFloat || continue
        get_buffer_template(ic, idx).type === Real || continue
        buffers = discrete ? oldbuf.discrete : oldbuf.constant
        T = eltype(buffers[buffer])
        T <: Union{Float16, Float32, Float64} || continue
        isequal(convert(T, val), val) && continue

        if lossy === nothing
            lossy = OrderedDict{Tuple{Bool, Int, Int}, BigFloat}()
        end
        lossy[key] = val
    end
    if lossy !== nothing && !isempty(lossy)
        (discrete, buffer, _), val = first(lossy)
        buffers = discrete ? oldbuf.discrete : oldbuf.constant
        T = eltype(buffers[buffer])
        throw(InexactError(:setp_oop, T, val))
    end
    return nothing
end

# Element writes need independent backing even when the entry came from a
# preceding whole-array replacement.
@inline _own_entry!(newbufs::Tuple{}, oldbufs::Tuple{}, i::Int, j, supplied) = throw(BoundsError(newbufs, i))
@inline function _own_entry!(newbufs::Tuple, oldbufs::Tuple, i::Int, j, supplied)
    if i === 1
        buf = first(newbufs)
        entry = buf[j]
        if supplied || entry === first(oldbufs)[j]
            copied = if entry isa SubArray && parent(entry) isa Union{Array, BitArray}
                view(copy(parent(entry)), parentindices(entry)...)
            elseif entry isa Union{Array, BitArray}
                copy(entry)
            else
                return nothing
            end
            copied isa eltype(buf) && (buf[j] = copied)
        end
        return nothing
    end
    return _own_entry!(Base.tail(newbufs), Base.tail(oldbufs), i - 1, j, supplied)
end

function _tracks_array_replacements(idxs::Tuple)
    nested = false
    whole = false
    for idx in idxs
        portion, location = idx.portion, idx.idx
        if portion isa Union{SciMLStructures.Constants, SciMLStructures.Discrete}
            location isa Tuple || return true
            if length(location) == 2
                whole = true
            else
                nested = true
            end
        end
    end
    return nested && whole
end

# Only a concrete tuple type fixes the length of every index payload.
function _tracks_array_replacements(::AbstractArray{I}) where {I <: ParameterIndex}
    isconcretetype(I) || return true
    location = fieldtype(I, :idx)
    return !(location <: Tuple && isconcretetype(location))
end

function _remake_setindex!(
        newbuf::MTKParameters, oldbuf::MTKParameters, val, pidx::ParameterIndex,
        replacements, track_replacements
    )
    @unpack portion, idx = pidx
    if portion isa Union{SciMLStructures.Constants, SciMLStructures.Discrete}
        constant = portion isa SciMLStructures.Constants
        i, j, k... = idx
        new_entries = constant ? newbuf.constant : newbuf.discrete
        key = (constant, i, j isa CartesianIndex{1} ? j[1] : j)
        if isempty(k)
            if track_replacements && val isa AbstractArray
                if replacements === nothing
                    # A single integer slot needs no set allocation.
                    if key isa Tuple{Bool, Int, Int}
                        replacements = key
                    else
                        replacements = Set{Tuple{Bool, Int, Any}}((key,))
                    end
                elseif replacements isa Tuple{Bool, Int, Int}
                    if !isequal(replacements, key)
                        replacements = Set{Tuple{Bool, Int, Any}}((replacements, key))
                    end
                else
                    push!(replacements, key)
                end
            end
        else
            supplied = if replacements isa Tuple{Bool, Int, Int}
                isequal(key, replacements)
            else
                replacements !== nothing && key in replacements
            end
            old_entries = constant ? oldbuf.constant : oldbuf.discrete
            _own_entry!(new_entries, old_entries, i, j, supplied)
            if supplied
                if replacements isa Tuple{Bool, Int, Int}
                    replacements = nothing
                else
                    delete!(replacements, key)
                end
            end
        end
        _buffer_setindex!(new_entries, val, i, j, k, pidx.validate_size)
    else
        set_parameter!(newbuf, val, pidx)
    end
    return replacements
end

# For type-inference when using `SII.setp_oop`
@generated function _remake_buffer(
        indp, oldbuf::MTKParameters{T, I, D, C, N, H},
        idxs::Union{Tuple{Vararg{ParameterIndex}}, AbstractArray{<:ParameterIndex}},
        vals::Union{AbstractArray, Tuple}; validate = true
    ) where {T, I, D, C, N, H}

    # fallback to non-generated method if values aren't type-stable
    if vals <: AbstractArray && !isconcretetype(eltype(vals))
        return quote
            $__remake_buffer(indp, oldbuf, collect(idxs), vals; validate)
        end
    end

    # given an index in idxs/vals and the current `eltype` of the buffer,
    # return the promoted eltype of the buffer
    function promote_valtype(i, valT)
        # tuples have distinct types, arrays have a common eltype
        valT′ = vals <: AbstractArray ? eltype(vals) : fieldtype(vals, i)
        # if the buffer is a scalarized buffer but the variable is an array
        # e.g. an array tunable, take the eltype
        if valT′ <: AbstractArray && !(valT <: AbstractArray)
            valT′ = eltype(valT′)
        end
        return promote_type(valT, valT′)
    end

    # types of the idxs
    idxtypes = if idxs <: AbstractArray
        # if both are arrays, there is only one possible type to check
        if vals <: AbstractArray
            (eltype(idxs),)
        else
            # if `vals` is a tuple, we repeat `eltype(idxs)` to check against
            # every possible type of the buffer
            ntuple(Returns(eltype(idxs)), Val(fieldcount(vals)))
        end
    else
        # `idxs` is a tuple, so we check against all buffers
        fieldtypes(idxs)
    end
    # promote types
    tunablesT = eltype(T)
    for (i, idxT) in enumerate(idxtypes)
        idxT <: ParameterIndex{SciMLStructures.Tunable} || continue
        tunablesT = promote_valtype(i, tunablesT)
    end
    initialsT = eltype(I)
    for (i, idxT) in enumerate(idxtypes)
        idxT <: ParameterIndex{SciMLStructures.Initials} || continue
        initialsT = promote_valtype(i, initialsT)
    end
    discretesT = ntuple(Val(fieldcount(D))) do i
        bufT = eltype(fieldtype(D, i))
        for (j, idxT) in enumerate(idxtypes)
            idxT <: ParameterIndex{SciMLStructures.Discrete, i} || continue
            bufT = promote_valtype(i, bufT)
        end
        bufT
    end
    constantsT = ntuple(Val(fieldcount(C))) do i
        bufT = eltype(fieldtype(C, i))
        for (j, idxT) in enumerate(idxtypes)
            idxT <: ParameterIndex{SciMLStructures.Constants, i} || continue
            bufT = promote_valtype(i, bufT)
        end
        bufT
    end
    nonnumericT = ntuple(Val(fieldcount(N))) do i
        bufT = eltype(fieldtype(N, i))
        for (j, idxT) in enumerate(idxtypes)
            idxT <: ParameterIndex{Nonnumeric, i} || continue
            bufT = promote_valtype(i, bufT)
        end
        bufT
    end

    scalar_indices = Union{
        ParameterIndex{SciMLStructures.Constants, Tuple{Int, Int}},
        ParameterIndex{SciMLStructures.Discrete, Tuple{Int, Int}},
    }
    check_bigfloat = indp <: AbstractSystem &&
        any(idxT -> typeintersect(idxT, scalar_indices) !== Union{}, idxtypes) &&
        (vals <: AbstractArray ? eltype(vals) === BigFloat : any(T -> BigFloat <: T, fieldtypes(vals)))
    cache_updates = check_bigfloat && !(idxs <: Union{Array, Tuple} && vals <: Union{Array, Tuple})
    expr = quote
        if $check_bigfloat
            updates = $parameter_update_pairs(idxs, vals)
            if $cache_updates
                # Collect by iteration to reuse validated values from arrays with custom indexing.
                updates = collect(Iterators.filter(Returns(true), updates))
            end
            $check_scalar_bigfloat_updates(indp, oldbuf, updates)
        end
        tunables = $similar(oldbuf.tunable, $tunablesT)
        copyto!(tunables, oldbuf.tunable)
        initials = $similar(oldbuf.initials, $initialsT)
        copyto!(initials, oldbuf.initials)
        discretes = $(
            Expr(
                :tuple,
                (
                    :($similar(oldbuf.discrete[$i], $(discretesT[i])))
                        for i in 1:length(discretesT)
                )...
            )
        )
        $(
            (
                :($copyto!(discretes[$i], oldbuf.discrete[$i]))
                    for i in 1:length(discretesT)
            )...
        )
        constants = $(
            Expr(
                :tuple,
                (
                    :($similar(oldbuf.constant[$i], $(constantsT[i])))
                        for i in 1:length(constantsT)
                )...
            )
        )
        $(
            (
                :($copyto!(constants[$i], oldbuf.constant[$i]))
                    for i in 1:length(constantsT)
            )...
        )
        nonnumerics = $(
            Expr(
                :tuple,
                (
                    :($similar(oldbuf.nonnumeric[$i], $(nonnumericT[i])))
                        for i in 1:length(nonnumericT)
                )...
            )
        )
        $(
            (
                :($copyto!(nonnumerics[$i], oldbuf.nonnumeric[$i]))
                    for i in 1:length(nonnumericT)
            )...
        )
        caches = copy.(oldbuf.caches)
        newbuf = MTKParameters(
            tunables, initials, discretes, constants, nonnumerics, caches
        )
    end
    push!(expr.args, :(track_replacements = $_tracks_array_replacements(idxs)))
    push!(expr.args, :(replacements = nothing))
    if idxs <: AbstractArray || cache_updates
        writes = cache_updates ? :updates : :(zip(idxs, vals))
        push!(
            expr.args, :(
                for (idx, val) in $writes
                    replacements = $_remake_setindex!(
                        newbuf, oldbuf, val, idx, replacements, track_replacements
                    )
                end
            )
        )
    else
        for i in 1:fieldcount(idxs)
            push!(
                expr.args, :(
                    replacements = $_remake_setindex!(
                        newbuf, oldbuf, vals[$i], idxs[$i], replacements, track_replacements
                    )
                )
            )
        end
    end
    if !ArrayInterface.ismutable(oldbuf)
        push!(expr.args, :(tunables = $similar_type($T, $tunablesT)(tunables)))
        push!(expr.args, :(initials = $similar_type($I, $initialsT)(initials)))
        push!(
            expr.args,
            :(
                discretes = $(
                    Expr(
                        :tuple,
                        (
                            :($similar_type($(fieldtype(D, i)), $(discretesT[i]))(discretes[$i]))
                                for i in 1:length(discretesT)
                        )...
                    )
                )
            )
        )
        push!(
            expr.args,
            :(
                constants = $(
                    Expr(
                        :tuple,
                        (
                            :($similar_type($(fieldtype(C, i)), $(constantsT[i]))(constants[$i]))
                                for i in 1:length(constantsT)
                        )...
                    )
                )
            )
        )
        push!(
            expr.args,
            :(
                nonnumerics = $(
                    Expr(
                        :tuple,
                        (
                            :($similar_type($(fieldtype(N, i)), $(nonnumericT[i]))(nonnumerics[$i]))
                                for i in 1:length(nonnumericT)
                        )...
                    )
                )
            )
        )
        push!(
            expr.args,
            :(
                newbuf = MTKParameters(
                    tunables, initials, discretes, constants, nonnumerics, caches
                )
            )
        )
    end
    push!(expr.args, :(return newbuf))

    return expr
end

function as_any_buffer(p::MTKParameters)
    @reset p.tunable = similar(p.tunable, Any)
    @reset p.initials = similar(p.initials, Any)
    @reset p.discrete = Tuple(similar(buf, Any) for buf in p.discrete)
    @reset p.constant = Tuple(similar(buf, Any) for buf in p.constant)
    @reset p.nonnumeric = Tuple(similar(buf, Any) for buf in p.nonnumeric)
    @reset p.caches = Tuple(similar(buf, Any) for buf in p.caches)
    return p
end

struct NestedGetIndex{T}
    x::T
end

function Base.getindex(ngi::NestedGetIndex, idx::Tuple)
    i, j, k... = idx
    return ngi.x[i][j][k...]
end
function Base.getindex(ngi::NestedGetIndex, idx::NTuple{2})
    i, j = idx
    return ngi.x[i][j]
end

# Required for DiffEqArray constructor to work during interpolation
Base.size(::NestedGetIndex) = ()

struct FinalizerWrite{Time, V}
    first_slot::Int
    time::Time
    segment::Int
    preceding_samples::Int
    value::V
end

mutable struct TrackedDiscreteStorage{T, S, V, Time}
    buffers::T
    save_times::Union{Nothing, Vector{Time}}
    positions::Vector{Vector{Int}}
    slot_values::Dict{Tuple{Int, Int}, V}
    initial_values::S
    pending_positions::Dict{Int, Tuple{Int, Time}}
    finalizer_writes::Dict{Int, Vector{FinalizerWrite{Time, V}}}
    continuation_starts::Vector{Int}
    finalizing::Bool

    function TrackedDiscreteStorage(
            buffers::T, initial_values::S, ::Type{V}, ::Type{Time}
        ) where {T, S, V, Time}
        return new{T, S, V, Time}(
            buffers, nothing, [Int[] for _ in eachindex(buffers)],
            Dict{Tuple{Int, Int}, V}(), initial_values,
            Dict{Int, Tuple{Int, Time}}(), Dict{Int, Vector{FinalizerWrite{Time, V}}}(),
            Int[], false
        )
    end
end

Base.eachindex(c::TrackedDiscreteStorage) = eachindex(c.buffers)
Base.iterate(c::TrackedDiscreteStorage, args...) = iterate(c.buffers, args...)
Base.length(c::TrackedDiscreteStorage) = length(c.buffers)
Base.isempty(c::TrackedDiscreteStorage) = isempty(c.buffers)
Base.getindex(c::TrackedDiscreteStorage, i) = c.buffers[i]
Base.firstindex(c::TrackedDiscreteStorage) = firstindex(c.buffers)
Base.lastindex(c::TrackedDiscreteStorage) = lastindex(c.buffers)
Base.eltype(::Type{<:TrackedDiscreteStorage{T}}) where {T} = eltype(T)
Base.keys(c::TrackedDiscreteStorage) = keys(c.buffers)

function discrete_save_storage(discs::ParameterTimeseriesCollection)
    storage = parent(discs)
    return storage isa TrackedDiscreteStorage ? storage : nothing
end

is_full_discrete_partition(buffer) = eltype(state_values(buffer)) <: NestedGetIndex

function discrete_save_storage(sol)
    SymbolicIndexingInterface.is_parameter_timeseries(sol) == SymbolicIndexingInterface.Timeseries() || return nothing
    return discrete_save_storage(SymbolicIndexingInterface.get_parameter_timeseries_collection(sol))
end

function track_discrete_save_times!(storage::TrackedDiscreteStorage{T, S, V, Time}, times) where {T, S, V, Time}
    times isa Vector{Time} || return false
    storage.save_times === nothing && (storage.save_times = times)
    return storage.save_times === times
end

function discrete_saving_enabled(integ)
    if hasproperty(integ, :opts)
        opts = integ.opts
        hasproperty(opts, :save_discretes) && return opts.save_discretes
    end
    return true
end

# Value providers other than integrators have no discrete saves to precede
capture_discrete_values!(provider, partitions) = nothing

function capture_discrete_values!(integ::SciMLBase.DEIntegrator, partitions)
    isempty(partitions) && return
    discrete_saving_enabled(integ) || return
    sol = SciMLBase.get_sol(integ)
    storage = discrete_save_storage(sol)
    storage === nothing && return
    times = current_time(sol)
    time = current_time(integ)
    (!isempty(times) && last(times) == time) || return
    track_discrete_save_times!(storage, times) || return
    ps = parameter_values(integ)
    for ts_idx in partitions
        is_full_discrete_partition(storage[ts_idx]) || continue
        isempty(current_time(storage[ts_idx])) || continue
        val = nothing
        j = lastindex(times)
        while j >= firstindex(times) && times[j] == time
            key = (j, ts_idx)
            if !haskey(storage.slot_values, key)
                val === nothing && (val = SciMLBase.get_saveable_values(sol, ps, ts_idx))
                val === nothing && break
                storage.slot_values[key] = val
            end
            j -= 1
        end
    end
    return
end

discrete_write_position(provider, partitions) = nothing

function discrete_write_position(integ::SciMLBase.DEIntegrator, partitions)
    isempty(partitions) && return nothing
    discrete_saving_enabled(integ) || return nothing
    sol = SciMLBase.get_sol(integ)
    storage = discrete_save_storage(sol)
    storage === nothing && return nothing
    times = current_time(sol)
    track_discrete_save_times!(storage, times) || return nothing
    return (storage, sol, lastindex(times) + 1)
end

record_discrete_write!(::Nothing, integ, partitions) = nothing

function record_discrete_write!(position, integ, partitions)
    storage, sol, slot = position
    time = current_time(integ)
    if !storage.finalizing
        for ts_idx in partitions
            is_full_discrete_partition(storage[ts_idx]) || continue
            storage.pending_positions[ts_idx] = (slot, time)
        end
        return
    end
    writes = storage.finalizer_writes
    segment = length(storage.continuation_starts)
    ps = parameter_values(integ)
    for ts_idx in partitions
        is_full_discrete_partition(storage[ts_idx]) || continue
        value = SciMLBase.get_saveable_values(sol, ps, ts_idx)
        value === nothing && continue
        snapshots = get!(valtype(typeof(writes)), writes, ts_idx)
        push!(snapshots, FinalizerWrite(slot, time, segment, length(storage.positions[ts_idx]), value))
    end
    return
end

function start_discrete_save_segment!(integ)
    sol = SciMLBase.get_sol(integ)
    storage = discrete_save_storage(sol)
    storage === nothing && return
    times = current_time(sol)
    track_discrete_save_times!(storage, times) || return
    push!(storage.continuation_starts, lastindex(times) + 1)
    empty!(storage.pending_positions)
    return
end

function finalizer_saved_value(storage, ts_idx, time, slot, segment, sample)
    writes = get(storage.finalizer_writes, ts_idx, nothing)
    writes === nothing && return nothing
    for write in Iterators.reverse(writes)
        write.segment < segment && break
        if write.segment == segment && write.first_slot <= slot && write.time == time
            return sample <= write.preceding_samples ? write.value : nothing
        end
    end
    return nothing
end

function SciMLBase.save_discretes!(
        sol::SciMLBase.AbstractODESolution, time, vals::NestedGetIndex, timeseries_idx;
        skip_duplicates = false
    )
    storage = discrete_save_storage(sol)
    result = invoke(
        SciMLBase.save_discretes!, Tuple{SciMLBase.AbstractODESolution, Any, Any, Any},
        sol, time, vals, timeseries_idx; skip_duplicates
    )
    times = current_time(sol)
    if storage !== nothing && track_discrete_save_times!(storage, times)
        positions = storage.positions[timeseries_idx]
        if length(positions) < length(state_values(storage[timeseries_idx]))
            slot = lastindex(times)
            slot += isempty(times) || times[slot] != time
            # The clock may be sampled after multiple post-affect state saves.
            write = pop!(storage.pending_positions, timeseries_idx, nothing)
            if write !== nothing && last(write) == time
                slot = first(write)
            end
            if !isempty(storage.continuation_starts)
                slot = max(slot, last(storage.continuation_starts))
            end
            push!(positions, slot)
        end
    end
    return result
end

function SciMLBase.save_discretes!(
        sol::SciMLBase.AbstractRODESolution, time, vals::NestedGetIndex, timeseries_idx;
        skip_duplicates = false
    )
    return invoke(
        SciMLBase.save_discretes!, Tuple{SciMLBase.AbstractODESolution, Any, NestedGetIndex, Any},
        sol, time, vals, timeseries_idx; skip_duplicates
    )
end

function SymbolicIndexingInterface.with_updated_parameter_timeseries_values(
        ::AbstractSystem, ps::MTKParameters,
        args::Pair{<:Any, <:NestedGetIndex}...
    )
    for (i, ngi) in args
        for (j, val) in enumerate(ngi.x)
            block = view(ps.discrete[j], Block(i))
            if eltype(val) <: AbstractArray
                block .= copy.(val)
            else
                copyto!(block, val)
            end
        end
    end
    return ps
end

# Type parameters, because Julia 1.10 doesn't infer a closure that captures a type.
function _empty_partitions(::Type{U}, ::Type{T}, n) where {U, T}
    return [DiffEqArray(U[], T[], (1, 1)) for _ in 1:n]
end

function SciMLBase.create_parameter_timeseries_collection(
        sys::AbstractSystem, ps::MTKParameters, tspan
    )
    ic = get_index_cache(sys) # this exists because the parameters are `MTKParameters`
    isempty(ps.discrete) && return nothing
    num_discretes = only(blocksize(ps.discrete[1]))
    partition_type = typeof(SciMLBase.get_saveable_values(sys, ps, 1))
    # The number of partitions is a value, not a type. All of them store the same type, so
    # a vector of them (unlike a tuple) lets `init` and `reinit!` infer the collection.
    buffers = _empty_partitions(partition_type, eltype(tspan), num_discretes)

    initial_values = partition_type[SciMLBase.get_saveable_values(sys, ps, i) for i in eachindex(buffers)]
    storage = TrackedDiscreteStorage(buffers, initial_values, partition_type, eltype(tspan))
    return ParameterTimeseriesCollection(storage, copy(ps))
end

function SciMLBase.create_parameter_timeseries_collection(
        sys::AbstractSystem, ps::SciMLBase.DespecializedParameters, tspan
    )
    collection = SciMLBase.create_parameter_timeseries_collection(
        sys, SciMLBase.unwrap_parameters(ps), tspan
    )
    collection === nothing && return nothing
    return ParameterTimeseriesCollection(parent(collection), copy(ps))
end

function SciMLBase.create_parameter_timeseries_collection(
        sys::SciMLBase.SavedSubsystemWithFallback{<:SciMLBase.SavedSubsystem, <:AbstractSystem},
        ps::Union{MTKParameters, SciMLBase.DespecializedParameters}, tspan
    )
    collection = invoke(
        SciMLBase.create_parameter_timeseries_collection,
        Tuple{SciMLBase.SavedSubsystemWithFallback, Any, Any}, sys, ps, tspan
    )
    collection === nothing && return nothing
    buffers = parent(collection)
    # SciMLBase owns the representation of partially saved clock partitions.
    isempty(buffers) && return collection
    any(is_full_discrete_partition, buffers) || return collection
    fallback = SymbolicIndexingInterface.symbolic_container(sys)
    initial_values = Tuple(SciMLBase.get_saveable_values(fallback, ps, i) for i in eachindex(buffers))
    storage = TrackedDiscreteStorage(buffers, initial_values, typeof(first(initial_values)), eltype(tspan))
    return ParameterTimeseriesCollection(storage, parameter_values(collection))
end

@inline __get_blocks(tsidx::Int) = ()
@inline function __get_blocks(tsidx::Int, buffer::BlockedArray, buffers...)
    return (buffer[Block(tsidx)], __get_blocks(tsidx, buffers...)...)
end
@inline function __get_blocks(tsidx::Int, buffer::BlockedArray{<:AbstractArray}, buffers...)
    return (copy.(buffer[Block(tsidx)]), __get_blocks(tsidx, buffers...)...)
end

function SciMLBase.get_saveable_values(
        sys::AbstractSystem, ps::MTKParameters, timeseries_idx
    )
    return NestedGetIndex(__get_blocks(timeseries_idx, ps.discrete...))
end


function SciMLBase.get_saveable_values(
        sys::AbstractSystem, ps::SciMLBase.DespecializedParameters, timeseries_idx
    )
    return SciMLBase.get_saveable_values(
        sys, SciMLBase.unwrap_parameters(ps), timeseries_idx
    )
end

function save_callback_discretes!(integ::SciMLBase.DEIntegrator, callback)
    ic = get_index_cache(indp_to_system(integ))
    ic === nothing && return
    clockidxs = get(ic.callback_to_clocks, callback, nothing)
    clockidxs === nothing && return

    for idx in clockidxs
        SciMLBase.save_discretes!(integ, idx)
    end
    return
end

function SciMLBase.anyeltypedual(
        p::MTKParameters, ::Type{Val{counter}} = Val{0}
    ) where {counter}
    return SciMLBase.anyeltypedual(p.tunable)
end
function SciMLBase.anyeltypedual(
        p::Type{<:MTKParameters{T}},
        ::Type{Val{counter}} = Val{0}
    ) where {counter} where {T}
    return SciMLBase.anyeltypedual(T)
end

# for compiling callbacks
# getindex indexes the vectors, setindex! linearly indexes values
# it's inconsistent, but we need it to be this way
@generated function Base.getindex(
        ps::MTKParameters{T, I, D, C, N, H}, idx::Int
    ) where {T, I, D, C, N, H}
    paths = []
    if !(T <: StaticVector{0})
        push!(paths, :(ps.tunable))
    end
    if !(I <: StaticVector{0})
        push!(paths, :(ps.initials))
    end
    for i in 1:fieldcount(D)
        push!(paths, :(ps.discrete[$i]))
    end
    for i in 1:fieldcount(C)
        push!(paths, :(ps.constant[$i]))
    end
    for i in 1:fieldcount(N)
        push!(paths, :(ps.nonnumeric[$i]))
    end
    for i in 1:fieldcount(H)
        push!(paths, :(ps.caches[$i]))
    end
    expr = Expr(:if, :(idx == 1), :(return $(paths[1])))
    curexpr = expr
    for i in 2:length(paths)
        push!(curexpr.args, Expr(:elseif, :(idx == $i), :(return $(paths[i]))))
        curexpr = curexpr.args[end]
    end
    return Expr(:block, expr, :(throw(BoundsError(ps, idx))))
end

@generated function Base.length(
        ps::MTKParameters{
            T, I, D, C, N, H,
        }
    ) where {T, I, D, C, N, H}
    len = 0
    if !(T <: SVector{0})
        len += 1
    end
    if !(I <: SVector{0})
        len += 1
    end
    len += fieldcount(D) + fieldcount(C) + fieldcount(N) + fieldcount(H)
    return len
end

Base.size(ps::MTKParameters) = (length(ps),)

Base.IndexStyle(::Type{T}) where {T <: MTKParameters} = IndexLinear()

Base.getindex(p::MTKParameters, pind::ParameterIndex) = parameter_values(p, pind)

Base.setindex!(p::MTKParameters, val, pind::ParameterIndex) = set_parameter!(p, val, pind)

function Base.iterate(buf::MTKParameters, state = 1)
    total_len = length(buf)
    if state <= total_len
        return (buf[state], state + 1)
    else
        return nothing
    end
end

function Base.:(==)(a::MTKParameters, b::MTKParameters)
    return a.tunable == b.tunable && a.initials == b.initials && a.discrete == b.discrete &&
        a.constant == b.constant && a.nonnumeric == b.nonnumeric &&
        all(
        Iterators.map(a.caches, b.caches) do acache, bcache
            eltype(acache) == eltype(bcache) && length(acache) == length(bcache)
        end
    )
end

const MISSING_PARAMETERS_MESSAGE = """
Some parameters are missing from the variable map.
Please provide a value or default for the following variables:
"""

"""
    $(TYPEDSIGNATURES)

Classify the elements of the array parameter `sym` that the operating point `op` leaves
unresolved, for an array with values for only some elements. Return `(unspecified,
unevaluated)`: the elements with no value, and the elements whose value still contains
variables. Both are empty when `sym` is a scalar or `op` has no entry for it.
"""
function unresolved_array_elements(op, sym::SymbolicT)
    unspecified = SymbolicT[]
    unevaluated = SymbolicT[]
    SU.is_array_shape(SU.shape(sym)) || return unspecified, unevaluated
    val = get(op, sym, nothing)
    val isa SymbolicT && SU.is_array_shape(SU.shape(val)) || return unspecified, unevaluated
    for i in SU.stable_eachindex(val)
        el = val[i]
        if el === COMMON_NOTHING
            push!(unspecified, sym[i])
        elseif !SU.isconst(el)
            push!(unevaluated, sym[i])
        end
    end
    return unspecified, unevaluated
end

struct MissingParametersError <: Exception
    vars::Any
end

function Base.showerror(io::IO, e::MissingParametersError)
    println(io, MISSING_PARAMETERS_MESSAGE)
    return println(io, join(e.vars, ", "))
end

function InvalidParameterSizeException(param, val)
    return DimensionMismatch("InvalidParameterSizeException: For parameter $(param) expected value of size $(size(param)). Received value $(val) of size $(size(val)).")
end

function InvalidParameterSizeException(param::Tuple, val::Tuple)
    return DimensionMismatch("InvalidParameterSizeException: Expected value of size $(param). Received value of size $(val).")
end

function ParameterTypeException(func, param, expected, val)
    return TypeError(func, "Parameter $param", expected, val)
end

struct ParameterNotInSystem <: Exception
    p::Any
end

function Base.showerror(io::IO, e::ParameterNotInSystem)
    return println(io, "Symbolic variable $(e.p) is not a parameter in the system")
end
