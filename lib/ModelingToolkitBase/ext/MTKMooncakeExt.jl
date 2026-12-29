module MTKMooncakeExt

using ModelingToolkitBase: MTKParameters, ParameterIndex, NONNUMERIC_PORTION, AbstractSystem,
    SetInitialUnknowns, GeneratedFunctionWrapper, ObservedFunctionCache, MissingGuessValue
using ModelingToolkitBase: System
import ModelingToolkitBase as MTK
import Mooncake
using Mooncake: @is_primitive, @zero_adjoint, CoDual, MinimalCtx, NoFData, NoRData, NoTangent,
    ReverseMode, fdata, increment!!, increment_and_get_rdata!, prepare_pullback_cache, rdata,
    set_to_zero!!, value_and_pullback!!, zero_rdata, zero_tangent
import SciMLStructures
import SymbolicIndexingInterface: remake_buffer, parameter_index

# Mooncake @from_rrule interface for MTKParameters.
# MTKParameters fields (tunable, initials, discrete, constant, nonnumeric, caches)
# can have varying FData types depending on whether the field is mutable (Vector →
# Vector fdata) or immutable/empty (SVector{0}, Tuple{} → NoFData). Rather than
# enumerating every combination, accept any NamedTuple FData layout and increment
# each field that has tangent data.
function Mooncake.increment_and_get_rdata!(
        f::Mooncake.FData{<:NamedTuple{(:tunable, :initials, :discrete, :constant, :nonnumeric, :caches)}},
        r::Mooncake.NoRData,
        t::NamedTuple{(:tunable, :initials, :discrete, :constant, :nonnumeric, :caches)},
    )
    d = f.data
    for field in (:tunable, :initials, :discrete, :constant, :caches)
        fd = getfield(d, field)
        td = getfield(t, field)
        fd isa NoFData && continue
        td === nothing && continue
        Mooncake.increment_and_get_rdata!(fd, NoRData(), td)
    end
    return NoRData()
end

# Fix StackOverflow in tangent_type for recursive/structural types.
# These types are model structure descriptors, not differentiable quantities.

# ImmutableDict has a self-referential `parent` field that causes infinite recursion.
Mooncake.tangent_type(::Type{<:Base.ImmutableDict}) = NoTangent

# System has self-referential fields: systems::Vector{System},
# parent::Union{Nothing, System}, initializesystem::Union{Nothing, System}
Mooncake.tangent_type(::Type{<:System}) = NoTangent

# GeneratedFunctionWrapper wraps RuntimeGeneratedFunctions - model RHS, not differentiable.
Mooncake.tangent_type(::Type{<:GeneratedFunctionWrapper}) = NoTangent

# ObservedFunctionCache contains System reference and Dict{Any,Any}.
Mooncake.tangent_type(::Type{<:ObservedFunctionCache}) = NoTangent
# The lookup only selects a generated function. Its evaluation still needs a derivative.
@zero_adjoint MinimalCtx Tuple{typeof(MTK.get_observed_function), ObservedFunctionCache, Any}

# MissingGuessValue is a Moshi @data tagged union with a
# Union{Error, Constant, Random} storage field. Mooncake's FData/RData
# decomposition cannot handle Union-typed tangent fields where the member
# tangent types are distinct Tangent{NamedTuple{...}} structs.
# This is not differentiable anyway — it's a configuration enum.
Mooncake.tangent_type(::Type{<:MissingGuessValue.Type}) = NoTangent

# `remake_buffer` copies the buffers of `oldbuf` and writes `vals[n]` into the slot `idxs[n]`.
# The cotangent of a slot that was written belongs to the value written there, and that of
# every other slot to `oldbuf`. The slots are found symbolically, so the rule does that part
# without differentiating it. Scratch space in `caches` is written before it is read and
# carries nothing back. Forward mode needs no rule: it differentiates the copies and writes.
@is_primitive MinimalCtx ReverseMode Tuple{typeof(remake_buffer), Any, MTKParameters, Any, Any}
function Mooncake.rrule!!(
        ::CoDual{typeof(remake_buffer)}, indp::CoDual, oldbuf::CoDual{<:MTKParameters},
        idxs::CoDual, vals::CoDual
    )
    # `idxs` goes in as it came, its types decide how the buffers are promoted.
    newbuf = remake_buffer(indp.x, oldbuf.x, idxs.x, vals.x)
    dnew = fdata(zero_tangent(newbuf))
    slots = _written_slots(indp.x, idxs.x)
    zero_rdatas = map(x -> zero_rdata(x.x), (indp, oldbuf, idxs, vals))
    function remake_buffer_pullback(drnew)
        _check_static_buffers(drnew)
        # A slot written twice holds the last value, so it is read and cleared first.
        dvals = reverse!([_take_slot!(dnew, slot) for slot in Iterators.reverse(slots)])
        _increment_buffers!(oldbuf.dx, dnew)
        rindp, rold, ridxs, rvals = zero_rdatas
        return NoRData(), rindp, rold, ridxs, _increment_values!(vals.x, vals.dx, rvals, dvals)
    end
    return CoDual(newbuf, dnew), remake_buffer_pullback
end

# The slot that each value is written to, `nothing` for a value that is not used: a symbol that
# is no parameter is skipped, and so is one that came before.
function _written_slots(indp, idxs)
    seen = Set{Any}((nothing,))
    return map(collect(idxs)) do idx
        idx isa ParameterIndex && return idx
        slot = parameter_index(indp, idx)
        slot in seen && return nothing
        push!(seen, slot)
        return slot
    end
end

const FLAT_PORTIONS = Union{SciMLStructures.Tunable, SciMLStructures.Initials}
_portion_name(::SciMLStructures.Tunable) = :tunable
_portion_name(::SciMLStructures.Initials) = :initials
_portion_name(::SciMLStructures.Discrete) = :discrete
_portion_name(::SciMLStructures.Constants) = :constant
_portion_name(portion) = :nonnumeric

# The cotangent of a slot of the new buffers, which is zeroed; `nothing` if it has none.
_take_slot!(_, ::Nothing) = nothing
function _take_slot!(dnew, slot)
    (; portion, idx) = slot
    (dnew isa NoFData || portion isa SciMLStructures.Caches) && return nothing
    buffer = getfield(dnew.data, _portion_name(portion))
    buffer isa NoFData && return nothing
    if portion isa FLAT_PORTIONS
        eltype(buffer) <: NoTangent && return nothing
        taken = buffer[idx]
        idx isa Int ? (buffer[idx] = zero(taken)) : (buffer[idx] .= zero(eltype(buffer)))
        return taken
    end
    i, j, k... = idx
    elements = _elements(buffer[i])
    (elements isa NoFData || elements[j] isa NoTangent) && return nothing
    if isempty(k)
        # Slots that hold the same array share one cotangent. Zeroed in place, it is added once.
        taken = deepcopy(elements[j])
        elements[j] = set_to_zero!!(elements[j])
    else
        taken = elements[j][k...]
        elements[j][k...] = zero(taken)
    end
    return taken
end

# Discrete parameters are stored in a `BlockedArray`, whose elements sit in one array.
_elements(buffer) = buffer
_elements(buffer::Mooncake.FData) = buffer.data.blocks

# Add what is left of the new buffers' cotangent to the buffers they were copied from.
function _increment_buffers!(dold, dnew)
    (dold isa NoFData || dnew isa NoFData) && return nothing
    for name in (:tunable, :initials)
        _increment_buffer!(getfield(dold.data, name), getfield(dnew.data, name))
    end
    for name in (:discrete, :constant, :nonnumeric)
        old, new = getfield(dold.data, name), getfield(dnew.data, name)
        old isa NoFData && continue
        foreach((o, n) -> _increment_buffer!(_elements(o), _elements(n)), old, new)
    end
    return nothing
end

_increment_buffer!(::NoFData, _) = nothing
_increment_buffer!(old::AbstractArray{<:AbstractFloat}, new) = (old .+= new; nothing)
function _increment_buffer!(old::AbstractArray, new)
    for j in eachindex(old, new)
        old[j] isa NoTangent && continue
        old[j] = _increment_value(old[j], new[j])
        new[j] = set_to_zero!!(new[j]) # as in `_take_slot!`
    end
    return nothing
end

# Give every value the cotangent `dvals[n]` of the slot it was written to, and return the
# rdata of the collection of values.
function _increment_values!(vals::AbstractArray, dx, rvals, dvals)
    if dx isa Array
        for n in eachindex(dx)
            (dvals[n] === nothing || dx[n] isa NoTangent) && continue
            dx[n] = _increment_value(dx[n], dvals[n])
        end
        return rvals
    end
    all(isnothing, dvals) && return rvals
    d = [d === nothing ? zero(eltype(vals)) : d for d in dvals]
    return _collect_pullback!(vals, dx, reshape(d, size(vals)))
end
function _increment_values!(vals::Union{Tuple, NamedTuple}, dx, rvals, dvals)
    rvals isa NoRData && dx isa NoFData && return rvals
    r = ntuple(length(vals)) do n
        f = dx isa NoFData ? NoFData() : dx[n]
        r0 = rvals isa NoRData ? NoRData() : rvals[n]
        _increment_fdata_rdata!(vals[n], f, r0, dvals[n])
    end
    return rvals isa NoRData ? rvals : typeof(rvals)(r)
end

_increment_value(dx::AbstractFloat, d) = dx + oftype(dx, d)
_increment_value(dx::Array{<:AbstractFloat}, d) = (dx .+= d; dx)
_increment_value(dx, d) = increment!!(dx, d)

function _increment_fdata_rdata!(val, f, r, d)
    (d === nothing || (f isa NoFData && r isa NoRData)) && return r
    r isa AbstractFloat && return r + oftype(r, d)
    f isa Array{<:AbstractFloat} && (f .+= d; return r)
    val isa AbstractArray && !(val isa Array) && return _collect_pullback!(val, f, d)
    increment!!(f, fdata(d))
    return increment!!(r, rdata(d))
end

# An array other than an `Array`, such as a view, has a cotangent of its own shape: take it
# from the pullback of `collect`.
function _collect_pullback!(x, f, d)
    cache = prepare_pullback_cache(collect, x)
    _, (_, dx) = value_and_pullback!!(cache, convert(Array{eltype(x)}, d), collect, x)
    increment!!(f, fdata(dx))
    return rdata(dx)
end

# Static buffers keep their cotangent in the rdata, which the rule does not route.
_check_static_buffers(::NoRData) = nothing
function _check_static_buffers(drnew)
    foreach(drnew.data) do r
        r isa NoRData || _iszero_rdata(r) || throw(
            ArgumentError(
                "Reverse-mode differentiation of `remake_buffer` with Mooncake does not support parameters in static arrays."
            )
        )
    end
    return nothing
end
_iszero_rdata(r::AbstractFloat) = iszero(r)
_iszero_rdata(r::Union{Tuple, NamedTuple}) = all(_iszero_rdata, r)
_iszero_rdata(r::Mooncake.RData) = _iszero_rdata(r.data)
_iszero_rdata(::Any) = true

# Base.getproperty on AbstractSystem is not differentiable
@zero_adjoint MinimalCtx Tuple{typeof(Base.getproperty), AbstractSystem, Symbol}

end
