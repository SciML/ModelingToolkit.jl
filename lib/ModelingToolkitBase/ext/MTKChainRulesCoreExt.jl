module MTKChainRulesCoreExt

import ChainRulesCore
import ChainRulesCore: Tangent, ZeroTangent, NoTangent, zero_tangent, unthunk
using ModelingToolkitBase: MTKParameters, ParameterIndex, NONNUMERIC_PORTION, AbstractSystem
import ModelingToolkitBase
import ModelingToolkitBase as MTK
import SciMLStructures
import SymbolicIndexingInterface: remake_buffer, parameter_index
import SciMLBase: AbstractNonlinearProblem, remake

function ChainRulesCore.rrule(::typeof(MTK._static_initialization_buffer), prototype, values)
    result = MTK._static_initialization_buffer(prototype, values)
    project = ChainRulesCore.ProjectTo(values)
    function buffer_pullback(dt)
        dt = unthunk(dt)
        dvalues = dt isa ChainRulesCore.AbstractZero ? dt : project(values isa Tuple ? Tuple(dt) : dt)
        return NoTangent(), NoTangent(), dvalues
    end
    return result, buffer_pullback
end

# Positional arguments of `MTKParameters` after `tunables`, in order. `setproperties`
# (and hence every `@set!`/`SciMLStructures.replace` rebuild) lowers to this
# constructor, so the pullback has to route each buffer's cotangent back to its own
# argument — otherwise a rebuild silently zeroes every non-tunable portion.
const MTP_NONTUNABLE_FIELDS = (:initials, :discrete, :constant, :nonnumeric, :caches)

_mtp_tangent(::Nothing) = NoTangent()
_mtp_tangent(x) = x

function ChainRulesCore.rrule(::Type{MTKParameters}, tunables, args...)
    function mtp_pullback(dt)
        dt = unthunk(dt)
        # A flat cotangent carries the tunable portion only.
        if dt isa AbstractArray
            return (
                NoTangent(), dt[1:length(tunables)],
                ntuple(_ -> NoTangent(), length(args))...,
            )
        end
        dtunables = hasproperty(dt, :tunable) ? _mtp_tangent(dt.tunable) : NoTangent()
        if dtunables isa AbstractArray
            dtunables = dtunables[1:length(tunables)]
        end
        dargs = ntuple(length(args)) do i
            field = MTP_NONTUNABLE_FIELDS[i]
            # `caches` holds `add_diffcache` scratch space, which is written before it is
            # read, so nothing flows back to the buffers it was built from.
            field !== :caches && hasproperty(dt, field) ?
                _mtp_tangent(getproperty(dt, field)) : NoTangent()
        end
        return (NoTangent(), dtunables, dargs...)
    end
    return MTKParameters(tunables, args...), mtp_pullback
end

function subset_idxs(idxs, portion, template)
    return ntuple(Val(length(template))) do subi
        result = [
            Base.tail(idx.idx)
                for idx in idxs if idx.portion == portion && idx.idx[1] == subi
        ]
        if isempty(result)
            result = []
        end
        result
    end
end

selected_tangents(::NoTangent, _) = ()
selected_tangents(::ZeroTangent, _) = ZeroTangent()
function selected_tangents(
        tangents::AbstractArray{T}, idxs::Vector{Tuple{Int}}
    ) where {T <: Number}
    return selected_tangents(tangents, map(only, idxs))
end
function selected_tangents(tangents::AbstractArray{T}, idxs...) where {T <: Number}
    newtangents = copy(tangents)
    view(newtangents, idxs...) .= zero(T)
    return newtangents
end
function selected_tangents(
        tangents::AbstractVector{T}, idxs
    ) where {S <: Number, T <: AbstractArray{S}}
    newtangents = copy(tangents)
    for i in idxs
        j, k... = i
        if k == ()
            newtangents[j] = zero(newtangents[j])
        else
            newtangents[j] = selected_tangents(newtangents[j], k...)
        end
    end
    return newtangents
end
function selected_tangents(tangents::AbstractVector{T}, idxs) where {T <: AbstractArray}
    newtangents = similar(tangents, Union{T, NoTangent})
    copyto!(newtangents, tangents)
    for i in idxs
        j, k... = i
        if k == ()
            newtangents[j] = NoTangent()
        else
            newtangents[j] = selected_tangents(newtangents[j], k...)
        end
    end
    return newtangents
end
function selected_tangents(
        tangents::Union{Tangent{<:Tuple}, Tangent{T, <:Tuple}}, idxs
    ) where {T}
    return ntuple(Val(length(tangents))) do i
        selected_tangents(tangents[i], idxs[i])
    end
end

remake_value_tangents(f, vals::Tuple, idxs) = map(f, Tuple(idxs), vals)

function remake_value_tangents(f, vals::AbstractArray, idxs)
    positions = LinearIndices(vals)
    first_position = isempty(vals) ? 1 : first(positions)
    if vals isa MTK.StaticArray
        positions = MTK.similar_type(vals, Int)(positions)
    end
    return map(vals, positions) do val, i
        f(get(idxs, i - first_position + 1, nothing), val)
    end
end

remake_value_tangents(f, vals, idxs) = remake_value_tangents(f, collect(vals), idxs)

function ChainRulesCore.rrule(
        ::typeof(remake_buffer), indp, oldbuf::MTKParameters, idxs, vals
    )
    if idxs isa AbstractSet
        idxs = collect(idxs)
    end
    idxs = map(idxs) do i
        i isa ParameterIndex ? i : parameter_index(indp, i)
    end
    newbuf = remake_buffer(indp, oldbuf, idxs, vals)
    tunable_idxs = reduce(
        vcat, (idx.idx for idx in idxs if idx.portion isa SciMLStructures.Tunable);
        init = Union{Int, AbstractVector{Int}}[]
    )
    initials_idxs = reduce(
        vcat, (idx.idx for idx in idxs if idx.portion isa SciMLStructures.Initials);
        init = Union{Int, AbstractVector{Int}}[]
    )
    disc_idxs = subset_idxs(idxs, SciMLStructures.Discrete(), oldbuf.discrete)
    const_idxs = subset_idxs(idxs, SciMLStructures.Constants(), oldbuf.constant)
    nn_idxs = subset_idxs(idxs, NONNUMERIC_PORTION, oldbuf.nonnumeric)

    # The primal writes normalized indices in order. An exact slot has one final writer.
    ordered_idxs = idxs isa AbstractArray ? vec(collect(idxs)) : idxs
    seen = Set{Tuple{Any, Any}}()
    value_idxs = reverse(
        map(reverse(ordered_idxs)) do idx
            slot = (idx.portion, idx.idx)
            slot in seen && return nothing
            push!(seen, slot)
            return idx
        end
    )

    pullback = let value_idxs = value_idxs
        function remake_buffer_pullback(buf′)
            buf′ = unthunk(buf′)
            f′ = NoTangent()
            indp′ = NoTangent()

            if buf′ isa AbstractArray
                seed = buf′ isa MTK.StaticArray ? collect(buf′) : buf′
                tunable = selected_tangents(seed, tunable_idxs)
                if buf′ isa MTK.StaticArray || oldbuf.tunable isa MTK.StaticArray
                    tunable = ChainRulesCore.ProjectTo(oldbuf.tunable)(tunable)
                end
                initials = discrete = constant = nonnumeric = NoTangent()
                vals′ = remake_value_tangents(vals, value_idxs) do i, val
                    i === nothing && return zero_tangent(val)
                    i.portion isa SciMLStructures.Tunable ? buf′[i.idx] : ZeroTangent()
                end
            else
                tunable = selected_tangents(buf′.tunable, tunable_idxs)
                initials = selected_tangents(buf′.initials, initials_idxs)
                discrete = selected_tangents(buf′.discrete, disc_idxs)
                constant = selected_tangents(buf′.constant, const_idxs)
                nonnumeric = selected_tangents(buf′.nonnumeric, nn_idxs)
                vals′ = remake_value_tangents(vals, value_idxs) do i, val
                    i === nothing ? zero_tangent(val) : MTK._ducktyped_parameter_values(buf′, i)
                end
            end
            oldbuf′ = Tangent{typeof(oldbuf)}(;
                tunable, initials, discrete, constant, nonnumeric
            )
            idxs′ = NoTangent()
            return f′, indp′, oldbuf′, idxs′, vals′
        end
    end
    return newbuf, pullback
end

ChainRulesCore.@non_differentiable Base.getproperty(sys::AbstractSystem, x::Symbol)

function ModelingToolkitBase.update_initializeprob!(initprob::AbstractNonlinearProblem, prob)
    pgetter = ChainRulesCore.@ignore_derivatives MTK.get_scimlfn(prob).initialization_data.metadata.oop_reconstruct_u0_p.pgetter
    p = pgetter(prob, initprob)
    return remake(initprob; p)
end

function ChainRulesCore.rrule(siu::MTK.SetInitialUnknowns, p::MTKParameters, u0)
    p2 = copy(p)
    primal = siu(p2, u0)
    pullback = let siu = siu, p = p, otheridxs = setdiff(eachindex(p.initials), siu.idxs_in_initials)
        function __pullback(ps′)
            ps′ = unthunk(ps′)
            initials′ = selected_tangents(ps′.initials, otheridxs)
            p′ = Tangent{typeof(p)}(; tunable = ps′.tunable, initials = initials′, discrete = ps′.discrete, constant = ps′.constant, nonnumeric = ps′.nonnumeric)
            u0′ = if ps′.initials isa ZeroTangent
                ZeroTangent()
            else
                ps′.initials[siu.idxs_in_initials]
            end
            return NoTangent(), p′, u0′
        end
    end
    return primal, pullback
end

function ChainRulesCore.rrule(siu::MTK.SetInitialUnknowns, p::AbstractVector, u0)
    p2 = copy(p)
    primal = siu(p2, u0)
    pullback = let siu = siu, p = p, otheridxs = setdiff(eachindex(p), siu.idxs_in_initials)
        function __pullback(ps′)
            ps′ = unthunk(ps′)
            p′ = selected_tangents(ps′, otheridxs)
            u0′ = if ps′ isa ZeroTangent
                ZeroTangent()
            else
                ps′[siu.idxs_in_initials]
            end
            return NoTangent(), p′, u0′
        end
    end
    return primal, pullback
end

end
