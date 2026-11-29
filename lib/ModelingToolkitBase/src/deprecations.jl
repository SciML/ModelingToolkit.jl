"""
    structural_simplify(sys; kwargs...)
    structural_simplify(sys, io; kwargs...)

Deprecated alias for [`mtkcompile`](@ref).

Use `mtkcompile(sys; kwargs...)` in new code.
"""
function structural_simplify(sys; kwargs...)
    Base.depwarn(
        "`structural_simplify(sys; kwargs...)` is deprecated, use `mtkcompile(sys; kwargs...)` instead.",
        :structural_simplify,
    )
    return mtkcompile(sys; kwargs...)
end

function structural_simplify(sys, io; kwargs...)
    Base.depwarn(
        "`structural_simplify(sys, io; kwargs...)` is deprecated, use `mtkcompile(sys; kwargs...)` instead.",
        :structural_simplify,
    )
    return mtkcompile(sys; inputs = io[1], outputs = io[2], kwargs...)
end

"""
    @mtkbuild expr

Deprecated alias for [`@mtkcompile`](@ref).

Use `@mtkcompile` in new code.
"""
macro mtkbuild(exprs...)
    return quote
        Base.depwarn("`@mtkbuild` is deprecated. Use `@mtkcompile` instead.", :mtkbuild)
        $(
            Expr(
                :macrocall, var"@mtkcompile",
                LineNumberNode(@__LINE__, @__FILE__), exprs...
            )
        )
    end |> esc
end

"""
    ODESystem(args...; kwargs...)

Deprecated alias for [`System`](@ref).

Use `System(args...; kwargs...)` in new code.
"""
const ODESystem = IntermediateDeprecationSystem

function IntermediateDeprecationSystem(args...; kwargs...)
    Base.depwarn(
        "`ODESystem(args...; kwargs...)` is deprecated. Use `System(args...; kwargs...) instead`.",
        :ODESystem
    )

    return System(args...; kwargs...)
end

"""
    NonlinearSystem(args...; kwargs...)

Deprecated alias constructor for [`System`](@ref). Use `System(args...; kwargs...)` in
new code.
"""
function NonlinearSystem(args...; kwargs...)
    Base.depwarn(
        "`NonlinearSystem(args...; kwargs...)` is deprecated, use `System(args...; kwargs...)` instead.",
        :NonlinearSystem,
    )
    return System(args...; kwargs...)
end

"""
    DiscreteSystem(args...; kwargs...)

Deprecated alias constructor for [`System`](@ref). Use `System(args...; kwargs...)` in
new code.
"""
function DiscreteSystem(args...; kwargs...)
    Base.depwarn(
        "`DiscreteSystem(args...; kwargs...)` is deprecated, use `System(args...; kwargs...)` instead.",
        :DiscreteSystem,
    )
    return System(args...; kwargs...)
end

"""
    ImplicitDiscreteSystem(args...; kwargs...)

Deprecated alias constructor for [`System`](@ref). Use `System(args...; kwargs...)` in
new code.
"""
function ImplicitDiscreteSystem(args...; kwargs...)
    Base.depwarn(
        "`ImplicitDiscreteSystem(args...; kwargs...)` is deprecated, use `System(args...; kwargs...)` instead.",
        :ImplicitDiscreteSystem,
    )
    return System(args...; kwargs...)
end

for T in [
        :ODEProblem, :DDEProblem, :SDEProblem, :SDDEProblem, :DAEProblem,
        :BVProblem, :DiscreteProblem, :ImplicitDiscreteProblem,
    ]
    @eval @fallback_iip_specialize function SciMLBase.$T{iip, spec}(sys::System, u0, tspan, p; kw...) where {iip, spec}
        @warn """
        `$($T)(sys, u0, tspan, p)` is deprecated. Use `$($T)(sys, op, tspan)` instead and provide
        both unknown and parameter values in the operating point `op`.
        """
        if u0 === nothing
            u0 = Dict()
        elseif u0 isa AbstractDict
            u0 = u0
        elseif u0 isa AbstractArray{<:Pair}
            u0 = Dict(u0)
        elseif u0 isa AbstractArray
            u0 = isempty(u0) ? Dict() : Dict(unknowns(sys) .=> u0)
        end
        if p === nothing || p isa SciMLBase.NullParameters
            p = Dict()
        elseif p isa AbstractDict
            p = p
        elseif p isa AbstractArray{<:Pair}
            p = Dict(p)
        elseif p isa AbstractArray
            p = isempty(p) ? Dict() : Dict(parameters(sys) .=> p)
        end
        return SciMLBase.$T{iip, spec}(sys, merge(u0, p), tspan; kw...)
    end
end

# Resolve the overlap with SciMLBase's fixed-specialization ODE constructor.
for (pType, pCanonical) in [
            (AbstractDict, :p),
            (AbstractArray{<:Pair}, :(Dict(p))),
            (AbstractArray, :(isempty(p) ? Dict() : Dict(parameters(sys) .=> p))),
        ],
        (uType, uCanonical) in [
            (Nothing, :(Dict())),
            (AbstractDict, :u0),
            (AbstractArray{<:Pair}, :(Dict(u0))),
            (AbstractArray, :(isempty(u0) ? Dict() : Dict(unknowns(sys) .=> u0))),
        ]

    @eval function SciMLBase.ODEProblem{iip, SciMLBase.FunctionWrapperSpecialize}(
            sys::System, u0::$uType, tspan, p::$pType; kw...
        ) where {iip}
        ctor = string(ODEProblem{iip, SciMLBase.FunctionWrapperSpecialize})
        uCan = string($(QuoteNode(uCanonical)))
        pCan = string($(QuoteNode(pCanonical)))
        @warn """
        `$ctor(sys, u0, tspan, p; kw...)` is deprecated. Use
        `$ctor(sys, merge($uCan, $pCan), tspan)` instead.
        """
        return ODEProblem{iip, SciMLBase.FunctionWrapperSpecialize}(
            sys, merge($uCanonical, $pCanonical), tspan; kw...
        )
    end
end

for pType in [SciMLBase.NullParameters, Nothing], uType in [Any, Nothing]
    @eval function SciMLBase.ODEProblem{iip, SciMLBase.FunctionWrapperSpecialize}(
            sys::System, u0::$uType, tspan, p::$pType; kw...
        ) where {iip}
        ctor = string(ODEProblem{iip, SciMLBase.FunctionWrapperSpecialize})
        pT = string($(QuoteNode(pType)))
        @warn """
        `$ctor(sys, u0, tspan, p::$pT; kw...)` is deprecated. Use
        `$ctor(sys, u0, tspan)` instead.
        """
        return ODEProblem{iip, SciMLBase.FunctionWrapperSpecialize}(
            sys, u0, tspan; kw...
        )
    end
end

for T in [
        :NonlinearProblem, :NonlinearLeastSquaresProblem,
        :SCCNonlinearProblem, :OptimizationProblem, :SteadyStateProblem,
    ]
    @eval @fallback_iip_specialize function SciMLBase.$T{iip, spec}(sys::System, u0, p; kw...) where {iip, spec}
        @warn """
        `$($T)(sys, u0, p)` is deprecated. Use `$($T)(sys, op)` instead and provide
        both unknown and parameter values in the operating point `op`.
        """
        if u0 === nothing
            u0 = Dict()
        elseif u0 isa AbstractDict
            u0 = u0
        elseif u0 isa AbstractArray{<:Pair}
            u0 = Dict(u0)
        elseif u0 isa AbstractArray
            u0 = isempty(u0) ? Dict() : Dict(unknowns(sys) .=> u0)
        end
        if p === nothing || p isa SciMLBase.NullParameters
            p = Dict()
        elseif p isa AbstractDict
            p = p
        elseif p isa AbstractArray{<:Pair}
            p = Dict(p)
        elseif p isa AbstractArray
            p = isempty(p) ? Dict() : Dict(parameters(sys) .=> p)
        end
        return SciMLBase.$T{iip, spec}(sys, merge(u0, p); kw...)
    end
end

"""
    @brownian xs...

Deprecated alias for [`@brownians`](@ref).

Use `@brownians` in new code.
"""
macro brownian(xs...)
    return quote
        Base.depwarn(
            "`@brownian` is deprecated. Use `@brownians` instead", :brownian_macro
        )
        $(@__MODULE__).@brownians $(xs...)
    end |> esc
end
