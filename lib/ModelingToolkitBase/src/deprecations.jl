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

function _deprecated_varmap(vals, symbols, sys)
    vals === nothing && return Dict()
    vals isa AbstractDict && return vals
    vals isa AbstractArray{<:Pair} && return Dict(vals)
    return isempty(vals) ? Dict() : Dict(symbols(sys) .=> vals)
end

# `ctor` is the constructor exactly as called, so its type parameters are preserved.
function _deprecated_problem(ctor, sys, u0, p, tspan...; kw...)
    old = isempty(tspan) ? "sys, u0, p" : "sys, u0, tspan, p"
    new = isempty(tspan) ? "sys, op" : "sys, op, tspan"
    @warn """
    `$ctor($old)` is deprecated. Use `$ctor($new)` instead and provide
    both unknown and parameter values in the operating point `op`.
    """
    if p === nothing || p isa SciMLBase.NullParameters
        return ctor(sys, u0, tspan...; kw...)
    end
    op = merge(
        _deprecated_varmap(u0, unknowns, sys), _deprecated_varmap(p, parameters, sys)
    )
    return ctor(sys, op, tspan...; kw...)
end

# Raw parameter storage, such as a tuple or `MTKParameters`, must match neither signature
# so that it reaches the generic SciMLBase constructors.
for (uType, pType) in [
        (Union{Nothing, AbstractArray, AbstractDict}, Union{AbstractArray, AbstractDict}),
        (Any, Union{Nothing, SciMLBase.NullParameters}),
    ]
    for T in [
            :ODEProblem, :DDEProblem, :SDEProblem, :SDDEProblem, :DAEProblem,
            :BVProblem, :DiscreteProblem, :ImplicitDiscreteProblem,
        ]
        @eval begin
            function SciMLBase.$T(sys::System, u0::$uType, tspan, p::$pType; kw...)
                return _deprecated_problem(SciMLBase.$T, sys, u0, p, tspan; kw...)
            end
            function SciMLBase.$T{iip}(
                    sys::System, u0::$uType, tspan, p::$pType; kw...
                ) where {iip}
                return _deprecated_problem(SciMLBase.$T{iip}, sys, u0, p, tspan; kw...)
            end
            function SciMLBase.$T{iip, spec}(
                    sys::System, u0::$uType, tspan, p::$pType; kw...
                ) where {iip, spec}
                return _deprecated_problem(
                    SciMLBase.$T{iip, spec}, sys, u0, p, tspan; kw...
                )
            end
        end
    end

    # SciMLBase also defines this fixed-specialization constructor for arbitrary functions.
    @eval function SciMLBase.ODEProblem{iip, SciMLBase.FunctionWrapperSpecialize}(
            sys::System, u0::$uType, tspan, p::$pType; kw...
        ) where {iip}
        return _deprecated_problem(
            ODEProblem{iip, SciMLBase.FunctionWrapperSpecialize}, sys, u0, p, tspan; kw...
        )
    end

    for T in [
            :NonlinearProblem, :NonlinearLeastSquaresProblem,
            :SCCNonlinearProblem, :OptimizationProblem, :SteadyStateProblem,
        ]
        @eval begin
            function SciMLBase.$T(sys::System, u0::$uType, p::$pType; kw...)
                return _deprecated_problem(SciMLBase.$T, sys, u0, p; kw...)
            end
            function SciMLBase.$T{iip}(
                    sys::System, u0::$uType, p::$pType; kw...
                ) where {iip}
                return _deprecated_problem(SciMLBase.$T{iip}, sys, u0, p; kw...)
            end
            function SciMLBase.$T{iip, spec}(
                    sys::System, u0::$uType, p::$pType; kw...
                ) where {iip, spec}
                return _deprecated_problem(SciMLBase.$T{iip, spec}, sys, u0, p; kw...)
            end
        end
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
