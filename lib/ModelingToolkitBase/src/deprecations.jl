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

function deprecated_problem_map(sys, values, symbols)
    if values === nothing
        return Dict()
    elseif values isa AbstractArray{<:Pair}
        return Dict(values)
    elseif values isa AbstractArray
        return isempty(values) ? Dict() : Dict(symbols(sys) .=> values)
    end
    return values
end

function deprecated_problem(ctor, name, type_parameters, sys, u0, p, tspan...; kw...)
    ctor_name = isempty(type_parameters) ? name : "$name{$(join(type_parameters, ", "))}"
    time_arg = isempty(tspan) ? "" : ", tspan"
    if p === nothing || p isa SciMLBase.NullParameters
        @warn "`$ctor_name(sys, u0$time_arg, p)` is deprecated. Use `$ctor_name(sys, u0$time_arg)` instead."
        return ctor(sys, u0, tspan...; kw...)
    end
    @warn """
    `$ctor_name(sys, u0$time_arg, p)` is deprecated. Use `$ctor_name(sys, op$time_arg)` instead and provide
    both unknown and parameter values in the operating point `op`.
    """
    op = merge(deprecated_problem_map(sys, u0, unknowns), deprecated_problem_map(sys, p, parameters))
    return ctor(sys, op, tspan...; kw...)
end

for (problems, tspan) in [
            (
                (
                    :ODEProblem, :DDEProblem, :SDEProblem, :SDDEProblem, :DAEProblem,
                    :BVProblem, :DiscreteProblem, :ImplicitDiscreteProblem,
                ), (:tspan,),
            ),
            (
                (
                    :NonlinearProblem, :NonlinearLeastSquaresProblem,
                    :SCCNonlinearProblem, :OptimizationProblem, :SteadyStateProblem,
                ), (),
            ),
        ], T in problems
    name = string(T)
    @eval function SciMLBase.$T(sys::System, u0, $(tspan...), p; kw...)
        return deprecated_problem($T, $name, (), sys, u0, p, $(tspan...); kw...)
    end
    @eval function SciMLBase.$T{iip}(sys::System, u0, $(tspan...), p; kw...) where {iip}
        return deprecated_problem($T{iip}, $name, (iip,), sys, u0, p, $(tspan...); kw...)
    end
    if T !== :OptimizationProblem
        @eval function SciMLBase.$T{iip, spec}(sys::System, u0, $(tspan...), p; kw...) where {iip, spec}
            return deprecated_problem($T{iip, spec}, $name, (iip, spec), sys, u0, p, $(tspan...); kw...)
        end
    end
end

# Resolve the overlap with SciMLBase's fixed-specialization ODE constructor.
function SciMLBase.ODEProblem{iip, SciMLBase.FunctionWrapperSpecialize}(
        sys::System, u0, tspan, p; kw...
    ) where {iip}
    spec = SciMLBase.FunctionWrapperSpecialize
    return deprecated_problem(ODEProblem{iip, spec}, "ODEProblem", (iip, spec), sys, u0, p, tspan; kw...)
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
