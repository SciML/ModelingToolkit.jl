"""$(function_docstring(DiscreteFunction, true, Symbol[]))"""
@fallback_iip_specialize function SciMLBase.DiscreteFunction{iip, spec}(
        sys::System; u0 = nothing, p = nothing, t = nothing,
        eval_expression = false, eval_module = @__MODULE__, expression = Val{false},
        checkbounds = false, analytic = nothing, simplify = false,
        initialization_data = nothing, check_compatibility = true,
        optimize = nothing, compiler_options::CompilerOptions = CompilerOptions(), kwargs...
    ) where {iip, spec}
    opts = SciMLFunctionOptions(;
        u0, p, t, analytic, simplify, initialization_data,
        expression, check_compatibility, eval_expression, eval_module, compiler_options,
        checkbounds, optimize, kwargs...,
    )
    return DiscreteFunction{iip, spec}(sys, opts)
end

"""
    SciMLBase.DiscreteFunction{iip, spec}(sys::System, opts::SciMLFunctionOptions)

Public entry point that builds a `DiscreteFunction` directly from a pre-assembled
`SciMLFunctionOptions`, bypassing the `kwargs...` wrapper above.
"""
function SciMLBase.DiscreteFunction{iip, spec}(
        sys::System, opts::SciMLFunctionOptions{E}
    ) where {iip, spec, E}
    check_complete(sys, DiscreteFunction)
    opts.check_compatibility && check_compatible_system(DiscreteFunction, sys)

    (; u0, p, t, analytic, initialization_data) = opts
    codegen_opts = opts.codegen

    f = generate_rhs(sys, codegen_opts)

    if spec === SciMLBase.FunctionWrapperSpecialize && iip
        if u0 === nothing || p === nothing || t === nothing
            error("u0, p, and t must be specified for FunctionWrapperSpecialize on DiscreteFunction.")
        end
        if E
            f = :($(SciMLBase.wrapfun_iip)($f, ($u0, $u0, $p, $t)))
        else
            f = SciMLBase.wrapfun_iip(f, (u0, u0, p, t))
        end
    end

    observedfun = ObservedFunctionCache(sys, codegen_opts)

    kwargs = (;
        sys = sys,
        observed = observedfun,
        analytic = analytic,
        initialization_data,
    )
    args = (; f)

    return maybe_codegen_scimlfn(Val{E}, DiscreteFunction{iip, spec}, args; kwargs...)
end

function try_exact_discrete_time_conversion(::Type{T}, time) where {T}
    try
        converted = T(time)
        return converted == time && convert(typeof(time), converted) == time ? converted : nothing
    catch err
        err isa Union{InexactError, OverflowError, MethodError} || rethrow()
        return nothing
    end
end

# Keep the constructor's span eligibility after SciMLBase normalizes it to a tuple.
struct ObservedWithDiscreteTimeCheck{F}
    observed::F
end
(f::ObservedWithDiscreteTimeCheck)(args...) = f.observed(args...)
with_discrete_time_check(f) = remake(f; observed = ObservedWithDiscreteTimeCheck(f.observed))

function SciMLBase.get_updated_symbolic_problem(
        sys::System, prob::DiscreteProblem;
        u0 = state_values(prob), p = parameter_values(prob), kwargs...
    )
    updated = invoke(SciMLBase.get_updated_symbolic_problem, Tuple{AbstractSystem, Any}, sys, prob; u0, p, kwargs...)
    updated.f isa DiscreteFunction && updated.f.observed isa ObservedWithDiscreteTimeCheck || return updated
    (haskey(kwargs, :dt) || haskey(kwargs, :tspan)) && return updated
    original_span = updated.tspan
    original_span isa Tuple{Integer, Integer} && first(original_span) != last(original_span) || return updated
    dt = get(updated.kwargs, :dt, nothing)
    dt isa Real && symbolic_type(dt) isa NotSymbolic && isfinite(dt) && !isinteger(dt) || return updated
    if updated !== prob
        u0, p = state_values(updated), parameter_values(updated)
    end

    span = SciMLBase.promote_tspan(u0, p, original_span, updated, kwargs)
    eltype(span) <: Integer || return updated
    widened_type = promote_type(eltype(span), typeof(dt))
    isconcretetype(widened_type) || return updated
    start = try_exact_discrete_time_conversion(widened_type, first(span))
    stop = try_exact_discrete_time_conversion(widened_type, last(span))
    step = try_exact_discrete_time_conversion(widened_type, dt)
    (start === nothing || stop === nothing || step === nothing) && return updated
    if widened_type <: AbstractFloat
        t0, tf = start < stop ? (start, stop) : (-start, -stop)
        last_before_stop = prevfloat(tf)
        for t in (t0, min(nextfloat(t0), last_before_stop), max(t0, prevfloat(last_before_stop)), last_before_stop)
            clipped = widened_type(min(abs(step), widen(tf) - widen(t)))
            t + clipped > t || throw(ArgumentError("dt = $dt cannot advance across tspan = $original_span in $widened_type"))
        end
    end
    return remake(updated; tspan = (start, stop), u0, p)
end

"""$(problem_docstring(SciMLBase.DiscreteProblem, DiscreteFunction, true))"""
@fallback_iip_specialize function SciMLBase.DiscreteProblem{iip, spec}(
        sys::System, op, tspan = default_tspan(sys);
        check_compatibility = true, expression = Val{false}, kwargs...
    ) where {iip, spec}
    check_complete(sys, DiscreteProblem)
    check_compatibility && check_compatible_system(DiscreteProblem, sys)

    _iip = resolve_iip(iip, op)
    dvs = flat_unknowns(sys)
    op = to_varmap(op, dvs)
    add_toterms!(op; replace = true)
    f, u0,
        p = process_SciMLProblem(
        DiscreteFunction{_iip, spec}, sys, op;
        t = tspan !== nothing ? tspan[1] : tspan, check_compatibility, expression,
        kwargs...
    )

    dt = get(kwargs, :dt, nothing)
    if dt isa Real && symbolic_type(dt) isa NotSymbolic &&
            tspan isa Union{Tuple, AbstractVector} && length(tspan) == 2 &&
            all(t -> t isa Integer, tspan)
        f = expression == Val{true} ? Expr(:call, with_discrete_time_check, f) : with_discrete_time_check(f)
    end

    if expression == Val{true}
        u0 = :(f($u0, p, tspan[1]))
    else
        u0 = f(u0, p, tspan[1])
    end

    kwargs = process_kwargs(sys; kwargs...)
    args = (; f, u0, tspan, p)

    return maybe_codegen_scimlproblem(expression, DiscreteProblem{_iip}, args; kwargs...)
end

function check_compatible_system(
        T::Union{Type{DiscreteFunction}, Type{DiscreteProblem}}, sys::System
    )
    check_time_dependent(sys, T)
    check_not_dde(sys)
    check_no_cost(sys, T)
    check_no_constraints(sys, T)
    check_no_jumps(sys, T)
    check_no_noise(sys, T)
    check_is_discrete(sys, T)
    return check_is_explicit(sys, T, ImplicitDiscreteProblem)
end

function shift_u0map_forward(sys::System, u0map, defs)
    iv = get_iv(sys)
    updated = AnyDict()
    for k in collect(keys(u0map))
        v = u0map[k]
        if !((op = operation(k)) isa Shift)
            isnothing(getunshifted(k)) &&
                error("Initial conditions must be for the past state of the unknowns. Instead of providing the condition for $k, provide the condition for $(Shift(iv, -1)(k)).")

            updated[Shift(iv, 1)(k)] = v
        elseif op.steps > 0
            error("Initial conditions must be for the past state of the unknowns. Instead of providing the condition for $k, provide the condition for $(Shift(iv, -1)(only(arguments(k)))).")
        else
            updated[Shift(iv, op.steps + 1)(only(arguments(k)))] = v
        end
    end
    for var in unknowns(sys)
        op = operation(var)
        root = getunshifted(var)
        shift = getshift(var)
        isnothing(root) && continue
        (haskey(updated, Shift(iv, shift)(root)) || haskey(updated, var)) && continue
        haskey(defs, root) || error("Initial condition for $var not provided.")
        updated[var] = defs[root]
    end
    return updated
end
