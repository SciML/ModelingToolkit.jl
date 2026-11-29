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

"""$(problem_docstring(SciMLBase.DiscreteProblem, DiscreteFunction, true))"""
@fallback_iip_specialize function SciMLBase.DiscreteProblem{iip, spec}(
        sys::System, op, tspan = default_tspan(sys);
        check_compatibility = true, expression = Val{false}, kwargs...
    ) where {iip, spec}
    check_complete(sys, DiscreteProblem)
    check_compatibility && check_compatible_system(DiscreteProblem, sys)

    # The solver converts a stored dt to the span's common time type.
    dt = get(kwargs, :dt, nothing)
    if dt isa Real && symbolic_type(dt) isa NotSymbolic &&
            tspan isa Union{Tuple, AbstractVector} && length(tspan) == 2 &&
            all(t -> t isa Real && !(t isa AbstractFloat) && symbolic_type(t) isa NotSymbolic, tspan)
        t0, tf = first(tspan), last(tspan)
        time_type = promote_type(typeof(t0), typeof(tf))
        if try_exact_discrete_time_conversion(time_type, dt) === nothing
            widened_type = promote_type(time_type, typeof(dt))
            widened_start = try_exact_discrete_time_conversion(widened_type, t0)
            widened_end = try_exact_discrete_time_conversion(widened_type, tf)
            if isconcretetype(widened_type) && widened_start !== nothing && widened_end !== nothing &&
                    try_exact_discrete_time_conversion(widened_type, dt) !== nothing
                tspan = (widened_start, widened_end)
            end
        end
    end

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
