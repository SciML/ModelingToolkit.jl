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

"""$(problem_docstring(SciMLBase.DiscreteProblem, DiscreteFunction, true))"""
@fallback_iip_specialize function SciMLBase.DiscreteProblem{iip, spec}(
        sys::System, op, tspan = default_tspan(sys);
        check_compatibility = true, expression = Val{false}, kwargs...
    ) where {iip, spec}
    fn_opts = SciMLFunctionOptions(;
        t = tspan !== nothing ? tspan[1] : tspan, check_compatibility, expression, kwargs...
    )
    opts = SciMLProblemOptions(
        sys;
        fn_opts, build_initializeprob = supports_initialization(sys),
        time_dependent_init = is_time_dependent(sys),
        circular_dependency_max_cycle_length = length(all_symbols(sys)),
        kwargs...
    )
    return DiscreteProblem{iip, spec}(sys, op, tspan, opts; kwargs...)
end

"""
    SciMLBase.DiscreteProblem{iip, spec}(sys::System, op, tspan, opts::SciMLProblemOptions; kwargs...)

Public entry point that builds a `DiscreteProblem` directly from a pre-assembled
[`SciMLProblemOptions`](@ref), bypassing the `kwargs...` wrapper above.
"""
function SciMLBase.DiscreteProblem{iip, spec}(
        sys::System, op, tspan, opts::SciMLProblemOptions{E}; kwargs...
    ) where {iip, spec, E}
    check_complete(sys, DiscreteProblem)
    opts.fn_opts.check_compatibility && check_compatible_system(DiscreteProblem, sys)

    _iip = resolve_iip(iip, op)
    dvs = flat_unknowns(sys)
    op = to_varmap(op, dvs)
    add_toterms!(op; replace = true)
    f, u0,
        p = process_SciMLProblem(
        DiscreteFunction{_iip, spec}, sys, op, opts; options_struct = Val(true), kwargs...
    )

    if E
        u0 = :(f($u0, p, tspan[1]))
    else
        u0 = f(u0, p, tspan[1])
    end

    kwargs = process_kwargs(sys; kwargs...)
    args = (; f, u0, tspan, p)

    return maybe_codegen_scimlproblem(Val{E}, DiscreteProblem{_iip}, args; kwargs...)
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
