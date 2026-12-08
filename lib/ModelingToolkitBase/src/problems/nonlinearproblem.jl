"""$(function_docstring(NonlinearFunction, false, [:resid_prototype, :jac]))"""
@fallback_iip_specialize function SciMLBase.NonlinearFunction{iip, spec}(
        sys::System; u0 = nothing, p = nothing, t = nothing, jac = false,
        eval_expression = false, eval_module = @__MODULE__, sparse = false,
        checkbounds = false, sparsity = false, analytic = nothing,
        simplify = false, initialization_data = nothing,
        resid_prototype = nothing, check_compatibility = true, expression = Val{false},
        optimize = nothing, compiler_options::CompilerOptions = CompilerOptions(),
        kwargs...
    ) where {iip, spec}
    opts = SciMLFunctionOptions(;
        u0, p, t, jac, sparse, sparsity, analytic, simplify, initialization_data,
        expression, check_compatibility, eval_expression, eval_module, compiler_options,
        checkbounds, optimize, kwargs...,
    )
    return NonlinearFunction{iip, spec}(sys, opts; resid_prototype)
end

"""
    SciMLBase.NonlinearFunction{iip, spec}(sys::System, opts::SciMLFunctionOptions; kwargs...)

Public entry point that builds a `NonlinearFunction` directly from a pre-assembled
`SciMLFunctionOptions`, bypassing the `kwargs...` wrapper above.
"""
function SciMLBase.NonlinearFunction{iip, spec}(
        sys::System, opts::SciMLFunctionOptions{E};
        resid_prototype = nothing,
    ) where {iip, spec, E}
    check_complete(sys, NonlinearFunction)
    opts.check_compatibility && check_compatible_system(NonlinearFunction, sys)
    if has_any_limited(sys)
        throw(
            ArgumentError(
                "the system contains `limited(...)` nodes that were not lowered; " *
                    "`limited` requires the system to be compiled with `mtkcompile`."
            )
        )
    end

    (; u0, p, jac, sparse, analytic, simplify, initialization_data) = opts
    codegen_opts = opts.codegen

    f = generate_rhs(sys, codegen_opts)

    if spec === SciMLBase.FunctionWrapperSpecialize && iip
        if u0 === nothing || p === nothing
            error("u0, and p must be specified for FunctionWrapperSpecialize on NonlinearFunction.")
        end
        resid = resid_prototype === nothing ? u0 : resid_prototype
        if E
            f = :($(SciMLBase.wrapfun_iip)($f, ($resid, $u0, $p)))
        else
            f = SciMLBase.wrapfun_iip(f, (resid, u0, p))
        end
    end

    if jac
        _jac = generate_jacobian(sys, codegen_opts; simplify, sparse)
    else
        _jac = nothing
    end

    observedfun = ObservedFunctionCache(sys, codegen_opts; steady_state = false)

    if sparse
        jac_prototype = similar(calculate_jacobian(sys; sparse), eltype(u0))
    else
        jac_prototype = nothing
    end

    kwargs = (;
        sys = sys,
        jac = _jac,
        observed = observedfun,
        analytic = analytic,
        jac_prototype,
        resid_prototype,
        initialization_data,
    )
    args = (; f)

    return maybe_codegen_scimlfn(Val{E}, NonlinearFunction{iip, spec}, args; kwargs...)
end

"""
    $(TYPEDSIGNATURES)

Restore the `sentinel` (`-Inf` for lower bounds, `Inf` for upper bounds) in `resolved` for
every entry that was already `sentinel` in `metadata_bounds`.

Symbolic bounds are resolved by merging the operating point into the bounds map, which also
assigns every *unbounded* side of an unknown its operating-point value. Those values are
initial guesses, not bounds: left in place they clamp the unknown at its initial value.
"""
function restore_infinite_bounds(metadata_bounds, resolved, sentinel)
    return map(zip(metadata_bounds, resolved)) do (meta, res)
        return meta === sentinel ? sentinel : res
    end
end

"""
    $(TYPEDSIGNATURES)

Construct the `lb` and `ub` vectors of bounds for the unknowns of `sys` from their `bounds`
metadata, aligned with the order of `flat_unknowns(sys)`. `op` is the operating point used to
resolve any symbolic bounds. Returns `(nothing, nothing)` if no unknown has a finite bound,
so problems without bounds are left untouched (and don't trigger the bounds-handling path in
the solver). See also [`getbounds`](@ref).
"""
function generate_nonlinear_bounds(sys::AbstractSystem, op)
    dvs = flat_unknowns(sys)
    isempty(dvs) && return nothing, nothing
    lb = first.(getbounds.(dvs))
    ub = last.(getbounds.(dvs))
    if all(!Base.Fix2(isa, SymbolicT) ∘ unwrap, lb) && all(!Base.Fix2(isa, SymbolicT) ∘ unwrap, ub)
        if all(==(-Inf), lb) && all(==(Inf), ub)
            return nothing, nothing
        end
        return lb, ub
    end
    op = build_operating_point(sys, op)
    lbmap = SymmapT()
    for (var, b) in zip(dvs, lb)
        b === -Inf && continue
        write_possibly_indexed_array!(lbmap, var, Symbolics.SConst(b), COMMON_NOTHING)
    end
    left_merge!(lbmap, op)
    lb = restore_infinite_bounds(lb, varmap_to_vars(lbmap, dvs; tofloat = false), -Inf)
    ubmap = SymmapT()
    for (var, b) in zip(dvs, ub)
        b === Inf && continue
        write_possibly_indexed_array!(ubmap, var, Symbolics.SConst(b), COMMON_NOTHING)
    end
    left_merge!(ubmap, op)
    ub = restore_infinite_bounds(ub, varmap_to_vars(ubmap, dvs; tofloat = false), Inf)
    if all(==(-Inf), lb) && all(==(Inf), ub)
        return nothing, nothing
    end
    return lb, ub
end

"""
    $(TYPEDEF)

Sentinel default for the `lb`/`ub` keywords of the nonlinear problem constructors,
distinguishing "not supplied, so derive the box from the unknowns' `bounds` metadata" from
an explicit `lb = nothing, ub = nothing`, which asserts that the problem has no box.

The distinction matters wherever a system's unknowns are not the quantities their metadata
describes. The implicit stage system of an `nlstep` `ODEProblem` is the case in point: it
reuses the ODE unknowns as the symbols for the Newton *increments* `z`, for which
`lb ≤ u ≤ ub` is not `lb ≤ z ≤ ub`.
"""
struct DeriveBounds end

"""
    $(TYPEDSIGNATURES)

Resolve the `lb`/`ub` keywords of a nonlinear problem constructor: derive both from the
unknowns' `bounds` metadata only when neither was supplied, and turn the
[`DeriveBounds`](@ref) sentinel into `nothing` otherwise.
"""
function resolve_nonlinear_bounds(sys::AbstractSystem, op, lb, ub)
    lb isa DeriveBounds && ub isa DeriveBounds && return generate_nonlinear_bounds(sys, op)
    return (lb isa DeriveBounds ? nothing : lb), (ub isa DeriveBounds ? nothing : ub)
end

"""$(problem_docstring(SciMLBase.NonlinearProblem, NonlinearFunction, false))"""
@fallback_iip_specialize function SciMLBase.NonlinearProblem{iip, spec}(
        sys::System, op; expression = Val{false}, lb = DeriveBounds(), ub = DeriveBounds(),
        check_length = true, check_compatibility = true, kwargs...
    ) where {iip, spec}
    if is_time_dependent(sys)
        sys = NonlinearSystem(sys)
    end
    fn_opts = SciMLFunctionOptions(; check_compatibility, expression, kwargs...)
    opts = SciMLProblemOptions(
        sys;
        fn_opts, check_length, build_initializeprob = supports_initialization(sys),
        time_dependent_init = is_time_dependent(sys),
        circular_dependency_max_cycle_length = length(all_symbols(sys)),
        kwargs...
    )
    return NonlinearProblem{iip, spec}(sys, op, opts; lb, ub, kwargs...)
end

"""
    SciMLBase.NonlinearProblem{iip, spec}(sys::System, op, opts::SciMLProblemOptions; lb = DeriveBounds(), ub = DeriveBounds(), kwargs...)

Public entry point that builds a `NonlinearProblem` directly from a pre-assembled
[`SciMLProblemOptions`](@ref), bypassing the `kwargs...` wrapper above.
"""
function SciMLBase.NonlinearProblem{iip, spec}(
        sys::System, op, opts::SciMLProblemOptions{E};
        lb = DeriveBounds(), ub = DeriveBounds(), kwargs...
    ) where {iip, spec, E}
    check_complete(sys, NonlinearProblem)
    if is_time_dependent(sys)
        sys = NonlinearSystem(sys)
    end
    opts.fn_opts.check_compatibility && check_compatible_system(NonlinearProblem, sys)

    _iip = resolve_iip(iip, op)
    f, u0,
        p = process_SciMLProblem(
        NonlinearFunction{_iip, spec}, sys, op, opts; options_struct = Val(true), kwargs...
    )

    lb, ub = resolve_nonlinear_bounds(sys, op, lb, ub)

    kwargs = process_kwargs(sys; kwargs...)
    # `limited` quantities lower to a `postcondition` corrector, which is a solver option
    # rather than a property of the function: attach it to the problem's keywords so it
    # is forwarded to `solve`/`init` like any other option (and can be overridden there).
    kwargs = merge_limited_postcondition(
        sys, _iip, kwargs; expression = Val{E}, eval_expression = get(kwargs, :eval_expression, false),
        eval_module = get(kwargs, :eval_module, @__MODULE__)
    )
    ptype = getmetadata(sys, ProblemTypeCtx, StandardNonlinearProblem())
    args = (; f, u0, p, ptype)

    return maybe_codegen_scimlproblem(
        Val{E}, NonlinearProblem{_iip}, args; lb, ub, kwargs...
    )
end

"""
    get_nonlinear_problem_type(sys::System)

The concrete `AbstractNonlinearProblem` type that `AbstractNonlinearProblem(sys, op)`
builds for `sys`: [`SciMLBase.HomotopyProblem`](@ref) when `sys` contains Modelica
`homotopy(actual, simplified)` nodes, otherwise [`SciMLBase.NonlinearProblem`](@ref).
"""
function get_nonlinear_problem_type(sys::System)
    return has_any_homotopy(sys) ? SciMLBase.HomotopyProblem : SciMLBase.NonlinearProblem
end

"""
    SciMLBase.AbstractNonlinearProblem(sys::System, op; kwargs...)

Build a nonlinear problem from `sys`, automatically selecting the concrete type via
`get_nonlinear_problem_type`: a [`SciMLBase.HomotopyProblem`](@ref) when `sys`
contains Modelica `homotopy(actual, simplified)` nodes (so the equations are solved by
continuation from the `simplified` form), otherwise a plain
[`SciMLBase.NonlinearProblem`](@ref). Keyword arguments are forwarded to the selected
constructor; `λspan` only applies to the `HomotopyProblem` branch.
"""
function SciMLBase.AbstractNonlinearProblem(sys::System, op; kwargs...)
    return get_nonlinear_problem_type(sys)(sys, op; kwargs...)
end

"""$(problem_docstring(SciMLBase.NonlinearLeastSquaresProblem, NonlinearFunction, false))"""
@fallback_iip_specialize function SciMLBase.NonlinearLeastSquaresProblem{iip, spec}(
        sys::System, op; check_length = false, lb = DeriveBounds(), ub = DeriveBounds(),
        check_compatibility = true, expression = Val{false}, kwargs...
    ) where {iip, spec}
    fn_opts = SciMLFunctionOptions(; check_compatibility, expression, kwargs...)
    opts = SciMLProblemOptions(
        sys;
        fn_opts, check_length, build_initializeprob = supports_initialization(sys),
        time_dependent_init = is_time_dependent(sys),
        circular_dependency_max_cycle_length = length(all_symbols(sys)),
        kwargs...
    )
    return NonlinearLeastSquaresProblem{iip, spec}(sys, op, opts; lb, ub, kwargs...)
end

"""
    SciMLBase.NonlinearLeastSquaresProblem{iip, spec}(sys::System, op, opts::SciMLProblemOptions; lb = DeriveBounds(), ub = DeriveBounds(), kwargs...)

Public entry point that builds a `NonlinearLeastSquaresProblem` directly from a
pre-assembled [`SciMLProblemOptions`](@ref), bypassing the `kwargs...` wrapper above.
"""
function SciMLBase.NonlinearLeastSquaresProblem{iip, spec}(
        sys::System, op, opts::SciMLProblemOptions{E};
        lb = DeriveBounds(), ub = DeriveBounds(), kwargs...
    ) where {iip, spec, E}
    check_complete(sys, NonlinearLeastSquaresProblem)
    opts.fn_opts.check_compatibility && check_compatible_system(NonlinearLeastSquaresProblem, sys)

    _iip = resolve_iip(iip, op)
    f, u0,
        p = process_SciMLProblem(
        NonlinearFunction{_iip, spec}, sys, op, opts; options_struct = Val(true), kwargs...
    )

    lb, ub = resolve_nonlinear_bounds(sys, op, lb, ub)

    kwargs = process_kwargs(sys; kwargs...)
    args = (; f, u0, p)

    return maybe_codegen_scimlproblem(
        Val{E}, NonlinearLeastSquaresProblem{_iip}, args; lb, ub, kwargs...
    )
end

function check_compatible_system(
        T::Union{
            Type{NonlinearFunction}, Type{NonlinearProblem},
            Type{NonlinearLeastSquaresProblem},
        }, sys::System
    )
    check_time_independent(sys, T)
    check_not_dde(sys)
    check_no_cost(sys, T)
    check_no_constraints(sys, T)
    check_no_jumps(sys, T)
    return check_no_noise(sys, T)
end

function calculate_resid_prototype(N, u0, p)
    u0ElType = u0 === nothing ? Float64 : eltype(u0)
    if SciMLStructures.isscimlstructure(p)
        u0ElType = promote_type(
            eltype(SciMLStructures.canonicalize(SciMLStructures.Tunable(), p)[1]),
            u0ElType
        )
    end
    return zeros(u0ElType, N)
end
