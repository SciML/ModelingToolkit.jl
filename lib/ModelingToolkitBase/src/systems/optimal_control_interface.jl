"""
    AbstractCollocation

Opaque common base type for supported dynamic-optimization collocation descriptors.

# Public API Boundary

`AbstractCollocation` is not a third-party extension interface. It is the common base for
the concrete descriptors supported by ModelingToolkitBase's JuMP, InfiniteOpt, CasADi, and
Pyomo backends. `solve(::AbstractDynamicOptProblem, ::AbstractCollocation)` dispatches to
backend hooks that are implementation details and not public API.

Do not subtype `AbstractCollocation`, implement collocation-solving hooks, or otherwise
extend collocation solving from an external package. External subtyping and extension are
unsupported unless a public interface is defined and documented in a future release.

# Usage

Select one of the documented concrete descriptors for the backend used to construct the
dynamic-optimization problem:

- [`JuMPCollocation`](@ref) for the JuMP backend.
- [`InfiniteOptCollocation`](@ref) for the InfiniteOpt backend.
- [`CasADiCollocation`](@ref) for the CasADi backend.
- [`PyomoCollocation`](@ref) for the Pyomo backend.

Pass that descriptor to `solve(prob, solver)`. The problem constructor and descriptor must
use the same backend.

See [`Dynamic Optimization Solvers`](@ref dynamic_opt_api) for constructor arguments and
backend-specific options.
"""
abstract type AbstractCollocation end

"""
    DynamicOptSolution(model, sol, input_sol)

Solution wrapper returned by dynamic-optimization backends.

# Fields

- `model`: backend-specific optimization model.
- `sol`: state trajectory as an `ODESolution`.
- `input_sol`: controller/input trajectory as an `ODESolution`, or `nothing` when the
  backend does not return one.
"""
struct DynamicOptSolution
    model::Any
    sol::ODESolution
    input_sol::Union{Nothing, ODESolution}
end

function Base.show(io::IO, sol::DynamicOptSolution)
    println("retcode: ", sol.sol.retcode, "\n")

    println("Optimal control solution for following model:\n")
    show(sol.model)

    return print("\n\nPlease query the model using sol.model, the solution trajectory for the system using sol.sol, or the solution trajectory for the controllers using sol.input_sol.")
end

"""
    JuMPDynamicOptProblem(sys::System, op, tspan; dt, steps, guesses, kwargs...)

Convert a System representing an optimal control system into a JuMP model
for solving using optimization. Must provide either `dt`, the timestep between collocation
points (which, along with the timespan, determines the number of points), or directly
provide the number of points as `steps`.

To construct the problem, please load InfiniteOpt along with ModelingToolkitBase.
"""
function JuMPDynamicOptProblem end
"""
    InfiniteOptDynamicOptProblem(sys::System, op, tspan; dt)

Convert a System representing an optimal control system into a InfiniteOpt model
for solving using optimization. Must provide `dt` for determining the length
of the interpolation arrays.

Related to `JuMPDynamicOptProblem`, but directly adds the differential equations
of the system as derivative constraints, rather than using a solver tableau.

Each dynamics constraint is emitted as a residual scaled by the state's nominal
value, `(∂x - tₛ*f(x)) / nominal ~ 0`, so that states of different magnitudes
produce comparable residuals. The nominal value is taken from the variable's
`nominal` metadata (see `getnominal`; `1.0` if unset) and can be overridden per
state with the `nominal_values` keyword, a map from states to their typical
magnitudes.

To construct the problem, please load InfiniteOpt along with ModelingToolkitBase.
"""
function InfiniteOptDynamicOptProblem end
"""
    CasADiDynamicOptProblem(sys::System, op, tspan; dt, steps, guesses, kwargs...)

Convert a System representing an optimal control system into a CasADi model
for solving using optimization. Must provide either `dt`, the timestep between collocation
points (which, along with the timespan, determines the number of points), or directly
provide the number of points as `steps`.

To construct the problem, please load CasADi along with ModelingToolkitBase.
"""
function CasADiDynamicOptProblem end
"""
    PyomoDynamicOptProblem(sys::System, op, tspan; dt, steps)

Convert a System representing an optimal control system into a Pyomo model
for solving using optimization. Must provide either `dt`, the timestep between collocation
points (which, along with the timespan, determines the number of points), or directly
provide the number of points as `steps`.

Each dynamics constraint is emitted as a residual scaled by the state's nominal
value, `(∂x - tₛ*f(x)) / nominal ~ 0`, so that states of different magnitudes
produce comparable residuals. The nominal value is taken from the variable's
`nominal` metadata (see `getnominal`; `1.0` if unset) and can be overridden per
state with the `nominal_values` keyword, a map from states to their typical
magnitudes.

To construct the problem, please load Pyomo along with ModelingToolkitBase.
"""
function PyomoDynamicOptProblem end

"""
    JuMPCollocation(solver, tableau = constructDefault()) -> AbstractCollocation

Configure the collocation descriptor used to solve a [`JuMPDynamicOptProblem`](@ref).

# Arguments

- `solver`: a JuMP optimizer constructor, such as `Ipopt.Optimizer`.
- `tableau`: an ODE Runge-Kutta tableau used to transcribe the dynamics. Defaults to
  the built-in fifth-order Radau IIA tableau.

# Returns

- `AbstractCollocation`: a descriptor accepted by `solve` for a `JuMPDynamicOptProblem`.

# Examples

```julia
using ModelingToolkitBase, InfiniteOpt, Ipopt

JuMPCollocation(Ipopt.Optimizer)
```
"""
function JuMPCollocation end

"""
    InfiniteOptCollocation(solver, derivative_method = ...) -> AbstractCollocation

Configure the collocation descriptor used to solve an
[`InfiniteOptDynamicOptProblem`](@ref).

# Arguments

- `solver`: a JuMP optimizer constructor, such as `Ipopt.Optimizer`.
- `derivative_method`: an `InfiniteOpt.AbstractDerivativeMethod` used to discretize the
  independent variable. Defaults to backward finite differences.

# Returns

- `AbstractCollocation`: a descriptor accepted by `solve` for an
  `InfiniteOptDynamicOptProblem`.

# Examples

```julia
using ModelingToolkitBase, InfiniteOpt, Ipopt

InfiniteOptCollocation(Ipopt.Optimizer)
```
"""
function InfiniteOptCollocation end

"""
    CasADiCollocation(solver, tableau = constructDefault()) -> AbstractCollocation

Configure the collocation descriptor used to solve a [`CasADiDynamicOptProblem`](@ref).

# Arguments

- `solver`: the name of a CasADi solver plugin, supplied as a `String` or `Symbol`, such
  as `"ipopt"`.
- `tableau`: an ODE Runge-Kutta tableau used to transcribe the dynamics. Defaults to
  the built-in fifth-order Radau IIA tableau.

# Returns

- `AbstractCollocation`: a descriptor accepted by `solve` for a `CasADiDynamicOptProblem`.

# Examples

```julia
using ModelingToolkitBase, CasADi

CasADiCollocation("ipopt")
```
"""
function CasADiCollocation end

"""
    PyomoCollocation(solver, derivative_method = LagrangeRadau(5)) -> AbstractCollocation

Configure the collocation descriptor used to solve a [`PyomoDynamicOptProblem`](@ref).

# Arguments

- `solver`: the name of a Pyomo solver plugin, supplied as a `String` or `Symbol`, such
  as `"ipopt"`.
- `derivative_method`: a `Pyomo.DiscretizationMethod` used to transcribe the dynamics.
  Defaults to `LagrangeRadau(5)`.

# Returns

- `AbstractCollocation`: a descriptor accepted by `solve` for a `PyomoDynamicOptProblem`.

# Threading

When `solver` is `"ipopt"` (or a path to an `ipopt` executable), the solver subprocess
runs with `OMP_NUM_THREADS=1` unless `OMP_NUM_THREADS` is already set. To use more
threads, set it before solving, e.g. `ENV["OMP_NUM_THREADS"] = "4"`.

# Examples

```julia
using ModelingToolkitBase, Pyomo

PyomoCollocation("ipopt", Pyomo.LagrangeRadau(3))
```
"""
function PyomoCollocation end

function warn_overdetermined(sys, op, verbosity::MTKVerbosity)
    cstrs = constraints(sys)
    init_conds = filter(x -> value(x) ∈ Set(unknowns(sys)), [k for (k, v) in op])
    if !isempty(cstrs) && length(cstrs) + length(init_conds) > length(unknowns(sys))
        @SciMLMessage(verbosity, :overdetermined_constraints) do
            "The control problem is overdetermined. The total number of conditions (# constraints + # fixed initial values given by op) exceeds the total number of states. The solvers will default to doing a nonlinear least-squares optimization."
        end
    end
    return nothing
end

"""
Default ODE Tableau: RadauIIA5
"""
function constructDefault(T::Type = Float64)
    sq6 = sqrt(6)
    A = [
        11 // 45 - 7sq6 / 360 37 // 225 - 169sq6 / 1800 -2 // 225 + sq6 / 75
        37 // 225 + 169sq6 / 1800 11 // 45 + 7sq6 / 360 -2 // 225 - sq6 / 75
        4 // 9 - sq6 / 36 4 // 9 + sq6 / 36 1 // 9
    ]
    c = [2 // 5 - sq6 / 10; 2 / 5 + sq6 / 10; 1]
    α = [4 // 9 - sq6 / 36; 4 // 9 + sq6 / 36; 1 // 9]
    A = map(T, A)
    α = map(T, α)
    c = map(T, c)

    return DiffEqBase.ImplicitRKTableau(A, c, α, 5)
end

is_explicit(tableau) = tableau isa DiffEqBase.ExplicitRKTableau

"""$(function_docstring(ODEInputFunction, true, [:inputfn, :jac, :tgrad, :controljac]))"""
@fallback_iip_specialize function SciMLBase.ODEInputFunction{iip, specialize}(
        sys::System;
        inputs = default_codegen_inputs(sys),
        disturbance_inputs = disturbances(sys),
        u0 = nothing, tgrad = false,
        jac = false, controljac = false,
        p = nothing, t = nothing,
        eval_expression = false,
        sparse = false, simplify = false,
        eval_module = @__MODULE__,
        steady_state = false,
        checkbounds = false,
        sparsity = false,
        analytic = nothing,
        initialization_data = nothing,
        optimize = nothing,
        compiler_options::CompilerOptions = CompilerOptions(), kwargs...
    ) where {iip, specialize}
    # `ODEInputFunction` doesn't expose `expression`/`check_compatibility` as user-facing
    # keywords (it always builds an `Expr` internally and never checks compatibility), so
    # `SciMLFunctionOptions` is built with `expression = Val{true}` fixed rather than
    # threading a user-provided value through.
    opts = SciMLFunctionOptions(;
        u0, p, t, jac, tgrad, sparse, sparsity, analytic, simplify, initialization_data,
        expression = Val{true}, compiler_options, checkbounds, optimize, kwargs...,
    )
    return ODEInputFunction{iip, specialize}(
        sys, opts; inputs, disturbance_inputs, controljac, steady_state, eval_expression,
        eval_module
    )
end

"""
    SciMLBase.ODEInputFunction{iip, specialize}(sys::System, opts::SciMLFunctionOptions; kwargs...)

Public entry point that builds an `ODEInputFunction` directly from a pre-assembled
`SciMLFunctionOptions`, bypassing the `kwargs...` wrapper above.
"""
function SciMLBase.ODEInputFunction{iip, specialize}(
        sys::System, opts::SciMLFunctionOptions;
        inputs = default_codegen_inputs(sys), disturbance_inputs = disturbances(sys),
        controljac::Bool = false, steady_state::Bool = false,
        eval_expression::Bool = false, eval_module::Module = @__MODULE__
    ) where {iip, specialize}
    (; u0, p, jac, tgrad, sparse, sparsity, analytic, simplify, initialization_data) = opts
    checkbounds = opts.codegen.codegen.checkbounds

    f, _, _, io_sys = generate_control_function(
        sys, inputs, disturbance_inputs; eval_module
    )
    f = f[1]
    codegen_opts = opts.codegen

    # `jac`, `tgrad` and `controljac` must take the same `(x, u, p, t)` arguments as `f`,
    # so they are built from `io_sys` with the caller's `inputs` as the input argument.
    function build_deriv(exprs; wrap_code = (identity, identity))
        return generate_input_derivative_function(
            io_sys, exprs, inputs, disturbance_inputs, codegen_opts.codegen;
            eval_expression, eval_module, wrap_code
        )
    end

    # The input argument keeps the caller's grouping and order, while `tgrad` and the
    # columns of `controljac` use this scalar basis.
    input_basis = scalarized_vars(vec(unwrap_vars(inputs)))
    if tgrad
        _tgrad = build_deriv(
            calculate_input_tgrad(io_sys, input_basis, disturbance_inputs; simplify)
        )
    else
        _tgrad = nothing
    end

    if jac
        wrap_code = sparse && checkbounds ? assert_jac_length_header(io_sys) :
            (identity, identity)
        _jac = build_deriv(calculate_jacobian(io_sys; simplify, sparse); wrap_code)
    else
        _jac = nothing
    end

    # The sparse prototype is taken from the same matrix the callback is generated from,
    # so the buffer has exactly the shape and pattern the callback writes.
    cjac = nothing
    if controljac || sparse
        rhs = [eq.rhs for eq in full_equations(io_sys)]
        cjac = sparse ? sparsejacobian(rhs, input_basis; simplify) :
            jacobian(rhs, input_basis; simplify)
    end
    _cjac = controljac ? build_deriv(cjac) : nothing

    M = calculate_massmatrix(sys)
    _M = concrete_massmatrix(M; sparse, u0)

    observedfun = ObservedFunctionCache(
        sys; steady_state, eval_expression, eval_module, checkbounds
    )

    _W_sparsity = W_sparsity(sys)
    W_prototype = calculate_W_prototype(_W_sparsity; u0, sparse)
    if sparse
        uElType = u0 === nothing ? Float64 : eltype(u0)
        controljac_prototype = similar(cjac, uElType)
    else
        controljac_prototype = nothing
    end

    return ODEInputFunction{iip, specialize}(
        f;
        sys = sys,
        jac = _jac,
        controljac = _cjac,
        tgrad = _tgrad,
        mass_matrix = _M,
        jac_prototype = W_prototype,
        controljac_prototype = controljac_prototype,
        observed = observedfun,
        sparsity = sparsity ? _W_sparsity : nothing,
        analytic = analytic,
        initialization_data
    )
end

"""
    $(TYPEDSIGNATURES)

Calculate `∂f/∂t` of the equations of `sys` for `ODEInputFunction`: the unknowns and the
scalar `inputs` are held fixed, and unknown `disturbance_inputs` are zero, as they are in `f`.
"""
function calculate_input_tgrad(sys::System, inputs, disturbance_inputs; simplify = false)
    check_symbolic_ad_allowed(sys)
    # Scalarize first, so that reductions such as `sum(u)` refer to the scalar elements
    # `u[1], u[2], ...` and are held fixed together with them below.
    rhs = SymbolicT[unwrap(Symbolics.scalarize(eq.rhs)) for eq in full_equations(sys)]
    if disturbance_inputs !== nothing && !isempty(disturbance_inputs)
        zero_dists = Dict(unwrap_vars(disturbance_inputs) .=> 0)
        rhs = [substitute(r, zero_dists) for r in rhs]
    end
    # Swap each unknown and input for a fresh constant, so that only the explicit `t` is
    # differentiated. Other calls, such as callable parameters, are left untouched.
    held = SymbolicT[flat_unknowns(sys); unwrap_vars(inputs)]
    consts = SymbolicT[
        SSym(gensym(:held); type = symtype(v), shape = SU.shape(v)) for v in held
    ]
    # Build each substitution map once and reuse it for every equation.
    to_consts = Dict(zip(held, consts))
    from_consts = Dict(zip(consts, held))
    rhs = [substitute(r, to_consts) for r in rhs]
    iv = get_iv(sys)
    tgrad = [expand_derivatives(Differential(iv)(r), simplify) for r in rhs]
    return Num.([substitute(g, from_consts) for g in tgrad])
end

"""
    $(TYPEDSIGNATURES)

Build a function of `exprs` with the same arguments as the `f` returned by
[`generate_control_function`](@ref): `(x, u, p..., t)` out-of-place and
`(out, x, u, p..., t)` in-place, where `u` holds `inputs` as given (a whole array is one
grouped entry). Unknown `disturbance_inputs` are set to zero, as they are in `f`.
"""
function generate_input_derivative_function(
        sys::System, exprs, inputs, disturbance_inputs,
        codegen::Symbolics.CodegenFunctionOptions;
        eval_expression = false, eval_module = @__MODULE__,
        wrap_code = (identity, identity)
    )
    inputs = vec(unwrap_vars(inputs))
    dists = disturbance_inputs === nothing ? SymbolicT[] :
        vec(unwrap_vars(disturbance_inputs))
    excluded = Set{SymbolicT}([inputs; dists])
    for v in [inputs; dists]
        arr, isarr = split_indexed_var(v)
        isarr && push!(excluded, arr)
    end
    ps = setdiff(parameters(sys; initial_parameters = true), excluded)
    p = reorder_parameters(sys, ps)
    if !isempty(dists)
        zero_dists = Dict(dists .=> 0)
        if exprs isa SparseArrays.SparseMatrixCSC
            # Substitute into a copy's stored values only. Every stored position is kept,
            # even when its entry becomes zero, because the in-place callback writes the
            # stored values in the pattern of the prototype.
            exprs = copy(exprs)
            stored = SparseArrays.nonzeros(exprs)
            stored .= substitute.(stored, Ref(zero_dists))
        else
            exprs = map(v -> substitute(v, zero_dists), exprs)
        end
    end
    args = (unknowns(sys), map(value, inputs), p..., get_iv(sys))
    res = build_function_wrapper(
        sys, exprs, collect(Any, args), BuildFunctionWrapperOptions(;
            u_arg = 1, p_start = 3, p_end = length(p) + 2,
            codegen_function_options = setproperties(codegen, (; wrap_code))
        )
    )
    res = eval_or_rgf.(res; eval_expression, eval_module)
    return GeneratedFunctionWrapper{
        (3, length(args) - length(p) + 1, is_split(sys)),
    }(res...)
end

# returns the JuMP timespan, the number of steps, and whether it is a free time problem.
function process_tspan(tspan, dt, steps, verbosity::MTKVerbosity = DEFAULT_MTK_VERBOSE)
    is_free_time = false
    symbolic_type(tspan[1]) !== NotSymbolic() &&
        error("Free initial time problems are not currently supported by the collocation solvers.")

    if isnothing(dt) && isnothing(steps)
        error("Must provide either the dt or the number of intervals to the collocation solvers (JuMP, InfiniteOpt, CasADi).")
    elseif symbolic_type(tspan[1]) === ScalarSymbolic() ||
            symbolic_type(tspan[2]) === ScalarSymbolic()
        isnothing(steps) &&
            error("Free final time problems require specifying the number of steps using the keyword arg `steps`, rather than dt.")
        isnothing(dt) || @SciMLMessage(
            "Specified dt for free final time problem. This will be ignored; dt will be determined by the number of timesteps.",
            verbosity, :dynamic_opt_time_grid
        )

        return (0, 1), steps, true
    else
        isnothing(steps) || @SciMLMessage(
            "Specified number of steps for problem with concrete tspan. This will be ignored; number of steps will be determined by dt.",
            verbosity, :dynamic_opt_time_grid
        )

        return tspan, length(tspan[1]:dt:tspan[2]), false
    end
end

function get_discrete_time_evaluations(expr)
    vars = Symbolics.get_variables(expr)

    # Group by base variable
    result = Dict()

    for v in vars
        if iscall(v)
            args = arguments(v)
            if length(args) == 1 && args[1] isa Number
                base_var = operation(v)
                time_point = args[1]

                if !haskey(result, base_var)
                    result[base_var] = Float64[]
                end
                push!(result[base_var], time_point)
            end
        end
    end

    # Sort and unique the time points
    for (var, times) in result
        result[var] = sort!(unique!(times))
    end

    return result
end

function check_collocation_time_mismatch(sys, expected_tsteps, tsteps)
    return if collect(expected_tsteps) ≠ tsteps
        eval_times = get_discrete_time_evaluations(cost(sys))
        for (var, ts) in eval_times
            tdiff = setdiff(ts, expected_tsteps)
            @info tdiff
            if !isempty(tdiff)
                error(
                    "$var is evaluated inside the cost function at $(length(tdiff)) points " *
                        "that are not in the $(length(expected_tsteps)) collocation points. " *
                        "Cost evaluation points must align with the collocation grid. " *
                        "Adjust the dt to match the time points used in the cost function."
                )
            end
        end
        if length(expected_tsteps) ≠ length(tsteps)
            error("Found extra $(abs(length(expected_tsteps) - length(tsteps))) collocation points.")
        elseif maximum(abs.(expected_tsteps .- tsteps)) > 1.0e-10
            error("The collocation points differ from the expected ones by more than 1e-10.")
        end
    end
end

##########################
### MODEL CONSTRUCTION ###
##########################

# Collect the arity (number of call arguments) of every callable parameter that
# appears in `expr`, e.g. `curvature(s)` or `forcing(t)`. Keyed by the bare
# callable-parameter symbol (`default_toterm`ed to match `pmap` keys).
function _collect_called_param_arities!(arities, expr)
    expr = value(expr)
    iscall(expr) || return arities
    if iscalledparameter(expr)
        arities[default_toterm(getcalledparameter(expr))] = length(arguments(expr))
    end
    for arg in arguments(expr)
        _collect_called_param_arities!(arities, arg)
    end
    return arities
end

function callable_parameter_arities(sys)
    arities = Dict{Any, Int}()
    for eq in equations(sys)
        _collect_called_param_arities!(arities, eq.lhs)
        _collect_called_param_arities!(arities, eq.rhs)
    end
    for eq in observed(unhack_system(sys))
        _collect_called_param_arities!(arities, eq.rhs)
    end
    cons = get_constraints(sys)
    if cons !== nothing
        for c in cons
            _collect_called_param_arities!(arities, c.lhs)
            _collect_called_param_arities!(arities, c.rhs)
        end
    end
    for cost in get_costs(sys)
        _collect_called_param_arities!(arities, cost)
    end
    return arities
end

function process_DynamicOptProblem(
        prob_type::Type{<:SciMLBase.AbstractDynamicOptProblem}, model_type, sys::System, op, tspan;
        dt = nothing,
        steps = nothing,
        tune_parameters = false,
        guesses = Dict(), initial_trajectory = Dict(),
        nominal_values = Dict(),
        bounds = Dict(), observed_bounds_method = :auto,
        eval_expression = false, eval_module = @__MODULE__,
        kwargs...
    )
    verbosity = _problem_verbosity(kwargs)
    warn_overdetermined(sys, op, verbosity)
    ctrls = inputs(sys)
    states = unknowns(sys)
    tunable_params = tune_parameters ? tunable_parameters(sys) : []

    stidxmap = Dict([v => i for (i, v) in enumerate(states)])
    op = Dict([default_toterm(value(k)) => v for (k, v) in op])
    initial_trajectory = Dict([default_toterm(value(k)) => v for (k, v) in initial_trajectory])
    nominal_values = Dict([default_toterm(value(k)) => v for (k, v) in nominal_values])
    bounds = Dict([default_toterm(value(k)) => v for (k, v) in bounds])
    u0_idxs = has_alg_eqs(sys) ? collect(1:length(states)) :
        [stidxmap[default_toterm(k)] for (k, v) in op if haskey(stidxmap, k)]

    _op = has_alg_eqs(sys) ? op : merge(Dict(op), Dict(guesses))
    f, u0,
        p = process_SciMLProblem(
        ODEInputFunction, sys, _op;
        t = tspan !== nothing ? tspan[1] : tspan, eval_expression, eval_module, kwargs...
    )
    model_tspan, steps, is_free_t = process_tspan(tspan, dt, steps, verbosity)

    # Build pmap for symbolic substitution in costs/constraints/bounds
    all_parameters = default_toterm.(parameters(sys))
    # Extract all parameter values from processed p (which has defaults filled in)
    getter = SymbolicIndexingInterface.getp(sys, all_parameters)
    pmap = AnyDict(all_parameters .=> getter(p))

    # Filter out tunable parameters - they should remain symbolic
    tunable_set = Set(default_toterm.(tunable_params))
    pmap = filter(kvp -> first(kvp) ∉ tunable_set, pmap)

    # Resolve parameter bindings so observed equations and constraints
    # referencing pre-binding names can be fully substituted.
    for (k, v) in bindings(sys)
        v === COMMON_MISSING && continue
        haskey(pmap, v) && !haskey(pmap, k) && (pmap[k] = pmap[v])
    end

    c0 = value.([pmap[c] for c in ctrls])
    p0, _ = SciMLStructures.canonicalize(SciMLStructures.Tunable(), p)

    tsteps = LinRange(model_tspan[1], model_tspan[2], steps)
    model = generate_internal_model(model_type)
    generate_time_variable!(model, model_tspan, tsteps)
    U = generate_state_variable!(model, u0, length(states), tsteps)
    # Apply start trajectories, compiling the symbolic expressions to callables
    for (var, traj) in initial_trajectory
        idx = get(stidxmap, var, nothing)
        idx === nothing && continue
        set_initial_trajectory!(model, U, idx, build_trajectory_function(sys, var, traj, p; eval_expression, eval_module))
    end
    V = generate_input_variable!(model, c0, length(ctrls), tsteps)
    P = generate_tunable_params!(model, p0, length(tunable_params))
    # Add the symbolic representation of the tunable parameters to the map
    # The order of the Tunable section is given by the tunable_parameters(sys)
    # Some backends need symbolic accessors instead of raw variables
    P_syms = [get_param_for_pmap(model, P, i) for i in eachindex(tunable_params)]
    P_backend = needs_individual_tunables(model) ? P_syms : P

    final_t_ic = get(pmap, tspan[2], tspan[2])
    @assert symbolic_type(final_t_ic) isa NotSymbolic "The initial condition for the final time could not be determined from $final_t_ic."
    tₛ = generate_timescale!(model, final_t_ic, is_free_t)
    fullmodel = model_type(model, U, V, P_backend, tₛ, is_free_t, tsteps)

    merge!(pmap, Dict(tunable_params .=> P_syms))

    # Register callable parameters and update MTKParameters for numerical tracing (e.g. JuMP).
    # Any parameter called in the equations (`curvature(s)`, `forcing(t)`, ...) must become a
    # solver operator so the backend can trace it symbolically; this covers both `FunctionWrapper`
    # values and bare callables (e.g. a `DataInterpolations` object stored unwrapped).
    arities = callable_parameter_arities(sys)
    new_nonnumeric = Tuple(convert(Vector{Any}, copy(v)) for v in p.nonnumeric)
    p = MTKParameters(p.tunable, p.initials, p.discrete, p.constant, new_nonnumeric, p.caches)
    for (sym, val) in pmap
        # Prefer the arity recorded from the call site; fall back to a `FunctionWrapper`'s own
        # argument-tuple type. A parameter that is never called is left untouched.
        dim = get(arities, sym) do
            val isa FunctionWrapper ? fieldcount(typeof(val).parameters[2]) : nothing
        end
        dim === nothing && continue
        reg_op = register_operator!(fullmodel, dim, val, nameof(sym))
        pmap[sym] = reg_op
        setp(sys, sym)(p, reg_op)
    end
    narrow_nn = Tuple(map(identity, v) for v in p.nonnumeric)
    @reset p.nonnumeric = narrow_nn

    set_variable_bounds!(fullmodel, sys, pmap, tspan, tunable_params, bounds)
    add_observed_bounds!(
        fullmodel, sys, pmap, tspan, tunable_params, bounds, observed_bounds_method,
        nominal_values
    )
    add_cost_function!(fullmodel, sys, tspan, pmap)
    add_user_constraints!(fullmodel, sys, tspan, pmap)
    add_initial_constraints!(fullmodel, u0, u0_idxs, model_tspan[1])

    prob = prob_type(f, u0, tspan, p, fullmodel; _solver_kwargs(prob_type, kwargs)...)
    return prob, pmap, nominal_values
end

"""
    build_trajectory_function(sys, var, traj, p; eval_expression = false, eval_module = @__MODULE__)

Compile an `initial_trajectory` entry for `var` into a callable of the independent
variable of `sys`, closing over the parameter object `p`.

`traj` is a symbolic expression in the independent variable and parameters; observed
variables and parameter bindings it references are inlined symbolically, and parameter
values are read from `p` when the trajectory is evaluated. A constant is a valid
trajectory; callables are not supported and raise an `ArgumentError`.

The result is a `Function`, which is what backends such as InfiniteOpt require of
`JuMP.set_start_value`.
"""
function build_trajectory_function(
        sys, var, traj, p; eval_expression = false, eval_module = @__MODULE__
    )
    if symbolic_type(traj) === NotSymbolic()
        # A guess that does not vary in time is still a valid trajectory.
        traj isa Number && return Returns(traj)
        throw(
            ArgumentError(
                "Only symbolic trajectories are supported for `initial_trajectory`, " *
                    "got a $(nameof(typeof(traj))) for $var."
            )
        )
    end

    iv = get_iv(sys)
    expr = get_ir_info(sys).obs_subber(unwrap(traj))

    unresolved = filter(
        v -> !isequal(v, unwrap(iv)) && !is_parameter(sys, v),
        Symbolics.get_variables(expr)
    )
    isempty(unresolved) || throw(
        ArgumentError(
            "The `initial_trajectory` for $var may only depend on the independent " *
                "variable $iv and on parameters, but after inlining observed variables " *
                "and parameter bindings it also depends on $(join(unresolved, ", "))."
        )
    )

    opts = GeneratedFunctionOptions(; expression = Val{false}, eval_expression, eval_module)
    rgf = generate_trajectory(sys, expr, opts)

    return Base.Fix1(rgf, p)
end

# Set the start values of state `idx` from a trajectory callable.
# Backends without a method for their model type do not support this.
function set_initial_trajectory!(model, U, idx, traj)
    throw(ArgumentError("The `initial_trajectory` keyword argument is not supported by the $(nameof(typeof(model))) backend."))
end
function register_operator! end
function generate_time_variable! end
function generate_internal_model end
function generate_state_variable! end
function generate_input_variable! end
function generate_tunable_params! end
function generate_timescale! end
function add_initial_constraints! end
function add_constraint! end
# Default: return P[i] directly. Symbolic backends (like Pyomo) can override this.
get_param_for_pmap(model, P, i) = P isa AbstractArray ? P[i] : P
# Some backends need symbolic accessors instead of raw variables (CasADi in particular)
needs_individual_tunables(model) = false
# Backend representation of the independent variable, used to lower a bare `t` (e.g. inside a
# callable parameter). Backends without an explicit time decision variable return `nothing`.
lowered_time_variable(model) = nothing

function f_wrapper(f, Uₙ, Vₙ, p, P, t)
    if isempty(P)
        # no tunable parameters
        return f(Uₙ, Vₙ, p, t)
    end
    return if SciMLStructures.isscimlstructure(p)
        _, repack, _ = SciMLStructures.canonicalize(SciMLStructures.Tunable(), p)
        p′ = repack(P)
        f(Uₙ, Vₙ, p′, t)
    else
        f(Uₙ, Vₙ, P, t)
    end
end

"""
    extract_variable_bounds(sys, pmap, tf, tunable_params)

Extract and parameter-substitute variable bounds from the system.
Returns `(; state_bounds, input_bounds, param_bounds, tf_bounds, observed_bounds)` where
`state_bounds`, `input_bounds`, `param_bounds` are `Dict{Int, Tuple{Any, Any}}` mapping
variable index to `(lo, hi)`, `tf_bounds` is either `nothing` or a `(lo, hi)` tuple,
and `observed_bounds` is a `Dict{Any, Tuple{Any, Any}}` mapping observed variable symbols
to `(lo, hi)`. Observed bounds are sourced from variable metadata and the `user_bounds` dict
(user bounds take priority). The backend is responsible for lifting observed bounds into
auxiliary bounded decision variables with equality constraints.
"""
function extract_variable_bounds(sys, pmap, tspan, tunable_params, user_bounds = Dict())
    tf = last(tspan)
    state_bounds = _extract_bounds(unknowns(sys), pmap)
    input_bounds = _extract_bounds(inputs(sys), pmap)
    param_bounds = _extract_bounds(tunable_params, pmap)
    # Merge user-provided bounds (override metadata bounds)
    dvs = unknowns(sys)
    dvs_set = Set(default_toterm.(dvs))
    ctrls_set = Set(default_toterm.(inputs(sys)))
    for (var, (lo, hi)) in user_bounds
        idx = findfirst(v -> isequal(v, var), dvs)
        if !isnothing(idx)
            state_bounds[idx] = (lo, hi)
            continue
        end
        idx = findfirst(v -> isequal(v, var), inputs(sys))
        if !isnothing(idx)
            input_bounds[idx] = (lo, hi)
        end
    end
    tf_bounds = if symbolic_type(tf) === ScalarSymbolic() && hasbounds(tf)
        lo, hi = getbounds(tf)
        (
            SymbolicUtils.unwrap_const(unwrap(Symbolics.fixpoint_sub(lo, pmap))),
            SymbolicUtils.unwrap_const(unwrap(Symbolics.fixpoint_sub(hi, pmap))),
        )
    else
        nothing
    end

    # Collect bounds on observed variables: metadata first, user overrides
    observed_bounds = Dict{SymbolicT, Tuple{SymbolicT, SymbolicT}}()
    for eq in observed(unhack_system(sys))
        v = default_toterm(unwrap(eq.lhs))
        if hasbounds(v)
            lo, hi = getbounds(v)
            observed_bounds[v] = (Symbolics.fixpoint_sub(lo, pmap), Symbolics.fixpoint_sub(hi, pmap))
        end
    end
    for (var, (lo, hi)) in user_bounds
        var ∈ dvs_set && continue
        var ∈ ctrls_set && continue
        observed_bounds[var] = (lo, hi)
    end

    return (; state_bounds, input_bounds, param_bounds, tf_bounds, observed_bounds)
end

function _extract_bounds(vars, pmap)
    bounds = Dict{Int, Tuple{Any, Any}}()
    for (i, v) in enumerate(vars)
        if hasbounds(v)
            lo, hi = getbounds(v)
            lo = SymbolicUtils.unwrap_const(unwrap(Symbolics.fixpoint_sub(lo, pmap)))
            hi = SymbolicUtils.unwrap_const(unwrap(Symbolics.fixpoint_sub(hi, pmap)))
            bounds[i] = (lo, hi)
        end
    end
    return bounds
end

function set_variable_bounds! end

"""
    supports_bounds_lifting(model)

Whether `model`'s backend can lift a bounded observed expression into an auxiliary
bounded decision variable. Backends that can should define this to return `true` and
implement [`lift_observed_bound!`](@ref).
"""
supports_bounds_lifting(model) = false

"""
    lift_observed_bound!(model, expr, lo, hi, scale, start)

Introduce an auxiliary decision variable bounded by `[lo, hi]` and tie it to `expr` with
the scaled equality `(expr - aux) / scale == 0`. `start` is the auxiliary variable's start
value. Only called for backends where `supports_bounds_lifting` is `true`.
"""
function lift_observed_bound! end

function resolve_observed_bounds_method(model, method)
    return if method === :auto
        supports_bounds_lifting(model) ? :lift : :constraint
    elseif method === :lift
        supports_bounds_lifting(model) || throw(
            ArgumentError(
                "`observed_bounds_method = :lift` is not supported by the " *
                    "$(nameof(typeof(model))) backend. Use `:constraint`, or `:auto` to " *
                    "pick the best available method per backend."
            )
        )
        :lift
    elseif method === :constraint
        :constraint
    else
        throw(
            ArgumentError(
                "`observed_bounds_method` must be one of `:auto`, `:lift` or " *
                    "`:constraint`, got $(repr(method))."
            )
        )
    end
end

# Pick a start value for the auxiliary variable that at least satisfies its own bounds.
# Defaulting to 0 (the backend default) can sit outside `[lo, hi]`, which starts the
# lifted equality from an infeasible point and defeats the purpose of lifting.
function aux_start_value(lo, hi)
    isfinite(lo) && isfinite(hi) && return (lo + hi) / 2
    # One-sided (or unbounded): keep the backend's natural 0 start when it is
    # feasible — starting exactly on the finite bound is hostile to interior-point
    # methods — and only fall back to the bound itself when 0 is outside.
    lo <= 0 <= hi && return 0.0
    return isfinite(lo) ? lo : hi
end

"""
    add_observed_bounds!(model, sys, pmap, tspan, tunable_params, user_bounds, method)

Enforce bounds declared on observed variables.

`method` selects how:

  - `:lift` introduces an auxiliary bounded decision variable per bounded observed
    expression, tied to it by an equality constraint. Interior-point solvers handle
    variable bounds much better than nonlinear inequalities, but not every backend can
    do this.
  - `:constraint` emits the bounds directly as nonlinear inequality constraints. Works
    on every backend.
  - `:auto` (the default) uses `:lift` where the backend supports it and `:constraint`
    everywhere else.
"""
function add_observed_bounds!(
        model, sys, pmap, tspan, tunable_params, user_bounds, method = :auto,
        nominal_values = Dict()
    )
    (; observed_bounds) = extract_variable_bounds(
        sys, pmap, tspan, tunable_params, user_bounds
    )
    isempty(observed_bounds) && return nothing

    method = resolve_observed_bounds_method(model, method)

    rules = Dict{Any, Any}()
    get_model_vars_substitution_rules!(rules, model, sys, tspan)
    get_observed_substitution_rules!(rules, sys)
    get_param_substitution_rules!(rules, pmap)

    for (var, (lo, hi)) in observed_bounds
        # `observed_bounds` stores its values symbolically: resolve parameter
        # references and unwrap numeric constants so the backends receive plain
        # numbers, as for the state and input bounds.
        lo = value(Symbolics.fixpoint_sub(lo, pmap))
        hi = value(Symbolics.fixpoint_sub(hi, pmap))
        if method === :lift
            expr = fixpoint_sub(var, rules; fold = Val(true), filterer = Returns(true))
            # A user-supplied nominal value overrides the metadata, mirroring the
            # residual scaling of the dynamics constraints.
            scale = get(nominal_values, var, getnominal(var))
            lift_observed_bound!(model, expr, lo, hi, scale, aux_start_value(lo, hi))
        else
            cons = Any[]
            isfinite(lo) && push!(cons, var ≳ lo)
            isfinite(hi) && push!(cons, var ≲ hi)
            cons = fixpoint_sub(cons, rules; fold = Val(true), filterer = Returns(true))
            for c in cons
                add_constraint!(model, c)
            end
        end
    end
    return nothing
end

is_free_final(model) = model.is_free_final

function add_cost_function!(model, sys, tspan, pmap)
    jcosts = cost(sys)
    if SU._iszero(jcosts)
        set_objective!(model, 0)
        return
    end

    # First resolve observed variables so that EvalAt evaluations like
    # obs_var(1.0) or obs_var(tf) are expanded before model-var rules.
    # Parameter rules are intentionally excluded: they would fold initial
    # guesses (e.g. u(t) => 0.0) into the cost instead of letting
    # model-var rules map them to solver variables (e.g. V[1](t)).
    obs_rules = Dict{Any, Any}()
    get_observed_substitution_rules!(obs_rules, sys; tspan)
    jcosts = fixpoint_sub(jcosts, obs_rules; fold = Val(true), filterer = Returns(true))

    rules = Dict{Any, Any}()
    get_model_vars_substitution_rules!(rules, model, sys, tspan)
    get_param_substitution_rules!(rules, pmap)
    get_integral_substitution_rules!(rules, model, jcosts, tspan)
    jcosts = substitute(jcosts, rules; fold = Val(true), filterer = Returns(true))
    return set_objective!(model, value(jcosts))
end

function get_integral_substitution_rules!(rules::Dict{Any, Any}, model, expr, tspan)
    for int in collect_applied_operators(expr, Symbolics.Integral)
        op = operation(int)
        arg = only(arguments(value(int)))
        lo, hi = value.((op.domain.domain.left, op.domain.domain.right))
        lo, hi = process_integral_bounds(model, (lo, hi), tspan)
        arg = substitute(arg, rules; fold = Val(true), filterer = Returns(true))
        rules[int] = lowered_integral(model, arg, lo, hi)
    end
    return
end

function process_integral_bounds(model, integral_span, tspan)
    return if is_free_final(model) && isequal(integral_span, tspan)
        integral_span = (0, 1)
    elseif is_free_final(model)
        error("Free final time problems cannot handle partial timespans.")
    else
        (lo, hi) = integral_span
        (lo < tspan[1] || hi > tspan[2]) &&
            error("Integral bounds are beyond the timespan.")
        integral_span
    end
end

function get_model_vars_substitution_rules!(rules::Dict{Any, Any}, model, sys, tspan)
    x_ops = [operation(unwrap(st)) for st in unknowns(sys)]
    c_ops = [operation(unwrap(ct)) for ct in inputs(sys)]
    t = get_iv(sys)
    merge!(rules, whole_t_map(model, t, x_ops, c_ops))
    (ti, tf) = tspan
    if symbolic_type(tf) === ScalarSymbolic()
        _tf = model.tₛ + ti
        merge!(rules, free_t_map(model, tf, x_ops, c_ops))
        rules[tf] = _tf
    end
    merge!(rules, fixed_t_map(model, x_ops, c_ops))
    # Lower a bare independent variable (e.g. inside `forcing(t)`) onto the backend's time
    # variable. State/input calls `x(t)` are replaced as whole subtrees before the traversal
    # reaches their inner `t`, so this rule only fires on genuinely-bare occurrences.
    tvar = lowered_time_variable(model)
    tvar === nothing || (rules[unwrap(t)] = tvar)
    return nothing
end

function get_observed_substitution_rules!(rules::Dict{Any, Any}, sys; tspan = nothing)
    # add the substitution rules for the observed variables
    subs = get_substitutions(sys)
    merge!(rules, subs)
    # Also add operator-level rules so that concrete time evaluations
    # like obs_var(1.0) from EvalAt are substituted correctly.
    # The operator lambda handles numeric time points (combine_fold can call it
    # when all args are Const). For symbolic time points like tf, we add
    # explicit rules since combine_fold won't call the lambda with symbolic args.
    iv = get_iv(sys)
    for (lhs, rhs) in subs
        op = operation(unwrap(lhs))
        haskey(rules, op) && continue
        # filterer = Returns(true) is needed to recurse inside the (t) arguments
        # of the observed expression;
        # e.g. for obs_val = a*x(t) and a cost that has obs_val(1.0), we want to get a*x(1.0)
        rules[op] = t -> substitute(rhs, Dict(iv => t); filterer = Returns(true))
        # Add explicit rules for symbolic tspan endpoints (e.g. obs_val(tf))
        if tspan !== nothing
            for ti in tspan
                symbolic_type(ti) === ScalarSymbolic() || continue
                evaluated = substitute(rhs, Dict(iv => value(ti)); filterer = Returns(true))
                rules[op(value(ti))] = evaluated
            end
        end
    end
    return nothing
end

"""Mappings for variables that depend on the final time parameter, x(tf)."""
function free_t_map(m, tf, x_ops, c_ops)
    return Dict(
        [
            [x(tf) => lowered_var(m, :U, i, 1) for (i, x) in enumerate(x_ops)];
            [c(tf) => lowered_var(m, :V, i, 1) for (i, c) in enumerate(c_ops)]
        ]
    )
end

"""Mappings for variables that cover the whole timespan, x(t)."""
function whole_t_map(m, t, x_ops, c_ops)
    return Dict(
        [
            [v(t) => lowered_var(m, :U, i, t) for (i, v) in enumerate(x_ops)];
            [v(t) => lowered_var(m, :V, i, t) for (i, v) in enumerate(c_ops)]
        ]
    )
end

"""Mappings for variables that cover the whole timespan, x(t)."""
function fixed_t_map(m, x_ops, c_ops)
    return Dict(
        [
            [v => (t -> lowered_var(m, :U, i, t)) for (i, v) in enumerate(x_ops)];
            [v => (t -> lowered_var(m, :V, i, t)) for (i, v) in enumerate(c_ops)]
        ]
    )
end

function process_integral_bounds end
function lowered_integral end
function lowered_derivative end
function lowered_var end
function fixed_t_map end

function add_user_constraints!(model, sys, tspan, pmap)
    jconstraints = get_constraints(sys)
    (isnothing(jconstraints) || isempty(jconstraints)) && return nothing
    cons_dvs,
        cons_ps = process_constraint_system(
        jconstraints, Set(unknowns(sys)), parameters(sys), get_iv(sys); validate = false
    )

    is_free_final(model) && check_constraint_vars(cons_dvs)

    # First resolve observed variables so that EvalAt evaluations
    # are expanded before model-var rules are applied.
    obs_rules = Dict{Any, Any}()
    get_observed_substitution_rules!(obs_rules, sys; tspan)
    jconstraints = fixpoint_sub(jconstraints, obs_rules; fold = Val(true), filterer = Returns(true))

    rules = Dict{Any, Any}()
    get_toterm_substitution_rules!(rules, cons_dvs)
    get_model_vars_substitution_rules!(rules, model, sys, tspan)
    get_param_substitution_rules!(rules, pmap)
    # `fixpoint_sub` to recursively substitute into `toterm` rules
    jconstraints = fixpoint_sub(jconstraints, rules; fold = Val(true), filterer = Returns(true))

    for c in jconstraints
        add_constraint!(model, c)
    end
    return
end

function add_equational_constraints!(model, sys, pmap, tspan, nominal_values = Dict())
    rules = Dict{Any, Any}()
    get_observed_substitution_rules!(rules, sys)
    get_model_vars_substitution_rules!(rules, model, sys, tspan)
    get_param_substitution_rules!(rules, pmap)
    get_differential_substitution_rules!(rules, model, sys)
    dvs = unknowns(sys)
    diff_eqs = fixpoint_sub(diff_equations(sys), rules; fold = Val(true), filterer = Returns(true))
    for (i, eq) in enumerate(diff_eqs)
        # User-provided nominal values override the variable's nominal metadata.
        # Scale the entire residual, not each side independently.
        # (∂x - tₛ*f(x)) / scale == 0 prevents degenerate tₛ → 0 solutions.
        s = get(nominal_values, dvs[i], getnominal(dvs[i]))
        add_constraint!(model, (unwrap_const(eq.lhs) - unwrap_const(eq.rhs) * model.tₛ) / s ~ 0)
    end

    alg_eqs = fixpoint_sub(alg_equations(sys), rules; fold = Val(true), filterer = Returns(true))
    for eq in alg_eqs
        add_constraint!(model, eq.lhs ~ eq.rhs)
    end
    return
end

function set_objective! end
objective_value(sol::DynamicOptSolution) = objective_value(sol.model)

function get_differential_substitution_rules!(rules::Dict{Any, Any}, model, sys)
    t = get_iv(sys)
    D = Differential(t)
    diffsubmap = Dict(
        [
            D(unk) => lowered_derivative(model, i)
                for (i, unk) in enumerate(unknowns(sys))
        ]
    )
    merge!(rules, diffsubmap)
    return nothing
end

function get_toterm_substitution_rules!(rules::Dict{Any, Any}, vars)
    for u in vars
        ttu = default_toterm(unwrap(u))
        isequal(u, ttu) || (rules[u] = ttu)
    end
    return
end

function get_param_substitution_rules!(rules::Dict{Any, Any}, pmap)
    return left_merge!(rules, pmap)
end

function check_constraint_vars(vars)
    for u in vars
        x = operation(u)
        t = only(arguments(u))
        if (symbolic_type(t) === NotSymbolic())
            error("Provided specific time constraint in a free final time problem. This is not supported by the collocation solvers at the moment. The offending variable is $u. Specific-time user constraints can only be specified at the end of the timespan.")
        end
    end
    return
end

########################
### SOLVER UTILITIES ###
########################
"""
Add the solve constraints, set the solver (Ipopt, e.g.) and solver options, optimize the model.
"""
function prepare_and_optimize! end
function get_t_values end
function get_U_values end
function get_V_values end
function get_P_values end
function successful_solve end

"""
    solve(prob::AbstractDynamicOptProblem, solver::AbstractCollocation; verbose = false, kwargs...)

- kwargs are used for other options. For example, the `plugin_options` and `solver_options` will propagated to the Opti object in CasADi.
"""
function CommonSolve.solve(
        prob::SciMLBase.AbstractDynamicOptProblem,
        solver::AbstractCollocation; verbose = false, kwargs...
    )
    solved_model = prepare_and_optimize!(prob, solver; verbose, kwargs...)

    ts = get_t_values(solved_model)
    Us = get_U_values(solved_model)
    Vs = get_V_values(solved_model)
    Ps = get_P_values(solved_model)
    is_free_final(prob.wrapped_model) && (ts .+ prob.tspan[1])

    # update the parameters with the ones in the solved_model
    if !isempty(Ps)
        new_p = SciMLStructures.replace(SciMLStructures.Tunable(), prob.p, Ps)
        new_prob = remake(prob, p = new_p)
    else
        new_prob = prob
    end
    ode_sol = SciMLBase.build_solution(new_prob, solver, ts, Us)
    input_sol = isnothing(Vs) ? nothing : SciMLBase.build_solution(new_prob, solver, ts, Vs)

    if !successful_solve(solved_model)
        ode_sol = SciMLBase.solution_new_retcode(
            ode_sol, SciMLBase.ReturnCode.ConvergenceFailure
        )
        !isnothing(input_sol) && (
            input_sol = SciMLBase.solution_new_retcode(
                input_sol, SciMLBase.ReturnCode.ConvergenceFailure
            )
        )
    end
    return DynamicOptSolution(solved_model, ode_sol, input_sol)
end
