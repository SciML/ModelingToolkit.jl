"""
    LinearizationOpPoint(sol, t; op = Dict()) -> LinearizationOpPoint

Wrap an `ODESolution` and one or more time points as an operating point for
[`linearize`](@ref). The operating point contains the values of differential state variables
and parameters in `sol` at `t`; initialization determines any algebraic variables. A discrete
parameter takes the last value saved at or before `t` in the order of integration, if the
solution stores the history of its parameters; otherwise, and for a parameter of which no value
is saved (`save_discretes = false`), the parameter values held by the solution are used. If the
saved history of a discrete parameter begins after `t`, e.g., before the first tick of a clock
with a phase, or if `save_idxs` omits it, `op` must supply its value. If an event occurs at
`t`, the differential state variables, the discrete parameters and the symbolic values in `op`
take their values after the event, in the order of integration. The solution must then contain
the values after the event, which callbacks save by default (`save_positions`).

When `t` is an `AbstractVector`, [`linearize`](@ref) calls [`linearization_function`](@ref)
once and evaluates the linearization at each time point, returning vectors of matrices and
extras.

# Arguments

- `sol::SciMLBase.AbstractODESolution`: Solution supplying state and parameter values.
- `t`: A time point or vector of time points at which to evaluate `sol`.

# Keywords

- `op::AbstractDict = Dict()`: Additional operating-point values that override values from
  `sol`. Values may be numbers, symbolic expressions or arrays of these; symbolic expressions
  refer to the model of `sol` and are evaluated from the values of `sol` at each time point,
  which the other entries of `op` do not change. Signals disconnected by `loop_openings` are held at the values they
  have in the loop-closed solution unless `op` specifies them, e.g.,
  `Dict(opened_signal => 0.0)` holds an opened signal at zero.

# Returns

- `LinearizationOpPoint`: An operating-point specification accepted by `linearize`.

# Examples

```julia
op = LinearizationOpPoint(sol, [0.0, 1.0]; op = Dict(opened_signal => 0.0))
matrices, simplified_sys, extras = linearize(sys, inputs, outputs; op)
```

# Fields

$(TYPEDFIELDS)
"""
struct LinearizationOpPoint{S <: SciMLBase.AbstractODESolution, T, D <: AbstractDict}
    """
    The solution to extract operating point values from.
    """
    sol::S
    """
    The time point (or vector of time points) at which to evaluate the solution.
    """
    t::T
    """
    Additional operating-point values merged into the solution-derived operating point at
    each time point (takes precedence over solution-derived values).
    """
    op::D
end

function LinearizationOpPoint(sol::SciMLBase.AbstractODESolution, t; op = Dict{SymbolicT, SymbolicT}())
    return LinearizationOpPoint(sol, t, op)
end

# TODO: The `LinearizationOpPoint` infrastructure might have some performance on the table.
# In particular, it might benefit form using initialization's `ReconstructInitializeprob`
# to transfer values from the solution to the `LinearizationProblem` without having to
# materialize and manipulate a dictionary alongisde a corresponding list of setter functions.

# Values in `LinearizationOpPoint.op` may be symbolic expressions (e.g.
# `opened_signal => driving_signal`), which are evaluated from the solution at each time
# point rather than passed through verbatim. Resolving them here means the downstream
# machinery (problem construction, per-point setters) only ever sees numbers: symbolic
# values cannot be evaluated eagerly at problem construction, and resolving them against
# the `LinearizationProblem` inside the per-point loop would read state values that are
# only refreshed by initialization inside `solve`, i.e. those of the previous time point.
function _is_symbolic_op_value(v)
    v = unwrap(v)
    return !SU.isconst(v) && v isa SymbolicT
end

"""
    SolutionPoint(sol, t, cache = Dict())

The values of the solution `sol` at time `t` from which an operating point is assembled. If an
event occurs at `t`, the solution holds several values at that time, and all values are taken
after the event in the order of integration, since this is the state from which the solution
continues.

- `u`: The state vector. At a saved time, the last value saved at that time; otherwise the
  interpolation with `continuity = :right`. The interpolation returns the value before an event
  by default, and it advances over only one of several values saved at the same time.
- `p`: The parameter object of the solution in which the time-series (discrete) parameters take
  their values at `t`. A time-series parameter takes the last value saved at or before `t` in
  the order of integration, which also supports solutions integrated backward in time. A
  solution that does not store the history of its parameters, or saves no value of a
  parameter (`save_discretes = false`), supplies the parameter values it holds.
- `parameters`: The values of the parameters in `p`, except those in `unavailable`.
- `unavailable`: The time-series parameters without a saved value at or before `t`, e.g., a
  clocked variable before the first tick of its clock, a discrete parameter whose initial
  value is not saved, or a discrete parameter omitted from the `save_idxs` of the solution.

The point contains only values of the solution; values given for the operating point do not
change it. Symbolic expressions are evaluated with [`_evaluate`](@ref). `cache` stores the
functions that read the solution, for reuse at several time points.
"""
struct SolutionPoint{S, T, U, P}
    sol::S
    t::T
    u::U
    p::P
    parameters::Dict{SymbolicT, Any}
    unavailable::Vector{SymbolicT}
    cache::Dict{Any, Any}
end

# The index of the last saved time equal to `t` in the order of integration, or `nothing`.
# The saved times are sorted in the order of integration.
function _last_saved_index(sol, t)
    tspan = sol.prob.tspan
    # `lt = <` treats `-0.0` and `0.0` as equal times.
    r = searchsorted(sol.t, t; lt = <, rev = first(tspan) > last(tspan))
    return isempty(r) ? nothing : last(r)
end

function _solution_state_after_event(sol, t)
    i = _last_saved_index(sol, t)
    return i === nothing ? sol(t; continuity = :right) : sol.u[i]
end

# The value of the time-series parameter `p` saved last at or before `t` in the order of
# integration, `nothing` if the solution holds no such value, or `missing` if the solution
# saves no value of `p` at all.
function _solution_timeseries_value(sol, p, t, cache)
    # A solution saved with `save_idxs` may not save the history of `p`.
    SymbolicIndexingInterface.is_timeseries_parameter(sol, p) || return nothing
    idx = SymbolicIndexingInterface.timeseries_parameter_index(sol, p)
    collection = SymbolicIndexingInterface.get_parameter_timeseries_collection(sol)
    times = SymbolicIndexingInterface.current_time(collection[idx.timeseries_idx])
    isempty(times) && return missing
    tspan = sol.prob.tspan
    i = searchsortedlast(times, t; lt = <, rev = first(tspan) > last(tspan))
    return i > 0 ? get!(() -> getp(sol, p), cache, (:getp, p))(sol, i) : nothing
end

function SolutionPoint(sol, t, cache::Dict{Any, Any} = Dict{Any, Any}())
    sol_sys = MTKBase.indp_to_system(sol)
    has_history = SymbolicIndexingInterface.is_parameter_timeseries(sol) isa SymbolicIndexingInterface.Timeseries
    u = _solution_state_after_event(sol, t)
    params = Dict{SymbolicT, Any}()
    unavailable = SymbolicT[]
    syms = SymbolicT[]
    vals = Any[]
    for p in parameters(sol_sys)
        val = if has_history && SymbolicIndexingInterface.is_timeseries_parameter(sol_sys, p)
            _solution_timeseries_value(sol, p, t, cache)
        else
            missing
        end
        if val !== missing
            if val === nothing
                push!(unavailable, p)
            else
                params[p] = val
                push!(syms, p)
                push!(vals, val)
            end
        else
            # The value held by the parameter object of the solution; a solution with a time
            # series of `p` would return its saved history.
            params[p] = get!(() -> getp(sol_sys, p), cache, (:held, p))(parameter_values(sol))
        end
    end
    pbuf = parameter_values(sol)
    isempty(syms) || (pbuf = SymbolicIndexingInterface.remake_buffer(sol_sys, pbuf, syms, vals))
    return SolutionPoint(sol, t, u, pbuf, params, unavailable, cache)
end

# Whether the variable `v` of an expression is the parameter `p` or an element of it.
function _refers_to(v, p)
    isequal(v, p) && return true
    arr, isarr = split_indexed_var(v)
    return isarr && isequal(arr, p)
end

# The variables that the value of `expr` depends on, with observed variables and bound
# parameters replaced by their definitions according to `subs`. The index expressions of
# array elements are dependencies as well.
function _dependencies(expr, subs)
    deps = SymbolicT[]
    queue = SymbolicT[unwrap(expr)]
    while !isempty(queue)
        for v in Symbolics.get_variables(Symbolics.fixpoint_sub(pop!(queue), subs))
            any(d -> isequal(d, v), deps) && continue
            push!(deps, v)
            _, isarr = split_indexed_var(v)
            isarr && append!(queue, SymbolicT[unwrap(i) for i in arguments(v)[2:end]])
        end
    end
    return deps
end

# The definitions of the observed variables and of the bound parameters of `sys`.
function _definitions(sys)
    subs = Dict{SymbolicT, SymbolicT}(eq.lhs => eq.rhs for eq in observed(sys))
    for (k, v) in bindings(sys)
        v = unwrap(v)
        v isa SymbolicT && !SU.isconst(v) && (subs[unwrap(k)] = v)
    end
    return subs
end

"""
    _evaluate(point::SolutionPoint, expr)

The value of the symbolic expression `expr` of the model of the solution at the solution point
`point`, or `nothing` if `expr` depends, also through observed variables, bound parameters or
array indices, on a time-series parameter without a value at the time of `point`.
"""
function _evaluate(point::SolutionPoint, expr)
    sol_sys = MTKBase.indp_to_system(point.sol)
    if !isempty(point.unavailable)
        subs = get!(() -> _definitions(sol_sys), point.cache, :definitions)
        deps = _dependencies(expr, subs)
        any(p -> any(v -> _refers_to(v, p), deps), point.unavailable) && return nothing
    end
    getter = get!(() -> SymbolicIndexingInterface.getsym(sol_sys, expr), point.cache, (:getsym, expr))
    return getter(SymbolicIndexingInterface.ProblemState(; u = point.u, p = point.p, t = point.t))
end

function _op_from_solution_point(sol, t, extra::AbstractDict, cache::Dict{Any, Any} = Dict{Any, Any}())
    overrides = Dict{SymbolicT, Any}(unwrap(k) => v for (k, v) in extra)
    point = SolutionPoint(sol, t, cache)
    missing_values = filter(p -> !_is_given(overrides, p), point.unavailable)
    isempty(missing_values) || throw(
        ArgumentError(
            "The solution holds no value at or before time $t, in the order of integration, of the discrete parameters $(missing_values). Supply their values in the `op` of the `LinearizationOpPoint`."
        )
    )
    sol_sys = MTKBase.indp_to_system(sol)
    result = Dict{SymbolicT, SymbolicT}()
    for (i, (eq, x)) in enumerate(zip(equations(sol_sys), unknowns(sol_sys)))
        isdiffeq(eq) || continue
        result[x] = point.u[i]
    end
    for (p, v) in point.parameters
        result[p] = v
    end
    for (k, v) in overrides
        result[k] = _solution_op_value(point, k, v)
    end
    return result
end

# Whether `op` gives a value of `p`, or of every element of the array `p`.
function _is_given(op, p)
    haskey(op, p) && return true
    SU.is_array_shape(SU.shape(p)) || return false
    return all(e -> haskey(op, e), _scalarized_vars([p]))
end

_has_symbolic_value(v) = _is_symbolic_op_value(v) || (v isa AbstractArray && any(_is_symbolic_op_value, v))

# The value of the entry `k => v` of the `op` of a `LinearizationOpPoint`. Symbolic values,
# also as elements of an array, refer to the model of the solution and are evaluated at the
# solution point.
function _solution_op_value(point::SolutionPoint, k, v)
    _has_symbolic_value(v) || return v
    val = if _is_symbolic_op_value(v)
        _evaluate(point, v)
    else
        vals = map(e -> _is_symbolic_op_value(e) ? _evaluate(point, e) : SU.unwrap_const(unwrap(e)), v)
        any(isnothing, vals) ? nothing : vals
    end
    val === nothing && throw(
        ArgumentError(
            "The value $v of $k in the `op` of the `LinearizationOpPoint` depends on the discrete parameters $(point.unavailable), of which the solution holds no value at or before time $(point.t) in the order of integration."
        )
    )
    return val
end

_build_op_from_solution(op::LinearizationOpPoint) = _op_from_solution_point(op.sol, op.t, op.op)

function _build_op_from_solution(op::LinearizationOpPoint{S, <:AbstractVector}) where {S <: SciMLBase.AbstractODESolution}
    # The functions that read the solution are generated once for all time points.
    cache = Dict{Any, Any}()
    return [_op_from_solution_point(op.sol, ti, op.op, cache) for ti in op.t]
end

function _linearization_wrap_odeproblem_f(@nospecialize(prob::ODEProblem), ::Type{T}) where {T}
    f = SciMLBase.Void{Any}(prob.f.f)
    u0 = prob.u0 === nothing ? T[] : T.(prob.u0)
    t = T(prob.tspan[1])
    f = SciMLBase.wrapfun_iip(f, (u0, u0, prob.p, t))
    odef = remake(prob.f; f = f)
    return remake(prob; f = odef)
end

"""
    lin_fun, simplified_sys = linearization_function(sys::AbstractSystem, inputs, outputs; simplify = false, initialize = true, initialization_solver_alg = nothing, kwargs...)

Return a function that linearizes the system `sys`. The function [`linearize`](@ref) provides a higher-level and easier to use interface.

`lin_fun` is a function `(variables, p, t) -> (; f_x, f_z, g_x, g_z, f_u, g_u, h_x, h_z, h_u)`, i.e., it returns a NamedTuple with the Jacobians of `f,g,h` for the nonlinear `sys` (technically for `simplified_sys`) on the form

```math
\\begin{aligned}
ẋ &= f(x, z, u) \\\\
0 &= g(x, z, u) \\\\
y &= h(x, z, u)
\\end{aligned}
```

where `x` are differential unknown variables, `z` algebraic variables, `u` inputs and `y` outputs. To obtain a linear statespace representation, see [`linearize`](@ref). The input argument `variables` is a vector defining the operating point, corresponding to `unknowns(simplified_sys)` and `p` is a vector corresponding to the parameters of `simplified_sys`. Note: all variables in `inputs` have been converted to parameters in `simplified_sys`.

The `simplified_sys` has undergone [`ModelingToolkitBase.mtkcompile`](@ref) and had any occurring input or output variables replaced with the variables provided in arguments `inputs` and `outputs`. The unknowns of this system also indicate the order of the unknowns that holds for the linearized matrices.

# Arguments:

  - `sys`: A [`System`](@ref) of ODEs. This function will automatically apply simplification passes on `sys` and return the resulting `simplified_sys`.
  - `inputs`: A vector of variables that indicate the inputs of the linearized input-output model.
  - `outputs`: A vector of variables that indicate the outputs of the linearized input-output model.
  - `simplify`: Apply simplification in tearing.
  - `initialize`: If true, a check is performed to ensure that the operating point is consistent (satisfies algebraic equations). If the op is not consistent, initialization is performed.
  - `initialization_solver_alg`: A NonlinearSolve algorithm to use for solving for a feasible set of state and algebraic variables that satisfies the specified operating point.
  - `autodiff`: An `ADType` supported by DifferentiationInterface.jl to use for calculating the necessary jacobians. Defaults to using `AutoForwardDiff()`
  - `op`: The operating point, a dictionary or a [`LinearizationOpPoint`](@ref). A `LinearizationOpPoint` determines the operating point and `t` from its solution at its first time point, and implies `ignore_system_initial_conditions = true`, as in [`linearize`](@ref). This allows passing a `LinearizationOpPoint` to the functions that build on `linearization_function`, such as [`get_sensitivity`](@ref).
  - `ignore_system_initial_conditions`: Whether to ignore `initial_conditions(sys)` and only use `op`.
  - `loop_openings`: Analysis points whose connections are removed before linearization, also
    when `inputs` and `outputs` are variables. A signal disconnected by a loop opening is held
    at the value of the signal that drove it unless `op` provides a value for it.
  - `system_modifier`: A function applied to the system after the loop openings and before
    structural simplification.
  - `verbose`: An [`MTKVerbosity`](@ref), a `SciMLLogging` preset, or a `Bool` controlling
    diagnostic output (the `empty_operating_point` toggle and the initialization toggles).
    The deprecated boolean keywords `warn_empty_op` and `warn_initialize_determined`
    remain accepted and override the corresponding toggles when explicitly passed.
  - `specialize`: The `SciMLBase.AbstractSpecialization` of the `ODEProblem` built for the system, or `nothing` for
    `ODEProblem`'s default. With `SciMLBase.FullSpecialize`, the system and observed functions are called directly
    instead of through function wrappers, so the evaluation is fully specialized; `eval_expression` and
    `eval_module` also apply to the system function; and with `initialize = false`, a call whose `u` and `p` have
    the types of the problem's uses them as given, without remaking the problem.
  - `kwargs`: Are passed on to `find_solvables!`

See also [`linearize`](@ref) which provides a higher-level interface.
"""
function linearization_function(
        sys::AbstractSystem, inputs,
        outputs; simplify = false,
        initialize = true,
        initializealg = nothing,
        initialization_abstol = 1.0e-5,
        initialization_reltol = 1.0e-3,
        op = Dict{SymbolicT, SymbolicT}(),
        p = SciMLBase.NullParameters(),
        zero_dummy_der = false,
        initialization_solver_alg = nothing,
        autodiff = AutoForwardDiff(),
        eval_expression = false, eval_module = @__MODULE__,
        verbose = nothing,
        warn_initialize_determined = nothing,
        guesses = Dict{SymbolicT, SymbolicT}(),
        warn_empty_op = nothing,
        missing_guess_value = MTKBase.default_missing_guess_value(),
        t = 0.0,
        ignore_system_initial_conditions = false,
        loop_opening_params = SymbolicT[],
        loop_opening_drivers = SymbolicT[],
        loop_openings = [],
        system_modifier = identity,
        specialize = nothing,
        kwargs...
    )
    verbosity = verbose === nothing ? MTKVerbosity() : MTKVerbosity(verbose)
    if warn_empty_op !== nothing
        Base.depwarn(
            "The `warn_empty_op` keyword is deprecated, use `verbose = MTKVerbosity(empty_operating_point = ...)` instead.",
            :linearization_function
        )
    end
    if op isa LinearizationOpPoint
        # As in `linearize`, the function is built at the first time point of `op`
        t = first(op.t)
        op = _build_op_from_solution(LinearizationOpPoint(op.sol, t, op.op))
        ignore_system_initial_conditions = true
    end
    op = Dict(op)
    if isempty(op)
        msg = "An empty operating point was passed to `linearization_function`. An operating point containing the variables that will be changed in `linearize` should be provided. Disable this warning by passing `verbose = MTKVerbosity(empty_operating_point = SciMLLogging.Silent)`."
        if warn_empty_op === nothing
            @SciMLMessage(msg, verbosity, :empty_operating_point)
        elseif warn_empty_op
            @warn msg
        end
    end
    inputs isa AbstractVector || (inputs = [inputs])
    outputs isa AbstractVector || (outputs = [outputs])
    if !isempty(loop_openings)
        sys, opened, drivers = handle_loop_openings(sys, loop_openings)
        loop_opening_params = SymbolicT[loop_opening_params; opened]
        loop_opening_drivers = SymbolicT[loop_opening_drivers; drivers]
    end
    sys = system_modifier(sys)
    ssys = mtkcompile(sys; inputs, outputs, simplify, verbose = verbosity, kwargs...)
    zero_dummy_der_vars = zero_dummy_der ? setdiff(unknowns(ssys), unknowns(sys)) : SymbolicT[]
    return _linearization_function_compiled(
        ssys, inputs, outputs; initialize, initializealg, initialization_abstol,
        initialization_reltol, op, p, initialization_solver_alg, autodiff, eval_expression,
        eval_module, verbosity, warn_initialize_determined, guesses, missing_guess_value, t,
        ignore_system_initial_conditions, loop_opening_params, loop_opening_drivers,
        zero_dummy_der_vars, specialize
    )
end

"""
    $(TYPEDSIGNATURES)

The part of [`linearization_function`](@ref) that operates on a system `ssys` that has
already been compiled with `inputs` and `outputs`. `zero_dummy_der_vars` are the unknowns
whose operating-point value is set to zero. Keyword arguments are documented in
[`linearization_function`](@ref).
"""
function _linearization_function_compiled(
        ssys::AbstractSystem, inputs, outputs;
        initialize = true,
        initializealg = nothing,
        initialization_abstol = 1.0e-5,
        initialization_reltol = 1.0e-3,
        op = Dict{SymbolicT, SymbolicT}(),
        p = SciMLBase.NullParameters(),
        initialization_solver_alg = nothing,
        autodiff = AutoForwardDiff(),
        eval_expression = false, eval_module = @__MODULE__,
        verbosity = MTKVerbosity(),
        warn_initialize_determined = nothing,
        guesses = Dict{SymbolicT, SymbolicT}(),
        missing_guess_value = MTKBase.default_missing_guess_value(),
        t = 0.0,
        ignore_system_initial_conditions = false,
        loop_opening_params = SymbolicT[],
        loop_opening_drivers = SymbolicT[],
        zero_dummy_der_vars = SymbolicT[],
        initialization_eqs = Equation[],
        algebraic_only = isempty(initialization_eqs),
        specialize = nothing
    )
    op = Dict(op)
    inputs isa AbstractVector || (inputs = [inputs])
    outputs isa AbstractVector || (outputs = [outputs])
    if ignore_system_initial_conditions
        ics = copy(initial_conditions(ssys))
        filter!(Base.Fix2(SU.hasmetadata, MTKBase.AnalysisVariable) ∘ first, ics)
        @set! ssys.initial_conditions = ics
    end
    op, held_params, held_eqs = _hold_opened_signals(
        op, loop_opening_params, loop_opening_drivers, initial_conditions(ssys)
    )
    diff_idxs, alge_idxs = eq_idxs(ssys)
    if !isempty(zero_dummy_der_vars)
        ics = initial_conditions(ssys)
        for x in zero_dummy_der_vars
            ics[x] = Symbolics.COMMON_ZERO
        end
    end

    _inputs = SymbolicT[]
    _outputs = SymbolicT[]
    for x in inputs
        if SU.is_array_shape(SU.shape(x))
            append!(_inputs, vec(collect(x)::Array{SymbolicT})::Vector{SymbolicT})
        else
            push!(_inputs, x)
        end
    end
    for x in outputs
        if SU.is_array_shape(SU.shape(x))
            append!(_outputs, vec(collect(x)::Array{SymbolicT})::Vector{SymbolicT})
        else
            push!(_outputs, x)
        end
    end
    inputs = _inputs
    outputs = _outputs
    sys = ssys

    if initializealg === nothing
        initializealg = initialize ? OverrideInit() : NoInit()
    end

    full_specialize = specialize === SciMLBase.FullSpecialize
    prob_type = specialize === nothing ? ODEProblem{true} : ODEProblem{true, specialize}
    codegen_kwargs = full_specialize ? (; eval_expression, eval_module) : (;)
    prob = prob_type(
        sys, merge(op, anydict(p)), (t, t); allow_incomplete = true,
        algebraic_only, guesses, missing_guess_value, verbose = verbosity,
        initialization_eqs = [initialization_eqs; held_eqs],
        # the problem constructor applies and deprecates this keyword
        warn_initialize_determined, codegen_kwargs...
    )
    initial_idxs_for_unknowns = ParameterIndex{SciMLStructures.Initials, Int}[]
    for v in unknowns(sys)
        push!(initial_idxs_for_unknowns, parameter_index(sys, Initial(v))::eltype(initial_idxs_for_unknowns))
    end
    u0 = state_values(prob)

    ps = parameters(sys)
    h = build_explicit_observed_function(
        sys, outputs,
        GeneratedFunctionOptions(; expression = Val{false}, eval_expression, eval_module)
    )
    wrap = !full_specialize
    h = wrap ? SciMLBase.Void{Any}(h) : SciMLBase.Void(h)

    initialization_kwargs = (;
        abstol = initialization_abstol, reltol = initialization_reltol,
        nlsolve_alg = initialization_solver_alg,
    )

    p = parameter_values(prob)
    t0 = current_time(prob)

    if u0 === nothing
        T = typeof(t0)
    else
        T = promote_type(eltype(u0), typeof(t0))
    end
    # Preparing the jacobians with respect to the inputs requires a vector of a concrete
    # element type, also when there are no inputs.
    inputvals = isempty(inputs) ? T[] : [prob.ps[i] for i in inputs]
    wrap && (prob = _linearization_wrap_odeproblem_f(prob, T))
    ct0 = DI.Constant(T(t0))
    u0T = if u0 === nothing
        T[]
    else
        T.(u0)
    end
    wrap && (h = SciMLBase.wrapfun_iip(h, (u0T, u0T, p, T(t0))))
    hp_fun = HPFun(h, setp_oop(sys, inputs))

    cu0T = DI.Constant(u0T)
    cp = DI.Constant(p)

    if u0 === nothing
        uf_jac = h_jac = pf_jac = nothing
        parameter_eltype = if p isa Union{MTKParameters, SciMLBase.DespecializedParameters}
            tunables, _, _ = SciMLStructures.canonicalize(SciMLStructures.Tunable(), p)
            eltype(tunables)
        else
            eltype(p)
        end
        Tp = promote_type(parameter_eltype, typeof(t0))
        hp_jac = PreparedJacobian{true}(
            hp_fun, zeros(Tp, size(outputs)), autodiff, inputvals,
            cu0T, cp, DI.Constant(t0)
        )
    else
        uf_fun = UFFun(prob.f)

        uf_jac = PreparedJacobian{true}(
            uf_fun, similar(prob.u0, T), autodiff, u0T, cp, ct0
        )
        # observed function is a `GeneratedFunctionWrapper` with iip component
        h_jac = PreparedJacobian{true}(
            h, similar(prob.u0, T, size(outputs)), autodiff,
            u0T, cp, ct0
        )

        pf_fun = PFFun(prob.f, setp_oop(sys, inputs))
        pf_jac = PreparedJacobian{true}(
            pf_fun, similar(prob.u0, T), autodiff, inputvals,
            cu0T, cp, ct0
        )
        hp_jac = PreparedJacobian{true}(
            hp_fun, similar(prob.u0, T, size(outputs)), autodiff, inputvals,
            cu0T, cp, ct0
        )
    end

    input_getter = getsym(prob, inputs)

    lin_fun = LinearizationFunction(
        diff_idxs, alge_idxs, input_getter, length(inputs), collect(SymbolicT, inputs),
        length(unknowns(sys)),
        prob, h, u0 === nothing ? nothing : similar(u0, T), uf_jac, h_jac, pf_jac,
        hp_jac, initializealg, initialization_kwargs, initial_idxs_for_unknowns,
        held_params
    )
    return lin_fun, sys
end

# Signals disconnected by loop openings keep the value they have at the operating point of
# the loop-closed system, i.e., the value of the signal that drove them. Each opened
# variable is a solvable parameter, and the initialization equation `opened ~ driver`
# replaces the broken connection in the initialization system. The operating-point entry
# `opened => missing` makes the initialization solve for the opened variable; an entry
# `opened => driver` instead would require the value of the driver before initialization,
# which is not available when the driver depends on unknowns without values. An entry in
# `op` (a value, `missing`, or an expression) or an initial condition of the opened variable
# in `ics` takes precedence. Returns the operating point, the opened variables that are held
# at the value of their driver, and the corresponding initialization equations.
function _hold_opened_signals(op, loop_opening_params, loop_opening_drivers, ics)
    held = SymbolicT[]
    eqs = Equation[]
    isempty(loop_opening_params) && return op, held, eqs
    op_keys = Set{SymbolicT}(unwrap(k) for k in keys(op))
    unspecified(v) = !(v in op_keys) && isequal(get(ics, v, COMMON_NOTHING), COMMON_NOTHING)
    opened = Set{SymbolicT}(loop_opening_params)
    defaults = Dict{SymbolicT, SymbolicT}()
    for (p, driver) in zip(loop_opening_params, loop_opening_drivers)
        arr, isarr = split_indexed_var(p)
        unspecified(p) && unspecified(arr) || continue
        if isarr
            # A solvable parameter is an entire array, so the elements of an array are
            # only held if all of them are opened
            all(in(opened), collect(arr)) || continue
            defaults[arr] = COMMON_MISSING
        else
            defaults[p] = COMMON_MISSING
        end
        push!(eqs, p ~ driver)
        push!(held, p)
    end
    isempty(defaults) && return op, held, eqs
    return merge(anydict(op), defaults), held, eqs
end

struct HPFun{F, S}
    fn::F
    setter::S
end

function (hpf::HPFun)(du, input, u, p, t)
    p = hpf.setter(p, input)
    hpf.fn(du, u, p, t)
    return du
end

struct UFFun{F}
    fn::F
end

function (uff::UFFun)(du, u, p, t)
    return SciMLBase.UJacobianWrapper(uff.fn, t, p)(du, u)
end

struct PFFun{F, S}
    fn::F
    setter::S
end

function (pff::PFFun)(du, input, u, p, t)
    p = pff.setter(p, input)
    return SciMLBase.ParamJacobianWrapper(pff.fn, t, u)(du, p)
end

"""
Return the set of indexes of differential equations and algebraic equations in the simplified system.
"""
function eq_idxs(sys::AbstractSystem)
    eqs = equations(sys)
    alge_idxs = findall(!isdiffeq, eqs)
    diff_idxs = setdiff(1:length(eqs), alge_idxs)

    return diff_idxs, alge_idxs
end

"""
    $(TYPEDEF)

Callable struct which stores a function and its prepared `DI.jacobian`. Calling with the
appropriate arguments for DI returns the jacobian.

# Fields

$(TYPEDFIELDS)
"""
struct PreparedJacobian{iip, P, F, B, A}
    """
    The preparation object.
    """
    prep::P
    """
    The function whose jacobian is calculated.
    """
    f::F
    """
    Buffer for in-place functions.
    """
    buf::B
    """
    ADType to use for differentiation.
    """
    autodiff::A
end

function PreparedJacobian{true}(f, buf, autodiff, args...)
    prep = DI.prepare_jacobian(f, buf, autodiff, args...; strict = Val(false))
    return PreparedJacobian{true, typeof(prep), typeof(f), typeof(buf), typeof(autodiff)}(
        prep, f, buf, autodiff
    )
end

function PreparedJacobian{false}(f, autodiff, args...)
    prep = DI.prepare_jacobian(f, autodiff, args...; strict = Val(false))
    return PreparedJacobian{false, typeof(prep), typeof(f), Nothing, typeof(autodiff)}(
        prep, f, nothing, autodiff
    )
end

function (pj::PreparedJacobian{true})(args...)
    return DI.jacobian(pj.f, pj.buf, pj.prep, pj.autodiff, args...)
end

function (pj::PreparedJacobian{false})(args...)
    return DI.jacobian(pj.f, pj.prep, pj.autodiff, args...)
end

"""
    $(TYPEDEF)

A callable struct which linearizes a system.

# Fields

$(TYPEDFIELDS)
"""
mutable struct LinearizationFunction{
        I, P <: ODEProblem,
        H, C, J1, J2, J3, J4, IA <: SciMLBase.DAEInitializationAlgorithm, IK,
    }
    """
    The indexes of differential equations in the linearized system.
    """
    const diff_idxs::Vector{Int}
    """
    The indexes of algebraic equations in the linearized system.
    """
    const alge_idxs::Vector{Int}
    """
    Getter function for parameters in the linearized system which represent
    input variables.
    """
    const inputs_getter::I
    """
    Number of input variables.
    """
    const num_inputs::Int
    """
    The input variables, or the parameters that represent them, in the order of the columns
    of the input jacobians.
    """
    const inputs::Vector{SymbolicT}
    """
    The number of unknowns in the linearized system.
    """
    const num_states::Int
    """
    The `ODEProblem` of the linearized system.
    """
    prob::P
    """
    A function which takes `(u, p, t)` and returns the outputs of the linearized system.
    """
    const h::H
    """
    Any required cache buffers.
    """
    const caches::C
    """
    `PreparedJacobian` for calculating jacobian of `prob.f` w.r.t. `u`
    """
    const uf_jac::J1
    """
    `PreparedJacobian` for calculating jacobian of `h` w.r.t. `u`
    """
    const h_jac::J2
    """
    `PreparedJacobian` for calculating jacobian of `prob.f` w.r.t. `p`
    """
    const pf_jac::J3
    """
    `PreparedJacobian` for calculating jacobian of `h` w.r.t. `p`
    """
    const hp_jac::J4
    """
    The initialization algorithm to use.
    """
    const initializealg::IA
    """
    Keyword arguments to be passed to `SciMLBase.get_initial_values`.
    """
    const initialize_kwargs::IK
    """
    Index of `Initial(x)` for every `x` in unknowns.
    """
    const initial_idxs_for_unknowns::Vector{ParameterIndex{SciMLStructures.Initials, Int}}
    """
    Signals disconnected by loop openings that are held at the value of the signal that
    drove them before the connection was broken, because neither the operating point passed
    to [`linearization_function`](@ref) nor an initial condition specified their value. The
    initialization equation for each of them is fixed when the function is built, so
    [`linearize`](@ref) rejects operating-point values for them.
    """
    const loop_opening_params::Vector{SymbolicT}
end

SymbolicIndexingInterface.symbolic_container(f::LinearizationFunction) = f.prob
SymbolicIndexingInterface.state_values(f::LinearizationFunction) = state_values(f.prob)
function SymbolicIndexingInterface.parameter_values(f::LinearizationFunction)
    return parameter_values(f.prob)
end
SymbolicIndexingInterface.current_time(f::LinearizationFunction) = current_time(f.prob)
function SymbolicIndexingInterface.set_state!(f::LinearizationFunction, val, idx)
    f.prob.u0[idx] = val
    return f.prob.p[f.initial_idxs_for_unknowns[idx]] = val
end

function Base.show(io::IO, mime::MIME"text/plain", lf::LinearizationFunction)
    printstyled(io, "LinearizationFunction"; bold = true, color = :blue)
    println(io, " which wraps:")
    return show(io, mime, lf.prob)
end

function _linearization_input_vals(linfun::LinearizationFunction, p)
    linfun.num_inputs == 0 && return nothing
    prepared = linfun.inputs_getter(linfun.prob)
    solved = linfun.inputs_getter(
        SymbolicIndexingInterface.ProblemState(; u = state_values(linfun.prob), p)
    )
    return convert.(eltype(prepared), solved)
end

"""
    $(TYPEDSIGNATURES)

Linearize the wrapped system at the point given by `(unknowns, p, t)`.
"""
function (linfun::LinearizationFunction)(u, p, t)
    if eltype(p) <: Pair
        p = todict(p)
        newps = copy(parameter_values(linfun.prob))
        for (k, v) in p
            if is_parameter(linfun, k)
                v = fixpoint_sub(v, p)
                setp(linfun, k)(newps, value(v))
            end
        end
        p = newps
    end

    fun = linfun.prob.f
    if u !== nothing # Handle systems without unknowns
        linfun.num_states == length(u) ||
            error("Number of unknown variables ($(linfun.num_states)) does not match the number of input unknowns ($(length(u)))")
        integ_cache = (linfun.caches,)
        T = promote_type_with_nothing(Union{}, u)
        T = promote_type_with_nothing(T, u)
        T = promote_type(T, typeof(t))
        u = promote_with_nothing(T, u)
        p = promote_with_nothing(T, p)
        if SciMLBase.specialization(fun) === SciMLBase.FullSpecialize &&
                linfun.initializealg isa NoInit &&
                typeof(u) === typeof(linfun.prob.u0) && typeof(p) === typeof(linfun.prob.p)
            # `get_initial_values` with `NoInit` returns the integrator's `u` and `p`
            success = true
        else
            integ = MockIntegrator{true}(u, p, t, fun, integ_cache, nothing)
            prob = remake(linfun.prob; u0 = u, p = p)
            u, p,
                success = SciMLBase.get_initial_values(
                prob, integ, fun, linfun.initializealg, Val(true);
                linfun.initialize_kwargs...
            )
            u = u::typeof(prob.u0)
            p = p::typeof(prob.p)
            success = success::Bool
        end
        if !success
            error("Initialization algorithm $(linfun.initializealg) failed with `unknowns = $u` and `p = $p`.")
        end
        input_vals = _linearization_input_vals(linfun, p)
        fg_xz = linfun.uf_jac(u, DI.Constant(p), DI.Constant(t))
        h_xz = linfun.h_jac(u, DI.Constant(p), DI.Constant(t))
        # The jacobian with respect to an empty input vector is not defined.
        fg_u = if linfun.num_inputs == 0
            zeros(eltype(fg_xz), size(fg_xz, 1), 0)
        else
            linfun.pf_jac(input_vals, DI.Constant(u), DI.Constant(p), DI.Constant(t))
        end
    else
        linfun.num_states == 0 ||
            error("Number of unknown variables (0) does not match the expected number of unknowns ($(linfun.num_states))")
        fg_xz = zeros(0, 0)
        fg_u = zeros(0, linfun.num_inputs)
        h_xz = zeros(size(linfun.hp_jac.buf, 1), 0)
        input_vals = _linearization_input_vals(linfun, p)
    end
    h_u = if linfun.num_inputs == 0
        zeros(eltype(h_xz), size(h_xz, 1), 0)
    else
        linfun.hp_jac(input_vals, DI.Constant(u), DI.Constant(p), DI.Constant(t))
    end
    return (
        f_x = fg_xz[linfun.diff_idxs, linfun.diff_idxs],
        f_z = fg_xz[linfun.diff_idxs, linfun.alge_idxs],
        g_x = fg_xz[linfun.alge_idxs, linfun.diff_idxs],
        g_z = fg_xz[linfun.alge_idxs, linfun.alge_idxs],
        f_u = fg_u[linfun.diff_idxs, :],
        g_u = fg_u[linfun.alge_idxs, :],
        h_x = h_xz[:, linfun.diff_idxs],
        h_z = h_xz[:, linfun.alge_idxs],
        h_u = h_u,
        x = u,
        p,
        t,
    )
end

"""
    $(TYPEDEF)

Mock `DEIntegrator` to allow using `CheckInit` without having to create a new integrator
(and consequently depend on `OrdinaryDiffEq`).

# Fields

$(TYPEDFIELDS)
"""
struct MockIntegrator{iip, U, P, T, F, C, O} <: SciMLBase.DEIntegrator{Nothing, iip, U, T}
    """
    The state vector.
    """
    u::U
    """
    The parameter object.
    """
    p::P
    """
    The current time.
    """
    t::T
    """
    The wrapped `SciMLFunction`.
    """
    f::F
    """
    The integrator cache.
    """
    cache::C
    """
    Integrator "options" for `CheckInit`.
    """
    opts::O
end

function MockIntegrator{iip}(
        u::U, p::P, t::T, f::F, cache::C, opts::O
    ) where {iip, U, P, T, F, C, O}
    return MockIntegrator{iip, U, P, T, F, C, O}(u, p, t, f, cache, opts)
end

SymbolicIndexingInterface.state_values(integ::MockIntegrator) = integ.u
SymbolicIndexingInterface.parameter_values(integ::MockIntegrator) = integ.p
SymbolicIndexingInterface.current_time(integ::MockIntegrator) = integ.t
SciMLBase.get_tmp_cache(integ::MockIntegrator) = integ.cache

"""
    $(TYPEDEF)

A problem for repeatedly linearizing a ModelingToolkit system at changing operating points.

Use [`LinearizationProblem`](@ref) with a system, inputs, and outputs to construct a
problem. It supports symbolic indexing, allowing selected state and parameter values to be
updated efficiently between calls to [`CommonSolve.solve`](@ref). Mutate `t` to evaluate
the linearization at a different value of the system's independent variable.

# Fields

- `f::F`: The generated linearization function that evaluates the system and stores its
  symbolic-indexing data.
- `t::T`: The current value of the system's independent variable. This field may be mutated
  between calls to [`CommonSolve.solve`](@ref).
"""
mutable struct LinearizationProblem{F <: LinearizationFunction, T}
    """
    The wrapped `LinearizationFunction`
    """
    const f::F
    t::T
end

function Base.show(io::IO, mime::MIME"text/plain", prob::LinearizationProblem)
    printstyled(io, "LinearizationProblem"; bold = true, color = :blue)
    println(io, " at time ", prob.t, " which wraps:")
    return show(io, mime, prob.f.prob)
end

"""
    $(TYPEDSIGNATURES)

Construct a [`LinearizationProblem`](@ref) for numerically linearizing `sys` between the
selected inputs and outputs. Reuse the returned problem when evaluating multiple operating
points by updating values through symbolic indexing and, when needed, its `t` field.

# Arguments

- `sys::AbstractSystem`: The ModelingToolkit system to linearize.
- `inputs`: A variable or collection of variables treated as inputs of the linearized
  input-output model.
- `outputs`: A variable or collection of variables treated as outputs of the linearized
  input-output model.

# Keywords

- `t = 0.0`: The initial value of the system's independent variable.
- `kwargs`: Keyword arguments forwarded to [`linearization_function`](@ref), including
  `op` for the operating point and options controlling compilation and initialization.

# Returns

A [`LinearizationProblem`](@ref) that can be passed to [`CommonSolve.solve`](@ref).

# Examples

```julia
using ModelingToolkit
using ModelingToolkit: t_nounits as t, D_nounits as D

@variables x(t) = 1.0 u(t) = 0.0
@named sys = System([D(x) ~ -x + u], t)

LinearizationProblem(sys, [u], [x]; op = Dict(x => 1.0, u => 0.0))
```
"""
function LinearizationProblem(sys::AbstractSystem, inputs, outputs; t = 0.0, kwargs...)
    linfun, _ = linearization_function(sys, inputs, outputs; kwargs...)
    return LinearizationProblem(linfun, t)
end

SymbolicIndexingInterface.symbolic_container(p::LinearizationProblem) = p.f
SymbolicIndexingInterface.state_values(p::LinearizationProblem) = state_values(p.f)
SymbolicIndexingInterface.parameter_values(p::LinearizationProblem) = parameter_values(p.f)
SymbolicIndexingInterface.current_time(p::LinearizationProblem) = p.t
function SymbolicIndexingInterface.set_state!(p::LinearizationProblem, val, idx)
    return SymbolicIndexingInterface.set_state!(p.f, val, idx)
end


function Base.getindex(prob::LinearizationProblem, idx)
    return getu(prob, idx)(prob)
end

function Base.setindex!(prob::LinearizationProblem, val, idx)
    return setu(prob, idx)(prob, val)
end

function Base.getproperty(prob::LinearizationProblem, x::Symbol)
    if x == :ps
        return ParameterIndexingProxy(prob)
    end
    return getfield(prob, x)
end

"""
    InputDerivativeError

Input derivatives occur while `allow_input_derivatives` is `false`.
`inputs` contains the differentiated inputs, and `num_inputs` is the total input dimension.
"""
struct InputDerivativeError <: Exception
    inputs::Vector{SymbolicT}
    num_inputs::Int
end

function Base.showerror(io::IO, err::InputDerivativeError)
    print(
        io,
        "Input derivatives appeared in expressions (-g_z\\g_u != 0), the following inputs appeared differentiated: ["
    )
    for i in eachindex(err.inputs)
        i == firstindex(err.inputs) || print(io, ", ")
        print(io, err.inputs[i])
    end
    print(
        io,
        "]. Call `linearize` with keyword argument `allow_input_derivatives = true` to allow this and have the returned `B` matrix be of double width ("
    )
    print(io, 2 * err.num_inputs)
    print(io, "), where the last ")
    print(io, err.num_inputs)
    print(io, " inputs are the derivatives of the first ")
    print(io, err.num_inputs)
    return print(io, " inputs.")
end

"""
    $(TYPEDSIGNATURES)

Numerically linearize `prob` at its current operating point.

# Arguments

- `prob`: A [`LinearizationProblem`](@ref) constructed from a ModelingToolkit system,
  selected input variables, output variables, and an operating point.

# Keywords

- `allow_input_derivatives`: Whether to allow differentiated inputs in algebraic
  equations. When `true`, the returned `B` and `D` matrices include additional columns
  for those differentiated inputs.

# Returns

A pair `(matrices, operating_point)`. `matrices` is a `NamedTuple` containing the
state-space matrices `A`, `B`, `C`, and `D`. `operating_point` is a `NamedTuple`
containing the state vector `x`, parameter values `p`, and independent-variable value
`t` used for the linearization.

# Throws

- `ErrorException`: If the current operating point cannot be initialized or the algebraic
  Jacobian `g_z` is singular (indicating an index-greater-than-one DAE).
- [`InputDerivativeError`](@ref): If input derivatives occur while
  `allow_input_derivatives` is `false`.

# Examples

```julia
using CommonSolve, ModelingToolkit
using ModelingToolkit: t_nounits as t, D_nounits as D

@variables x(t) = 1.0 u(t) = 0.0
@named sys = System([D(x) ~ -x + u], t)
prob = LinearizationProblem(sys, [u], [x]; op = Dict(x => 1.0, u => 0.0))

matrices, operating_point = solve(prob)
matrices.A == [-1.0;;]
```
"""
function CommonSolve.solve(prob::LinearizationProblem; allow_input_derivatives = false)
    u0 = state_values(prob)
    p = parameter_values(prob)
    t = current_time(prob)
    linres = prob.f(u0, p, t)
    f_x, f_z, g_x, g_z, f_u, g_u, h_x, h_z, h_u, x, p, t = linres

    nx, nu = size(f_u)
    nz = size(f_z, 2)
    ny = size(h_x, 1)

    D = h_u

    if isempty(g_z)
        A = f_x
        B = f_u
        C = h_x
        @assert iszero(g_x)
        @assert iszero(g_z)
        @assert iszero(g_u)
    else
        gz = lu(g_z; check = false)
        issuccess(gz) ||
            error("g_z not invertible, this indicates that the DAE is of index > 1.")
        gzgx = -(gz \ g_x)
        A = [
            f_x f_z
            gzgx * f_x gzgx * f_z
        ]
        B = [
            f_u
            gzgx * f_u
        ] # The cited paper has zeros in the bottom block, see derivation in https://github.com/SciML/ModelingToolkit.jl/pull/1691 for the correct formula

        C = [h_x h_z]
        Bs = -(gz \ g_u) # This equation differ from the cited paper, the paper is likely wrong since their equaiton leads to a dimension mismatch.
        if !iszero(Bs)
            if !allow_input_derivatives
                der_inds = findall(vec(any(!=(0), Bs, dims = 1)))
                throw(InputDerivativeError(prob.f.inputs[der_inds], nu))
            end
            B = [B [zeros(nx, nu); Bs]]
            D = [D zeros(ny, nu)]
        end
    end

    return (; A, B, C, D), (; x, p, t)
end

"""
    matrices, simplified_sys = linearize_symbolic(
        sys::AbstractSystem, inputs, outputs;
        simplify = false,
        allow_input_derivatives = false,
        eval_expression = false,
        eval_module = @__MODULE__,
        split = true,
        kwargs...
    )

Symbolically linearize `sys` between `inputs` and `outputs`.

Unlike [`linearize`](@ref), this uses `Symbolics.jacobian` and returns symbolic
matrices instead of numerical matrices evaluated at an operating point.

# Arguments

- `sys`: the system to linearize. This function calls [`ModelingToolkitBase.mtkcompile`](@ref) internally.
- `inputs`: input variables used as the columns of the `B` and `D` matrices.
- `outputs`: output variables used as the rows of the `C` and `D` matrices.

# Keyword Arguments

- `simplify`: whether to run additional symbolic simplification during compilation.
- `allow_input_derivatives`: whether differentiated inputs may appear in the
  linearized equations. If `true`, `B` and `D` include extra columns for those derivatives.
- `eval_expression`: whether generated expressions are evaluated directly instead of
  using runtime-generated functions.
- `eval_module`: the module used when `eval_expression = true`.
- `split`: whether generated functions use a tuple of parameters or splatted parameters.
- `kwargs...`: additional keyword arguments forwarded to [`ModelingToolkitBase.mtkcompile`](@ref).

# Returns

A pair `(matrices, simplified_sys)`. `matrices` is a `NamedTuple` containing `A`,
`B`, `C`, and `D`, plus the symbolic Jacobian blocks `f_x`, `f_z`, `g_x`, `g_z`,
`f_u`, `g_u`, `h_x`, `h_z`, and `h_u` of

```math
\\begin{aligned}
ẋ &= f(x, z, u) \\\\
0 &= g(x, z, u) \\\\
y &= h(x, z, u)
\\end{aligned}
```

Here `x` are differential unknowns, `z` are algebraic unknowns, `u` are inputs,
and `y` are outputs.

# Examples

```julia
using ModelingToolkit
using ModelingToolkit: t_nounits as t, D_nounits as D

@variables x(t) = 1.0 u(t) = 0.0 y(t) = 0.0
eqs = [
    D(x) ~ -x + u,
    y ~ x,
]
@named sys = System(eqs, t)

matrices, simplified_sys = ModelingToolkit.linearize_symbolic(sys, [u], [y])
matrices.A
```

See also [`linearize`](@ref), [`linearization_function`](@ref), and
[`reorder_unknowns`](@ref).
"""
function linearize_symbolic(
        sys::AbstractSystem, inputs,
        outputs; simplify = false, allow_input_derivatives = false,
        eval_expression = false, eval_module = @__MODULE__, split = true,
        kwargs...
    )
    # We cannot use `inline_linear_sccs` since it prevents symbolic AD
    reassemble_alg = MTKTearing.DefaultReassembleAlgorithm(; inline_linear_sccs = false)
    sys = mtkcompile(sys; inputs, outputs, simplify, split, reassemble_alg, kwargs...)
    check_symbolic_ad_allowed(sys)
    diff_idxs, alge_idxs = eq_idxs(sys)
    sts = unknowns(sys)
    t = get_iv(sys)
    ps = parameters(sys; initial_parameters = true)
    p = Tuple(reorder_parameters(sys, ps))

    fun_result = generate_rhs(sys, GeneratedFunctionOptions(; expression = Val{true}))
    fun_expr = fun_result isa Tuple ? fun_result[1] : fun_result
    fun = eval_or_rgf(fun_expr; eval_expression, eval_module)

    h = build_explicit_observed_function(
        sys, outputs,
        GeneratedFunctionOptions(; expression = Val{false}, eval_expression, eval_module)
    )::GeneratedFunctionWrapper
    if split
        dx = fun(sts, p, t)
        y = h(sts, p, t)
    else
        dx = fun(sts, p..., t)
        y = h(sts, p..., t)
    end

    fg_xz = Symbolics.jacobian(dx, sts)
    fg_u = Symbolics.jacobian(dx, inputs)
    h_xz = Symbolics.jacobian(y, sts)
    h_u = Symbolics.jacobian(y, inputs)
    f_x = fg_xz[diff_idxs, diff_idxs]
    f_z = fg_xz[diff_idxs, alge_idxs]
    g_x = fg_xz[alge_idxs, diff_idxs]
    g_z = fg_xz[alge_idxs, alge_idxs]
    f_u = fg_u[diff_idxs, :]
    g_u = fg_u[alge_idxs, :]
    h_x = h_xz[:, diff_idxs]
    h_z = h_xz[:, alge_idxs]

    nx, nu = size(f_u)
    nz = size(f_z, 2)
    ny = size(h_x, 1)

    D = h_u

    if isempty(g_z) # ODE
        A = f_x
        B = f_u
        C = h_x
    else
        gz = lu(Num.(g_z); check = false)
        issuccess(gz) ||
            error("g_z not invertible, this indicates that the DAE is of index > 1.")
        gzgx = -(gz \ Num.(g_x))
        A = [
            f_x f_z
            gzgx * f_x gzgx * f_z
        ]
        B = [
            f_u
            gzgx * f_u
        ] # The cited paper has zeros in the bottom block, see derivation in https://github.com/SciML/ModelingToolkit.jl/pull/1691 for the correct formula

        C = [h_x h_z]
        Bs = -(gz \ Num.(g_u)) # This equation differ from the cited paper, the paper is likely wrong since their equaiton leads to a dimension mismatch.
        if !iszero(Bs)
            if !allow_input_derivatives
                der_inds = findall(vec(any(!iszero, Bs, dims = 1)))
                error("Input derivatives appeared in expressions (-g_z\\g_u != 0), the following inputs appeared differentiated: $(ModelingToolkit.inputs(sys)[der_inds]). Call `linearize_symbolic` with keyword argument `allow_input_derivatives = true` to allow this and have the returned `B` matrix be of double width ($(2nu)), where the last $nu inputs are the derivatives of the first $nu inputs.")
            end
            B = [B [zeros(nx, nu); Bs]]
            D = [D zeros(ny, nu)]
        end
    end

    return (; A, B, C, D, f_x, f_z, g_x, g_z, f_u, g_u, h_x, h_z, h_u), sys
end

struct IONotFoundError <: Exception
    variant::String
    sysname::Symbol
    not_found::Any
end

function Base.showerror(io::IO, err::IONotFoundError)
    println(io, "The following $(err.variant) provided to `mtkcompile` were not found in the system:")
    maybe_namespace_issue = false
    for var in err.not_found
        println(io, "  ", var)
        if hasname(var) && startswith(string(getname(var)), string(err.sysname))
            maybe_namespace_issue = true
        end
    end
    return if maybe_namespace_issue
        println(
            io, """
            Some of the missing variables are namespaced with the name of the system \
            `$(err.sysname)` passed to `mtkcompile`. This may be indicative of a namespacing \
            issue. `mtkcompile` requires that the $(err.variant) provided are not namespaced \
            with the name of the root system. This issue can occur when using `getproperty` \
            to access the variables passed as $(err.variant). For example:

            ```julia
            @named sys = MyModel()
            inputs = [sys.input_var]
            mtkcompile(sys; inputs)
            ```

            Here, `mtkcompile` expects the input to be named `input_var`, but since `sys`
            performs namespacing, it will be named `sys$(NAMESPACE_SEPARATOR)input_var`. To \
            fix this issue, namespacing can be temporarily disabled:

            ```julia
            @named sys = MyModel()
            sys_nns = toggle_namespacing(sys, false)
            inputs = [sys_nns.input_var]
            mtkcompile(sys; inputs)
            ```
            """
        )
    end
end

"""
    (; A, B, C, D), simplified_sys, extras = linearize(sys, inputs, outputs;    t=0.0, op = Dict(), allow_input_derivatives = false, zero_dummy_der=false, kwargs...)
    (; A, B, C, D), extras                 = linearize(simplified_sys, lin_fun; t=0.0, op = Dict(), allow_input_derivatives = false, zero_dummy_der=false)

Linearize `sys` between `inputs` and `outputs`, both vectors of variables. Return a NamedTuple with the matrices of a linear statespace representation
on the form

```math
\\begin{aligned}
ẋ &= Ax + Bu\\\\
y &= Cx + Du
\\end{aligned}
```

The first signature automatically calls [`linearization_function`](@ref) internally,
while the second signature expects the outputs of [`linearization_function`](@ref) as input.

`op` denotes the operating point around which to linearize. If none is provided,
the default values of `sys` are used.

If `allow_input_derivatives = false`, an error will be thrown if input derivatives (``u̇``) appear as inputs in the linearized equations. If input derivatives are allowed, the returned `B` matrix will be of double width, corresponding to the input `[u; u̇]`.

`zero_dummy_der` can be set to automatically set the operating point to zero for all dummy derivatives.

The return value `extras` is a NamedTuple `(; x, p, t)` containing the result of the initialization problem that was solved to determine the operating point.

See also [`linearization_function`](@ref) which provides a lower-level interface, [`linearize_symbolic`](@ref) and [`ModelingToolkit.reorder_unknowns`](@ref).

See extended help for an example.

The implementation and notation follows that of
["Linear Analysis Approach for Modelica Models", Allain et al. 2009](https://ep.liu.se/ecp/043/075/ecp09430097.pdf)

# Extended help

This example builds the following feedback interconnection and linearizes it from the input of `F` to the output of `P`.

```

  r ┌─────┐       ┌─────┐     ┌─────┐
───►│     ├──────►│     │  u  │     │
    │  F  │       │  C  ├────►│  P  │ y
    └─────┘     ┌►│     │     │     ├─┬─►
                │ └─────┘     └─────┘ │
                │                     │
                └─────────────────────┘
```

```julia
using ModelingToolkit
using ModelingToolkit: t_nounits as t, D_nounits as D
function plant(; name)
    @variables x(t) = 1
    @variables u(t) = 0 y(t) = 0
    eqs = [
        D(x) ~ -x + u
        y ~ x
    ]
    return System(eqs, t; name = name)
end

function ref_filt(; name)
    @variables x(t) = 0 y(t) = 0
    @variables u(t) = 0 [input = true]
    eqs = [
        D(x) ~ -2 * x + u
        y ~ x
    ]
    return System(eqs, t, name = name)
end

function controller(kp; name)
    @variables y(t) = 0 r(t) = 0 u(t) = 0
    @parameters kp = kp
    eqs = [
        u ~ kp * (r - y),
    ]
    return System(eqs, t; name = name)
end

@named f = ref_filt()
@named c = controller(1)
@named p = plant()

connections = [
    f.y ~ c.r # filtered reference to controller reference
    c.u ~ p.u # controller output to plant input
    p.y ~ c.y
]

@named cl = System(connections, t, systems = [f, c, p])

lsys0, ssys = linearize(cl, [f.u], [p.x])
desired_order = [f.x, p.x]
lsys = ModelingToolkit.reorder_unknowns(lsys0, unknowns(ssys), desired_order)

@assert lsys.A == [-2 0; 1 -2]
@assert lsys.B == [1; 0;;]
@assert lsys.C == [0 1]
@assert lsys.D[] == 0

## Symbolic linearization
lsys_sym, _ = ModelingToolkit.linearize_symbolic(cl, [f.u], [p.x])

@assert substitute(lsys_sym.A, ModelingToolkit.defaults(cl)) == lsys.A
```
"""
function linearize(
        sys, lin_fun::LinearizationFunction; t = 0.0,
        op = Dict(), allow_input_derivatives = false,
        p = SciMLBase.NullParameters()
    )
    if op isa LinearizationOpPoint && op.t isa AbstractVector
        ops = _build_op_from_solution(op)
        results = map(zip(ops, op.t)) do (op_i, ti)
            linearize(sys, lin_fun; t = ti, op = op_i, allow_input_derivatives, p)
        end
        return first.(results), last.(results)
    end
    if op isa LinearizationOpPoint
        t = op.t
        op = _build_op_from_solution(op)
    end
    prob = LinearizationProblem(lin_fun, t)
    op = as_atomic_dict_with_defaults(Dict{SymbolicT, SymbolicT}(op), COMMON_NOTHING)
    evaluate_varmap!(op, keys(op))
    _check_held_signals(lin_fun.loop_opening_params, op)
    for (k, v) in op
        isequal(v, COMMON_NOTHING) && continue
        v === COMMON_MISSING && continue
        target = is_parameter(prob, Initial(k)) ? Initial(k) : k
        setu(prob, target)(prob, _complete_array_value(prob, target, _resolve_op_value(prob, v)))
    end
    p = anydict(p)
    for (k, v) in p
        setu(prob, k)(prob, v)
    end
    return solve(prob; allow_input_derivatives)
end

# Resolve an operating-point value to something that can be passed to a setter.
# A numeric value stored in a `Dict{SymbolicT, SymbolicT}` is wrapped as a symbolic
# constant; unwrap it to a plain number/array. Routing a constant through `getu` would
# build a fresh `RuntimeGeneratedFunction` (with the value baked into the generated code)
# on every call, which dominates runtime when linearizing along a trajectory. Only
# genuinely symbolic values (expressions referencing the problem state) need `getu`.
function _resolve_op_value(prob, v)
    if SU.isconst(v)
        return SU.unwrap_const(v)
    elseif symbolic_type(v) != NotSymbolic() || is_array_of_symbolics(v)
        return getu(prob, v)(prob)
    else
        return v
    end
end

# An operating point that gives values for some elements of an array variable only is
# collected into an array with `nothing` at the remaining elements. These elements keep the
# value that `prob` currently holds for `target`.
function _complete_array_value(prob, target, v)
    v isa AbstractArray && any(isnothing, v) || return v
    current = getu(prob, target)(prob)
    return map((vi, ci) -> vi === nothing ? ci : vi, v, current)
end

# The opened signals in `held_params` are held at the value of their driver by an
# initialization equation that was fixed when the linearization function was built, so a
# value for them at this stage would be ignored. Error instead.
function _check_held_signals(held_params, op)
    isempty(held_params) && return nothing
    given = filter(held_params) do p
        !isequal(get(op, p, COMMON_NOTHING), COMMON_NOTHING)
    end
    isempty(given) && return nothing
    params_str = join(string.(given), ", ")
    error(
        """
        The operating point provides values for the signal(s) $(params_str), which are \
        disconnected by loop openings. The linearization function was built with an \
        operating point that did not specify these signals, so they are held at the value \
        of the signals that drive them in the loop-closed system. Pass the values in the \
        operating point given to `linearization_function` (or to the analysis function that \
        builds it) instead.
        """
    )
end

function __linearize_multiple_op_barrier(ssys, lin_fun; ops, ts, allow_input_derivatives)
    T = eltype(lin_fun.prob.u0)
    results = @NamedTuple{A::Matrix{T}, B::Matrix{T}, C::Matrix{T}, D::Matrix{T}}[]
    xpts = @NamedTuple{x::typeof(lin_fun.prob.u0), p::typeof(lin_fun.prob.p), t::typeof(lin_fun.prob.tspan[1])}[]
    isempty(ops) && return results, xpts

    # Build the linearization problem once and reuse it across all time points, mutating
    # only the operating point and `.t`. This avoids reconstructing the problem and
    # rebuilding the symbolic setters on every iteration. The set of operating-point keys
    # is identical across time points (only the values change), so resolve the first op to
    # obtain the keys and build the setters once.
    prob = LinearizationProblem(lin_fun, ts[1])
    op1 = as_atomic_dict_with_defaults(Dict{SymbolicT, SymbolicT}(ops[1]), COMMON_NOTHING)
    evaluate_varmap!(op1, keys(op1))
    # The op keys are identical across time points, so checking the first one suffices.
    _check_held_signals(lin_fun.loop_opening_params, op1)
    op_keys = collect(keys(op1))
    targets = map(k -> is_parameter(prob, Initial(k)) ? Initial(k) : k, op_keys)
    setters = map(target -> setu(prob, target), targets)

    for (op, t) in zip(ops, ts)
        op = as_atomic_dict_with_defaults(Dict{SymbolicT, SymbolicT}(op), COMMON_NOTHING)
        evaluate_varmap!(op, keys(op))
        for (setter, target, k) in zip(setters, targets, op_keys)
            v = get(op, k, COMMON_NOTHING)
            isequal(v, COMMON_NOTHING) && continue
            v === COMMON_MISSING && continue
            setter(prob, _complete_array_value(prob, target, _resolve_op_value(prob, v)))
        end
        prob.t = t
        res, xpt = solve(prob; allow_input_derivatives)::Tuple{eltype(results), eltype(xpts)}
        push!(results, res)
        push!(xpts, xpt)
    end
    return results, xpts
end

function linearize(
        sys, inputs, outputs; op = Dict(), t = 0.0,
        allow_input_derivatives = false,
        zero_dummy_der = false,
        kwargs...
    )
    if op isa LinearizationOpPoint && op.t isa AbstractVector
        ops = _build_op_from_solution(op)
        ts = op.t
        # Build the linearization function once using the first operating point, then
        # reuse it for all subsequent time points — this avoids redundant `mtkcompile`
        # and Jacobian preparation work.
        lin_fun, ssys = linearization_function(
            sys, inputs, outputs;
            zero_dummy_der, op = ops[1], t = ts[1],
            ignore_system_initial_conditions = true, kwargs...
        )
        ress, ops = __linearize_multiple_op_barrier(ssys, lin_fun; ops, ts, allow_input_derivatives)
        return ress, ssys, ops
    end
    ignore_system_ics = false
    if op isa LinearizationOpPoint
        t = op.t
        op = _build_op_from_solution(op)
        ignore_system_ics = true
    end
    lin_fun,
        ssys = linearization_function(
        sys,
        inputs,
        outputs;
        zero_dummy_der,
        op, t,
        ignore_system_initial_conditions = ignore_system_ics,
        kwargs...
    )
    mats, extras = linearize(ssys, lin_fun; op, t, allow_input_derivatives)
    return mats, ssys, extras
end

"""
    (; Ã, B̃, C̃, D̃) = similarity_transform(sys, T; unitary = false)

Transform the state coordinates of a linear state-space model.

# Arguments

- `sys`: a `NamedTuple` with matrices `A`, `B`, `C`, and `D`, as returned by
  [`linearize`](@ref) or [`linearize_symbolic`](@ref).
- `T`: the coordinate transformation matrix where `T * x̃ = x`.

# Keyword Arguments

- `unitary`: if `true`, use the adjoint `T'` instead of factoring and solving with `T`.

# Returns

A `NamedTuple` `(; A, B, C, D)` containing

```
Ã = T⁻¹AT
B̃ = T⁻¹ B
C̃ = CT
D̃ = D
```

# Examples

```julia
sys = (;
    A = [-1.0 0.0; 0.0 -2.0], B = [1.0; 0.0;;],
    C = [0.0 1.0], D = zeros(1, 1),
)
T = [0.0 1.0; 1.0 0.0]

transformed = ModelingToolkit.similarity_transform(sys, T; unitary = true)
```
"""
function similarity_transform(sys::NamedTuple, T; unitary = false)
    if unitary
        A = T'sys.A * T
        B = T'sys.B
    else
        Tf = lu(T)
        A = Tf \ sys.A * T
        B = Tf \ sys.B
    end
    C = sys.C * T
    D = sys.D
    return (; A, B, C, D)
end

"""
    reorder_unknowns(sys::NamedTuple, old, new)

Permute the state ordering of a linearized system.

# Arguments

- `sys`: a `NamedTuple` with matrices `A`, `B`, `C`, and `D`, as returned by
  [`linearize`](@ref) or [`linearize_symbolic`](@ref).
- `old`: the current state order, typically `unknowns(simplified_sys)`.
- `new`: the desired state order. It must contain the same entries as `old`.

# Returns

A `NamedTuple` `(; A, B, C, D)` whose state-space matrices use the order `new`.

# Examples

```julia
lsys, ssys = linearize(pid, [reference.u, measurement.u], [ctr_output.u])
desired_order = [int.x, der.x] # Unknowns that are present in unknowns(ssys)
lsys = ModelingToolkit.reorder_unknowns(lsys, unknowns(ssys), desired_order)
```

See also [`similarity_transform`](@ref).
"""
function reorder_unknowns(sys::NamedTuple, old, new)
    nx = length(old)
    length(new) == nx || error("old and new must have the same length")
    perm = [findfirst(isequal(n), old) for n in new]
    issorted(perm) && return sys # shortcut return, no reordering
    P = zeros(Int, nx, nx)
    for i in 1:nx # Build permutation matrix
        P[perm[i], i] = 1
    end
    return similarity_transform(sys, P; unitary = true)
end
