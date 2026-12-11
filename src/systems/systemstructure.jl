export mtkcompile!

"""
    $(TYPEDSIGNATURES)

Descend through the system hierarchy and look for statemachines. Remove equations from
the inner statemachine systems. Return the new `sys` and an array of top-level
statemachines.
"""
function extract_top_level_statemachines(sys::System)
    eqs = get_eqs(sys)
    predicate = Base.Fix2(isa, MTKTearing.StateMachineOperator) ∘ SU.unwrap_const
    if !isempty(eqs) && all(predicate, eqs)
        # top-level statemachine
        with_removed = @set sys.systems = map(remove_child_equations, get_systems(sys))
        return with_removed, [sys]
    elseif !isempty(eqs) && any(predicate, eqs)
        # error: can't mix
        error("Mixing statemachine equations and standard equations in a top-level statemachine is not allowed.")
    else
        # descend
        subsystems = get_systems(sys)
        newsubsystems = System[]
        statemachines = System[]
        for subsys in subsystems
            newsubsys, sub_statemachines = extract_top_level_statemachines(subsys)
            push!(newsubsystems, newsubsys)
            append!(statemachines, sub_statemachines)
        end
        @set! sys.systems = newsubsystems
        return sys, statemachines
    end
end

"""
    $(TYPEDSIGNATURES)

Return `sys` with all equations (including those in subsystems) removed.
"""
function remove_child_equations(sys::System)
    @set! sys.eqs = Equation[]
    @set! sys.systems = map(remove_child_equations, get_systems(sys))
    return sys
end

function make_eqs_zero_equals!(ts::TearingState)
    neweqs = map(enumerate(get_eqs(ts.sys))) do kvp
        i, eq = kvp
        isalgeq = true
        for j in 𝑠neighbors(ts.structure.graph, i)
            isalgeq &= invview(ts.structure.var_to_diff)[j] === nothing
        end
        if isalgeq
            return 0 ~ eq.rhs - eq.lhs
        else
            return eq
        end
    end
    return copyto!(get_eqs(ts.sys), neweqs)
end


"""
    eliminate_input_aliases!(state::TearingState, inputs)

Eliminate the variables of `state` that are equal to one of the `inputs`. For an equation
`x ~ u` with the variable `x` and the input `u`, `x` is substituted by `u` and the
derivatives of `x` by the corresponding derivatives of `u` in all equations, the derivative
variables of `x` become the derivatives of `u`, and `x ~ u` becomes an observed equation.
Since the derivatives of an input are unknowns, the input then takes the role of `x` in index
reduction, e.g. a joint angle `phi ~ q` of a mechanism whose measured angle is the input `q`.
"""
function eliminate_input_aliases!(state::TearingState, inputs)
    StateSelection.complete!(state.structure)
    (; fullvars, structure) = state
    (; graph, var_to_diff) = structure
    iv = get_iv(state.sys)
    iv === nothing && return state
    eqs = equations(state)
    eqs_to_rm = Int[]
    vars_to_rm = Int[]
    changed = true
    while changed
        changed = false
        for ieq in eachindex(eqs)
            ieq in eqs_to_rm && continue
            # Variables eliminated before are still incident in the graph
            nbrs = filter(!in(vars_to_rm), 𝑠neighbors(graph, ieq))
            length(nbrs) == 1 || continue
            x = only(nbrs)
            # A derivative equal to an input, e.g. `D(x) ~ u`, is a differential equation
            invview(var_to_diff)[x] === nothing || continue
            xsym = fullvars[x]
            MTKTearing.is_input_derivative(xsym, inputs) && continue
            eq = eqs[ieq]
            a, b, islinear = Symbolics.linear_expansion(eq.rhs - eq.lhs, xsym)
            islinear || continue
            a = SU.unwrap_const(unwrap(a))
            a isa Number && isone(abs(a)) || continue
            u = unwrap(isone(a) ? -b : b)
            u in inputs || continue
            rules = Dict{SymbolicT, SymbolicT}(xsym => u)
            affected = Set{Int}(𝑑neighbors(graph, x))
            dx = var_to_diff[x]
            order = 1
            while dx isa Int
                du = unwrap((Differential(iv)^order)(u))
                rules[fullvars[dx]] = du
                fullvars[dx] = du
                union!(affected, 𝑑neighbors(graph, dx))
                dx = var_to_diff[dx]
                order += 1
            end
            for e in affected
                e == ieq && continue
                eqs[e] = substitute(eqs[e], rules)
                state.original_eqs[e] = substitute(state.original_eqs[e], rules)
            end
            push!(state.additional_observed, xsym ~ u)
            push!(eqs_to_rm, ieq)
            push!(vars_to_rm, x)
            changed = true
        end
    end
    isempty(vars_to_rm) && return state
    StateSelection.rm_eqs_vars!(state, sort!(eqs_to_rm), sort!(vars_to_rm))
    return state
end

"""
Turn input variables into parameters of the system.
"""
function inputs_to_parameters!(state::TearingState, inputsyms::OrderedSet{SymbolicT}, outputsyms::OrderedSet{SymbolicT})
    (; sys, fullvars) = state

    if isempty(inputsyms)
        @set! sys.inputs = inputsyms
        @set! sys.outputs = outputsyms
        state.sys = sys
        return state
    end

    vars_to_rm = Int[]
    for (i, v) in enumerate(fullvars)
        v in inputsyms && push!(vars_to_rm, i)
    end
    StateSelection.rm_eqs_vars!(
        state, Int[], vars_to_rm; eqs_sorted_and_uniqued = true,
        vars_sorted_and_uniqued = true
    )
    eliminate_input_aliases!(state, inputsyms)
    sys = state.sys
    # The derivatives of the inputs that occur in the equations remain variables: index
    # reduction may introduce further occurrences of them, e.g. by differentiating
    # `w ~ D(phi)` when `phi` and `w` are inputs.
    for (i, v) in enumerate(state.fullvars)
        MTKTearing.is_input_derivative(v, inputsyms) && (state.always_present[i] = true)
    end

    binds = copy(parent(bindings(sys)))
    for var in inputsyms
        # Only floating point parameters can be solved for during initialization. The
        # value of a non-floating point input (e.g. `Bool` or `Int`) must be provided.
        MTKBase.is_variable_floatingpoint(var) || continue
        binds[split_indexed_var(var)[1]] = COMMON_MISSING
    end
    @set! sys.unknowns = setdiff(unknowns(sys), inputsyms)
    ps = copy(parameters(sys))
    append!(ps, inputsyms)
    @set! sys.inputs = inputsyms
    @set! sys.outputs = outputsyms
    @set! sys.ps = ps
    @set! sys.bindings = ROSymmapT(binds)
    state.sys = sys
    return state
end

"""
    mtkcompile!(state::TearingState; kwargs...)

Mutating structural simplification entry point for an existing tearing state.

This is developer-facing API used by ModelingToolkit internals and extension packages that
already have a `TearingState`. User code should normally call [`ModelingToolkitBase.mtkcompile`](@ref) on a
`System` instead.

# Arguments

- `state`: tearing state to simplify in place.

# Keyword Arguments

- `check_consistency`: whether to check the transformed system for structural consistency.
- `fully_determined`: whether the transformed system is expected to have a square
  equation/unknown structure.
- `inputs`: variables to treat as external inputs.
- `outputs`: variables to treat as requested outputs.
- `disturbance_inputs`: input variables that should be treated as disturbances.
- `verbose`: an [`MTKVerbosity`](@ref) specifier controlling diagnostic output during
  compilation.
- `kwargs...`: additional simplification options forwarded to the internal compiler.

# Returns

The simplified `System`.
"""
function mtkcompile!(
        state::TearingState;
        check_consistency = true, fully_determined = true,
        inputs::OrderedSet{SymbolicT} = OrderedSet{SymbolicT}(),
        outputs::OrderedSet{SymbolicT} = OrderedSet{SymbolicT}(),
        disturbance_inputs::OrderedSet{SymbolicT} = OrderedSet{SymbolicT}(),
        verbose::MTKVerbosity = MTKVerbosity(),
        kwargs...
    )
    if !is_time_dependent(state.sys)
        MTKTearing.scalarize_tearing_state_eqs!(state)
        return _mtkcompile!(
            state; check_consistency,
            inputs, outputs, disturbance_inputs,
            fully_determined, verbose, kwargs...
        )
    end
    # split_system returns one or two systems and the inputs for each
    # mod clock inference to be binary
    # if it's continuous keep going, if not then error unless given trait impl in additional passes
    ci = MTKTearing.ClockInference(state)
    ci = MTKTearing.infer_clocks!(ci)
    tss, clocked_inputs, continuous_id, id_to_clock = MTKTearing.split_system(ci)
    if !isempty(tss) && continuous_id == 0
        # do a trait check here - handle fully discrete system
        additional_passes = get(kwargs, :additional_passes, nothing)
        if !isnothing(additional_passes) && any(discrete_compile_pass, additional_passes)
            # take the first discrete compilation pass given for now
            discrete_pass_idx = findfirst(discrete_compile_pass, additional_passes)
            discrete_compile = additional_passes[discrete_pass_idx]
            deleteat!(additional_passes, discrete_pass_idx)
            sys = copy(state.sys)
            sys = ConstructionBase.setproperties(
                sys; eqs = Equation[], unknowns = SymbolicT[],
                observed = Equation[], initialization_eqs = Equation[]
            )
            return discrete_compile(sys, tss, clocked_inputs, ci, id_to_clock)
        end
        throw(
            HybridSystemNotSupportedException(
                """
                Discrete systems with multiple clocks are not supported with the standard \
                MTK compiler.
                """
            )
        )
    end
    if length(tss) > 1
        MTKTearing.scalarize_tearing_state_eqs!(tss[continuous_id])
        make_eqs_zero_equals!(tss[continuous_id])
        # simplify as normal
        sys = _mtkcompile!(
            tss[continuous_id]; simplify,
            inputs, outputs, disturbance_inputs,
            discrete_inputs = OrderedSet{SymbolicT}(clocked_inputs[continuous_id]),
            check_consistency, fully_determined, verbose,
            kwargs...
        )
        additional_passes = get(kwargs, :additional_passes, nothing)
        if !isnothing(additional_passes) && any(discrete_compile_pass, additional_passes)
            discrete_pass_idx = findfirst(discrete_compile_pass, additional_passes)
            discrete_compile = additional_passes[discrete_pass_idx]
            deleteat!(additional_passes, discrete_pass_idx)
            # in the case of a hybrid system, the discrete_compile pass should take the currents of sys.discrete_subsystems
            # and modifies discrete_subsystems to bea tuple of the io and anything else, while adding or manipulating the rest of sys as needed
            return discrete_compile(
                sys, tss[[i for i in eachindex(tss) if i != continuous_id]],
                clocked_inputs, ci, id_to_clock
            )
        end
        throw(
            HybridSystemNotSupportedException(
                """
                Hybrid continuous-discrete systems are currently not supported with \
                the standard MTK compiler.
                """
            )
        )
    end
    MTKTearing.scalarize_tearing_state_eqs!(state)
    if get_is_discrete(state.sys) ||
            continuous_id == 1 && any(Base.Fix2(isoperator, Shift), state.fullvars)
        state.structure.only_discrete = true
        state = MTKTearing.shift_discrete_system(state)
        sys = state.sys
        @set! sys.is_discrete = true
        state.sys = sys
    end

    sys = _mtkcompile!(
        state; check_consistency,
        inputs, outputs, disturbance_inputs,
        fully_determined, verbose, kwargs...
    )
    return sys
end

function _mtkcompile!(
        state::TearingState;
        check_consistency = true, fully_determined = true,
        dummy_derivative = true,
        discrete_inputs::OrderedSet{SymbolicT} = OrderedSet{SymbolicT}(),
        inputs::OrderedSet{SymbolicT} = OrderedSet{SymbolicT}(),
        outputs::OrderedSet{SymbolicT} = OrderedSet{SymbolicT}(),
        disturbance_inputs::OrderedSet{SymbolicT} = OrderedSet{SymbolicT}(),
        input_parameters::OrderedSet{SymbolicT} = OrderedSet{SymbolicT}(),
        eliminate_mm_zeros = true,
        verbose::MTKVerbosity = MTKVerbosity(),
        kwargs...
    )
    if fully_determined isa Bool
        check_consistency &= fully_determined
    else
        check_consistency = true
    end
    orig_inputs = Set{SymbolicT}()
    validate_io!(state, orig_inputs, inputs, discrete_inputs, outputs, disturbance_inputs)
    # ModelingToolkit.markio!(state, orig_inputs, inputs, outputs, disturbance_inputs)
    union!(inputs, disturbance_inputs)
    state = inputs_to_parameters!(state, discrete_inputs, OrderedSet{SymbolicT}())
    state = inputs_to_parameters!(state, inputs, outputs)
    # Parameters that already represent inputs of the system are registered as such, so
    # that later passes treat them like the parameters the inputs above are turned into.
    if !isempty(input_parameters)
        sys = state.sys
        @set! sys.inputs = union(MTKBase.get_inputs(sys), input_parameters)
        state.sys = sys
    end
    eliminate_perfect_aliases!(state; verbose)
    StateSelection.trivial_tearing!(state)
    sys, mm = alias_elimination!(state; fully_determined, verbose, kwargs...)
    old_to_new_eq, old_to_new_var, aliases = eliminate_perfect_aliases!(state; verbose)
    sys = state.sys
    mm = StateSelection.get_new_mm(aliases, old_to_new_eq, old_to_new_var, mm)
    if eliminate_mm_zeros
        # Do this after the second `eliminate_perfect_aliases!` so if any zeros we eliminate are
        # aliases, we eliminate the "right" alias.
        mm = eliminate_zero_variables_fixpoint!(state, mm; kwargs...)
    end
    state.mm = mm
    @assert mm.nparentrows == nsrcs(state.structure.graph) && mm.ncols == ndsts(state.structure.graph) lazy"""
    Invalid `mm`. Got `nparentrows, ncols` = ($(mm.nparentrows), $(mm.ncols)).
    Expected ($(nsrcs(state.structure.graph)), $(ndsts(state.structure.graph))).
    """
    if check_consistency
        fully_determined = StateSelection.check_consistency(
            state, orig_inputs; nothrow = fully_determined === nothing
        )
    end
    sys = _mtkcompile_worker!(
        state, sys; fully_determined, dummy_derivative, verbose, kwargs...
    )
    fullunknowns = [observables(sys); unknowns(sys)]
    @set! sys.observed = MTKBase.topsort_equations(sys, observed(sys), fullunknowns; verbose)
    sys = state.sys = MTKBase.invalidate_cache!(sys)

    return sys
end

function _mtkcompile_worker!(
        state::TearingState, sys::System;
        fully_determined::Bool, dummy_derivative::Bool,
        verbose::MTKVerbosity,
        kwargs...
    )
    if fully_determined && dummy_derivative
        sys = ModelingToolkit.dummy_derivative(
            sys, state; verbose, kwargs...
        )
    elseif fully_determined
        var_eq_matching = StateSelection.pantelides!(state; finalize = false, kwargs...)
        sys = pantelides_reassemble(state, var_eq_matching)
        state = TearingState(sys)
        sys, mm = alias_elimination!(
            state; fully_determined, verbose, kwargs...,
            # `_mtkcompile!` already reported the underconstrained variables
            report_underconstrained = false,
        )
        state.mm = mm
        sys = ModelingToolkit.dummy_derivative(
            sys, state; fully_determined, verbose, kwargs...
        )
    else
        sys = ModelingToolkit.tearing(
            sys, state; fully_determined, verbose, kwargs...
        )
    end
    return sys
end

function validate_io!(
        state::TearingState, orig_inputs::Set{SymbolicT}, inputs::OrderedSet{SymbolicT},
        discrete_inputs::OrderedSet{SymbolicT}, outputs::OrderedSet{SymbolicT},
        disturbance_inputs::OrderedSet{SymbolicT}
    )
    for v in state.fullvars
        isinput(v) && push!(orig_inputs, v)
    end
    fullvars_set = OrderedSet{SymbolicT}(state.fullvars)
    missings = OrderedSet{SymbolicT}()
    union!(missings, inputs)
    setdiff!(missings, fullvars_set)
    isempty(missings) || throw(IONotFoundError("inputs", nameof(state.sys), missings))

    union!(missings, discrete_inputs)
    setdiff!(missings, fullvars_set)
    isempty(missings) || throw(IONotFoundError("discrete inputs", nameof(state.sys), missings))

    union!(missings, outputs)
    setdiff!(missings, fullvars_set)
    isempty(missings) || throw(IONotFoundError("outputs", nameof(state.sys), missings))

    union!(missings, disturbance_inputs)
    setdiff!(missings, fullvars_set)
    isempty(missings) || throw(IONotFoundError("disturbance inputs", nameof(state.sys), missings))

    return nothing
end

struct DifferentiatedVariableNotUnknownError <: Exception
    differentiated::Any
    undifferentiated::Any
end

"""
    $TYPEDSIGNATURES

Return how many levels above the current system a variable with the given `scope` becomes
an unknown. `GlobalScope` returns `-1`, matching the sentinel used by
[`ModelingToolkitBase.check_scope_depth`](@ref).
"""
expected_scope_depth(::LocalScope) = 0
expected_scope_depth(::GlobalScope) = -1
expected_scope_depth(scope::ParentScope) = expected_scope_depth(scope.parent)::Int + 1

function Base.showerror(io::IO, err::DifferentiatedVariableNotUnknownError)
    undiff = err.undifferentiated
    diff = err.differentiated
    print(
        io,
        "Variable $undiff occurs differentiated as $diff but is not an unknown of the system."
    )
    scope = getmetadata(undiff, SymScope, LocalScope())::AllScopes
    depth = expected_scope_depth(scope)
    return if depth > 0
        print(
            io,
            "\nVariable $undiff expects $depth more levels in the hierarchy to be an unknown."
        )
    end
end
