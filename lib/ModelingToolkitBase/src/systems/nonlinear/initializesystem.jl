"""
    $(TYPEDSIGNATURES)

Generate the initialization system for `sys`. The initialization system is a system of
nonlinear equations that solve for the full set of initial conditions of `sys` given
specified constraints.

The initialization system can be of two types: time-dependent and time-independent.
Time-dependent initialization systems solve for the initial values of unknowns as well as
the values of solvable parameters of the system. Time-independent initialization systems
only solve for solvable parameters of the system.

# Keyword arguments

- `time_dependent_init`: Whether to create an initialization system for a time-dependent
  system. A time-dependent initialization requires a time-dependent `sys`, but a time-
  independent initialization can be created regardless.
- `op`: The operating point of user-specified initial conditions of variables in `sys`.
- `initialization_eqs`: Additional initialization equations to use apart from those in
  `initialization_equations(sys)`.
- `guesses`: Additional guesses to use apart from those in `guesses(sys)`.
- `default_dd_guess`: Default guess for dummy derivative variables in time-dependent
  initialization.
- `algebraic_only`: If `true`, does not use the initialization equations of the system
  to construct initialization. Equations passed via the `initialization_eqs` keyword are
  used regardless.
- `name`: The name of the initialization system.

All other keyword arguments are forwarded to the [`System`](@ref) constructor.
"""
function generate_initializesystem(
        sys::AbstractSystem; time_dependent_init = is_time_dependent(sys), kwargs...
    )
    return if time_dependent_init
        generate_initializesystem_timevarying(sys; kwargs...)
    else
        generate_initializesystem_timeindependent(sys; kwargs...)
    end
end

"""
    $(TYPEDSIGNATURES)

Register the dummy derivative variable `ttk = default_toterm(d)` as an initialization
unknown: give it a `dd_guess_sym` guess unless `d` or `ttk` is already guessed, add it to
`init_vars_set`, and record `d => ttk` in `derivative_rules`. Returns `ttk`.
"""
function register_dd_var!(
        derivative_rules::AbstractDict{SymbolicT, SymbolicT},
        init_vars_set::AtomicArraySet{OrderedDict{SymbolicT, Nothing}},
        guesses::AtomicArrayDict{SymbolicT}, d::SymbolicT, dd_guess_sym::SymbolicT
    )
    ttk = default_toterm(d)
    if !has_possibly_indexed_value(guesses, d) && !has_possibly_indexed_value(guesses, ttk)
        write_possibly_indexed_array!(guesses, ttk, dd_guess_sym, COMMON_NOTHING)
    end
    push_as_atomic_array!(init_vars_set, ttk)
    derivative_rules[d] = ttk
    return ttk
end

"""
$(TYPEDSIGNATURES)

Generate `System` of nonlinear equations which initializes a problem from specified initial conditions of a time-dependent `AbstractSystem`.
"""
function generate_initializesystem_timevarying(
        sys::AbstractSystem;
        op = SymmapT(),
        initialization_eqs = Equation[],
        guesses = SymmapT(),
        default_dd_guess = Bool(0),
        fast_path = false,
        algebraic_only = false,
        check_units = true,
        name = nameof(sys), kwargs...
    )
    _sys = reverse_transformations_for_initialization(sys)
    # Systems that haven't gone through `mtkcompile` won't have this transformation applied.
    # We rely on this to substitute `X => [X[1], X[2]]` in case e.g. `X[1]` is an observed and
    # `X[2]` is an unknown. Ordinarily, `X[1]` shouldn't be an unknown and should be substituted
    # away completely.
    if !any_reversible_transformation(Base.Fix2(isa, ScalarizedArrayObserved), _sys)
        _obs = copy(observed(_sys))
        _dvs = unknowns(_sys)
        tf = add_array_observed!(_obs, _dvs)
        _sys = with_reversible_transformation(_sys, tf)
        _obs = topsort_equations(_sys, _obs, [eq.lhs for eq in _obs])
        @reset _sys.observed = _obs
    end
    eqs = full_equations(_sys)

    # Firstly, all variables are initialization unknowns
    init_vars_set = AtomicArraySet{OrderedDict{SymbolicT, Nothing}}()
    foreach(Base.Fix1(push!, init_vars_set) ∘ first ∘ split_indexed_var, unknowns(_sys))

    eqs_ics = Equation[]

    inps = copy(get_inputs(sys))
    ps = parameters(sys; initial_parameters = true)
    init_ps = AtomicArraySet{OrderedDict{SymbolicT, Nothing}}()

    for v in get_all_discretes_fast(sys)
        push!(is_variable_floatingpoint(v) ? init_vars_set : init_ps, v)
    end
    for v in inps
        Moshi.Match.@match v begin
            BSImpl.Term(; f, args) => begin
                if f === getindex
                    push!(init_ps, args[1])
                elseif f isa SymbolicT
                    push!(init_ps, v)
                else
                    error("Unexpected input $v.")
                end
            end
            # An input represented by a time-independent parameter.
            BSImpl.Sym() => push!(init_ps, v)
            # Intentionally no fallback case. All other inputs are originally variables.
        end
    end
    push!(init_ps, get_iv(sys)::SymbolicT)
    initsys_sort_system_parameters!(init_vars_set, init_ps, ps)

    guesses = as_atomic_dict_with_defaults(Dict{SymbolicT, SymbolicT}(guesses), COMMON_NOTHING)
    left_merge!(guesses, ModelingToolkitBase.guesses(sys))

    # Anything with a binding of `missing` is solvable.
    binds = bindings(sys)
    newbinds = SymmapT()
    # All bound parameters are solvable. The corresponding equation comes from the binding
    for v in bound_parameters(sys)
        push!(init_ps, v)
        newbinds[v] = binds[v]
    end
    op::SymmapT = if fast_path
        op
    else
        build_operating_point(sys, op)
    end

    # Initialization works in leaves; storage keeps records whole. Translate here, once,
    # rather than at each place below that asks for `Initial` of a key. Both maps are
    # normalized by now, which is what this needs - `op` can arrive as a vector of pairs.
    expand_record_keys!(op)
    expand_record_keys!(guesses)

    subber = get_ir_info(_sys).obs_subber
    obsvars = as_atomic_array_set(observables(_sys))
    initsys_sort_system_bindings!(subber, init_vars_set, init_ps, obsvars, eqs_ics, binds, op, guesses)

    # Derivative equations are added as-is instead of relying on `subber`. This allows
    # properly handling singular systems. Without this, singular systems will always
    # error as incomplete, since the system symbolically won't contain some unknowns.
    derivative_rules = DerivativeDict()
    residual_eq_indices = Int[]
    dd_guess_sym = BSImpl.Const{VartypeT}(default_dd_guess)
    banned_derivatives = Set{SymbolicT}()
    if has_schedule(_sys) && (schedule = get_schedule(_sys); schedule isa Schedule)
        for (k, v) in schedule.dummy_sub
            ttk = default_toterm(k)
            if !has_possibly_indexed_value(guesses, k) && !has_possibly_indexed_value(guesses, ttk)
                write_possibly_indexed_array!(guesses, ttk, dd_guess_sym, COMMON_NOTHING)
            end
            # For DDEs, the derivatives can have delayed terms
            if _has_delays(sys, v, banned_derivatives)
                push!(banned_derivatives, ttk)
                continue
            end
            push_as_atomic_array!(init_vars_set, ttk)
            # Running `subber(ttk)` will make the LHS and RHS identical, so we
            # avoid that.
            isequal(ttk, v) || push!(eqs_ics, ttk ~ subber(v))
            derivative_rules[k] = ttk
        end
        merge!(derivative_rules, as_atomic_dict_with_defaults(Dict{SymbolicT, SymbolicT}(derivative_rules), COMMON_NOTHING))
    end
    for eq in eqs
        if _has_delays(sys, eq.rhs, banned_derivatives)
            isdiffeq(eq) && push!(banned_derivatives, default_toterm(eq.lhs))
            continue
        end
        if isdiffeq(eq)
            get!(derivative_rules, eq.lhs) do
                ttk = register_dd_var!(
                    derivative_rules, init_vars_set, guesses, eq.lhs, dd_guess_sym
                )
                isequal(ttk, eq.rhs) || push!(eqs_ics, ttk ~ subber(eq.rhs))
                ttk
            end
        else
            residual_derivatives = collect_applied_operators(eq, Differential)
            for d in residual_derivatives
                arr, isarr = split_indexed_var(only(arguments(d)))
                if isarr
                    array_d = operation(d)(arr)
                    if !haskey(derivative_rules, array_d)
                        register_dd_var!(
                            derivative_rules, init_vars_set, guesses, array_d, dd_guess_sym
                        )
                    end
                end
                if SU.is_array_shape(SU.shape(d))
                    arr = only(arguments(d))
                    derivative_rules[d] = array_derivative_expansion(d)
                    for i in SU.stable_eachindex(arr)
                        scalar_d = operation(d)(arr[i])
                        register_dd_var!(
                            derivative_rules, init_vars_set, guesses, scalar_d, dd_guess_sym
                        )
                    end
                else
                    get!(derivative_rules, d) do
                        register_dd_var!(
                            derivative_rules, init_vars_set, guesses, d, dd_guess_sym
                        )
                    end
                end
            end
            push!(eqs_ics, eq)
            if !isempty(residual_derivatives)
                push!(residual_eq_indices, length(eqs_ics))
            end
        end
    end
    D = Differential(get_iv(sys))
    ir = get_irstructure(_sys)
    for eq in observed(_sys)
        # Observed derivatives aren't added the same way as dummy_sub/diffeqs because
        # doing so would require all observed equations to be symbolically differentiable.
        get!(derivative_rules, D(eq.lhs), D(eq.rhs))
        # Add as guesses
        if !has_possibly_indexed_value(guesses, eq.lhs)
            write_possibly_indexed_array!(guesses, eq.lhs, eq.rhs, COMMON_NOTHING)
        end
    end

    # Always substitute `der_subber` and `subber` on any equations added to `eqs_ics`
    der_subber = Symbolics.FixpointSubstituter(
        SU.IRSubstituter{false}(
            get_irstructure(sys), derivative_rules
        ); maxiters = get_maxiters(derivative_rules)
    )
    # Apply rules collected from the full equation set to residual-form derivatives.
    for i in residual_eq_indices
        eqs_ics[i] = subber(der_subber(eqs_ics[i]))
    end
    timevaring_initsys_process_op!(subber, init_vars_set, init_ps, eqs_ics, op, der_subber, guesses)

    # process explicitly provided initialization equations. `algebraic_only` ignores the
    # initialization equations of the system, but not those passed as a keyword argument.
    if !algebraic_only
        initialization_eqs = [get_initialization_eqs(sys); initialization_eqs]
    end
    for eq in initialization_eqs
        # Lower registered derivatives, including whole arrays, before expanding what's left.
        eq = subber(der_subber(eq))
        if recursive_hasoperator(Differential, eq.lhs) ||
                recursive_hasoperator(Differential, eq.rhs)
            eq = subber(der_subber(expand_derivatives(eq)))
        end
        push!(eqs_ics, eq)
    end
    # TODO
    # 8) use observed equations for guesses of observed variables if not provided
    # guessed = Set(keys(defs)) # x(t), D(x(t)), ...
    # guessed = union(guessed, Set(default_toterm.(guessed))) # x(t), D(x(t)), xˍt(t), ...
    # for eq in trueobs
    #     if !(eq.lhs in guessed)
    #         defs[eq.lhs] = eq.rhs
    #         #push!(guessed, eq.lhs) # should not encounter eq.lhs twice, so don't need to track it
    #     end
    # end

    vars = collect(init_vars_set)
    pars = collect(init_ps)
    isys = System(
        Vector{Equation}(eqs_ics),
        vars,
        pars;
        bindings = newbinds,
        initial_conditions = guesses,
        checks = check_units,
        name,
        maybe_zeros = maybe_zeros(sys),
        is_initializesystem = true,
        discover_from_metadata = false,
        irstructure_tlv = get_irstructure_tlv(sys),
        kwargs...
    )
    diffcache_params = SU.getmetadata(sys, DiffCacheParams, Dict{SymbolicT, Int}())::Dict{SymbolicT, Int}
    isys = SU.setmetadata(isys, DiffCacheParams, copy(diffcache_params))
    # Reuse `LinearExpander` cache for the initialization system
    linear_expansion_cache = check_mutable_cache(sys, LinearExpansionCache, LinearExpansionCacheT, nothing)
    if linear_expansion_cache !== nothing
        store_to_mutable_cache!(isys, LinearExpansionCache, linear_expansion_cache)
    end
    return isys
end

get_maxiters(subrules::AbstractDict) = max(3, min(1000, length(subrules)))

"""
$(TYPEDSIGNATURES)

Generate `System` of nonlinear equations which initializes a problem from specified initial conditions of a time-independent `AbstractSystem`.
"""
function generate_initializesystem_timeindependent(
        sys::AbstractSystem;
        op = Dict(),
        initialization_eqs = [],
        guesses = Dict(),
        algebraic_only = false,
        check_units = true,
        fast_path = false,
        name = nameof(sys), kwargs...
    )
    eqs = equations(sys)
    _sys = reverse_transformations_for_initialization(sys)
    trueobs = observed(_sys)
    eqs = equations(_sys)
    # remove any observed equations that directly or indirectly contain
    # delayed unknowns
    isempty(trueobs) || filter_delay_equations_variables!(sys, trueobs)

    og_dvs = as_atomic_array_set(unknowns(_sys))
    union!(og_dvs, as_atomic_array_set(observables(_sys)))

    initialvars_sub = SymmapT()
    for var in og_dvs
        arr, _ = split_indexed_var(var)
        initialvars_sub[arr] = Initial(arr)
    end
    initialvars_subber = SU.Substituter{false}(AADSubWrapper(initialvars_sub))

    init_vars_set = AtomicArraySet{OrderedDict{SymbolicT, Nothing}}()

    eqs_ics = Equation[]

    ps = parameters(sys; initial_parameters = true)
    init_ps = AtomicArraySet{OrderedDict{SymbolicT, Nothing}}()
    initsys_sort_system_parameters!(init_vars_set, init_ps, ps)

    guesses = SymmapT(guesses)
    left_merge!(guesses, ModelingToolkitBase.guesses(sys))

    # Anything with a binding of `missing` is solvable.
    binds = bindings(sys)
    newbinds = SymmapT()
    # All bound parameters are solvable. The corresponding equation comes from the binding
    bound_ps = bound_parameters(sys)
    for v in bound_ps
        # Edge case for `NonlinearSystem(::ODE)` where `t` is bound to `Inf`
        binds[v] === COMMON_INF && continue
        push!(is_variable_floatingpoint(v) ? init_vars_set : init_ps, v)
    end
    # Anything with a binding of `missing` is solvable.
    for (k, v) in binds
        if v === COMMON_MISSING
            push!(init_vars_set, k)
            delete!(init_ps, k)
            continue
        end
        # Edge case for `NonlinearSystem(::ODE)` where `t` is bound to `Inf`
        v === COMMON_INF && continue
        k in og_dvs && continue
        if is_variable_floatingpoint(k)
            push!(eqs_ics, k ~ v)
            get!(guesses, k, v)
        else
            newbinds[k] = v
            # Bound parameters cannot have initial conditions; their binding
            # determines the value, so only solvable parameters keep guesses.
            delete!(guesses, split_indexed_var(k)[1])
        end
    end

    op::SymmapT = if fast_path
        op
    else
        build_operating_point(sys, op)
    end

    # Initialization works in leaves; storage keeps records whole. Translate here, once,
    # rather than at each place below that asks for `Initial` of a key. Both maps are
    # normalized by now, which is what this needs - `op` can arrive as a vector of pairs.
    expand_record_keys!(op)
    expand_record_keys!(guesses)

    valid_initial_parameters = AtomicArraySet{OrderedDict{SymbolicT, Nothing}}()
    # Iterate over a copy: the loop inserts `Initial` keys into `op`. An insertion can rehash
    # the `Dict`, which moves its keys to new slots, and an iteration in progress then yields
    # some keys twice and skips others.
    for (k, v) in collect(op)
        if is_variable(sys, k) || has_observed_with_lhs(sys, k) ||
                Moshi.Match.@match k begin
                BSImpl.Term(; f, args) && if f isa Differential end => is_variable(sys, args[1])
                _ => false
            end

            isconst(v) && push!(valid_initial_parameters, Initial(k))
            continue
        end

        if v === COMMON_MISSING
            push!(init_vars_set, k)
            delete!(init_ps, k)
            continue
        end

        # No need to process any non-solvables
        if k in init_ps
            continue
        end

        if isconst(v)
            push!(eqs_ics, k ~ Initial(k))
            op[Initial(k)] = v
        else
            push!(eqs_ics, initialvars_subber(k ~ v))
        end
    end

    for k in valid_initial_parameters
        op[k] = Moshi.Data.variant_getfield(k, BSImpl.Term, :args)[1]
    end

    # process explicitly provided initialization equations
    if !algebraic_only
        initialization_eqs = [get_initialization_eqs(sys); initialization_eqs]
    end

    # only include initialization equations where all the involved `Initial`
    # parameters are valid.
    vs = Set{SymbolicT}()
    allpars = as_atomic_array_set(parameters(sys; initial_parameters = true))
    union!(allpars, bound_ps)
    missing_ps = AtomicArraySet{OrderedDict{SymbolicT, Nothing}}()
    for p in init_vars_set
        get(op, p, get(binds, p, COMMON_NOTHING)) === COMMON_MISSING || continue
        push!(missing_ps, p)
    end
    infer_from_observed = !isempty(missing_ps) && !isempty(trueobs)
    explicit_parameters = SymbolicT[]
    seed_op = op
    initialization_eqs = filter(initialization_eqs) do eq
        empty!(vs)
        SU.search_variables!(vs, eq; is_atomic = OperatorIsAtomic{Initial}())
        # error if non-parameters are present in the initialization equations
        non_params = filter(!Base.Fix1(contains_possibly_indexed_element, allpars), vs)
        if !isempty(non_params)
            throw(UnknownsInTimeIndependentInitializationError(eq, non_params))
        end
        # An array entry can supply some elements and leave holes for others.
        all(vs) do v
            isinitial(v) || return true
            _, indexed = split_indexed_var(v)
            return indexed ? has_concrete_initial_seed(seed_op, valid_initial_parameters, v) :
                v in valid_initial_parameters
        end || return false
        infer_from_observed && append!(explicit_parameters, vs)
        return true
    end

    append!(eqs_ics, initialization_eqs)

    if infer_from_observed
        inferred = observed_initialization_equations(
            _sys, trueobs, initialvars_subber, binds, op,
            explicit_parameters, missing_ps, allpars, valid_initial_parameters
        )
        preserve_observed_array_seeds!(op, inferred)
        append!(eqs_ics, inferred)
    end

    vars = collect(init_vars_set)
    pars = collect(init_ps)
    isys = System(
        Vector{Equation}(eqs_ics),
        vars,
        pars;
        bindings = newbinds,
        initial_conditions = guesses,
        checks = check_units,
        name,
        is_initializesystem = true,
        discover_from_metadata = false,
        kwargs...
    )
    diffcache_params = SU.getmetadata(sys, DiffCacheParams, Dict{SymbolicT, Int}())::Dict{SymbolicT, Int}
    isys = SU.setmetadata(isys, DiffCacheParams, diffcache_params)
    return isys
end

# A whole array can be assigned a single `missing` marker. Only project an
# indexed input when the stored value itself has array shape.
function initialization_input_value(values::SymmapT, var::SymbolicT)
    root, indexed = split_indexed_var(var)
    val = get_possibly_indexed(values, root, COMMON_NOTHING)
    indexed || return val
    SU.is_array_shape(SU.shape(val)) || return COMMON_NOTHING
    return val[get_stable_index(var)]
end

function initialization_dependencies!(pending, binds, op, initialvars_subber, aliases)
    visited = Set{SymbolicT}()
    while !isempty(pending)
        # Assignments and bindings may themselves use initial values of unknowns.
        v = initialvars_subber(pop!(pending))
        if !isinitial(v)
            root, indexed = split_indexed_var(v)
            if indexed && !(is_getindex_indexed(v) && has_const_int_indices(v))
                # A non-concrete index uses the whole array and may itself use parameters.
                if iscall(v) && operation(v) === getindex
                    for index in Iterators.drop(arguments(v), 1)
                        SU.search_variables!(pending, index; is_atomic = OperatorIsAtomic{Initial}())
                    end
                end
                v = root
            end
        end
        v in visited && continue
        push!(visited, v)
        isinitial(v) && continue
        for values in (parent(binds), op)
            rhs = initialization_input_value(values, v)
            if isconst(rhs)
                rhs = unwrap_const(rhs)
                rhs isa AbstractArray{SymbolicT} || continue
            else
                aliases[v] = initialvars_subber(rhs)
            end
            SU.search_variables!(pending, rhs; is_atomic = OperatorIsAtomic{Initial}())
        end
    end
    return visited
end

# Track the sole row using each exact parameter and the sole row using any part
# of each array. Zero marks an explicit dependency or a claim shared by rows.
function record_initialization_uses!(owners, parameters, row)
    for p in parameters
        root, _ = split_indexed_var(p)
        for (uses, key) in ((owners.exact, p), (owners.roots, root))
            uses[key] = get(uses, key, row) == row ? row : 0
        end
    end
    return owners
end

function eligible_observed_initialization_row(row, explicit_uses, observed_uses, id)
    row.concrete && !isempty(row.parameters) || return false
    for p in row.parameters
        root, indexed = split_indexed_var(p)
        for uses in (explicit_uses, observed_uses)
            if indexed
                # Other elements are independent, but a whole-array claim overlaps.
                get(uses.exact, p, id) == id && get(uses.exact, root, id) == id || return false
            else
                get(uses.roots, p, id) == id || return false
            end
        end
    end
    return true
end

function observed_initialization_equations(
        sys, trueobs, initialvars_subber, binds, op, explicit_parameters,
        missing_ps, allpars, valid_initial_parameters
    )
    explicit_uses = (exact = Dict{SymbolicT, Int}(), roots = Dict{SymbolicT, Int}())
    observed_uses = (exact = Dict{SymbolicT, Int}(), roots = Dict{SymbolicT, Int}())
    aliases = Dict{SymbolicT, SymbolicT}()
    nonfree = initialization_dependencies!(explicit_parameters, binds, op, initialvars_subber, aliases)
    record_initialization_uses!(explicit_uses, nonfree, 0)

    # An array with unknown shape cannot supply a known set of scalar rows.
    scalarizable_obs = filter(trueobs) do eq
        return !is_array_equation(eq) ||
            !(SU.shape(eq.lhs) isa SU.Unknown || SU.shape(eq.rhs) isa SU.Unknown)
    end
    obs_subber = get_ir_info(sys).obs_subber
    rows = map(scalarize_array_equations(scalarizable_obs)) do eq
        equation = Initial(eq.lhs) ~ initialvars_subber(obs_subber(eq.rhs))
        vars = SymbolicT[]
        SU.search_variables!(vars, equation; is_atomic = OperatorIsAtomic{Initial}())
        deps = initialization_dependencies!(vars, binds, op, initialvars_subber, aliases)
        concrete = all(deps) do v
            return isinitial(v) ? has_concrete_initial_seed(op, valid_initial_parameters, v) :
                contains_possibly_indexed_element(allpars, v)
        end
        filter!(v -> contains_possibly_indexed_element(missing_ps, v), deps)
        return (; equation, concrete, parameters = deps)
    end

    # Only rows eligible against the explicit system can compete with one another.
    eligible(i) = eligible_observed_initialization_row(rows[i], explicit_uses, observed_uses, i)
    candidates = filter(eligible, eachindex(rows))
    for i in candidates
        record_initialization_uses!(observed_uses, rows[i].parameters, i)
    end
    selected = Equation[rows[i].equation for i in candidates if eligible(i)]
    (isempty(selected) || isempty(aliases)) && return selected

    # Express the accepted constraints in the missing parameters. Keeping an
    # intermediate alias here can make initialization solve for that alias and
    # then try to evaluate it from an operating point which still needs it.
    # Cyclic assignments remain equations in the initialization system.
    assignments = Equation[p ~ rhs for (p, rhs) in aliases]
    rules = Dict{SymbolicT, SymbolicT}()
    for eq in topsort_equations(sys, assignments, collect(keys(aliases)); check = false)
        rules[eq.lhs] = SU.substitute(eq.rhs, rules)
    end
    return Equation[eq.lhs ~ SU.substitute(eq.rhs, rules) for eq in selected]
end

# Whole-array substitution deliberately skips operating points with holes.
# For an accepted row that uses a supplied element, alias Initial(a) to the
# individual a[i] expressions so MTKParameters can resolve each slot normally.
function preserve_observed_array_seeds!(op, inferred)
    isempty(inferred) && return
    vars = Set{SymbolicT}()
    for eq in inferred
        SU.search_variables!(vars, eq; is_atomic = OperatorIsAtomic{Initial}())
    end
    for v in vars
        isinitial(v) || continue
        root, indexed = split_indexed_var(v)
        indexed || continue
        var = arguments(root)[1]
        isequal(get(op, root, COMMON_NOTHING), var) || continue
        get(AADSubWrapper(op), var, COMMON_NOTHING) === COMMON_NOTHING || continue
        indices = CartesianIndices(axes(op[var]))
        op[root] = BSImpl.Const{VartypeT}(map(i -> var[Tuple(i)...], indices))
    end
    return
end

function has_concrete_initial_seed(op::SymmapT, valid_initial_parameters::AtomicArraySet, initial::SymbolicT)
    contains_possibly_indexed_element(valid_initial_parameters, initial) || return false
    _, indexed = split_indexed_var(initial)
    indexed && !(is_getindex_indexed(initial) && has_const_int_indices(initial)) && return false
    # Initial(x) aliases x in op. Check the original value without evaluating symbolic seeds.
    var = initialization_input_value(op, initial)
    seed = initialization_input_value(op, var)
    isconst(seed) || return false
    val = unwrap_const(seed)
    is_numeric(v) = v isa Number && symbolic_type(v) isa NotSymbolic
    return is_numeric(val) || (val isa AbstractArray && all(is_numeric, val))
end

function initsys_sort_system_parameters!(
        init_vars_set::AtomicArraySet{OrderedDict{SymbolicT, Nothing}},
        init_ps::AtomicArraySet{OrderedDict{SymbolicT, Nothing}},
        ps::Vector{SymbolicT}
    )
    for v in ps
        arr, _ = split_indexed_var(v)
        arr in init_vars_set && continue
        push!(init_ps, arr)
    end
    return
end

function initsys_sort_system_bindings!(
        subber::ObsSubberT,
        init_vars_set::AtomicArraySet{OrderedDict{SymbolicT, Nothing}},
        init_ps::AtomicArraySet{OrderedDict{SymbolicT, Nothing}},
        obsvars::AtomicArraySet{Dict{SymbolicT, Nothing}},
        eqs_ics::Vector{Equation}, binds::ROSymmapT,
        op::SymmapT, guesses::SymmapT
    )
    # Anything with a binding of `missing` is solvable.
    for (k, v) in binds
        if v === COMMON_MISSING
            push!(init_vars_set, k)
            delete!(init_ps, k)
            @assert Initial(k) in init_ps
            op[Initial(k)] = k
            continue
        end
        # Bindings for variables/observed are added as equations after
        # substituting observed
        if k in init_vars_set || k in obsvars
            if SU.is_array_shape(SU.shape(k))
                for (ki, vi) in zip(SU.stable_eachindex(k), SU.stable_eachindex(v))
                    kki = subber(k[ki])
                    vvi = subber(v[vi])
                    # Ignore if identity
                    isequal(kki, vvi) || push!(eqs_ics, kki ~ vvi)
                end
            else
                kk = subber(k)
                vv = subber(v)
                isequal(kk, vv) || push!(eqs_ics, kk ~ vv)
            end
            continue
        end
        delete!(init_ps, k)
    end
    return
end

function timevaring_initsys_process_op!(
        subber::ObsSubberT,
        init_vars_set::AtomicArraySet{OrderedDict{SymbolicT, Nothing}},
        init_ps::AtomicArraySet{OrderedDict{SymbolicT, Nothing}},
        eqs_ics::Vector{Equation}, op::SymmapT,
        der_subber::Symbolics.FixpointSubstituter,
        guesses::SymmapT
    )
    # Iterate over a copy: the loop inserts `Initial` keys into `op`. An insertion can rehash
    # the `Dict`, which moves its keys to new slots, and an iteration in progress then yields
    # some keys twice and skips others.
    for (k, v) in collect(op)
        # Late binding `missing` also makes the key solvable
        if v === COMMON_MISSING
            push!(init_vars_set, k)
            delete!(init_ps, k)
            continue
        end
        # No need to process any non-solvables
        if k in init_ps
            continue
        end

        # At this point, not only is `k` solvable but it should also have
        # `Initial(k)` defined if required.
        ik = Initial(k)
        @assert ik in init_ps """
        Expected an `Initial` parameter to exist for variable `$k`, but did not find one. \
        This can be because:
        1. The problem constructor was passed an initial condition \
        for `$k` but the variable does not exist in the system. Either ensure that `$k` \
        is a variable/parameter of the system, or change the set of initial conditions \
        provided to the problem constructor.
        2. An initial condition was provided for a bound parameter. Bound parameters cannot \
        be given initial conditions. Their values are determined solely by the binding \
        relation.

        In case neither of these is the case, please open an issue in ModelingToolkit.jl \
        with a reproducible example.
        """
        # Always
        subk = subber(der_subber(k))
        # FIXME: DAEs can have initial conditions that require reducing the system
        # to index zero. If `isdifferential(y)`, an initial condition was given for the
        # derivative of an algebraic variable, so ignore it. Otherwise, the initialization
        # system gets a `D(y) ~ ...` equation and errors. This is the same behavior as v9.
        if isdifferential(subk)
            continue
        end
        shk = SU.shape(k)
        if SU.isconst(v)
            # The operating point already has `Initial(x) => x`. This same operating point
            # will be passed to the `NonlinearProblem` constructor, and guesses will not take
            # priority over it. So instead of adding `Initial(x) => v` as a guess, add `x => v`.
            op[ik] = k
            rroot, isrec = record_key_root(k)
            if isrec && !isequal(rroot, k)
                merge_record_field!(guesses, k, v)
            else
                left_merge!(guesses, AtomicArrayDict(k => v))
            end
            if !SU.is_array_shape(shk)
                push!(eqs_ics, subk ~ ik)
                continue
            end
            # Writing element-wise with `write_possibly_indexed_array!` copies the whole
            # array for every element, which is quadratic. Fill a buffer and store it once.
            buffer = collect(op[ik])
            for i in SU.stable_eachindex(k)
                v[i] === COMMON_NOTHING && continue
                push!(eqs_ics, subk[i] ~ ik[i])
                buffer[i] = v[i]
            end
            op[ik] = if all(SU.isconst, buffer)
                BSImpl.Const{VartypeT}(unwrap_const.(buffer))
            else
                BSImpl.Const{VartypeT}(buffer)
            end
            continue
        end
        if Symbolics.isarraysymbolic(k)
            for idx in SU.stable_eachindex(k)
                vv = v[idx]
                # `as_atomic_dict_with_defaults` is used to build `op`, which in
                # `build_operating_point` will put `COMMON_NOTHING` for missing
                # entries. Ignore them.
                vv === COMMON_NOTHING && continue
                kk = k[idx]
                subkk = subk[idx]
                ikk = Initial(kk)
                if SU.isconst(vv)
                    push!(eqs_ics, subkk ~ ikk)
                    write_possibly_indexed_array!(op, ikk, vv, COMMON_FALSE)
                else
                    write_possibly_indexed_array!(guesses, kk, vv, COMMON_FALSE)
                    vv = subber(der_subber(vv))
                    push!(eqs_ics, subkk ~ vv)
                end
            end
        else
            v = subber(der_subber(v))
            isequal(subk, v) || push!(eqs_ics, subk ~ v)
        end
    end
    return
end

"""
    $(TYPEDSIGNATURES)

Given `sys` and a list of observed equations `trueobs`, remove all the equations that
directly or indirectly contain a delayed unknown of `sys`.
"""
function filter_delay_equations_variables!(sys::AbstractSystem, trueobs::Vector{Equation})
    is_time_dependent(sys) || return trueobs
    banned_vars = Set{SymbolicT}()
    idxs_to_remove = Int[]
    for (i, eq) in enumerate(trueobs)
        _has_delays(sys, eq.rhs, banned_vars) || continue
        push!(idxs_to_remove, i)
        push!(banned_vars, eq.lhs)
    end
    return deleteat!(trueobs, idxs_to_remove)
end

"""
    $(TYPEDSIGNATURES)

Check if the expression `ex` contains a delayed unknown of `sys` or a term in
`banned`.
"""
function _has_delays(sys::AbstractSystem, ex, banned)
    # Delayed unknowns can only occur in DDEs, and `banned` only accumulates
    # entries once a delay has been found.
    if !is_dde(sys) && isempty(banned)
        return false
    end
    return _has_delays!(Base.IdSet{SymbolicT}(), sys, ex, banned)
end

function _has_delays!(seen::Base.IdSet{SymbolicT}, sys::AbstractSystem, ex, banned)
    ex = unwrap(ex)
    ex in banned && return true
    if symbolic_type(ex) == NotSymbolic()
        if is_array_of_symbolics(ex)
            return any(x -> _has_delays!(seen, sys, x, banned), ex)
        end
        return false
    end
    iscall(ex) || return false
    ex in seen && return false
    op = operation(ex)
    args = arguments(ex)
    result = if iscalledparameter(ex)
        any(x -> _has_delays!(seen, sys, x, banned), args)
    elseif issym(op) && length(args) == 1 && is_variable(sys, op(get_iv(sys))) &&
            iscall(args[1]) && get_iv(sys) in SU.search_variables(args[1])
        true
    else
        any(x -> _has_delays!(seen, sys, x, banned), args)
    end
    result || push!(seen, ex)
    return result
end

@static if isdefined(SciMLBase, :RemakeInitializationDataContext)
    function SciMLBase.remake_initialization_data(
            sys::AbstractSystem, odefn, u0, t0, p, newu0, newp,
            ::SciMLBase.RemakeInitializationDataContext
        )
        _remake_initialization_data_impl(sys, odefn, u0, t0, p, newu0, newp)
    end
else
    function SciMLBase.remake_initialization_data(
            sys::AbstractSystem, odefn, u0, t0, p, newu0, newp
        )
        _remake_initialization_data_impl(sys, odefn, u0, t0, p, newu0, newp)
    end
end

function _remake_initialization_data_impl(
        sys::AbstractSystem, odefn, u0, t0, p, newu0, newp
    )
    if u0 === missing && p === missing
        return odefn.initialization_data
    end

    oldinitdata = odefn.initialization_data

    # We _always_ build initialization now. So if we didn't build  it before, don't do
    # it now
    oldinitdata === nothing && return nothing
    meta = oldinitdata.metadata
    meta isa InitializationMetadata || return oldinitdata

    if !(eltype(u0) <: Pair) && !(eltype(p) <: Pair)
        oldinitprob = oldinitdata.initializeprob
        oldinitprob === nothing && return nothing

        reconstruct_fn = meta.oop_reconstruct_u0_p
        # the history function doesn't matter because `reconstruct_fn` is only going to
        # update the values of parameters, which aren't time dependent. The reason it
        # is called is because `Initial` parameters are calculated from the corresponding
        # state values.
        history_fn = is_time_dependent(sys) && !is_markovian(sys) ? Returns(newu0) : nothing
        new_initu0,
            new_initp = reconstruct_fn(
            ProblemState(; u = newu0, p = newp, t = t0, h = history_fn), oldinitprob
        )
        if oldinitprob.f.resid_prototype === nothing
            newf = oldinitprob.f
        else
            newf = remake(
                oldinitprob.f;
                resid_prototype = calculate_resid_prototype(
                    length(oldinitprob.f.resid_prototype), new_initu0, new_initp
                )
            )
        end
        initprob = remake(oldinitprob; f = newf, u0 = new_initu0, p = new_initp)
        return @set oldinitdata.initializeprob = initprob
    end

    dvs = flat_unknowns(sys)
    ps = parameters(sys)
    if eltype(u0) <: Pair
        if u0 isa Union{AbstractArray, Tuple}
            u0 = Dict(u0)
        end
        if keytype(u0) === Any || keytype(u0) <: Symbol
            u0 = anydict(u0)
            symbols_to_symbolics!(sys, u0)
        end
    else
        u0 = to_varmap(u0, dvs)
        symbols_to_symbolics!(sys, u0)
    end
    u0map = as_atomic_dict_with_defaults(Dict{SymbolicT, SymbolicT}(u0), COMMON_NOTHING)
    if eltype(p) <: Pair
        if p isa Union{AbstractArray, Tuple}
            p = Dict(p)
        end
        if keytype(p) === Any || keytype(p) <: Symbol
            p = anydict(p)
            symbols_to_symbolics!(sys, p)
        end
    else
        p = to_varmap(p, ps)
        symbols_to_symbolics!(sys, p)
    end
    pmap = as_atomic_dict_with_defaults(Dict{SymbolicT, SymbolicT}(p), COMMON_NOTHING)
    op = merge!(u0map, pmap)
    guesses = SymmapT()
    use_scc = true
    initialization_eqs = Equation[]

    left_merge!(op, meta.op)
    filter!(Base.Fix2(!==, COMMON_NOTHING) ∘ last, op)
    merge!(guesses, meta.guesses)
    use_scc = meta.use_scc
    initialization_eqs = meta.additional_initialization_eqs
    time_dependent_init = meta.time_dependent_init

    if t0 === nothing && is_time_dependent(sys)
        t0 = 0.0
    end

    floatT = float_type_from_varmap(op)
    u0_constructor = get_u0_constructor(identity, typeof(newu0), floatT, false)
    p_constructor = get_p_constructor(identity, typeof(newu0), floatT)
    # `remake` has no `verbose` keyword, so use the verbosity stored on the system.
    opts = SciMLProblemOptions(
        sys;
        fn_opts = SciMLFunctionOptions(), floatT, u0_constructor, p_constructor,
        verbose = _system_verbosity(sys),
        use_scc, initialization_eqs, time_dependent_init, allow_incomplete = true,
        check_initialization_units = false, missing_guess_value = meta.missing_guess_value,
        circular_dependency_max_cycle_length = length(all_symbols(sys)),
    )
    kws = maybe_build_initialization_problem(
        sys, SciMLBase.isinplace(odefn), op, t0, guesses, opts;
        specialize = initialization_specialization(SciMLBase.specialization(typeof(odefn)))
    )

    odefn = remake(odefn; kws...)
    return SciMLBase.remake_initialization_data(sys, odefn, newu0, t0, newp, newu0, newp)
end

promote_type_with_nothing(::Type{T}, ::Nothing) where {T} = T
promote_type_with_nothing(::Type{T}, ::StaticVector{0}) where {T} = T
function promote_type_with_nothing(::Type{T}, ::AbstractArray{T2}) where {T, T2}
    return promote_type(T, T2)
end
function promote_type_with_nothing(::Type{T}, p::MTKParameters) where {T}
    return promote_type_with_nothing(promote_type_with_nothing(T, p.tunable), p.initials)
end
function promote_type_with_nothing(
        ::Type{T}, p::SciMLBase.DespecializedParameters
    ) where {T}
    return promote_type_with_nothing(T, SciMLBase.unwrap_parameters(p))
end

promote_with_nothing(::Type, ::Nothing) = nothing
promote_with_nothing(::Type, x::StaticVector{0}) = x
promote_with_nothing(::Type{T}, x::AbstractArray{T}) where {T} = x
function promote_with_nothing(::Type{T}, x::AbstractArray{T2}) where {T, T2}
    if ArrayInterface.ismutable(x)
        y = similar(x, T)
        copyto!(y, x)
        return y
    else
        yT = similar_type(x, T)
        return yT(x)
    end
end
function promote_with_nothing(::Type{T}, p::MTKParameters) where {T}
    tunables = promote_with_nothing(T, p.tunable)
    p = SciMLStructures.replace(SciMLStructures.Tunable(), p, tunables)
    initials = promote_with_nothing(T, p.initials)
    p = SciMLStructures.replace(SciMLStructures.Initials(), p, initials)
    for i in eachindex(p.caches)
        if eltype(p.caches[i]) <: AbstractFloat
            @reset p.caches[i] = promote_with_nothing(T, p.caches[i])
        end
    end
    return p
end
function promote_with_nothing(::Type{T}, p::SciMLBase.DespecializedParameters) where {T}
    return SciMLBase.DespecializedParameters(
        promote_with_nothing(T, SciMLBase.unwrap_parameters(p))
    )
end

function promote_u0_p(u0, p, t0)
    T = Union{}
    T = promote_type_with_nothing(T, u0)
    T = promote_type_with_nothing(T, p)

    u0 = promote_with_nothing(T, u0)
    p = promote_with_nothing(T, p)
    return u0, p
end

# `remake` gives `u0` the promoted type of its values, so the integer `u0` of a
# `DiscreteProblem` without initialization data (e.g. a pure-jump `JumpProblem`'s) becomes a
# float when a default depends on a float parameter. Keep the problem's integer type.
keep_integer_u0_eltype(prob, u0, newu0) = newu0
function keep_integer_u0_eltype(prob::DiscreteProblem, u0, newu0::AbstractArray{<:AbstractFloat})
    eltype(u0) <: Pair || return newu0
    T = eltype(state_values(prob))
    T <: Integer || return newu0
    return promote_with_nothing(T, newu0)
end

@static if isdefined(SciMLBase, :LateBindingUpdateU0PContext)
    function SciMLBase.late_binding_update_u0_p(
            prob, sys::AbstractSystem, u0, p, t0, newu0, newp,
            ctx::SciMLBase.LateBindingUpdateU0PContext
        )
        return _late_binding_update_u0_p_impl(prob, sys, u0, p, t0, newu0, newp)
    end
else
    function SciMLBase.late_binding_update_u0_p(
            prob, sys::AbstractSystem, u0, p, t0, newu0, newp
        )
        return _late_binding_update_u0_p_impl(prob, sys, u0, p, t0, newu0, newp)
    end
end

function _late_binding_update_u0_p_impl(
        prob, sys::AbstractSystem, u0, p, t0, newu0, newp
    )
    # We originally called `supports_initialization` but this does not
    # infer, since we can return different types depending on the branch.
    # Since the presence of jumps, costs or constraints rules out initialization,
    # we check against `JumpProblem`, `OptimizationProblem` and `BVProblem`.
    # supports_initialization(sys) || return newu0, newp
    prob isa JumpProblem && return newu0, newp
    prob isa OptimizationProblem && return newu0, newp
    prob isa BVProblem && return newu0, newp
    prob isa IntervalNonlinearProblem && return newu0, newp
    prob isa LinearProblem && return newu0, newp

    initdata = prob.f.initialization_data
    # Also catches the JumpProblem case
    if initdata === nothing && prob isa Union{ODEProblem, SDEProblem, DiscreteProblem}
        return keep_integer_u0_eltype(prob, u0, newu0), newp
    end

    meta = initdata === nothing ? nothing : initdata.metadata

    newu0, newp = promote_u0_p(newu0, newp, t0)

    # non-symbolic u0 updates initials...
    if eltype(u0) <: Pair
        syms = []
        vals = []
        allsyms = all_symbols(sys)
        for (k, v) in u0
            v === nothing && continue
            (symbolic_type(v) == NotSymbolic() && !is_array_of_symbolics(v)) || continue
            if k isa Symbol
                k2 = symbol_to_symbolic(sys, k; allsyms)
                # if it is returned as-is, there is no match so skip it
                k2 === k && continue
                k = k2
            end
            is_parameter(sys, Initial(k)) || continue
            push!(syms, Initial(k))
            push!(vals, v)
        end
        newp = setp_oop(sys, syms)(newp, vals)
    else
        allsyms = nothing
        # if `p` is not provided or is symbolic
        if p !== missing && !(eltype(p) <: Pair)
            _unwrap_mtk_parameters(p) isa MTKParameters && return newu0, newp
            oldp = parameter_values(prob)
            unwrapped_oldp = _unwrap_mtk_parameters(oldp)
            if unwrapped_oldp isa MTKParameters
                newp = SciMLStructures.replace(
                    SciMLStructures.Tunable(), copy(unwrapped_oldp), newp
                )
                if oldp isa SciMLBase.DespecializedParameters
                    newp = SciMLBase.DespecializedParameters(newp)
                end
            end
            return newu0, newp
        end
        (newu0 === nothing || isempty(newu0)) && return newu0, newp
        initdata === nothing && return newu0, newp
        meta = initdata.metadata
        meta isa InitializationMetadata || return newu0, newp
        newp = p === missing ? copy(newp) : newp

        if length(newu0) != length(prob.u0)
            throw(ArgumentError("Expected `newu0` to be of same length as unknowns ($(length(prob.u0))). Got $(typeof(newu0)) of length $(length(newu0))"))
        end
        newp = meta.set_initial_unknowns!(newp, newu0)
    end

    if eltype(p) <: Pair && !isempty(p)
        syms = []
        vals = []
        if allsyms === nothing
            allsyms = all_symbols(sys)
        end
        for (k, v) in p
            v === nothing && continue
            (symbolic_type(v) == NotSymbolic() && !is_array_of_symbolics(v)) || continue
            if k isa Symbol
                k2 = symbol_to_symbolic(sys, k; allsyms)
                # if it is returned as-is, there is no match so skip it
                k2 === k && continue
                k = k2
            end
            is_parameter(sys, Initial(k)) || continue
            push!(syms, Initial(k))
            push!(vals, v)
        end
        newp = setp_oop(sys, syms)(newp, vals)
    end

    return newu0, newp
end

"""
    $(TYPEDSIGNATURES)

Return the `initializealg` requested for solving `prob`: the solve keyword in `kw` if
present, otherwise the one stored in the problem's keyword arguments, otherwise `nothing`.
"""
function requested_initializealg(prob, kw)
    alg = get(kw, :initializealg, nothing)
    alg === nothing || return alg
    hasproperty(prob, :kwargs) || return nothing
    return get(prob.kwargs, :initializealg, nothing)
end

function SciMLBase.get_updated_symbolic_problem(
        sys::AbstractSystem, prob; u0 = state_values(prob),
        p = parameter_values(prob), kw...
    )
    supports_initialization(sys) || return prob
    initdata = prob.f.initialization_data
    initdata isa SciMLBase.OverrideInitData || return prob
    meta = initdata.metadata
    meta isa InitializationMetadata || return prob
    meta.get_updated_u0 === nothing && return prob
    # The update below only prepares `u0` for initialization. `NoInit` runs none and
    # must start exactly at the given `u0`.
    requested_initializealg(prob, kw) isa SciMLBase.NoInit && return prob

    u0 === nothing && return remake(prob; p)

    t0 = is_time_dependent(prob) ? current_time(prob) : nothing

    unwrapped_p = _unwrap_mtk_parameters(p)
    if unwrapped_p isa MTKParameters
        buffer = unwrapped_p.initials
    else
        buffer = p
    end

    u0 = SciMLBase.promote_u0(u0, buffer, t0)
    u0 = ArrayInterface.restructure(u0, meta.get_updated_u0(prob, initdata.initializeprob))

    return remake(prob; u0, p)
end

"""
    $(TYPEDSIGNATURES)

Check if the given system is an initialization system.
"""
function is_initializesystem(sys::AbstractSystem)
    return has_is_initializesystem(sys) && get_is_initializesystem(sys)
end

"""
Counteracts the CSE/array variable hacks in `symbolics_tearing.jl` so it works with
initialization.

DEPRECATED: use `unhack_system` instead.
"""
function unhack_observed(obseqs, eqs)
    mask = trues(length(obseqs))
    for (i, eq) in enumerate(obseqs)
        mask[i] = Moshi.Match.@match eq.rhs begin
            BSImpl.Term(; f, args) => if f === offset_array
                false
            elseif f === SU.array_literal
                is_scal = true
                for (arri, argi) in zip(SU.stable_eachindex(eq.lhs), Iterators.drop(eachindex(args), 1))
                    is_scal &= isequal(eq.lhs[arri], args[argi])
                    is_scal || break
                end
                !is_scal
            else
                true
            end
            _ => true
        end
    end

    obseqs = obseqs[mask]
    return obseqs, eqs
end

"""
    $TYPEDEF

Default reversible transformation applied to all systems in `mtkcompile` for backward
compatibility.
"""
abstract type UnhackSystemTransformation <: ReversibleTransformations end

function reverse_transformation(sys::AbstractSystem, ::Type{UnhackSystemTransformation})
    return unhack_system(sys)
end

# NOTE:
# 1. Only this MTKBase is loaded. `__mtkcompile` here will remove `UnhackSystemTransformation`
# from the transformations to avoid it becoming an infinite loop. `unhack_system` also
# checks to make sure it doesn't rerun itself.
#
# 2. This MTKBase + old MTKTearing + old MTK: MTKTearing will anyway do its own array
# observed equations and remove them in `unhack_system`. The `UnhackSystemTransformation`
# added in `__mtkcompile` will run `unhack_system` in `reverse_all_default_reversible_transformations`.
#
# 3. This MTKBase + new MTKTearing + old MTK: MTKTearing doesn't implement `unhack_system`
# anymore and removes `UnhackSystemTransformation`. MTKTearing's own reversible transformations
# will run as intended. Calls to `unhack_system` from MTK will not early-exit.
#
# 4. This MTKBase + new MTKTearing + new MTK: `unhack_system` is never called and
# `UnhackSystemTransformation` is not present post-`mtkcompile`.

function remove_unhack_system_transformation(sys::AbstractSystem)
    return filter_reversible_transformations(
        tf -> tf !== UnhackSystemTransformation, sys
    )::System
end

"""
    unhack_system(sys::AbstractSystem)

Given a system, remove any codegen oddities applied to it. This is typically used as a
precursor to generating the initialization system. It is the successor of the now
deprecated `unhack_observed`.

DEPRECATED: See `with_reversible_transformation` and the reversible transformation API.
"""
function unhack_system(sys)
    # See note above
    tfs = getmetadata(sys, ReversibleTransformations, [])::Vector{Any}
    for tf in tfs
        tf === UnhackSystemTransformation && return sys
    end
    return reverse_all_default_reversible_transformations(sys)
end

function UnknownsInTimeIndependentInitializationError(eq, non_params)
    return ArgumentError(
        """
        Initialization equations for time-independent systems can only contain parameters. \
        Found $non_params in $eq. If the equations refer to the initial guess for unknowns, \
        use the `Initial` operator.
        """
    )
end
