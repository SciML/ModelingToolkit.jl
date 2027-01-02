const REPEATED_SIMPLIFICATION_MESSAGE = "Structural simplification cannot be applied to a completed system. Double simplification is not allowed."

struct RepeatedStructuralSimplificationError <: Exception end

function Base.showerror(io::IO, e::RepeatedStructuralSimplificationError)
    return print(io, REPEATED_SIMPLIFICATION_MESSAGE)
end

function canonicalize_io(iovars, type::String)
    iobuffer = OrderedSet{SymbolicT}()
    arrsyms = AtomicArrayDict{OrderedSet{SymbolicT}}()
    for var in iovars
        sh = SU.shape(var)
        if SU.is_array_shape(sh)
            if sh isa SU.ShapeVecT
                union!(iobuffer, vec(collect(var)::Array{SymbolicT})::Vector{SymbolicT})
                continue
            end
            throw(
                ArgumentError(
                    """
                    All $(type)s must have known shape. Found $var with unknown shape.
                    """
                )
            )
        end
        arr, isarr = split_indexed_var(var)
        if isarr
            tmp = get!(OrderedSet{SymbolicT}, arrsyms, arr)
            push!(tmp, var)
        end
        push!(iobuffer, var)
    end

    for (k, v) in arrsyms
        if !symbolic_has_known_size(k)
            throw(
                ArgumentError(
                    """
                    All $(type)s must have known shape. Found $k with unknown shape.
                    """
                )
            )
        end
        if type != "output" && length(k) != length(v)
            throw(
                ArgumentError(
                    """
                    Part of an array variable cannot be made an $type. The entire array must be \
                    an $type. Found $k which has $(length(v)) elements out of $(length(k)) in \
                    the $(type)s. Either pass all scalarized elements in sorted order as $(type)s \
                    or simply pass $k as an $type.
                    """
                )
            )
        end
        if type != "output" && !isequal(vec(collect(k)::Array{SymbolicT})::Vector{SymbolicT}, collect(v))
            throw(
                ArgumentError(
                    """
                    Elements of scalarized array variables must be in sorted order in $(type)s. \
                    Either pass all scalarized elements in sorted order as $(type)s \
                    or simply pass $k as an $type.
                    """
                )
            )
        end
    end

    return iobuffer
end

"""
$(SIGNATURES)

Compile the given system into a form that ModelingToolkitBase can generate code for. Also
performs order reduction for ODEs and handles simple discrete/implicit-discrete systems.

The returned system is a new system; `sys` is not modified. A system can only be compiled
once — calling `mtkcompile` on an already-compiled system throws
`RepeatedStructuralSimplificationError`.

# Arguments

- `sys`: The [`System`](@ref) to compile. It must not already be compiled.

# Keyword Arguments

- `inputs`: Variables to treat as inputs. They are converted to parameters and are allowed
  to be unconnected, permitting models where `n_unknowns = n_equations - n_inputs`. Array
  variables must have known shape and be passed either whole or fully scalarized in sorted
  order. If a `Flow` variable of one of the system's own top-level connectors (including
  connector-array elements or a connector nested in one) is listed here, that connector
  has the default `0 ~ flow` equations for all its flow variables (including whole arrays)
  omitted, even when it is connected inside the model.
  Flows of subcomponents' connectors are unaffected.
- `outputs`: Variables to treat as outputs of the compiled system. A `Flow` variable of
  one of the system's own top-level connectors (including connector-array elements or a
  connector nested in one) causes MTK to omit the default `0 ~ flow` equations for all
  flow variables (including whole arrays) of its owning connector, even when connected
  inside the model. Explicit connection equations and child connectors' zero-flow
  equations are still generated. Flows of subcomponents' connectors
  are unaffected. Potential outputs leave the default zero-flow equations unchanged. Flow
  inputs or outputs on connectors containing stream variables, including in nested
  connectors, throw an error.
- `disturbance_inputs`: Inputs that represent disturbances. Like `inputs`, they are
  converted to parameters and excluded from the equation/unknown balance check. A `Flow`
  variable of one of the system's own top-level connectors (including connector-array
  elements or a connector nested in one) causes MTK to omit the default `0 ~ flow`
  equations for all flow variables (including whole arrays) of its owning connector, even
  when connected inside the model. Flows of subcomponents' connectors are unaffected.
- `fully_determined = true`: Whether to throw an error when the system is unbalanced, i.e.
  when the number of equations differs from the number of unknowns after `inputs` and
  `disturbance_inputs` have been removed. Passing `false` (or `nothing`) skips the balance
  check, but a top-level connector flow listed in `outputs` and not also in `inputs`
  or `disturbance_inputs` must still appear in an equation.
- `additional_passes = ()`: A collection of functions applied to the system, in order,
  after the built-in compilation passes have run. Each takes and returns a system.
- `split = true`: Whether the compiled system uses the split parameter representation,
  which stores parameters in type-homogeneous buffers indexed by an `IndexCache`. Pass
  `false` to use a flat parameter vector instead.
- `homotopy = true`: Whether Modelica [`homotopy`](@ref)`(actual, simplified)` operators
  are kept for lowering to a continuation solve. Pass `false` to replace every such node
  by its `actual` branch before compilation: the generated code then contains only
  `actual` (the `simplified` expression is never emitted), problem construction never
  selects a `SciMLBase.HomotopyProblem`, and the initialization and event affect systems
  derived from the compiled system are compiled the same way. Use this for targets that
  cannot lower to a continuation solver. See [`strip_homotopy`](@ref).
- `verbose = nothing`: Controls diagnostic output during compilation. Accepts an
  [`MTKVerbosity`](@ref) specifier, a `SciMLLogging` preset (`None()`, `Minimal()`,
  `Standard()`, `Detailed()`, `All()`), or a `Bool` (`true` is equivalent to
  `Standard()`, `false` to `None()`). `nothing` uses the verbosity stored on `sys` by
  `System(...; verbose)`, or `Standard()` if there is none. The compiled system stores
  the result. Functions in `additional_passes` can read it with
  `getmetadata(sys, ModelingToolkitBase.MTKVerbosityCtx, MTKVerbosity())`.
- `print_underconstrained_variables = nothing`: (deprecated) Use the
  `underconstrained_variables` toggle of `verbose` instead. When explicitly passed, it
  overrides that toggle.

Remaining keyword arguments are forwarded to the internal compilation passes.

# Returns

A new, completed [`System`](@ref) suitable for code generation and problem construction.

# Examples

```julia
using ModelingToolkit
using ModelingToolkit: t_nounits as t, D_nounits as D

@variables x(t) y(t)
@parameters τ

# `y` is eliminated as an observed variable of the compiled system
sys = System([D(x) ~ (y - x) / τ, y ~ 2x], t; name = :sys)
csys = mtkcompile(sys)

unknowns(csys)  # [x(t)]
observed(csys)  # [y(t) ~ 2x(t)]
```
"""
function mtkcompile(
        sys::System; additional_passes = (),
        inputs = SymbolicT[], outputs = SymbolicT[],
        disturbance_inputs = SymbolicT[],
        split = true, homotopy = true, verbose = nothing,
        print_underconstrained_variables = nothing, kwargs...
    )
    verbose = verbose === nothing ? _system_verbosity(sys) : _process_verbose_param(verbose)
    verbose = _deprecated_override_toggle(
        verbose, print_underconstrained_variables, :print_underconstrained_variables,
        :mtkcompile, :underconstrained_variables => InfoLevel
    )
    isscheduled(sys) && throw(RepeatedStructuralSimplificationError())
    # Canonicalize types of arguments to prevent repeated compilation of inner methods.
    inputs = canonicalize_io(unwrap_vars(inputs), "input")
    outputs = canonicalize_io(unwrap_vars(outputs), "output")
    disturbance_inputs = canonicalize_io(unwrap_vars(disturbance_inputs), "disturbance input")
    all_inputs = isempty(disturbance_inputs) ? inputs :
        isempty(inputs) ? disturbance_inputs : union(inputs, disturbance_inputs)
    sys, boundary_outputs, boundary_flows = _open_boundary_connectors(sys, all_inputs, outputs)
    warn_unbalanced_connectors(sys, verbose)
    if !homotopy
        sys = strip_homotopy(sys)
    end

    # For backward compatibility with old ModelingToolkit which does not
    # integrate with the reversible transformation API.
    sys = with_reversible_transformation(sys, UnhackSystemTransformation)

    newsys = try
        _mtkcompile(
            sys;
            inputs, outputs, disturbance_inputs, additional_passes, verbose, boundary_flows,
            kwargs...
        )
    catch err
        if !isempty(boundary_outputs) && nameof(typeof(err)) in UNBALANCED_SYSTEM_EXCEPTIONS &&
                _toggle_enabled(verbose, :unbalanced_connector)
            context = join(
                map(boundary_outputs) do path
                    "The default zero-flow equations of connector `$(join(path, NAMESPACE_SEPARATOR))` were omitted because its flow is listed as an output."
                end, "\n"
            )
            @info context
        end
        rethrow()
    end
    # Diagnostics that have no `verbose` keyword (passes, `remake`, ...) read this value
    # with `_system_verbosity`.
    newsys = _set_system_verbosity(newsys, verbose)
    for pass in additional_passes
        newsys = pass(newsys)
    end
    # a pass can return a system without this metadata
    newsys = _set_system_verbosity(newsys, verbose)
    if getmetadata(sys, BoundaryConnectors, nothing) !== nothing
        sys = setmetadata(sys, BoundaryConnectors, nothing)
    end
    @reset newsys.parent = toggle_namespacing(sys, false)
    # Record the choice so systems derived from `newsys` (initialization system, event
    # affect systems) are compiled with the same `homotopy` setting.
    if !homotopy
        newsys = setmetadata(newsys, HomotopyCtx, false)
    end
    # Singular systems may end up with parameter-only equations, which shouldn't error on `complete`
    newsys = complete(newsys; split, allow_parameter_eqs = true)
    return newsys
end

"""
    $(TYPEDSIGNATURES)

The unknowns of `sys` in the layout of a problem's state vector `u`. Array unknowns
contribute one entry per element, so `u` stays flat even when `sys` has not been scalarized
by `mtkcompile`; the generated code then reconstructs each array unknown as a view into
`u`.
"""
flat_unknowns(sys::AbstractSystem) = scalarized_vars(unknowns(sys))

function scalarized_vars(vars)
    scal = SymbolicT[]
    for var in vars
        # A struct variable looks scalar by shape, so expand it into its leaves here.
        if Symbolics.issymstruct(var)
            append!(scal, record_leaves(var))
            continue
        end
        if !SU.is_array_shape(SU.shape(var))
            push!(scal, var)
            continue
        end
        for i in SU.stable_eachindex(var)
            el = var[i]
            # An array of records looks like a plain array by shape, so each element is
            # itself a record and has to be expanded into its own leaves.
            if Symbolics.issymstruct(el)
                append!(scal, record_leaves(el))
            else
                push!(scal, el)
            end
        end
    end
    return scal
end

function _mtkcompile(
        sys::AbstractSystem; verbose::MTKVerbosity = DEFAULT_MTK_VERBOSE,
        boundary_flows = SymbolicT[], kwargs...
    )
    check_boundary_flows = let flows = boundary_flows
        expanded -> _check_boundary_flow_outputs(expanded, flows)
    end
    # Extract poissonians to jumps first (before checking for existing jumps)
    if !isempty(poissonians(sys))
        sys = extract_poissonians_to_jumps(sys; kwargs...)
    end

    # For systems with jumps, skip full structural simplification to preserve
    # variables that only appear in jumps.
    if !isempty(jumps(sys))
        isempty(boundary_flows) || _check_boundary_flow_outputs(expand_connections(sys), boundary_flows)
        # If brownians are present, extract them to noise_eqs for SDEProblem construction.
        # If noise_eqs is already set, return as-is (no need to convert).
        if !isempty(brownians(sys))
            return extract_brownians_to_noise_eqs(sys)
        end
        return sys
    end

    # For non-jump systems, convert noise_eqs to brownians for simplification
    if has_noise_eqs(sys) && get_noise_eqs(sys) !== nothing
        sys = noise_to_brownians(sys; names = :αₘₜₖ)
    end
    if !has_some_equations(sys) && !is_time_dependent(sys) && !_iszero(cost(sys))
        isempty(boundary_flows) || _check_boundary_flow_outputs(expand_connections(sys), boundary_flows)
        return simplify_optimization_system(sys; verbose, kwargs...)::System
    end
    if !isempty(brownians(sys))
        return simplify_sde_system(sys; verbose, check_boundary_flows, kwargs...)
    end
    return __mtkcompile(sys; verbose, check_boundary_flows, kwargs...)
end

function __mtkcompile(
        sys::AbstractSystem;
        inputs::OrderedSet{SymbolicT} = OrderedSet{SymbolicT}(),
        outputs::OrderedSet{SymbolicT} = OrderedSet{SymbolicT}(),
        disturbance_inputs::OrderedSet{SymbolicT} = OrderedSet{SymbolicT}(),
        fully_determined = true, verbose::MTKVerbosity = DEFAULT_MTK_VERBOSE,
        check_boundary_flows = identity, kwargs...
    )
    sys = expand_connections(sys)
    check_boundary_flows(sys)
    sys = discrete_unknowns_to_parameters(sys)
    sys = discover_globalscoped(sys)
    sys = apply_limited_lowering(sys)
    flat_dvs = scalarized_vars(unknowns(sys))
    original_vars = Set{SymbolicT}(flat_dvs)
    eqs = flatten_equations(equations(sys))
    all_dvs = Set{SymbolicT}()
    for eq in eqs
        SU.search_variables!(all_dvs, eq; is_atomic = OperatorIsAtomic{Union{Initial, Pre}}())
    end
    _all_dvs = Set{SymbolicT}()
    for v in all_dvs
        if Symbolics.isarraysymbolic(v)
            for i in SU.stable_eachindex(v)
                push!(_all_dvs, v[i])
            end
        else
            push!(_all_dvs, v)
        end
    end
    original_obs = observed(sys)
    for eq in original_obs
        delete!(original_vars, eq.lhs)
        delete!(all_dvs, eq.lhs)
        arr, isarr = split_indexed_var(eq.lhs)
        isarr || continue
        delete!(original_vars, arr)
        delete!(all_dvs, arr)
    end
    all_dvs = _all_dvs
    filter!(all_dvs) do v
        v in original_vars || split_indexed_var(v)[1] in original_vars
    end

    new_binds = copy(parent(bindings(sys)))
    new_ics = copy(initial_conditions(sys))
    for unused in setdiff(original_vars, all_dvs)
        arr, isarr = split_indexed_var(unused)
        arr in all_dvs && continue
        delete!(new_binds, arr)
        delete!(new_ics, arr)
    end

    setdiff!(all_dvs, inputs, disturbance_inputs)
    if fully_determined === nothing
        fully_determined = false
    end
    if fully_determined && length(eqs) > length(all_dvs)
        throw(
            ExtraEquationsSystemException(
                """
                The system is unbalanced. There are $(length(eqs)) equations and \
                $(length(all_dvs)) unknowns.
                """
            )
        )
    elseif fully_determined && length(eqs) < length(all_dvs)
        throw(
            ExtraVariablesSystemException(
                """
                The system is unbalanced. There are $(length(eqs)) equations and \
                $(length(all_dvs)) unknowns. This may also be a high-index DAE, which \
                ModelingToolkitBase.jl cannot handle. Consider using ModelingToolkit.jl to \
                simplify this system.
                """
            )
        )
    end

    flat_dvs = collect(all_dvs)
    has_derivatives = any(hasderiv, eqs)
    has_shifts = any(hasshift, eqs)
    if has_derivatives && has_shifts
        throw(
            HybridSystemNotSupportedException(
                """
                ModelingToolkitBase.jl cannot simplify systems with both `Shift` and \
                `Differential` operators.
                """
            )
        )
    end
    # Nonlinear system
    if !has_derivatives && !has_shifts
        obseqs = copy(original_obs)
        get_trivial_observed_equations!(Equation[], eqs, obseqs, all_dvs, nothing)
        map!(eq -> Symbolics.COMMON_ZERO ~ (eq.rhs - eq.lhs), eqs, eqs)
        observables = Set{SymbolicT}()
        for eq in obseqs
            push!(observables, eq.lhs)
        end
        setdiff!(flat_dvs, observables)
        sys = remove_unhack_system_transformation(sys)
        tf = add_array_observed!(obseqs, flat_dvs)
        sys = with_reversible_transformation(sys, tf)
        obseqs = topsort_equations(sys, obseqs, [eq.lhs for eq in obseqs]; verbose)
        new_ps = [get_ps(sys); collect(inputs)]
        @reset sys.eqs = eqs
        @reset sys.unknowns = flat_dvs
        @reset sys.observed = obseqs
        @reset sys.ps = new_ps
        @reset sys.inputs = inputs
        @reset sys.outputs = outputs
        return sys
    end
    iv = get_iv(sys)::SymbolicT
    total_sub = Dict{SymbolicT, SymbolicT}()
    subst = SU.Substituter{false}(total_sub, SU.default_substitute_filter)
    obseqs = copy(original_obs)
    if has_derivatives
        D = Differential(iv)

        diffeq_idxs = isdiffeq.(eqs)
        diffeqs = eqs[diffeq_idxs]
        alg_eqs = eqs[.!diffeq_idxs]
        for i in eachindex(diffeqs)
            eq = diffeqs[i]
            var, order = Moshi.Match.@match eq.lhs begin
                BSImpl.Term(; f, args) && if f isa Differential end => (args[1], f.order::Int)
            end

            @assert order >= 1
            # Simple order reduction
            cur = var
            for i in 1:(order - 1)
                lhs = D(cur)
                rhs = default_toterm(lhs)
                push!(diffeqs, lhs ~ rhs)
                cur = rhs
            end

            diffeqs[i] = D(cur) ~ eq.rhs
        end
    else
        # The "most differentiated" variable in `x(k) ~ x(k - 1) + x(k - 2)` is `x(k)`.
        # To find how many times it is "differentiated", find the lowest shift.
        lowest_shift = Dict{SymbolicT, Int}()
        varsbuf = Set{SymbolicT}()
        for eq in eqs
            SU.search_variables!(varsbuf, eq.lhs; is_atomic = OperatorIsAtomic{Shift}())
            SU.search_variables!(varsbuf, eq.rhs; is_atomic = OperatorIsAtomic{Shift}())
        end
        for v in varsbuf
            Moshi.Match.@match v begin
                BSImpl.Term(; f, args) && if f isa Shift end => begin
                    if f.steps > 0
                        throw(
                            ArgumentError(
                                """
                                Positive shifts are disallowed in unsimplified equations. Found $v.
                                """
                            )
                        )
                    end
                    var = args[1]
                    lowest_shift[var] = min(get(lowest_shift, var, 0), f.steps)
                end
                _ => nothing
            end
        end

        # "differential" equations are ones with shifted variables on the LHS
        diffeq_idxs = falses(length(eqs))
        for i in eachindex(eqs)
            eq = eqs[i]
            if eq.lhs in all_dvs && !haskey(lowest_shift, eq.lhs)
                lowest_shift[eq.lhs] = 0
            end
            diffeq_idxs[i] = get(lowest_shift, eqs[i].lhs, typemax(Int)) <= 0
        end
        # They actually become observed.
        append!(obseqs, eqs[diffeq_idxs])
        alg_eqs = eqs[.!diffeq_idxs]
        diffeqs = Equation[]
        for (var, order) in lowest_shift
            order = -order
            @assert order >= 0
            # A variable shifted back `order` times requires `order` elements of
            # history.
            for i in 1:order
                lhs = Shift(iv, 1)(default_toterm(Shift(iv, -i)(var)))
                rhs = default_toterm(Shift(iv, -i + 1)(var))
                push!(diffeqs, lhs ~ rhs)
                total_sub[Shift(iv, -i)(var)] = default_toterm(Shift(iv, -i)(var))
            end
        end

        _obseqs = topsort_equations(sys, obseqs, collect(all_dvs); check = false, verbose)
        _algeqs = setdiff!(obseqs, _obseqs)
        for i in eachindex(_algeqs)
            _algeqs[i] = Symbolics.COMMON_ZERO ~ _algeqs[i].rhs - _algeqs[i].lhs
        end
        obseqs = _obseqs
        append!(alg_eqs, _algeqs)
    end

    # Substitute derivatives used in RHS of equations
    for eq in diffeqs
        total_sub[eq.lhs] = eq.rhs
    end
    for i in eachindex(diffeqs)
        eq = diffeqs[i]
        diffeqs[i] = eq.lhs ~ fixpoint_sub(eq.rhs, total_sub)
    end
    diffvars = SymbolicT[]
    # Store fixpoint subbed mapping
    for eq in diffeqs
        total_sub[eq.lhs] = eq.rhs
        push!(
            diffvars, Moshi.Match.@match eq.lhs begin
                BSImpl.Term(; args) => args[1]
            end
        )
    end
    get_trivial_observed_equations!(diffeqs, alg_eqs, obseqs, all_dvs, iv)
    for i in eachindex(alg_eqs)
        eq = alg_eqs[i]
        alg_eqs[i] = 0 ~ subst(eq.rhs - eq.lhs)
    end
    for i in eachindex(obseqs)
        eq = obseqs[i]
        obseqs[i] = eq.lhs ~ subst(eq.rhs)
    end
    alg_vars = setdiff!(flat_dvs, diffvars, [eq.lhs for eq in obseqs], inputs, disturbance_inputs)

    new_eqs = [diffeqs; alg_eqs]
    new_dvs = [diffvars; alg_vars]
    new_ps = [get_ps(sys); collect(inputs)]

    sys = remove_unhack_system_transformation(sys)
    tf = add_array_observed!(obseqs, new_dvs)
    sys = with_reversible_transformation(sys, tf)
    obseqs = topsort_equations(sys, obseqs, [eq.lhs for eq in obseqs]; verbose)

    for eq in new_eqs
        if SU.query(eq.rhs) do v
                Moshi.Match.@match v begin
                    BSImpl.Term(; f) && if f isa Union{Differential, Shift} end => true
                    _ => false
                end
            end
            throw(
                ArgumentError(
                    """
                    ModelingToolkitBase.jl is unable to simplify such systems. Encountered \
                    derivative in RHS of equation $eq. Please consider using ModelingToolkit.jl \
                    for such systems.
                    """
                )
            )
        end
    end

    dummy_sub = Dict{SymbolicT, SymbolicT}()
    for eq in diffeqs
        dummy_sub[eq.lhs] = eq.rhs
    end
    var_sccs = [collect(eachindex(new_eqs))]
    schedule = Schedule(var_sccs, dummy_sub)

    @reset sys.eqs = new_eqs
    @reset sys.observed = obseqs
    @reset sys.unknowns = new_dvs
    @reset sys.ps = new_ps
    @reset sys.inputs = inputs
    @reset sys.outputs = outputs
    @reset sys.schedule = schedule
    @reset sys.isscheduled = true
    @reset sys.bindings = new_binds
    @reset sys.initial_conditions = new_ics
    return sys
end

"""
    $TYPEDSIGNATURES

For explicit algebraic equations in `algeqs`, find ones where the RHS is a function of
differential variables or other observed variables. These equations are removed from
`algeqs` and appended to `obseqs`. The process runs iteratively until a fixpoint is
reached.
"""
function get_trivial_observed_equations!(
        diffeqs::Vector{Equation}, algeqs::Vector{Equation},
        obseqs::Vector{Equation}, all_dvs::Set{SymbolicT},
        @nospecialize(iv::Union{SymbolicT, Nothing})
    )
    # Maximum number of times to loop over all algebraic equations
    maxiters = 100
    # Whether it's worth doing another loop, or we already reached a fixpoint
    active = true

    current_observed = Set{SymbolicT}()
    for eq in obseqs
        push!(current_observed, eq.lhs)
    end
    diffvars = Set{SymbolicT}()
    for eq in diffeqs
        push!(
            diffvars, Moshi.Match.@match eq.lhs begin
                BSImpl.Term(; f, args) && if f isa Union{Shift, Differential} end => args[1]
            end
        )
    end
    # Incidence information
    vars_in_each_algeq = Set{SymbolicT}[]
    sizehint!(vars_in_each_algeq, length(algeqs))
    for eq in algeqs
        buffer = Set{SymbolicT}()
        SU.search_variables!(buffer, eq.rhs)
        # We only care for variables
        intersect!(buffer, all_dvs)
        # If `eq.lhs` is only dependent on differential or other observed variables,
        # we can tear it. So we don't care about those either.
        setdiff!(buffer, diffvars)
        setdiff!(buffer, current_observed)
        if iv isa SymbolicT
            delete!(buffer, iv)
        end
        push!(vars_in_each_algeq, buffer)
    end
    # Algebraic equations that we still consider for elimination
    active_alg_eqs = trues(length(algeqs))
    # The number of equations we're considering for elimination
    candidate_eqs_count = length(algeqs)
    # Algebraic equations that we still consider algebraic
    alg_eqs_mask = trues(length(algeqs))
    # Observed variables added by this process
    new_observed_variables = Set{SymbolicT}()
    while active && maxiters > 0 && candidate_eqs_count > 0
        # We've reached a fixpoint unless the inner loop adds an observed equation
        active = false
        for i in eachindex(algeqs)
            # Ignore if we're not considering this for elimination or it is already eliminated
            active_alg_eqs[i] || continue
            alg_eqs_mask[i] || continue
            eq = algeqs[i]
            candidate_var = eq.lhs
            # LHS must be an unknown and must not be another observed
            if !(candidate_var in all_dvs) || candidate_var in new_observed_variables
                active_alg_eqs[i] = false
                candidate_eqs_count -= 1
                continue
            end
            # Remove newly added observed variables
            vars_in_algeq = vars_in_each_algeq[i]
            setdiff!(vars_in_algeq, new_observed_variables)
            # If the incidence is empty, it is a function of observed and diffvars
            isempty(vars_in_algeq) || continue

            # We added an observed equation, so we haven't reached a fixpoint yet
            active = true
            push!(new_observed_variables, candidate_var)
            push!(obseqs, eq)
            # This is no longer considered for elimination
            active_alg_eqs[i] = false
            candidate_eqs_count -= 1
            # And is no longer algebraic
            alg_eqs_mask[i] = false
        end
        # Safeguard against infinite loops, because `while true` is potentially dangerous
        maxiters -= 1
    end

    return keepat!(algeqs, alg_eqs_mask)
end

function offset_array(origin, arr)
    if all(isone, origin)
        return arr
    end
    return Origin(origin)(arr)
end

@register_array_symbolic offset_array(origin::Any, arr::AbstractArray) begin
    size = size(arr)
    eltype = eltype(arr)
    ndims = ndims(arr)
end

struct ScalarizedArrayObserved <: ReversibleTransformations
    arrvars::Set{SymbolicT}
end

reverse_transformation_during_initialization(::ScalarizedArrayObserved) = false

function add_array_observed!(obseqs::Vector{Equation}, unknowns::Vector{SymbolicT})
    # map of array observed variable (unscalarized) to number of its
    # scalarized terms that appear as observed variables
    arr_obs_occurrences = Dict{SymbolicT, Int}()
    for (i, eq) in enumerate(obseqs)
        lhs = eq.lhs
        rhs = eq.rhs
        unscal, isarr = split_indexed_var(lhs)
        isarr || continue
        cnt = get(arr_obs_occurrences, unscal, 0)
        arr_obs_occurrences[unscal] = cnt + 1
    end

    # count variables in unknowns if they are scalarized forms of variables
    # also present as observed. e.g. if `x[1]` is an unknown and `x[2] ~ (..)`
    # is an observed equation.
    for sym in unknowns
        unscal, isarr = split_indexed_var(sym)
        isarr || continue
        cnt = get(arr_obs_occurrences, unscal, 0)
        iszero(cnt) && continue
        arr_obs_occurrences[unscal] = cnt + 1
    end

    obs_arr_eqs = Equation[]
    arrvars = Set{SymbolicT}()
    for (arrvar, cnt) in arr_obs_occurrences
        cnt == length(arrvar) || continue
        firstind = (first(SU.stable_eachindex(arrvar))::SU.StableIndex{Int}).idxs
        scal_args = Symbolics.SArgsT()
        sizehint!(scal_args, length(arrvar)::Int)
        push!(scal_args, Symbolics.SConst(size(arrvar)))
        for i in SU.stable_eachindex(arrvar)
            push!(scal_args, arrvar[i])
        end
        rhs = Symbolics.STerm(
            SU.array_literal, scal_args;
            type = SU.symtype(arrvar), shape = SU.shape(arrvar)
        )
        if !all(isone, firstind)
            rhs = Symbolics.STerm(
                offset_array,
                Symbolics.SArgsT((Symbolics.SConst(Tuple(firstind)), rhs));
                type = SU.symtype(arrvar), shape = SU.shape(arrvar)
            )
        end
        push!(obs_arr_eqs, arrvar ~ rhs)
        push!(arrvars, arrvar)
    end
    append!(obseqs, obs_arr_eqs)

    return ScalarizedArrayObserved(arrvars)
end

function reverse_transformation(sys::AbstractSystem, tf::ScalarizedArrayObserved)
    obs = copy(observed(sys))
    filter!(eq -> !(eq.lhs in tf.arrvars), obs)
    return @reset sys.observed = obs
end

"""
    _brownians_to_noise_eqs(eqs::Vector{Equation}, brown_vars::Vector)

Extract brownian coefficients from equations and return (new_eqs, noise_eqs).
The brownian terms are removed from the equations and collected into a noise matrix.
This is a helper function used by both `extract_brownians_to_noise_eqs` and
`simplify_sde_system`.
"""
function _brownians_to_noise_eqs(eqs::Vector{Equation}, brown_vars::Vector)
    new_eqs = copy(eqs)
    Is = Int[]
    Js = Int[]
    vals = SymbolicT[]

    for (i, eq) in enumerate(new_eqs)
        resid = eq.rhs
        for (j, bvar) in enumerate(brown_vars)
            coeff, resid, islin = Symbolics.linear_expansion(resid, bvar)
            if !islin
                throw(
                    ArgumentError(
                        """
                        Expected brownian variables to appear linearly in equations. Brownian $bvar \
                        appears non-linearly in equation $eq.
                        """
                    )
                )
            end
            _iszero(coeff) && continue

            push!(Is, i)
            push!(Js, j)
            push!(vals, coeff)
        end
        new_eqs[i] = eq.lhs ~ resid
    end

    g = Matrix(sparse(Is, Js, vals, length(new_eqs), length(brown_vars)))

    # Determine noise type (scalar, diagonal, or general)
    # Fix for https://github.com/SciML/ModelingToolkit.jl/issues/2490
    noise_eqs = if size(g, 2) == 1
        # Scalar noise: Nx1 matrix
        reshape(g[:, 1], (:, 1))
    elseif __num_isdiag_noise(g)
        # Diagonal noise: each column has 0 or 1 non-zero entry
        __get_num_diag_noise(g)
    else
        g
    end

    return new_eqs, noise_eqs
end

"""
    extract_brownians_to_noise_eqs(sys::AbstractSystem)

Extract brownian variables from equations and convert them to a noise_eqs matrix,
without performing structural simplification. This is used for systems with both
jumps and brownians, where full simplification could eliminate variables that
only appear in jumps.
"""
function extract_brownians_to_noise_eqs(sys::AbstractSystem)
    brown_vars = brownians(sys)
    new_eqs, noise_eqs = _brownians_to_noise_eqs(equations(sys), brown_vars)

    @reset sys.eqs = new_eqs
    @reset sys.noise_eqs = noise_eqs
    @reset sys.brownians = SymbolicT[]

    return sys
end

"""
    _poissonians_to_jumps(eqs::Vector{Equation}, poisson_vars::Vector, iv, sys_unknowns; save_positions)

Extract poissonian coefficients from equations and return (new_eqs, jumps, eqs_to_remove).
Each poissonian is converted to a Jump (ConstantRateJump or VariableRateJump) with affects
collected from all equations where it appears. Equations that become `D(X) ~ 0` after
extraction are marked for removal.

The `save_positions` kwarg is forwarded to VariableRateJumps created from poissonians.

This is a helper function used by `extract_poissonians_to_jumps`.
"""
function _poissonians_to_jumps(
        eqs::Vector{Equation}, poisson_vars::Vector, iv, sys_unknowns;
        save_positions = (false, true)
    )
    new_eqs = copy(eqs)
    generated_jumps = JumpType[]
    eqs_to_remove = Set{Int}()

    # Pre-allocate sets to avoid repeated allocations in _is_variable_rate_jump!
    # Include iv in the set so get_variables! can filter to unknowns + iv directly
    unknowns_and_iv = Set(sys_unknowns)
    iv !== nothing && push!(unknowns_and_iv, iv)
    rate_vars_set = Set{SymbolicT}()

    for dN in poisson_vars
        rate = getpoissonianrate(dN)
        rate === nothing && continue

        affects = Equation[]
        expander = Symbolics.LinearExpander(dN)

        for (i, eq) in enumerate(new_eqs)
            # Skip non-differential equations (only handle Differential, not Shift)
            (iscall(eq.lhs) && operation(eq.lhs) isa Differential) || continue

            # Get the differential operator and check its order
            # Note: D(D(X)) is represented as Differential(t, 2)(X(t)), so we check the
            # operator's order field directly rather than using var_from_nested_derivative
            diff_op = operation(eq.lhs)
            if diff_op.order != 1
                throw(
                    ArgumentError(
                        """
                        Higher-order derivative equation $eq found in system with poissonians. \
                        Poissonians are only supported in first-order differential equations.
                        """
                    )
                )
            end

            # Get the variable being differentiated
            var, _ = var_from_nested_derivative(eq.lhs)

            # Extract coefficient of dN using cached LinearExpander
            coeff, resid, islin = expander(eq.rhs)

            if !islin
                throw(
                    ArgumentError(
                        """
                        Poissonian $dN appears non-linearly in equation $eq. \
                        Poissonians may only appear as linear terms (coeff * dN).
                        """
                    )
                )
            end

            _iszero(coeff) && continue

            # Build affect using Pre() for pre-jump values
            # The affect is: var ~ Pre(var) + Pre(coeff)
            push!(affects, var ~ Pre(var) + Pre(coeff))

            # Update equation with poissonian term removed
            if _iszero(resid)
                # Pure-jump equation: D(X) ~ 0, mark for removal
                push!(eqs_to_remove, i)
            else
                new_eqs[i] = eq.lhs ~ resid
            end
        end

        # Skip if no affects (coefficient was zero everywhere)
        isempty(affects) && continue

        # Classify jump type based on rate expression
        is_variable_rate = _is_variable_rate_jump!(rate_vars_set, rate, unknowns_and_iv)

        jump = if is_variable_rate
            VariableRateJump(rate, affects; save_positions)
        else
            ConstantRateJump(rate, affects)
        end
        push!(generated_jumps, jump)
    end

    return new_eqs, generated_jumps, eqs_to_remove
end

"""
    _is_variable_rate_jump!(rate_vars_set, rate, unknowns_and_iv)

Determine if a jump rate expression results in a VariableRateJump or ConstantRateJump.

Returns `true` (VariableRateJump) if:
- The rate depends on the independent variable `t`
- The rate depends on any system unknowns

Returns `false` (ConstantRateJump) if the rate depends only on parameters.

The `rate_vars_set` is a reusable set that will be emptied and filled with variables from the rate.
The `unknowns_and_iv` should be a Set containing system unknowns and the independent variable.
"""
function _is_variable_rate_jump!(rate_vars_set, rate, unknowns_and_iv)
    empty!(rate_vars_set)
    Symbolics.get_variables!(rate_vars_set, rate, unknowns_and_iv)
    return !isempty(rate_vars_set)
end

"""
    extract_poissonians_to_jumps(sys::AbstractSystem; save_positions = (false, true), kwargs...)

Extract poissonian variables from equations and convert them to Jump objects.
Returns a modified system with:
- Poissonian terms removed from equations
- Pure-jump equations (D(X) ~ 0) removed
- Generated jumps merged with any existing jumps
- Poissonians list cleared

The `save_positions` kwarg is forwarded to VariableRateJumps created from poissonians.
"""
function extract_poissonians_to_jumps(sys::AbstractSystem; save_positions = (false, true), kwargs...)
    poisson_vars = poissonians(sys)
    isempty(poisson_vars) && return sys

    iv_sym = get_iv(sys)
    sys_unknowns = unknowns(sys)
    existing_jumps = jumps(sys)

    new_eqs, generated_jumps, eqs_to_remove = _poissonians_to_jumps(
        equations(sys), poisson_vars, iv_sym, sys_unknowns; save_positions
    )

    # Remove pure-jump equations
    final_eqs = [eq for (i, eq) in enumerate(new_eqs) if i ∉ eqs_to_remove]

    # Merge generated jumps with existing jumps
    all_jumps = vcat(generated_jumps, existing_jumps)

    @reset sys.eqs = final_eqs
    @reset sys.jumps = all_jumps
    @reset sys.poissonians = SymbolicT[]

    return sys
end

function simplify_sde_system(
        sys::AbstractSystem; verbose::MTKVerbosity = DEFAULT_MTK_VERBOSE, kwargs...
    )
    brown_vars = brownians(sys)
    @reset sys.brownians = SymbolicT[]
    sys = __mtkcompile(sys; verbose, kwargs...)

    new_eqs, noise_eqs = _brownians_to_noise_eqs(equations(sys), brown_vars)

    dummy_sub = Dict{SymbolicT, SymbolicT}()
    for eq in new_eqs
        isdiffeq(eq) || continue
        dummy_sub[eq.lhs] = eq.rhs
    end
    var_sccs = [collect(eachindex(new_eqs))]
    schedule = Schedule(var_sccs, dummy_sub)

    @reset sys.eqs = new_eqs
    @reset sys.noise_eqs = noise_eqs
    @reset sys.schedule = schedule
    return sys
end

function simplify_optimization_system(
        sys::System; split = true, verbose::MTKVerbosity = DEFAULT_MTK_VERBOSE, kwargs...
    )
    sys = flatten(sys)
    cons = constraints(sys)
    econs = Equation[]
    icons = Inequality[]
    for e in cons
        if e isa Equation
            push!(econs, e)
        elseif e isa Inequality
            push!(icons, e)
        end
    end
    irreducible_subs = Dict{SymbolicT, SymbolicT}()
    dvs = SymbolicT[]
    for var in unknowns(sys)
        sh = SU.shape(var)::SU.ShapeVecT
        if isempty(sh)
            push!(dvs, var)
        else
            append!(dvs, vec(collect(var)::Array{SymbolicT})::Vector{SymbolicT})
        end
    end
    for i in eachindex(dvs)
        var = dvs[i]
        if hasbounds(var)
            irreducible_subs[var] = irrvar = setirreducible(var, true)::SymbolicT
            dvs[i] = irrvar
        end
    end
    subst = SU.Substituter{false}(irreducible_subs, SU.default_substitute_filter)
    for i in eachindex(econs)
        econs[i] = subst(econs[i])
    end
    nlsys = System(econs, dvs, parameters(sys); name = :___tmp_nlsystem)
    snlsys = mtkcompile(nlsys; verbose, kwargs..., fully_determined = false)::System
    obs = observed(snlsys)
    seqs = equations(snlsys)
    trueobs = observed(reverse_all_default_reversible_transformations(snlsys))
    subs = Dict{SymbolicT, SymbolicT}()
    for eq in trueobs
        subs[eq.lhs] = eq.rhs
    end
    cons_simplified = Union{Equation, Inequality}[]
    for eq in seqs
        push!(cons_simplified, fixpoint_sub(eq, subs))
    end
    for eq in icons
        push!(cons_simplified, fixpoint_sub(eq, subs))
    end
    setdiff!(dvs, keys(subs))
    newsts = dvs
    @reset sys.constraints = cons_simplified
    newobs = copy(observed(sys))
    append!(newobs, obs)
    @reset sys.observed = newobs
    newcosts = copy(get_costs(sys))
    for i in eachindex(newcosts)
        newcosts[i] = fixpoint_sub(newcosts[i], subs)
    end
    @reset sys.costs = newcosts
    @reset sys.unknowns = newsts
    return sys
end

function __num_isdiag_noise(mat)
    for i in axes(mat, 1)
        nnz = 0
        for j in axes(mat, 2)
            nnz += !_iszero(mat[i, j])
        end
        if nnz > 1
            return (false)
        end
    end
    return true
end

function __get_num_diag_noise(mat::Matrix{SymbolicT})
    result = fill(Symbolics.COMMON_ZERO, size(mat, 1))
    for i in axes(mat, 1)
        for j in axes(mat, 2)
            mij = mat[i, j]
            _iszero(mij) && continue
            result[i] = mij
            break
        end
    end
    return result
end

"""
    $TYPEDSIGNATURES

Given observed equations `eqs` and a list of variables `unknowns`, construct the incidence
graph for the equations. Also construct a `Vector{Int}` mapping indices of `eqs` to the
index in `unknowns` of the observed variable on the LHS of each equation. Return the
constructed incidence graph and index mapping.
"""
function observed2graph(sys::AbstractSystem, eqs::Vector{Equation}, unknowns::Vector{SymbolicT})::Tuple{BipartiteGraph{Int, Nothing}, Vector{Int}}
    graph = BipartiteGraph(length(eqs), length(unknowns))
    v2j = Dict{SymbolicT, Int}(unknowns .=> 1:length(unknowns))

    # `assigns: eq -> var`, `eq` defines `var`
    assigns = similar(eqs, Int)
    ir = get_irstructure(sys)
    vars = SU.IRStructureSearchBuffer(ir, Set{SymbolicT}())
    for (i, eq) in enumerate(eqs)
        lhs_j = get(v2j, eq.lhs, nothing)
        lhs_j === nothing &&
            throw(ArgumentError("The lhs $(eq.lhs) of $eq, doesn't appear in unknowns."))
        assigns[i] = lhs_j
        empty!(vars)
        SU.search_variables!(vars, eq.rhs; is_atomic = OperatorIsAtomic{SU.Operator}())
        for v in vars
            j = get(v2j, v, nothing)
            if j isa Int
                add_edge!(graph, i, j)
            end
        end
    end

    return graph, assigns
end

"""
Toggle to control whether `topsort_equations` prints the equations in the
cycle, if present.

Deprecated: use the `observed_equation_cycle` toggle of [`MTKVerbosity`](@ref) instead,
e.g. `mtkcompile(sys; verbose = MTKVerbosity(observed_equation_cycle = InfoLevel))`.
"""
TOPSORT_EQS_PRINT_CYCLE::Bool = false

"""
    $(TYPEDSIGNATURES)

Use Kahn's algorithm to topologically sort observed equations.

Example:
```julia
julia> t = ModelingToolkit.t_nounits

julia> @variables x(t) y(t) z(t) k(t)
(x(t), y(t), z(t), k(t))

julia> eqs = [
           x ~ y + z
           z ~ 2
           y ~ 2z + k
       ];

julia> @named sys = System(Equation[], t, [x, y, z, k], [])

julia> ModelingToolkit.topsort_equations(sys, eqs, [x, y, z, k])
3-element Vector{Equation}:
 Equation(z(t), 2)
 Equation(y(t), k(t) + 2z(t))
 Equation(x(t), y(t) + z(t))
```
"""
function topsort_equations(
        sys::AbstractSystem, eqs::Vector{Equation}, unknowns::Vector{SymbolicT};
        check = true, verbose::MTKVerbosity = DEFAULT_MTK_VERBOSE
    )
    graph, assigns = observed2graph(sys, eqs, unknowns)
    neqs = length(eqs)
    degrees = zeros(Int, neqs)

    for 𝑠eq in 1:length(eqs)
        var = assigns[𝑠eq]
        for 𝑑eq in 𝑑neighbors(graph, var)
            # 𝑠eq => 𝑑eq
            degrees[𝑑eq] += 1
        end
    end

    q = Queue{Int}(neqs)
    for (i, d) in enumerate(degrees)
        @static if pkgversion(DataStructures) >= v"0.19"
            d == 0 && push!(q, i)
        else
            d == 0 && enqueue!(q, i)
        end
    end

    idx = 0
    ordered_eqs = similar(eqs, 0)
    sizehint!(ordered_eqs, neqs)
    while !isempty(q)
        @static if pkgversion(DataStructures) >= v"0.19"
            𝑠eq = popfirst!(q)
        else
            𝑠eq = dequeue!(q)
        end
        idx += 1
        push!(ordered_eqs, eqs[𝑠eq])
        var = assigns[𝑠eq]
        for 𝑑eq in 𝑑neighbors(graph, var)
            degree = degrees[𝑑eq] = degrees[𝑑eq] - 1
            @static if pkgversion(DataStructures) >= v"0.19"
                degree == 0 && push!(q, 𝑑eq)
            else
                degree == 0 && enqueue!(q, 𝑑eq)
            end
        end
    end

    if check && idx != neqs
        if TOPSORT_EQS_PRINT_CYCLE
            # Deprecated escape hatch; use the `observed_equation_cycle` toggle of
            # `MTKVerbosity` instead.
            verbose = MTKVerbosity(observed_equation_cycle = InfoLevel)
        end
        # Build a directed eq→eq subgraph over unsorted equations, find smallest SCC.
        @SciMLMessage(verbose, :observed_equation_cycle) do
            unsorted = findall(>(0), degrees)
            unsorted_set = Set(unsorted)
            n_unsorted = length(unsorted)
            old_to_new = Dict(old => new for (new, old) in enumerate(unsorted))

            g = SimpleDiGraph(n_unsorted)
            for src_old in unsorted
                for dst_old in 𝑑neighbors(graph, assigns[src_old])
                    dst_old in unsorted_set || continue
                    add_edge!(g, old_to_new[src_old], old_to_new[dst_old])
                end
            end

            sccs = strongly_connected_components(g)
            nontrivial = filter(scc -> length(scc) >= 2, sccs)
            smallest_new = isempty(nontrivial) ? collect(1:n_unsorted) :
                nontrivial[argmin(length.(nontrivial))]

            buf = IOBuffer()
            println(buf, "topsort_equations: cycle detected. Smallest cycle ($(length(smallest_new)) equations):")
            for new_idx in smallest_new
                old_idx = unsorted[new_idx]
                println(buf, "  LHS = $(unknowns[assigns[old_idx]])")
                println(buf, "  EQ  = $(eqs[old_idx])")
            end
            String(take!(buf))
        end
        throw(ArgumentError("The equations have at least one cycle."))
    end

    return ordered_eqs
end

# Deprecation path
function topsort_equations(
        eqs::Vector{Equation}, unknowns::Vector{SymbolicT};
        check = true, verbose::MTKVerbosity = DEFAULT_MTK_VERBOSE
    )
    @named misc = System(eqs, unknowns, [])
    return topsort_equations(misc, eqs, unknowns; check, verbose)
end
