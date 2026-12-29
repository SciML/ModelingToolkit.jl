function MTKBase.__mtkcompile(
        sys::System;
        inputs::OrderedSet{SymbolicT} = OrderedSet{SymbolicT}(),
        outputs::OrderedSet{SymbolicT} = OrderedSet{SymbolicT}(),
        disturbance_inputs::OrderedSet{SymbolicT} = OrderedSet{SymbolicT}(),
        sort_eqs = true, verbose::MTKVerbosity = MTKVerbosity(),
        kwargs...
    )
    sys, statemachines = extract_top_level_statemachines(sys)
    sys, source_info = expand_connections(sys, Val(true))
    sys = MTKBase.discover_maybe_zeros(sys)
    sys, source_info = MTKBase.apply_limited_lowering(sys, source_info)
    sys, source_info = MTKBase.expand_record_equations(sys, source_info; lower_arguments = true)
    state = TearingState(sys, source_info; sort_eqs, defer_scalarization = true)
    append!(state.statemachines, statemachines)

    @unpack structure, fullvars = state
    @unpack graph, var_to_diff, var_types = structure
    brown_vars = Int[]
    new_idxs = zeros(Int, length(var_types))
    idx = 0
    for (i, vt) in enumerate(var_types)
        if vt === BROWNIAN
            push!(brown_vars, i)
        else
            new_idxs[i] = (idx += 1)
        end
    end
    if isempty(brown_vars)
        return mtkcompile!(
            state; inputs, outputs, disturbance_inputs, verbose, kwargs...
        )
    else
        Is = Int[]
        Js = Int[]
        vals = SymbolicT[]
        MTKTearing.scalarize_tearing_state_eqs!(state)
        make_eqs_zero_equals!(state)
        @unpack structure, fullvars = state
        @unpack graph, var_to_diff, var_types = structure
        new_eqs = copy(equations(state))
        dvar2eq = Dict{SymbolicT, Int}()
        lowered_dvars = Set{SymbolicT}()
        eqs = equations(state)
        for (v, dv) in enumerate(var_to_diff)
            dv === nothing && continue
            dvar = fullvars[dv]
            lowered_dvar = __lowered_derivative(fullvars, var_to_diff, v, dv)
            deqs = 𝑑neighbors(graph, dv)
            if var_to_diff[dv] !== nothing
                push!(lowered_dvars, dvar, lowered_dvar)
                source = findfirst(i -> isequal(eqs[i].lhs, dvar), deqs)
                if source === nothing
                    length(deqs) == 1 || continue
                    row = only(deqs)
                    all(j -> j == dv || invview(var_to_diff)[j] === nothing, 𝑠neighbors(graph, row)) || continue
                else
                    row = deqs[source]
                end
            else
                length(deqs) == 1 || error("$(eqs[deqs]) is not handled.")
                row = only(deqs)
            end
            dvar2eq[dvar] = row
            dvar2eq[lowered_dvar] = row
        end
        for (j, bj) in enumerate(brown_vars), i in 𝑑neighbors(graph, bj)

            push!(Is, i)
            push!(Js, j)
            eq = new_eqs[i]
            brown = fullvars[bj]
            (coeff, residual, islinear) = Symbolics.linear_expansion(eq, brown)
            islinear || error("$brown isn't linear in $eq")
            new_eqs[i] = COMMON_ZERO ~ residual
            push!(vals, coeff)
        end
        g = Matrix(sparse(Is, Js, vals))
        sys = state.sys
        @reset sys.eqs = new_eqs
        @reset sys.unknowns = [
            v
                for (i, v) in enumerate(fullvars)
                if !iszero(new_idxs[i]) &&
                invview(var_to_diff)[i] === nothing
        ]
        # Analytically eliminating `D(x) = 0` causes problems for SDEs
        ode_sys = mtkcompile(
            sys; inputs, outputs, disturbance_inputs, eliminate_mm_zeros = false,
            verbose, kwargs...
        )
        eqs = equations(ode_sys)
        sorted_g_rows = fill(COMMON_ZERO, length(eqs), size(g, 2))
        terminal_rows = BitSet(get(dvar2eq, eq.lhs, 0) for eq in eqs if eq.lhs ∉ lowered_dvars)
        for (i, eq) in enumerate(eqs)
            dvar = eq.lhs
            # differential equations always precede algebraic equations
            _iszero(dvar) && break
            g_row = get(dvar2eq, dvar, 0)
            if dvar in lowered_dvars
                (iszero(g_row) || g_row in terminal_rows) && continue
            elseif iszero(g_row)
                error("$dvar isn't handled.")
            end
            g_row > size(g, 1) && continue
            @views copyto!(sorted_g_rows[i, :], g[g_row, :])
        end
        # Fix for https://github.com/SciML/ModelingToolkit.jl/issues/2490
        if sorted_g_rows isa AbstractMatrix && size(sorted_g_rows, 2) == 1
            # If there's only one brownian variable referenced across all the equations,
            # we get a Nx1 matrix of noise equations, which is a special case known as scalar noise
            noise_eqs = reshape(sorted_g_rows[:, 1], (:, 1))
            is_scalar_noise = true
        elseif __num_isdiag_noise(sorted_g_rows)
            # If each column of the noise matrix has either 0 or 1 non-zero entry, then this is "diagonal noise".
            # In this case, the solver just takes a vector column of equations and it interprets that to
            # mean that each noise process is independent
            noise_eqs = __get_num_diag_noise(sorted_g_rows)
            is_scalar_noise = false
        else
            noise_eqs = sorted_g_rows
            is_scalar_noise = false
        end

        noise_eqs = substitute_observed(ode_sys, noise_eqs)
        ssys = System(
            Vector{Equation}(full_equations(ode_sys)),
            get_iv(ode_sys), unknowns(ode_sys),
            [parameters(ode_sys); collect(bound_parameters(ode_sys))]; noise_eqs,
            name = nameof(ode_sys), observed = observed(ode_sys), bindings = bindings(sys),
            initial_conditions = initial_conditions(sys),
            assertions = assertions(sys),
            guesses = guesses(sys), initialization_eqs = initialization_equations(sys),
            continuous_events = continuous_events(sys),
            discrete_events = discrete_events(sys),
            gui_metadata = get_gui_metadata(sys),
            tstops = symbolic_tstops(sys), tspan = get_tspan(sys)
        )
        diffcache_params = SU.getmetadata(
            ode_sys, DiffCacheParams, Dict{SymbolicT, Int}()
        )::Dict{SymbolicT, Int}
        ssys = SU.setmetadata(ssys, DiffCacheParams, copy(diffcache_params))
        # Reuse `LinearExpander` cache
        linear_expansion_cache = check_mutable_cache(
            ode_sys, LinearExpansionCache, LinearExpansionCacheT, nothing
        )
        if linear_expansion_cache !== nothing
            store_to_mutable_cache!(ssys, LinearExpansionCache, linear_expansion_cache)
        end
        return ssys
    end
end

"""
    $(TYPEDSIGNATURES)

Return the form `fullvars[dv]` takes after order lowering: the first derivative of
`default_toterm(fullvars[v])` when `fullvars[v]` is itself a derivative, else
`fullvars[dv]` unchanged.
"""
function __lowered_derivative(fullvars, var_to_diff, v::Int, dv::Int)
    dvar = fullvars[dv]
    invview(var_to_diff)[v] === nothing && return dvar
    D1 = Differential(operation(dvar).x)
    return unwrap(D1(default_toterm(fullvars[v])))::SymbolicT
end

function MTKBase.simplify_sde_system(
        sys::System; verbose::MTKVerbosity = MTKVerbosity(), kwargs...
    )
    return __mtkcompile(sys; verbose, kwargs...)
end

"""
    $(TYPEDSIGNATURES)

Given a system that has been simplified via `mtkcompile`, return a `Dict` mapping
variables of the system to equations that are used to solve for them. This includes
observed variables.

# Arguments

- `sys`: a system returned by [`ModelingToolkitBase.mtkcompile`](@ref) or another simplification path that
  records a tearing state.

# Keyword Arguments

- `rename_dummy_derivatives`: Whether to rename dummy derivative variable keys into their
  `Differential` forms. For example, this would turn the key `yˍt(t)` into
  `Differential(t)(y(t))`.

# Returns

A `Dict` mapping unknown or observed symbolic variables to the equations used to solve
for them.

# Examples

```julia
using ModelingToolkit
using ModelingToolkit: t_nounits as t, D_nounits as D

@variables x(t) = 1 y(t) = 0
eqs = [D(x) ~ -x,
       y ~ x + 1]
@named sys = System(eqs, t)
simplified = mtkcompile(sys)

mapping = map_variables_to_equations(simplified)
mapping[y]
```
"""
function map_variables_to_equations(sys::AbstractSystem; rename_dummy_derivatives = true)
    if !has_tearing_state(sys)
        throw(ArgumentError("$(typeof(sys)) is not supported."))
    end
    ts = get_tearing_state(sys)
    if ts === nothing
        throw(ArgumentError("`map_variables_to_equations` requires a simplified system. Call `mtkcompile` on the system before calling this function."))
    end

    dummy_sub = Dict()
    if rename_dummy_derivatives && has_schedule(sys) && (sc = get_schedule(sys)) !== nothing
        dummy_sub = Dict(v => k for (k, v) in sc.dummy_sub if isequal(default_toterm(k), v))
    end

    mapping = Dict{Union{Num, BasicSymbolic}, Equation}()
    eqs = equations(sys)
    for eq in eqs
        isdifferential(eq.lhs) || continue
        var = arguments(eq.lhs)[1]
        var = get(dummy_sub, var, var)
        mapping[var] = eq
    end

    graph = ts.structure.graph
    algvars = BitSet(
        findall(
            Base.Fix1(StateSelection.isalgvar, ts.structure), 1:ndsts(graph)
        )
    )
    algeqs = BitSet(
        findall(1:nsrcs(graph)) do eq
            all(!Base.Fix1(StateSelection.isdervar, ts.structure), 𝑠neighbors(graph, eq))
        end
    )
    alge_var_eq_matching = complete(
        maximal_matching(
            graph; srcfilter = in(algeqs), dstfilter = in(algvars)
        )
    )
    for (i, eq) in enumerate(alge_var_eq_matching)
        eq isa Unassigned && continue
        mapping[get(dummy_sub, ts.fullvars[i], ts.fullvars[i])] = eqs[eq]
    end
    for eq in observed(sys)
        mapping[get(dummy_sub, eq.lhs, eq.lhs)] = eq
    end

    return mapping
end

"""
Mark whether an extra pass `p` can support compiling discrete systems.
"""
discrete_compile_pass(p) = false
