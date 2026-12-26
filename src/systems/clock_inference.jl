function MTKTearing.input_timedomain(::Sample, _::MTKTearing.IOTimeDomainArgsT = nothing)
    return MTKTearing.InputTimeDomainElT[ContinuousClock()]
end
function MTKTearing.output_timedomain(s::Sample, _::MTKTearing.IOTimeDomainArgsT = nothing)
    return s.clock
end

function MTKTearing.input_timedomain(::Hold, args::MTKTearing.IOTimeDomainArgsT = nothing)
    if args !== nothing
        arg = args[1]
        if MTKTearing.has_time_domain(arg)
            return MTKTearing.InputTimeDomainElT[MTKTearing.get_time_domain(arg)]
        end
    end
    return MTKTearing.InputTimeDomainElT[MTKTearing.InferredDiscrete()] # the Hold accepts any discrete
end

function MTKTearing.input_timedomain(::SampleTime, arg = nothing)
    return MTKTearing.InputTimeDomainElT[]
end
function MTKTearing.output_timedomain(::SampleTime, arg = nothing)
    return MTKTearing.InferredDiscrete(1)
end

function MTKTearing.output_timedomain(::Hold, _::MTKTearing.IOTimeDomainArgsT = nothing)
    return ContinuousClock()
end

function is_uninitialized_sample_time(term)
    iscall(term) || return false
    op = operation(term)
    return op isa SampleTime && op.init === nothing
end

substitute_sample_time(eq::Equation, clock::TimeDomain, resolved) = eq

function sample_time_rules!(resolved, expr, dt)
    rules = Dict{SymbolicT, SymbolicT}()
    for term in SU.search_variables(expr)
        if is_uninitialized_sample_time(term)
            rules[term] = Symbolics.SConst(dt)
        end
    end
    union!(resolved, keys(rules))
    return rules
end

function substitute_sample_time(eq::Equation, clock::SciMLBase.PeriodicClock, resolved)
    dt = clock.dt
    dt === nothing && return eq
    return substitute(eq, sample_time_rules!(resolved, eq, dt))
end

# Resolve `SampleTime()` in guess and initial values using the clock of the variable they set.
function substitute_target_sample_time(ci, values, resolved)
    result = values
    for (key, old) in values
        i = findfirst(isequal(key), ci.ts.fullvars)
        i === nothing && continue
        domain = ci.var_domain[i]
        domain isa SciMLBase.PeriodicClock && domain.dt !== nothing || continue
        rules = sample_time_rules!(resolved, old, domain.dt)
        isempty(rules) && continue
        result === values && (result = copy(values))
        result[key] = substitute(old, rules)
    end
    return result
end

function refresh_sample_time_incidence!(ts, eqs, rewritten)
    isempty(rewritten) && return nothing
    (; graph, solvable_graph) = ts.structure
    # With deferred array scalarization, the initial graph has no incidence rows yet.
    rows = iszero(Graphs.ne(graph)) ? eachindex(eqs) : rewritten
    var_indices = Dict{SymbolicT, Vector{Int}}(v => [i] for (i, v) in enumerate(ts.fullvars))
    for (i, v) in enumerate(ts.fullvars)
        arr, isidx = split_indexed_var(v)
        isidx && push!(get!(Vector{Int}, var_indices, arr), i)
    end
    vars = Set{SymbolicT}()
    neighbors = BitSet()
    for i in rows
        empty!(vars)
        empty!(neighbors)
        SU.search_variables!(vars, eqs[i]; is_atomic = in(keys(var_indices)))
        for v in vars
            union!(neighbors, var_indices[v])
        end
        BipartiteGraphs.set_neighbors!(graph, i, collect(neighbors))
        if solvable_graph !== nothing
            surviving = filter(in(neighbors), 𝑠neighbors(solvable_graph, i))
            BipartiteGraphs.set_neighbors!(solvable_graph, i, surviving)
        end
    end
    return nothing
end

function substitute_sample_time_values(substituter, values)
    result = values
    for (key, old) in values
        new = substituter(old)
        isequal(old, new) && continue
        result === values && (result = copy(values))
        result[key] = new
    end
    return result
end

substitute_sample_time_rhs(substituter, eq::Equation) = eq.lhs ~ substituter(eq.rhs)

substitute_sample_time_affect(substituter, affect) = affect

function substitute_sample_time_affect(substituter, affect::SymbolicAffect)
    eqs = map(Base.Fix1(substitute_sample_time_rhs, substituter), affect.affect)
    return @set affect.affect = eqs
end

function substitute_sample_time_affect(substituter, affect::ImperativeAffect)
    return @set affect.obs = substituter(affect.obs)
end

function substitute_sample_time_callback(substituter, cb)
    patch = (;
        conditions = substituter(cb.conditions),
        affect = substitute_sample_time_affect(substituter, cb.affect),
        initialize = substitute_sample_time_affect(substituter, cb.initialize),
        finalize = substitute_sample_time_affect(substituter, cb.finalize),
    )
    if cb isa SymbolicContinuousCallback
        patch = (; patch..., affect_neg = substitute_sample_time_affect(substituter, cb.affect_neg))
    end
    return ConstructionBase.setproperties(cb, patch)
end

function substitute_sample_time_content(sys, ci, resolved)
    rules = Dict{SymbolicT, SymbolicT}()
    for (var, domain) in zip(ci.ts.fullvars, ci.var_domain)
        var in resolved || continue
        domain isa SciMLBase.PeriodicClock && domain.dt !== nothing || continue
        rules[var] = Symbolics.SConst(domain.dt)
    end
    isempty(rules) && return sys
    substituter = SU.Substituter{false}(rules)
    binds = parent(get_bindings(sys))
    new_binds = substitute_sample_time_values(substituter, binds)
    if new_binds !== binds
        @set! sys.bindings = ROSymmapT(new_binds)
        @set! sys.parameter_bindings_graph = nothing
    end
    rhs = Base.Fix1(substitute_sample_time_rhs, substituter)
    callback = Base.Fix1(substitute_sample_time_callback, substituter)
    return ConstructionBase.setproperties(
        sys, (;
            initial_conditions = substitute_sample_time_values(substituter, get_initial_conditions(sys)),
            guesses = substitute_sample_time_values(substituter, get_guesses(sys)),
            observed = map(rhs, get_observed(sys)),
            continuous_events = map(callback, get_continuous_events(sys)),
            discrete_events = map(callback, get_discrete_events(sys)),
        )
    )
end

# Metadata types can overload property access even on the type itself.
function is_core_storage_type(T)
    return T isa DataType && getfield(getfield(T, :name), :module) === Core
end

# Look at model contents, including callback wrappers and structured values, without
# following derived caches or the archival parent system.
function retain_sample_time_references!(removable, value, seen)
    isempty(removable) && return nothing
    value isa Union{Module, Type, AbstractString, Symbol} && return nothing
    core_storage = is_core_storage_type(typeof(value))
    core_storage && isbitstype(typeof(value)) && return nothing
    value in seen && return nothing
    push!(seen, value)
    if value isa SymbolicT
        SU.query(value) do term
            if is_uninitialized_sample_time(term)
                delete!(removable, term)
            end
            if SU.isconst(term)
                retain_sample_time_references!(removable, SU.unwrap_const(term), seen)
            else
                retain_sample_time_references!(removable, metadata(term), seen)
                iscall(term) && retain_sample_time_references!(removable, operation(term), seen)
            end
            return isempty(removable)
        end
    elseif value isa System
        for field in fieldnames(System)
            field in (
                :unknowns, :var_to_name, :parent, :index_cache, :parameter_bindings_graph,
                :irstructure_tlv, :tearing_state, :metadata,
            ) && continue
            retain_sample_time_references!(removable, getfield(value, field), seen)
        end
        for var in get_unknowns(value)
            # A declaration of the source itself does not constitute a use.
            is_uninitialized_sample_time(var) && var in removable && continue
            retain_sample_time_references!(removable, var, seen)
        end
        for (key, entry) in getfield(value, :metadata)
            key === MutableCacheKey || retain_sample_time_references!(removable, entry, seen)
        end
    elseif value isa Array || (
            core_storage && applicable(isassigned, value, 1) &&
                applicable(length, value)
        )
        # Arrays and other built-in indexed storage can contain unassigned references.
        T = eltype(value)
        is_core_storage_type(T) && isbitstype(T) && return nothing
        for i in 1:length(value)
            isassigned(value, i) || continue
            retain_sample_time_references!(removable, value[i], seen)
        end
    elseif value isa Union{Dict, Set, IdDict}
        for entry in value
            retain_sample_time_references!(removable, entry, seen)
        end
    else
        # Inspect stored fields of custom containers without invoking their accessors.
        for i in 1:nfields(value)
            isdefined(value, i) || continue
            retain_sample_time_references!(removable, getfield(value, i), seen)
        end
    end
    return nothing
end

function substitute_sample_time!(ci::MTKTearing.ClockInference{TearingState})
    (; ts, eq_domain, init_eq_domain) = ci
    resolved = Set{SymbolicT}()
    eqs = get_eqs(ts.sys)
    rewritten = Int[]
    for i in eachindex(eqs)
        eq = substitute_sample_time(eqs[i], eq_domain[i], resolved)
        isequal(eq, eqs[i]) && continue
        eqs[i] = eq
        push!(rewritten, i)
    end
    ts.original_eqs .= substitute_sample_time.(ts.original_eqs, eq_domain, Ref(resolved))
    sys = ts.sys
    init_eqs = substitute_sample_time.(initialization_equations(sys), init_eq_domain, Ref(resolved))
    initial_values = substitute_target_sample_time(ci, get_initial_conditions(sys), resolved)
    guess_values = substitute_target_sample_time(ci, get_guesses(sys), resolved)
    isempty(resolved) && return ci
    refresh_sample_time_incidence!(ts, eqs, rewritten)

    sys = ConstructionBase.setproperties(
        sys, (;
            initialization_eqs = init_eqs, initial_conditions = initial_values, guesses = guess_values,
        )
    )
    sys = substitute_sample_time_content(sys, ci, resolved)

    # Operators such as Hold and compiled affects may still need the discrete source.
    removable = resolved
    seen = Base.IdSet{Any}()
    retain_sample_time_references!(
        removable,
        (
            sys, ts.original_eqs, ts.additional_observed, ts.extra_eqs, ts.statemachines,
            ts.param_derivative_map, ts.no_deriv_params, ts.analytical_derivatives,
        ),
        seen
    )
    @set! sys.unknowns = filter(!in(removable), get_unknowns(sys))
    ts.sys = sys

    # Clock splitting derives boundary inputs and incidence from these variable indices.
    vars_to_rm = findall(in(removable), ts.fullvars)
    isempty(vars_to_rm) && return ci
    _, old_to_new_var = StateSelection.rm_eqs_vars!(
        ts, Int[], vars_to_rm; eqs_sorted_and_uniqued = true, vars_sorted_and_uniqued = true
    )
    ts.structure.graph = complete(ts.structure.graph)
    ts.structure.var_to_diff = complete(ts.structure.var_to_diff)
    ts.structure.eq_to_diff = complete(ts.structure.eq_to_diff)

    # Keep the inferred clocks and reindex the surviving inference vertices.
    deleteat!(ci.var_domain, vars_to_rm)
    @set! ci.inferred = BitSet(old_to_new_var[i] for i in ci.inferred if !iszero(old_to_new_var[i]))
    @set! ci.inference_graph = prune_sample_time_vertices(ci.inference_graph, old_to_new_var)
    return ci
end

function prune_sample_time_vertices(graph, old_to_new_var)
    pruned = typeof(graph)()
    vertex_map = Dict{eltype(graph), eltype(graph)}()
    for vertex in Graphs.vertices(graph)
        new_vertex = Moshi.Match.@match vertex begin
            MTKTearing.ClockVertex.Variable(i) => begin
                j = old_to_new_var[i]
                iszero(j) ? nothing : MTKTearing.ClockVertex.Variable(j)
            end
            _ => vertex
        end
        new_vertex === nothing && continue
        vertex_map[vertex] = new_vertex
        Graphs.add_vertex!(pruned, new_vertex)
    end
    for edge in Graphs.edges(graph)
        vertices = [vertex_map[v] for v in edge.vertices if haskey(vertex_map, v)]
        isempty(vertices) || add_edge!(pruned, vertices)
    end
    return pruned
end
