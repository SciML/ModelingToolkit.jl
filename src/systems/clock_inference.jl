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

substitute_sample_time(eq::Equation, clock::TimeDomain, resolved) = eq

function substitute_sample_time(eq::Equation, clock::SciMLBase.PeriodicClock, resolved)
    dt = clock.dt
    dt === nothing && return eq
    rules = Dict{SymbolicT, SymbolicT}()
    for term in SU.search_variables(eq)
        iscall(term) || continue
        op = operation(term)
        if op isa SampleTime && op.init === nothing
            rules[term] = Symbolics.SConst(dt)
        end
    end
    union!(resolved, keys(rules))
    return substitute(eq, rules)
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
    isempty(resolved) && return ci
    refresh_sample_time_incidence!(ts, eqs, rewritten)

    # A boundary expression such as Hold(st) can still use a substituted SampleTime.
    # Search beneath operators before removing the source from the discrete partition.
    live = Set{SymbolicT}()
    for remaining_eqs in (eqs, ts.original_eqs, init_eqs, observed(sys), ts.additional_observed, ts.extra_eqs)
        SU.search_variables!(live, remaining_eqs; is_atomic = in(resolved))
    end
    setdiff!(resolved, live)
    @set! sys.initialization_eqs = init_eqs
    @set! sys.unknowns = filter(!in(resolved), get_unknowns(sys))
    ts.sys = sys

    # Clock splitting derives boundary inputs and incidence from these variable indices.
    vars_to_rm = findall(in(resolved), ts.fullvars)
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
