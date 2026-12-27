function filter_observed_substitution(aliases, expr::SymbolicT)
    SU.default_substitute_filter(expr) && return true
    isempty(aliases) && return false
    return Moshi.Match.@match expr begin
        BSImpl.Term(; f) && if f isa SymbolicT end => haskey(aliases, f)
        _ => false
    end
end

const NO_DELAYED_ALIASES = Dict{SymbolicT, SymbolicT}()
const ObsSubberT = typeof(
    SU.IRSubstituter{false}(
        IRStructure{VartypeT}(), Dict{SymbolicT, SymbolicT}();
        filterer = Base.Fix1(filter_observed_substitution, NO_DELAYED_ALIASES)
    )
)

struct IRInfo
    bound_ps_idxs::Vector{Int}
    bindings_idxs::Vector{Int}
    obs_vars_idxs::Vector{Int}
    obs_idxs::Vector{Int}
    dervars_idxs::Vector{Int}
    dervals_idxs::Vector{Int}
    eqs_idxs::Vector{Int}
    obs_subber::ObsSubberT
end

function should_invalidate_mutable_cache_entry(::Type{IRInfo}, patch::NamedTuple)
    return haskey(patch, :eqs) || haskey(patch, :bindings) || haskey(patch, :parameter_bindings_graph) ||
        haskey(patch, :observed) || haskey(patch, :schedule) || haskey(patch, :irstructure) ||
        haskey(patch, :unknowns) || haskey(patch, :is_dde) || haskey(patch, :iv)
end

function delayed_aliases(sys::System, obs)
    iv = get_iv(sys)::SymbolicT
    states = Set(unknowns(sys))
    aliases = Dict{SymbolicT, SymbolicT}()
    # Resolve function symbols so calls at shifted times follow the same alias.
    for eq in obs
        Moshi.Match.@match (eq.lhs, eq.rhs) begin
            (BSImpl.Term(f, args), BSImpl.Term(g, rhs_args)) &&
                if f isa SymbolicT && g isa SymbolicT &&
                    length(args) == length(rhs_args) == 1 &&
                    isequal(args[1], iv) && isequal(rhs_args[1], iv)
            end => begin
                if eq.rhs in states
                    aliases[f] = g
                elseif haskey(aliases, g)
                    aliases[f] = aliases[g]
                end
            end
            _ => nothing
        end
    end
    return aliases
end

function get_ir_info(sys::System)
    info = check_mutable_cache(sys, IRInfo, IRInfo, nothing)
    if info isa IRInfo
        return info
    end
    ir = get_irstructure(sys)
    obs = observed(sys)
    sizehint!(ir, 50 * length(obs) + 10 * length(equations(sys)))

    aliases = is_dde(sys) && !isempty(obs) ? delayed_aliases(sys, obs) : NO_DELAYED_ALIASES
    subrules = copy(aliases)
    subber = SU.IRSubstituter{false}(ir, subrules; filterer = Base.Fix1(filter_observed_substitution, aliases))

    pbg = get_parameter_bindings_graph(sys)
    if pbg === nothing
        pbg = ParameterBindingsGraph(sys)
    end
    bound_ps = pbg.bound_ps
    binds = bindings(sys)
    bound_ps_idxs = Int[]
    bindings_idxs = Int[]
    sizehint!(bound_ps_idxs, length(bound_ps))
    sizehint!(bindings_idxs, length(bound_ps))
    for par in bound_ps
        push!(bound_ps_idxs, populate_ir!(ir, par))
        newsym = subber(binds[par])
        push!(bindings_idxs, ir[newsym])
        subrules[par] = newsym
    end

    obs_vars_idxs = Int[]
    obs_idxs = Int[]
    sizehint!(obs_vars_idxs, length(obs))
    sizehint!(obs_idxs, length(obs))
    for eq in obs
        push!(obs_vars_idxs, populate_ir!(ir, eq.lhs))
        newsym = subber(eq.rhs)
        push!(obs_idxs, ir[newsym])
        subrules[eq.lhs] = newsym
    end

    eqs = equations(sys)
    eqs_idxs = Int[]
    sizehint!(eqs_idxs, length(eqs))
    for eq in eqs
        newsym = subber(eq.rhs)
        push!(eqs_idxs, ir[newsym])
    end

    dervars_idxs = Int[]
    dervals_idxs = Int[]
    sizehint!(dervars_idxs, length(eqs))
    sizehint!(dervals_idxs, length(eqs))
    if isscheduled(sys)
        sched::Schedule = get_schedule(sys)
        for (k, v) in sched.dummy_sub
            ttk = default_toterm(k)
            isequal(ttk, v) && continue

            push!(dervars_idxs, populate_ir!(ir, ttk))
            newsym = subber(v)
            push!(dervals_idxs, ir[newsym])
            subrules[ttk] = newsym
        end
    elseif is_time_dependent(sys)
        for (i, eq) in enumerate(eqs)
            isdiffeq(eq) || continue
            # A derivative of an array slice, as in `D(u[2:4]) ~ rhs`, has no scalar
            # `toterm` name to key a substitution on. Implicit-DAE codegen expands such
            # derivatives into their scalar elements before building the residual.
            SU.is_array_shape(SU.shape(eq.lhs)) && continue
            ttk = default_toterm(eq.lhs)
            isequal(ttk, eq.rhs) && continue

            push!(dervars_idxs, populate_ir!(ir, ttk))
            push!(dervals_idxs, eqs_idxs[i])
            subrules[ttk] = ir[eqs_idxs[i]]
        end
    end

    irinfo = IRInfo(
        bound_ps_idxs, bindings_idxs, obs_vars_idxs, obs_idxs, dervars_idxs,
        dervals_idxs, eqs_idxs, subber
    )
    store_to_mutable_cache!(sys, IRInfo, irinfo)

    return irinfo
end
