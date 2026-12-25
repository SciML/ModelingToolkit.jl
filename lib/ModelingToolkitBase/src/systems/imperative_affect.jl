"""
    ImperativeAffect(f::Function; modified::NamedTuple, observed::NamedTuple, ctx, skip_checks = false, prepare = nothing)

`ImperativeAffect` is a helper for writing affect functions that will compute observed values and
ensure that modified values are correctly written back into the system. The affect function `f` needs to have
the signature

```
    f(modified::NamedTuple, observed::NamedTuple, ctx, integrator)::NamedTuple
```

The function `f` will be called with `observed` and `modified` `NamedTuple`s that are derived from their respective `NamedTuple` definitions.
Each  declaration`NamedTuple` should map an expression to a symbol; for example if we pass `observed=(; x = a + b)` this will alias the result of executing `a+b` in the system as `x`
so the value of `a + b` will be accessible as `observed.x` in `f`. `modified` currently restricts symbolic expressions to only bare variables, so only tuples of the form
`(; x = y)` or `(; x)` (which aliases `x` as itself) are allowed.

The argument NamedTuples (for instance `(;x=y)`) will be populated with the declared values on function entry; if we require `(;x=y)` in `observed` and `y=2`, for example,
then the NamedTuple `(;x=2)` will be passed as `observed` to the affect function `f`.

The NamedTuple returned from `f` includes the values to be written back to the system after `f` returns. For example, if we want to update the value of `x` to be the result of `x + y` we could write

    ImperativeAffect(observed = (; x_plus_y = x + y), modified = (; x)) do m, o
        @set! m.x = o.x_plus_y
    end

Where we use Setfield to copy the tuple `m` with a new value for `x`, then return the modified value of `m`. All values updated by the tuple must have names originally declared in
`modified`; a runtime error will be produced if a value is written that does not appear in `modified`. The user can dynamically decide not to write a value back by not including it
in the returned tuple, in which case the associated field will not be updated.

For a component that needs to observe live or saved states across callbacks, `prepare(f, observe, setters)`
returns `(affect, adapt)`, `(affect, adapt, order)`, or `(affect, adapt, order, on_save)` at compilation.
The callable `affect` takes the same four arguments as `f`, using `observe(u, p, t)` for current
observations or `observe(sol, i; live_parameters)` at saved solution index `i`. `setters` is the
named tuple of modified-variable setters. For discrete events in an `ODEProblem`, `adapt` wraps
solver and non-prepared callbacks, `order` may be `:default` or `:after_callbacks`, and an optional
`on_save(integrator, i, finalizing)` callback receives solver discrete save-slot notifications.
`i` is the saved index, or `nothing` before callbacks restart with `erase_sol = false`.
`finalizing` is `true` during finalization, including an automatic endpoint save.
"""
struct ImperativeAffect
    f::Any
    obs::Vector
    obs_syms::Vector{Symbol}
    modified::Vector
    mod_syms::Vector{Symbol}
    ctx::Any
    skip_checks::Bool
end

function ImperativeAffect(
        f;
        observed::NamedTuple = NamedTuple{()}(()),
        modified::NamedTuple = NamedTuple{()}(()),
        ctx = nothing,
        skip_checks = false, prepare = nothing
    )
    return ImperativeAffect(
        isnothing(prepare) ? f : AffectFactory(f, prepare),
        collect(values(observed)), collect(keys(observed)),
        collect(values(modified)), collect(keys(modified)),
        ctx, skip_checks
    )
end
function ImperativeAffect(
        f, modified::NamedTuple;
        observed::NamedTuple = NamedTuple{()}(()), ctx = nothing, skip_checks = false
    )
    return ImperativeAffect(
        f, observed = observed, modified = modified, ctx = ctx, skip_checks = skip_checks
    )
end
function ImperativeAffect(
        f, modified::NamedTuple, observed::NamedTuple; ctx = nothing, skip_checks = false
    )
    return ImperativeAffect(
        f, observed = observed, modified = modified, ctx = ctx, skip_checks = skip_checks
    )
end
function ImperativeAffect(
        f, modified::NamedTuple, observed::NamedTuple, ctx; skip_checks = false
    )
    return ImperativeAffect(
        f, observed = observed, modified = modified, ctx = ctx, skip_checks = skip_checks
    )
end
function ImperativeAffect(; f, kwargs...)
    return ImperativeAffect(f; kwargs...)
end

function (s::SymbolicUtils.Substituter)(aff::ImperativeAffect)
    return ImperativeAffect(
        aff.f, s(aff.obs), aff.obs_syms,
        s(aff.modified), aff.mod_syms, aff.ctx, aff.skip_checks
    )

end

function Base.show(io::IO, mfa::ImperativeAffect)
    obs_vals = join(map((ob, nm) -> "$ob => $nm", mfa.obs, mfa.obs_syms), ", ")
    mod_vals = join(map((md, nm) -> "$md => $nm", mfa.modified, mfa.mod_syms), ", ")
    affect = mfa.f
    return print(
        io,
        "ImperativeAffect(observed: [$obs_vals], modified: [$mod_vals], affect:$affect)"
    )
end
func(f::ImperativeAffect) = f.f
context(a::ImperativeAffect) = a.ctx
observed(a::ImperativeAffect) = a.obs
observed_syms(a::ImperativeAffect) = a.obs_syms
function discretes(a::ImperativeAffect)
    discs = SymbolicT[]
    for val in a.modified
        val = unwrap(val)
        if val isa SymbolicT
            isparameter(val) && push!(discs, val)
        elseif val isa AbstractArray
            append!(discs, filter(isparameter, map(unwrap, val)))
        end
    end
    return discs
end
modified(a::ImperativeAffect) = a.modified
modified_syms(a::ImperativeAffect) = a.mod_syms

function Base.:(==)(a1::ImperativeAffect, a2::ImperativeAffect)
    return isequal(a1.f, a2.f) && isequal(a1.obs, a2.obs) && isequal(a1.modified, a2.modified) &&
        isequal(a1.obs_syms, a2.obs_syms) && isequal(a1.mod_syms, a2.mod_syms) &&
        isequal(a1.ctx, a2.ctx)
end

function Base.hash(a::ImperativeAffect, s::UInt)
    s = hash(a.f, s)::UInt
    s = hash(a.obs, s)::UInt
    s = hash(a.obs_syms, s)::UInt
    s = hash(a.modified, s)::UInt
    s = hash(a.mod_syms, s)::UInt
    return hash(a.ctx, s)::UInt
end

namespace_affects(af::ImperativeAffect, s) = namespace_affect(af, s)
function namespace_affect(affect::ImperativeAffect, s)
    rmn = []
    for modded in modified(affect)
        if symbolic_type(modded) == NotSymbolic() && modded isa AbstractArray
            res = []
            for m in modded
                push!(res, renamespace(s, m))
            end
            push!(rmn, res)
        else
            push!(rmn, renamespace(s, modded))
        end
    end
    return ImperativeAffect(
        func(affect),
        namespace_expr.(observed(affect), (s,)),
        observed_syms(affect),
        rmn,
        modified_syms(affect),
        context(affect),
        affect.skip_checks
    )
end

function invalid_variables(sys, expr)
    return setdiff!(SU.search_variables(expr), all_symbols(sys))
end

function unassignable_variables(sys, expr)
    assignable_syms = Set{SymbolicT}()
    union!(assignable_syms, unknowns(sys))
    for p in parameters(sys; initial_parameters = true)
        if Symbolics.isarraysymbolic(p)
            for idx in SU.stable_eachindex(p)
                push!(assignable_syms, p[idx])
            end
        else
            push!(assignable_syms, p)
        end
    end
    vars = Set{SymbolicT}()
    SU.search_variables!(vars, expr)
    unassignable = SymbolicT[]
    for var in vars
        if Symbolics.isarraysymbolic(var)
            for idx in SU.stable_eachindex(var)
                sym = var[idx]
                sym in assignable_syms && continue
                push!(unassignable, sym)
            end
        else
            var in assignable_syms && continue
            push!(unassignable, var)
        end
    end
    return unassignable
end

@generated function _generated_writeback(
        integ, setters::NamedTuple{NS1, <:Tuple},
        values::NamedTuple{NS2, <:Tuple}
    ) where {NS1, NS2}
    setter_exprs = []
    for name in NS2
        if !(name in NS1)
            missing_name = "Tried to write back to $name from affect; only declared states ($NS1) may be written to."
            error(missing_name)
        end
        push!(setter_exprs, :(setters.$name(integ, values.$name)))
    end
    return :(
        begin
            $(setter_exprs...)
        end
    )
end

function check_assignable(sys, sym)
    return if symbolic_type(sym) == ScalarSymbolic()
        is_variable(sys, sym) || is_parameter(sys, sym)
    elseif symbolic_type(sym) == ArraySymbolic()
        is_variable(sys, sym) || is_parameter(sys, sym) ||
            all(x -> check_assignable(sys, x), collect(sym))
    elseif sym isa Union{AbstractArray, Tuple}
        all(x -> check_assignable(sys, x), sym)
    else
        false
    end
end

"""
    FunctionalAffect

Callable struct representing a compiled [`ImperativeAffect`](@ref). On each invocation,
reads current modified and observed values from the integrator (through `state_values`,
`parameter_values` and `current_time`), calls the user function, and writes back the
returned values. Created by `compile_functional_affect`.

On a delay system the generated readers also take the history function,
`(u, history, p, t)`, which this callable does not pass, so calling it there throws a
`MethodError`. Build the call from [`functional_affect_parts`](@ref) instead.

# Fields
- `user_affect`: the user-supplied function with signature `f(modified, observed, ctx, integ)`
- `ctx`: user-supplied context object passed through to `user_affect`
- `reset_jumps`: if `true`, call `reset_aggregated_jumps!` after the affect
- `mod_og_val_fun`: OOP function that reads the current values of all modified variables
- `obs_fun`: OOP function that reads the observed expressions
- `mod_names`: `Val` of the `NTuple{N, Symbol}` naming the modified variables (for
  `NamedTuple` construction). A `Val`, so that the struct is `isbits` when its other fields
  are, as a GPU kernel needs.
- `obs_sym_tuple`: `Val` of the `NTuple{M, Symbol}` naming the observed values
- `upd_funs`: `NamedTuple` of setter callables mapping each modified variable name to its setter
- `hook_free_upd_funs`: setters without parameter hooks, or `nothing` when `upd_funs` is hook-free
"""
struct FunctionalAffect{UF, CTX, MOF, OF, MN, OST, UPS, HF}
    user_affect::UF
    ctx::CTX
    reset_jumps::Bool
    mod_og_val_fun::MOF
    obs_fun::OF
    mod_names::MN
    obs_sym_tuple::OST
    upd_funs::UPS
    hook_free_upd_funs::HF
end

@inline function (fa::FunctionalAffect)(integ)
    # Read through the SII getters, so any value provider works, not just an integrator
    u = state_values(integ)
    p = parameter_values(integ)
    t = current_time(integ)
    if p isa SciMLBase.DespecializedParameters
        # Keep the results of both readers on the concrete side of the barrier.
        return apply_functional_affect!(
            fa, integ, u, SciMLBase.unwrap_parameters(p), t
        )
    end
    return apply_functional_affect!(fa, integ, u, p, t)
end

@inline function apply_functional_affect!(fa::FunctionalAffect, integ, u, p, t)
    # Read the current values of the modified variables (pre-affect baseline)
    modvals = fa.mod_og_val_fun(u, p, t)
    upd_component_array = NamedTuple{unval(fa.mod_names)}(modvals)
    # Read the observed expressions
    obs_component_array = NamedTuple{unval(fa.obs_sym_tuple)}(fa.obs_fun(u, p, t))
    # Call the user-supplied affect function
    upd_vals = fa.user_affect(upd_component_array, obs_component_array, fa.ctx, integ)
    # Write back any returned values
    if !isnothing(upd_vals)
        _generated_writeback(integ, fa.upd_funs, upd_vals)
    end
    return fa.reset_jumps && reset_aggregated_jumps!(integ)
end

struct AffectObservations{
        F, Names, Partitions, States, ModPartitions, DepsReader, ParamReader, ParamSetter, ClockSyms,
    } <: Function
    f::F
    names::Names
    partitions::Partitions
    states::States
    mod_partitions::ModPartitions
    deps_reader::DepsReader
    param_reader::ParamReader
    param_setter::ParamSetter
    clock_syms::ClockSyms
end

"""
    observation_dependencies(observe, ps)
    observation_dependencies(observe, u, p, t)

Return a tuple of the current values of states and parameters referenced by the
expressions passed to `ImperativeAffect` via `observed`.
"""
function observation_dependencies end

@inline function observation_dependencies(observed_at::AffectObservations, u, p, t)
    return observed_at.deps_reader(
        SymbolicIndexingInterface.ProblemState(;
            u, p = SciMLBase.unwrap_parameters(p), t
        )
    )
end

@inline function observation_dependencies(observed_at::AffectObservations, ps)
    return observation_dependencies(
        observed_at, state_values(ps), parameter_values(ps), current_time(ps)
    )
end

"""
    observation_parameters(observe, ps)
    observation_parameters(observe, u, p, t)

Return a tuple of the current values of ordinary and discrete/timeseries numeric
parameters referenced by the expressions passed to `ImperativeAffect` via `observed`.
"""
function observation_parameters end

@inline function observation_parameters(observed_at::AffectObservations, u, p, t)
    return observed_at.param_reader(
        SymbolicIndexingInterface.ProblemState(;
            u, p = SciMLBase.unwrap_parameters(p), t
        )
    )
end

@inline function observation_parameters(observed_at::AffectObservations, ps)
    return observation_parameters(
        observed_at, state_values(ps), parameter_values(ps), current_time(ps)
    )
end

"""
    set_observation_parameters!(observe, ps, vals)

Write `vals` (in the order returned by [`observation_parameters`](@ref)) directly into
the unwrapped ordinary and discrete/timeseries numeric parameters of value provider `ps`,
without invoking integrator parameter hooks. Requires a mutable parameter buffer for `split = false`.
"""
@inline function set_observation_parameters!(observed_at::AffectObservations, ps, vals)
    return observed_at.param_setter(SciMLBase.unwrap_parameters(parameter_values(ps)), vals)
end

@inline function (observed_at::AffectObservations)(u, p, t)
    return NamedTuple{unval(observed_at.names)}(observed_at.f(u, p, t))
end

function saves_states(sol, state_idxs)
    saved_subsystem = SciMLBase.get_saved_subsystem(sol)
    (saved_subsystem === nothing || isempty(state_idxs)) && return true
    saved = BitSet(SciMLBase.get_saved_state_idxs(saved_subsystem))
    return all(in(saved), state_idxs)
end

function _saves_clock_partitions(observe::AffectObservations, sol)
    isempty(observe.partitions) && return true
    SymbolicIndexingInterface.is_parameter_timeseries(sol) == SymbolicIndexingInterface.Timeseries() ||
        return false
    ss = SciMLBase.get_saved_subsystem(sol)
    ss === nothing && return true
    # Numeric `save_idxs` constructs a SavedSubsystem with `identity_partitions === nothing`
    # (`SciMLBase.get_saveable_values` assumes an iterable collection), meaning no clock partition was saved.
    isnothing(ss.identity_partitions) && return false
    ps = parameter_values(sol)
    all(idx -> SciMLBase.get_saveable_values(sol, ps, idx) !== nothing, observe.partitions) ||
        return false
    # Every observed partition in `identity_partitions` is saved in full (note SciMLBase's
    # `timeseries_parameter_index` returns `nothing` when `timeseries_params_map === nothing`).
    all(idx -> idx in ss.identity_partitions, observe.partitions) && return true
    all(
        idx -> idx in ss.identity_partitions || any(p -> p[2] == idx, observe.clock_syms),
        observe.partitions
    ) || return false
    return all(observe.clock_syms) do (sym, part_idx)
        part_idx in ss.identity_partitions ||
            SymbolicIndexingInterface.timeseries_parameter_index(sol, sym) !== nothing
    end
end

"""
    saves_observations(observe, sol)

Return whether the solution's save settings include the states and discrete clock
partitions needed by the reader passed to `ImperativeAffect` via `prepare`. Note that
`observe(sol, i; live_parameters)` evaluates `state_values(sol, i)` with
`live_parameters` (defaulting to `parameter_values(sol)`).
"""
function saves_observations(observe::AffectObservations, sol)
    saves_states(sol, observe.states) || return false
    return _saves_clock_partitions(observe, sol)
end

function (observed_at::AffectObservations)(
        sol::SciMLBase.AbstractTimeseriesSolution, i::Integer; live_parameters = nothing
    )
    saves_states(sol, observed_at.states) || throw(
        ArgumentError(
            "Observation replay requires every unknown the observations read to be saved; include them all in `save_idxs`"
        )
    )
    if !isempty(observed_at.partitions)
        SymbolicIndexingInterface.is_parameter_timeseries(sol) == SymbolicIndexingInterface.Timeseries() ||
            throw(ArgumentError("Observation replay requires saved discrete clock partitions"))
        _saves_clock_partitions(observed_at, sol) ||
            throw(
            ArgumentError(
                "Observation replay requires every discrete clock partition the observations read to be saved; include them all in `save_idxs`"
            )
        )
    end
    p = SciMLBase.unwrap_parameters(isnothing(live_parameters) ? parameter_values(sol) : live_parameters)
    return observed_at(state_values(sol, i), p, current_time(sol)[i])
end

struct AffectFactory{F, P}
    f::F
    prepare::P
end

struct PreparedAffect{F, A, S}
    f::F
    adapt::A
    after_callbacks::Bool
    on_save::S
end

(a::PreparedAffect)(m, o, ctx, integrator) = a.f(m, o, ctx, integrator)
(a::PreparedAffect)(integrator) = a.f(integrator)

prepare_imperative_affect(build_observed_at, f, setters) = f
function prepare_imperative_affect(build_observed_at, factory::AffectFactory, setters)
    result = factory.prepare(factory.f, build_observed_at(), setters)
    length(result) in (2, 3, 4) ||
        throw(ArgumentError("`prepare` must return (affect, adapt), (affect, adapt, order), or (affect, adapt, order, on_save)"))
    order = length(result) >= 3 ? result[3] : :default
    order === :default || order === :after_callbacks ||
        throw(ArgumentError("The prepared affect order must be `:default` or `:after_callbacks`"))
    on_save = length(result) == 4 ? result[4] : nothing
    return PreparedAffect(result[1], result[2], order === :after_callbacks, on_save)
end

function _enqueue_observed_symbol!(queue, obs_map, seen_obs, s)
    parent, _ = split_indexed_var(s)
    obs_sym = haskey(obs_map, s) ? s : (haskey(obs_map, parent) ? parent : nothing)
    if obs_sym !== nothing && !(obs_sym in seen_obs)
        push!(seen_obs, obs_sym)
        _enqueue_obs!(queue, obs_map[obs_sym])
    end
    return nothing
end

function _enqueue_obs!(queue, item)
    if item isa AbstractArray
        for entry in item
            push!(queue, entry)
        end
    else
        push!(queue, item)
    end
    return queue
end

function _is_numeric_param_index(pidx, sym = nothing)
    pidx === nothing && return false
    pidx isa ParameterIndex &&
        return pidx.portion !== NONNUMERIC_PORTION && !(pidx.portion isa SciMLStructures.Caches)
    sym === nothing && return true
    T = symtype(sym)
    return T <: Number || T <: AbstractArray{<:Number}
end

function _record_numeric_param!(sys, s, seen_sym_deps, sym_deps, param_deps)
    seen_sym_deps === nothing && return nothing
    if !(s in seen_sym_deps) && _is_numeric_param_index(parameter_index(sys, s), s)
        push!(seen_sym_deps, s)
        push!(sym_deps, s)
        push!(param_deps, s)
    end
    return nothing
end

function _walk_observation_dependencies(sys, obs_exprs; collect_symbols = false)
    states = Int[]
    partitions = Int[]
    sym_deps = SymbolicT[]
    param_deps = SymbolicT[]
    clock_syms = Tuple{SymbolicT, Int}[]
    seen_clock_syms = collect_symbols ? Set{SymbolicT}() : nothing
    seen_sym_deps = collect_symbols ? Set{SymbolicT}() : nothing
    queue = Any[]
    for item in obs_exprs
        _enqueue_obs!(queue, item)
    end
    obs_map = Dict{SymbolicT, Any}(unwrap(eq.lhs) => eq.rhs for eq in observed(sys))
    for (k, v) in bindings(sys)
        obs_map[unwrap(k)] = v
    end
    seen_obs = Set{SymbolicT}()
    allsyms = Set{SymbolicT}()
    ic = has_index_cache(sys) ? get_index_cache(sys) : nothing
    iv = is_time_dependent(sys) ? unwrap(get_iv(sys)) : nothing
    while !isempty(queue)
        expr = unwrap(pop!(queue))
        expr isa SymbolicT || continue
        empty!(allsyms)
        SU.search_variables!(allsyms, expr; is_atomic = OperatorIsAtomic{SU.Operator}())
        for v in allsyms, s in timeseries_candidates(sys, v)
            iv !== nothing && isequal(s, iv) && continue
            if is_variable(sys, s)
                idx = variable_index(sys, s)
                if idx isa Integer
                    push!(states, Int(idx))
                elseif idx !== nothing
                    for k in idx
                        push!(states, Int(k))
                    end
                end
                if seen_sym_deps !== nothing && !(s in seen_sym_deps)
                    push!(seen_sym_deps, s)
                    push!(sym_deps, s)
                end
            elseif is_timeseries_parameter(sys, s)
                part_idx = Int(timeseries_parameter_index(sys, s).timeseries_idx)
                push!(partitions, part_idx)
                if seen_clock_syms !== nothing && !(s in seen_clock_syms)
                    push!(seen_clock_syms, s)
                    push!(clock_syms, (s, part_idx))
                end
                _record_numeric_param!(sys, s, seen_sym_deps, sym_deps, param_deps)
            elseif ic !== nothing && (ts = get(ic.dependent_pars_to_timeseries, s, nothing)) !== nothing
                union!(partitions, ts)
                _record_numeric_param!(sys, s, seen_sym_deps, sym_deps, param_deps)
                _enqueue_observed_symbol!(queue, obs_map, seen_obs, s)
            else
                is_parameter(sys, s) &&
                    _record_numeric_param!(sys, s, seen_sym_deps, sym_deps, param_deps)
                _enqueue_observed_symbol!(queue, obs_map, seen_obs, s)
            end
        end
    end
    return sort!(unique!(states)), sort!(unique!(partitions)), sym_deps, param_deps, clock_syms
end

function collect_observation_dependencies(sys, obs_exprs)
    states, partitions, _, _, _ = _walk_observation_dependencies(sys, obs_exprs)
    return states, partitions
end

"""
    $(TYPEDSIGNATURES)

The compiled `ImperativeAffect` `fa` with the hooks that the setters of its modified
parameters carry stripped off. After a write, those hooks call
`SymbolicIndexingInterface.finalize_parameters_hook!`, which on an integrator marks a
derivative discontinuity. While the integrator steps, a callback already marks one before it
runs its affect, so there the hooks change nothing, unless the user's function clears that
mark (`derivative_discontinuity!(integ, false)`) and then returns parameter updates: the
hooks mark it again, the hook-free setters leave it cleared. An affect that runs while the
callback is initialized (a preset time or a periodic event at the initial time) is different: the
integrator saves a second time at the initial time only when the discontinuity is marked,
so without the hooks a parameter-only affect there is not followed by that save.

On systems without delays, the hook-free affect uses the value provider's `state_values`,
`parameter_values` and `current_time`, so it can run on a stand-in for the integrator
(e.g. inside a GPU kernel), usually together with `save_discretes = false` on the problem.

Two parts of the affect still see the value provider itself:
- the user's function receives it as its last argument (`integ`), so a stand-in must
  support whatever that function does with it;
- with `reset_jumps = true`, the affect calls `reset_aggregated_jumps!` on it, which needs
  an integrator.
"""
function without_parameter_hooks(fa::FunctionalAffect)
    return FunctionalAffect(
        fa.user_affect, fa.ctx, fa.reset_jumps, fa.mod_og_val_fun, fa.obs_fun,
        fa.mod_names, fa.obs_sym_tuple, hook_free_setters(fa), nothing
    )
end

hook_free_setters(fa::FunctionalAffect) = something(fa.hook_free_upd_funs, fa.upd_funs)

unval(::Val{x}) where {x} = x

"""
    $(TYPEDSIGNATURES)

The parts of the compiled `ImperativeAffect` `fa`, as a `NamedTuple`, for packages that
check whether it can run somewhere other than the integrator it was compiled for:

- `user_affect`, `ctx`: the function passed to `ImperativeAffect` and its context.
- `modified_names`, `observed_names`: the names in the `NamedTuple`s it is called with.
- `modified_values`, `observed_values`: generated readers returning tuples of modified
  variables and observed expressions, respectively. Call each as `(u, p, t)` without
  delays or `(u, history, p, t)` on delay systems.
- `setters`: a `NamedTuple` of the setters writing back the values it returns, without the
  hooks `without_parameter_hooks` strips.
- `reset_jumps`: whether it resets the jump aggregators of the integrator.
"""
function functional_affect_parts(fa::FunctionalAffect)
    return (;
        fa.user_affect, fa.ctx, modified_names = unval(fa.mod_names),
        observed_names = unval(fa.obs_sym_tuple), modified_values = fa.mod_og_val_fun,
        observed_values = fa.obs_fun, setters = hook_free_setters(fa),
        fa.reset_jumps,
    )
end

function compile_hook_free_setter(sys, sym)
    symtype = symbolic_type(sym)
    if symtype != NotSymbolic()
        if is_variable(sys, sym)
            index = variable_index(sys, sym)
            index isa AbstractArray && return group_affect_setters(map(state_affect_setter, Tuple(index)))
            return state_affect_setter(index)
        elseif is_parameter(sys, sym)
            param_index = parameter_index(sys, sym)
            return (provider, val) -> set_parameter!(provider, val, param_index)
        elseif symtype == ArraySymbolic()
            return group_affect_setters(map(s -> compile_hook_free_setter(sys, s), Tuple(collect(sym))))
        end
    elseif sym isa Union{AbstractArray, Tuple}
        return group_affect_setters(map(s -> compile_hook_free_setter(sys, s), Tuple(sym)))
    end
    return setu(sys, sym)
end

state_affect_setter(index) = (provider, val) -> set_state!(provider, val, index)

# A tuple of setters lets a grouped modification remain isbits.
function group_affect_setters(setters::Tuple)
    return function (provider, vals)
        for (setter, val) in zip(setters, vals)
            setter(provider, val)
        end
        return
    end
end

"""
    compile_functional_affect(affect::ImperativeAffect, sys; reset_jumps, kwargs...)

Compile an `ImperativeAffect` into a [`FunctionalAffect`](@ref) callable struct. Generates
OOP observed and modified-value reader functions via `build_explicit_observed_function`,
setters via `setu`, and hook-free setters via the value-provider interface. All captures are
encoded as typed struct fields for type stability.

# Arguments
- `affect`: the `ImperativeAffect` specification
- `sys`: the parent system providing compilation context
- `reset_jumps`: if `true`, call `reset_aggregated_jumps!` after each invocation

# Returns
A `FunctionalAffect` struct callable as `f(integrator)`.
"""
function compile_functional_affect(
        affect::ImperativeAffect, sys; reset_jumps = false,
        mtk_verbosity::MTKVerbosity = DEFAULT_MTK_VERBOSE, kwargs...
    )
    #=
    Implementation sketch:
        generate observed function (oop), should save to a component array under obs_syms
        do the same stuff as the normal FA for pars_syms
        call the affect method
        unpack and apply the resulting values
    =#
    function check_dups(syms, exprs) # = (syms_dedup, exprs_dedup)
        seen = Set{Symbol}()
        syms_dedup = []
        exprs_dedup = []
        for (sym, exp) in Iterators.zip(syms, exprs)
            if !in(sym, seen)
                push!(syms_dedup, sym)
                push!(exprs_dedup, exp)
                push!(seen, sym)
            elseif !affect.skip_checks
                @SciMLMessage(
                    "Expression $(exp) is aliased as $sym, which has already been used. The first definition will be used.",
                    mtk_verbosity, :imperative_affect_specification
                )
            end
        end
        return (syms_dedup, exprs_dedup)
    end

    dvs = unknowns(sys)
    ps = parameters(sys)

    obs_exprs = observed(affect)
    if !affect.skip_checks
        for oexpr in obs_exprs
            invalid_vars = invalid_variables(sys, oexpr)
            if length(invalid_vars) > 0
                error(lazy"Observed equation $(oexpr) in affect refers to missing variable(s) $(invalid_vars); the variables may not have been added (e.g. if a component is missing).")
            end
        end
    end
    obs_syms = observed_syms(affect)
    obs_syms, obs_exprs = check_dups(obs_syms, obs_exprs)

    mod_exprs = modified(affect)
    if !affect.skip_checks
        for mexpr in mod_exprs
            if !check_assignable(sys, mexpr)
                @SciMLMessage(
                    "Expression $mexpr cannot be assigned to; currently only unknowns and parameters may be updated by an affect.",
                    mtk_verbosity, :imperative_affect_specification
                )
            end
            invalid_vars = unassignable_variables(sys, mexpr)
            if length(invalid_vars) > 0
                error(lazy"Modified equation $(mexpr) in affect refers to missing variable(s) $(invalid_vars); the variables may not have been added (e.g. if a component is missing) or they may have been reduced away.")
            end
        end
    end
    mod_syms = modified_syms(affect)
    mod_syms, mod_exprs = check_dups(mod_syms, mod_exprs)

    overlapping_syms = intersect(mod_syms, obs_syms)
    if length(overlapping_syms) > 0 && !affect.skip_checks
        @SciMLMessage(
            "The symbols $overlapping_syms are declared as both observed and modified; this is a code smell because it becomes easy to confuse them and assign/not assign a value.",
            mtk_verbosity, :imperative_affect_specification
        )
    end

    # sanity checks done! now build the data and update function for observed values
    mkzero(sz) =
    if sz === ()
        0.0
    else
        zeros(sz)
    end
    opts = GeneratedFunctionOptions(;
        expression = Val{false},
        codegen_function_options = Symbolics.CodegenFunctionOptions(; kwargs...)
    )
    obs_exprs = Symbolics.scalarize.(obs_exprs)
    obs_fun = build_explicit_observed_function(
        sys, obs_exprs, opts; output_type = Tuple
    )
    obs_sym_tuple = (obs_syms...,)

    # okay so now to generate the stuff to assign it back into the system
    mod_names = (mod_syms...,)
    mod_og_val_fun = build_explicit_observed_function(
        sys, Symbolics.scalarize.(mod_exprs), opts; output_type = Tuple
    )

    upd_funs = NamedTuple{mod_names}(Tuple(setu(sys, sym) for sym in mod_exprs))
    user_affect = prepare_imperative_affect(func(affect), upd_funs) do
        states, partitions, sym_deps, param_deps, clock_syms = _walk_observation_dependencies(
            sys, obs_exprs; collect_symbols = true
        )
        mod_partitions = NamedTuple{mod_names}(
            Tuple(collect_observation_dependencies(sys, (sym,))[2] for sym in mod_exprs)
        )
        deps_reader = isempty(sym_deps) ? Returns(()) : getu(sys, Tuple(sym_deps))
        param_reader = isempty(param_deps) ? Returns(()) : getu(sys, Tuple(param_deps))
        param_setter = isempty(param_deps) ? Returns(nothing) : setu(sys, Tuple(param_deps))
        return AffectObservations(
            obs_fun, Val(obs_sym_tuple), partitions, states, mod_partitions,
            deps_reader, param_reader, param_setter, clock_syms
        )
    end
    hook_free_upd_funs = NamedTuple{mod_names}(
        Tuple(compile_hook_free_setter(sys, sym) for sym in mod_exprs)
    )

    return FunctionalAffect(
        user_affect, context(affect), reset_jumps,
        mod_og_val_fun, obs_fun, Val(mod_names), Val(obs_sym_tuple), upd_funs, hook_free_upd_funs
    )
end

scalarize_affects(affects::ImperativeAffect) = affects

function SU.search_variables!(vars, aff::ImperativeAffect; kwargs...)
    for var in Iterators.flatten((observed(aff), modified(aff)))
        if symbolic_type(var) == NotSymbolic()
            SU.search_variables!(vars, var; kwargs...)
        end
    end
    return
end
