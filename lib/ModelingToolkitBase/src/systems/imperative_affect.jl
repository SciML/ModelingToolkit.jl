"""
    ImperativeAffect(f::Function; modified::NamedTuple, observed::NamedTuple, ctx)

`ImperativeAffect` is a helper for writing affect functions that will compute observed values and
ensure that modified values are correctly written back into the system. The usual signature is

```
    f(modified::NamedTuple, observed::NamedTuple, ctx, integrator)::NamedTuple
```

The function `f` will be called with `observed` and `modified` `NamedTuple`s that are derived from their respective `NamedTuple` definitions.
An affect can instead define `f(modified, observed, ctx, integ, observed_at)` to
evaluate its observations at another state, parameter set, and time with
`observed_at(u, p, t)`. For a timeseries solution, `observed_at(sol, i)` evaluates
them at the saved index `i`. Replay requires saved history for each observed discrete
parameter that a callback can update, including in its `initialize` or `finalize`
affect. This requires split parameters (`split = true`, the default) and the original,
unsliced solution with discrete saving enabled and save-position metadata. Unwritten
discrete parameters can be replayed with either parameter layout. Every unknown the observations
read, directly or through observed variables, must be saved: with `save_idxs`, include
all of them. Missing data or incompatible metadata raises an `ArgumentError`.
If both signatures apply, the four-argument call takes precedence.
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
        skip_checks = false
    )
    return ImperativeAffect(
        f,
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

function solution_index_parameter_values(sol, i, partitions = nothing)
    if SymbolicIndexingInterface.is_parameter_timeseries(sol) != SymbolicIndexingInterface.Timeseries()
        if partitions !== nothing && !isempty(partitions)
            throw(ArgumentError("Discrete observation replay requires saved discrete parameters"))
        end
        return parameter_values(sol)
    end
    discs = SymbolicIndexingInterface.get_parameter_timeseries_collection(sol)
    ps = parameter_values(discs)
    partition_indices = isnothing(partitions) ? eachindex(discs) : partitions
    isempty(partition_indices) && return ps
    storage = discrete_save_storage(discs)
    save_times = current_time(sol)
    # A solution slice can share the discrete collection and have its own time vector.
    if storage === nothing || storage.save_times !== save_times
        throw(ArgumentError("Discrete observation replay requires the original solution with save-position metadata"))
    end
    ps = copy(ps)
    time = save_times[i]
    tspan = sol.prob.tspan
    reverse_time = last(tspan) < first(tspan)
    for ts_idx in partition_indices
        partition = discs[ts_idx]
        times = current_time(partition)
        positions = storage.positions[ts_idx]
        if length(positions) != length(times)
            throw(ArgumentError("Discrete observation replay requires save positions for partition $ts_idx"))
        end
        j = searchsortedlast(times, time; rev = reverse_time)
        while j >= firstindex(times) && times[j] == time && positions[j] > i
            j -= 1
        end

        val = if j >= firstindex(times)
            state_values(partition, j)
        elseif (pre_val = get(storage.pre_affect_values, (i, ts_idx), nothing)) !== nothing
            pre_val
        elseif i == firstindex(save_times) && !isempty(times) &&
                first(times) == time == first(tspan)
            storage.initial_values[ts_idx]
        elseif isempty(times)
            throw(ArgumentError("Cannot access discrete parameters at time $time before any save"))
        else
            throw(ArgumentError("Cannot access discrete parameters at time $time before their initial save $(first(times))"))
        end
        ps = SymbolicIndexingInterface.with_updated_parameter_timeseries_values(
            sol, ps, ts_idx => val
        )
    end
    return ps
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
- `user_affect`: the user-supplied function passed to `ImperativeAffect`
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
- `obs_partitions`: discrete timeseries indexes needed by the observed expressions
- `mod_partitions`: discrete timeseries indexes written by the affect
- `obs_states`: ranges of the unknown indexes read by the observed expressions
- `obs_missing_discrete_history`: whether any observed discrete parameter that a callback
  can write lacks a timeseries partition
"""
struct FunctionalAffect{UF, CTX, MOF, OF, MN, OST, UPS, HF, OP, MP, OS}
    user_affect::UF
    ctx::CTX
    reset_jumps::Bool
    mod_og_val_fun::MOF
    obs_fun::OF
    mod_names::MN
    obs_sym_tuple::OST
    upd_funs::UPS
    hook_free_upd_funs::HF
    obs_partitions::OP
    mod_partitions::MP
    obs_states::OS
    obs_missing_discrete_history::Bool
end

function FunctionalAffect(
        user_affect, ctx, reset_jumps, mod_og_val_fun, obs_fun, mod_names, obs_sym_tuple,
        upd_funs, hook_free_upd_funs
    )
    return FunctionalAffect(
        user_affect, ctx, reset_jumps, mod_og_val_fun, obs_fun, mod_names, obs_sym_tuple,
        upd_funs, hook_free_upd_funs, (), (), (), false
    )
end

struct AffectObservations{F, Names, Partitions, States} <: Function
    f::F
    names::Names
    partitions::Partitions
    states::States
    missing_discrete_history::Bool
end

@inline function (observed_at::AffectObservations)(u, p, t)
    return NamedTuple{unval(observed_at.names)}(observed_at.f(u, p, t))
end

function (observed_at::AffectObservations)(sol::SciMLBase.AbstractTimeseriesSolution, i::Integer)
    check_saved_states(sol, observed_at.states)
    if observed_at.missing_discrete_history
        throw(ArgumentError("Observation replay requires a save partition for each observed discrete parameter that callbacks can update"))
    end
    p = solution_index_parameter_values(sol, i, observed_at.partitions)
    return observed_at(state_values(sol, i), p, current_time(sol)[i])
end

@inline function (fa::FunctionalAffect)(integ)
    capture_pre_affect_discrete_values!(integ, fa.mod_partitions)
    # Read through the SII getters, so any value provider works, not just an integrator
    u = state_values(integ)
    p = parameter_values(integ)
    t = current_time(integ)
    # Read the current values of the modified variables (pre-affect baseline)
    modvals = fa.mod_og_val_fun(u, p, t)
    upd_component_array = NamedTuple{unval(fa.mod_names)}(modvals)
    # Read the observed expressions
    observed_at = AffectObservations(
        fa.obs_fun, fa.obs_sym_tuple, fa.obs_partitions, fa.obs_states,
        fa.obs_missing_discrete_history
    )
    obs_component_array = observed_at(u, p, t)
    # Call the user-supplied affect function
    args = (upd_component_array, obs_component_array, fa.ctx, integ)
    upd_vals = applicable(fa.user_affect, args...) ? fa.user_affect(args...) :
        fa.user_affect(args..., observed_at)
    # Write back any returned values
    if !isnothing(upd_vals)
        _generated_writeback(integ, fa.upd_funs, upd_vals)
    end
    return fa.reset_jumps && reset_aggregated_jumps!(integ)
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
- the user's function receives it as `integ`, so a stand-in must
  support whatever that function does with it;
- with `reset_jumps = true`, the affect calls `reset_aggregated_jumps!` on it, which needs
  an integrator.
"""
function without_parameter_hooks(fa::FunctionalAffect)
    return FunctionalAffect(
        fa.user_affect, fa.ctx, fa.reset_jumps, fa.mod_og_val_fun, fa.obs_fun,
        fa.mod_names, fa.obs_sym_tuple, hook_free_setters(fa), nothing,
        fa.obs_partitions, fa.mod_partitions, fa.obs_states, fa.obs_missing_discrete_history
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

function discrete_timeseries_indexes(sys, exprs)
    indices = SymbolicIndexingInterface.get_all_timeseries_indexes(sys, exprs)
    return Tuple(idx for idx in indices if idx isa Int)
end

function has_symbolic_subscript(var::SymbolicT)
    return iscall(var) && operation(var) === getindex && !all(SU.isconst, arguments(var)[2:end])
end

function add_observation_dependencies!(
        deps::Set{SymbolicT}, sys, obs_subber, exprs::Union{AbstractArray, Tuple}
    )
    for expr in exprs
        add_observation_dependencies!(deps, sys, obs_subber, unwrap(expr))
    end
    return deps
end

function add_observation_dependencies!(deps::Set{SymbolicT}, sys, obs_subber, expr)
    for var in SU.search_variables(obs_subber(expr))
        var in deps && continue
        push!(deps, var)
        if has_symbolic_subscript(var)
            add_observation_dependencies!(deps, sys, obs_subber, arguments(var))
        elseif Symbolics.issymstruct(var) || SU.is_array_shape(SU.shape(var))
            (is_parameter(sys, var) || !symbolic_has_known_size(var)) && continue
            add_observation_dependencies!(deps, sys, obs_subber, scalarized_vars((var,)))
        elseif iscall(var) && operation(var) isa SymbolicT
            # arguments of a callable parameter
            add_observation_dependencies!(deps, sys, obs_subber, arguments(var))
        end
    end
    return deps
end

"""
    $(TYPEDSIGNATURES)

The variables of `sys` read when evaluating `exprs`, including those read through observed
variables. Arrays and records of unknowns are listed along with their scalar entries.
"""
function observation_dependencies(sys, exprs)
    allsyms = all_symbols(sys)
    exprs = map(ex -> symbol_to_symbolic(sys, unwrap(ex); allsyms), exprs)
    return add_observation_dependencies!(
        Set{SymbolicT}(), sys, get_ir_info(sys).obs_subber, exprs
    )
end

"""
    $(TYPEDSIGNATURES)

The indexes of the unknowns of `sys` in `deps`, as a tuple of contiguous ranges. A tuple of
ranges is `isbits` and stays short for array unknowns.
"""
function state_dependency_ranges(sys, deps)
    ranges = UnitRange{Int}[]
    for (i, dv) in enumerate(flat_unknowns(sys))
        dv in deps || continue
        if !isempty(ranges) && last(ranges[end]) + 1 == i
            ranges[end] = first(ranges[end]):i
        else
            push!(ranges, i:i)
        end
    end
    return Tuple(ranges)
end

function discrete_replay_requirements(sys, deps)
    is_time_dependent(sys) || return (), false
    iv = get_iv(sys)::SymbolicT
    partitions = BitSet()
    unpartitioned = Set{SymbolicT}()
    for var in deps
        root, projected = split_field_access(var)
        dynamic_index = has_symbolic_subscript(var)
        idx = dynamic_index ? nothing : timeseries_parameter_index(sys, var)
        root_idx = projected ? timeseries_parameter_index(sys, root) : nothing
        for index in (idx, root_idx)
            index === nothing || push!(partitions, index.timeseries_idx)
        end
        if idx === nothing && root_idx === nothing && is_discrete_like_symbolic(root, iv) &&
                (is_parameter(sys, root) || (projected && !dynamic_index && is_parameter(sys, var)))
            push!(unpartitioned, default_toterm(root))
        end
    end

    isempty(unpartitioned) && return Tuple(partitions), false

    writes = Set{SymbolicT}()
    for events in (continuous_events(sys), discrete_events(sys)), event in events
        empty!(writes)
        add_callback_parameter_writes!(
            writes, sys, (main_callback_affects(event)..., event.initialize, event.finalize)
        )
        for sym in writes
            root, _ = split_field_access(sym)
            default_toterm(root) in unpartitioned && return Tuple(partitions), true
        end
    end
    return Tuple(partitions), false
end

# `state_values(sol, i)` fills unsaved unknowns with their initial values
function check_saved_states(sol, state_ranges)
    saved_subsystem = SciMLBase.get_saved_subsystem(sol)
    (saved_subsystem === nothing || isempty(state_ranges)) && return
    saved = BitSet(SciMLBase.get_saved_state_idxs(saved_subsystem))
    all(r -> all(in(saved), r), state_ranges) && return
    throw(
        ArgumentError(
            "Observation replay requires every unknown the observations read to be saved; include them all in `save_idxs`"
        )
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
    obs_fun = build_explicit_observed_function(sys, obs_exprs, opts; output_type = Tuple)
    obs_deps = observation_dependencies(sys, obs_exprs)
    obs_partitions, obs_missing_discrete_history = discrete_replay_requirements(sys, obs_deps)
    obs_sym_tuple = (obs_syms...,)

    # okay so now to generate the stuff to assign it back into the system
    mod_names = (mod_syms...,)
    mod_og_val_fun = build_explicit_observed_function(
        sys, Symbolics.scalarize.(mod_exprs), opts; output_type = Tuple
    )

    upd_funs = NamedTuple{mod_names}(Tuple(setu(sys, sym) for sym in mod_exprs))
    hook_free_upd_funs = NamedTuple{mod_names}(
        Tuple(compile_hook_free_setter(sys, sym) for sym in mod_exprs)
    )

    return FunctionalAffect(
        func(affect), context(affect), reset_jumps,
        mod_og_val_fun, obs_fun, Val(mod_names), Val(obs_sym_tuple), upd_funs, hook_free_upd_funs,
        obs_partitions, discrete_timeseries_indexes(sys, mod_exprs),
        state_dependency_ranges(sys, obs_deps), obs_missing_discrete_history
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
