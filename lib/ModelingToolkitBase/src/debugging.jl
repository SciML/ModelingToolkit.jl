struct LoggedFunctionException <: Exception
    msg::String
end
struct LoggedFun{F}
    f::F
    args::Any
    error_nonfinite::Bool
end
function LoggedFunctionException(lf::LoggedFun, args, msg)
    return LoggedFunctionException(
        "Function $(lf.f)($(join(lf.args, ", "))) " * msg * " with input" *
            join("\n  " .* string.(lf.args .=> args)) # one line for each "var => val" for readability
    )
end
Base.showerror(io::IO, err::LoggedFunctionException) = print(io, err.msg)
Base.nameof(lf::LoggedFun) = nameof(lf.f)
SymbolicUtils.promote_symtype(f::LoggedFun, Ts::SU.TypeT...) = SU.promote_symtype(f.f, Ts...)
SU.promote_shape(f::LoggedFun, @nospecialize(shs::SU.ShapeT...)) = SU.promote_shape(f.f, shs...)
function (lf::LoggedFun)(args...)
    val = try
        lf.f(args...) # try to call with numerical input, as usual
    catch err
        throw(LoggedFunctionException(lf, args, "errors")) # Julia automatically attaches original error message
    end
    if lf.error_nonfinite && !isfinite(val)
        throw(LoggedFunctionException(lf, args, "output non-finite value $val"))
    end
    return val
end

function logged_fun(f, args...; error_nonfinite = true) # remember to update error_nonfinite in debug_system() docstring
    # Currently we don't really support complex numbers
    return maketerm(SymbolicT, LoggedFun(f, args, error_nonfinite), args, nothing)
end

function debug_sub(eq::Equation, funcs; kw...)
    return debug_sub(eq.lhs, funcs; kw...) ~ debug_sub(eq.rhs, funcs; kw...)
end
function debug_sub(ex, funcs; kw...)
    iscall(ex) || return ex
    f = operation(ex)
    args = map(ex -> debug_sub(ex, funcs; kw...), arguments(ex))
    return f in funcs ? logged_fun(f, args...; kw...) :
        maketerm(typeof(ex), f, args, metadata(ex))
end

"""
    $(TYPEDSIGNATURES)

A function which returns `NaN` if `condition` fails, and `0.0` otherwise.
"""
function _nan_condition(condition)
    # Sparsity tracers represent comparisons without a Boolean value. Their `ifelse`
    # overloads can combine the constant branches without introducing dependencies.
    return ifelse(condition, 0.0, NaN)
end

@register_symbolic _nan_condition(condition::Bool)

"""
    $(TYPEDSIGNATURES)

A function which takes a condition `expr` and returns `NaN` if it is false,
and zero if it is true. In case the condition is false and `log == true`,
`message` will be logged as an `@error`.
"""
function _debug_assertion(expr::Bool, message::String, log::Bool)
    value = _nan_condition(expr)
    isnan(value) || return value
    log && @error message
    return value
end

@register_symbolic _debug_assertion(expr::Bool, message::String, log::Bool)

"""
Boolean parameter added to models returned from `debug_system` to control logging of
assertions.
"""
const ASSERTION_LOG_VARIABLE = only(@parameters __log_assertions_ₘₜₖ::Bool = false)

"""
    $(TYPEDSIGNATURES)

Get a symbolic expression for all the assertions in `sys`. The expression returns `NaN`
if any of the assertions fail, and `0.0` otherwise. If `ASSERTION_LOG_VARIABLE` is a
parameter in the system, it will control whether the message associated with each
assertion is logged when it fails.
"""
function get_assertions_expr(sys::AbstractSystem)
    asserts = assertions(sys)
    term = 0
    if is_parameter(sys, ASSERTION_LOG_VARIABLE)
        for (k, v) in asserts
            term += _debug_assertion(k, "Assertion $k failed:\n$v", ASSERTION_LOG_VARIABLE)
        end
    else
        for (k, v) in asserts
            term += _nan_condition(k)
        end
    end
    return term
end

# `u` is the flat state vector, while an array unknown occupies `length` consecutive entries of it.
function unknowns_substitution_map(unks, u)
    u = collect(Iterators.Stateful(u)) # `u` may be indexed from any origin; read it in iteration order
    map = Dict{SymbolicT, SymbolicT}()
    offset = 0
    for unk in unks
        if SymbolicUtils.symtype(unk) <: AbstractArray
            n = length(unk)
            slice = reshape(u[(offset + 1):(offset + n)], size(unk))
            map[unk] = SymbolicUtils.Const{SymReal}(offset_array(first.(axes(unk)), slice))
            offset += n
        else
            offset += 1
            map[unk] = u[offset]
        end
    end
    return map
end

function SciMLBase.diagnose_symbolic_instability(sys::AbstractSystem, u, uprev)
    diagnosis = String[]

    #check for assertion failures
    unks = unknowns(sys)
    curr_substitution_map = unknowns_substitution_map(unks, u)
    prev_substitution_map = unknowns_substitution_map(unks, uprev)

    for (cond, msg) in assertions(sys)
        subclauses = String[]
        find_failing_subterms(cond, prev_substitution_map, curr_substitution_map, subclauses)
        if !isempty(subclauses)
            push!(diagnosis, "\n\nAssertion violated: $cond - \"$msg\"")
            append!(diagnosis, subclauses)
        end
    end

    #find the terms that blow up
    # the analysis must not replace the solver's result with an exception
    singularities = try
        find_singularities(sys, prev_substitution_map)
    catch err
        err isa Union{InterruptException, OutOfMemoryError} && rethrow()
        String["The analysis itself failed with $(nameof(typeof(err)))."]
    end
    if !isempty(singularities)
        push!(diagnosis, "\nSymbolic Analysis of MTK System:")
        append!(diagnosis, singularities)
    end

    bound_violations = String[]
    for (v, state_value) in zip(flat_unknowns(sys), u)
        val = Symbolics.value(state_value)
        val isa Real || continue
        lo, hi = map(Symbolics.value, getbounds(v))
        (lo isa Real && hi isa Real) || continue
        if val > hi
            push!(
                bound_violations,
                "   $v exceeded its upper bound $hi (value: $val)"
            )
        elseif val < lo
            push!(
                bound_violations,
                "   $v fell below its lower bound $lo (value: $val)"
            )
        end
    end
    if !isempty(bound_violations)
        push!(diagnosis, "\nDeclared variable bounds violated:")
        append!(diagnosis, bound_violations)
    end

    return isempty(diagnosis) ? "" : join(diagnosis, "\n")
end

# At most this many findings are listed; the rest are only counted.
const DIAGNOSIS_MAX_FINDINGS = 50

# How likely a finding is to be why the integration failed. Findings are listed most likely
# first, so that the cap on their number never hides a term that blows up behind a large
# one that is only being amplified.
const FINDING_BLOWS_UP = 0
const FINDING_AMPLIFIED = 1

"""
    $(TYPEDEF)

State of the search for the terms that blow up at the last accepted state.

The search reports only the terms themselves, never whole equations: it walks
`equations(sys)` and the observed equations they use as they are, without substituting the
observed equations into each other (which `full_equations` does, and which grows
exponentially with the depth of the observed chain). A term in an equation is then a small
expression of unknowns, observed variables and parameters.
"""
struct SingularityAnalysis{S}
    # substitutes the state the integrator failed from, folding numbers
    subber::S
    # each finding's priority and a function that builds its text, which is only called if
    # the finding is listed
    findings::Vector{Tuple{Int, Any}}
    # subexpressions already checked
    visited::IdDict{SymbolicT, Nothing}
    # what a subexpression may depend on to evaluate to a number: the analysis has no
    # parameter values, so only subexpressions of the unknowns and the observed variables
    # valued from them can be evaluated
    evaluable_atoms::Set{SymbolicT}
    evaluable::IdDict{SymbolicT, Bool}
    # equations in which an evaluation threw, and the terms reported as throwing: each is
    # reported once
    failed::Set{Equation}
    throwing::Set{SymbolicT}
    # whether a subexpression contains an `ifelse`
    has_ifelse::IdDict{SymbolicT, Bool}
end

function SingularityAnalysis(sys::AbstractSystem, substitution_map)
    # substituting numbers adds their results to the IR: use a copy, so that the system's
    # IR does not grow with every diagnosis
    # and the observed variables' values are added to a copy of the substitutions
    rules = Dict{SymbolicT, SymbolicT}(substitution_map)
    # a parameter bound to a number has a value without the parameter object. A variable's
    # binding is only its initial value, so the state at hand is used instead.
    for (k, v) in bindings(sys)
        k = unwrap(k)
        (isparameter(k) && !haskey(rules, k)) || continue
        v = unwrap(v)
        val = SymbolicUtils.isconst(v) ? unwrap_const(v) : v
        (val isa Number || (val isa AbstractArray && all(x -> x isa Number, val))) || continue
        if val isa AbstractArray
            val = offset_array(first.(axes(k)), val)
        end
        rules[k] = SymbolicUtils.Const{SymReal}(val)
    end
    subber = SymbolicUtils.IRSubstituter{true}(copy(get_irstructure(sys)), rules)
    return SingularityAnalysis(
        subber, Tuple{Int, Any}[], IdDict{SymbolicT, Nothing}(),
        Set{SymbolicT}(keys(rules)), IdDict{SymbolicT, Bool}(), Set{Equation}(),
        Set{SymbolicT}(), IdDict{SymbolicT, Bool}()
    )
end

"""
    $(TYPEDSIGNATURES)

The terms of the equations of `sys` that blow up, or are about to, at the state given by
`substitution_map`, one message each. Only the observed equations that the equations use
are checked: the others cannot be why the integration failed. Array equations are checked
element by element, so that a message names the elements that blow up.
"""
function find_singularities(sys::AbstractSystem, substitution_map)
    ctx = SingularityAnalysis(sys, substitution_map)
    eqs = equations(sys)
    obs = used_observed(eqs, observed(sys))
    # value the observed variables (`observed` is sorted so that each one only depends on
    # those before it); an observed variable that cannot be valued stays symbolic
    for (_, eq) in obs
        val = value_at_state(eq.rhs, ctx)
        val === nothing && continue
        lhs = unwrap(eq.lhs)
        ctx.subber.rules[lhs] = SymbolicUtils.Const{SymReal}(val)
        push!(ctx.evaluable_atoms, lhs)
        # an observed array is valued as soon as its last element is, so that the observed
        # variables after it that use the whole array, such as `z ~ sum(w)`, are valued too
        if SU.iscall(lhs) && SU.operation(lhs) === getindex &&
                value_observed_array!(ctx, unwrap(SU.arguments(lhs)[1]))
            empty!(ctx.evaluable)
        end
    end
    # what can be evaluated has changed with the observed variables valued
    empty!(ctx.evaluable)
    for (i, eq) in enumerate(eqs), seq in scalarize_array_equations([eq])
        find_singular_subterms(EquationLabel(seq, i), seq.rhs, ctx)
    end
    for (i, eq) in obs
        find_singular_subterms(EquationLabel(eq, i), eq.rhs, ctx)
    end
    return list_findings(ctx)
end

# The texts of at most `DIAGNOSIS_MAX_FINDINGS` findings, most likely causes first and
# otherwise in the order they were found, and how many more there are.
function list_findings(ctx::SingularityAnalysis)
    findings = sort(ctx.findings; by = first, alg = MergeSort)
    n = min(length(findings), DIAGNOSIS_MAX_FINDINGS)
    diagnosis = String[findings[k][2]() for k in 1:n]
    if length(findings) > n
        push!(diagnosis, "(and $(length(findings) - n) more of these)")
    end
    return diagnosis
end

# The observed equations that the equations use, found by `visit_observed!`. An array
# equation is scalarized only once it is used, since scalarizing every one of them is slow
# on systems with large arrays.
struct ObservedUses
    obs::Vector{Equation}
    # the observed equations that define each variable: an array variable is defined by
    # those of its elements, or by an array equation
    defs::Dict{SymbolicT, Vector{Int}}
    # the scalarized observed equations, and the index of each one's left-hand side
    elements::Dict{Int, Vector{Equation}}
    element_index::Dict{Int, Dict{SymbolicT, Int}}
    # the scalarized observed equations used so far, as (observed index, element index)
    used::Set{Tuple{Int, Int}}
    queue::Vector{Tuple{Int, Int}}
    seen::IdDict{SymbolicT, Nothing}
end

function ObservedUses(obs)
    obs = collect(Equation, obs)
    defs = Dict{SymbolicT, Vector{Int}}()
    for (i, eq) in enumerate(obs)
        lhs = unwrap(eq.lhs)
        push!(get!(() -> Int[], defs, lhs), i)
        if SU.iscall(lhs) && SU.operation(lhs) === getindex
            push!(get!(() -> Int[], defs, unwrap(SU.arguments(lhs)[1])), i)
        end
    end
    return ObservedUses(
        obs, defs, Dict{Int, Vector{Equation}}(), Dict{Int, Dict{SymbolicT, Int}}(),
        Set{Tuple{Int, Int}}(), Tuple{Int, Int}[], IdDict{SymbolicT, Nothing}()
    )
end

function scalarized(uses::ObservedUses, i::Int)
    return get!(uses.elements, i) do
        seqs = scalarize_array_equations(Equation[uses.obs[i]])
        uses.element_index[i] = Dict{SymbolicT, Int}(
            unwrap(seq.lhs) => k for (k, seq) in enumerate(seqs)
        )
        seqs
    end
end

function use_observed!(uses::ObservedUses, i::Int, k::Int)
    (i, k) in uses.used && return nothing
    push!(uses.used, (i, k))
    push!(uses.queue, (i, k))
    return nothing
end

function use_all_observed!(uses::ObservedUses, i::Int)
    for k in eachindex(scalarized(uses, i))
        use_observed!(uses, i, k)
    end
    return nothing
end

function visit_observed!(uses::ObservedUses, expr)
    expr = unwrap(expr)
    expr isa SymbolicT || return nothing
    haskey(uses.seen, expr) && return nothing
    uses.seen[expr] = nothing
    for i in get(uses.defs, expr, ())
        use_all_observed!(uses, i)
    end
    SU.iscall(expr) || return nothing
    args = SU.arguments(expr)
    root = SU.operation(expr) === getindex ? unwrap(args[1]) : nothing
    if root isa SymbolicT && haskey(uses.defs, root)
        # an element of an observed array variable: only its own equation is used, not
        # those of the other elements
        if !haskey(uses.defs, expr)
            for i in uses.defs[root]
                is_array_equation(uses.obs[i]) || continue
                scalarized(uses, i)
                k = get(uses.element_index[i], expr, nothing)
                k === nothing ? use_all_observed!(uses, i) : use_observed!(uses, i, k)
            end
        end
        for k in 2:length(args)
            visit_observed!(uses, args[k])
        end
    else
        for arg in args
            visit_observed!(uses, arg)
        end
    end
    return nothing
end

"""
    $(TYPEDSIGNATURES)

The (scalarized) observed equations in `obs` that the equations `eqs` use, directly or
through other observed equations, in the order of `obs`, each with its index in `obs`.
"""
function used_observed(eqs, obs)
    uses = ObservedUses(obs)
    for eq in eqs
        visit_observed!(uses, eq.rhs)
    end
    while !isempty(uses.queue)
        i, k = pop!(uses.queue)
        visit_observed!(uses, scalarized(uses, i)[k].rhs)
    end
    return Tuple{Int, Equation}[(i, scalarized(uses, i)[k]) for (i, k) in sort!(collect(uses.used))]
end

"""
    $(TYPEDSIGNATURES)

Value the observed array variable `root` if all of its elements have values, so that terms
that use the whole array, such as `sum(w)`, can be evaluated. Returns whether it was valued.
"""
function value_observed_array!(ctx::SingularityAnalysis, root)
    rules = ctx.subber.rules
    haskey(rules, root) && return false
    vals = Any[]
    for idx in SU.stable_eachindex(root)
        el = unwrap(root[idx])
        haskey(rules, el) || return false
        val = unwrap_const(rules[el])
        val isa Number || return false
        push!(vals, val)
    end
    # `stable_eachindex` runs through the indices in column-major order
    vals = reshape(map(identity, vals), size(root))
    rules[root] = SymbolicUtils.Const{SymReal}(offset_array(first.(axes(root)), vals))
    push!(ctx.evaluable_atoms, root)
    return true
end

# Where a finding is: the equation for its left-hand side, or for an algebraic equation,
# its index in `equations(sys)` (or `observed(sys)`).
struct EquationLabel
    eq::Equation
    index::Int
end
function Base.show(io::IO, label::EquationLabel)
    lhs = unwrap(label.eq.lhs)
    if _iszero(lhs)
        print(io, "in algebraic equation ", label.index)
    else
        print(io, "in the equation for ", lhs)
    end
    return nothing
end

"""
    $(TYPEDSIGNATURES)

Whether `expr` depends only on the unknowns and the observed variables valued from them, so
that substituting the state gives a number. Substituting into anything else (a subexpression
with a parameter) only builds a new, often much larger, symbolic expression, which on large
systems runs out of memory.
"""
function is_evaluable(expr, ctx::SingularityAnalysis)
    expr = unwrap(expr)
    expr isa SymbolicT || return true
    expr in ctx.evaluable_atoms && return true
    SymbolicUtils.isconst(expr) && return true
    # a variable that is not an unknown, e.g. a parameter
    SymbolicUtils.iscall(expr) || return false
    op = SymbolicUtils.operation(expr)
    # `p(t)` (a discrete), `Initial(x)`, `Pre(p)`, ...
    (op isa SymbolicT || op isa SU.Operator) && return false
    return get!(ctx.evaluable, expr) do
        all(arg -> is_evaluable(arg, ctx), SymbolicUtils.arguments(expr))
    end
end

# The value of `expr` at the last accepted state: a number, an array of numbers, or
# `nothing` if it does not evaluate to either. Throws if evaluating it throws.
function evaluate_at_state(expr, ctx::SingularityAnalysis)
    expr = unwrap(expr)
    expr isa SymbolicT || return expr isa Number ? expr : nothing
    is_evaluable(expr, ctx) || return nothing
    val = has_ifelse(expr, ctx) ? evaluate_taken_branches(expr, ctx) :
        Symbolics.value(ctx.subber(expr))
    val isa Number && return val
    val isa AbstractArray && all(x -> x isa Number, val) && return val
    return nothing
end

function has_ifelse(expr, ctx::SingularityAnalysis)
    expr = unwrap(expr)
    expr isa SymbolicT && SU.iscall(expr) || return false
    return get!(ctx.has_ifelse, expr) do
        SU.operation(expr) === ifelse || any(arg -> has_ifelse(arg, ctx), SU.arguments(expr))
    end
end

# Substituting folds both branches of an `ifelse`, and the one that its condition does not
# take can throw, e.g. `sqrt(x)` in `ifelse(x > 0, sqrt(x), 0)` at `x < 0`. So a term with an
# `ifelse` is evaluated argument by argument, and an `ifelse` only in the branch it takes.
function evaluate_taken_branches(expr, ctx::SingularityAnalysis)
    has_ifelse(expr, ctx) || return Symbolics.value(ctx.subber(expr))
    vals = Any[]
    for arg in taken_args(expr, ctx)
        val = evaluate_at_state(arg, ctx)
        val === nothing && return nothing
        push!(vals, val)
    end
    return SU.operation(expr) === ifelse ? vals[2] : SU.operation(expr)(vals...)
end

# The arguments of `expr` that its value depends on at the last accepted state: for an
# `ifelse` whose condition has a value, the condition and the branch that it takes.
function taken_args(expr, ctx::SingularityAnalysis)
    args = SU.arguments(expr)
    SU.operation(expr) === ifelse || return args
    cond = try
        evaluate_at_state(args[1], ctx)
    catch err
        err isa Union{InterruptException, OutOfMemoryError} && rethrow()
        nothing
    end
    cond isa Bool || return args
    return [args[1], cond ? args[2] : args[3]]
end

"""
    $(TYPEDSIGNATURES)

The value of `expr` at the last state the integrator accepted: a number, an array of
numbers, or `nothing` if it does not evaluate to either.

Evaluating it can throw, e.g. `sqrt` of a negative number. The analysis must not replace
the solver's result with an exception, so the term that throws is reported as a finding
`at` the given equation (if any) and `nothing` is returned. The whole substitution is
guarded, so an error in it is reported as the term throwing; interrupts and running out of
memory are rethrown.
"""
function value_at_state(expr, ctx::SingularityAnalysis, at = nothing)
    return try
        evaluate_at_state(expr, ctx)
    catch err
        err isa Union{InterruptException, OutOfMemoryError} && rethrow()
        at === nothing || evaluation_failed!(at, expr, err, ctx)
        nothing
    end
end

# The value of `expr` at the last accepted state if it is a real number, otherwise `nothing`.
function real_value_at_state(expr, ctx::SingularityAnalysis, at)
    val = value_at_state(expr, ctx, at)
    return val isa Real ? val : nothing
end

function evaluation_failed!(at::EquationLabel, expr, err, ctx::SingularityAnalysis)
    # the terms that contain the failing one fail too: report only the first
    at.eq in ctx.failed && return nothing
    push!(ctx.failed, at.eq)
    term, args = throwing_term(expr, ctx)
    # a term that several equations use is reported once
    term in ctx.throwing && return nothing
    push!(ctx.throwing, term)
    add_finding!(ctx) do
        "$at: $term threw $(nameof(typeof(err))) at the last accepted state$(argument_values(args))."
    end
    return nothing
end

"""
    $(TYPEDSIGNATURES)

The smallest term of `expr` whose evaluation throws, and the values of its arguments (which
do not throw).
"""
function throwing_term(expr, ctx::SingularityAnalysis)
    expr = unwrap(expr)
    while SU.iscall(expr)
        args = taken_args(expr, ctx)
        vals = Any[]
        next = nothing
        for arg in args
            val = try
                evaluate_at_state(arg, ctx)
            catch err
                err isa Union{InterruptException, OutOfMemoryError} && rethrow()
                next = arg
                break
            end
            push!(vals, val)
        end
        next === nothing && return expr, vals
        expr = unwrap(next)
    end
    return expr, Any[]
end

function argument_values(vals)
    any(v -> v isa Number, vals) || return ""
    return " (arguments: " * join((v isa Number ? format_value(v) : "?" for v in vals), ", ") * ")"
end

# `message()` builds the finding's text, only if it is listed.
function add_finding!(message, ctx::SingularityAnalysis, priority = FINDING_BLOWS_UP)
    push!(ctx.findings, (priority, message))
    return nothing
end

function find_singular_subterms(at::EquationLabel, expr, ctx::SingularityAnalysis)
    expr = unwrap(expr)
    !SymbolicUtils.iscall(expr) && return nothing
    haskey(ctx.visited, expr) && return nothing
    ctx.visited[expr] = nothing
    op = SymbolicUtils.operation(expr)
    args = SymbolicUtils.arguments(expr)
    nfindings = length(ctx.findings)
    # valuing the whole term first values all of its subterms in one substitution
    threw = false
    val = try
        evaluate_at_state(expr, ctx)
    catch err
        err isa Union{InterruptException, OutOfMemoryError} && rethrow()
        threw = true
        evaluation_failed!(at, expr, err, ctx)
        nothing
    end

    # a term that throws is reported as such, and not again by the checks of its operator
    if threw
    elseif op === (/) #division, singular if we divide by small thing
        d = value_at_state(args[2], ctx, at)
        if d isa Number && abs(d) < 1.0e-10
            add_finding!(ctx) do
                "$at: division by very small value $(args[2]) ≈ $(format_value(d)) leads to singularity."
            end
        end
    elseif op === log #singular if we log small thing
        x = real_value_at_state(args[1], ctx, at)
        if x !== nothing && x <= 1.0e-10
            add_finding!(ctx) do
                "$at: log of $(args[1]) = $(format_value(x)) near/at singularity (derivative blows up)."
            end
        end
    elseif op === sqrt
        x = real_value_at_state(args[1], ctx, at)
        if x !== nothing && x < 1.0e-10
            add_finding!(ctx) do
                "$at: sqrt of $(args[1]) = $(format_value(x)) near/at singularity (derivative blows up)."
            end
        end
    elseif op === (^)
        e = real_value_at_state(args[2], ctx, at)
        b = e === nothing ? nothing : real_value_at_state(args[1], ctx, at)
        if e !== nothing && b !== nothing #two cases
            if e < 0 && abs(b) < 1.0e-10
                add_finding!(ctx) do
                    "$at: ($(args[1])) raised to power $e with base ≈ $(format_value(b)) going to 0; result diverges."
                end
            elseif e > 0 && abs(b) > 1
                # an amplified term that overflows blows up
                priority = val isa Number && !isfinite(val) ? FINDING_BLOWS_UP : FINDING_AMPLIFIED
                add_finding!(ctx, priority) do
                    "$at: ($(args[1]) ≈ $(format_value(b))) raised to power $e - base magnitude is large and being amplified."
                end
            end
        end
    end
    # a term that is not finite although its arguments are, e.g. `exp` overflowing
    if val isa Number && !isfinite(val) && length(ctx.findings) == nfindings
        nonfinite_term!(at, expr, val, ctx)
    end

    # a branch of an `ifelse` that its condition does not take cannot blow up
    for arg in taken_args(expr, ctx)
        find_singular_subterms(at, arg, ctx)
    end
    return nothing
end

# Report `expr`, whose value `val` is not finite, if the values of its arguments are: the
# terms that contain it are not finite either, but only this one blows up.
function nonfinite_term!(at::EquationLabel, expr, val, ctx::SingularityAnalysis)
    vals = Any[]
    for arg in taken_args(expr, ctx)
        v = value_at_state(arg, ctx)
        # an array argument, such as a whole observed array in `sum(w)`, is finite if all of
        # its elements are
        finite = v isa Number ? isfinite(v) : v isa AbstractArray && all(isfinite, v)
        finite || return nothing
        push!(vals, v)
    end
    add_finding!(ctx) do
        "$at: $expr = $(format_value(val)) is not finite$(argument_values(vals))."
    end
    return nothing
end

format_value(x::Real) = @sprintf("%.4g", x)
format_value(x) = string(x)

function find_failing_subterms(cond, prev_map, curr_map, diagnosis)
    c = Symbolics.unwrap(cond)
    !SymbolicUtils.iscall(c) && return diagnosis
    op = SymbolicUtils.operation(c)
    args = SymbolicUtils.arguments(c)

    if (op === (<) || op === (>) || op === (<=) || op === (>=)) && length(args) == 2
        #compare using previous non-nan values to find violating subclauses, then output current values
        lhs = Symbolics.value(Symbolics.substitute(args[1], prev_map))
        rhs = Symbolics.value(Symbolics.substitute(args[2], prev_map))
        if lhs isa Real && rhs isa Real
            # small margin -> violated
            margin = (op === (<) || op === (<=)) ? rhs - lhs : lhs - rhs
            if margin <= 1.0e-6
                push!(diagnosis, "   subclause `$c` violated: $(clause_values(c, curr_map))")
            end
        end
    elseif op === (!=) && length(args) == 2
        lhs = Symbolics.value(Symbolics.substitute(args[1], prev_map))
        rhs = Symbolics.value(Symbolics.substitute(args[2], prev_map))
        if lhs isa Number && rhs isa Number && abs(lhs - rhs) <= 1.0e-6
            push!(diagnosis, "   subclause `$c` violated: $(clause_values(c, curr_map))")
        end
    elseif op === (==) && length(args) == 2
        lhs = Symbolics.value(Symbolics.substitute(args[1], prev_map))
        rhs = Symbolics.value(Symbolics.substitute(args[2], prev_map))
        if lhs isa Number && rhs isa Number && abs(lhs - rhs) > 1.0e-6
            push!(diagnosis, "   subclause `$c` violated: $(clause_values(c, curr_map))")
        end
    else #recurse
        for arg in args
            find_failing_subterms(arg, prev_map, curr_map, diagnosis)
        end
    end
    return diagnosis
end

function clause_values(c, curr_map)
    parts = String[]
    for v in Symbolics.get_variables(c)
        val = Symbolics.value(Symbolics.substitute(v, curr_map))
        push!(parts, "$v = $(format_value(val))")
    end
    return join(parts, ", ")
end
