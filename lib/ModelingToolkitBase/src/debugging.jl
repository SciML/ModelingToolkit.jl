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
    singularities = find_singularities(sys, prev_substitution_map)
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
mutable struct SingularityAnalysis{S}
    # substitutes the state the integrator failed from, folding numbers
    const subber::S
    # each finding's priority and a function that builds its text, which is only called if
    # the finding is listed
    const findings::Vector{Tuple{Int, Any}}
    # subexpressions already checked
    const visited::IdDict{SymbolicT, Nothing}
    # what a subexpression may depend on to evaluate to a number: the analysis has no
    # parameter values, so only subexpressions of the unknowns and the observed variables
    # valued from them can be evaluated
    const evaluable_atoms::Set{SymbolicT}
    const evaluable::IdDict{SymbolicT, Bool}
    # equations in which an evaluation threw; this is reported once per equation
    const failed::Set{Equation}
end

function SingularityAnalysis(sys::AbstractSystem, substitution_map)
    # substituting numbers adds their results to the IR: use a copy, so that the system's
    # IR does not grow with every diagnosis
    # and the observed variables' values are added to a copy of the substitutions
    subber = SymbolicUtils.IRSubstituter{true}(copy(get_irstructure(sys)), copy(substitution_map))
    return SingularityAnalysis(
        subber, Tuple{Int, Any}[], IdDict{SymbolicT, Nothing}(),
        Set{SymbolicT}(keys(substitution_map)), IdDict{SymbolicT, Bool}(), Set{Equation}()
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
        ctx.subber.rules[unwrap(eq.lhs)] = SymbolicUtils.Const{SymReal}(val)
        push!(ctx.evaluable_atoms, unwrap(eq.lhs))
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

"""
    $(TYPEDSIGNATURES)

The (scalarized) observed equations in `obs` that the equations `eqs` use, directly or
through other observed equations, in the order of `obs`, each with its index in `obs`.
"""
function used_observed(eqs, obs)
    scalar_obs = Tuple{Int, Equation}[]
    for (i, eq) in enumerate(obs), seq in scalarize_array_equations([eq])
        push!(scalar_obs, (i, seq))
    end
    # the observed equations that define each variable: an array variable is defined by
    # those of its elements
    defs = Dict{SymbolicT, Vector{Int}}()
    for (k, (_, eq)) in enumerate(scalar_obs)
        lhs = unwrap(eq.lhs)
        push!(get!(() -> Int[], defs, lhs), k)
        if SU.iscall(lhs) && SU.operation(lhs) === getindex
            push!(get!(() -> Int[], defs, SU.arguments(lhs)[1]), k)
        end
    end
    used = falses(length(scalar_obs))
    seen = IdDict{SymbolicT, Nothing}()
    queue = Int[]
    function visit(expr)
        expr = unwrap(expr)
        expr isa SymbolicT || return
        haskey(seen, expr) && return
        seen[expr] = nothing
        for k in get(defs, expr, ())
            used[k] || (used[k] = true; push!(queue, k))
        end
        SU.iscall(expr) || return
        args = SU.arguments(expr)
        if SU.operation(expr) === getindex && haskey(defs, expr)
            # an element of an observed array variable: only its own equation is used,
            # not those of the other elements
            for k in 2:length(args)
                visit(args[k])
            end
        else
            foreach(visit, args)
        end
        return
    end
    foreach(eq -> visit(eq.rhs), eqs)
    while !isempty(queue)
        visit(scalar_obs[pop!(queue)][2].rhs)
    end
    return scalar_obs[used]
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
    val = Symbolics.value(ctx.subber(expr))
    val isa Number && return val
    val isa AbstractArray && all(x -> x isa Number, val) && return val
    return nothing
end

"""
    $(TYPEDSIGNATURES)

The value of `expr` at the last state the integrator accepted: a number, an array of
numbers, or `nothing` if it does not evaluate to either.

Evaluating it can throw, e.g. `sqrt` of a negative number. The analysis must not replace
the solver's result with an exception, so the term that throws is reported as a finding
`at` the given equation (if any) and `nothing` is returned. Only the evaluation of the
model's own expressions is guarded, and interrupts and running out of memory are rethrown;
errors in the analysis itself are not caught.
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
        args = SU.arguments(expr)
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
    val = value_at_state(expr, ctx, at)

    if op === (/) #division, singular if we divide by small thing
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
                add_finding!(ctx, FINDING_AMPLIFIED) do
                    "$at: ($(args[1]) ≈ $(format_value(b))) raised to power $e - base magnitude is large and being amplified."
                end
            end
        end
    end
    # a term that is not finite although its arguments are, e.g. `exp` overflowing
    if val isa Number && !isfinite(val) && length(ctx.findings) == nfindings
        nonfinite_term!(at, expr, val, args, ctx)
    end

    for arg in args
        find_singular_subterms(at, arg, ctx)
    end
    return nothing
end

# Report `expr`, whose value `val` is not finite, if the values of its arguments are: the
# terms that contain it are not finite either, but only this one blows up.
function nonfinite_term!(at::EquationLabel, expr, val, args, ctx::SingularityAnalysis)
    vals = Any[]
    for arg in args
        v = value_at_state(arg, ctx)
        (v isa Number && isfinite(v)) || return nothing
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
