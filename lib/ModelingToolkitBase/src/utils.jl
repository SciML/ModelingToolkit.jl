get_iv(D::Differential) = D.x

const SHOW_API_GUIDANCE = Ref(true)

const EXPERIMENTAL_API_GUIDANCE_NOTE = """
!!! warning "Experimental"

    This is experimental and unsupported. It may change or be removed in any release,
    without a breaking version bump. Verbosity across the SciML ecosystem is moving to
    SciMLLogging.jl, and this setting is expected to be replaced by an option there once
    ModelingToolkit adopts it.
"""

"""
    $(TYPEDSIGNATURES)

Whether error messages include guidance phrased in terms of the ModelingToolkit API. See
[`show_api_guidance!`](@ref).

$EXPERIMENTAL_API_GUIDANCE_NOTE
"""
show_api_guidance() = SHOW_API_GUIDANCE[]

"""
    $(TYPEDSIGNATURES)

Set whether error messages include guidance phrased in terms of the ModelingToolkit API,
such as which keyword argument of a problem constructor to pass, and return the previous
setting.

This is meant for front ends which present a modelling language of their own, in which
advice to call `ODEProblem` or to pass `initialization_eqs` would send users looking for
something their language does not have. Such a front end can call
`show_api_guidance!(false)` once when it loads, and add guidance of its own. What went
wrong is still described in full; only the part of the message which names ModelingToolkit
functions and keyword arguments is left out.

$EXPERIMENTAL_API_GUIDANCE_NOTE
"""
function show_api_guidance!(show::Bool)
    old = SHOW_API_GUIDANCE[]
    SHOW_API_GUIDANCE[] = show
    return old
end

"""
    $(TYPEDSIGNATURES)

Turn `x(t)` into `x`
"""
function detime_dvs(op)
    return if !iscall(op)
        op
    elseif issym(operation(op))
        SSym(nameof(operation(op)); type = symtype(op), shape = SU.shape(op))
    else
        maketerm(
            typeof(op), operation(op), detime_dvs.(arguments(op)),
            metadata(op)
        )
    end
end

"""
    $(TYPEDSIGNATURES)

Reverse `detime_dvs` for the given `dvs` using independent variable `iv`.
"""
function retime_dvs(op, dvs, iv)
    issym(op) && return SSym(nameof(op); type = FnType{Tuple{symtype(iv)}, symtype(op)}, shape = SU.ShapeVecT())(iv)
    return iscall(op) ?
        maketerm(
            typeof(op), operation(op), retime_dvs.(arguments(op), (dvs,), (iv,)),
            metadata(op)
        ) :
        op
end

function modified_unknowns!(munknowns, e::Equation, unknownlist = nothing)
    return get_variables!(munknowns, e.lhs, unknownlist)
end

function todict(d)
    eltype(d) <: Pair || throw(ArgumentError("The variable-value mapping must be a Dict."))
    return d isa Dict ? d : Dict(d)
end

function _readable_code(ex)
    ex isa Expr || return ex
    if ex.head === :call
        f, args = ex.args[1], ex.args[2:end]
        if f isa Function && (nf = nameof(f); Base.isoperator(nf))
            expr = Expr(:call, nf)
            for a in args
                push!(expr.args, _readable_code(a))
            end
            return expr
        end
    end
    expr = Expr(ex.head)
    for a in ex.args
        push!(expr.args, _readable_code(a))
    end
    return expr
end

function rec_remove_macro_linenums!(expr)
    if expr isa Expr
        if expr.head === :macrocall
            expr.args[2] = nothing
            rec_remove_macro_linenums!(expr.args[3])
        else
            for ex in expr.args
                rec_remove_macro_linenums!(ex)
            end
        end
    end
    return expr
end
function readable_code(expr)
    expr = Base.remove_linenums!(_readable_code(expr))
    rec_remove_macro_linenums!(expr)
    return string(expr)
end

# System validation enums
"""
    const CheckNone

Value that can be provided to the `check` keyword of `System` to disable checking of input.
"""
const CheckNone = 0
"""
    const CheckAll

Value that can be provided to the `check` keyword of `System` to enable all input
validation.
"""
const CheckAll = 1 << 0
"""
    const CheckComponents

Value that can be provided to the `check` keyword of `System` to only enable checking of
basic components of the system, such as equations, variables, etc.
"""
const CheckComponents = 1 << 1
"""
    const CheckUnits

Value that can be provided to the `check` keyword of `System` to enable checking of units.
"""
const CheckUnits = 1 << 2

function check_independent_variables(ivs, verbosity = DEFAULT_MTK_VERBOSE)
    for iv in ivs
        isparameter(iv) || @invokelatest warn_indepvar(iv, verbosity)
    end
    return
end

@noinline function warn_indepvar(iv::SymbolicT, verbosity)
    @SciMLMessage(
        "Independent variable $iv should be defined with @independent_variables $iv.",
        verbosity, :independent_variable_not_parameter
    )
    return nothing
end

function check_parameters(ps, iv)
    for p in ps
        isequal(iv, p) &&
            throw(ArgumentError(lazy"Independent variable $iv not allowed in parameters."))
    end
    return
end

function is_delay_var(iv::SymbolicT, var::SymbolicT)
    return Moshi.Match.@match var begin
        BSImpl.Term(; f, args) => begin
            length(args) > 1 && return false
            arg = args[1]
            isequal(arg, iv) && return false
            return symtype(arg) <: Real
        end
        _ => false
    end
end

function check_variables(dvs, iv)
    for dv in dvs
        isequal(iv, dv) &&
            throw(ArgumentError(lazy"Independent variable $iv not allowed in dependent variables."))
        (is_delay_var(iv, dv) || SU.query(isequal(iv), dv)) ||
            throw(ArgumentError(lazy"Variable $dv is not a function of independent variable $iv."))
    end
    return
end

"""
    $(TYPEDSIGNATURES)

Whether `eq` is an array equation: its left-hand side is array-valued, so it stands for
one scalar equation per element.
"""
is_array_equation(eq::Equation) = SU.is_array_shape(SU.shape(eq.lhs))

"""
    $(TYPEDSIGNATURES)

Expand the array equations in `eqs` into one scalar equation per element, so that the
result has one equation per row of the generated code and of the mass matrix. Returns
`eqs` itself when it has no array equations.
"""
function scalarize_array_equations(eqs::Vector{Equation})
    any(is_array_equation, eqs) || return eqs
    new_eqs = Equation[]
    sizehint!(new_eqs, count_equation_rows(eqs))
    for eq in eqs
        if is_array_equation(eq)
            append!(new_eqs, vec(Symbolics.scalarize(eq)))
        else
            push!(new_eqs, eq)
        end
    end
    return new_eqs
end

function check_lhs(eq::Equation, ::Type{Differential}, dvs::Set)
    v = unwrap(eq.lhs)
    _iszero(v) && return
    if iscall(v)
        op = operation(v)
        if op isa Differential && isone(op.order)
            x = only(arguments(v))
            if SU.is_array_shape(SU.shape(x))
                # `D(u[2:4])` names the slice; each of its elements must be an unknown.
                all(idx -> x[idx] in dvs, SU.stable_eachindex(x)) && return
            elseif x in dvs
                return
            end
        end
    end
    error(lazy"$v is not a valid LHS. Please run mtkcompile before simulation.")
end
function check_lhs(eqs::Vector{Equation}, ::Type{Differential}, dvs::Set)
    for eq in eqs
        check_lhs(eq, Differential, dvs)
    end
    return
end

"""
    collect_ivs(eqs, op = Differential)

Get all the independent variables with respect to which differentials (`op`) are taken.
"""
function collect_ivs(eqs, ::Type{op} = Differential) where {op}
    vars = Set{SymbolicT}()
    ivs = Set{SymbolicT}()
    for eq in eqs
        SU.search_variables!(vars, eq; is_atomic = OperatorIsAtomic{op}())
        for v in vars
            if isoperator(v, op)
                collect_ivs_from_nested_operator!(ivs, v, op)
            end
        end
        empty!(vars)
    end
    return ivs
end

struct IndepvarCheckPredicate
    iv::SymbolicT
end

function (icp::IndepvarCheckPredicate)(ex::SymbolicT)
    return Moshi.Match.@match ex begin
        BSImpl.Term(; f) && if f isa Differential end => begin
            f = f::Differential
            isequal(f.x, icp.iv) || throw_multiple_iv(icp.iv, f.x)
            return false
        end
        _ => false
    end
end

@noinline function throw_multiple_iv(iv, newiv)
    throw(ArgumentError(lazy"Differential w.r.t. variable ($newiv) other than the independent variable ($iv) are not allowed."))
end

"""
    check_equations(eqs, iv)

Assert that equations are well-formed when building ODE, i.e., only containing a single independent variable.
"""
function check_equations(eqs::Vector{Equation}, iv::SymbolicT)
    icp = IndepvarCheckPredicate(iv)
    for eq in eqs
        SU.query(icp, eq.lhs)
        SU.query(icp, eq.rhs)
    end
    return
end

"""
    $(TYPEDSIGNATURES)

Assert that the subsystems have the appropriate namespacing behavior.
"""
function check_subsystems(systems)
    idxs = findall(!does_namespacing, systems)
    return isempty(idxs) || throw_bad_namespacing(systems, idxs)
end

@noinline function throw_bad_namespacing(systems, idxs)
    names = join("  " .* string.(nameof.(systems[idxs])), "\n")
    throw(ArgumentError("All subsystems must have namespacing enabled. The following subsystems do not perform namespacing:\n$(names)"))
end

"""
Get all the independent variables with respect to which differentials are taken.
"""
function collect_ivs_from_nested_operator!(ivs, x, target_op)
    if !iscall(x)
        return
    end
    op = operation(unwrap(x))
    return if op isa target_op
        push!(ivs, get_iv(op))
        x = if target_op <: Differential
            op.x
        else
            error("Unknown target op type in collect_ivs $target_op. Pass Differential")
        end
        collect_ivs_from_nested_operator!(ivs, x, target_op)
    end
end

function iv_from_nested_derivative(x, op = Differential)
    return if iscall(x) &&
            (operation(x) == getindex || operation(x) == real || operation(x) == imag)
        iv_from_nested_derivative(arguments(x)[1], op)
    elseif iscall(x)
        operation(x) isa op ? iv_from_nested_derivative(arguments(x)[1], op) :
            arguments(x)[1]
    elseif issym(x)
        x
    else
        nothing
    end
end

"""
    $TYPEDSIGNATURES

Check the validity of `bindings` given the list of parameters `ps`. This method assumes
that there are no discrete values in `ps`.
"""
function check_bindings(ps::Vector{SymbolicT}, bindings::SymmapT)
    atomic_ps = AtomicArraySet()
    for p in ps
        push_as_atomic_array!(atomic_ps, p)
    end
    return check_bindings(atomic_ps, bindings)
end

function check_bindings_is_atomic(x::SymbolicT)
    return SU.default_is_atomic(x) && Moshi.Match.@match x begin
        BSImpl.Term(; f) && if f isa Operator end => f isa Initial
        BSImpl.Term(; f) && if f === getindex end => false
        _ => true
    end
end

"""
    $TYPEDSIGNATURES

Check if `bindings` are valid, given a list of parameters `atomic_ps`. Assumes no values in
`atomic_ps` are discretes.
"""
function check_bindings(atomic_ps::AtomicArraySet{Dict{SymbolicT, Nothing}}, bindings::SymmapT)
    varsbuf = Set{SymbolicT}()
    for p in atomic_ps
        val = get(bindings, p, COMMON_NOTHING)
        val === COMMON_NOTHING && continue
        if val === COMMON_MISSING
            if !is_variable_floatingpoint(p)
                throw(
                    ArgumentError(
                        """
                        `missing` bindings are only valid for solvable parameters! Non-floating \
                        point parameters cannot be solved for, and thus do not accept a binding \
                        of `missing`. Found invalid parameter $p of symtype $(symtype(p)).
                        """
                    )
                )
            end
        else
            # Known sizes must match; later symbolic substitution errors do not name the
            # parameter. For a callable parameter the shape is that of the return value,
            # while the binding is the function itself, so the sizes are not comparable.
            psh = SU.shape(p)
            vsh = SU.shape(val)
            if psh isa SU.ShapeVecT && vsh isa SU.ShapeVecT && !(symtype(p) <: FnType)
                if length(psh) != length(vsh) ||
                        any(i -> length(psh[i]) != length(vsh[i]), eachindex(psh))
                    psz = Tuple(map(length, psh))
                    vsz = Tuple(map(length, vsh))
                    throw(
                        ArgumentError(
                            "binding for $p has size $vsz, but $p has size $psz"
                        )
                    )
                end
            end
        end
        empty!(varsbuf)
        SU.search_variables!(varsbuf, val; is_atomic = check_bindings_is_atomic)
        setdiff!(varsbuf, atomic_ps)
        filter!(x -> getmetadata(x, SymScope, LocalScope()) isa LocalScope, varsbuf)
        filter!(!isinitial, varsbuf)
        isempty(varsbuf) && continue

        throw(
            ArgumentError(
                """
                Bindings for parameters can only be functions of other parameters. For parameter \
                $p, encountered binding $val which contains non-parameter symbolics $varsbuf. If \
                you intended $p to be a discrete variable, pass it as an unknown of the system.
                """
            )
        )
    end
    return
end

function check_no_parameter_equations_recurse(ex::SymbolicT)
    return iscall(ex) && !check_bindings_is_atomic(ex)
end

"""
    $TYPEDSIGNATURES

Return a 2-tuple, where the first element is a list of all parameter-only equations
in `sys`, and the second is all other equations.
"""
function find_all_parameter_equations(sys::AbstractSystem)
    varsbuf = Set{SymbolicT}()
    pareqs = Equation[]
    allowed_vars = as_atomic_array_set(unknowns(sys))
    foreach(Base.Fix1(push_as_atomic_array!, allowed_vars), observables(sys))
    foreach(Base.Fix1(push_as_atomic_array!, allowed_vars), get_all_discretes_fast(sys))
    rest_eqs = Equation[]
    for eq in equations(sys)
        empty!(varsbuf)
        SU.search_variables!(
            varsbuf, eq; is_atomic = check_bindings_is_atomic,
            recurse = check_no_parameter_equations_recurse
        )
        isempty(varsbuf) && (!SU.isconst(eq.lhs) || !SU.isconst(eq.rhs)) && continue
        # `allowed_vars` is keyed on whole arrays/records, so a projection has to be
        # matched through its parent rather than by exact identity.
        filter!(Base.Fix1(contains_possibly_indexed_element, allowed_vars), varsbuf)
        push!(isempty(varsbuf) ? pareqs : rest_eqs, eq)
    end

    return pareqs, rest_eqs
end

"""
    $(TYPEDSIGNATURES)

Validate that all equations of the system involve the unknowns/observables.
"""
function check_no_parameter_equations(sys::AbstractSystem)
    if !isempty(get_systems(sys))
        throw(ArgumentError("Expected flattened system"))
    end
    pareqs = find_all_parameter_equations(sys)[1]

    return if !isempty(pareqs)
        error(
            """
            The equations of a system must involve the unknowns/observables. The following \
            equations were found to have no unknowns/observables:
            $(join(string.(pareqs), "\n"))
            """
        )
    end
end

"""
    $TYPEDSIGNATURES

Verify that bound parameters have not been provided initial conditions. Requires the \
existence of an up-to-data `parameter_bindings_graph`.
"""
function check_no_bound_initial_conditions(sys::AbstractSystem)
    bound_ps = (get_parameter_bindings_graph(sys)::ParameterBindingsGraph).bound_ps
    ics = initial_conditions(sys)
    bound_ics = intersect(bound_ps, keys(ics))
    return isempty(bound_ics) || throw(BoundInitialConditionsError(collect(bound_ics)))
end

struct BoundInitialConditionsError <: Exception
    bound_pars::Vector{SymbolicT}
end

function Base.showerror(io::IO, err::BoundInitialConditionsError)
    return print(
        io, """
        Bound parameters cannot have initial conditions. The following bound parameters \
        were found to have initial conditions:
        $(join(string.(collect(err.bound_pars)), "\n"))
        """
    )
end

"""
    $(TYPEDSIGNATURES)

Check if the symbolic variable `v` has a default value.
"""
hasdefault(v) = hasmetadata(v, Symbolics.VariableDefaultValue)
"""
    $(TYPEDSIGNATURES)

Return the default value of symbolic variable `v`.
"""
getdefault(v) = value(Symbolics.getdefaultval(v))
"""
    $(TYPEDSIGNATURES)

Set the default value of symbolic variable `v` to `val`.
"""
function setdefault(v, val)
    return val === nothing ? v : wrap(setdefaultval(unwrap(v), value(val)))
end

"""
    $TYPEDSIGNATURES

For all variables in `vars`, obtain the value associated with metadata key `Key` (if present)
and add it to `cache`. Somewhat equivalent to [`collect_defaults!`](@ref) for arbitrary
metadata. For type-stability, the value obtained via `getmetadata` is type-asserted to the
value type of `cache`. If `cache` already contains a value for a variable, the metadata is
ignored.
"""
function collect_metadata!(::Type{Key}, cache::AtomicArrayDict{V}, vars::Vector{SymbolicT}) where {Key, V}
    for var in vars
        arr, _ = split_indexed_var(var)
        haskey(cache, arr) && continue
        value = getmetadata(arr, Key, nothing)::Union{Nothing, V}
        value === nothing && continue
        value = value::V
        cache[arr] = value
    end
    return
end

"""
    $TYPEDSIGNATURES

Specialized method for when `Key` refers to boolean metadata. Variables for which the value
is `true` are added to `cache`.
"""
function collect_metadata!(::Type{Key}, cache::AtomicSetT, vars::Vector{SymbolicT}) where {Key}
    for var in vars
        arr, _ = split_indexed_var(var)
        arr in cache && continue
        value = getmetadata(arr, Key, false)::Bool
        value && push!(cache, arr)
    end
    return
end

function process_variables!(var_to_name::Dict{Symbol, SymbolicT}, initial_conditions::SymmapT, bindings::SymmapT, guesses::SymmapT, vars::Vector{SymbolicT})
    collect_defaults!(initial_conditions, bindings, vars)
    collect_guesses!(guesses, vars)
    collect_var_to_name!(var_to_name, vars)
    return nothing
end

function process_variables!(var_to_name::Dict{Symbol, SymbolicT}, initial_conditions::SymmapT, bindings::SymmapT, vars::Vector{SymbolicT})
    collect_defaults!(initial_conditions, bindings, vars)
    collect_var_to_name!(var_to_name, vars)
    return nothing
end

function collect_defaults!(initial_conditions::SymmapT, bindings::SymmapT, v::SymbolicT)
    if hasname(v) && occursin(NAMESPACE_SEPARATOR, string(getname(v)))
        return
    end
    return Moshi.Match.@match v begin
        BSImpl.Const() => return
        BSImpl.Term(; f, args) && if f === getindex end => begin
            collect_defaults!(initial_conditions, bindings, args[1])
        end
        BSImpl.Term(; f) && if f isa SymbolicT && SU.is_function_symbolic(f) end => nothing
        _ => begin
            def = Symbolics.getdefaultval(v, nothing)
            def === nothing && return
            def = BSImpl.Const{VartypeT}(def)
            Moshi.Match.@match def begin
                # `get!` here is just shorthand for "if the key doesn't exist, add this
                # value".
                BSImpl.Const() => if def === COMMON_MISSING
                    get!(bindings, v, def)
                else
                    get!(initial_conditions, v, def)
                end
                _ => get!(bindings, v, def)
            end
        end
    end
end

function collect_defaults!(initial_conditions::SymmapT, bindings::SymmapT, vars::Vector{SymbolicT})
    for v in vars
        collect_defaults!(initial_conditions, bindings, v)
    end
    return
end

function collect_guesses!(guesses::SymmapT, v::SymbolicT)
    return Moshi.Match.@match v begin
        BSImpl.Const() => return
        BSImpl.Term(; f, args) && if f === getindex end => begin
            collect_guesses!(guesses, args[1])
        end
        _ => begin
            def = getguess(v)
            def === nothing && return
            get!(guesses, v, BSImpl.Const{VartypeT}(def))
        end
    end
end
function collect_guesses!(guesses::SymmapT, vars::Vector{SymbolicT})
    for v in vars
        collect_guesses!(guesses, v)
    end
    return
end

"""
    collect_var_to_name!(vars::Dict{Symbol, SymbolicT}, xs::Vector{SymbolicT})

Populate `vars` with mappings from symbolic variable names to variables.

# Arguments

- `vars`: dictionary updated in place.
- `xs`: symbolic variables to inspect.

# Returns

`nothing`. Throws `ArgumentError` if two distinct variables have the same name.
"""
function collect_var_to_name!(vars::Dict{Symbol, SymbolicT}, xs::Vector{SymbolicT})
    for x in xs
        SU.isconst(x) && continue
        # Projections are named through their parent, so collapse to it: `x[1]` and `x[2]`
        # are both `x`, and `q.x` and `q.y` are both `q`.
        x = split_field_access(x)[1]
        hasname(x) || continue
        nm = getname(x)
        if !isequal(get(vars, nm, x), x)
            throw(
                ArgumentError(
                    """
                    Found variables with duplicate names! $x and $(vars[nm]) have the same \
                    name but are not identical. This is not allowed.
                    """
                )
            )
        end
        vars[nm] = x
    end
    return
end

"""
Throw error when difference/derivative operation occurs in the R.H.S.
"""
@noinline function throw_invalid_operator(opvar, eq, op::Type)
    optext = op === Differential ? "derivative" : "difference"
    msg = "The $optext variable must be isolated to the left-hand " *
        "side of the equation like `$opvar ~ ...`. You may want to use `mtkcompile` or the DAE form.\nGot $eq."
    throw(InvalidSystemException(msg))
end

"""
Check if difference/derivative operation occurs in the R.H.S. of an equation
"""
function _check_operator_variables(eq, op::T, expr = eq.rhs, visited = Base.IdSet{BasicSymbolic}()) where {T}
    iscall(expr) || return nothing
    expr in visited && return nothing
    push!(visited, expr)
    if operation(expr) isa op
        throw_invalid_operator(expr, eq, op)
    end
    return foreach(
        arg -> _check_operator_variables(eq, op, arg, visited),
        SymbolicUtils.arguments(expr)
    )
end
"""
Check if all the LHS are unique
"""
function check_operator_variables(eqs, ::Type{op}) where {op}
    ops = Set{SymbolicT}()
    tmp = Set{SymbolicT}()
    visited = Base.IdSet{BasicSymbolic}()
    for eq in eqs
        _check_operator_variables(eq, op, eq.rhs, visited)
        SU.search_variables!(tmp, eq.lhs; is_atomic = OperatorIsAtomic{Differential}())
        if length(tmp) == 1
            x = only(tmp)
            if op === Differential
                is_tmp_fine = isdifferential(x)
            else
                is_tmp_fine = iscall(x) && !(operation(x) isa op)
            end
        else
            nd = count(x -> iscall(x) && !(operation(x) isa op), tmp)
            is_tmp_fine = iszero(nd)
        end
        is_tmp_fine ||
            error(lazy"The LHS cannot contain nondifferentiated variables. Please run `mtkcompile` or use the DAE form.\nGot $eq")
        for v in tmp
            # `D(u[2:4])` stands for the derivatives of its elements, which must not be
            # differentiated again by another equation, as a slice or as a scalar.
            if isdifferential(v) && SU.is_array_shape(SU.shape(only(arguments(v))))
                dop = operation(v)::Differential
                x = only(arguments(v))
                for idx in SU.stable_eachindex(x)
                    el = dop(x[idx])
                    el in ops &&
                        error(lazy"The LHS operator must be unique. Please run `mtkcompile` or use the DAE form. $el appears in LHS more than once.")
                    push!(ops, el)
                end
            else
                v in ops &&
                    error(lazy"The LHS operator must be unique. Please run `mtkcompile` or use the DAE form. $v appears in LHS more than once.")
                push!(ops, v)
            end
        end
        empty!(tmp)
        empty!(visited)
    end
    return
end

isoperator(::Any, ::Type{T}) where {T} = false
isoperator(ex::Union{Num, Arr, CallAndWrap}, ::Type{op}) where {op} = isoperator(unwrap(ex), op)
function isoperator(expr::SymbolicT, ::Type{op}) where {op <: SU.Operator}
    return Moshi.Match.@match expr begin
        BSImpl.Term(; f) => f isa op
        _ => false
    end
end
isoperator(::Type{op}) where {op <: SU.Operator} = Base.Fix2(isoperator, op)

isdifferential(expr) = isoperator(expr, Differential)
isdiffeq(eq) = isdifferential(eq.lhs) || isoperator(eq.lhs, Shift)

function array_derivative_is_atomic(ex::SymbolicT)
    return isdifferential(ex) && SU.is_array_shape(SU.shape(ex))
end

function array_derivative_expansion(term::SymbolicT)
    op = operation(term)
    arg = only(arguments(term))
    sh = SU.shape(arg)::SU.ShapeVecT
    # Preserve rank for broadcasts against surrounding slices.
    arrargs = Symbolics.SArgsT()
    sizehint!(arrargs, prod(length, sh; init = 1) + 1)
    push!(arrargs, SU.Const{VartypeT}(size(arg)))
    for idx in SU.stable_eachindex(arg)
        push!(arrargs, op(arg[idx]))
    end
    return Symbolics.STerm(
        SU.array_literal, arrargs; type = symtype(arg), shape = sh
    )
end

function array_derivative_expansion_map(terms)
    subs = Dict{SymbolicT, SymbolicT}()
    for term in terms
        subs[term] = array_derivative_expansion(term)
    end
    return subs
end

isvariable(x::Num)::Bool = isvariable(value(x))
function isvariable(x)
    x isa SymbolicT || return false
    return hasmetadata(x, VariableSource) || iscall(x) && operation(x) === getindex && isvariable(arguments(x)[1])::Bool
end

function collect_operator_variables(sys::AbstractSystem, args...)
    return collect_operator_variables(equations(sys), args...)
end
function collect_operator_variables(eq::Equation, args...)
    return collect_operator_variables([eq], args...)
end

"""
    collect_operator_variables(eqs::Vector{Equation}, ::Type{op}) where {op}

Return a `Set` containing all variables that have Operator `op` applied to them.
See also [`collect_differential_variables`](@ref).
"""
function collect_operator_variables(eqs::Vector{Equation}, ::Type{op}) where {op}
    vars = Set{SymbolicT}()
    diffvars = Set{SymbolicT}()
    for eq in eqs
        SU.search_variables!(vars, eq; is_atomic = OperatorIsAtomic{op}())
        for v in vars
            isoperator(v, op) || continue
            arg = arguments(v)[1]
            # An operator applied to an array variable or slice, such as `D(u[2:4])`,
            # names the array rather than its elements. Callers test membership of the
            # scalar unknowns, so record the elements.
            if SU.is_array_shape(SU.shape(arg))
                for idx in SU.stable_eachindex(arg)
                    push!(diffvars, arg[idx])
                end
            else
                push!(diffvars, arg)
            end
        end
        empty!(vars)
    end
    return diffvars
end
collect_differential_variables(sys) = collect_operator_variables(sys, Differential)

"""
    collect_applied_operators(x, op)

Return  a `Set` with all applied operators in `x`, example:

```
@independent_variables t
@variables u(t) y(t)
D = Differential(t)
eq = D(y) ~ u
ModelingToolkitBase.collect_applied_operators(eq, Differential) == Set([D(y)])
```

The difference compared to `collect_operator_variables` is that `collect_operator_variables` returns the variable without the operator applied.
"""
function collect_applied_operators(x, ::Type{op}) where {op}
    v = Set{SymbolicT}()
    SU.search_variables!(v, x; is_atomic = OnlyOperatorIsAtomic{op}())
    return v
end

"""
    $(TYPEDSIGNATURES)

Search through equations and parameter dependencies of `sys`, where sys is at a depth of
`depth` from the root system, looking for variables scoped to the root system. Also
recursively searches through all subsystems of `sys`, increasing the depth if it is not
`-1`. A depth of `-1` indicates searching for variables with `GlobalScope`.
"""
function collect_scoped_vars!(unknowns::OrderedSet{SymbolicT}, parameters::OrderedSet{SymbolicT}, sys::AbstractSystem, iv::Union{SymbolicT, Nothing}, ::Type{op} = Differential; depth = 1) where {op}
    if has_eqs(sys)
        for eq in equations(sys)
            eqtype_supports_collect_vars(eq) || continue
            # Catalyst stores `Reaction`s in `equations(sys)`
            if eq isa Equation
                is_numeric_symtype(SU.symtype(eq.lhs)) || continue
            end
            collect_vars!(unknowns, parameters, eq, iv, op; depth)
        end
    end
    if has_jumps(sys)
        for eq in jumps(sys)
            eqtype_supports_collect_vars(eq) || continue
            collect_vars!(unknowns, parameters, eq, iv, op; depth)
        end
    end
    return if has_constraints(sys)
        for eq in constraints(sys)
            eqtype_supports_collect_vars(eq) || continue
            collect_vars!(unknowns, parameters, eq, iv, op; depth)
        end
    end
end

"""
    $(TYPEDSIGNATURES)

Check whether the usage of operator `op` is valid in a system with independent variable
`iv`. If the system is time-independent, `iv` should be `nothing`. Throw an appropriate
error if `op` is invalid. `args` are the arguments to `op`.

# Keyword arguments

- `context`: The place where the operator occurs in the system/expression, or any other
  relevant information. Useful for providing extra information in the error message.
"""
function validate_operator(op, args, iv; context = nothing)
    error("`$validate_operator` is not implemented for operator `$op` in $context.")
end

function validate_operator(op::Differential, args, iv; context = nothing)
    isequal(op.x, iv) || throw(OperatorIndepvarMismatchError(op, iv, context))
    arg = unwrap(only(args))
    return if !is_variable_floatingpoint(arg)
        throw(ContinuousOperatorDiscreteArgumentError(op, arg, context))
    end
end

struct ContinuousOperatorDiscreteArgumentError <: Exception
    op::Any
    arg::Any
    context::Any
end

function Base.showerror(io::IO, err::ContinuousOperatorDiscreteArgumentError)
    return print(
        io, """
        Operator $(err.op) expects continuous arguments, with a `symtype` such as `Number`,
        `Real`, `Complex` or a subtype of `AbstractFloat`. Found $(err.arg) with a symtype of
        $(symtype(err.arg))$(err.context === nothing ? "." : "in $(err.context).")
        """
    )
end

struct OperatorIndepvarMismatchError <: Exception
    op::Any
    iv::Any
    context::Any
end

function Base.showerror(io::IO, err::OperatorIndepvarMismatchError)
    print(
        io, """
        Encountered operator `$(err.op)` which has different independent variable than the \
        one used in the system `$(err.iv)`.
        """
    )
    return if err.context !== nothing
        println(io)
        print(io, "Context:\n$(err.context)")
    end
end

struct OnlyOperatorIsAtomic{O} end

function (::OnlyOperatorIsAtomic{O})(ex::SymbolicT) where {O}
    return Moshi.Match.@match ex begin
        BSImpl.Term(; f) && if f isa O end => true
        _ => false
    end
end

struct OperatorIsAtomic{O} end

"""
    $(TYPEDSIGNATURES)

Whether `ex` names a leaf of a symbolic struct, i.e. a field access or an indexed element
of one. The array counterpart is the `getindex` case of `SymbolicUtils.default_is_atomic`.
"""
function is_symstruct_field(ex::SymbolicT)
    return Moshi.Match.@match ex begin
        BSImpl.Term(; f, args) && if f isa Symbolics.SymbolicGetproperty end =>
            is_symstruct_base(args[1]::SymbolicT)
        BSImpl.Term(; f, args) && if f === getindex end => is_symstruct_field(args[1])
        _ => false
    end
end

"""
    $(TYPEDSIGNATURES)

Whether a field of `ex` names a variable rather than something computed. A call
returning a record does not: `f(x).y` is an expression to traverse, not a name.
"""
function is_symstruct_base(ex::SymbolicT)
    return Moshi.Match.@match ex begin
        BSImpl.Sym() => true
        BSImpl.Term(; f, args) && if f isa Symbolics.SymbolicGetproperty end =>
            is_symstruct_base(args[1]::SymbolicT)
        BSImpl.Term(; f, args) && if f === getindex end => is_symstruct_base(args[1]::SymbolicT)
        # A variable applied to the independent variable, as in `p(t)`.
        BSImpl.Term(; f) && if f isa SymbolicT end => true
        BSImpl.Term(; f, args) && if f isa SU.Operator && length(args) == 1 end =>
            is_symstruct_base(args[1]::SymbolicT)
        _ => false
    end
end

function (::OperatorIsAtomic{O})(ex::SymbolicT) where {O}
    return (SU.default_is_atomic(ex) || is_symstruct_field(ex)) &&
        Moshi.Match.@match ex begin
        BSImpl.Term(; f) && if f isa Operator end => f isa O
        _ => true
    end
end

const AnyInterval{T} = DomainSets.Interval{A, B, T} where {A, B}

"""
    $(TYPEDSIGNATURES)

Search through `expr` for all symbolic variables present in it. Populate `dvs` with
unknowns and `ps` with parameters present. `iv` should be the independent variable of the
system or `nothing` for time-independent systems. Expressions where the operator `isa op`
go through `validate_operator`.

`depth` is a keyword argument which indicates how many levels down `expr` is from the root
of the system hierarchy. This is used to resolve scoping operators. The scope of a variable
can be checked using `check_scope_depth`.

This function should return `nothing`.
"""
function collect_vars!(unknowns::OrderedSet{SymbolicT}, parameters::OrderedSet{SymbolicT}, expr::SymbolicT, iv::Union{SymbolicT, Nothing}, ::Type{op} = SU.Operator; depth = 0) where {op}
    Moshi.Match.@match expr begin
        BSImpl.Const() => return
        BSImpl.Sym() => return collect_var!(unknowns, parameters, expr, iv; depth)
        BSImpl.Term(; f) && if f isa Integral end => begin
            # Handle Integral operators at expression level - discover parameters in domain bounds
            # This must be done here since search_variables! returns leaf variables, not the Integral term
            domain = f.domain.domain
            if domain isa AnyInterval{Num}
                lo, hi = unwrap.(IntervalSets.endpoints(domain))
            elseif domain isa AnyInterval{SymbolicT}
                lo, hi = IntervalSets.endpoints(domain)
            elseif domain isa AnyInterval
                lo = hi = COMMON_NOTHING
            else
                throw(
                    ArgumentError(
                        """
                        ModelingToolkit does not support nonstandard intervals. Only \
                        `DomainSets.Interval` is supported.
                        """
                    )
                )
            end
            collect_vars!(unknowns, parameters, lo, iv, op; depth)
            collect_vars!(unknowns, parameters, hi, iv, op; depth)
        end
        _ => nothing
    end
    vars = OrderedSet{SymbolicT}()
    othervars = OrderedSet{SymbolicT}()
    SU.search_variables!(vars, expr; is_atomic = OperatorIsAtomic{op}())
    for var in vars
        Moshi.Match.@match var begin
            BSImpl.Const() => nothing
            BSImpl.Term(; f, args) && if f isa op end => begin
                validate_operator(f, args, iv; context = expr)
                isempty(args) && continue
                union!(vars, args)
            end
            BSImpl.Term(; f, args) && if iv isa SymbolicT && f isa SymbolicT && !isequal(args[1], iv) end => begin
                # We know this isn't a called function symbolic, since our `is_atomic` filter
                # wouldn't pick it up. Any variable then must have exactly one argument.
                if length(args) > 1
                    throw(
                        ArgumentError(
                            """
                            Time-dependent variables must have exactly one independent \
                            variable argument. Found $(var) with multiple arguments.
                            """
                        )
                    )
                end
                # `EvalAt`/delayed variables
                Moshi.Match.@match args[1] begin
                    # `y(x(t))` is a valid variable, used by ControlSystemsMTK. Needs to be
                    # handled separately.
                    BSImpl.Term(; f) && if f isa SymbolicT && !SU.is_function_symbolic(f) end => begin
                        collect_var!(unknowns, parameters, var, iv; depth)
                        collect_var!(unknowns, parameters, args[1], iv; depth)
                    end
                    _ => collect_var!(unknowns, parameters, f(iv), iv; depth)
                end
                # Also discover parameters used in the time argument
                collect_vars!(unknowns, parameters, args[1], iv, op; depth)
            end
            _ => collect_var!(unknowns, parameters, var, iv; depth)
        end
    end
    return nothing
end

function collect_vars!(unknowns::OrderedSet{SymbolicT}, parameters::OrderedSet{SymbolicT}, expr::AbstractArray, iv::Union{SymbolicT, Nothing}, ::Type{op} = SU.Operator; depth = 0) where {op}
    for var in expr
        collect_vars!(unknowns, parameters, var, iv, op; depth)
    end
    return nothing
end

"""
    $(TYPEDSIGNATURES)

Indicate whether the given equation type (Equation, Pair, etc) supports `collect_vars!`.
Can be dispatched by higher-level libraries to indicate support.
"""
eqtype_supports_collect_vars(eq) = false
eqtype_supports_collect_vars(eq::Equation) = true
eqtype_supports_collect_vars(eq::Inequality) = true
eqtype_supports_collect_vars(eq::Pair) = true

function collect_vars!(
        unknowns::OrderedSet{SymbolicT}, parameters::OrderedSet{SymbolicT}, eq::Union{Equation, Inequality}, iv::Union{SymbolicT, Nothing}, ::Type{op} = SU.Operator;
        depth = 0
    ) where {op}
    collect_vars!(unknowns, parameters, eq.lhs, iv, op; depth)
    collect_vars!(unknowns, parameters, eq.rhs, iv, op; depth)
    return nothing
end

function collect_vars!(
        unknowns::OrderedSet{SymbolicT}, parameters::OrderedSet{SymbolicT}, ex::Union{Num, Arr, CallAndWrap}, iv::Union{SymbolicT, Nothing}, ::Type{op} = SU.Operator; depth = 0
    ) where {op}
    return collect_vars!(unknowns, parameters, unwrap(ex), iv, op; depth)
end

function collect_vars!(
        unknowns::OrderedSet{SymbolicT}, parameters::OrderedSet{SymbolicT}, p::Pair, iv::Union{SymbolicT, Nothing}, ::Type{op} = SU.Operator; depth = 0
    ) where {op}
    collect_vars!(unknowns, parameters, p[1], iv, op; depth)
    collect_vars!(unknowns, parameters, p[2], iv, op; depth)
    return nothing
end

function collect_vars!(
        unknowns::OrderedSet{SymbolicT}, parameters::OrderedSet{SymbolicT}, expr, iv::Union{SymbolicT, Nothing}, ::Type{op} = SU.Operator; depth = 0
    ) where {op}
    return nothing
end

# Break the inference cycle between the mutually recursive collectors, which Julia
# 1.10 can otherwise miscompile after unrelated method additions. Dispatching in the
# latest world age also means a downstream `collect_vars!` method defined while this
# call is already running is still found; because the four-argument fallback returns
# `nothing`, missing it would silently drop parameters rather than error. The explicit
# keyword preserves metadata recursion's depth-zero semantics.
function _call_collect_vars!(unknowns, parameters, expr, iv)
    return @invokelatest collect_vars!(unknowns, parameters, expr, iv; depth = 0)
end

"""
    $(TYPEDSIGNATURES)

Identify whether `var` belongs to the current system using `depth` and scoping information.
Add `var` to `unknowns` or `parameters` appropriately, and search through any expressions
in known metadata of `var` using `collect_vars!`.
"""
function collect_var!(unknowns::OrderedSet{SymbolicT}, parameters::OrderedSet{SymbolicT}, var::SymbolicT, iv::Union{SymbolicT, Nothing}; depth = 0)
    isequal(var, iv) && return nothing
    if Symbolics.iswrapped(var)
        error(
            """
            Internal Error. Please open an issue with an MWE.

            Encountered a wrapped value in `collect_var!`. This function should only ever \
            receive unwrapped symbolic variables. This is likely a bug in the code generating \
            an expression passed to `collect_vars!` or `collect_scoped_vars!`. A common cause \
            is using `substitute` with rules where the values are \
            wrapped symbolic variables.
            """
        )
    end
    arr, isarr = split_indexed_var(var)
    if isarr && (
            # `var` is indexed, and it is an array, so it must be a slice. Replace it with `arr`.
            SU.is_array_shape(SU.shape(var)) ||
                # `var` is of the form `x[i]` where `i` is also a variable/expression
                any(!SU.isconst, Iterators.drop(arguments(var), 1))
        )
        for arg in Iterators.drop(arguments(var), 1)
            _call_collect_vars!(unknowns, parameters, arg, iv)
        end
        var = arr
    end
    check_scope_depth(getmetadata(arr, SymScope, LocalScope())::AllScopes, depth) || return nothing
    var = setmetadata(var, SymScope, LocalScope())
    if iscalledparameter(var)
        callable = getcalledparameter(var)
        push!(parameters, callable)
        _call_collect_vars!(unknowns, parameters, arguments(var), iv)
    elseif isparameter(var) || (iscall(var) && isparameter(operation(var)))
        push!(parameters, var)
    else
        push!(unknowns, var)
    end
    # Add also any parameters that appear only as defaults in the var
    if hasdefault(var) && (def = getdefault(var)) !== missing
        if def isa SymbolicT
            _call_collect_vars!(unknowns, parameters, def, iv)
        elseif def isa Num
            _call_collect_vars!(unknowns, parameters, def, iv)
        elseif def isa Arr{Num, 1}
            _call_collect_vars!(unknowns, parameters, def, iv)
        elseif def isa Arr{Num, 2}
            _call_collect_vars!(unknowns, parameters, def, iv)
        elseif def isa CallAndWrap{Num}
            _call_collect_vars!(unknowns, parameters, def, iv)
        elseif def isa CallAndWrap{Arr{Num, 1}}
            _call_collect_vars!(unknowns, parameters, def, iv)
        elseif def isa CallAndWrap{Arr{Num, 2}}
            _call_collect_vars!(unknowns, parameters, def, iv)
        elseif def isa Arr
            _call_collect_vars!(unknowns, parameters, def, iv)
        elseif def isa CallAndWrap
            _call_collect_vars!(unknowns, parameters, def, iv)
        else
            _call_collect_vars!(unknowns, parameters, def, iv)
        end
    end
    # Add also any parameters that appear only in the bounds of the var
    if hasbounds(var)
        (lo, hi) = getbounds(var)
        if lo isa SymbolicT
            _call_collect_vars!(unknowns, parameters, lo, iv)
        elseif lo isa Num
            _call_collect_vars!(unknowns, parameters, lo, iv)
        elseif lo isa Arr{Num, 1}
            _call_collect_vars!(unknowns, parameters, lo, iv)
        elseif lo isa Arr{Num, 2}
            _call_collect_vars!(unknowns, parameters, lo, iv)
        elseif lo isa Arr
            _call_collect_vars!(unknowns, parameters, lo, iv)
        else
            _call_collect_vars!(unknowns, parameters, lo, iv)
        end
        if hi isa SymbolicT
            _call_collect_vars!(unknowns, parameters, hi, iv)
        elseif hi isa Num
            _call_collect_vars!(unknowns, parameters, hi, iv)
        elseif hi isa Arr{Num, 1}
            _call_collect_vars!(unknowns, parameters, hi, iv)
        elseif hi isa Arr{Num, 2}
            _call_collect_vars!(unknowns, parameters, hi, iv)
        elseif hi isa Arr
            _call_collect_vars!(unknowns, parameters, hi, iv)
        else
            _call_collect_vars!(unknowns, parameters, hi, iv)
        end
    end
    return nothing
end

"""
    $(TYPEDSIGNATURES)

Check if the given `scope` is at a depth of `depth` from the root system. Only
returns `true` for `scope::GlobalScope` if `depth == -1`.
"""
function check_scope_depth(scope, depth)
    if scope isa LocalScope
        return depth == 0
    elseif scope isa ParentScope
        return depth > 0 && check_scope_depth(scope.parent, depth - 1)::Bool
    elseif scope isa GlobalScope
        return depth == -1
    end
end

isarray(x) = x isa AbstractArray || x isa Symbolics.Arr

"""
    $(TYPEDSIGNATURES)

Check if any variables were eliminated from the system as part of `mtkcompile`.
"""
function empty_substitutions(sys)
    return isempty(observed(sys))
end

"""
    $(TYPEDSIGNATURES)

Get a dictionary mapping variables eliminated from the system during `mtkcompile` to the
expressions used to calculate them.
"""
function get_substitutions(sys)
    obs = observed(sys)
    rules = Dict{SymbolicT, SymbolicT}()
    substituter = SU.Substituter{false}(rules, SU.default_substitute_filter)
    for eq in obs
        rules[eq.lhs] = substituter(eq.rhs)
    end
    return rules
end

@noinline function throw_missingvars_in_sys(vars)
    throw(ArgumentError(lazy"$vars are either missing from the variable map or missing from the system's unknowns/parameters list."))
end

function promote_to_concrete(vs; tofloat = true, use_union = true)
    if isempty(vs)
        return vs
    end
    if vs isa Tuple #special rule, if vs is a Tuple, preserve types, container converted to Array
        tofloat = false
        use_union = true
        vs = Any[vs...]
    end
    T = eltype(vs)

    # return early if there is nothing to do
    #Base.isconcretetype(T) && (!tofloat || T === float(T)) && return vs # TODO: disabled float(T) to restore missing errors in https://github.com/SciML/ModelingToolkit.jl/issues/2873
    Base.isconcretetype(T) && !tofloat && return vs

    sym_vs = filter(x -> SymbolicUtils.issym(x) || SymbolicUtils.iscall(x), vs)
    isempty(sym_vs) || throw_missingvars_in_sys(sym_vs)

    C = nothing
    for v in vs
        E = typeof(v)
        if E <: Number
            if tofloat
                E = float(E)
            end
        end
        if C === nothing
            C = E
        end
        if use_union
            C = Union{C, E}
        else
            C2 = promote_type(C, E)
            @assert C2 == E||C2 == C "`promote_to_concrete` can't make type $E uniform with $C"
            C = C2
        end
    end

    y = similar(vs, C)
    for i in eachindex(vs)
        if (vs[i] isa Number) & tofloat
            y[i] = float(vs[i]) #needed because copyto! can't convert Int to Float automatically
        else
            y[i] = vs[i]
        end
    end

    return y
end

function _with_unit(f, x, t, args...)
    x = f(x, args...)
    if hasmetadata(x, VariableUnit) && (t isa SymbolicT && hasmetadata(t, VariableUnit))
        xu = getmetadata(x, VariableUnit)
        tu = getmetadata(t, VariableUnit)
        x = setmetadata(x, VariableUnit, xu / tu)
    end
    return x
end

diff2term_with_unit(x, t) = _with_unit(diff2term, x, t)
lower_varname_with_unit(var, iv, order) = _with_unit(lower_varname, var, iv, iv, order)

"""
    $(TYPEDSIGNATURES)

Check if `sym` represents a symbolic floating point number or array of such numbers.
"""
function is_variable_floatingpoint(sym)
    sym = unwrap(sym)
    T = symtype(sym)
    return is_floatingpoint_symtype(T)
end

"""
    $(TYPEDSIGNATURES)

Check if `T` is an appropriate symtype for a symbolic variable representing a floating
point number or array of such numbers.
"""
function is_floatingpoint_symtype(T)
    return T === Real || T === Number || T === Complex || T <: AbstractFloat ||
        T isa DataType && T <: Complex && is_floatingpoint_symtype(T.parameters[1]) ||
        T <: AbstractArray && is_floatingpoint_symtype(eltype(T))
end

"""
    $(TYPEDSIGNATURES)

Check if `sym` represents a symbolic number or array of numbers.
"""
function is_variable_numeric(sym)
    sym = unwrap(sym)
    T = symtype(sym)
    return is_numeric_symtype(T)
end

"""
    $(TYPEDSIGNATURES)

Check if `T` is an appropriate symtype for a symbolic variable representing a number or
array of numbers.
"""
function is_numeric_symtype(T::Type)
    return T <: Number || T <: AbstractArray && is_numeric_symtype(eltype(T))
end

"""
The concrete type of the graph returned by [`observed_dependency_graph`](@ref).
"""
const ObservedDependencyGraphT = DiCMOBiGraph{
    false, Int, BipartiteGraph{Int, Nothing},
    Matching{Unassigned, Vector{Union{Unassigned, Int}}},
}

"""
    $(TYPEDSIGNATURES)

Return the `DiCMOBiGraph` denoting the dependencies between observed equations `eqs`.
"""
function observed_dependency_graph(
        sys::AbstractSystem, eqs::Vector{Equation}
    )::ObservedDependencyGraphT
    graph, assigns = observed2graph(sys, eqs, getproperty.(eqs, (:lhs,)))
    # The unassigned type parameter is given explicitly instead of letting `Matching`
    # infer it from the eltype, since that inference is not part of a stable contract
    # and has differed between `BipartiteGraphs` versions.
    matching = complete(Matching{Unassigned}(Vector{Union{Unassigned, Int}}(assigns)))
    return DiCMOBiGraph{false}(graph, matching)
end

abstract type ObservedGraphCacheKey end

function should_invalidate_mutable_cache_entry(::Type{ObservedGraphCacheKey}, patch::NamedTuple)
    return haskey(patch, :observed)
end

struct ObservedGraphCache
    graph::ObservedDependencyGraphT
    obsvar_to_idx::Dict{Any, Int}
end

"""
    $(TYPEDSIGNATURES)

Return the indexes of observed equations of `sys` used by expression `exprs`.

Keyword arguments:
- `involved_vars`: A collection of the variables involved in `exprs`. This is the set of
  variables which will be explored to find dependencies on observed equations. Typically,
  providing this keyword is not necessary and is only useful to avoid repeatedly calling
  `vars(exprs)`
- `obs`: the list of observed equations.
- `available_vars`: If `exprs` involves a variable `x[1]`, this function will look for
  observed equations whose LHS is `x[1]` OR `x`. Sometimes, the latter is not required
  since `x[1]` might already be present elsewhere in the generated code (e.g. an argument
  to the function) but other elements of `x` are part of the observed equations, thus
  requiring them to be obtained from the equation for `x`. Any variable present in
  `available_vars` will not be searched for in the observed equations.
"""
function observed_equations_used_by(
        sys::AbstractSystem, exprs;
        involved_vars = nothing, obs = observed(sys), available_vars = Set{SymbolicT}()
    )
    if involved_vars === nothing
        involved_vars = Set{SymbolicT}()
        SU.search_variables!(
            involved_vars, exprs;
            is_atomic = OperatorIsAtomic{Union{Shift, Differential, Initial, Hold}}()
        )
    elseif !(involved_vars isa Set{SymbolicT})
        involved_vars = Set{SymbolicT}(involved_vars)
    end
    if !(available_vars isa Set)
        available_vars = Set(available_vars)
    end
    if iscomplete(sys) && obs == observed(sys)
        obs_graph_cache = check_mutable_cache(sys, ObservedGraphCacheKey, ObservedGraphCache, nothing)
        if obs_graph_cache === nothing
            obsvar_to_idx = Dict{Any, Int}([eq.lhs => i for (i, eq) in enumerate(obs)])
            graph = observed_dependency_graph(sys, obs)
            obs_graph_cache = ObservedGraphCache(graph, obsvar_to_idx)
            store_to_mutable_cache!(sys, ObservedGraphCacheKey, obs_graph_cache)
        end
        @unpack obsvar_to_idx, graph = obs_graph_cache
    else
        obsvar_to_idx = Dict([eq.lhs => i for (i, eq) in enumerate(obs)])
        graph = observed_dependency_graph(sys, obs)
    end

    obsidxs = BitSet()
    for sym in involved_vars
        sym in available_vars && continue
        arrsym = split_indexed_var(sym)[1]
        idx = @something(
            get(obsvar_to_idx, sym, nothing),
            get(obsvar_to_idx, arrsym, nothing),
            Some(nothing)
        )
        idx === nothing && continue
        idx in obsidxs && continue
        parents = dfs_parents(graph, idx)
        for i in eachindex(parents)
            parents[i] == 0 && continue
            push!(obsidxs, i)
        end
    end

    obsidxs = collect(obsidxs)
    sort!(obsidxs)
    return obsidxs
end

"""
    $TYPEDSIGNATURES

Given a list of expressions `exprs`, find all top-level subexpressions in `exprs`
that do not involve variables in `banned_vars`. "Top-level" implies that for all
such subexpressions, any parent of theirs in `exprs` will involve something in
`banned_vars`. `state` will be populated as a map from the identified subexpressions
to anonymous symbols they can be replaced by.
"""
function subexpressions_not_involving_vars!(
        ir::SU.IRStructure{VartypeT}, exprs::AbstractArray{SymbolicT},
        banned_vars::Set{SymbolicT}, state::Dict{SymbolicT, SymbolicT}
    )
    # Populate the IR first to ensure that the `RecursiveDFS` has a correctly sized
    # `visited` buffer.
    for x in exprs
        populate_ir!(ir, x)
    end
    for x in banned_vars
        populate_ir!(ir, x)
    end
    # Get the nodes that are reachable from `exprs`. We need to find the topologically
    # earliest subset of these nodes that do not contain `banned_vars`.
    reachable_nodes = Set{Int}()
    # We only want to descent into non-atomic nodes. Otherwise e.g. the index `1` in `x[1]`
    # will end up being a subexpression not involving `banned_vars`.
    filtered_nbors = let ir = ir
        function __filtered_nbors(graph, i)
            # Use `Iterators.filter` instead of just checking `ir[i]` and returning `()` for
            # type-stability. The early-exit infers as a `Union`.
            is_atomic = SU.default_is_atomic(ir[i])
            # If the operation is symbolic, it is the first `outneighbor`. Symbolic operations
            # are already parameters, we don't want to cache it.
            drop = Moshi.Match.@match ir[i] begin
                BSImpl.Term(; f) && if f isa SymbolicT end => begin
                    1
                end
                _ => 0
            end
            # We also don't want to descend into constants - those are not worth caching.
            return Iterators.filter(
                j -> !is_atomic && !SU.isconst(ir[j]),
                Iterators.drop(Graphs.outneighbors(graph, i), drop)
            )
        end
    end
    rdfs = SU.RecursiveDFS(
        ir.dependency_graph; neighbors_fn = filtered_nbors,
        on_exit = Base.Fix1(push!, reachable_nodes)
    )
    for x in exprs
        for idx in ir.weak_definitions[x]
            rdfs(idx)
        end
    end
    # We want to retain the reachability information for later
    unbanned_subexprs = copy(reachable_nodes)
    # Walk through the usages of `banned_vars` that are in `unbanned_subexprs`, and remove
    # from the candidates any expression we encounter. The remaining vertices are
    # ones that do not use `banned_vars`.
    unbanned_nbors_fn = let unbanned_subexprs = unbanned_subexprs, ir = ir
        function __unbanned_nbors_fn(graph, i)
            # If an `inneighbor` is atomic, it means `ir[i]` is an array variable and
            # the neighbor is a scalarized element. We want to cache specific parts of
            # symbolic arrays that are unbanned, and only ban usages of the full symbolic
            # array. An element with a non-constant index (`x[k]`) can be any element, so
            # it uses the full array.
            return Iterators.filter(
                j -> j in unbanned_subexprs &&
                    (!SU.default_is_atomic(ir[j]) || is_symbolically_indexed(ir[j])),
                Graphs.inneighbors(graph, i)
            )
        end
    end
    rdfs = SU.RecursiveDFS(
        ir.dependency_graph;
        neighbors_fn = unbanned_nbors_fn,
        on_exit = Base.Fix1(delete!, unbanned_subexprs)
    )
    for var in banned_vars
        for idx in ir.weak_definitions[var]
            rdfs(idx)
        end
    end

    # Now, the nodes we actually care about and will populate `state` with are ones
    # present in `unbanned_subexprs` and are used by a node in
    # `setdiff(reachable_nodes, unbanned_subexprs)`. All of `setdiff!`, the subsequent
    # `filter!`, and then populating `state` will iterate over `unbanned_subexprs`. We
    # might as well combine this into one loop.
    reserved = nothing
    cache_id = length(state)
    for node in unbanned_subexprs
        nbors = Graphs.inneighbors(ir.dependency_graph, node)
        is_valid_node = false
        for nbor in nbors
            nbor in reachable_nodes || continue
            nbor in unbanned_subexprs && continue
            is_valid_node = true
            break
        end
        is_valid_node || continue

        expr = ir[node]
        haskey(state, expr) && continue
        # A free loop index cannot be evaluated outside its ArrayOp.
        SU.query(is_arrayop_index, expr; recurse = !SU.isarrayop) && continue
        while true
            anon_sym = Symbolics.SSym(
                Symbol(:__cached_, cache_id);
                type = SU.symtype(expr), shape = SU.shape(expr)
            )
            cache_id += 1
            # The shared IR includes old cache entries. Reserve only model symbols,
            # including parameters inside atomic reads such as x[k].
            if haskey(ir.weak_definitions, anon_sym)
                if reserved === nothing
                    reserved = Set{SymbolicT}()
                    SU.search_variables!(reserved, exprs; is_atomic = SU.issym)
                end
                anon_sym in reserved && continue
            end
            state[expr] = anon_sym
            break
        end
    end
    return
end

"""
    $(TYPEDSIGNATURES)

Create an anonymous symbolic variable of the same shape, size and symtype as `var`, with
name `gensym(name)`. Does not support unsized array symbolics.

If `use_gensym == false`, will not `gensym` the name.
"""
function similar_variable(var::BasicSymbolic, name = :anon; use_gensym = true)
    if use_gensym
        name = gensym(name)
    end
    stype = symtype(var)
    sym = Symbolics.variable(name; T = stype)
    if size(var) !== ()
        sym = setmetadata(sym, Symbolics.ArrayShapeCtx, map(Base.OneTo, size(var)))
    end
    return sym
end

"""
    $(TYPEDSIGNATURES)

If `sym isa Symbol`, try and convert it to a symbolic by matching against symbolic
variables in `allsyms`. If `sym` is not a `Symbol` or no match was found, return
`sym` as-is.
"""
function symbol_to_symbolic(sys::AbstractSystem, sym; allsyms = all_symbols(sys))
    sym isa Symbol || return sym
    idx = findfirst(x -> (hasname(x) ? getname(x) : Symbol(x)) == sym, allsyms)
    idx === nothing && return sym
    sym = allsyms[idx]
    if iscall(sym) && operation(sym) == getindex
        sym = arguments(sym)[1]
    end
    return sym
end

"""
    $(TYPEDSIGNATURES)

Check if `a` and `b` contain identical elements, regardless of order. This is not
equivalent to `issetequal` because the latter does not account for identical elements that
have different multiplicities in `a` and `b`.
"""
function _eq_unordered(a::AbstractArray, b::AbstractArray)
    # a and b may be multidimensional
    # e.g. comparing noiseeqs of SDEs
    a = vec(a)
    b = vec(b)
    length(a) === length(b) || return false
    n = length(a)
    idxs = Set(1:n)
    for x in a
        idx = findfirst(isequal(x), b)
        # loop since there might be multiple identical entries in a/b
        # and while we might have already matched the first there could
        # be a second that is equal to x
        while idx !== nothing && !(idx in idxs)
            idx = findnext(isequal(x), b, idx + 1)
        end
        idx === nothing && return false
        delete!(idxs, idx)
    end
    return true
end

_eq_unordered(a, b) = isequal(a, b)

"""
    $TYPEDSIGNATURES

Given an equation that may be an array equation, return a `Vector{Equation}` representing
its scalarized form.
"""
function flatten_equation(eq::Equation)::Vector{Equation}
    if is_record_equation(eq)
        return flatten_record_equation(eq)
    end
    if !SU.is_array_shape(SU.shape(eq.lhs))
        return [eq]
    end
    lhs = vec(collect(collect(eq.lhs)::AbstractArray{SymbolicT}))::Vector{SymbolicT}
    rhs = vec(collect(collect(eq.rhs)::AbstractArray{SymbolicT}))::Vector{SymbolicT}
    result = Equation[]
    for (l, r) in zip(lhs, rhs)
        push!(result, l ~ r)
    end
    return result
end

"""
    $(TYPEDSIGNATURES)

Whether `eq` equates two records, and so stands for one equation per leaf.
"""
function is_record_equation(eq::Equation)
    return Symbolics.issymstruct(eq.lhs) || Symbolics.issymstruct(eq.rhs)
end

"""
    $(TYPEDSIGNATURES)

Split an equation between two records into one per leaf: `a ~ b` becomes `a.x ~ b.x`,
`a.y ~ b.y`, recursing through nested records and array-valued fields. The right side is
projected, so it may be a record, a record literal, or a call returning one.
"""
function flatten_record_equation(eq::Equation)::Vector{Equation}
    lhs = eq.lhs
    rhs = eq.rhs
    lT = SU.symtype(lhs)
    rT = SU.symtype(rhs)
    # Differing field lists would pair up by position and silently produce nonsense.
    lT === rT || throw(
        ArgumentError(
            LazyString(
                "Cannot split `", eq, "` into one equation per field: the left side holds `",
                lT, "` and the right side `", rT, "`. Both sides of an equation between ",
                "records must be the same record type."
            )
        )
    )
    leaves = record_leaves(lhs)
    result = Equation[]
    sizehint!(result, length(leaves))
    for leaf in leaves
        push!(result, leaf ~ record_leaf_entry(leaf, lhs, rhs))
    end
    return result
end

"""
    $(TYPEDSIGNATURES)

Given a list of equations where some may be array equations, flatten the array equations
without scalarizing occurrences of array variables and return the new list of equations.
"""
function flatten_equations(eqs::Vector{Equation})
    _eqs = Equation[]
    for eq in eqs
        append!(_eqs, flatten_equation(eq))
    end
    return _eqs
end

const JumpType = Union{VariableRateJump, ConstantRateJump, MassActionJump}

struct NotPossibleError <: Exception end

function Base.showerror(io::IO, ::NotPossibleError)
    return print(
        io, """
        This should not be possible. Please open an issue in ModelingToolkitBase.jl with an MWE.
        """
    )
end

"""
    $(TYPEDSIGNATURES)

Given a vector of variables in the system, return the corresponding `Differential` form of variable if possible.
Else returns the variable as-is.
"""
function underscore_to_D(v::AbstractVector, sys)
    maps = isscheduled(sys) ? get_schedule(sys).dummy_sub : Dict()
    inv_maps = Dict{valtype(maps), Vector{Base.keytype(maps)}}()

    for (k, v) in maps
        push!(get!(() -> valtype(inv_maps)[], inv_maps, v), k)
    end
    iv = get_iv(sys)
    return map(x -> underscore_to_D(x, iv, inv_maps), v)
end

function underscore_to_D(v, iv, inv_map)
    return if haskey(inv_map, v)
        only(get(inv_map, v, [v]))
    elseif iscall(v) && operation(v) isa Symbolics.SymbolicGetproperty
        # The name lives on the record, so rewrite the base and re-apply the field access.
        f = operation(v)
        unwrap(f(underscore_to_D(only(arguments(v)), iv, inv_map)))
    elseif !hasname(v)
        # Operator terms such as `Hold(x)` have no name and are not dummy derivatives
        v
    else
        v = ModelingToolkitBase.detime_dvs(v)
        s = split(string(getname(v)), 'ˍ')
        if length(s) > 1
            n, suffix = s
        else
            n, suffix = first(s), ""
        end
        repeats = length(suffix) ÷ length(string(iv))
        D = Differential(iv)
        v = SSym(Symbol(n); type = FnType{Tuple, symtype(v), Nothing}, shape = SymbolicUtils.ShapeVecT())(iv)
        wrap_with_D(v, D, repeats)
    end
end

function wrap_with_D(n, D, repeats)
    if repeats <= 0
        return n
    else
        wrap_with_D(D(n), D, repeats - 1)
    end
end

const DEFAULT_STABLE_INDEX = SU.StableIndex(Int[])

"""
    $TYPEDSIGNATURES

Determine whether `x` could be an indexed array symbolic, i.e. whether it could
match the non-fallback arms of `_split_indexed_var`. Inputs for which this returns
`false` trivially produce `x, false` from `split_indexed_var`, so it is used as
the `key_filter` of its cache: caching such inputs would only retain the key in
task-local storage without saving any work.
"""
function _matches_indexed_var_pattern(x::SymbolicT)
    return Moshi.Match.@match x begin
        BSImpl.Term(; f, args) => f === getindex || (f isa Operator && length(args) == 1)
        BSImpl.ArrayOp(; term) => term isa SymbolicT
        _ => false
    end
end

"""
    $TYPEDSIGNATURES

Given a symbolic variable `x`, check whether it is an indexed array symbolic. If it is,
return the array and `true`. Otherwise, return `x, false`.
"""
SU.@cache limit = 500_000 key_filter = _matches_indexed_var_pattern function split_indexed_var(x::SymbolicT)::Tuple{SymbolicT, Bool}
    return _split_indexed_var(x)
end

function _split_indexed_var(x::SymbolicT)
    return Moshi.Match.@match x begin
        BSImpl.Term(; f, args) && if f === getindex end => (args[1], true)
        BSImpl.Term(; f, args) && if f isa Operator && length(args) == 1 end => begin
            arr, isarr = split_indexed_var(args[1])
            isarr || return x, false
            return f(arr)::SymbolicT, isarr
        end
        BSImpl.ArrayOp(; term) && if term isa SymbolicT end => begin
            arr, isarr = split_indexed_var(term)
            isarr && return arr, isarr
            return x, false
        end
        _ => return x, false
    end
end

"""
    $TYPEDSIGNATURES

Given a symbolic variable `x`, split it into the indexed array and the indices used to
index it. Operators wrapping the element are looked through, so `Sample(clk)(x[1])`
returns `(Sample(clk)(x), [1])`, matching [`split_indexed_var`](@ref). Return `nothing`
if `x` is not an element access of an array.
"""
function split_indexed_var_indices(x::SymbolicT)
    arr, isarr = split_indexed_var(x)
    isarr || return nothing
    inner = x
    while iscall(inner) && operation(inner) isa Operator && length(arguments(inner)) == 1
        inner = only(arguments(inner))
    end
    iscall(inner) && operation(inner) === getindex || return nothing
    return arr, arguments(inner)[(begin + 1):end]
end

"""
    $TYPEDSIGNATURES

Given a symbolic variable `x`, assume `split_indexed_var(x)[2]` is `true`. Return the
corresponding `SymbolicUtils.StableIndex`.
"""
SU.@cache limit = 500_000 function get_stable_index(x::SymbolicT)::SU.StableIndex{Int}
    return _get_stable_index(x)
end

function _get_stable_index(x::SymbolicT)
    return Moshi.Match.@match x begin
        BSImpl.Term(; f, args) && if f === getindex end => return SU.StableIndex{Int}(x)
        BSImpl.Term(; f, args) && if f isa Operator end => return get_stable_index(args[1])
        _ => throw(ArgumentError(lazy"Invalid variable $x for `get_stable_index`."))
    end
end

"""
    $TYPEDSIGNATURES

Return `true` if `x` is an indexed array symbolic whose indices are all constant
integers (suitable for [`get_stable_index`](@ref)). Symbolic or non-integer
indices return `false`.
"""
function has_const_int_indices(x::SymbolicT)
    return Moshi.Match.@match x begin
        BSImpl.Term(; f, args) && if f === getindex end => begin
            for i in 2:length(args)
                idx = unwrap_const(args[i])
                idx isa Integer || return false
            end
            return true
        end
        BSImpl.Term(; f, args) && if f isa Operator && length(args) == 1 end => begin
            return has_const_int_indices(args[1]::SymbolicT)
        end
        _ => return false
    end
end

# SymbolicUtils excludes the internal ArrayOp index symbol from atomic variables.
function is_arrayop_index(x::SymbolicT)
    return Moshi.Match.@match x begin
        BSImpl.Term(; f, args) && if f === getindex end => begin
            array = first(args)
            SU.issym(array) && !SU.default_is_atomic(array) &&
                SU.symtype(array) === Vector{Int} && SU.shape(array) == SU.Unknown(1)
        end
        _ => false
    end
end

"""
    $TYPEDSIGNATURES

Check if `x` is an element of an array indexed by at least one non-constant index, such
as `x[k]` for a parameter `k`.
"""
function is_symbolically_indexed(x::SymbolicT)
    return Moshi.Match.@match x begin
        BSImpl.Term(; f, args) && if f === getindex end =>
            any(i -> !SU.isconst(i) && !is_arrayop_index(i), Iterators.drop(args, 1))
        BSImpl.ArrayOp(; term) && if term isa SymbolicT end => is_symbolically_indexed(term)
        _ => false
    end
end

"""
    $TYPEDSIGNATURES

`A[I...]`, checked against the bounds of `A` even inside `@inbounds`. Generated functions
run under `@inbounds`, so `x[k]` with a non-constant `k` is read through this.
"""
function getindex_checked(A, I...)
    checkbounds(A, I...)
    return @inbounds A[I...]
end

"""
    $TYPEDSIGNATURES

Guard runtime indices in `expr`. Set `checkbounds[]` when an array loop needs its original indexing expression for lowering.
"""
function check_symbolic_indices(expr, checkbounds)
    indexed = Set{SymbolicT}()
    search_symbolically_indexed!(indexed, expr)
    filter!(is_symbolically_indexed, indexed)
    isempty(indexed) && return expr
    rules = Dict{SymbolicT, SymbolicT}()
    for v in indexed
        args = arguments(v)
        # ArrayOp lowering infers its loop ranges and offsets from getindex calls.
        if any(i -> SU.query(is_arrayop_index, i), Iterators.drop(args, 1))
            checkbounds[] = true
            continue
        end
        checked_args = map(Base.Fix2(check_symbolic_indices, checkbounds), args)
        rules[v] = STerm(
            getindex_checked, SArgsT(checked_args); type = SU.symtype(v), shape = SU.shape(v)
        )
    end
    return isempty(rules) ? expr : SU.substitute(expr, rules; fold = Val(false))
end

function check_symbolic_indices(assignment::Assignment, checkbounds)
    rhs = check_symbolic_indices(assignment.rhs, checkbounds)
    return rhs === assignment.rhs ? assignment : Assignment(assignment.lhs, rhs)
end

function search_symbolically_indexed!(buf::Set{SymbolicT}, expr::SymbolicT)
    return SU.search_variables!(buf, expr; is_atomic = is_symbolically_indexed)
end
function search_symbolically_indexed!(buf::Set{SymbolicT}, expr::Union{Num, Symbolics.Arr})
    return search_symbolically_indexed!(buf, unwrap(expr))
end
function search_symbolically_indexed!(buf::Set{SymbolicT}, expr::Union{AbstractArray, Tuple})
    return foreach(Base.Fix1(search_symbolically_indexed!, buf), expr)
end
function search_symbolically_indexed!(buf::Set{SymbolicT}, expr::SparseArrays.AbstractSparseArray)
    return search_symbolically_indexed!(buf, SparseArrays.nonzeros(expr))
end
function search_symbolically_indexed!(buf::Set{SymbolicT}, expr::Equation)
    search_symbolically_indexed!(buf, expr.lhs)
    return search_symbolically_indexed!(buf, expr.rhs)
end
search_symbolically_indexed!(buf::Set{SymbolicT}, expr) = nothing

"""
    $TYPEDSIGNATURES

One step of an access path into a composite symbolic: a field name, or the index of an
element. See [`get_struct_access`](@ref).
"""
const StructAccessStepT = Union{Symbol, SU.StableIndex{Int}}

"""
    $TYPEDSIGNATURES

Given a symbolic variable `x`, check whether it projects a leaf out of a struct symbolic,
through any interleaving of field accesses and indices (`foo.x.y[i]`, `foo.x[i].y`). If it
does, return the struct being projected from and `true`. Otherwise, return `x, false`.

This is the struct counterpart of `split_indexed_var`, and like it, commutes with
operators. Unlike `split_indexed_var` it peels the whole chain, so a plain array element
`a[i]` also resolves to `a`.

Deliberately not `SymbolicUtils.@cache`d, unlike `split_indexed_var`, since keys here
are fully projected leaves, which are typically visited once, hence the hit rate is poor.
"""
function split_field_access(x::SymbolicT)::Tuple{SymbolicT, Bool}
    return Moshi.Match.@match x begin
        BSImpl.Term(; f, args) && if f isa Symbolics.SymbolicGetproperty || f === getindex end => begin
            root, _ = split_field_access(args[1])
            return root, true
        end
        BSImpl.Term(; f, args) && if f isa Operator && length(args) == 1 end => begin
            root, isacc = split_field_access(args[1])
            isacc || return x, false
            return f(root)::SymbolicT, isacc
        end
        _ => return x, false
    end
end

"""
    $TYPEDSIGNATURES

Given a symbolic variable `x`, assume `split_field_access(x)[2]` is `true`. Return the
access path from the struct to `x`, outermost last, e.g. `[:x, :y, StableIndex([1])]` for
`foo.x.y[1]` and `[:x, StableIndex([1]), :y]` for `foo.x[1].y`.
"""
function get_struct_access(x::SymbolicT)::Vector{StructAccessStepT}
    path = StructAccessStepT[]
    _get_struct_access!(path, x)
    return path
end

function _get_struct_access!(path::Vector{StructAccessStepT}, x::SymbolicT)
    Moshi.Match.@match x begin
        BSImpl.Term(; f, args) && if f isa Symbolics.SymbolicGetproperty end => begin
            _get_struct_access!(path, args[1])
            push!(path, Symbolics.field_name(f)::Symbol)
        end
        BSImpl.Term(; f, args) && if f === getindex end => begin
            _get_struct_access!(path, args[1])
            push!(path, SU.StableIndex{Int}(x))
        end
        BSImpl.Term(; f, args) && if f isa Operator && length(args) == 1 end => begin
            _get_struct_access!(path, args[1])
        end
        _ => nothing
    end
    return path
end

"""
    $TYPEDSIGNATURES

Value of the projection `leaf` of `node`, given that `node` has the value `value`.
`value` may be a `Const` wrapping a concrete record, in which case the result is a `Const`
wrapping the corresponding field, or a symbolic expression, in which case the projection is
applied symbolically.
"""
function record_leaf_entry(leaf::SymbolicT, node::SymbolicT, value::SymbolicT)::SymbolicT
    isequal(leaf, node) && return value
    return Moshi.Match.@match leaf begin
        BSImpl.Term(; f, args) && if f isa Symbolics.SymbolicGetproperty end => begin
            base = record_leaf_entry(args[1]::SymbolicT, node, value)
            if SU.isconst(base)
                BSImpl.Const{VartypeT}(
                    getproperty(unwrap_const(base), Symbolics.field_name(f)::Symbol)
                )
            else
                f(base)::SymbolicT
            end
        end
        BSImpl.Term(; f, args) && if f === getindex end => begin
            base = record_leaf_entry(args[1]::SymbolicT, node, value)
            idxs = unwrap_const.(@view args[2:end])
            if SU.isconst(base)
                BSImpl.Const{VartypeT}(unwrap_const(base)[idxs...])
            else
                base[idxs...]::SymbolicT
            end
        end
        _ => error(lazy"Cannot resolve $leaf as a projection of $node.")
    end
end

"""
    $TYPEDSIGNATURES

The leaves of the struct symbolic `root`, in canonical linear order. This is the order
used to lay out a record's value in [`AtomicArrayDict`](@ref).

The result is cached and shared between callers, so it is returned read-only: mutating it
would corrupt the cache for everyone who asks for the same root afterwards. Copy it if you
need something to modify.
"""
SU.@cache limit = 500_000 function record_leaves(
        root::SymbolicT
    )::ReadOnlyVector{SymbolicT, Vector{SymbolicT}}
    return ReadOnlyVector(_record_leaves(root))
end

function _record_leaves(root::SymbolicT)
    T = SU.symtype(root)
    # An array of records is not itself a record, so `SymStruct` cannot iterate it.
    # Expand over the indices and concatenate the leaves of each element.
    if T <: AbstractArray && Symbolics.is_symstruct_type(eltype(T))
        SU.shape(root) isa SU.ShapeVecT || throw(
            ArgumentError(
                LazyString(
                    "Cannot enumerate the leaves of `", root, "`, an array of records whose ",
                    "shape is not known. Declare the variable with a concrete shape."
                )
            )
        )
        leaves = SymbolicT[]
        for i in SU.stable_eachindex(root)
            append!(leaves, record_leaves(root[i]))
        end
        return leaves
    end
    return collect(Symbolics.SymStruct{T}(root))::Vector{SymbolicT}
end

"""
    $TYPEDSIGNATURES

Map from each leaf of the struct symbolic `root` to its index in [`record_leaves`](@ref).
"""
SU.@cache limit = 500_000 function record_leaf_indexmap(root::SymbolicT)::Dict{SymbolicT, Int}
    leaves = record_leaves(root)
    idxmap = Dict{SymbolicT, Int}()
    sizehint!(idxmap, length(leaves))
    for (i, leaf) in enumerate(leaves)
        idxmap[leaf] = i
    end
    return idxmap
end

"""
    $TYPEDSIGNATURES

Check whether `x` is `node`, or projects out of it by a chain of field accesses and
indices.
"""
function is_record_descendant(x::SymbolicT, node::SymbolicT)
    while true
        isequal(x, node) && return true
        Moshi.Match.@match x begin
            BSImpl.Term(; f, args) && if f isa Symbolics.SymbolicGetproperty || f === getindex end => begin
                x = args[1]::SymbolicT
            end
            _ => return false
        end
    end
    return
end

"""
    $TYPEDSIGNATURES

Indices into [`record_leaves`](@ref) of `root` covered by `node`, which must be `root` or
a projection of it. A leaf covers one index, an intermediate node covers all the leaves
below it.
"""
function record_node_indices(root::SymbolicT, node::SymbolicT)::Vector{Int}
    leaves = record_leaves(root)
    isequal(root, node) && return collect(eachindex(leaves))
    i = get(record_leaf_indexmap(root), node, 0)
    i == 0 || return [i]
    return findall(Base.Fix2(is_record_descendant, node), leaves)
end

"""
    $TYPEDSIGNATURES

Assemble the value of `node` from `buffer`, the values of the leaves of `root` in
[`record_leaves`](@ref) order. The inverse of [`record_leaf_entry`](@ref).
"""
function record_node_value(root::SymbolicT, node::SymbolicT, buffer::AbstractVector)
    i = get(record_leaf_indexmap(root), node, 0)
    i == 0 || return buffer[i]
    if SU.is_array_shape(SU.shape(node))
        # `stable_eachindex` walks in linear order, which is the order the leaves are laid
        # out in, so the values come back flat and have to be reshaped.
        vals = map(SU.stable_eachindex(node)) do idx
            record_node_value(root, node[idx]::SymbolicT, buffer)
        end
        return reshape(vec(vals), size(node))
    end
    T = SU.symtype(node)::SU.TypeT
    Symbolics.issymstruct(node) || error(
        lazy"Cannot assemble a value for $node of type $T from the leaves of $root."
    )
    fieldvals = map(fieldnames(T)) do fname
        field = Symbolics.SymbolicGetproperty{T, fname}()(node)::SymbolicT
        record_node_value(root, field, buffer)
    end
    # A record with a symbolic field has no value of type `T` - its fields are usually
    # concretely typed - so build the symbolic literal instead. Calling `T` would also
    # reach a literal for narrow structs, via the constructor methods `@symstruct`
    # registers, but not for wide ones, where none are generated.
    if any(_contains_symbolic, fieldvals)
        # The term rather than the wrapper, since this assembles a value for internal
        # buffers. Unchecked, too: the fields come from a buffer that may still hold the
        # sentinels marking ones not yet filled, which say nothing about their types.
        return Symbolics.record_literal_term(T, fieldvals; check = false)
    end
    return T(fieldvals...)
end

"""
    $TYPEDSIGNATURES

Whether `x` is symbolic, or is an array with a symbolic entry. Used to decide whether a
record can be assembled as a concrete value or has to stay a symbolic literal.
"""
# `nothing`/`missing` count too: they mark a field that has not been filled in, which no
# value of the struct type can represent, so the record has to stay a literal. So does
# `CommonSentinel`, which `build_operating_point` substitutes for an explicit `nothing`
# before assembling records, and which means the same thing here.
function _contains_symbolic(x)
    return x isa SymbolicT || x === nothing || x === missing || x isa CommonSentinel
end
_contains_symbolic(x::AbstractArray) = any(_contains_symbolic, x)

"""
    $TYPEDSIGNATURES

Merge `b` into `a`, but error if `a` already contains that key. Return the modified `a`.
"""
function no_override_merge!(a::AbstractDict, b::AbstractDict)
    for (k, v) in b
        if haskey(a, k)
            throw(ArgumentError("Cannot merge without overriding: common key $k."))
        end
        a[k] = v
    end
    return a
end

"""
    $TYPEDSIGNATURES

Identical to `no_override_merge!` but `COMMON_MISSING` values in `b` are ignored.
"""
function no_override_merge_except_missing!(a::AbstractDict, b::AbstractDict)
    for (k, v) in b
        v === COMMON_MISSING && continue
        if haskey(a, k)
            throw(ArgumentError("Cannot merge without overriding: common key $k."))
        end
        a[k] = v
    end
    return a
end

"""
    $TYPEDSIGNATURES

Merge `b` into `a`, modifying `a`. For all keys common to `a` and `b`,
prefer the value in `a`.
"""
function left_merge!(a::AbstractDict, b::AbstractDict)
    return mergewith!(first ∘ tuple, a, b)
end

function left_merge!(a::AtomicArrayDict{SymbolicT}, b::AtomicArrayDict{SymbolicT})
    for (k, v) in b
        if !haskey(a, k)
            a[k] = v
            continue
        end

        v_a = a[k]
        if Symbolics.issymstruct(k)
            # Same rule as for arrays below, field by field: what `a` says wins, except
            # where it says nothing, which is where `b` is asked.
            nodes = record_lowering_nodes(k)
            buffer = SymbolicT[]
            sizehint!(buffer, length(nodes))
            filled = false
            for node in nodes
                left = record_leaf_entry(node, k, v_a)
                if left === COMMON_NOTHING
                    push!(buffer, record_leaf_entry(node, k, v))
                    filled = true
                else
                    push!(buffer, left)
                end
            end
            filled || continue
            a[k] = record_value_from_nodes(k, nodes, buffer)
            continue
        end
        sh = SU.shape(k)
        SU.is_array_shape(sh) || continue
        any(Base.Fix2(===, COMMON_NOTHING) ∘ Base.Fix1(getindex, v_a), SU.stable_eachindex(v_a)) || continue

        new_v = map(SU.stable_eachindex(v_a)) do i
            v_a[i] === COMMON_NOTHING ? v[i] : v_a[i]
        end
        a[k] = BSImpl.Const{VartypeT}(reshape(new_v, size(v_a)))
    end
    return mergewith!(first ∘ tuple, a, b)
end

"""
    $TYPEDSIGNATURES

Move bindings of variables in `all_dvs` to the list of initial conditions `ics`.
"""
function move_variable_bindings_to_ics!(
        all_dvs::AtomicArraySet, ics::AbstractDict{SymbolicT, SymbolicT},
        binds::AbstractDict{SymbolicT, SymbolicT}
    )
    filterer = let initial_conditions = ics, all_dvs = all_dvs
        function _filterer(kvp)
            k = kvp[1]
            if k in all_dvs
                initial_conditions[k] = kvp[2]
                return false
            end
            return true
        end
    end
    return filter!(filterer, binds)
end

"""
    $TYPEDSIGNATURES

Given a time-dependent `AbstractSystem`, move bindings of variables to initial
conditions as required to convert `sys` to a time-independent system. Does not
modify `sys`, and returns the new initial conditions and bindings respectively.
"""
function convert_bindings_for_time_independent_system(sys::AbstractSystem)
    all_dvs = as_atomic_array_set(unknowns(sys))
    union!(all_dvs, as_atomic_array_set(observables(sys)))
    ics = copy(initial_conditions(sys))
    binds = copy(parent(bindings(sys)))
    move_variable_bindings_to_ics!(all_dvs, ics, binds)

    return ics, binds
end
