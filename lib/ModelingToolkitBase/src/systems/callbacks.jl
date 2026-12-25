abstract type AbstractCallback end

function has_functional_affect(cb)
    return affects(cb) isa ImperativeAffect
end

struct SymbolicAffect
    affect::Vector{Equation}
    discrete_parameters::Vector{SymbolicT}
end

@noinline function depwarn_alg_eqs()
    return Base.depwarn(
        """
        The `alg_eqs` keyword for callback affects is deprecated. The equations can \
        simply be passed as equations of the affect.
        """,
        :callback_alg_eqs
    )
end

function SymbolicAffect(
        affect::Vector{Equation}; alg_eqs = Equation[],
        discrete_parameters = SymbolicT[], kwargs...
    )
    if !isempty(alg_eqs)
        depwarn_alg_eqs()
        append!(affect, alg_eqs)
    end
    if symbolic_type(discrete_parameters) !== NotSymbolic()
        discrete_parameters = SymbolicT[unwrap(discrete_parameters)]
    elseif !(discrete_parameters isa Vector{SymbolicT})
        _discs = SymbolicT[]
        for p in discrete_parameters
            push!(_discs, unwrap(p))
        end
        discrete_parameters = _discs
    end
    return SymbolicAffect(affect, discrete_parameters)
end
function SymbolicAffect(affect::SymbolicAffect; kwargs...)
    return SymbolicAffect(
        affect.affect; discrete_parameters = affect.discrete_parameters, kwargs...
    )
end
SymbolicAffect(affect; kwargs...) = make_affect(affect; kwargs...)

"""
    AssignmentAffect(assignments)

A special shorthand affect usable in symbolic callbacks. `assignments` is an array of
`Pair`s, where the LHS of each pair is the variable/discrete to assign and the RHS is
the value to assign it. The RHS is evaluated using the values of variables and parameters
before the callback. In other words, it is evaluated as if the entire expression is enclosed
in [`Pre`](@ref). In addition, if the LHS is created using `@discretes` it will automatically
be added to the list of `discrete_parameters` typically provided when manually creating
events.
"""
function AssignmentAffect(affect::AbstractArray{T}) where {T <: Pair}
    discrete_parameters = SymbolicT[]
    new_affect = Equation[]
    for (lhs, rhs) in affect
        lhs = unwrap(lhs)::SymbolicT
        rhs = unwrap(rhs)
        push!(new_affect, lhs ~ Pre(rhs))
        if first(getmetadata(lhs, Symbolics.VariableSource)::NTuple{2, Symbol}) == :discretes
            push!(discrete_parameters, lhs)
        end
    end
    return SymbolicAffect(new_affect; discrete_parameters)
end

function SymbolicAffect(affect::Vector; discrete_parameters = SymbolicT[], kwargs...)
    assigns = Pair{SymbolicT, SymbolicT}[]
    eqs = Equation[]
    for aff in affect
        if aff isa Equation
            push!(eqs, aff)
        elseif aff isa Pair
            push!(assigns, aff)
        else
            throw(
                ArgumentError(
                    lazy"""
                    Unrecognized affect format $aff. Affects must be equations or `Pair`s.
                    """
                )
            )
        end
    end
    aff1 = SymbolicAffect(eqs; discrete_parameters, kwargs...)
    aff2 = AssignmentAffect(assigns; kwargs...)
    return SymbolicAffect([aff1.affect; aff2.affect], [aff1.discrete_parameters; aff2.discrete_parameters])
end

function (s::SymbolicUtils.Substituter)(aff::SymbolicAffect)
    return SymbolicAffect(s(aff.affect), s(aff.discrete_parameters))
end

discretes(affect::SymbolicAffect) = affect.discrete_parameters

struct AffectSystem
    """The internal implicit discrete system whose equations are solved to obtain values after the affect."""
    system::AbstractSystem
    """Unknowns of the parent ODESystem whose values are modified or accessed by the affect."""
    unknowns::Vector{SymbolicT}
    """Parameters of the parent ODESystem whose values are accessed by the affect."""
    parameters::Vector{SymbolicT}
    """Parameters of the parent ODESystem whose values are modified by the affect."""
    discretes::Vector{SymbolicT}
end

function (s::SymbolicUtils.Substituter)(aff::AffectSystem)
    sys = aff.system
    @reset sys.eqs = s(get_eqs(sys))
    @reset sys.observed = s(get_observed(sys))
    @reset sys.bindings = Dict(s(k) => s(v) for (k, v) in get_bindings(sys))
    @reset sys.initial_conditions = Dict(
        s(k) => s(v) for (k, v) in get_initial_conditions(sys)
    )
    @reset sys.guesses = Dict(s(k) => s(v) for (k, v) in get_guesses(sys))
    @reset sys.unknowns = s(get_unknowns(sys))
    @reset sys.ps = s(get_ps(sys))
    if is_split(sys)
        @reset sys.index_cache = nothing
        @reset sys.index_cache = IndexCache(sys)
    end
    return AffectSystem(sys, s(aff.unknowns), s(aff.parameters), s(aff.discretes))
end

function AffectSystem(spec::SymbolicAffect; iv = nothing, alg_eqs = Equation[], kwargs...)
    affect = spec.affect
    if !isempty(alg_eqs)
        depwarn_alg_eqs()
        affect = [affect; alg_eqs]
    end
    return AffectSystem(affect; iv, discrete_parameters = spec.discrete_parameters, kwargs...)
end

function AffectSystem(
        affect::Vector{Equation}; discrete_parameters = SymbolicT[],
        iv = nothing, parent_sys, kwargs...
    )
    isempty(affect) && return nothing
    if isnothing(iv)
        iv = t_nounits
        @SciMLMessage(
            "No independent variable specified. Defaulting to t_nounits.",
            _system_verbosity(parent_sys), :affect_default_independent_variable
        )
    end
    _unhack_sys = reverse_all_default_reversible_transformations(parent_sys)
    extra_eqs = Equation[alg_equations(_unhack_sys); observed(_unhack_sys)]
    affect = [affect; extra_eqs]

    discrete_parameters = SymbolicAffect(affect; discrete_parameters).discrete_parameters

    for p in discrete_parameters
        SU.query(isequal(unwrap(iv)), unwrap(p)) ||
            error("Non-time dependent parameter $p passed in as a discrete. Must be declared as @parameters $p(t).")
    end

    parent_dvs = Set{SymbolicT}()
    for var in [unknowns(parent_sys); observables(parent_sys)]
        push!(parent_dvs, var)
        push!(parent_dvs, split_indexed_var(var)[1])
    end
    for var in values(analytically_integrated(parent_sys))
        push!(discrete_parameters, var)
    end
    parent_ps = Set{SymbolicT}(parameters(parent_sys))
    for p in parameters(parent_sys)
        p in parent_dvs && continue
        push!(parent_ps, split_indexed_var(p)[1])
    end
    iv = get_iv(parent_sys)::SymbolicT

    dvs = OrderedSet{SymbolicT}()
    params = OrderedSet{SymbolicT}()
    _varsbuf = Set{SymbolicT}()
    for eq in affect
        empty!(_varsbuf)
        SU.search_variables!(_varsbuf, eq; is_atomic = OperatorIsAtomic{Union{Pre, Differential}}())
        for var in _varsbuf
            isequal(var, iv) && continue
            Moshi.Match.@match var begin
                BSImpl.Term(; f) && if f isa Pre end => begin
                    push!(params, var)
                    continue
                end
                BSImpl.Term(; f) && if f isa Differential end => begin
                    push!(dvs, var)
                    continue
                end
                _ => nothing
            end

            if var in parent_dvs
                push!(dvs, var)
                continue
            end
            push!(params, var)
        end
    end
    pre_params = filter(haspre, params)
    sys_params = SymbolicT[]
    disc_ps_set = Set{SymbolicT}(discrete_parameters)
    disc_ps_set = gather_array_params(disc_ps_set)
    discrete_parameters = collect(disc_ps_set)
    for p in params
        p in disc_ps_set && continue
        p in pre_params && continue
        push!(sys_params, p)
    end
    discretes = discrete_parameters
    dvs = collect(dvs)
    _dvs = map(default_toterm, dvs)

    subs = Dict{SymbolicT, SymbolicT}(zip(dvs, _dvs))
    affect = substitute(affect, subs)

    ps = collect(gather_array_params(union(pre_params, sys_params)))

    @named affectsys = System(
        affect, iv, collect(union(_dvs, discretes)),
        ps; is_discrete = true
    )
    # This `@invokelatest` should not be necessary, but it works around the inference bug
    # in https://github.com/JuliaLang/julia/issues/59943. Remove it at your own risk, the
    # bug took weeks to reduce to an MWE.
    affectsys = (
        @invokelatest mtkcompile(
            affectsys; fully_determined = nothing, homotopy = homotopy_enabled(parent_sys)
        )
    )::System
    # get accessed parameters p from Pre(p) in the callback parameters
    accessed_params = Vector{SymbolicT}(filter(isparameter, map(unPre, collect(pre_params))))
    union!(accessed_params, sys_params)

    # add scalarized unknowns to the map.
    _obs = observed(reverse_all_default_reversible_transformations(affectsys))
    _dvs = vcat(unknowns(affectsys), map(eq -> eq.lhs, _obs))
    _dvs = __safe_scalarize_vars(_dvs)
    _discs = __safe_scalarize_vars(discretes)
    setdiff!(_dvs, _discs)
    return AffectSystem(affectsys, _dvs, accessed_params, discrete_parameters)
end

function __safe_scalarize_vars(vars::Vector{SymbolicT})
    _vars = SymbolicT[]
    for v in vars
        sh = SU.shape(v)::SU.ShapeVecT
        if isempty(sh)
            push!(_vars, v)
            continue
        end
        for i in SU.stable_eachindex(v)
            push!(_vars, v[i])
        end
    end
    return _vars
end

safe_vec(@nospecialize(x)) = x isa SymbolicT ? [x] : vec(x::Array{SymbolicT})

system(a::AffectSystem) = a.system::System
discretes(a::AffectSystem) = a.discretes
unknowns(a::AffectSystem) = a.unknowns
parameters(a::AffectSystem) = a.parameters
all_equations(a::AffectSystem) = vcat(equations(system(a)), observed(system(a)))

function Base.show(iio::IO, aff::AffectSystem)
    println(iio, "Affect system defined by equations:")
    eqs = all_equations(aff)
    return show(iio, eqs)
end

function Base.:(==)(a1::AffectSystem, a2::AffectSystem)
    return isequal(system(a1), system(a2)) &&
        isequal(discretes(a1), discretes(a2)) &&
        isequal(unknowns(a1), unknowns(a2)) &&
        isequal(parameters(a1), parameters(a2))
end

function Base.hash(a::AffectSystem, s::UInt)
    s = hash(system(a), s)
    s = hash(unknowns(a), s)
    s = hash(parameters(a), s)
    return hash(discretes(a), s)
end

function SU.search_variables!(vars, aff::AffectSystem; kwargs...)
    SU.search_variables!(vars, unknowns(aff); kwargs...)
    SU.search_variables!(vars, parameters(aff); kwargs...)
    return SU.search_variables!(vars, discretes(aff); kwargs...)
end

"""
    Pre(x)

The `Pre` operator. Used by the callback system to indicate the value of a parameter or variable
before the callback is triggered.
"""
struct Pre <: SU.Operator end
Pre(x) = Pre()(x)
SymbolicUtils.promote_symtype(::Type{Pre}, T) = T
SymbolicUtils.isbinop(::Pre) = false
Base.nameof(::Pre) = :Pre
Base.show(io::IO, x::Pre) = print(io, "Pre")
unPre(x::Num) = unPre(unwrap(x))
unPre(x::Symbolics.Arr) = unPre(unwrap(x))
unPre(x::SymbolicT) = (iscall(x) && operation(x) isa Pre) ? only(arguments(x)) : x
distribute_shift_into_operator(::Pre) = false

(p::Pre)(x::Num) = Num(p(unwrap(x)))
(p::Pre)(x::Symbolics.Arr{T, N}) where {T, N} = Symbolics.Arr{T, N}(p(unwrap(x)))
(p::Pre)(x::Symbolics.SymStruct{T}) where {T} = Symbolics.SymStruct{T}(p(unwrap(x)))
(p::Pre)(x::Symbolics.CallAndWrap{T}) where {T} = Symbolics.CallAndWrap{T}(p(unwrap(x)))
function (p::Pre)(x::SymbolicT)
    iscall(x) || return x
    return Moshi.Match.@match x begin
        BSImpl.Term(; f) && if f isa Pre end => return x
        BSImpl.Term(; f) && if f isa Differential end => begin
            return p(default_toterm(x))
        end
        BSImpl.Term(; f, args, type, shape) && if f === getindex end => begin
            arrpre = p(args[1])
            Moshi.Match.@match arrpre begin
                BSImpl.Term(; f = f2) && if f2 isa Pre end => begin
                    newargs = SArgsT((x,))
                    return toparam(BSImpl.Term{VartypeT}(p, newargs; type, shape))
                end
                _ => begin
                    newargs = copy(parent(args))
                    newargs[1] = arrpre
                    return toparam(BSImpl.Term{VartypeT}(f, newargs; type, shape))
                end
            end
        end
        BSImpl.Term(; f, type, shape) && if f isa SymbolicT && !SU.is_function_symbolic(f) end => begin
            return toparam(BSImpl.Term{VartypeT}(p, SArgsT((x,)); type, shape))
        end
        _ => begin
            op = operation(x)
            args = map(p, arguments(x))
            return toparam(maketerm(SymbolicT, op, args, nothing; type = symtype(x)))
        end
    end
end
(::Pre)(x) = x
haspre(eq::Equation) = haspre(eq.lhs) || haspre(eq.rhs)
haspre(O) = recursive_hasoperator(Pre, O)

function validate_operator(op::Pre, args, iv; context = nothing)
end

###############################
###### Continuous events ######
###############################
const Affect = Union{AffectSystem, ImperativeAffect}

"""
    SymbolicContinuousCallback(
        eqs::Vector{Equation}, affect = nothing, iv = nothing;
        affect_neg = affect, initialize = nothing, finalize = nothing,
        rootfind = SciMLBase.LeftRootFind, initialize_save_discretes = true
    )

A [`ContinuousCallback`](https://docs.sciml.ai/DiffEqDocs/stable/features/callback_functions/) specified symbolically. Takes a vector of equations `eq`
as well as the positive-edge `affect` and negative-edge `affect_neg` that apply when *any* of `eq` are satisfied.
By default `affect_neg = affect`; to only get rising edges specify `affect_neg = nothing`.

Assume without loss of generality that the equation is of the form `c(u,p,t) ~ 0`; we denote the integrator state as `i.u`.
For compactness, we define `prev_sign = sign(c(u[t-1], p[t-1], t-1))` and `cur_sign = sign(c(u[t], p[t], t))`.
A condition edge will be detected and the callback will be invoked iff `prev_sign * cur_sign <= 0`.
The positive edge `affect` will be triggered iff an edge is detected and if `prev_sign < 0`; similarly, `affect_neg` will be
triggered iff an edge is detected and `prev_sign > 0`.

Inter-sample condition activation is not guaranteed; for example if we use the dirac delta function as `c` to insert a
sharp discontinuity between integrator steps (which in this example would not normally be identified by adaptivity) then the condition is not
guaranteed to be triggered.

Once detected the integrator will "wind back" through a root-finding process to identify the point when the condition became active; the method used
is specified by `rootfind` from [`SciMLBase.RootfindOpt`](https://docs.sciml.ai/DiffEqDocs/stable/features/callback_functions/). If we denote the time when the condition becomes active as `tc`,
the value in the integrator after windback will be:
* `u[tc-epsilon], p[tc-epsilon], tc` if `LeftRootFind` is used,
* `u[tc+epsilon], p[tc+epsilon], tc` if `RightRootFind` is used,
* or `u[t], p[t], t` if `NoRootFind` is used.
For example, if we want to detect when an unknown variable `x` satisfies `x > 0` using the condition `x ~ 0` on a positive edge (that is, `D(x) > 0`),
then left root finding will get us `x=-epsilon`, right root finding `x=epsilon` and no root finding will produce whatever the next step of the integrator was after
it passed through 0.

Multiple callbacks in the same system with different `rootfind` operations will be grouped
by their `rootfind` value into separate VectorContinuousCallbacks in the enumeration order of `SciMLBase.RootfindOpt`. This may cause some callbacks to not fire if several become
active at the same instant. See the `SciMLBase` documentation for more information on the semantic rules.

Affects (i.e. `affect` and `affect_neg`) can be specified as either:
* A list of equations that should be applied when the callback is triggered (e.g. `x ~ 3, y ~ 7`) which must be of the form `unknown ~ observed value` where each `unknown` appears only once. Equations will be applied in the order that they appear in the vector; parameters and state updates will become immediately visible to following equations. Instead of
equations, elements can also be `Pair`s. These are parsed according to the [`AssignmentAffect`](@ref) semantics
and combined with the remaining `Equation`s.
* An [`AssignmentAffect`](@ref).
* A tuple `(f!, unknowns, read_parameters, modified_parameters, ctx)`, where:
    + `f!` is a function with signature `(integ, u, p, ctx)` that is called with the integrator, a state *index* vector `u` derived from `unknowns`, a parameter *index* vector `p` derived from `read_parameters`, and the `ctx` that was given at construction time. Note that `ctx` is aliased between instances.
    + `unknowns` is a vector of symbolic unknown variables and optionally their aliases (e.g. if the model was defined with `@variables x(t)` then a valid value for `unknowns` would be `[x]`). A variable can be aliased with a pair `x => :y`. The indices of these `unknowns` will be passed to `f!` in `u` in a named tuple; in the earlier example, if we pass `[x]` as `unknowns` then `f!` can access `x` as `integ.u[u.x]`. If no alias is specified the name of the index will be the symbol version of the variable name.
    + `read_parameters` is a vector of the parameters that are *used* by `f!`. Their indices are passed to `f` in `p` similarly to the indices of `unknowns` passed in `u`.
    + `modified_parameters` is a vector of the parameters that are *modified* by `f!`. Note that a parameter will not appear in `p` if it only appears in `modified_parameters`; it must appear in both `parameters` and `modified_parameters` if it is used in the affect definition.
    + `ctx` is a user-defined context object passed to `f!` when invoked. This value is aliased for each problem.
* A [`ImperativeAffect`](@ref); refer to its documentation for details.

`reinitializealg` is used to set how the system will be reinitialized after the callback.
- Symbolic affects have reinitialization built in. In this case the algorithm will default to SciMLBase.NoInit(), and should **not** be provided.
- Functional and imperative affects will default to SciMLBase.CheckInit(), which will error if the system is not properly reinitialized after the callback. If your system is a DAE, pass in an algorithm like SciMLBase.BrownBasicFullInit() to properly re-initialize.

`initialize_save_discretes` is a flag indicating whether the discrete variables modified by this
callback should be saved at the start of the integration (when the `initialize` runs).

Initial and final affects can also be specified identically to positive and negative edge affects. Initialization affects
will run as soon as the solver starts, while finalization affects will be executed after termination.
"""
struct SymbolicContinuousCallback <: AbstractCallback
    conditions::Vector{Equation}
    affect::Union{Affect, SymbolicAffect, Nothing}
    affect_neg::Union{Affect, SymbolicAffect, Nothing}
    initialize::Union{Affect, SymbolicAffect, Nothing}
    finalize::Union{Affect, SymbolicAffect, Nothing}
    rootfind::Union{Nothing, SciMLBase.RootfindOpt}
    reinitializealg::SciMLBase.DAEInitializationAlgorithm
    zero_crossing_id::Symbol
    initialize_save_discretes::Bool
end

function SymbolicContinuousCallback(
        conditions::Union{Equation, Vector{Equation}},
        affect = nothing;
        affect_neg = affect,
        initialize = nothing,
        finalize = nothing,
        rootfind = SciMLBase.LeftRootFind,
        reinitializealg = nothing,
        zero_crossing_id = gensym(),
        initialize_save_discretes = true,
        kwargs...
    )
    conditions = (conditions isa AbstractVector) ? conditions : [conditions]

    if isnothing(reinitializealg)
        if any(
                a -> a isa ImperativeAffect,
                [affect, affect_neg, initialize, finalize]
            )
            reinitializealg = SciMLBase.CheckInit()
        else
            reinitializealg = SciMLBase.NoInit()
        end
    end

    return SymbolicContinuousCallback(
        conditions, SymbolicAffect(affect; kwargs...),
        SymbolicAffect(affect_neg; kwargs...),
        SymbolicAffect(initialize; kwargs...), SymbolicAffect(
            finalize; kwargs...
        ),
        rootfind, reinitializealg, zero_crossing_id, initialize_save_discretes
    )
end # Default affect to nothing

function SymbolicContinuousCallback(p::Pair, args...; kwargs...)
    return SymbolicContinuousCallback(p[1], p[2], args...; kwargs...)
end
SymbolicContinuousCallback(cb::SymbolicContinuousCallback, args...; kwargs...) = cb
SymbolicContinuousCallback(cb::Nothing; kwargs...) = nothing
SymbolicContinuousCallback(cb::Nothing, args...; kwargs...) = nothing
function SymbolicContinuousCallback(cb::Tuple, args...; kwargs...)
    return if length(cb) == 2
        SymbolicContinuousCallback(cb[1]; kwargs..., cb[2]...)
    else
        error("Malformed tuple specifying callback. Should be a condition => affect pair, followed by a vector of kwargs.")
    end
end

function complete(cb::SymbolicContinuousCallback; kwargs...)
    return SymbolicContinuousCallback(
        cb.conditions, make_affect(cb.affect; kwargs...),
        make_affect(cb.affect_neg; kwargs...), make_affect(cb.initialize; kwargs...),
        make_affect(cb.finalize; kwargs...), cb.rootfind, cb.reinitializealg,
        cb.zero_crossing_id, cb.initialize_save_discretes
    )
end

make_affect(affect::SymbolicAffect; kwargs...) = AffectSystem(affect; kwargs...)
make_affect(affect::Nothing; kwargs...) = nothing
make_affect(affect::Tuple; kwargs...) = ImperativeAffect(affect...)
make_affect(affect::NamedTuple; kwargs...) = ImperativeAffect(; affect...)
make_affect(affect::Affect; kwargs...) = affect
make_affect(affect::Vector{Equation}; kwargs...) = AffectSystem(affect; kwargs...)

function make_affect(affect; kwargs...)
    error("Malformed affect $(affect). This should be a vector of equations or a tuple specifying a functional affect.")
end

function Base.show(io::IO, cb::AbstractCallback)
    indent = get(io, :indent, 0)
    iio = IOContext(io, :indent => indent + 1)
    is_discrete(cb) ? print(io, "SymbolicDiscreteCallback(") :
        print(io, "SymbolicContinuousCallback(")
    print(iio, "Conditions:")
    show(iio, equations(cb))
    print(iio, "; ")
    if affects(cb) != nothing
        print(iio, "Affect:")
        show(iio, affects(cb))
        print(iio, ", ")
    end
    if !is_discrete(cb) && affect_negs(cb) != nothing
        print(iio, "Negative-edge affect:")
        show(iio, affect_negs(cb))
        print(iio, ", ")
    end
    if initialize_affects(cb) != nothing
        print(iio, "Initialization affect:")
        show(iio, initialize_affects(cb))
        print(iio, ", ")
    end
    if finalize_affects(cb) != nothing
        print(iio, "Finalization affect:")
        show(iio, finalize_affects(cb))
    end
    return print(iio, ")")
end

function Base.show(io::IO, mime::MIME"text/plain", cb::AbstractCallback)
    indent = get(io, :indent, 0)
    iio = IOContext(io, :indent => indent + 1)
    is_discrete(cb) ? println(io, "SymbolicDiscreteCallback:") :
        println(io, "SymbolicContinuousCallback:")
    println(iio, "Conditions:")
    show(iio, mime, equations(cb))
    print(iio, "\n")
    if affects(cb) != nothing
        println(iio, "Affect:")
        show(iio, mime, affects(cb))
        print(iio, "\n")
    end
    if !is_discrete(cb) && affect_negs(cb) != nothing
        print(iio, "Negative-edge affect:\n")
        show(iio, mime, affect_negs(cb))
        print(iio, "\n")
    end
    if initialize_affects(cb) != nothing
        println(iio, "Initialization affect:")
        show(iio, mime, initialize_affects(cb))
        print(iio, "\n")
    end
    return if finalize_affects(cb) != nothing
        println(iio, "Finalization affect:")
        show(iio, mime, finalize_affects(cb))
        print(iio, "\n")
    end
end

function SU.search_variables!(vars, cb::AbstractCallback; kwargs...)
    if symbolic_type(conditions(cb)) isa NotSymbolic
        SU.search_variables!(vars, conditions(cb); kwargs...)
    end
    affs = affects(cb)
    affs === nothing || SU.search_variables!(vars, affs; kwargs...)
    affs = initialize_affects(cb)
    affs === nothing || SU.search_variables!(vars, affs; kwargs...)
    affs = finalize_affects(cb)
    affs === nothing || SU.search_variables!(vars, affs; kwargs...)
    return is_discrete(cb) || SU.search_variables!(vars, affect_negs(cb); kwargs...)
end

################################
######## Discrete events #######
################################
"""
    SymbolicDiscreteCallback(
        conditions::Vector{Equation}, affect = nothing, iv = nothing;
        initialize = nothing, finalize = nothing
    )

A callback that triggers at the first timestep that the conditions are satisfied.

The condition can be one of:
- Δt::Real              - periodic events with period Δt
- ts::Vector{Real}      - events trigger at these preset times given by `ts`
- eqs::Vector{SymbolicT} - events trigger when the condition evaluates to true
- A `SciMLBase.Clock(dt; phase)` - events trigger at `t0 + phase + k * dt` for integers
  `k ≥ 0`, where `t0` is the initial time of the simulation.
  Note that this form will ignore the `initialize_save_discretes` keyword argument in the
  interest of correctness. The callback will trigger and save at `tspan[1]` if the clock
  would tick at `tspan[1]`.

Arguments:
- iv: The independent variable of the system. This must be specified if the independent variable appears in one of the equations explicitly, as in x ~ t + 1.
"""
struct SymbolicDiscreteCallback <: AbstractCallback
    conditions::Union{Number, Vector{<:Number}, SymbolicT, SciMLBase.TimeDomain}
    affect::Union{Affect, SymbolicAffect, Nothing}
    initialize::Union{Affect, SymbolicAffect, Nothing}
    finalize::Union{Affect, SymbolicAffect, Nothing}
    reinitializealg::SciMLBase.DAEInitializationAlgorithm
    initialize_save_discretes::Bool
end

function SymbolicDiscreteCallback(
        condition::Union{SymbolicT, Number, Vector{<:Number}, SciMLBase.TimeDomain},
        affect = nothing; initialize = nothing, finalize = nothing,
        reinitializealg = nothing, initialize_save_discretes = true, kwargs...
    )
    # Manual error check (to prevent events like `[X < 5.0] => [X ~ Pre(X) + 10.0]` from being created).
    (condition isa Vector) && (eltype(condition) <: Num) &&
        error("Vectors of symbolic conditions are not allowed for `SymbolicDiscreteCallback`.")
    if condition isa SciMLBase.TimeDomain
        if !SciMLBase.isclock(condition)
            throw(
                ArgumentError("Clock given to `SymbolicDiscreteCallback` must be a `SciMLBase.Clock`.")
            )
        end
        c = condition
    else
        @assert !(condition isa SymbolicT && symtype(condition) != Bool)
        c = is_timed_condition(condition) ? condition : value(scalarize(condition))

        c = is_timed_condition(condition) ? condition : value(scalarize(condition))
    end
    if isnothing(reinitializealg)
        if any(
                a -> a isa ImperativeAffect,
                [affect, initialize, finalize]
            )
            reinitializealg = SciMLBase.CheckInit()
        else
            reinitializealg = SciMLBase.NoInit()
        end
    end
    return SymbolicDiscreteCallback(
        c, SymbolicAffect(affect; kwargs...),
        SymbolicAffect(initialize; kwargs...),
        SymbolicAffect(finalize; kwargs...), reinitializealg,
        initialize_save_discretes
    )
end # Default affect to nothing

function SymbolicDiscreteCallback(p::Pair, args...; kwargs...)
    return SymbolicDiscreteCallback(p[1], p[2], args...; kwargs...)
end
SymbolicDiscreteCallback(cb::SymbolicDiscreteCallback, args...; kwargs...) = cb
SymbolicDiscreteCallback(cb::Nothing, args...; kwargs...) = nothing
function SymbolicDiscreteCallback(cb::Tuple, args...; kwargs...)
    return if length(cb) == 2
        SymbolicDiscreteCallback(cb[1]; cb[2]...)
    else
        error("Malformed tuple specifying callback. Should be a condition => affect pair, followed by a vector of kwargs.")
    end
end

function complete(cb::SymbolicDiscreteCallback; kwargs...)
    return SymbolicDiscreteCallback(
        cb.conditions, make_affect(cb.affect; kwargs...),
        make_affect(cb.initialize; kwargs...),
        make_affect(cb.finalize; kwargs...), cb.reinitializealg,
        cb.initialize_save_discretes
    )
end

function is_timed_condition(condition::T) where {T}
    return if T === Num
        false
    elseif T <: Real
        true
    elseif T <: AbstractVector
        eltype(condition) <: Real
    elseif T <: SciMLBase.TimeDomain
        true
    else
        false
    end
end

to_cb_vector(cbs::Vector{<:AbstractCallback}; kwargs...) = cbs
to_cb_vector(cbs::Union{Nothing, Vector{Nothing}}; kwargs...) = AbstractCallback[]
to_cb_vector(cb::AbstractCallback; kwargs...) = [cb]
function to_cb_vector(cbs; CB_TYPE = SymbolicContinuousCallback, kwargs...)
    return if cbs isa Pair
        [CB_TYPE(cbs; kwargs...)]
    else
        cbs_filtered = filter!(c -> !isnothing(c), [CB_TYPE(cb; kwargs...) for cb in cbs])
        Vector{CB_TYPE}(cbs_filtered)
    end
end

############################################
########## Namespacing Utilities ###########
############################################
function namespace_affects(affect::AffectSystem, s)
    affsys = system(affect)
    old_ts = get_tearing_state(affsys)
    # if we just `renamespace` the system, it updates the name. However, this doesn't
    # namespace the returned values from `equations(affsys)`, etc. which we need. So we
    # need to manually namespace everything. This is done by renaming the system to the
    # namespace, putting it as a subsystem of an empty system called `affectsys`, and then
    # flatten the system. The resultant system has everything namespaced, and is still
    # called `affectsys` for further namespacing
    affsys = rename(affsys, nameof(s))
    affsys = toggle_namespacing(affsys, true)
    affsys = System(
        Equation[], get_iv(affsys)::SymbolicT, SymbolicT[], SymbolicT[];
        systems = System[affsys], name = :affectsys
    )
    affsys = complete(affsys)
    @reset affsys.tearing_state = old_ts
    return AffectSystem(
        affsys,
        renamespace.((s,), unknowns(affect)),
        renamespace.((s,), parameters(affect)),
        renamespace.((s,), discretes(affect))
    )
end
function namespace_affects(affect::SymbolicAffect, s)
    return SymbolicAffect(
        namespace_equation.(affect.affect, (s,)),
        renamespace.((s,), affect.discrete_parameters)
    )
end

namespace_affects(af::Nothing, s) = nothing

function namespace_callback(cb::SymbolicContinuousCallback, s)::SymbolicContinuousCallback
    return SymbolicContinuousCallback(
        namespace_equation.(equations(cb), (s,)),
        namespace_affects(affects(cb), s),
        affect_neg = namespace_affects(affect_negs(cb), s),
        initialize = namespace_affects(initialize_affects(cb), s),
        finalize = namespace_affects(finalize_affects(cb), s),
        rootfind = cb.rootfind, reinitializealg = cb.reinitializealg,
        zero_crossing_id = cb.zero_crossing_id
    )
end

function namespace_conditions(condition, s)
    return is_timed_condition(condition) ? condition : namespace_expr(condition, s)
end

function namespace_callback(cb::SymbolicDiscreteCallback, s)::SymbolicDiscreteCallback
    return SymbolicDiscreteCallback(
        namespace_conditions(conditions(cb), s),
        namespace_affects(affects(cb), s),
        initialize = namespace_affects(initialize_affects(cb), s),
        finalize = namespace_affects(finalize_affects(cb), s), reinitializealg = cb.reinitializealg
    )
end

function Base.hash(cb::AbstractCallback, s::UInt)
    s = conditions(cb) isa AbstractVector ? foldr(hash, conditions(cb), init = s) :
        hash(conditions(cb), s)
    s = hash(affects(cb), s)
    !is_discrete(cb) && (s = hash(affect_negs(cb), s))
    s = hash(initialize_affects(cb), s)
    s = hash(finalize_affects(cb), s)
    !is_discrete(cb) && (s = hash(cb.rootfind, s))
    s = hash(cb.reinitializealg, s)
    !is_discrete(cb) && (s = hash(cb.zero_crossing_id, s))
    return s
end

###########################
######### Helpers #########
###########################

conditions(cb::AbstractCallback) = cb.conditions
function conditions(cbs::Vector{<:AbstractCallback})
    return reduce(vcat, conditions(cb) for cb in cbs; init = [])
end
function conditions(cbs::Vector{SymbolicContinuousCallback})
    return mapreduce(conditions, vcat, cbs; init = Equation[])
end
equations(cb::AbstractCallback) = conditions(cb)
equations(cb::Vector{<:AbstractCallback}) = conditions(cb)

affects(cb::AbstractCallback) = cb.affect
function affects(cbs::Vector{<:AbstractCallback})
    return reduce(vcat, affects(cb) for cb in cbs; init = [])
end

affect_negs(cb::SymbolicContinuousCallback) = cb.affect_neg
function affect_negs(cbs::Vector{SymbolicContinuousCallback})
    return reduce(vcat, affect_negs(cb) for cb in cbs; init = [])
end

initialize_affects(cb::AbstractCallback) = cb.initialize
function initialize_affects(cbs::Vector{<:AbstractCallback})
    return reduce(initialize_affects, vcat, cbs; init = [])
end

finalize_affects(cb::AbstractCallback) = cb.finalize
function finalize_affects(cbs::Vector{<:AbstractCallback})
    return reduce(finalize_affects, vcat, cbs; init = [])
end

function Base.:(==)(e1::AbstractCallback, e2::AbstractCallback)
    is_discrete(e1) === is_discrete(e2) || return false
    isequal(e1.conditions, e2.conditions) && isequal(e1.affect, e2.affect) || return false
    isequal(e1.initialize, e2.initialize) || return false
    isequal(e1.finalize, e2.finalize) || return false
    isequal(e1.reinitializealg, e2.reinitializealg) || return false
    if !is_discrete(e1)
        isequal(e1.affect_neg, e2.affect_neg) || return false
        isequal(e1.rootfind, e2.rootfind) || return false
        isequal(e1.zero_crossing_id, e2.zero_crossing_id) || return false
    end
    return true
end

Base.isempty(cb::AbstractCallback) = isempty(cb.conditions)

####################################
####### Compilation functions ######
####################################

struct CompiledCondition{IsDiscrete, F}
    f::F
end

function CompiledCondition{ID}(f::F) where {ID, F}
    return CompiledCondition{ID, F}(f)
end

function (cc::CompiledCondition)(out, u, t, integ)
    return cc.f(out, u, parameter_values(integ), t)
end

function (cc::CompiledCondition{false})(u, t, integ)
    return if DiffEqBase.isinplace(SciMLBase.get_sol(integ).prob)
        tmp, = DiffEqBase.get_tmp_cache(integ)
        cc.f(tmp, u, parameter_values(integ), t)
        tmp[1]
    else
        res = cc.f(u, parameter_values(integ), t)
        res isa AbstractArray ? only(res) : res
    end
end

function (cc::CompiledCondition{true})(u, t, integ)
    return cc.f(u, parameter_values(integ), t)
end

####################################
#### Callable structs for affects ##
####################################

"""
    ExplicitAffect{DVS, PS, UF, PF}

Callable struct representing a compiled explicit affect (one with no algebraic equations).
Invokes `u_up!` to update state variables and `p_up!` to update discrete parameters, then
optionally resets aggregated jumps. Created by [`compile_explicit_affect`](@ref).

# Fields
- `dvs_to_update`: symbolic unknowns modified by this affect (emptiness is checked at call time)
- `ps_to_update`: symbolic discrete parameters modified by this affect
- `reset_jumps`: if `true`, call `reset_aggregated_jumps!` after the update
- `u_up!`: compiled in-place function that writes updated state into the integrator
- `p_up!`: compiled in-place function that writes updated parameters into the integrator
"""
struct ExplicitAffect{DVS, PS, UF, PF}
    dvs_to_update::DVS
    ps_to_update::PS
    reset_jumps::Bool
    u_up!::UF
    p_up!::PF
end

function (ea::ExplicitAffect)(integ)
    isempty(ea.dvs_to_update) || ea.u_up!(integ)
    isempty(ea.ps_to_update) || ea.p_up!(integ)
    return ea.reset_jumps && reset_aggregated_jumps!(integ)
end

"""
    ImplicitAffect{DVS, PS, AFFSYS, AFF, UG, AG, AUS, APS, US, PST, UGT, PG, PROB}

Callable struct representing a compiled implicit affect (one whose equations require solving
an `ImplicitDiscreteProblem` at each callback invocation). Created by
[`compile_implicit_affect`](@ref).

The `affprob` field is a plain (non-`Ref`) immutable field of type `PROB`. The in-place
setter functions `affu_setter!` and `affp_setter!` mutate the problem's internal mutable
arrays directly; `remake` is then called to produce a transient local copy with the current
`tspan` for the `init` call, without writing back to the struct.

# Fields
- `dvs_to_update`: unknowns of the parent system written back after solving
- `ps_to_update`: discrete parameters of the parent system written back after solving
- `affsys`: the compiled affect `System` (an `ImplicitDiscreteSystem`)
- `aff`: the `AffectSystem` descriptor (used for error reporting)
- `reset_jumps`: if `true`, call `reset_aggregated_jumps!` after the update
- `affu_getter`: reads current parent-system unknowns into the affect problem's `u0`
- `affp_getter`: reads current parent-system parameters into the affect problem's `p`
- `affu_setter!`: sets the affect problem's unknowns in-place
- `affp_setter!`: sets the affect problem's parameters in-place
- `u_setter!`: writes solved unknowns back into the parent integrator
- `p_setter!`: writes solved parameters back into the parent integrator
- `u_getter`: reads solved unknowns from the affect solution
- `p_getter`: reads solved parameters from the affect solution
- `affprob`: the pre-built `ImplicitDiscreteProblem` (mutated in-place each call)
"""
struct ImplicitAffect{DVS, PS, AFFSYS, AFF, UG, AG, AUS, APS, US, PST, UGT, PG, PROB}
    dvs_to_update::DVS
    ps_to_update::PS
    affsys::AFFSYS
    aff::AFF
    reset_jumps::Bool
    affu_getter::UG
    affp_getter::AG
    affu_setter!::AUS
    affp_setter!::APS
    u_setter!::US
    p_setter!::PST
    u_getter::UGT
    p_getter::PG
    affprob::PROB
end

"""
    affect_tolerance(integ, name::Symbol)

The `abstol` or `reltol` an implicit affect's nonlinear solve should be run at, read off the
integrator that triggered the callback.

The affect equations are the parent system's algebraic and observed equations, so their
residuals floor at the same roundoff level the ODE solver already lives with; holding the
affect solve to a tighter tolerance than the integration itself makes a solvable callback
report as unsolvable.

Not every integrator has tolerances at all: `JumpProcesses`' `SSAIntegrator` stores `opts` as
`(callback = ...,)`, so the field is simply absent and the nonlinear solver's default is used.

Two values need translating before the nonlinear solver can be given them:

  - `false` is what `OrdinaryDiffEqCore` stores for a tolerance that was not supplied under a
    discrete problem (`OrdinaryDiffEqCore/src/solve.jl:377-378` and `:389-390` as of 4.16.0). It
    is not a tolerance, but `Bool <: Number`, so forwarding it reaches
    `NonlinearSolveBase.get_tolerance` as a *zero* tolerance, which no solve can meet. `nothing`
    keeps the nonlinear solver's own default instead. (`IDSolve` maps `false` back to the default
    as well, so this is the outer of two guards.)
  - A per-component tolerance array is not something the nonlinear solve can take: it compares a
    scalar norm against the tolerance
    (`NonlinearSolveBase/src/termination_conditions.jl:246-248`), and the array is sized for the
    parent system's unknowns rather than the affect's. `minimum` is a deliberate choice of
    reduction - the tightest component, so the affect is never solved looser than any part of the
    integration.
"""
function affect_tolerance(integ, name::Symbol)
    opts = integ.opts
    hasproperty(opts, name) || return nothing
    tol = getproperty(opts, name)
    tol isa Bool && return nothing
    tol isa AbstractArray && return isempty(tol) ? nothing : minimum(tol)
    return tol
end

function (ia::ImplicitAffect)(integ)
    ia.affu_setter!(ia.affprob, ia.affu_getter(integ))
    ia.affp_setter!(ia.affprob, ia.affp_getter(integ))
    # remake only updates tspan; result is a transient local, not stored back to struct
    affprob = remake(ia.affprob, tspan = (integ.t, integ.t))
    affsol = init(
        affprob, IDSolve(); abstol = affect_tolerance(integ, :abstol),
        reltol = affect_tolerance(integ, :reltol)
    )
    (check_error(affsol) === ReturnCode.InitialFailure) &&
        throw(UnsolvableCallbackError(all_equations(ia.aff)))
    ia.u_setter!(integ, ia.u_getter(affsol))
    ia.p_setter!(integ, ia.p_getter(affsol))
    return ia.reset_jumps && reset_aggregated_jumps!(integ)
end

"""
    EMPTY_AFFECT(integ, args...)

Sentinel affect that does nothing. Used as the default `affect` / `affect_neg` when a
callback specifies no affect, rather than passing `nothing` to SciMLBase (so continuous
rootfinding still stops at the event). Clears `derivative_discontinuity` so DiffEqBase
skips the post-affect re-initialization and trailing duplicate save; the root-time
re-evaluation from `change_t_via_interpolation!` still runs.
"""
function EMPTY_AFFECT(integ, args...)
    SciMLBase.derivative_discontinuity!(integ, false)
    return nothing
end

@static if pkgversion(SciMLBase) < v"3"
    """
        VectorAffect{E2A, AFFS}

    Callable struct for a `VectorContinuousCallback`. Routes an
    integrator call to the appropriate per-equation affect based on the equation index `idx`.
    Created inside [`generate_callback`](@ref) for vectors of `SymbolicContinuousCallback`s.
    Skips `nothing` affects.

    # Fields
    - `eq2affect`: maps condition equation index → affect index
    - `affects`: vector of compiled affect callables (entries may be `nothing`)
    """
    struct VectorAffect{E2A, AFFS}
        eq2affect::E2A
        affects::AFFS
    end

    function (va::VectorAffect)(integ, idx)
        f = va.affects[va.eq2affect[idx]]
        f === nothing && return
        return f(integ)
    end

else
    """
        $TYPEDEF

    Callable struct for a `VectorContinuousCallback`. Routes an
    integrator call to the appropriate per-equation affect based on the equation index `idx`.
    Created inside [`generate_callback`](@ref) for vectors of `SymbolicContinuousCallback`s.
    Skips `nothing` / [`EMPTY_AFFECT`](@ref) affects.

    # Fields
    - `eq2affect`: maps condition equation index → affect index
    - `affects`: vector of compiled positive-edge affect callables (entries may be `nothing`)
    - `affect_negs`: vector of compiled negative-edge affect callables (entries may be `nothing`)
    """
    struct VectorAffect{E2A, AFFS, NAFFS}
        eq2affect::E2A
        affects::AFFS
        affect_negs::NAFFS
    end

    function (va::VectorAffect)(integ, evts)
        applied = false
        for (i, evt) in enumerate(evts)
            if evt == 1
                f = va.affects[va.eq2affect[i]]
                (f === nothing || f === EMPTY_AFFECT) && continue
                f(integ)
                applied = true
            elseif evt == -1
                f = va.affect_negs[va.eq2affect[i]]
                (f === nothing || f === EMPTY_AFFECT) && continue
                f(integ)
                applied = true
            end
        end
        # DiffEqBase assumes a non-`nothing` VectorContinuousCallback affect modifies
        # the integrator. Clear the flag when every triggered edge had no real affect so
        # the post-affect re-init / trailing save are skipped (root-time re-eval remains).
        applied || SciMLBase.derivative_discontinuity!(integ, false)
        return
    end
end

"""
    VectorOptionalAffect{FUNS}

Callable struct for the `initialize` or `finalize` slot of a `VectorContinuousCallback`.
Iterates over a heterogeneous vector of optional compiled affect callables, skipping
`nothing` entries. The four-argument signature `(cb, u, t, integ)` matches the SciMLBase
initialize/finalize protocol. Created by [`wrap_vector_optional_affect`](@ref).

# Fields
- `funs`: vector of compiled affect callables or `nothing`, one per callback in the group
"""
struct VectorOptionalAffect{FUNS}
    funs::FUNS
end

function (voa::VectorOptionalAffect)(cb, u, t, integ)
    for func in voa.funs
        func === nothing || func(integ)
    end
    return
end

"""
    InitFinalizeWrapper{F}

Callable struct that adapts a compiled single-integrator affect `f(integrator)` to the
four-argument `(cb, u, t, integrator)` protocol expected by SciMLBase's `initialize` and
`finalize` callback fields. Used in [`generate_callback`](@ref) for single callbacks whose
`initialize` or `finalize` field is non-`nothing`.

# Fields
- `f`: the inner compiled affect callable with signature `f(integrator)`
"""
struct InitFinalizeWrapper{F}
    f::F
end

(ifw::InitFinalizeWrapper)(c, u, t, integ) = ifw.f(integ)

"""
    compile_condition(cb::AbstractCallback, sys, dvs, ps; expression, kwargs...)

Returns a function `condition(u,t,integrator)`, condition(out,u,t,integrator)` returning the `condition(cb)`.
"""
Base.@nospecializeinfer function compile_condition(
        @nospecialize(cbs::Union{AbstractCallback, Vector{<:AbstractCallback}}),
        sys, @nospecialize(dvs), @nospecialize(ps), opts::GeneratedFunctionOptions
    )
    (; eval_expression, eval_module) = opts
    u = map(value, dvs)
    p = map.(value, reorder_parameters(sys, ps))
    t = get_iv(sys)
    condit = conditions(cbs)

    if !is_discrete(cbs)
        condit = reduce(vcat, flatten_equations(Vector{Equation}(condit)))
        condit = condit isa AbstractVector ? [c.lhs - c.rhs for c in condit] :
            [condit.lhs - condit.rhs]
    end

    fs = build_function_wrapper(
        sys, condit, [Any[u]; p; Any[t]], BuildFunctionWrapperOptions(;
            u_arg = 1,
            codegen_function_options = opts.codegen
        )
    )
    fs = GeneratedFunctionWrapper{(2, 3, is_split(sys))}(
        Val{false}, fs...; eval_expression, eval_module
    )
    return CompiledCondition{is_discrete(cbs)}(fs)
end

is_discrete(cb::AbstractCallback) = cb isa SymbolicDiscreteCallback
is_discrete(cb::Vector{<:AbstractCallback}) = eltype(cb) isa SymbolicDiscreteCallback

"""
    generate_continuous_callbacks(sys, dvs, ps; kwargs...)

Compile all continuous events of `sys` into SciMLBase callbacks. Groups the
`SymbolicContinuousCallback`s by their `(rootfind, reinitializealg, initialize_save_discretes)`
tuple and generates one `VectorContinuousCallback` (or `ContinuousCallback`) per group.

Returns a single callback, a `CallbackSet`, or `nothing` if the system has no continuous events.
"""
function generate_continuous_callbacks(
        sys::AbstractSystem, dvs = unknowns(sys),
        ps = parameters(sys; initial_parameters = true); kwargs...
    )
    cbs = continuous_events(sys)
    isempty(cbs) && return nothing
    cb_classes = Dict{
        Tuple{SciMLBase.RootfindOpt, SciMLBase.DAEInitializationAlgorithm, Bool},
        Vector{SymbolicContinuousCallback},
    }()

    # Sort the callbacks by their rootfinding method
    for cb in cbs
        _cbs = get!(
            () -> SymbolicContinuousCallback[],
            cb_classes, (cb.rootfind, cb.reinitializealg, cb.initialize_save_discretes)
        )
        push!(_cbs, cb)
    end
    sort!(OrderedDict(cb_classes), by = cb -> cb[1])
    # Use explicit loop to avoid Generator type inference overhead
    compiled_callbacks = Vector{Any}(undef, length(cb_classes))
    for (i, ((rf, reinit), cb)) in enumerate(cb_classes)
        compiled_callbacks[i] = generate_callback(cb, sys; kwargs...)
    end
    if length(compiled_callbacks) == 1
        return only(compiled_callbacks)
    else
        return CallbackSet(compiled_callbacks...)
    end
end

"""
    generate_discrete_callbacks(sys, dvs, ps; tspan, kwargs...)

Compile all discrete events of `sys` into a `Vector` of SciMLBase callbacks. Each
`SymbolicDiscreteCallback` becomes a `DiscreteCallback`, `PeriodicCallback`, or
`PresetTimeCallback` depending on its condition type.

Returns a non-empty `Vector`, or `nothing` if the system has no discrete events.
"""
function generate_discrete_callbacks(
        sys::AbstractSystem, dvs = unknowns(sys),
        ps = parameters(sys; initial_parameters = true); kwargs...
    )
    dbs = discrete_events(sys)
    isempty(dbs) && return nothing
    # Use explicit loop to avoid Generator type inference overhead
    result = Vector{Any}(undef, length(dbs))
    for (i, db) in enumerate(dbs)
        result[i] = generate_callback(db, sys; kwargs...)
    end
    return result
end

"""
    generate_callback(cbs::Vector{SymbolicContinuousCallback}, sys; kwargs...)

Generate a `VectorContinuousCallback` (or a single `ContinuousCallback` if there is only
one equation) from a homogeneous group of `SymbolicContinuousCallback`s that share a
rootfinding class. Delegates to the single-callback overload when `sum(num_eqs) == 1`.

Affect routing (from condition equation index to per-callback affect) is encoded in
the [`VectorAffect`](@ref) callable structs.
Initialize/finalize are wrapped in [`VectorOptionalAffect`](@ref) via
[`wrap_vector_optional_affect`](@ref).
"""
function generate_callback(
        cbs::Vector{SymbolicContinuousCallback}, sys; affect_transform = nothing, kwargs...
    )
    eqs = map(cb -> flatten_equations(equations(cb)), cbs)
    num_eqs = length.(eqs)
    (isempty(eqs) || sum(num_eqs) == 0) && return nothing
    if sum(num_eqs) == 1
        cb_ind = findfirst(>(0), num_eqs)
        return generate_callback(cbs[cb_ind], sys; affect_transform, kwargs...)
    end

    if is_split(sys)
        ic = get_index_cache(sys)
    else
        ic = nothing
    end
    trigger = compile_condition(
        cbs, sys, unknowns(sys), parameters(sys; initial_parameters = true); kwargs...
    )
    compiled = compile_vector_callback_affects(cbs, sys, ic; affect_transform, kwargs...)

    # Build eq→affect index map: condition equation i maps to the affect for the callback
    # that owns it (a callback with k equations contributes k entries to this map).
    eq2affect = reduce(vcat, [fill(i, num_eqs[i]) for i in eachindex(compiled.affects)])
    eqs = reduce(vcat, eqs)

    @static if pkgversion(SciMLBase) < v"3"
        affect = VectorAffect(eq2affect, compiled.affects)
        affect_neg = VectorAffect(eq2affect, compiled.affect_negs)
        initialize = wrap_vector_optional_affect(compiled.inits, SciMLBase.INITIALIZE_DEFAULT)
        finalize = wrap_vector_optional_affect(compiled.finals, SciMLBase.FINALIZE_DEFAULT)

        return VectorContinuousCallback(
            trigger, affect, affect_neg, length(eqs); initialize, finalize,
            rootfind = cbs[1].rootfind, initializealg = cbs[1].reinitializealg,
            saved_clock_partitions = compiled.saved_clock_partitions,
            initialize_save_discretes = cbs[1].initialize_save_discretes
        )
    else
        affect = VectorAffect(eq2affect, compiled.affects, compiled.affect_negs)
        initialize = wrap_vector_optional_affect(compiled.inits, SciMLBase.INITIALIZE_DEFAULT)
        finalize = wrap_vector_optional_affect(compiled.finals, SciMLBase.FINALIZE_DEFAULT)

        return VectorContinuousCallback(
            trigger, affect, length(eqs); initialize, finalize,
            rootfind = cbs[1].rootfind, initializealg = cbs[1].reinitializealg,
            saved_clock_partitions = compiled.saved_clock_partitions,
            initialize_save_discretes = cbs[1].initialize_save_discretes
        )
    end
end

"""
    compile_vector_callback_affects(cbs, sys, ic; kwargs...)

Compile the affect, affect_neg, initialize, and finalize callables for each callback in a
homogeneous group of `SymbolicContinuousCallback`s, and collect clock-partition save indices.

Returns a `NamedTuple` with fields:
- `affects`: compiled positive-edge affect callables
- `affect_negs`: compiled negative-edge affect callables (may contain `nothing`)
- `inits`: compiled initialize callables (may contain `nothing`)
- `finals`: compiled finalize callables (may contain `nothing`)
- `saved_clock_partitions`: `Vector{Vector{Int}}` of clock partition indices (empty for non-split systems)

# Arguments
- `cbs`: the `Vector{SymbolicContinuousCallback}` being compiled
- `sys`: the parent system providing compilation context
- `ic`: the index cache if `is_split(sys)`, else `nothing`
"""
function compile_vector_callback_affects(cbs, sys, ic; kwargs...)
    affects = []
    affect_negs = []
    inits = []
    finals = []
    saved_clock_partitions = Vector{Int}[]
    for cb in cbs
        affect, affect_neg = compile_affect_pair(cb, sys; kwargs...)
        push!(affects, affect)
        push!(affect_negs, affect_neg)
        push!(
            inits,
            compile_affect(cb.initialize, cb, sys; default = nothing, role = :initialize, kwargs...)
        )
        push!(
            finals,
            compile_affect(cb.finalize, cb, sys; default = nothing, role = :finalize, kwargs...)
        )
        if ic !== nothing
            save_idxs = get(ic.callback_to_clocks, cb, Int[])
            for _ in flatten_equations(equations(cb))
                push!(saved_clock_partitions, save_idxs)
            end
        end
    end
    return (; affects, affect_negs, inits, finals, saved_clock_partitions)
end

"""
    generate_callback(cb::AbstractCallback, sys; tspan, kwargs...)

Generate a concrete SciMLBase callback from a single `SymbolicContinuousCallback` or
`SymbolicDiscreteCallback`. Dispatches on the condition type and discreteness:

- Timed + vector condition → `PresetTimeCallback`
- Timed + `SciMLBase.TimeDomain` condition → `PeriodicCallback`
- Timed + scalar → `PeriodicCallback`
- Untimed + discrete → `DiscreteCallback`
- Untimed + continuous → `ContinuousCallback`

Non-trivial `initialize`/`finalize` affects are wrapped in [`InitFinalizeWrapper`](@ref)
to adapt the `f(integrator)` signature to the `(cb, u, t, integrator)` SciMLBase protocol.

# Arguments
- `cb`: the symbolic callback descriptor
- `sys`: the parent system providing compilation context
- `tspan`: required for `PeriodicCallback` phase computation; may be `nothing` otherwise
"""
function generate_callback(
        cb, sys; tspan = nothing, affect_transform = nothing, kwargs...
    )
    is_timed = is_timed_condition(conditions(cb))
    dvs = unknowns(sys)
    ps = parameters(sys; initial_parameters = true)

    trigger = is_timed ? conditions(cb) : compile_condition(cb, sys, dvs, ps; kwargs...)
    if is_discrete(cb)
        affect = compile_affect(
            cb.affect, cb, sys; default = EMPTY_AFFECT, affect_transform, role = :affect,
            kwargs...
        )
        affect_neg = nothing
    else
        affect, affect_neg = compile_affect_pair(cb, sys; affect_transform, kwargs...)
    end
    init = compile_affect(
        cb.initialize, cb, sys; default = SciMLBase.INITIALIZE_DEFAULT, affect_transform,
        role = :initialize, kwargs...
    )
    final = compile_affect(
        cb.finalize, cb, sys; default = SciMLBase.FINALIZE_DEFAULT, affect_transform,
        role = :finalize, kwargs...
    )

    initialize = isnothing(cb.initialize) ? init : InitFinalizeWrapper(init)
    finalize = isnothing(cb.finalize) ? final : InitFinalizeWrapper(final)

    saved_clock_partitions = if is_split(sys)
        get(get_index_cache(sys).callback_to_clocks, cb, ())
    else
        ()
    end
    if is_discrete(cb)
        if is_timed && conditions(cb) isa AbstractVector
            return PresetTimeCallback(
                trigger, affect; initialize,
                finalize, initializealg = cb.reinitializealg, saved_clock_partitions,
                initialize_save_discretes = cb.initialize_save_discretes
            )
        elseif is_timed && trigger isa SciMLBase.TimeDomain
            # The clock ticks at `tspan[1] + phase + k * dt` for integers `k ≥ 0`, as
            # `PeriodicCallback` schedules the ticks, so it ticks at the initial time
            # exactly when the phase is zero.
            trigger_at_init = iszero(trigger.phase)
            return PeriodicCallback(
                affect, trigger.dt; phase = trigger.phase, initial_affect = trigger_at_init,
                initialize, finalize,
                initializealg = cb.reinitializealg, saved_clock_partitions,
                initialize_save_discretes = trigger_at_init
            )
        elseif is_timed
            return PeriodicCallback(
                affect, trigger; initialize, finalize, initializealg = cb.reinitializealg,
                saved_clock_partitions, initialize_save_discretes = cb.initialize_save_discretes
            )
        else
            return DiscreteCallback(
                trigger, affect; initialize,
                finalize, initializealg = cb.reinitializealg, saved_clock_partitions,
                initialize_save_discretes = cb.initialize_save_discretes
            )
        end
    else
        return ContinuousCallback(
            trigger, affect, affect_neg; initialize, finalize,
            rootfind = cb.rootfind, initializealg = cb.reinitializealg, saved_clock_partitions,
            initialize_save_discretes = cb.initialize_save_discretes
        )
    end
end

"""
    compile_affect(aff, cb, sys; default, kwargs...)

Compile a single symbolic affect into a callable with signature `affect!(integrator)`.
Dispatches on the affect type:
- `nothing` → returns `default`
- `AffectSystem` → delegates to [`compile_equational_affect`](@ref)
- `ImperativeAffect` → delegates to [`compile_functional_affect`](@ref)
"""
function _preserve_prepared_affect(compiled, transformed, role::Symbol)
    if role in (:affect, :affect_neg) && transformed !== compiled &&
            compiled isa FunctionalAffect{<:PreparedAffect}
        prepared = compiled.user_affect
        return PreparedAffect(transformed, prepared.adapt, prepared.after_callbacks, prepared.on_save)
    end
    return transformed
end

function compile_affect(
        aff::Union{Nothing, Affect}, cb::AbstractCallback, sys::AbstractSystem;
        default = nothing, affect_transform = nothing, role::Symbol = :affect, kwargs...
    )
    compiled = _compile_affect(aff, cb, sys; default, kwargs...)
    transformed = transform_affect(compiled, aff, cb, sys, affect_transform, role)
    return _preserve_prepared_affect(compiled, transformed, role)
end

"""
    transform_affect(compiled, aff, cb, sys, affect_transform, role)

Apply the problem's `affect_transform` to `compiled`, the compiled form of the symbolic
affect `aff` of event `cb` in the slot `role`. Returns `compiled` unchanged when there is no
transform, or when the event has no affect in this slot (`aff === nothing`): such a slot
keeps the placeholder the callback uses for it (e.g. [`EMPTY_AFFECT`](@ref)), which
callbacks recognize by identity.
"""
function transform_affect(compiled, aff, cb, sys, affect_transform, role::Symbol)
    (affect_transform === nothing || aff === nothing) && return compiled
    return affect_transform(compiled, cb, sys; role)
end

"""
    compile_affect_pair(cb, sys; affect_transform = nothing, kwargs...)

Compile the rising-edge (`cb.affect`) and falling-edge (`cb.affect_neg`) affects of the
continuous event `cb`, returning `(affect, affect_neg)`. When both are the same object
(the default, `affect_neg = affect`), the affect is compiled once, but `affect_transform`
still runs once per slot, with `role = :affect` and `role = :affect_neg`.
"""
function compile_affect_pair(cb, sys; affect_transform = nothing, kwargs...)
    compiled = _compile_affect(cb.affect, cb, sys; default = EMPTY_AFFECT, kwargs...)
    compiled_neg = cb.affect_neg === cb.affect ? compiled :
        _compile_affect(cb.affect_neg, cb, sys; default = EMPTY_AFFECT, kwargs...)
    transformed = transform_affect(compiled, cb.affect, cb, sys, affect_transform, :affect)
    transformed_neg = transform_affect(
        compiled_neg, cb.affect_neg, cb, sys, affect_transform, :affect_neg
    )
    return (
        _preserve_prepared_affect(compiled, transformed, :affect),
        _preserve_prepared_affect(compiled_neg, transformed_neg, :affect_neg),
    )
end

function _compile_affect(
        aff::Union{Nothing, Affect}, cb::AbstractCallback, sys::AbstractSystem;
        default = nothing, mtk_verbosity::MTKVerbosity = DEFAULT_MTK_VERBOSE, kwargs...
    )
    return if isnothing(aff)
        default
    elseif aff isa AffectSystem
        compile_equational_affect(aff, sys; kwargs...)
    elseif aff isa ImperativeAffect
        compile_functional_affect(aff, sys; mtk_verbosity, kwargs...)
    end
end

"""
    wrap_vector_optional_affect(funs, default)

Create the `initialize` or `finalize` handler for a `VectorContinuousCallback`. If all
entries in `funs` are `nothing`, returns `default` (typically `SciMLBase.INITIALIZE_DEFAULT`
or `SciMLBase.FINALIZE_DEFAULT`). Otherwise returns a [`VectorOptionalAffect`](@ref) that
iterates over `funs` and calls each non-`nothing` entry with the integrator.
"""
function wrap_vector_optional_affect(funs, default)
    all(isnothing, funs) && return default
    return VectorOptionalAffect(funs)
end

# Name of the integrator argument of generated affect functions. A fixed sentinel, not a
# `gensym`: `RuntimeGeneratedFunction` types include the argument names, so a `gensym` gives
# each compiled affect a new type, and every problem built from the same system recompiles
# the solver. Named like `MTKUNKNOWNS_ARG` and `MTKPARAMETERS_ARG`.
const MTKINTEGRATOR_ARG = :___mtkintegrator___

"""
    add_integrator_header(sys, integrator, out) -> (oop_wrap, iip_wrap)

Return a pair of code-wrapping functions for use as `wrap_code` in `build_function_wrapper`.
Each wrapper transforms a generated expression by destructuring `integrator` into
`(:u, :p, :t)` for out-of-place (OOP) or `(out, :u, :p, :t)` for in-place (IIP), so the
resulting affect function is directly callable with an integrator rather than explicit
`(u, p, t)` arguments.
"""
function add_integrator_header(
        sys::AbstractSystem, integrator = MTKINTEGRATOR_ARG, out = :u
    )
    return expr -> Func(
            [DestructuredArgs(expr.args, integrator, inds = [:u, :p, :t])], [],
            expr.body
        ),
        expr -> Func(
            [DestructuredArgs(expr.args, integrator, inds = [out, :u, :p, :t])], [],
            expr.body
        )
end

"""
    default_operating_point(affsys::AffectSystem) -> AnyDict

Construct a default initial operating point for the `ImplicitDiscreteProblem` associated
with `affsys`. All unknowns are initialized to `0.0`; scalar numeric parameters to `false`;
fixed-size array parameters to `zeros(size(p))`. Used as the fallback when no `op` keyword
is passed to [`compile_equational_affect`](@ref).
"""
function default_operating_point(affsys::AffectSystem)
    sys = system(affsys)

    op = AnyDict(unknowns(sys) .=> 0.0)
    for p in parameters(sys)
        T = symtype(p)
        if T <: Number
            op[p] = false
        elseif T <: Array{<:Real} && symbolic_has_known_size(p)
            op[p] = zeros(size(p))
        end
    end
    return op
end

"""
    compile_equational_affect(aff, sys; reset_jumps, eval_expression, eval_module, op, kwargs...)

Compile an affect defined by a set of equations into a callable with signature
`affect!(integrator)`. Dispatches to [`compile_explicit_affect`](@ref) when the affect
system has no algebraic equations, or to [`compile_implicit_affect`](@ref) otherwise.

- Explicit affects generate in-place update functions via `build_function_wrapper` and
  return an [`ExplicitAffect`](@ref) callable struct.
- Implicit affects construct an `ImplicitDiscreteProblem` and return an
  [`ImplicitAffect`](@ref) callable struct that solves it at each callback invocation.

# Arguments
- `aff`: an `AffectSystem` or `Vector{Equation}` defining the affect
- `sys`: the parent `AbstractSystem`
- `reset_jumps`: if `true`, call `reset_aggregated_jumps!` after each invocation
- `op`: optional initial operating point for the implicit discrete problem
- `eval_expression`, `eval_module`: forwarded to code generation
"""
Base.@nospecializeinfer function compile_equational_affect(
        @nospecialize(aff::Union{AffectSystem, Vector{Equation}}), sys;
        reset_jumps = false, eval_expression = false, eval_module = @__MODULE__,
        @nospecialize(op = nothing), kwargs...
    )
    if aff isa AbstractVector
        aff = make_affect(aff; iv = get_iv(sys), parent_sys = sys)
    end
    if op === nothing
        op = default_operating_point(aff)
    end
    if isempty(equations(system(aff)))
        return compile_explicit_affect(
            aff, sys,
            GeneratedFunctionOptions(;
                eval_expression, eval_module,
                codegen_function_options = Symbolics.CodegenFunctionOptions(; kwargs...)
            );
            reset_jumps
        )
    else
        return compile_implicit_affect(
            aff, sys; reset_jumps, eval_expression, eval_module, op, kwargs...
        )
    end
end

"""
    compile_explicit_affect(aff::AffectSystem, sys; reset_jumps, eval_expression, eval_module, kwargs...)

Compile an explicit (algebraic-equation-free) equational affect into an
[`ExplicitAffect`](@ref) callable struct. Generates in-place update functions for state
variables and discrete parameters via `build_function_wrapper`.

Called from [`compile_equational_affect`](@ref) when `isempty(equations(system(aff)))`.
"""
Base.@nospecializeinfer function compile_explicit_affect(
        @nospecialize(aff::AffectSystem), sys, opts::GeneratedFunctionOptions;
        reset_jumps = false
    )
    (; eval_expression, eval_module) = opts
    affsys = system(aff)
    ps_to_update = discretes(aff)
    dvs_to_update = setdiff(unknowns(aff), getfield.(observed(sys), :lhs))

    _affsys = reverse_all_default_reversible_transformations(affsys)
    aff_ir_info = get_ir_info(affsys)
    aff_ir = get_irstructure(affsys)
    obseqs = Equation[]
    sizehint!(obseqs, length(observed(_affsys)))
    for (i, eq) in enumerate(observed(_affsys))
        push!(obseqs, eq.lhs ~ aff_ir_info.obs_subber(eq.rhs))
    end

    update_eqs = substitute(
        obseqs, Dict([p => unPre(p) for p in parameters(affsys)])
    )
    rhss = map(x -> x.rhs, update_eqs)
    lhss = map(x -> x.lhs, update_eqs)
    update_ps_set = Set(ps_to_update)
    is_p = map(lhss) do lhs
        lhs in update_ps_set ||
            iscall(lhs) && operation(lhs) === getindex &&
            arguments(lhs)[1] in update_ps_set
    end
    is_u = [lhs in Set(dvs_to_update) for lhs in lhss]
    dvs = unknowns(sys)
    ps = parameters(sys)
    t = get_iv(sys)

    u_idxs = indexin((@view lhss[is_u]), dvs)

    wrap_mtkparameters = has_index_cache(sys) && (get_index_cache(sys) !== nothing)
    p_idxs = if wrap_mtkparameters
        [parameter_index(sys, p) for (i, p) in enumerate(lhss) if is_p[i]]
    else
        indexin((@view lhss[is_p]), ps)
    end
    _ps = reorder_parameters(sys, ps)
    integ = MTKINTEGRATOR_ARG

    u_up,
        u_up! = build_function_wrapper(
        sys, (@view rhss[is_u]), [Any[dvs]; _ps; Any[t]],
        BuildFunctionWrapperOptions(;
            u_arg = 1, wrap_mtkparameters,
            codegen_function_options = setproperties(
                opts.codegen, (;
                    wrap_code = add_integrator_header(sys, integ, :u),
                    outputidxs = u_idxs, iip_config = (false, true),
                )
            )
        )
    )
    p_up,
        p_up! = build_function_wrapper(
        sys, (@view rhss[is_p]), [Any[dvs]; _ps; Any[t]],
        BuildFunctionWrapperOptions(;
            u_arg = 1, wrap_mtkparameters,
            codegen_function_options = setproperties(
                opts.codegen, (;
                    wrap_code = add_integrator_header(sys, integ, :p),
                    outputidxs = p_idxs, iip_config = (false, true),
                )
            )
        )
    )

    u_up! = eval_or_rgf(u_up!; eval_expression, eval_module)
    p_up! = eval_or_rgf(p_up!; eval_expression, eval_module)

    return ExplicitAffect(dvs_to_update, ps_to_update, reset_jumps, u_up!, p_up!)
end

"""
    compile_implicit_affect(aff::AffectSystem, sys; reset_jumps, eval_expression, eval_module, op, kwargs...)

Compile an implicit (has algebraic equations) equational affect into an
[`ImplicitAffect`](@ref) callable struct. Constructs an `ImplicitDiscreteProblem` at
compile time; the struct's `affu_setter!` and `affp_setter!` mutate the problem's internal
arrays in-place at each callback invocation, and `remake` is used transiently to update the
`tspan` before calling `init`.

Called from [`compile_equational_affect`](@ref) when `!isempty(equations(system(aff)))`.
"""
Base.@nospecializeinfer function compile_implicit_affect(
        @nospecialize(aff::AffectSystem), sys;
        reset_jumps = false, eval_expression = false, eval_module = @__MODULE__,
        @nospecialize(op = nothing), saveat = nothing, kwargs...
    )
    affsys = system(aff)
    ps_to_update = discretes(aff)
    dvs_to_update = setdiff(unknowns(aff), getfield.(observed(sys), :lhs))

    dvs_to_access = unknowns(affsys)
    ps_to_access = [unPre(p) for p in parameters(affsys)]

    affu_getter = getsym(sys, dvs_to_access)
    affp_getter = getsym(sys, ps_to_access)
    affu_setter! = setsym(affsys, unknowns(affsys))
    affp_setter! = setsym(affsys, parameters(affsys))
    u_setter! = setsym(sys, dvs_to_update)
    p_setter! = setsym(sys, ps_to_update)
    u_getter = getsym(affsys, dvs_to_update)
    p_getter = getsym(affsys, ps_to_update)

    affprob = ImplicitDiscreteProblem(
        affsys, op, (0, 0);
        build_initializeprob = false, check_length = false, eval_expression,
        eval_module, check_compatibility = false, kwargs...
    )

    return ImplicitAffect(
        dvs_to_update, ps_to_update, affsys, aff,
        reset_jumps,
        affu_getter, affp_getter, affu_setter!, affp_setter!,
        u_setter!, p_setter!, u_getter, p_getter,
        affprob
    )
end

struct UnsolvableCallbackError
    eqs::Vector{Equation}
end

function Base.showerror(io::IO, err::UnsolvableCallbackError)
    return println(
        io,
        "The callback defined by the following equations:\n\n$(join(err.eqs, "\n"))\n\nis not solvable. Please check that the algebraic equations and affect equations are correct, and that all parameters intended to be changed are passed in as `discrete_parameters`."
    )
end

"""
    merge_cb(x, y) -> Union{Nothing, AbstractCallback, CallbackSet}

Merge two SciMLBase callbacks into a single `CallbackSet`. Handles `nothing` gracefully:
two `nothing`s return `nothing`; one `nothing` returns the other unchanged; two non-`nothing`
values return `CallbackSet(x, y)`.
"""
merge_cb(::Nothing, ::Nothing) = nothing
merge_cb(::Nothing, x) = merge_cb(x, nothing)
merge_cb(x, ::Nothing) = x
merge_cb(x, y) = CallbackSet(x, y)

struct PreparedCallbacks{C, D, A} <: SciMLBase.DECallback
    callbacks::C
    after_callbacks::D
    adapters::A
end

Base.isempty(::PreparedCallbacks) = false

function SciMLBase.split_callbacks(cs, ds, prepared::PreparedCallbacks, supplied...)
    cs, ds = SciMLBase.split_callbacks(cs, ds, prepared.callbacks)
    for callback in supplied
        callback === nothing && continue
        for adapt in prepared.adapters
            callback = adapt(callback)
        end
        cs, ds = SciMLBase.split_callbacks(cs, ds, callback)
    end
    return SciMLBase.split_callbacks(cs, ds, prepared.after_callbacks...)
end

"""
    is_prepared_affect(f) -> Bool

Return `true` when `f` is a compiled affect carrying `ImperativeAffect(...; prepare)`
metadata (either directly or wrapped in a [`FunctionalAffect`](@ref)). Callback adapters
use this predicate to avoid double-wrapping prepared affects inside mixed callbacks.
"""
is_prepared_affect(f) = false
is_prepared_affect(f::FunctionalAffect) = f.user_affect isa PreparedAffect
is_prepared_affect(f::PreparedAffect) = true

@inline affect_save_hook(::Any) = nothing
@inline affect_save_hook(fa::FunctionalAffect) = affect_save_hook(fa.user_affect)
@inline affect_save_hook(pa::PreparedAffect) = pa.on_save

@inline function _notify_save_hook(cb, integrator, i, finalizing)
    cb isa SciMLBase.DiscreteCallback || return nothing
    hook = affect_save_hook(cb.affect!)
    return hook === nothing ? nothing : hook(integrator, i, finalizing)
end

@inline _notify_save_hooks(::Tuple{}, integrator, i, finalizing) = nothing
@inline function _notify_save_hooks(cbs::Tuple, integrator, i, finalizing)
    _notify_save_hook(first(cbs), integrator, i, finalizing)
    return _notify_save_hooks(Base.tail(cbs), integrator, i, finalizing)
end
function _notify_save_hooks(cbs::AbstractVector, integrator, i, finalizing)
    for cb in cbs
        _notify_save_hook(cb, integrator, i, finalizing)
    end
    return nothing
end

"""
    notify_discrete_save!(sys::AbstractSystem, integrator, i, finalizing)

Notify compiled prepared-affect discrete save hooks registered via the optional
`on_save` return value of `ImperativeAffect(...; prepare)` when a discrete save occurs at
solution index `i`. `i` is the saved index, or `nothing` before callbacks restart with
`erase_sol = false`. `finalizing` is `true` during finalization, including an automatic
endpoint save.
"""
@inline function notify_discrete_save!(sys::AbstractSystem, integrator, i, finalizing)
    isdefined(integrator, :opts) || return nothing
    isdefined(integrator.opts, :callback) || return nothing
    cbs = integrator.opts.callback
    cbs isa SciMLBase.CallbackSet || return nothing
    return _notify_save_hooks(cbs.discrete_callbacks, integrator, i, finalizing)
end

apply_callback_adapters(cb, adapters) = foldl((acc, adapt) -> adapt(acc), adapters; init = cb)

adapt_if_unprepared(cb::Nothing, adapters) = nothing
function adapt_if_unprepared(cb::SciMLBase.DiscreteCallback, adapters)
    return is_prepared_affect(cb.affect!) ? cb : apply_callback_adapters(cb, adapters)
end
_is_prepared_or_empty(f) = f === nothing || f === EMPTY_AFFECT || is_prepared_affect(f)
_has_default_hooks(cb) = cb.initialize === SciMLBase.INITIALIZE_DEFAULT &&
    cb.finalize === SciMLBase.FINALIZE_DEFAULT

function _push_unique_cb!(extras, cb)
    any(x -> x === cb, extras) || push!(extras, cb)
    return nothing
end

function _cb_present(cb_or_set::SciMLBase.CallbackSet, target)
    return any(x -> x === target, cb_or_set.continuous_callbacks) ||
        any(x -> x === target, cb_or_set.discrete_callbacks)
end
_cb_present(cb, target) = cb === target

function adapt_if_unprepared(cb::SciMLBase.ContinuousCallback, adapters)
    (_is_prepared_or_empty(cb.affect!) && _is_prepared_or_empty(cb.affect_neg!) && _has_default_hooks(cb)) && return cb
    return apply_callback_adapters(cb, adapters)
end
function _extract_adapted_discrete_affect(cb::SciMLBase.DiscreteCallback, extras)
    return cb.affect!
end
function _extract_adapted_discrete_affect(cs::SciMLBase.CallbackSet, extras)
    main = nothing
    for cb in cs.discrete_callbacks
        if main === nothing && cb.condition === Returns(false)
            main = cb.affect!
        else
            _push_unique_cb!(extras, cb)
        end
    end
    for cb in cs.continuous_callbacks
        _push_unique_cb!(extras, cb)
    end
    if main === nothing
        main = first(extras).affect!
        popfirst!(extras)
    end
    return main
end

function _adapt_vector_affect_entries(entries, adapters, extras)
    return map(entries) do f
        if _is_prepared_or_empty(f)
            f
        else
            _extract_adapted_discrete_affect(
                apply_callback_adapters(SciMLBase.DiscreteCallback(Returns(false), f), adapters),
                extras
            )
        end
    end
end

function _rebuild_vector_callback(cb::SciMLBase.VectorContinuousCallback, affect!)
    return SciMLBase.VectorContinuousCallback(
        cb.condition, affect!, cb.len;
        initialize = cb.initialize, finalize = cb.finalize,
        cb.idxs, cb.rootfind, cb.interp_points,
        cb.save_positions, cb.dtrelax, cb.abstol, cb.reltol, cb.repeat_nudge,
        cb.initializealg, cb.saved_clock_partitions, cb.maybe_discontinuity,
        cb.initialize_save_discretes
    )
end

function _replace_vector_callback(cb::SciMLBase.VectorContinuousCallback, new_va, orig_cond)
    return _rebuild_vector_callback(cb, new_va)
end
function _replace_vector_callback(cs::SciMLBase.CallbackSet, new_va, orig_cond)
    replaced = false
    new_cont = map(cs.continuous_callbacks) do c
        if !replaced && c isa SciMLBase.VectorContinuousCallback && c.condition === orig_cond
            replaced = true
            _rebuild_vector_callback(c, new_va)
        else
            c
        end
    end
    @assert replaced "Could not locate placeholder VectorContinuousCallback after adaptation."
    return SciMLBase.CallbackSet(new_cont, cs.discrete_callbacks)
end

function _adapt_vector_layer(cb::SciMLBase.VectorContinuousCallback, adapt)
    va = cb.affect!
    if va isa VectorAffect
        if all(_is_prepared_or_empty, va.affects) &&
                all(_is_prepared_or_empty, va.affect_negs) && _has_default_hooks(cb)
            return cb
        end
        extras = Any[]
        one_adapter = (adapt,)
        new_affects = _adapt_vector_affect_entries(va.affects, one_adapter, extras)
        new_affect_negs = map(eachindex(va.affect_negs)) do i
            f = va.affect_negs[i]
            if i <= length(va.affects) && f === va.affects[i]
                new_affects[i]
            elseif _is_prepared_or_empty(f)
                f
            else
                _extract_adapted_discrete_affect(
                    adapt(SciMLBase.DiscreteCallback(Returns(false), f)),
                    extras
                )
            end
        end
        new_va = VectorAffect(va.eq2affect, new_affects, new_affect_negs)
        # Run this adapter on a placeholder affect so initialize/finalize hooks are adapted
        # without wrapping prepared FMU affects inside the VectorAffect.
        adapted_shell = adapt(_rebuild_vector_callback(cb, EMPTY_AFFECT))
        result = _replace_vector_callback(adapted_shell, new_va, cb.condition)
        filter!(x -> !_cb_present(result, x), extras)
        return isempty(extras) ? result : SciMLBase.CallbackSet(result, extras...)
    end
    return (_is_prepared_or_empty(va) && _is_prepared_or_empty(cb.affect_neg!) && _has_default_hooks(cb)) ? cb : adapt(cb)
end

function _adapt_vector_layer(cs::SciMLBase.CallbackSet, adapt)
    one_adapter = (adapt,)
    new_cont = map(cs.continuous_callbacks) do c
        c isa SciMLBase.VectorContinuousCallback ? _adapt_vector_layer(c, adapt) :
            adapt_if_unprepared(c, one_adapter)
    end
    new_disc = map(d -> adapt_if_unprepared(d, one_adapter), cs.discrete_callbacks)
    return SciMLBase.CallbackSet(new_cont..., new_disc...)
end

function adapt_if_unprepared(cb::SciMLBase.VectorContinuousCallback, adapters)
    return foldl(_adapt_vector_layer, adapters; init = cb)
end
function adapt_if_unprepared(cb::SciMLBase.CallbackSet, adapters)
    return SciMLBase.CallbackSet(
        map(c -> adapt_if_unprepared(c, adapters), cb.continuous_callbacks),
        map(c -> adapt_if_unprepared(c, adapters), cb.discrete_callbacks)
    )
end

"""
    process_events(sys; callback, tspan, kwargs...) -> Union{Nothing, AbstractCallback, CallbackSet}

Entry point for callback code generation when building an `ODEProblem` or `SDEProblem`
(called from `process_kwargs` in `problem_utils.jl`). Compiles all continuous and discrete
symbolic events attached to `sys` into concrete SciMLBase callbacks, then merges them with
any user-supplied `callback`.

Returns `nothing` if `sys` has no events and `callback` is `nothing`.

# Arguments
- `sys`: a compiled `AbstractSystem` with attached symbolic events
- `callback`: an optional pre-built SciMLBase callback to merge into the result
- `tspan`: the integration time span; required for `PeriodicCallback` phase computation
- `kwargs...`: forwarded to [`generate_continuous_callbacks`](@ref) and
  [`generate_discrete_callbacks`](@ref)

# See also
[`generate_continuous_callbacks`](@ref), [`generate_discrete_callbacks`](@ref)
"""
function process_events(sys; callback = nothing, tspan = nothing, adapt_solve_callbacks = false, kwargs...)
    contin_cbs = generate_continuous_callbacks(sys; kwargs...)
    discrete_cbs = generate_discrete_callbacks(sys; tspan, kwargs...)
    adapters = ()
    after = ()
    if discrete_cbs !== nothing
        for (i, cb) in enumerate(discrete_cbs)
            affect = cb.affect!
            prepared = affect isa FunctionalAffect ? affect.user_affect : affect
            prepared isa PreparedAffect || continue
            prepared.after_callbacks && (after = (after..., i))
            adapt = prepared.adapt
            adapt === nothing && continue
            callback === nothing || (callback = adapt(callback))
            adapters = (adapters..., adapt)
        end
    end
    if !isempty(adapters)
        contin_cbs === nothing || (contin_cbs = adapt_if_unprepared(contin_cbs, adapters))
        if discrete_cbs !== nothing
            for i in eachindex(discrete_cbs)
                discrete_cbs[i] = adapt_if_unprepared(discrete_cbs[i], adapters)
            end
        end
    end
    cb = merge_cb(contin_cbs, callback)
    if adapt_solve_callbacks && (!isempty(adapters) || !isempty(after))
        deferred = map(i -> discrete_cbs[i], after)
        deleteat!(discrete_cbs, after)
        return PreparedCallbacks(CallbackSet(cb, discrete_cbs...), deferred, adapters)
    end
    return (discrete_cbs === nothing) ? cb : CallbackSet(cb, discrete_cbs...)
end

Base.@nospecializeinfer function _has_symbolic_events(sys)
    return !isempty(continuous_events(sys)) || !isempty(discrete_events(sys))
end

"""
    discrete_events(sys::AbstractSystem)::Vector{SymbolicDiscreteCallback}

Returns a vector of all the `discrete_events` in an abstract system and its component subsystems.
The `SymbolicDiscreteCallback`s in the returned vector are structs with two fields: `condition` and
`affect` which correspond to the first and second elements of a `Pair` used to define an event, i.e.
`condition => affect`.

See also `get_discrete_events`, which only returns the events of the top-level system.
"""
function discrete_events(sys::AbstractSystem)
    cbs = get_discrete_events(sys)
    systems = get_systems(sys)
    cbs = copy(cbs)
    for s in systems
        append!(cbs, map(Base.Fix2(namespace_callback, s), discrete_events(s)))
    end
    return cbs
end

"""
    $(TYPEDSIGNATURES)

Returns whether the system `sys` has the internal field `discrete_events`.

See also [`get_discrete_events`](@ref).
"""
has_discrete_events(sys::AbstractSystem) = isdefined(sys, :discrete_events)
"""
    $(TYPEDSIGNATURES)

Get the internal field `discrete_events` of a system `sys`.
It only includes `discrete_events` local to `sys`; not those of its subsystems,
like `unknowns(sys)`, `parameters(sys)` and `equations(sys)` does.

See also [`has_discrete_events`](@ref).
"""
function get_discrete_events(sys::AbstractSystem)
    has_discrete_events(sys) || return SymbolicDiscreteCallback[]
    return getfield(sys, :discrete_events)
end

"""
    discrete_events_toplevel(sys::AbstractSystem)

Replicates the behaviour of `discrete_events`, but ignores events of subsystems.

Notes:
- Cannot be applied to non-complete systems.
"""
function discrete_events_toplevel(sys::AbstractSystem)
    if has_parent(sys) && (parent = get_parent(sys)) !== nothing
        return discrete_events_toplevel(parent)
    end
    return get_discrete_events(sys)
end

"""
    continuous_events(sys::AbstractSystem)::Vector{SymbolicContinuousCallback}

Returns a vector of all the `continuous_events` in an abstract system and its component subsystems.
The `SymbolicContinuousCallback`s in the returned vector are structs with two fields: `eqs` and
`affect` which correspond to the first and second elements of a `Pair` used to define an event, i.e.
`eqs => affect`.

See also `get_continuous_events`, which only returns the events of the top-level system.
"""
function continuous_events(sys::AbstractSystem)
    cbs = get_continuous_events(sys)
    systems = get_systems(sys)
    cbs = copy(cbs)
    for s in systems
        for _cb in continuous_events(s)
            push!(cbs, @invokelatest namespace_callback(_cb, s))
        end
    end
    return cbs
end

"""
    $(TYPEDSIGNATURES)

Returns whether the system `sys` has the internal field `continuous_events`.

See also [`get_continuous_events`](@ref).
"""
has_continuous_events(sys::AbstractSystem) = isdefined(sys, :continuous_events)
"""
    $(TYPEDSIGNATURES)

Get the internal field `continuous_events` of a system `sys`.
It only includes `continuous_events` local to `sys`; not those of its subsystems,
like `unknowns(sys)`, `parameters(sys)` and `equations(sys)` does.

See also [`has_continuous_events`](@ref).
"""
function get_continuous_events(sys::AbstractSystem)
    has_continuous_events(sys) || return SymbolicContinuousCallback[]
    return getfield(sys, :continuous_events)
end

"""
    continuous_events_toplevel(sys::AbstractSystem)

Replicates the behaviour of `continuous_events`, but ignores events of subsystems.

Notes:
- Cannot be applied to non-complete systems.
"""
function continuous_events_toplevel(sys::AbstractSystem)
    if has_parent(sys) && (parent = get_parent(sys)) !== nothing
        return continuous_events_toplevel(parent)
    end
    return get_continuous_events(sys)
end

"""
Process the symbolic events of a system.
"""
function create_symbolic_events(cont_events, disc_events)
    cont_callbacks = to_cb_vector(cont_events; CB_TYPE = SymbolicContinuousCallback)
    disc_callbacks = to_cb_vector(disc_events; CB_TYPE = SymbolicDiscreteCallback)
    return cont_callbacks, disc_callbacks
end
