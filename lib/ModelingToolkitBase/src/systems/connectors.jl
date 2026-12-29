"""
    $(TYPEDEF)

Struct used to represent a connection equation. A connection equation is an `Equation`
where the LHS is an empty `Connection(nothing)` and the RHS is a `Connection` containing
the connected connectors.

For special types of connections, the LHS `Connection` can contain relevant metadata.
"""
struct Connection
    systems::Any
end

Base.broadcastable(x::Connection) = Ref(x)
Connection() = Connection(nothing)
Base.hash(c::Connection, seed::UInt) = hash(c.systems, (0xc80093537bdc1311 % UInt) ⊻ seed)
Symbolics.hide_lhs(_::Connection) = true

"""
    $(TYPEDSIGNATURES)

Connect multiple connectors created via `@connector`. All connected connectors
must be unique.
"""
function connect(sys1::AbstractSystem, sys2::AbstractSystem, syss::AbstractSystem...)
    _syss = System[]
    push!(_syss, sys1)
    push!(_syss, sys2)
    for sys in syss
        push!(_syss, sys)
    end
    syss = _syss
    sysnames = Symbol[]
    for sys in syss
        push!(sysnames, nameof(sys))
    end
    allunique(sysnames) || error("connect takes distinct systems!")
    return Equation(Connection(), Connection(syss)) # the RHS are connected systems
end

const _debug_mode = Base.JLOptions().check_bounds == 1

function Base.show(io::IO, c::Connection)
    Symbolics.warn_load_latexify()
    print(io, "connect(")
    if c.systems isa AbstractArray || c.systems isa Tuple
        n = length(c.systems)
        for (i, s) in enumerate(c.systems)
            str = join(split(string(Symbol(s)), NAMESPACE_SEPARATOR), '.')
            print(io, str)
            i != n && print(io, ", ")
        end
    end
    return print(io, ")")
end

isconnection(_) = false
isconnection(_::Connection) = true

"""
    $(TYPEDSIGNATURES)

Adds a domain only connection equation, through and across state equations are not generated.
"""
function domain_connect(sys1::AbstractSystem, sys2::AbstractSystem, syss::AbstractSystem...)
    _syss = System[]
    push!(_syss, sys1)
    push!(_syss, sys2)
    for sys in syss
        push!(_syss, sys)
    end
    syss = _syss
    sysnames = Symbol[]
    for sys in syss
        push!(sysnames, nameof(sys))
    end
    allunique(sysnames) || error("connect takes distinct systems!")
    return Equation(Connection(:domain), Connection(syss)) # the RHS are connected systems
end

"""
    $(TYPEDSIGNATURES)

Get the connection type of symbolic variable `s` from the `VariableConnectType` metadata.
Defaults to `Equality` if not present.
"""
function get_connection_type(s::SymbolicT)
    return safe_getmetadata(VariableConnectType, s, Equality)::DataType
end

"""
    $(TYPEDSIGNATURES)

Mark a system constructor function as building a connector. For example,

```julia
@connector function ElectricalPin(; name, v = nothing, i = nothing)
    @variables begin
        v(t) = v, [description = "Potential at the pin [V]"]
        i(t) = i, [connect = Flow, description = "Current flowing into the pin [A]"]
    end
    return System(Equation[], t, [v, i], []; name)
end
```

Since connectors only declare variables, if `SciCompDSL.jl` is loaded the equivalent
shorthand syntax can also be used:

```julia
@connector Pin begin
    v(t), [description = "Potential at the pin [V]"]
    i(t), [connect = Flow, description = "Current flowing into the pin [A]"]
end
```

ModelingToolkitBase systems are either components or connectors. Components define dynamics of
the model. Connectors are used to connect components together. See the
[Model building reference](@ref model_building_api) section of the documentation for more
information.

See also: [`@component`](@ref).
"""
macro connector(expr)
    return esc(component_post_processing(__source__, expr, true))
end

function __mtkmodel_connector(_...)
    error("To use this `@connector` syntax, please import `SciCompDSL.jl`.")
end

macro connector(name, body)
    return esc(__mtkmodel_connector(__module__, name, body))
end

abstract type AbstractConnectorType end
struct StreamConnector <: AbstractConnectorType end
struct RegularConnector <: AbstractConnectorType end
struct DomainConnector <: AbstractConnectorType end

"""
    $(TYPEDSIGNATURES)

Return an `AbstractConnectorType` denoting the type of connector that `sys` is.
Domain connectors have a single `Flow` unknown. Stream connectors have a single
`Flow` variable and multiple `Stream` variables. Any other type of connector is
a "regular" connector.
"""
function connector_type(sys::AbstractSystem)
    n_stream, n_flow, _ = connector_variable_counts(sys)
    (n_stream > 0 && n_flow > 1) &&
        error("There are multiple flow variables in the stream connector $(nameof(sys))!")
    if n_flow == 1 && length(get_unknowns(sys)) == 1
        return DomainConnector()
    end
    return n_stream > 0 ? StreamConnector() : RegularConnector()
end

# The numbers of stream, flow, and regular (not input, output, stream, or flow) unknowns
# of the connector `sys`.
function connector_variable_counts(sys::AbstractSystem)
    n_stream = 0
    n_flow = 0
    n_regular = 0
    for s in get_unknowns(sys)
        vtype = get_connection_type(s)
        if vtype === Stream
            isarray(s) && error(lazy"Array stream variables are not supported. Got $s.")
            n_stream += 1
        elseif vtype === Flow
            n_flow += 1
        elseif !(isinput(s) || isoutput(s))
            n_regular += 1
        end
    end
    return n_stream, n_flow, n_regular
end

"""
    $(TYPEDSIGNATURES)

Emit the `unbalanced_connector` diagnostic for each connector in the hierarchy of `sys`
that has a different number of flow and regular variables. `mtkcompile` calls this with
its `verbose`, so the diagnostic shows once for each unbalanced connector type. A
connector whose own stored verbosity (see `System(...; verbose)`) silences the toggle is
skipped.
"""
function warn_unbalanced_connectors(sys::AbstractSystem, verbose::MTKVerbosity)
    _toggle_enabled(verbose, :unbalanced_connector) || return nothing
    seen = Set{Union{GlobalRef, Symbol}}()
    stack = AbstractSystem[sys]
    while !isempty(stack)
        s = pop!(stack)
        append!(stack, get_systems(s))
        isconnector(s) || continue
        get_connector_type(s) isa DomainConnector && continue
        isframe(s) && continue
        # connectors from the same `@connector` function have the same `gui_metadata`
        gui = get_gui_metadata(s)
        key = gui === nothing ? nameof(s) : gui.type
        key in seen && continue
        # the author of a connector can silence it with `System(...; verbose)`
        _toggle_enabled(_system_verbosity(s), :unbalanced_connector) || continue
        _, n_flow, n_regular = connector_variable_counts(s)
        n_flow == n_regular && continue
        # record the type only when it emits, so a balanced instance of the same
        # connector type does not hide an unbalanced one
        push!(seen, key)
        @SciMLMessage(verbose, :unbalanced_connector) do
            "Connector $key contains $n_flow flow variables, yet $n_regular regular " *
                "(non-flow, non-stream, non-input, non-output) variables. " *
                "This could lead to imbalanced model that are difficult to debug. " *
                "Consider marking some of the regular variables as input/output variables."
        end
    end
    return nothing
end

is_domain_connector(s) = isconnector(s) && get_connector_type(s) === DomainConnector()

get_systems(c::Connection) = c.systems

"""
    $(TYPEDSIGNATURES)

`instream` is used when modeling stream connections. It is only allowed to be used on
`Stream` variables.

Refer to the [Connection semantics](@ref connect_semantics) section of the docs for more
information.
"""
function instream(a::SymbolicT)
    return BSImpl.Term{VartypeT}(instream, SArgsT((unwrap(a),)); type = symtype(a), shape = SU.shape(a))
end
instream(a::Num) = Num(instream(unwrap(a)))
instream(a::Symbolics.Arr{T, N}) where {T, N} = Symbolics.Arr{T, N}(instream(unwrap(a)))
SymbolicUtils.promote_symtype(::typeof(instream), ::Type{T}) where {T} = T
SymbolicUtils.promote_shape(::typeof(instream), @nospecialize(sh::SU.ShapeT)) = sh

isconnector(s::AbstractSystem) = has_connector_type(s) && get_connector_type(s) !== nothing

is_causal_variable_connection(c) = false
function is_causal_variable_connection(c::Connection)
    return get_systems(c) isa Vector{SymbolicT}
end

const ConnectableSymbolicT = Union{BasicSymbolic, Num, Symbolics.Arr}

function NonCausalVariableError(vars)
    names = join(map(var -> "  " * string(var), vars), "\n")
    return ArgumentError(
        """
        Only causal variables can be used in a `connect` statement. Each variable must be \
        either an input or an output. Mark a variable as input using the `[input = true]` \
        variable metadata or as an output using the `[output = true]` variable metadata.

        The following variables were found to be non-causal:
        $names
        """
    )
end

"""
    $(TYPEDSIGNATURES)

Perform validation for a connect statement involving causal variables.
"""
function validate_causal_variables_connection(allvars::Vector{SymbolicT})
    for var in allvars
        vtype = getvariabletype(var)
        vtype === VARIABLE ||
            throw(ArgumentError(lazy"Expected $var to be of kind `$VARIABLE`. Got `$vtype`."))
    end
    if !allunique(allvars)
        throw(ArgumentError(lazy"Expected all connection variables to be unique. Got variables $allvars which contains duplicate entries."))
    end
    sh1 = SU.shape(allvars[1])::SU.ShapeVecT
    sz1 = SU.SmallV{Int}()
    for x in sh1
        push!(sz1, length(x))
    end
    sz2 = SU.SmallV{Int}()
    for v in allvars
        sh = SU.shape(v)::SU.ShapeVecT
        empty!(sz2)
        for x in sh
            push!(sz2, length(x))
        end
        if !isequal(sz1, sz2)
            throw(ArgumentError(lazy"Expected all connection variables to have the same size. Got variables $(allvars[1]) and $v with sizes $sz1 and $sz2 respectively."))

        end
    end
    non_causal_variables = SymbolicT[]
    for x in allvars
        (isinput(x) || isoutput(x)) && continue
        push!(non_causal_variables, x)
    end
    return isempty(non_causal_variables) || throw(NonCausalVariableError(non_causal_variables))
end

"""
    $(TYPEDSIGNATURES)

Connect multiple causal variables. The first variable must be an output, and all subsequent
variables must be inputs. The statement `connect(var1, var2, var3, ...)` expands to:

```julia
var1 ~ var2
var1 ~ var3
# ...
```
"""
function connect(
        var1::ConnectableSymbolicT, var2::ConnectableSymbolicT,
        vars::ConnectableSymbolicT...
    )
    allvars = SymbolicT[]
    push!(allvars, unwrap(var1))
    push!(allvars, unwrap(var2))
    for var in vars
        push!(allvars, unwrap(var))
    end
    validate_causal_variables_connection(allvars)
    return Equation(Connection(), Connection(allvars))
end

"""
    $(METHODLIST)

Add all `instream(..)` expressions to `set`.
"""
function collect_instream!(set, eq::Equation)
    return collect_instream!(set, eq.lhs) | collect_instream!(set, eq.rhs)
end

function collect_instream!(set, expr, occurs = false)
    iscall(expr) || return occurs
    op = operation(expr)
    op === instream && (push!(set, expr); occurs = true)
    for a in SymbolicUtils.arguments(expr)
        occurs |= collect_instream!(set, a, occurs)
    end
    return occurs
end

#positivemax(m, ::Any; tol=nothing)= max(m, something(tol, 1e-8))
#_positivemax(m, tol) = ifelse((-tol <= m) & (m <= tol), ((3 * tol - m) * (tol + m)^3)/(16 * tol^3) + tol, max(m, tol))
const STREAM_EPS = 1.0e-4
function _stream_alpha_cubic(si)
    r = si / STREAM_EPS
    return r^2 * (3 - 2 * r)
end
# Branch so the cubic is only evaluated inside the smoothing band; `ifelse` is eager.
function _stream_alpha(si)
    si > STREAM_EPS && return one(si)
    si > 0 && return _stream_alpha_cubic(si)
    return zero(si)
end
function _stream_alpha(si::SU.BasicSymbolic)
    return ifelse(si > STREAM_EPS, 1, ifelse(si > 0, _stream_alpha_cubic(si), 0))
end
function _positivemax(m, si)
    alpha = _stream_alpha(si)
    return alpha * max(m, 0) + (1 - alpha) * STREAM_EPS
end
@register_symbolic _positivemax(m, tol)
# The centered slope preserves the derivative of a differentiable mixture at coupled flow reversals.
_positive_part_slope(m) = ifelse(m > 0, 1, ifelse(m >= 0, 1 // 2, 0))

Symbolics.@register_derivative _positivemax(m, si) 1 SU.Const{VartypeT}(
    _stream_alpha(si) * _positive_part_slope(m)
)
Symbolics.@register_derivative _positivemax(m, si) 2 SU.Const{VartypeT}(
    ifelse((si > 0) & (si < STREAM_EPS), 6 * si / STREAM_EPS^2 * (1 - si / STREAM_EPS), 0) *
        (max(m, 0) - STREAM_EPS)
)
positivemax(m, ::Any; tol = nothing) = _positivemax(m, tol)
mydiv(num, den) =
if den == 0
    error()
else
    num / den
end
@register_symbolic mydiv(n, d)

struct IsOuter
    outer_connectors::Set{Symbol}
end

function (io::IsOuter)(name::Symbol)
    return name in io.outer_connectors
end

function (io::IsOuter)(sys)
    nm = nameof(sys)
    isconnector(sys) || error("$nm is not a connector!")
    s = string(nm)
    idx = findfirst(NAMESPACE_SEPARATOR, s)
    parent_name = if idx === nothing
        nm
    else
        Symbol(@view(s[1:prevind(s, idx)]))
    end
    return io(parent_name)
end

"""
    $(TYPEDSIGNATURES)

Return a function which checks whether the connector (system) passed to it is an outside
connector of `sys`. The function can also be given the name of a system as a `Symbol`.
"""
function generate_isouter(sys::AbstractSystem)
    outer_connectors = Set{Symbol}()
    for s in get_systems(sys)
        n = nameof(s)
        isconnector(s) && push!(outer_connectors, n)
    end
    return IsOuter(outer_connectors)
end

@noinline function connection_error(ss)
    error("Different types of connectors are in one connection statement: <$(map(nameof, ss))>")
end

abstract type IsFrame end

"Return true if the system is a 3D multibody frame, otherwise return false."
function isframe(sys)
    return getmetadata(sys, IsFrame, false)::Bool
end

abstract type FrameOrientation end

struct RotationMatrix
    R::Matrix{SymbolicT}
    w::Vector{SymbolicT}

    function RotationMatrix(R::AbstractMatrix, w::AbstractVector)
        return new(unwrap_vars(R), unwrap_vars(w))
    end

end

"""
    $TYPEDSIGNATURES

Compute the angular velocity `w` from the rotation matrix `R` and its derivative
`DR = Differential(t)(R)`.
"""
@inline get_w(R::Arr{Num, 2}, t) = get_w(unwrap(R), t)::Vector{SymbolicT}
@inline get_w(R::SymbolicT, t::Num) = get_w(R, unwrap(t))::Vector{SymbolicT}

function get_w(R::SymbolicT, t::SymbolicT)
    R = collect(R)::Matrix{SymbolicT}
    DR = map(Differential(t), R)
    return [R[3, :]'DR[2, :], -R[3, :]'DR[1, :], R[2, :]'DR[1, :]]::Vector{SymbolicT}
end

"Return orientation object of a multibody frame."
function ori(sys)
    return getmetadata(sys, FrameOrientation, nothing)::Union{RotationMatrix, Nothing}
end

"""
Connection type used in `ConnectionVertex` for a causal input variable.
"""
abstract type InputVar end
"""
Connection type used in `ConnectionVertex` for a causal output variable.
"""
abstract type OutputVar end

"""
    $(TYPEDSIGNATURES)

Chain `getproperty` calls on sys in the order given by `names` and return the unwrapped
result.
"""
function iterative_getproperty(sys::AbstractSystem, names::Vector{Symbol})
    # we don't want to namespace the first time
    result::Union{SymbolicT, System} = toggle_namespacing(sys, false)
    for name in names
        result = getvar(result, name)::Union{SymbolicT, System}
    end
    return result
end

"""
    $(TYPEDSIGNATURES)

Return the variable/subsystem of `sys` referred to by vertex `vert`.
"""
function variable_from_vertex(sys::AbstractSystem, vert::ConnectionVertex)
    value = iterative_getproperty(sys, vert.name)
    value isa System && return value
    value = value::SymbolicT
    return value[vert.idx]
end

"""
    $(TYPEDSIGNATURES)

Given `connected`, the list of connected variables/systems, generate the appropriate
connection sets and add them to `connection_state`. Update both the connection network and
domain network as necessary. `namespace` is the path from the root system to the system in
which the [`connect`](@ref) equation containing `connected` is located. `isouter` is the
function returned from [`generate_isouter`](@ref) for the system referred to by
`namespace`.

`namespace` must not contain the name of the root system.
"""
function generate_connectionsets!(
        connection_state::AbstractConnectionState,
        namespace::Vector{Symbol}, connected, isouter::IsOuter
    )
    initial_len = length(namespace)
    _generate_connectionsets!(connection_state, namespace, connected, isouter)
    # Enforce postcondition as a sanity check that the namespacing is implemented correctly
    length(namespace) == initial_len || throw(NotPossibleError())
    return nothing
end

@noinline function throw_both_input_output(var::SymbolicT, connected_vars::Vector{SymbolicT})
    names = join(string.(connected_vars), ", ")
    throw(
        ArgumentError(
            """
            Variable $var in connection `connect($names)` is both input and output.
            """
        )
    )
end
@noinline function throw_not_input_output(var::SymbolicT, connected_vars::Vector{SymbolicT})
    names = join(string.(connected_vars), ", ")
    throw(
        ArgumentError(
            """
            Variable $var in connection `connect($names)` is neither input nor output.
            """
        )
    )
end

function _generate_connectionsets_with_idxs!(
        connection_state::AbstractConnectionState,
        namespace::Vector{Symbol}, connected_vars::Vector{SymbolicT}, isouter::IsOuter,
        idxs::SU.StableIndices
    )
    # all of them have the same size, but may have different axes/shape
    # so we iterate over `eachindex(eachindex(..))` since that is identical for all
    for sz_i in eachindex(idxs)
        hyperedge = ConnectionVertex[]
        for var in connected_vars
            var_ns = namespace_hierarchy(getname(var))
            i = SU.stable_eachindex(var)[sz_i]
            var = var[i]
            arrvar, _ = split_indexed_var(var)
            is_input = isinput(arrvar)
            is_output = isoutput(arrvar)
            if is_input && is_output
                throw_both_input_output(var, connected_vars)
            elseif is_input
                type = InputVar
            elseif is_output
                type = OutputVar
            else
                throw_not_input_output(var, connected_vars)
            end
            vert = ConnectionVertex(namespace, var, length(var_ns) == 1 || isouter(var_ns[1]), type)
            push!(hyperedge, vert)
        end
        add_connection_edge!(connection_state, hyperedge)

        # Removed analysis points generate causal connections in the negative graph. These
        # should also remove `Equality` connections involving the same variables, so also
        # add an `Equality` variant of the edge.
        if connection_state isa NegativeConnectionState
            hyperedge = map(hyperedge) do cvert
                ConnectionVertex(cvert.name, cvert.idx, cvert.isouter, Equality)
            end
            add_connection_edge!(connection_state, hyperedge)
        end
    end
    return
end

function _generate_connectionsets!(
        connection_state::AbstractConnectionState,
        namespace::Vector{Symbol},
        connected_vars::Vector{SymbolicT},
        isouter::IsOuter
    )
    # NOTE: variable connections don't populate the domain network

    representative = first(connected_vars)
    idxs = SU.stable_eachindex(representative)
    return _generate_connectionsets_with_idxs!(
        connection_state, namespace, connected_vars,
        isouter, idxs
    )
end

function _generate_connectionsets!(
        connection_state::AbstractConnectionState,
        namespace::Vector{Symbol},
        systems::Vector{T},
        isouter::IsOuter
    ) where {T <: AbstractSystem}
    systems = systems::Vector{System}
    regular_systems = System[]
    domain_system::Union{Nothing, System} = nothing
    for s in systems
        if is_domain_connector(s)
            if domain_system === nothing
                domain_system = s
            else
                names = join(map(string ∘ nameof, systems), ",")
                error("connect($names) contains multiple source domain connectors. There can only be one!")
            end
        else
            push!(regular_systems, s)
        end
    end

    @assert !isempty(regular_systems)

    systems = regular_systems
    # There is a domain being connected here. In such a case, we only connect the
    # flow variable common between the domain setter and all other connectors in the
    # normal connection graph. The domain graph connects all these subsystems.
    if domain_system !== nothing
        hyperedge = ConnectionVertex[]
        domain_hyperedge = ConnectionVertex[]
        sizehint!(hyperedge, length(systems) + 1)
        sizehint!(domain_hyperedge, length(systems) + 1)

        dv = only(unknowns(domain_system))
        push!(namespace, nameof(domain_system))
        dv_vertex = ConnectionVertex(namespace, dv, false)
        domain_vertex = ConnectionVertex(namespace)
        pop!(namespace)

        push!(domain_hyperedge, domain_vertex)
        push!(hyperedge, dv_vertex)

        for sys in systems
            sts = unknowns(sys)
            sys_is_outer = isouter(sys)

            # add this system to the namespace so all vertices created from its unknowns
            # are properly namespaced
            sysname = nameof(sys)
            sys_ns = namespace_hierarchy(sysname)
            N = length(namespace)
            append!(namespace, sys_ns)
            for v in sts
                vtype = get_connection_type(v)
                # ignore all non-flow vertices in connectors
                (vtype === Flow && isequal(v, dv)) || continue

                vertex = ConnectionVertex(namespace, v, sys_is_outer)
                # vertices in the domain graph are systems with isouter=true and type=Flow
                sys_vertex = ConnectionVertex(namespace)
                push!(hyperedge, vertex)
                push!(domain_hyperedge, sys_vertex)
            end
            # remember to remove the added namespace!
            resize!(namespace, N)
        end
        @assert length(hyperedge) > 1
        @assert length(domain_hyperedge) == length(hyperedge)

        add_connection_edge!(connection_state, hyperedge)
        add_domain_connection_edge!(connection_state, domain_hyperedge)
        return
    end
    sys1 = first(systems)
    sys1_dvs = unknowns(sys1)
    # Add 9 orientation variables if connection is between multibody frames
    if isframe(sys1) # Multibody
        O = ori(sys1)
        orientation_vars = vec(O.R)
        sys1_dvs = SymbolicT[sys1_dvs; orientation_vars]
    end
    sys1_dvs_set = Set{SymbolicT}(sys1_dvs)
    num_unknowns = length(sys1_dvs)

    # We first build sets of all vertices that are connected together
    var_sets = [ConnectionVertex[] for _ in 1:num_unknowns]
    domain_hyperedge = ConnectionVertex[]
    for (i, sys) in enumerate(systems)
        unknown_vars = unknowns(sys)
        # Add 9 orientation variables if connection is between multibody frames
        if isframe(sys) # Multibody
            O = ori(sys)
            orientation_vars = vec(O.R)
            unknown_vars = SymbolicT[unknown_vars; orientation_vars]
        end
        # Error if any subsequent systems do not have the same number of unknowns
        # or have unknowns not in the others.
        if i != 1 &&
                (num_unknowns != length(unknown_vars) || any(!in(sys1_dvs_set), unknown_vars))
            connection_error(systems)
        end
        # add this system to the namespace so all vertices created from its unknowns
        # are properly namespaced
        sysname = nameof(sys)
        sys_ns = namespace_hierarchy(sysname)
        N = length(namespace)
        append!(namespace, sys_ns)
        sys_is_outer = isouter(sys)
        for (j, v) in enumerate(unknown_vars)
            push!(var_sets[j], ConnectionVertex(namespace, v, sys_is_outer))
        end
        domain_vertex = ConnectionVertex(namespace)
        push!(domain_hyperedge, domain_vertex)
        # remember to remove the added namespace!
        resize!(namespace, N)
    end
    for var_set in var_sets
        # all connected variables should have the same type
        if !allequal(Iterators.map(cvert -> cvert.type, var_set))
            connection_error(systems)
        end
        # add edges
        add_connection_edge!(connection_state, var_set)
    end
    return add_domain_connection_edge!(connection_state, domain_hyperedge)
end

"""System metadata key storing paths of connectors exposed at the boundary."""
struct BoundaryConnectors end

_is_boundary_connector_path(path, ::Nothing) = false
_is_boundary_connector_path(path, paths) = any(paths) do prefix
    length(path) == length(prefix) + 1 && all(i -> path[i] == prefix[i], eachindex(prefix))
end

function _boundary_connector_has_streams(s)
    return any(v -> get_connection_type(v) === Stream, get_unknowns(s)) ||
        any(_boundary_connector_has_streams, get_systems(s))
end

function _find_boundary_connectors!(
        paths, output_paths, output_flows, s, namespace, hierarchy, inputs, outputs
    )
    is_domain_connector(s) && return
    isconnector(s) || return
    for v in get_unknowns(s)
        get_connection_type(v) === Flow || continue
        vertex = ConnectionVertex(namespace, v, false)
        flow = variable_from_vertex(hierarchy, vertex)
        flowbase, _ = split_indexed_var(flow)
        matches = let flowbase = flowbase
            var -> isequal(first(split_indexed_var(var)), flowbase)
        end
        input_flow = any(matches, inputs)
        output_flow = any(matches, outputs)
        input_flow || output_flow || continue
        if _boundary_connector_has_streams(s)
            role = output_flow ? "output" : "input"
            throw(ArgumentError("flow $role on a stream connector is not supported"))
        end
        namespace in paths || push!(paths, namespace)
        if output_flow
            namespace in output_paths || push!(output_paths, namespace)
            if !input_flow
                for output in outputs
                    matches(output) || continue
                    any(isequal(output), output_flows) || push!(output_flows, output)
                end
            end
        end
    end
    for child in get_systems(s)
        _find_boundary_connectors!(
            paths, output_paths, output_flows, child, vcat(namespace, nameof(child)),
            hierarchy, inputs, outputs
        )
    end
    return nothing
end

function _open_boundary_connectors(sys, inputs, outputs)
    output_paths = Vector{Symbol}[]
    output_flows = SymbolicT[]
    isempty(inputs) && isempty(outputs) && return sys, output_paths, output_flows
    parent = get_parent(sys)
    hierarchy = if isempty(get_systems(sys)) && parent !== nothing &&
            iscomplete(sys) && iscomplete(parent)
        parent
    else
        sys
    end
    paths = Vector{Symbol}[]
    for s in get_systems(hierarchy)
        _find_boundary_connectors!(
            paths, output_paths, output_flows, s, Symbol[nameof(s)], hierarchy, inputs, outputs
        )
    end
    isempty(paths) && return sys, output_paths, output_flows
    if hierarchy !== sys
        # Only singleton inner flow sets generate default zero-flow equations.
        # Use the hierarchy to identify them, preserving every other caller edit.
        _, (csets, _) = generate_connection_set(hierarchy)
        filter!(csets) do cset
            length(cset) == 1 && !only(cset).isouter && only(cset).type === Flow &&
                _is_boundary_connector_path(only(cset).name, paths)
        end
        zero_eqs, _ = generate_connection_equations_and_stream_connections(hierarchy, csets)
        eqs = copy(get_eqs(sys))
        # A user-written `0 ~ port.i` in an edited completed system counts as the generated equation.
        for eq in zero_eqs
            idx = findlast(isequal(eq), eqs)
            idx === nothing || deleteat!(eqs, idx)
        end
        @reset sys.eqs = eqs
        return sys, output_paths, output_flows
    end
    return setmetadata(sys, BoundaryConnectors, paths), output_paths, output_flows
end

function _check_boundary_flow_outputs(sys, flows)
    isempty(flows) && return nothing
    # Compilers can discard unused unknowns. An exposed boundary flow must instead
    # have an interior or connection equation that determines it.
    used = Set{SymbolicT}()
    for eq in Iterators.flatten((equations(sys), observed(sys)))
        SU.search_variables!(used, eq; is_atomic = OperatorIsAtomic{Union{Initial, Pre}}())
    end
    for flow in flows
        base, indexed = split_indexed_var(flow)
        (flow in used || (indexed && base in used)) && continue
        throw(
            ExtraVariablesSystemException(
                "The system is unbalanced: flow output $flow of a top-level connector appears in no equation."
            )
        )
    end
    return nothing
end

"""
    $(TYPEDSIGNATURES)

Generate the merged connection sets and connected domain sets for system `sys`. Also
removes all `connect` equations in `sys`. Return the modified system and a tuple of the
connection sets and domain sets. Also scalarizes array equations in the system.
"""
function generate_connection_set(sys::AbstractSystem)
    # generate the states
    connection_state = ConnectionState()
    negative_connection_state = NegativeConnectionState()
    # the root system isn't added to the namespace, which we handle by not namespacing it
    sys = toggle_namespacing(sys, false)
    open_paths = getmetadata(sys, BoundaryConnectors, nothing)::Union{Nothing, Vector{Vector{Symbol}}}
    if open_paths !== nothing
        sys = setmetadata(sys, BoundaryConnectors, nothing)
    end
    sys = generate_connection_set!(
        connection_state, negative_connection_state, sys, Symbol[], open_paths
    )
    remove_negative_connections!(connection_state, negative_connection_state)

    return sys, connectionsets(connection_state)
end

"""
    $(TYPEDSIGNATURES)

Appropriately handle the equation `eq` depending on whether it is a normal or connection
equation. For normal equations, it is expected that `eqs` is a buffer to which the equation
can be pushed, unmodified. Connection equations update the given `state`. The equation is
present at the path in the hierarchical system given by `namespace`. `isouter` is the
function returned from `generate_isouter`.
"""
function handle_maybe_connect_equation!(
        eqs::Vector{Equation}, state::AbstractConnectionState,
        eq::Equation, namespace::Vector{Symbol}, isouter::IsOuter
    )
    lhs = value(eq.lhs)
    rhs = value(eq.rhs)

    if !(lhs isa Connection)
        # split connections and equations
        push!(eqs, eq)
        return
    end
    lhs = lhs::Connection
    rhs = rhs::Connection
    return handle_maybe_connect_equation!(state, lhs, rhs, namespace, isouter)
end

function handle_maybe_connect_equation!(
        state::AbstractConnectionState,
        lhs::Connection, rhs::Connection, namespace::Vector{Symbol}, isouter::IsOuter
    )
    if get_systems(lhs) === :domain
        # This is a domain connection, so we only update the domain connection graph
        syss = get_systems(rhs)::Vector{System}
        hyperedge = ConnectionVertex[]
        for sys in syss
            sysname = nameof(sys)
            sys_ns = namespace_hierarchy(sysname)
            N = length(namespace)
            append!(namespace, sys_ns)
            vertex = ConnectionVertex(namespace)
            resize!(namespace, N)
            push!(hyperedge, vertex)
        end
        add_domain_connection_edge!(state, hyperedge)
    else
        connected_systems = get_systems(rhs)::Union{Vector{System}, Vector{SymbolicT}}
        generate_connectionsets!(state, namespace, connected_systems, isouter)
    end
    return nothing
end

"""
    $(TYPEDSIGNATURES)

Generate the appropriate connection sets from `connect` equations present in the
hierarchical system `sys`. This is a recursive function that descends the hierarchy. If
`sys` is the root system, then `does_namespacing(sys)` must be `false` and `namespace`
should be empty. It is essential that the traversal is preorder.

## Arguments

- `connection_state`: The connection state keeping track of the connection network and the
  domain network.
- `negative_connection_state`: The connection state that tracks connections removed by
  analysis point transformations. These removed connections are stored in the
  `ignored_connections` field of the system.
- `namespace`: The path of names from the root system to the current system. This should
  not include the name of the root system.
"""
function generate_connection_set!(
        connection_state::ConnectionState,
        negative_connection_state::NegativeConnectionState,
        sys::AbstractSystem, namespace::Vector{Symbol}, open_paths::Union{Nothing, Vector{Vector{Symbol}}} = nothing
    )
    initial_len = length(namespace)
    res = _generate_connection_set!(
        connection_state, negative_connection_state, sys, namespace, open_paths
    )
    # Enforce postcondition as a sanity check that the recursion is implemented correctly
    length(namespace) == initial_len || throw(NotPossibleError())
    return res
end

function _add_connector_singletons!(connection_state, s, namespace, open_paths)
    # Match unknowns(s) order without splitting descendant system names.
    for v in get_unknowns(s)
        connection_type = get_connection_type(v)
        (connection_type === Flow || connection_type === Stream) || continue
        vertex = ConnectionVertex(namespace, v, false)
        _is_boundary_connector_path(vertex.name, open_paths) && continue
        add_connection_edge!(connection_state, (vertex,))
    end
    for child in get_systems(s)
        push!(namespace, nameof(child))
        _add_connector_singletons!(connection_state, child, namespace, open_paths)
        pop!(namespace)
    end
    return nothing
end

function _generate_connection_set!(
        connection_state::ConnectionState,
        negative_connection_state::NegativeConnectionState,
        sys::AbstractSystem, namespace::Vector{Symbol}, open_paths::Union{Nothing, Vector{Vector{Symbol}}} = nothing
    )
    # This function recurses down the system tree. Each system adds its name and pops
    # it before returning. We don't add the root system, which is handled by assuming
    # it doesn't do namespacing.
    does_namespacing(sys) && push!(namespace, nameof(sys))
    subsys = get_systems(sys)

    isouter = generate_isouter(sys)
    eqs′ = get_eqs(sys)
    eqs = Equation[]

    # generate connection equations and separate out non-connection equations
    for eq in eqs′
        handle_maybe_connect_equation!(eqs, connection_state, eq, namespace, isouter)
    end

    # go through the removed connections and update the negative graph
    ignored = get_ignored_connections(sys)
    if ignored isa Vector{Connection}
        for conn in ignored
            # there won't be any standard equations, so we can pass `nothing` instead of
            # `eqs`.
            handle_maybe_connect_equation!(negative_connection_state, Connection(), conn, namespace, isouter)
        end
    end

    # all connectors are eventually inside connectors, and flow and stream variables
    # need at least a singleton connectionset (hyperedge) with the inside variant
    for s in subsys
        isconnector(s) || continue
        is_domain_connector(s) && continue
        push!(namespace, nameof(s))
        _add_connector_singletons!(connection_state, s, namespace, open_paths)
        pop!(namespace)
    end
    new_systems = System[]
    for s in subsys
        news = generate_connection_set!(connection_state, negative_connection_state, s, namespace, open_paths)
        push!(new_systems, news)
    end
    # recurse down the hierarchy
    @reset sys.systems = new_systems
    @reset sys.eqs = eqs
    # Remember to pop the name at the end!
    does_namespacing(sys) && pop!(namespace)
    return sys
end

function _flow_equations_from_idxs!(sys::AbstractSystem, eqs::Vector{Equation}, cset::Vector{ConnectionVertex}, len::Int)
    add_buffer = SymbolicT[]
    # each variable can have different axes, but they all have the same size
    for sz_i in 1:len
        empty!(add_buffer)
        for cvert in cset
            v = variable_from_vertex(sys, cvert)::SymbolicT
            vidxs = SU.stable_eachindex(v)
            v = v[vidxs[sz_i]]
            push!(add_buffer, cvert.isouter ? -v : v)
        end
        rhs = SU.add_worker(VartypeT, add_buffer)
        push!(eqs, Symbolics.COMMON_ZERO ~ rhs)
    end
    return
end

struct CausalConnectionSetNoSourceError <: Exception
    cset::Vector{ConnectionVertex}
end

function Base.showerror(io::IO, err::CausalConnectionSetNoSourceError)
    println(
        io, """
        Found a causal connection set with no source. For a causal connection set to be valid \
        it must have one outer input or one inner output. Typically, this happens when a \
        component incorrectly has two input ports or two output ports instead of one input \
        and one output port.

        Problematic connection set:
        """
    )
    for cvar in err.cset
        println(io, "  ", cvar, " ", cvar.type === InputVar ? "(Input)" : "(Output)")
    end
    return
end

"""
    $(TYPEDSIGNATURES)

Push the connection equation `lhs ~ rhs` onto `eqs`, expanding it into one equation per
leaf if the connected variable is a symbolic struct. A record has no arithmetic, so the
whole-record equation would fail to canonicalize into residual form downstream. This is
the same reason the `Flow` branch below emits scalar equations rather than array ones.
"""
function push_connection_equation!(eqs::Vector{Equation}, lhs::SymbolicT, rhs::SymbolicT)
    if Symbolics.issymstruct(lhs)
        for leaf in record_leaves(lhs)
            push!(eqs, leaf ~ record_leaf_entry(leaf, lhs, rhs))
        end
    else
        push!(eqs, lhs ~ rhs)
    end
    return eqs
end

"""
    $(TYPEDSIGNATURES)

Generate connection equations for the connection sets given by `csets`. This does not
handle stream connections. Return the generated equations and the stream connection sets.
"""
function generate_connection_equations_and_stream_connections(
        sys::AbstractSystem, csets::Vector{Vector{ConnectionVertex}}
    )
    eqs = Equation[]
    stream_connections = Vector{ConnectionVertex}[]

    for cset in csets
        cvert = cset[1]
        var = variable_from_vertex(sys, cvert)::SymbolicT
        vtype = cvert.type
        if vtype <: Union{InputVar, OutputVar}
            length(cset) > 1 || continue
            inner_output = nothing
            outer_input = nothing
            for cvert in cset
                if cvert.isouter && cvert.type <: InputVar
                    if outer_input !== nothing
                        error(
                            """
                            Found two outer input connectors `$outer_input` and `$cvert` in the
                            same connection set.
                            """
                        )
                    end
                    outer_input = cvert
                elseif !cvert.isouter && cvert.type <: OutputVar
                    if inner_output !== nothing
                        error(
                            """
                            Found two inner output connectors `$inner_output` and `$cvert` in
                            the same connection set.
                            """
                        )
                    end
                    inner_output = cvert
                end
            end
            if inner_output !== nothing
                root_vert = inner_output
            elseif outer_input !== nothing
                root_vert = outer_input
            else
                throw(CausalConnectionSetNoSourceError(cset))
            end
            root_vert = something(inner_output, outer_input)
            root_var = variable_from_vertex(sys, root_vert)::SymbolicT
            for cvert in cset
                isequal(cvert, root_vert) && continue
                push_connection_equation!(
                    eqs, variable_from_vertex(sys, cvert)::SymbolicT, root_var
                )
            end
        elseif vtype === Stream
            push!(stream_connections, cset)
        elseif vtype === Flow
            # arrays have to be broadcasted to be added/subtracted/negated which leads
            # to bad-looking equations. Just generate scalar equations instead since
            # mtkcompile will scalarize anyway.
            representative = variable_from_vertex(sys, cset[1])::SymbolicT
            _flow_equations_from_idxs!(sys, eqs, cset, length(representative)::Int)
        else # Equality
            vars = SymbolicT[]
            for cvar in cset
                push!(vars, variable_from_vertex(sys, cvar)::SymbolicT)
            end
            outer_input = inner_output = 0
            all_io = true
            # attempt to interpret the equality as a causal connectionset if
            # possible
            for (i, vert) in enumerate(vars)
                is_i = isinput(vert)
                is_o = isoutput(vert)
                all_io &= is_i || is_o
                all_io || break
                isouter = cset[i].isouter
                if isouter && is_i && outer_input === 0
                    outer_input = i
                elseif !isouter && is_o && inner_output === 0
                    inner_output = i
                end
            end
            # this doesn't necessarily mean this is a well-structured causal connection,
            # but it is sufficient and we're generating equalities anyway.
            if all_io && xor(!iszero(outer_input), !iszero(inner_output))
                root_vert_i = iszero(outer_input) ? inner_output : outer_input
                root_var = vars[root_vert_i]
                for (i, var) in enumerate(vars)
                    i == root_vert_i && continue
                    push_connection_equation!(eqs, var, root_var)
                end
            else
                base = vars[1]
                for i in 2:length(cset)
                    v = vars[i]
                    push_connection_equation!(eqs, base, v)
                end
            end
        end
    end
    return eqs, stream_connections
end

"""
    $(TYPEDSIGNATURES)

Generate the bindings for parameters in the domain sets given by `domain_csets`.
"""
function get_domain_bindings(
        sys::AbstractSystem, domain_csets::Vector{Vector{ConnectionVertex}}
    )
    binds = SymmapT()
    for cset in domain_csets
        systems = System[]
        for cvar in cset
            push!(systems, variable_from_vertex(sys, cvar)::System)
        end
        idx = findfirst(is_domain_connector, systems)
        idx === nothing && continue
        idx = idx::Int
        domain_sys = systems[idx]
        # note that these will not be namespaced with `domain_sys`.
        domain_binds = bindings(domain_sys)
        domain_ics = initial_conditions(domain_sys)
        for (j, csys) in enumerate(systems)
            j == idx && continue
            if is_domain_connector(csys)
                throw(
                    ArgumentError(
                        """
                        Domain sources $(nameof(domain_sys)) and $(nameof(csys)) are connected!
                        """
                    )
                )
            end
            for par in parameters(csys)
                defval = @something(
                    get(domain_binds, par, nothing),
                    get(domain_ics, par, nothing), Some(nothing)
                )
                defval === nothing && continue
                binds[renamespace(csys, par)] = renamespace(domain_sys, par)
            end
        end
    end
    binds = no_override_merge!(binds, bindings(sys))
    return binds
end

"""
    $TYPEDEF

Struct that can optionally be returned from [`expand_connections`](@ref) and indicates
where in the system the equations come from, along with other potentially useful source
information.

# Fields

$TYPEDFIELDS
"""
struct EquationSourceInformation
    """
    For each equation, a `Vector{Symbol}` denoting the path from the root system to the
    subsystem where this equation comes from. Includes the name of the root system. An
    empty entry indicates unknown source (typically for connection equations).
    """
    eqs_source::Vector{Vector{Symbol}}
    """
    A mask indicating which equations arise from `connect` statements.
    """
    is_connection_equation::BitVector
    """
    For each initialization equation, a `Vector{Symbol}` denoting the path from the root
    system to the subsystem where this equation comes from, following the same convention
    as `eqs_source`. Empty if initialization equation sources are not tracked.
    """
    init_eqs_source::Vector{Vector{Symbol}}
end

function EquationSourceInformation(
        eqs_source::Vector{Vector{Symbol}}, is_connection_equation::BitVector
    )
    return EquationSourceInformation(
        eqs_source, is_connection_equation, Vector{Symbol}[]
    )
end

"""
    $(TYPEDSIGNATURES)

The record literal equivalent to `x`, built from its own fields: `s` becomes
`St(s.p, s.h)`, recursing through nested records and array-valued fields.
"""
function record_as_literal(x::SymbolicT)
    return BSImpl.Const{VartypeT}(record_node_value(x, x, record_leaves(x)))
end

"""
    $(TYPEDSIGNATURES)

Replace every record equation of `sys` with one equation per leaf, each inheriting the
provenance of the equation it was split from.

This runs before structural analysis because equations are canonicalized into the residual
`rhs - lhs`, and a record cannot be subtracted. Arrays can, so they stay whole until
`scalarize_tearing_state_eqs!`. With `lower_arguments=true`, record arguments in the
equations are expressed as literals over their leaves for incidence analysis.
"""
function expand_record_equations(
        sys::AbstractSystem, source_info::EquationSourceInformation;
        lower_arguments = false,
    )
    eqs = equations(sys)
    if any(is_record_equation, eqs)
        new_eqs = Equation[]
        new_source = Vector{Symbol}[]
        new_is_connection = BitVector()
        for (i, eq) in enumerate(eqs)
            expanded = flatten_equation(eq)
            append!(new_eqs, expanded)
            src = source_info.eqs_source[i]
            isconn = source_info.is_connection_equation[i]
            for _ in eachindex(expanded)
                push!(new_source, src)
                push!(new_is_connection, isconn)
            end
        end
        source_info = EquationSourceInformation(
            new_source, new_is_connection, source_info.init_eqs_source
        )
        @reset sys.eqs = new_eqs
        eqs = new_eqs
    end
    if lower_arguments && any(v -> Symbolics.issymstruct(v) || is_symstruct_field(v), unknowns(sys))
        ir = get_irstructure(sys)
        records = Set{SymbolicT}()
        search_record_arguments!(SU.IRStructureSearchBuffer(ir, records), eqs)
        filter!(!isparameter, records)
        if !isempty(records)
            rules = Dict{SymbolicT, SymbolicT}(r => record_as_literal(r) for r in records)
            @reset sys.eqs = substitute_record_arguments(ir, eqs, rules)
        end
    end
    return sys, source_info
end


"""
    $(TYPEDSIGNATURES)

Given a hierarchical system with [`connect`](@ref) equations, expand the connection
equations and return the new system. `tol` is the tolerance for handling the singularities
in stream connection equations that happen when a flow variable approaches zero.
"""
function expand_connections(sys::AbstractSystem, ::Val{with_source_info} = Val(false); tol = 1.0e-10) where {with_source_info}
    # turn analysis points into standard connection equations
    sys = remove_analysis_points(sys)
    # generate the connection sets
    sys, (csets, domain_csets) = generate_connection_set(sys)
    # generate equations, and stream equations
    ceqs, instream_csets = generate_connection_equations_and_stream_connections(sys, csets)
    source_visitor = SourceInformationVisitor()
    eqs = with_source_info ? equations(sys, source_visitor) : equations(sys)
    init_source_visitor = SourceInformationVisitor()
    init_eqs = with_source_info ? initialization_equations(sys, init_source_visitor) : nothing
    stream_eqs, instream_subs = expand_instream(instream_csets, sys; tol = tol, eqs)

    if with_source_info
        N = length(eqs) + length(ceqs) + length(stream_eqs)
        sources = source_visitor.sources
        # Names are in reverse order
        foreach(reverse!, sources)
        is_connection_equation = falses(length(sources))
        sizehint!(eqs, N)
        sizehint!(sources, N)
        sizehint!(is_connection_equation, N)
        for eq in ceqs
            push!(eqs, eq)
            push!(sources, Symbol[])
            push!(is_connection_equation, true)
        end
        for eq in stream_eqs
            push!(eqs, eq)
            push!(sources, Symbol[])
            push!(is_connection_equation, true)
        end
        init_sources = init_source_visitor.sources
        foreach(reverse!, init_sources)
        source_info = EquationSourceInformation(
            sources, is_connection_equation, init_sources
        )
    else
        source_info = nothing
        eqs = [eqs; ceqs; stream_eqs]
    end
    if !isempty(instream_subs)
        # substitute `instream(..)` expressions with their new values
        for i in eachindex(eqs)
            eqs[i] = fixpoint_sub(
                eqs[i], instream_subs; maxiters = max(length(instream_subs), 10)
            )
        end
    end
    # set the bindingss for domain networks
    newbinds = get_domain_bindings(sys, domain_csets)
    # build the new system
    _sys = sys
    sys = flatten(sys, true)
    @reset sys.eqs = eqs
    @reset sys.bindings = newbinds
    @reset sys.parent = _sys
    # Reuse the initialization equations that the source information was collected from,
    # so that the two are aligned by construction.
    init_eqs === nothing || (@reset sys.initialization_eqs = init_eqs)

    if with_source_info
        return sys, source_info
    else
        return sys
    end
end

"""
    $(TYPEDSIGNATURES)

Given a connection vertex `cvert` referring to a variable in a connector in `sys`, return
the flow variable in that connector.
"""
function get_flowvar(sys::AbstractSystem, cvert::ConnectionVertex)
    tmp = pop!(cvert.name)
    parent_sys = iterative_getproperty(sys, cvert.name)::System
    push!(cvert.name, tmp)
    for var in unknowns(parent_sys)
        type = get_connection_type(var)
        type === Flow || continue
        return renamespace(parent_sys, var)
    end
    throw(ArgumentError("There is no flow variable in system `$(nameof(parent_sys))`"))
end

function instream_is_atomic(ex::SymbolicT)
    return Moshi.Match.@match ex begin
        BSImpl.Term(; f) && if f === instream end => true
        _ => false
    end
end

"""
    $(TYPEDSIGNATURES)

Given connection sets of stream variables in `sys`, return the additional equations to add
to the system and the substitutions to make to handle `instream(..)` expressions. `tol` is
the tolerance for handling singularities in stream connection equations when the flow
variable approaches zero.
"""
function expand_instream(
        csets::Vector{Vector{ConnectionVertex}}, sys::AbstractSystem;
        tol = 1.0e-8, eqs = equations(sys)
    )
    # collect all `instream` terms in the equations
    instream_exprs = Set{SymbolicT}()
    for eq in eqs
        SU.search_variables!(instream_exprs, eq; is_atomic = instream_is_atomic)
    end

    # specifically substitute `instream(x[i]) => instream(x)[i]`
    instream_subs = Dict{SymbolicT, SymbolicT}()
    for expr in instream_exprs
        exargs = Moshi.Data.variant_getfield(expr, BSImpl.Term{VartypeT}, :args)
        stream_var = only(exargs)
        Moshi.Match.@match stream_var begin
            BSImpl.Term(; f, args, type, shape) && if f === getindex end => begin
                newargs = copy(parent(args))
                arg = newargs[1]
                sharg = SU.shape(arg)
                starg = SU.symtype(arg)
                newargs[1] = BSImpl.Term{VartypeT}(instream, SArgsT((arg,)); type = starg, shape = sharg)
                new_expr = BSImpl.Term{VartypeT}(getindex, newargs; type, shape)
                instream_subs[expr] = new_expr
            end
            _ => nothing
        end
    end

    # for all the newly added `instream(x)[i]`, add `instream(x)` to `instream_exprs`
    # also remove all `instream(x[i])`
    for (k, v) in instream_subs
        push!(
            instream_exprs, Moshi.Match.@match v begin
                BSImpl.Term(; args) => args[1]
            end
        )
        delete!(instream_exprs, k)
    end

    # This is an implementation of the modelica spec
    # https://specification.modelica.org/maint/3.6/stream-connectors.html
    additional_eqs = Equation[]
    add_buffer = SymbolicT[]
    for cset in csets
        n_outer = count(cvert -> cvert.isouter, cset)
        n_inner = length(cset) - n_outer
        if n_inner == 1 && n_outer == 0
            cvert = only(cset)
            stream_var = variable_from_vertex(sys, cvert)::SymbolicT
            instream_subs[instream(stream_var)] = stream_var
        elseif n_inner == 2 && n_outer == 0
            cvert1, cvert2 = cset
            stream_var1 = variable_from_vertex(sys, cvert1)::SymbolicT
            stream_var2 = variable_from_vertex(sys, cvert2)::SymbolicT
            instream_subs[instream(stream_var1)] = stream_var2
            instream_subs[instream(stream_var2)] = stream_var1
        elseif n_inner == 1 && n_outer == 1
            cvert_inner, cvert_outer = cset
            if cvert_inner.isouter
                cvert_inner, cvert_outer = cvert_outer, cvert_inner
            end
            streamvar_inner = variable_from_vertex(sys, cvert_inner)::SymbolicT
            streamvar_outer = variable_from_vertex(sys, cvert_outer)::SymbolicT
            instream_subs[instream(streamvar_inner)] = instream(streamvar_outer)
            push!(additional_eqs, (streamvar_outer ~ streamvar_inner))
        elseif n_inner == 0 && n_outer == 2
            cvert1, cvert2 = cset
            stream_var1 = variable_from_vertex(sys, cvert1)::SymbolicT
            stream_var2 = variable_from_vertex(sys, cvert2)::SymbolicT
            push!(
                additional_eqs, (stream_var1 ~ instream(stream_var2)),
                (stream_var2 ~ instream(stream_var1))
            )
        else
            # Currently just implements the "else" case for `instream(..)` in the suggested
            # implementation of stream connectors in the Modelica spec v3.6 section 15.2.
            # https://specification.modelica.org/maint/3.6/stream-connectors.html#instream-and-connection-equations
            # We could implement the "if" case using variable bounds? It would be nice to
            # move that metadata to the system (storing it similar to `initial_conditions`).
            outer_cverts = ConnectionVertex[]
            inner_cverts = ConnectionVertex[]
            outer_streamvars = SymbolicT[]
            inner_streamvars = SymbolicT[]
            outer_flowvars = SymbolicT[]
            inner_flowvars = SymbolicT[]
            for cvert in cset
                svar = variable_from_vertex(sys, cvert)::SymbolicT
                fvar = get_flowvar(sys, cvert)::SymbolicT
                push!(cvert.isouter ? outer_cverts : inner_cverts, cvert)
                push!(cvert.isouter ? outer_streamvars : inner_streamvars, svar)
                push!(cvert.isouter ? outer_flowvars : inner_flowvars, fvar)
            end

            for inner_i in eachindex(inner_cverts)
                svar = inner_streamvars[inner_i]
                svar_unscal = SymbolicT[]
                for svar_idx in SU.stable_eachindex(svar)
                    args = SArgsT()
                    push!(args, SU.Const{VartypeT}(Val(n_inner - 1)))
                    push!(args, SU.Const{VartypeT}(Val(n_outer)))
                    for i in eachindex(inner_cverts)
                        i == inner_i && continue
                        push!(args, inner_flowvars[i])
                    end
                    for i in eachindex(inner_cverts)
                        i == inner_i && continue
                        push!(args, inner_streamvars[i][svar_idx])
                    end
                    append!(args, outer_flowvars)
                    for outer_svar in outer_streamvars
                        push!(args, instream(outer_svar)[svar_idx])
                    end
                    expr = BSImpl.Term{VartypeT}(
                        instream_rt, args;
                        type = Real, shape = SU.ShapeVecT()
                    )
                    instream_subs[instream(svar)[svar_idx]] = expr
                    push!(svar_unscal, expr)
                end
                if SU.is_array_shape(SU.shape(svar))
                    instream_subs[instream(svar)] = Symbolics.SConst(svar_unscal)
                end
            end

            for q in 1:n_outer
                empty!(add_buffer)
                for fvar in inner_flowvars
                    push!(add_buffer, max(-fvar, 0))
                end
                for (i, fvar) in enumerate(outer_flowvars)
                    i == q && continue
                    push!(add_buffer, max(fvar, 0))
                end
                sq = SU.add_worker(VartypeT, add_buffer)

                empty!(add_buffer)
                for (fvar, svar) in zip(inner_flowvars, inner_streamvars)
                    push!(add_buffer, positivemax(-fvar, sq; tol) * svar)
                end
                for (i, (fvar, svar)) in enumerate(zip(outer_flowvars, outer_streamvars))
                    i == q && continue
                    push!(add_buffer, positivemax(fvar, sq; tol) * instream(svar))
                end
                num = SU.add_worker(VartypeT, add_buffer)

                empty!(add_buffer)
                for fvar in inner_flowvars
                    push!(add_buffer, positivemax(-fvar, sq; tol))
                end
                for (i, fvar) in enumerate(outer_flowvars)
                    i == q && continue
                    push!(add_buffer, positivemax(fvar, sq; tol))
                end
                den = SU.add_worker(VartypeT, add_buffer)

                push!(additional_eqs, (outer_streamvars[q] ~ num / den))
            end
        end
    end
    return additional_eqs, instream_subs
end

# instream runtime
@generated function _instream_split(
        ::Val{inner_n}, ::Val{outer_n},
        vars::NTuple{N, Any}
    ) where {inner_n, outer_n, N}
    #instream_rt(innerfvs..., innersvs..., outerfvs..., outersvs...)
    ret = Expr(:tuple)
    # mj.c.m_flow
    inner_f = :(Base.@ntuple $inner_n i -> vars[i])
    offset = inner_n
    inner_s = :(Base.@ntuple $inner_n i -> vars[$offset + i])
    offset += inner_n
    # ck.m_flow
    outer_f = :(Base.@ntuple $outer_n i -> vars[$offset + i])
    offset += outer_n
    outer_s = :(Base.@ntuple $outer_n i -> vars[$offset + i])
    return Expr(:tuple, inner_f, inner_s, outer_f, outer_s)
end

function instream_rt(
        ins::Val{inner_n}, outs::Val{outer_n},
        vars::Vararg{Any, N}
    ) where {inner_n, outer_n, N}
    @assert N == 2 * (inner_n + outer_n)
    if any(Base.Fix2(isa, SymbolicT), vars)
        # In case `instream_rt` goes through `scalarize`.
        return BSImpl.Term{VartypeT}(
            instream_rt, Symbolics.SArgsT((ins, outs, vars...));
            type = Real, shape = SU.ShapeVecT()
        )
    end

    # inner: mj.c.m_flow
    # outer: ck.m_flow
    inner_f, inner_s, outer_f, outer_s = _instream_split(ins, outs, vars)

    T = float(first(isempty(inner_f) ? outer_f : inner_f))
    si = zero(T)
    num = den = zero(T)
    for f in inner_f
        si += max(-f, 0)
    end
    for f in outer_f
        si += max(f, 0)
    end
    #for (f, s) in zip(inner_f, inner_s)
    for j in 1:inner_n
        @inbounds f = inner_f[j]
        @inbounds s = inner_s[j]
        num += _positivemax(-f, si) * s
        den += _positivemax(-f, si)
    end
    #for (f, s) in zip(outer_f, outer_s)
    for j in 1:outer_n
        @inbounds f = outer_f[j]
        @inbounds s = outer_s[j]
        num += _positivemax(f, si) * s
        den += _positivemax(f, si)
    end
    return num / den
    #=
    si = sum(max(-mj.c.m_flow,0) for j in cat(1,1:i-1, i+1:N)) +
            sum(max(ck.m_flow ,0) for k  in 1:M)

    inStream(mi.c.h_outflow) =
       (sum(positiveMax(-mj.c.m_flow,si)*mj.c.h_outflow)
      +  sum(positiveMax(ck.m_flow,s_i)*inStream(ck.h_outflow)))/
     (sum(positiveMax(-mj.c.m_flow,s_i))
        +  sum(positiveMax(ck.m_flow,s_i)))
                  for j in 1:N and i <> j and mj.c.m_flow.min < 0,
                  for k in 1:M and ck.m_flow.max > 0
    =#
end
SymbolicUtils.promote_symtype(::typeof(instream_rt), _::SU.TypeT...) = Real
function SymbolicUtils.promote_shape(::typeof(instream_rt), @nospecialize(_::SU.ShapeT...))
    return SU.ShapeVecT()
end

Symbolics.@register_derivative instream_rt(args...) I _instream_derivative(
    SU.unwrap_const(args[1]), SU.unwrap_const(args[2]), args, I
)

function _instream_derivative(::Val{ni}, ::Val{no}, args, idx) where {ni, no}
    idx <= 2 && return SU.Const{VartypeT}(0)
    flow_indices = [3:(2 + ni); (3 + 2 * ni):(2 + 2 * ni + no)]
    stream_indices = [(3 + ni):(2 + 2 * ni); (3 + 2 * ni + no):length(args)]
    si = SU.Const{VartypeT}(0)
    dsi = SU.Const{VartypeT}(0)
    for (j, fi) in enumerate(flow_indices)
        orientation = j <= ni ? -1 : 1
        flow = orientation * args[fi]
        si += max(flow, 0)
        if fi == idx
            dsi = orientation * _positive_part_slope(flow)
        end
    end
    num = den = dnum = dden = SU.Const{VartypeT}(0)
    for (j, (fi, hi)) in enumerate(zip(flow_indices, stream_indices))
        orientation = j <= ni ? -1 : 1
        flow, stream = orientation * args[fi], args[hi]
        weight = _positivemax(flow, si)
        dweight = (Symbolics.@derivative_rule _positivemax(flow, si) 2) * dsi
        if fi == idx
            dweight += orientation * (Symbolics.@derivative_rule _positivemax(flow, si) 1)
        end
        num += weight * stream
        den += weight
        dnum += dweight * stream
        if hi == idx
            dnum += weight
        end
        dden += dweight
    end
    return SU.Const{VartypeT}((dnum - num / den * dden) / den)
end
