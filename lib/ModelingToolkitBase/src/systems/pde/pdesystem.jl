# Numbers (which include `Num`), pairs, dictionaries and scalar symbolic values can be
# iterated, but are single values here.
function _is_collection(x)
    return !(x isa Union{Number, Pair, AbstractDict, SymbolicT}) && applicable(iterate, x)
end

# Whether `x` is an array whose elements can be taken; one of unknown size has none.
function _is_known_array(x)
    shape = SU.shape(unwrap(x))
    return SU.is_array_shape(shape) && !(shape isa SU.Unknown)
end

# `f(x)`, or `nothing` when it throws. Splitting a symbolic array or an array equation into
# scalars can fail on nested matrix expressions, and `x` is then kept as given.
function _or_nothing(f, x)
    try
        return f(x)
    catch err
        err isa InterruptException && rethrow()
        return nothing
    end
end

# The scalar entries of a known-size symbolic array, or `nothing` if it does not split. The
# entries of an array literal of equations are constants holding the equations.
function _scalar_entries(x)
    scalars = _or_nothing(Symbolics.scalarize, x)
    return _is_collection(scalars) ? map(unwrap_const, scalars) : nothing
end

# A single value, or the entries of a collection. A symbolic array counts as its elements.
function _as_vector(x)
    if x isa Union{SymbolicT, Symbolics.Arr}
        _is_known_array(x) || return [x]
        scalars = _scalar_entries(x)
        isnothing(scalars) && return [x]
        x = scalars
    end
    return _is_collection(x) ? vec(collect(x)) : [x]
end

# Elements of a symbolic array lack its unit metadata, so units are read from the array as
# well as from its entries (those of an array literal carry their own).
_unit_source(x, entries) = x isa Union{SymbolicT, Symbolics.Arr} ? vcat(entries, unwrap(x)) : entries

# `eqs` as a vector, with array equations and symbolic arrays of equations split into
# scalar equations. Anything else is kept as given, including the pair of equations from a
# complex `~` (discretizers read it), an equation whose sides differ in shape and one that
# cannot be split into scalars.
function _equation_vector(eqs)
    out = Any[]
    for eq in _as_vector(eqs)
        if eq isa Equation && _is_known_array(eq.lhs) && _is_known_array(eq.rhs) &&
                size(eq.lhs) == size(eq.rhs)
            scalars = _or_nothing(flatten_equation, eq)
            isnothing(scalars) ? push!(out, eq) : append!(out, scalars)
        elseif eq isa Union{SymbolicT, Symbolics.Arr} && _is_known_array(eq)
            scalars = _scalar_entries(eq)
            # An array that scalarization leaves symbolic would be split again for ever
            if !isnothing(scalars)
                append!(out, _equation_vector(scalars))
            else
                push!(out, eq)
            end
        else
            push!(out, eq)
        end
    end
    return all(eq -> eq isa Equation, out) ? Vector{Equation}(out) : map(identity, out)
end

"""
$(TYPEDEF)

A system of partial differential equations.

Each of `eqs`, `bcs`, `ivs`, `dvs`, `ps` and `analytic` may be a single value or a
collection, and is stored as a vector (`ps` left unset or `nothing` means no parameters). A
symbolic array passed directly is stored as its elements, as if they had been listed, while
one which is an entry of a list stays a single entry. In `eqs` and `bcs`, array equations
are also stored as scalar equations; other nesting, such as the pair of equations from a
complex `~`, is kept. `analytic` has one solution per entry of `dvs`. Symbolic arrays of
unknown size, and equations involving them, are stored as given.

# Fields
$(FIELDS)

# Example

```julia
using ModelingToolkit

@parameters x t
@variables u(..)
Dxx = Differential(x)^2
Dtt = Differential(t)^2
Dt = Differential(t)

#2D PDE
C=1
eq  = Dtt(u(t,x)) ~ C^2*Dxx(u(t,x))

# Initial and boundary conditions
bcs = [u(t,0) ~ 0.,# for all t > 0
       u(t,1) ~ 0.,# for all t > 0
       u(0,x) ~ x*(1. - x), #for all 0 < x < 1
       Dt(u(0,x)) ~ 0. ] #for all  0 < x < 1]

# Space and time domains
domains = [t ∈ (0.0,1.0),
           x ∈ (0.0,1.0)]

@named pde_system = PDESystem(eq,bcs,domains,[t,x],[u])
```
"""
struct PDESystem <: AbstractSystem
    "The equations which define the PDE."
    eqs::Any
    "The boundary conditions."
    bcs::Any
    "The domain for the independent variables."
    domain::Any
    "The independent variables."
    ivs::Any
    "The dependent variables."
    dvs::Any
    "The parameters."
    ps::Any
    """
    Initial conditions for variables (unknowns/observables/parameters) which can be
    changed/overridden. When constructing a numerical problem from the system.
    """
    initial_conditions::SymmapT
    """
    Type of the system.
    """
    connector_type::Any
    """
    The internal systems. These are required to have unique names.
    """
    systems::Vector
    """
    A vector of explicit symbolic expressions for the analytic solutions of each
    dependent variable. e.g. `analytic = [u(t, x) ~ a*sin(c*t) * cos(k*x)]`.
    Use [`get_analytic`](@ref) to access it.
    """
    analytic::Any
    """
    Functions for the analytic solutions of each dependent variable, given as
    `variable => function` pairs and stored as a `Dict`. Will be generated from `analytic`
    if not provided. Each function takes a `ps` argument first, an indexable of parameter
    values in the order you specified them in `ps`, followed by the arguments of the
    variable.
    e.g. `analytic_func = [u(t, x) => (ps, t, x) -> ps[1]*sin(ps[2]*t) * cos(ps[3]*x)]`.
    Use [`get_analytic_func`](@ref) to access it.
    """
    analytic_func::Any
    """
    The name of the system.
    """
    name::Symbol
    """
    A description of the system.
    """
    description::String
    """
    Metadata for the system, to be used by downstream packages.
    """
    metadata::Any
    """
    Metadata for MTK GUI.
    """
    gui_metadata::Union{Nothing, GUIMetadata}
    """
    Mapping from variable names to symbolic variables, enabling the `sys.x` accessor pattern.
    """
    var_to_name::Dict{Symbol, SymbolicT}
    @add_kwonly function PDESystem(
            eqs, bcs, domain, ivs, dvs,
            ps = SciMLBase.NullParameters();
            initial_conditions = Dict(),
            systems = [],
            connector_type = nothing,
            metadata = nothing,
            analytic = nothing,
            analytic_func = nothing,
            gui_metadata = nothing,
            eval_module = @__MODULE__,
            checks::Union{Bool, Int} = true,
            description = "",
            name
        )
        eqs = _equation_vector(eqs)
        bcs = _equation_vector(bcs)
        # `NullParameters` hides the parameters of subsystems, an empty list does not
        ps = something(ps, isempty(systems) ? SciMLBase.NullParameters() : [])
        given = (dvs, ivs, ps)
        ivs = _as_vector(ivs)
        dvs = _as_vector(dvs)
        if !(ps isa Union{SciMLBase.NullParameters, AbstractDict})
            ps = _as_vector(ps)
        end

        if checks == true || (checks & CheckUnits) > 0
            u = __get_unit_type(map(_unit_source, given, (dvs, ivs, ps))...)
            check_units(u, eqs)
        end

        if !isnothing(analytic)
            analytic = _as_vector(analytic)
            if length(analytic) != length(dvs)
                throw(ArgumentError("The number of analytic solutions must match the number of dependent variables"))
            end

            if isnothing(analytic_func)
                analytic_func = map(analytic) do eq
                    # An element of an array variable has the signature of the array
                    args = arguments(first(split_indexed_var(unwrap(eq.lhs))))
                    p = ps isa SciMLBase.NullParameters ? [] :
                        map(p -> p isa Pair ? first(p) : p, ps)
                    args = vcat(DestructuredArgs(p), args)
                    ex = Func(args, [], eq.rhs) |> toexpr
                    eq.lhs => drop_expr(
                        RuntimeGeneratedFunction(
                            eval_module, eval_module, ex
                        )
                    )
                end
            end
        end

        if !isnothing(analytic_func)
            analytic_func = analytic_func isa Dict ? analytic_func : analytic_func |> Dict
        end

        var_to_name = Dict{Symbol, SymbolicT}()
        dvs_vec = SymbolicT[unwrap(v) for v in dvs]
        collect_var_to_name!(var_to_name, dvs_vec)
        if !(ps isa SciMLBase.NullParameters)
            ps_vec = SymbolicT[unwrap(p) for p in ps]
            collect_var_to_name!(var_to_name, ps_vec)
        end

        new(
            eqs, bcs, domain, ivs, dvs, ps, initial_conditions, connector_type, systems, analytic,
            analytic_func, name, description, metadata, gui_metadata, var_to_name
        )
    end
end

function Base.getproperty(
        x::PDESystem, sym::Symbol; namespace = does_namespacing(x)
    )
    if sym == :indvars
        Base.depwarn(
            "`sys.indvars` is deprecated, please use `get_ivs(sys)`", :getproperty,
            force = true
        )
        return getfield(x, :ivs)
    elseif sym == :depvars
        Base.depwarn(
            "`sys.depvars` is deprecated, please use `get_dvs(sys)`", :getproperty,
            force = true
        )
        return getfield(x, :dvs)
    elseif hasfield(PDESystem, sym)
        return getfield(x, sym)
    end
    # Check independent variables first (IVs are not namespaced, matching System behavior)
    for iv in getfield(x, :ivs)
        if getname(unwrap(iv)) == sym
            return iv
        end
    end
    # Fall through to AbstractSystem's getvar for variable lookup (sys.x pattern)
    return wrap(getvar(x, sym; namespace = namespace))
end

# Accessor bridges: PDESystem stores dependent variables as `dvs` and independent
# variables as `ivs` (plural), whereas the AbstractSystem API expects `unknowns` and `iv`.
get_unknowns(sys::PDESystem) = getfield(sys, :dvs)
has_unknowns(::PDESystem) = true

# PDESystem stores field roles as variable metadata instead of dedicated fields.
# Return unwrapped variables to match the AbstractSystem input/output interface.
function get_inputs(sys::PDESystem)
    return filter(isinput, unwrap.(get_dvs(sys)))
end

function get_outputs(sys::PDESystem)
    return filter(x -> !isinput(x) && isoutput(x), unwrap.(get_dvs(sys)))
end

has_inputs(::PDESystem) = true
has_outputs(::PDESystem) = true

function Base.propertynames(sys::PDESystem; private = false)
    if private
        return fieldnames(PDESystem)
    else
        names = Symbol[]
        for s in get_systems(sys)
            push!(names, getname(s))
        end
        for s in get_dvs(sys)
            push!(names, getname(s))
        end
        ps = get_ps(sys)
        if !(ps isa SciMLBase.NullParameters)
            for s in ps
                hasname(s) || continue
                push!(names, getname(s))
            end
        end
        for s in get_ivs(sys)
            push!(names, getname(s))
        end
        return names
    end
end

Base.summary(prob::PDESystem) = string(nameof(typeof(prob)))
function Base.show(io::IO, ::MIME"text/plain", sys::PDESystem)
    println(io, summary(sys))
    println(io, "Equations: ", get_eqs(sys))
    println(io, "Boundary Conditions: ", get_bcs(sys))
    println(io, "Domain: ", get_domain(sys))
    println(io, "Dependent Variables: ", get_dvs(sys))
    println(io, "Independent Variables: ", get_ivs(sys))
    println(io, "Parameters: ", get_ps(sys))
    print(io, "Default Parameter Values", get_initial_conditions(sys))
    return nothing
end
