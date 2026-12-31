module MTKFMIExt

using ModelingToolkit
using SymbolicIndexingInterface: NotSymbolic, symbolic_type, parameter_index, parameter_values,
    is_parameter_timeseries, is_timeseries, Timeseries, current_time,
    get_parameter_timeseries_collection, state_values, symbolic_container
using ModelingToolkitBase: t_nounits, D_nounits
using DocStringExtensions: TYPEDEF, TYPEDFIELDS, TYPEDSIGNATURES
import ModelingToolkit as MTK
import ModelingToolkitBase as MTKBase
import SciMLBase
import DiffEqBase
import SymbolicUtils
import FMIImport as FMI
import EzXML

# Spelled as `const` rather than `t_nounits as t`, because ExplicitImports reports a
# renaming import as stale (it tracks the pre-rename name, which never appears in use).
const t = t_nounits
const D = D_nounits

"""
    fmu_status_is_error(::Val{fmi_version}, status, fnname)

Whether `status`, returned by the FMI function `fnname`, is a failure. `Val{2}` and `Val{3}`
select the status constants of the FMI version in use. A warning status is not a failure: the
standard allows the computation to continue, so it is only logged.
"""
function fmu_status_is_error end

function fmu_status_is_error(::Val{2}, status, fnname)
    status === nothing && return false
    status == FMI.fmi2StatusOK && return false
    if status == FMI.fmi2StatusWarning
        @warn "FMU function $fnname returned `fmi2StatusWarning`." maxlog = 10
        return false
    end
    return true
end

function fmu_status_is_error(::Val{3}, status, fnname)
    status === nothing && return false
    status == FMI.fmi3StatusOK && return false
    if status == FMI.fmi3StatusWarning
        @warn "FMU function $fnname returned `fmi3StatusWarning`." maxlog = 10
        return false
    end
    return true
end

"""
    @statuscheck FMI.fmiXFunction(...)

Check the status an FMI.jl function returned, where `X` is `2` or `3`. On a failing status this
frees the instance and errors, terminating it first unless the status is fatal.

Evaluates to whatever the wrapped call returned, so callers keep the extra outputs of functions
like `FMI.fmi2CompletedIntegratorStep`. Those return their status as the first element of a
tuple, which is where this looks for it.
"""
macro statuscheck(expr)
    @assert Meta.isexpr(expr, :call)
    return esc(:(checked_call!(wrapper, $(expr.args...))))
end

function checked_call!(wrapper, f::F, args...; terminate_on_error::Bool = true) where {F}
    version = fmi_version(wrapper)
    result = try
        f(args...)
    catch err
        # FMIImport throws before returning a fatal status. Only a free is safe here.
        cleanup_failed_instance!(wrapper, err; terminate = false)
        rethrow()
    end
    status = result isa Tuple ? first(result) : result
    if fmu_status_is_error(version, status, nameof(f))
        terminate = terminate_on_error && (
            version isa Val{2} ?
                status != FMI.fmi2StatusFatal && status != FMI.fmi2StatusError :
                status != FMI.fmi3StatusFatal && status != FMI.fmi3StatusError
        )
        err = ErrorException("FMU Error in $(nameof(f)): status $status")
        cleanup_failed_instance!(wrapper, err; terminate)
        throw(err)
    end
    return result
end

"""
For each FMI 2 type FMIComponent can carry as a number: the element type FMI uses for it,
and its C-level setter and getter (`(instance, vrs, nvr, values)`).
"""
const FMI2_ACCESSORS = Dict(
    :Real => (FMI.fmi2Real, FMI.fmi2SetReal, FMI.fmi2GetReal!),
    :Integer => (FMI.fmi2Integer, FMI.fmi2SetInteger, FMI.fmi2GetInteger!),
    :Boolean => (FMI.fmi2Boolean, FMI.fmi2SetBoolean, FMI.fmi2GetBoolean!),
)

"""
The FMI 3 counterpart of `FMI2_ACCESSORS`; the C-level functions take
`(instance, vrs, nvr, values, nvalues)`. FMI 3 reads and writes enumerations as `Int64`.
"""
const FMI3_ACCESSORS = Dict(
    :Float64 => (FMI.fmi3Float64, FMI.fmi3SetFloat64, FMI.fmi3GetFloat64!),
    :Float32 => (FMI.fmi3Float32, FMI.fmi3SetFloat32, FMI.fmi3GetFloat32!),
    :Int8 => (FMI.fmi3Int8, FMI.fmi3SetInt8, FMI.fmi3GetInt8!),
    :Int16 => (FMI.fmi3Int16, FMI.fmi3SetInt16, FMI.fmi3GetInt16!),
    :Int32 => (FMI.fmi3Int32, FMI.fmi3SetInt32, FMI.fmi3GetInt32!),
    :UInt8 => (FMI.fmi3UInt8, FMI.fmi3SetUInt8, FMI.fmi3GetUInt8!),
    :UInt16 => (FMI.fmi3UInt16, FMI.fmi3SetUInt16, FMI.fmi3GetUInt16!),
    :UInt32 => (FMI.fmi3UInt32, FMI.fmi3SetUInt32, FMI.fmi3GetUInt32!),
    :Int64 => (FMI.fmi3Int64, FMI.fmi3SetInt64, FMI.fmi3GetInt64!),
    :UInt64 => (FMI.fmi3UInt64, FMI.fmi3SetUInt64, FMI.fmi3GetUInt64!),
    :Boolean => (FMI.fmi3Boolean, FMI.fmi3SetBoolean, FMI.fmi3GetBoolean!),
    :Enumeration => (FMI.fmi3Int64, FMI.fmi3SetInt64, FMI.fmi3GetInt64!),
)

function fmi_kind(::FMI.FMU2, mv)
    mv.Real === nothing || return :Real
    (mv.Integer === nothing && mv.Enumeration === nothing) || return :Integer
    mv.Boolean === nothing || return :Boolean
    return :String
end

fmi_kind(::FMI.FMU3, mv) = Symbol(chopprefix(string(nameof(typeof(mv))), "fmi3Variable"))
fmi_key(fmu, mv) = (fmi_kind(fmu, mv), mv.valueReference)

real_kind(::FMI.FMU2) = :Real
real_kind(::FMI.FMU3) = :Float64
accessor_table(::FMI.FMU2) = FMI2_ACCESSORS
accessor_table(::FMI.FMU3) = FMI3_ACCESSORS

causality_codes(::FMI.FMU2) =
    FMI.fmi2CausalityInput, FMI.fmi2CausalityOutput, FMI.fmi2CausalityParameter
causality_codes(::FMI.FMU3) =
    FMI.fmi3CausalityInput, FMI.fmi3CausalityOutput, FMI.fmi3CausalityParameter

const FMIReference = Tuple{Symbol, UInt32}

"""
    $(TYPEDEF)

Value references grouped by FMI type, with each group's positions in the MTK buffer.
"""
struct TypedValueGroup{T, S, G}
    kind::Symbol
    positions::Vector{Int}
    vrs::Vector{UInt32}
    set::S
    get!::G
    buf::Vector{T}
end

struct TypedValueReferences
    groups::Vector{TypedValueGroup}
end

function TypedValueReferences(keys::Vector{FMIReference}, accessors)
    kinds = first.(keys)
    vrs = last.(keys)
    groups = TypedValueGroup[]
    for kind in unique(kinds)
        positions = findall(==(kind), kinds)
        group_vrs = vrs[positions]
        T, set, get! = accessors[kind]
        push!(groups, TypedValueGroup(kind, positions, group_vrs, set, get!, zeros(T, length(group_vrs))))
    end
    return TypedValueReferences(groups)
end

function clone_refs(refs::TypedValueReferences)
    groups = TypedValueGroup[]
    for g in refs.groups
        push!(groups, TypedValueGroup(g.kind, g.positions, g.vrs, g.set, g.get!, similar(g.buf)))
    end
    return TypedValueReferences(groups)
end

to_fmi(::Type{T}, x) where {T <: AbstractFloat} = T(x)
to_fmi(::Type{T}, x) where {T <: Integer} = round(T, x)

is_wide_integer(kind) = kind in (:Int64, :UInt64)

const FMI_EXACT_INT_BOUND = Int64(maxintfloat(Float64))

function checked_fmi_integer(x::Real, kind::String, variable::String)
    bound = FMI_EXACT_INT_BOUND
    lower = kind == "UInt64" ? 0 : -bound
    if !(isinteger(x) && lower <= x <= bound)
        throw(ArgumentError(lazy"FMI 3 $kind variable $variable has value $x outside the supported integer range [$lower, $bound]."))
    end
    return Float64(x)
end

@register_symbolic checked_fmi_integer(x::Real, kind::String, variable::String)

"""
    $(TYPEDSIGNATURES)

Whether a model variable changes only at events: every non-float variable, and a float one the FMU
declares `discrete`. A Model Exchange FMU accepts a new value for such an input only in
Event Mode.
"""
is_discrete(fmu::FMI.FMU2, mv) =
    fmi_kind(fmu, mv) !== :Real || mv.variability == FMI.fmi2VariabilityDiscrete
is_discrete(fmu::FMI.FMU3, mv) =
    !(fmi_kind(fmu, mv) in (:Float64, :Float32)) || mv.variability == FMI.fmi3VariabilityDiscrete

is_tunable(fmu::FMI.FMU2, mv) = mv.variability == FMI.fmi2VariabilityTunable
is_tunable(fmu::FMI.FMU3, mv) = mv.variability == FMI.fmi3VariabilityTunable

struct ParameterSplit
    positions::Vector{Int}
    tunable::TypedValueReferences
end

function ParameterSplit(refs::Vector{FMIReference}, tunable::AbstractVector{Bool}, accessors)
    positions = findall(tunable)
    return ParameterSplit(positions, TypedValueReferences(refs[positions], accessors))
end
clone_parameter_split(ps::ParameterSplit) = ParameterSplit(ps.positions, clone_refs(ps.tunable))

"""
    $(TYPEDEF)

The inputs of a Model Exchange FMU, split into those that may change continuously and
those that change only at events.

# Fields

$(TYPEDFIELDS)
"""
struct InputSplit
    """
    Positions of the continuous inputs in the full input vector.
    """
    continuous_positions::Vector{Int}
    continuous::TypedValueReferences
    """
    Positions of the discrete inputs in the full input vector.
    """
    discrete_positions::Vector{Int}
    discrete::TypedValueReferences
    """
    The full input vector as last written to the FMU, to tell when a discrete input changed.
    """
    last::Vector{Float64}
end

function InputSplit(refs, discrete, accessors)
    cpos, dpos = findall(!, discrete), findall(discrete)
    return InputSplit(
        cpos, TypedValueReferences(refs[cpos], accessors), dpos, TypedValueReferences(refs[dpos], accessors),
        fill(NaN, length(refs))
    )
end
clone_input_split(is::InputSplit) = InputSplit(
    is.continuous_positions, clone_refs(is.continuous),
    is.discrete_positions, clone_refs(is.discrete),
    fill(NaN, length(is.last))
)

"""
    $(TYPEDSIGNATURES)

How many continuous event indicators a Model Exchange wrapper returns after the
derivatives and outputs.
"""
number_of_events(fmu) = Int(something(FMI.getNumberOfEventIndicators(fmu), 0))

"""
    $(TYPEDSIGNATURES)

Write `values` to `wrapper.instance` with one typed FMI call per group.
"""
function _prepare_fmi_values(g::TypedValueGroup{T}, values) where {T}
    positions = g.positions
    if values isa Vector{T} && length(positions) == length(values)
        return values
    end
    buf = g.buf
    @inbounds for j in eachindex(positions)
        buf[j] = to_fmi(T, values[positions[j]])
    end
    return buf
end

function _set_group!(wrapper, version, g::TypedValueGroup, values; terminate_on_error::Bool = true)
    converted = try
        _prepare_fmi_values(g, values)
    catch err
        cleanup_failed_instance!(wrapper, err; terminate = terminate_on_error)
        rethrow()
    end
    vrs = g.vrs
    n = Csize_t(length(vrs))
    if version isa Val{2}
        checked_call!(wrapper, g.set, wrapper.instance, vrs, n, converted; terminate_on_error)
    else
        checked_call!(wrapper, g.set, wrapper.instance, vrs, n, converted, n; terminate_on_error)
    end
    return nothing
end

function set_values!(wrapper, refs::TypedValueReferences, values; terminate_on_error::Bool = true)
    version = fmi_version(wrapper)
    for g in refs.groups
        _set_group!(wrapper, version, g, values; terminate_on_error)
    end
    return
end

function _get_group!(out, wrapper, version, g::TypedValueGroup{T}) where {T}
    positions = g.positions
    vrs = g.vrs
    values = out isa Vector{T} && length(positions) == length(out) ? out : g.buf
    n = Csize_t(length(vrs))
    if version isa Val{2}
        checked_call!(wrapper, g.get!, wrapper.instance, vrs, n, values)
    else
        checked_call!(wrapper, g.get!, wrapper.instance, vrs, n, values, n)
    end
    values === out && return nothing
    kind = g.kind
    wide = is_wide_integer(kind)
    try
        for (j, i) in enumerate(positions)
            native = values[j]
            if wide && !(-FMI_EXACT_INT_BOUND <= native <= FMI_EXACT_INT_BOUND)
                key = (kind, vrs[j])
                variable = first(mv.name for mv in wrapper.fmu.modelDescription.modelVariables if fmi_key(wrapper.fmu, mv) == key)
                checked_fmi_integer(native, string(kind), variable)
            end
            value = Float64(native)
            T !== Int64 || value == native || throw(ArgumentError(lazy"FMI value $native for $(kind) reference $(vrs[j]) cannot be represented exactly as Float64."))
            out[i] = value
        end
    catch err
        cleanup_failed_instance!(wrapper, err; terminate = true)
        rethrow()
    end
    return nothing
end

"""
    $(TYPEDSIGNATURES)

Read the variables in `refs` from `wrapper.instance` into `out` with one typed FMI call per group.
"""
function get_values!(out, wrapper, refs::TypedValueReferences)
    version = fmi_version(wrapper)
    for g in refs.groups
        _get_group!(out, wrapper, version, g)
    end
    return out
end

"""
    $(TYPEDSIGNATURES)

A component that wraps an FMU loaded via FMI.jl. The FMI version (2 or 3) should be
provided as a `Val` to the function. Supports Model Exchange and CoSimulation FMUs.
Continuous states must be `FMI.fmi2Real` or `FMI.fmi3Float64`. FMI 2 Real, Integer,
Enumeration and Boolean ports and parameters and FMI 3 Float32, Float64, Int8, Int16, Int32,
UInt8, UInt16, UInt32, Boolean and exactly representable Enumeration values are carried
as `Float64`. FMI 3 Int64 and UInt64 ports and parameters support integral values in
`[-2^53, 2^53]` and `[0, 2^53]` respectively. Supply integer values to check this limit
before any conversion to floating point. String, binary and clock variables are omitted
with a warning.

Model Exchange supports state, time, accepted-step and discrete input events. Discrete
outputs are updated at events. An FMU without continuous states gets a placeholder state.
After a solve with FMI events or supplied solver callbacks that change the FMU's states,
inputs, or parameters, continuous outputs other than the FMU's states are replayed at saved
times, including saved sides of events. Use `saveat` to request additional times.
Use a finite-difference solver option such as `Rodas5P(autodiff = AutoFiniteDiff())` for
solvers that need derivatives through a Model Exchange FMU.

Parameters default to their FMU start values. By default, supply continuous state values
in the problem map or determine them with initialization equations on the system or problem.
A Co-Simulation FMU accepts initial values only for states with a start value. It computes
states declared with `initial = "calculated"` itself. Hierarchical names such as
`namespace.variable` become `namespace__variable`.

For FMI 3 Co-Simulation, a successful step without early return completes the requested
communication point even if the FMU reports a different internal time. Early return is
unsupported.

# Keyword Arguments

- `fmu`: The FMU loaded via `FMI.loadFMU`.
- `tolerance`: The tolerance to provide to the FMU. Not used for v3 FMUs since it is not
  supported by FMI.jl.
- `communication_step_size`: The periodic interval at which communication with CoSimulation
  FMUs will occur, converted to `Float64`. Required for Co-Simulation. Variable-step FMUs
  can take a shorter final step. Fixed-step FMUs take full steps and hold the last sample
  through any remaining interval.
- `reinitializealg`: The DAE initialization algorithm to use for the callback managing the
  FMU. For CoSimulation FMUs whose states/outputs are used in algebraic equations of the
  system, this needs to be an algorithm that will solve for the new algebraic variables.
  For example, `OrdinaryDiffEqCore.BrownFullBasicInit()`.
- `stop_time`: An optional hard limit passed to the Co-Simulation FMU at initialization.
  The native experiment stop time is undefined when `stop_time` is omitted or `NaN`.
  Communication ends at the solve endpoint or
  an earlier explicit limit. The host solve continues to its endpoint using the last FMU
  sample.
- `fmu_initial_states`: If `true`, the FMU's computed initial states are used as default
  equations for states without a problem-map value. Leave this off when supplying
  initialization equations that determine those states, since both sets of equations
  would constrain the initialization.
- `type`: Either `:ME` or `:CS` depending on whether `fmu` is a Model Exchange or
  CoSimulation FMU respectively.
- `name`: The name of the system.
"""
function MTK.FMIComponent(
        ::Val{Ver}; fmu = nothing, tolerance = 1.0e-6,
        communication_step_size = nothing, reinitializealg = nothing,
        stop_time = nothing, fmu_initial_states = false, type, name
    ) where {Ver}
    if Ver != 2 && Ver != 3
        throw(ArgumentError("FMI Version must be `2` or `3`"))
    end
    if type == :CS
        if communication_step_size === nothing
            throw(ArgumentError("`communication_step_size` must be specified for Co-Simulation FMUs."))
        end
        communication_step_size = communication_step_size isa Real ? Float64(communication_step_size) : NaN
        if !(isfinite(communication_step_size) && communication_step_size > 0)
            throw(ArgumentError("`communication_step_size` must be positive and finite for Co-Simulation FMUs."))
        end
    end
    md = fmu.modelDescription
    model_variables = Dict{FMIReference, Vector{eltype(md.modelVariables)}}()
    for mv in md.modelVariables
        push!(get!(() -> eltype(md.modelVariables)[], model_variables, fmi_key(fmu, mv)), mv)
    end
    function port_keys(causality)
        return unique(FMIReference[fmi_key(fmu, mv) for mv in md.modelVariables if mv.causality == causality])
    end
    input_causality, output_causality, parameter_causality = causality_codes(fmu)
    output_keys = port_keys(output_causality)
    state_keys = [(real_kind(fmu), vr) for vr in md.stateValueReferences]
    value_references = Dict{Any, FMIReference}()
    # defaults
    defs = Dict()
    # unknowns of the system
    states = []
    # differential variables of the system
    # this is a subset of `states` in the case where the FMU has multiple names for
    # the same value reference.
    diffvars = []
    # variables that are derivatives of diffvars
    dervars = []
    # observed equations
    observed = Equation[]
    # need to separate observed equations for duplicate derivative variables
    # since they aren't included in CS FMUs
    der_observed = Equation[]

    # parse states, in the order of the model description (`ModelStructure/Derivatives`
    # in FMI 2, `ContinuousStateDerivative` in FMI 3): the FMU's continuous-state functions
    # are positional, and `__mtk_internal_u` below is passed to them in this order.
    # A state the FMU also lists as an output is tagged as an output here rather than
    # declared again when the outputs are parsed.
    output_key_set = Set(output_keys)
    fmi_variables_to_mtk_variables!(
        fmu, model_variables, state_keys,
        value_references, diffvars, states, observed;
        postprocess_variable = (v, vr) -> vr in output_key_set ?
            MTKBase.setoutput(v, true) : v
    )
    # create a symbolic variable __mtk_internal_u to pass to the relevant registered
    # functions as the state vector
    if isempty(diffvars)
        # no differential variables
        __mtk_internal_u = Float64[]
    elseif type == :ME
        # to avoid running into `structural_simplify` warnings about array variables
        # and some unfortunate circular dependency issues, ME FMUs use an array of
        # symbolics instead. This is also not worse off in performance
        # because the former approach would allocate anyway.
        # TODO: Can we avoid an allocation here using static arrays?
        __mtk_internal_u = copy(diffvars)
    elseif type == :CS
        # CS FMUs do their own independent integration in a periodic callback, so their
        # unknowns are discrete variables in the `ODESystem`. A default of `missing` allows
        # them to be solved for during initialization.
        @discretes __mtk_internal_u(t)[1:length(diffvars)] = missing [guess = diffvars]
        push!(observed, __mtk_internal_u ~ copy(diffvars))
    end

    # parse derivatives of states, in the order of the model description: the FMU returns
    # all derivatives at once, in that order, whatever order their references are given in.
    # The variables passed to `postprocess_variable` haven't been differentiated yet, so they
    # should match one variable in states. That's the one this is the derivative of, and we
    # keep track of this ordering
    derivative_order = []
    function derivative_order_postprocess(var, _)
        idx = findfirst(isequal(var), states)
        idx === nothing || push!(derivative_order, states[idx])
        return var
    end
    derivative_keys = [(real_kind(fmu), vr) for vr in md.derivativeValueReferences]
    fmi_variables_to_mtk_variables!(
        fmu, model_variables, derivative_keys,
        value_references, dervars, states, der_observed;
        postprocess_variable = derivative_order_postprocess
    )
    @assert length(derivative_order) == length(dervars)

    # parse the inputs to the FMU
    inputs = []
    fmi_variables_to_mtk_variables!(
        fmu, model_variables, port_keys(input_causality),
        value_references, inputs, states, observed; postprocess_variable = (v, _) -> MTKBase.setinput(
            v, true
        )
    )
    # create a symbolic variable for the input buffer
    function checked_transport(var)
        key = value_references[var]
        kind = first(key)
        is_wide_integer(kind) || return var
        return SymbolicUtils.unwrap(checked_fmi_integer(Num(var), string(kind), first(model_variables[key]).name))
    end
    __mtk_internal_x = map(checked_transport, inputs)
    if isempty(__mtk_internal_x)
        __mtk_internal_x = Float64[]
    end

    # parse the outputs of the FMU
    outputs = []
    fmi_variables_to_mtk_variables!(
        fmu, model_variables, setdiff(output_keys, state_keys),
        value_references, outputs, states, observed; postprocess_variable = (v, _) -> MTKBase.setoutput(
            v, true
        )
    )
    # A Model Exchange FMU's discrete outputs change only at events, which can depend on
    # discrete state inside the FMU that the system cannot see. They are kept as discrete
    # variables, set when the system starts and after every FMU event, so a solution
    # reports what the FMU said during the solve rather than asking a fresh instance.
    discrete_outputs = []
    is_discrete_port(v) = is_discrete(fmu, first(model_variables[value_references[v]]))
    if type == :ME
        discrete_outputs = filter(is_discrete_port, outputs)
        outputs = filter(!is_discrete_port, outputs)
        if !isempty(discrete_outputs)
            @discretes __mtk_internal_do(t)[1:length(discrete_outputs)] = missing [guess = zeros(length(discrete_outputs))]
            push!(observed, __mtk_internal_do ~ discrete_outputs)
        end
    end

    # create the output buffer. This is only required for CoSimulation to pass it to
    # the callback affect
    if type == :CS
        if isempty(outputs)
            __mtk_internal_o = Float64[]
        else
            @discretes __mtk_internal_o(t)[1:length(outputs)] = missing [guess = zeros(length(outputs))]
            push!(observed, __mtk_internal_o ~ outputs)
        end
    end

    # parse the parameters
    params = []
    # multiple names for the same parameter are treated as parameter dependencies.
    parameter_dependencies = Equation[]
    fmi_variables_to_mtk_variables!(
        fmu, model_variables, port_keys(parameter_causality), value_references,
        params, [], parameter_dependencies, defs; parameters = true
    )
    # create a symbolic variable for the parameter buffer
    __mtk_internal_p = map(checked_transport, params)
    if isempty(__mtk_internal_p)
        __mtk_internal_p = Float64[]
    end

    state_value_references = UInt32[last(value_references[var]) for var in diffvars]
    output_value_references = FMIReference[value_references[var] for var in outputs]
    discrete_output_value_references = FMIReference[value_references[var] for var in discrete_outputs]
    input_value_references = FMIReference[value_references[var] for var in inputs]
    param_value_references = FMIReference[value_references[var] for var in params]
    discrete_inputs = Bool[is_discrete_port(var) for var in inputs]
    is_tunable_param(v) = is_tunable(fmu, first(model_variables[value_references[v]]))
    tunable_params = Bool[is_tunable_param(var) for var in params]

    # create a parameter for the instance wrapper
    # this manages the creation and deallocation of FMU instances
    buffer_length = length(diffvars) + length(outputs) + length(discrete_outputs) +
        number_of_events(fmu)
    if Ver == 2
        @parameters (wrapper::FMI2InstanceWrapper)(..)[1:buffer_length] = FMI2InstanceWrapper(
            fmu, state_value_references, output_value_references,
            param_value_references, tunable_params, input_value_references, discrete_inputs, tolerance,
            discrete_output_value_references
        )
    else
        @parameters (wrapper::FMI3InstanceWrapper)(..)[1:buffer_length] = FMI3InstanceWrapper(
            fmu, state_value_references,
            output_value_references, param_value_references, tunable_params, input_value_references, discrete_inputs,
            discrete_output_value_references
        )
    end

    if fmu_initial_states && !isempty(diffvars)
        @parameters (initial_states::FMUInitialStates)(..)[1:length(diffvars)] = FMUInitialStates(type)
        initial_states_expr = initial_states(wrapper, __mtk_internal_x, __mtk_internal_p, t)
        for (i, var) in enumerate(diffvars)
            defs[var] = initial_states_expr[i]
        end
    end

    # any additional initialization equations for the system
    initialization_eqs = Equation[]
    continuous_events = MTKBase.SymbolicContinuousCallback[]
    discrete_events = MTKBase.SymbolicDiscreteCallback[]

    if type == :ME
        # the wrapper is a callable struct which returns the state derivative and
        # output values
        # symbolic expression for calling the wrapper
        call_expr = wrapper(__mtk_internal_u, __mtk_internal_x, __mtk_internal_p, t)

        # differential and observed equations
        diffeqs = Equation[]
        for (i, var) in enumerate(dervars)
            push!(diffeqs, var ~ call_expr[i])
        end
        for (var, dervar) in zip(derivative_order, dervars)
            push!(diffeqs, D(var) ~ dervar)
        end
        # The event functions below need a continuous callback, which ModelingToolkit
        # cannot compile for a system with no unknowns. An FMU with no continuous states
        # gets one placeholder state that never changes, so it can run on its own. It is
        # marked irreducible because `mtkcompile` otherwise removes a constant state.
        if isempty(diffvars)
            placeholder = only(@variables __mtk_internal_placeholder(t) = 0.0 [irreducible = true])
            push!(diffeqs, D(placeholder) ~ 0)
            push!(states, placeholder)
        end

        # the discrete outputs take their first values from the FMU during initialization
        offset = length(dervars) + length(outputs)
        for i in eachindex(discrete_outputs)
            push!(initialization_eqs, __mtk_internal_do[i] ~ call_expr[offset + i])
        end
        discrete_modified = isempty(discrete_outputs) ? (;) :
            (; discrete_outputs = __mtk_internal_do)

        # event functions: the FMU's event indicators. A zero crossing runs the FMU's event iteration.
        offset += length(discrete_outputs)
        event_vars = [
            only(@variables $(Symbol(:__mtk_internal_event_, k))(t))
                for k in 1:number_of_events(fmu)
        ]
        for (k, var) in enumerate(event_vars)
            push!(diffeqs, var ~ call_expr[offset + k])
            push!(states, var)
        end
        me_observed = (; wrapper, inputs = __mtk_internal_x, params = __mtk_internal_p)
        me_modified = (; (isempty(diffvars) ? (;) : (; states = diffvars))..., discrete_modified...)
        finalize_observed = (; wrapper)
        initialize_observed = (; me_observed..., state_values = __mtk_internal_u)
        initialize_modified = discrete_modified
        if !isempty(outputs)
            # Each run gets its own `__mtk_internal_run`, independent of the Event Mode
            # epoch counter `__mtk_internal_epoch`, so arbitrarily many events cannot alias
            # another solve's samples. A saved phase distinguishes coincident saves within one epoch.
            @variables __mtk_internal_run(t) = 0.0 [irreducible = true, observed_sentinel = NaN]
            @variables __mtk_internal_epoch(t) = 0.0 [irreducible = true, observed_sentinel = NaN]
            @variables __mtk_internal_phase(t) = 0.0 [irreducible = true, observed_sentinel = NaN]
            @parameters (me_outputs::MEOutputs)(..)[1:length(outputs)] = MEOutputs(length(outputs))
            push!(states, __mtk_internal_run, __mtk_internal_epoch, __mtk_internal_phase)
            push!(
                diffeqs,
                D(__mtk_internal_run) ~ 0, D(__mtk_internal_epoch) ~ 0, D(__mtk_internal_phase) ~ 0
            )
            output_expr = me_outputs(
                wrapper, __mtk_internal_u, __mtk_internal_x, __mtk_internal_p, t,
                __mtk_internal_run, __mtk_internal_epoch, __mtk_internal_phase
            )
            for (i, var) in enumerate(outputs)
                push!(diffeqs, var ~ output_expr[i])
            end
            me_observed = (;
                me_observed..., state_values = __mtk_internal_u,
                run_id = __mtk_internal_run, event_epoch = __mtk_internal_epoch,
                observation_phase = __mtk_internal_phase,
            )
            me_modified = (; me_modified..., epoch = __mtk_internal_epoch, phase = __mtk_internal_phase)
            initialize_observed = (;
                initialize_observed..., run_id = __mtk_internal_run,
                event_epoch = __mtk_internal_epoch, observation_phase = __mtk_internal_phase,
            )
            initialize_modified = (;
                initialize_modified..., run = __mtk_internal_run,
                epoch = __mtk_internal_epoch, phase = __mtk_internal_phase,
            )
            finalize_observed = me_observed

        end
        for (k, var) in enumerate(event_vars)
            affect = MTKBase.ImperativeAffect(
                fmiMEEvent!; prepare = prepare_me_affect, observed = me_observed, modified = me_modified, ctx = true
            )
            push!(
                continuous_events, MTKBase.SymbolicContinuousCallback(
                    [var ~ 0], affect; affect_neg = affect, rootfind = SciMLBase.RightRootFind, reinitializealg
                )
            )
        end
        isempty(discrete_outputs) || push!(params, __mtk_internal_do)

        @parameters (step_due::MEStepDue)(..) = MEStepDue()
        push!(params, step_due)
        initialize_affect = MTKBase.ImperativeAffect(
            fmiMEInitialize!; prepare = prepare_me_affect, observed = initialize_observed, modified = initialize_modified
        )
        finalize_affect = MTKBase.ImperativeAffect(
            fmiMEFinalize!; prepare = prepare_me_affect, observed = finalize_observed,
            modified = isempty(outputs) ? (;) : (; phase = __mtk_internal_phase)
        )
        step_affect = MTKBase.ImperativeAffect(
            fmiMEEvent!; prepare = prepare_me_step, observed = me_observed, modified = me_modified
        )
        instance_management_callback = MTKBase.SymbolicDiscreteCallback(
            step_due(wrapper, __mtk_internal_u, __mtk_internal_x, __mtk_internal_p, t) > 0.5,
            step_affect; initialize = initialize_affect, finalize = finalize_affect, reinitializealg
        )

        isempty(outputs) || push!(params, me_outputs)
        push!(params, wrapper)
        append!(observed, der_observed)
    elseif type == :CS
        experiment_stop = Float64(something(stop_time, NaN))
        native_stop = isnan(experiment_stop) ? nothing : experiment_stop
        _functor = CSFunctor(length(output_value_references), native_stop, communication_step_size)
        @parameters (functor::CSFunctor)(..)[1:length(__mtk_internal_o)] = _functor
        # for co-simulation, we need to ensure the output buffer is solved for
        # during initialization
        for (i, x) in enumerate(collect(__mtk_internal_o))
            push!(
                initialization_eqs,
                x ~ functor(
                    wrapper, __mtk_internal_u, __mtk_internal_x, __mtk_internal_p, t
                )[i]
            )
        end

        diffeqs = Equation[]

        # use `ImperativeAffect` for instance management here
        cb_observed = (;
            inputs = __mtk_internal_x, params = __mtk_internal_p, t, wrapper, functor,
        )
        cb_modified = (;)
        # modify the outputs if present
        if symbolic_type(__mtk_internal_o) != NotSymbolic()
            cb_modified = (cb_modified..., outputs = __mtk_internal_o)
        end
        # modify the continuous state if present
        if symbolic_type(__mtk_internal_u) != NotSymbolic()
            cb_modified = (cb_modified..., states = __mtk_internal_u)
        end
        initialize_affect = MTKBase.ImperativeAffect(
            fmiCSInitialize!; observed = cb_observed,
            modified = cb_modified
        )
        finalize_affect = MTKBase.ImperativeAffect(fmiFinalize!; observed = (; wrapper))
        # the callback affect performs the stepping
        step_affect = MTKBase.ImperativeAffect(
            fmiCSStep!; observed = cb_observed, modified = cb_modified
        )
        @parameters (step_due::CSStepDue)(..) = CSStepDue()
        push!(params, step_due)
        instance_management_callback = MTKBase.SymbolicDiscreteCallback(
            step_due(functor, t) > 0.5, step_affect; initialize = initialize_affect,
            finalize = finalize_affect, reinitializealg
        )

        # guarded in case there are no outputs/states and the variable is `[]`.
        symbolic_type(__mtk_internal_o) == NotSymbolic() || push!(params, __mtk_internal_o)
        symbolic_type(__mtk_internal_u) == NotSymbolic() || push!(params, __mtk_internal_u)

        push!(params, wrapper, functor)
    end

    # added last: the branches above copy `params` as the FMU's own parameter values
    fmu_initial_states && !isempty(diffvars) && push!(params, initial_states)
    eqs = [observed; diffeqs]
    bindings = [eq.lhs => eq.rhs for eq in parameter_dependencies]
    return System(
        eqs, t, states, params; bindings, initial_conditions = defs,
        discrete_events = [instance_management_callback; discrete_events], continuous_events, name,
        initialization_eqs
    )
end

"""
    $(TYPEDSIGNATURES)

A symbolic variable is created for every FMU variable name associated with an entry in
`keys`. The typed value reference is stored in `value_references`. For aliases, the
symbolic variable for the first name is pushed
to `truevars`. All of the created symbolic variables are pushed to `allvars`. Observed
equations equating identical variables are pushed to `obseqs`. `defs` is a dictionary of
defaults.

# Keyword Arguments
- `parameters`: A boolean indicating whether to use `@parameters` for the symbolic
  variables instead of `@variables`.
- `postprocess_variable`: A function of the created variable and its value reference, applied to each created variable that should
  return the updated variable. This is useful to add metadata to variables.
"""
function fmi_variables_to_mtk_variables!(
        fmu, model_variables, keys,
        value_references::AbstractDict, truevars, allvars,
        obseqs, defs = Dict(); parameters = false, postprocess_variable = (v, _) -> v
    )
    for valRef in keys
        records = model_variables[valRef]
        varnames = [mv.name for mv in records]
        kind = first(valRef)
        if !haskey(accessor_table(fmu), kind)
            @warn "FMU variable $(join(varnames, ", ")) is not numeric and is left out of the component."
            continue
        end
        stateT = is_wide_integer(kind) ? accessor_table(fmu)[kind][1] : Float64
        snames = Symbol[]
        ders = Int[]
        for name in varnames
            sname, der = parseFMIVariableName(name)
            push!(snames, sname)
            push!(ders, der)
        end
        if parameters
            vars = [
                postprocess_variable(SymbolicUtils.unwrap(only(@parameters $sname::stateT)), valRef)
                    for sname in snames
            ]
        else
            vars = [
                postprocess_variable(SymbolicUtils.unwrap(only(@variables $sname(t)::stateT)), valRef)
                    for sname in snames
            ]
        end
        for i in eachindex(vars)
            der = ders[i]
            vars[i] = SymbolicUtils.unwrap(vars[i])
            for j in 1:der
                vars[i] = D(vars[i])
            end
            vars[i] = MTKBase.default_toterm(vars[i])
        end
        for i in eachindex(vars)
            if i == 1
                push!(truevars, vars[i])
            else
                push!(obseqs, vars[i] ~ vars[1])
            end
            value_references[vars[i]] = valRef
        end
        append!(allvars, vars)
        if parameters
            defval = FMI.getStartValue(first(records))
            if is_wide_integer(kind)
                defval === nothing || checked_fmi_integer(defval, string(kind), first(varnames))
                defs[vars[1]] = defval
            elseif defval isa Integer && Float64(defval) != defval
                throw(ArgumentError(lazy"The start value of FMU parameter $(first(varnames)) cannot be represented exactly as Float64."))
            else
                defs[vars[1]] = defval isa Number ? Float64(defval) : defval
            end
        end
    end
    return
end

"""
    $(TYPEDSIGNATURES)

Parse the string name of an FMI variable into a `Symbol` name for the corresponding
MTK variable. Return the `Symbol` name and the number of times it is differentiated.
"""
function parseFMIVariableName(name::AbstractString)
    name = replace(name, "." => "__")
    der = 0
    if startswith(name, "der(")

        # account for multi-dimensional array variable derivatives, e.g. der(x[1,2], 2)
        array_variable_pattern = r"\[\d+?,\d+?\]"
        patternmatches = match(array_variable_pattern, name)
        if (patternmatches !== nothing)
            safe_array_index_str = replace(String(patternmatches.match), "," => "_")
            safe_name = replace(name, array_variable_pattern => safe_array_index_str)
        else
            safe_name = name
        end


        idx = findfirst(',', safe_name)
        if idx === nothing
            name = @view name[5:(end - 1)]
            der = 1
        else

            der = parse(Int, @view name[(idx + 1):(end - 1)])
            name = @view name[5:(idx - 1)]
        end
    end
    return Symbol(name), der
end

struct MENativeBoundary
    key::NTuple{3, Float64}
    slot::Int
    inputs::Vector{Float64}
end

const MELazySample = Tuple{Vector{Float64}, Vector{Float64}, Vector{Float64}, Vector{Float64}}

struct MEInitPoint
    time::Float64
    states::Vector{Float64}
    inputs::Vector{Float64}
    params::Vector{Float64}
end

struct MEPreAffectPending{O, P}
    pre_len::Int
    before::MENativeBoundary
    pre_ord_params::P
    pre_inputs::Vector{Float64}
    pre_params::Vector{Float64}
    pre_states::Vector{Float64}
    pre_t::Float64
    o::O
end

mutable struct MEOutputHistory
    run_id::Int
    sol_t::WeakRef
    samples::Union{Nothing, Dict{NTuple{3, Float64}, Vector{Float64}}}
    lazy_samples::Union{Nothing, Dict{NTuple{3, Float64}, MELazySample}}
    init_point::Union{Nothing, MEInitPoint}
    pending_pre_affect::Any
    next_saved::Int
    active::Bool
    eventful::Bool
    native_affect_ran::Bool
    retained_restart::Bool
    finalized_len::Int
    finalized_u1::WeakRef
    native_boundary::Union{Nothing, MENativeBoundary}
    native_affect_depth::Int
    manual_boundaries::Dict{Int, MENativeBoundary}
    pending_params::Any
    flush_pending!::Any
    tracked::Bool
    saw_save_hook::Bool
    start_slot::Int
    last_epoch::Float64
    last_neg_phase::Float64
    live_epoch::Float64
    live_phase::Float64
end

function MEOutputHistory(run_id::Int, sol_t)
    return MEOutputHistory(
        run_id, WeakRef(sol_t), Dict{NTuple{3, Float64}, Vector{Float64}}(), nothing, nothing, nothing, 1, false,
        false, false, false, 0, WeakRef(nothing), nothing, 0, Dict{Int, MENativeBoundary}(),
        nothing, nothing, true, false, 1, NaN, 0.0, 0.0, 0.0
    )
end

has_me_output_history(history::MEOutputHistory) = history.eventful || history.native_affect_ran

mutable struct MEOwnerBox
    sol_t::WeakRef
    histories::Vector{MEOutputHistory}
    dead::Bool
end

function MEOwnerBox(sol_t)
    box = MEOwnerBox(WeakRef(sol_t), MEOutputHistory[], false)
    # Register one finalizer per owned time vector; only mark dead here so
    # `prune_dead_owners!` retires both sample payloads and `archive.histories` entries safely.
    finalizer(_ -> (box.dead = true; nothing), sol_t)
    return box
end

mutable struct MEOutputArchive
    next_run_id::Int
    active_run_id::Int
    histories::Dict{Int, MEOutputHistory}
    owners::Vector{MEOwnerBox}
end

MEOutputArchive() = MEOutputArchive(0, 0, Dict{Int, MEOutputHistory}(), MEOwnerBox[])

function has_untracked_eventful_history(archive::MEOutputArchive)
    return any(archive.owners) do box
        !box.dead && box.sol_t.value !== nothing &&
            any(h -> !h.tracked && has_me_output_history(h), box.histories)
    end
end

function _in_fd_band(abs_dt::Float64, scale::Float64)
    scale > 0.0 || return false
    fwd_step = sqrt(eps(Float64)) * scale
    cen_step = cbrt(eps(Float64)) * scale
    return (0.5 * fwd_step <= abs_dt <= 2.0 * fwd_step) ||
        (0.5 * cen_step <= abs_dt <= 2.0 * cen_step)
end

function active_me_history(wrapper)
    id = wrapper.archive.active_run_id
    return id > 0 ? get(wrapper.archive.histories, id, nothing) : nothing
end

function _retire_box!(archive::MEOutputArchive, box::MEOwnerBox)
    for h in box.histories
        h.samples = nothing
        h.lazy_samples = nothing
        h.init_point = nothing
        h.pending_pre_affect = nothing
        h.pending_params = nothing
        h.flush_pending! = nothing
        empty!(h.manual_boundaries)
        delete!(archive.histories, h.run_id)
    end
    empty!(box.histories)
    return nothing
end

function prune_dead_owners!(archive::MEOutputArchive)
    filter!(archive.owners) do box
        if box.dead || box.sol_t.value === nothing
            _retire_box!(archive, box)
            return false
        end
        return true
    end
    return nothing
end

function find_sol_box(archive::MEOutputArchive, sol_t)
    prune_dead_owners!(archive)
    for box in archive.owners
        box.sol_t.value === sol_t && return box
    end
    return nothing
end

function find_sol_history(wrapper, sol_t)
    box = find_sol_box(wrapper.archive, sol_t)
    return box === nothing || isempty(box.histories) ? nothing : last(box.histories)
end

function allocate_me_history!(wrapper, sol_t; erase_prior = false)
    archive = wrapper.archive
    box = find_sol_box(archive, sol_t)
    if box === nothing
        box = MEOwnerBox(sol_t)
        push!(archive.owners, box)
    elseif erase_prior
        _retire_box!(archive, box)
    end
    run_id = archive.next_run_id += 1
    history = MEOutputHistory(run_id, sol_t)
    archive.histories[run_id] = history
    push!(box.histories, history)
    archive.active_run_id = run_id
    return history
end

"""
    $(TYPEDEF)

A struct which manages instance creation and deallocation for v2 FMUs.

# Fields

$(TYPEDFIELDS)
"""
mutable struct FMI2InstanceWrapper
    """
    The FMU from `FMI.loadFMU`.
    """
    const fmu::FMI.FMU2
    """
    The value references for the states of the FMU.
    """
    const state_value_references::Vector{FMI.fmi2ValueReference}
    """
    The tolerance with which to setup the FMU instance.
    """
    const tolerance::FMI.fmi2Real
    """
    The FMU instance, if present, and `nothing` otherwise.
    """
    instance::Union{FMI.FMU2Component{FMI.FMU2}, Nothing}
    """
    Continuous state buffer pre-allocated to avoid simulation allocations.
    """
    const states_buffer::Vector{FMI.fmi2Real}
    """
    Output buffer pre-allocated to avoid simulation allocations.
    """
    const outputs_buffer::Vector{FMI.fmi2Real}
    """
    Return buffer caching state and output arrays to eliminate return vcat allocations.
    """
    const res_buffer::Vector{FMI.fmi2Real}
    """
    Ports and parameters grouped by FMI type.
    """
    const outputs::TypedValueReferences
    const params::TypedValueReferences
    const tunable_split::ParameterSplit
    const inputs::TypedValueReferences
    const input_split::InputSplit
    """
    Buffer for the FMU's event indicators (Model Exchange).
    """
    const event_indicators::Vector{FMI.fmi2Real}
    """
    The discrete outputs of a Model Exchange FMU, grouped by FMI type, and a buffer for
    their values. They change only at events and are kept by the system as discrete
    variables, so that a solution reports the values the FMU had during the solve.
    """
    const discrete_outputs::TypedValueReferences
    const discrete_outputs_buffer::Vector{Float64}
    """
    The time of the FMU's next time event, or `NaN` if it has none scheduled (Model
    Exchange).
    """
    next_event_time::Float64
    """
    The parameter values the current instance was created with.
    """
    const instance_params::Vector{Float64}
    """
    Whether a solve is running (Model Exchange): between solves, an instance whose
    parameters differ from the ones asked for is replaced rather than reused.
    """
    in_solve::Bool
    """
    Weak reference to the active integrator for cleanup after a failed FMI call.
    """
    owner::Union{Nothing, WeakRef}
    """
    Last time of the active integration interval, including a new endpoint from `reinit!`.
    """
    solve_end::Float64
    const needs_completed_step::Bool
    last_completed_step::Float64
    last_step_time::Float64
    pending_step_time::Float64
    pending_step_result::Tuple{Bool, Bool}
    pending_preinit::Any
    const archive::MEOutputArchive
    init_resync!::Any
end

"""
    $(TYPEDSIGNATURES)

Create an `FMI2InstanceWrapper` with no instance.
"""
function FMI2InstanceWrapper(
        fmu, states, outputs, params, tunable_params, inputs, discrete_inputs, tolerance, discrete_outputs
    )
    n = length(states) + length(outputs) + length(discrete_outputs) + number_of_events(fmu)
    return FMI2InstanceWrapper(
        fmu, states, tolerance, nothing,
        zeros(FMI.fmi2Real, length(states)), zeros(FMI.fmi2Real, length(outputs)),
        zeros(FMI.fmi2Real, n),
        TypedValueReferences(outputs, FMI2_ACCESSORS), TypedValueReferences(params, FMI2_ACCESSORS), ParameterSplit(params, tunable_params, FMI2_ACCESSORS),
        TypedValueReferences(inputs, FMI2_ACCESSORS), InputSplit(inputs, discrete_inputs, FMI2_ACCESSORS),
        zeros(FMI.fmi2Real, number_of_events(fmu)),
        TypedValueReferences(discrete_outputs, FMI2_ACCESSORS), zeros(length(discrete_outputs)), NaN,
        zeros(length(params)), false, nothing, Inf, needs_completed_step(fmu), NaN, NaN,
        NaN, (false, false), nothing, MEOutputArchive(), nothing
    )
end

Base.nameof(::FMI2InstanceWrapper) = :FMI2InstanceWrapper
fmi_version(::FMI2InstanceWrapper) = Val(2)

function clone_me_wrapper(w::FMI2InstanceWrapper)
    return FMI2InstanceWrapper(
        w.fmu, w.state_value_references, w.tolerance, nothing,
        similar(w.states_buffer), similar(w.outputs_buffer), similar(w.res_buffer),
        clone_refs(w.outputs), clone_refs(w.params), clone_parameter_split(w.tunable_split),
        clone_refs(w.inputs), clone_input_split(w.input_split),
        similar(w.event_indicators),
        clone_refs(w.discrete_outputs), similar(w.discrete_outputs_buffer), NaN,
        similar(w.instance_params), false, nothing, Inf, w.needs_completed_step, NaN, NaN,
        NaN, (false, false), nothing, MEOutputArchive(), nothing
    )
end

"""
    $(TYPEDSIGNATURES)

Common functionality for creating an instance of a v2 FMU. Does not check if
`wrapper.instance` is already present, and overwrites the existing value with
a new instance. `inputs` should be in the order used when the component was constructed, as should `params`. `t` is the
current time. Returns the created instance, which is also stored in `wrapper.instance`.
"""
function get_instance_common!(wrapper::FMI2InstanceWrapper, inputs, params, t, t_end = nothing)
    wrapper.instance = try
        FMI.fmi2Instantiate!(wrapper.fmu)::FMI.FMU2Component
    catch err
        cleanup_failed_instance!(wrapper, err; terminate = false)
        rethrow()
    end
    wrapper.instance_params .= params
    # FMI 2.0.4 §3.2.4 forbids fmi2Terminate before entering Initialization Mode.
    set_values!(wrapper, wrapper.inputs, inputs; terminate_on_error = false)
    wrapper.input_split.last .= inputs
    set_values!(wrapper, wrapper.params, params; terminate_on_error = false)
    stop_time_defined = t_end === nothing ? FMI.fmi2False : FMI.fmi2True
    stop_time = something(t_end, t)
    # FMI 2.0.4 §3.2.4 forbids fmi2Terminate before entering Initialization Mode.
    checked_call!(
        wrapper, FMI.fmi2SetupExperiment, wrapper.instance, FMI.fmi2True,
        wrapper.tolerance, t, stop_time_defined, stop_time; terminate_on_error = false
    )
    checked_call!(
        wrapper, FMI.fmi2EnterInitializationMode, wrapper.instance; terminate_on_error = false
    )
    return wrapper.instance
end

"""
    $(TYPEDSIGNATURES)

Create an instance of a Model Exchange FMU. Use the existing instance in `wrapper` if
present and create a new one otherwise. Return the instance.

See `get_instance_common!` for a description of the arguments.
"""
function get_instance_ME!(wrapper::FMI2InstanceWrapper, inputs, params, t, states = nothing)
    replace_stale_instance!(wrapper, params, inputs)
    if wrapper.instance === nothing
        get_instance_common!(wrapper, inputs, params, t)
        states === nothing || set_initial_states!(wrapper, states)
        checked_call!(wrapper, FMI.fmi2ExitInitializationMode, wrapper.instance; terminate_on_error = false)
        # the instance is now in Event Mode
        leave_event_mode!(wrapper)
    end

    return wrapper.instance
end

"""
    $(TYPEDSIGNATURES)

Create an instance of a CoSimulation FMU. Use the existing instance in `wrapper` if
present and create a new one otherwise. Return the instance.

See `get_instance_common!` for a description of the arguments.
"""
function get_instance_CS!(wrapper::FMI2InstanceWrapper, states, inputs, params, t, t_end)
    replace_stale_instance!(wrapper, params, inputs)
    if wrapper.instance === nothing
        get_instance_common!(wrapper, inputs, params, t, t_end)
        set_initial_states!(wrapper, states)
        checked_call!(wrapper, FMI.fmi2ExitInitializationMode, wrapper.instance; terminate_on_error = false)
    else
        # A Co-Simulation FMU integrates its own states: they are written only to start it.
        # Between steps the FMI standard lets the caller write inputs (and tunable
        # parameters), not states, and FMUs such as BouncingBall reject the write.
        set_values!(wrapper, wrapper.inputs, inputs)
        wrapper.input_split.last .= inputs
    end
    return wrapper.instance
end

function completed_step!(wrapper::FMI2InstanceWrapper)
    _, enter_event, terminate = @statuscheck FMI.fmi2CompletedIntegratorStep(wrapper.instance, FMI.fmi2False)
    return enter_event == FMI.fmi2True, terminate == FMI.fmi2True
end

"""
    $(TYPEDSIGNATURES)

Detach and free the instance, terminating it first when its status allows it.
"""
function reset_instance!(wrapper; terminate = true, keep_preinit = false)
    wrapper.in_solve = false
    wrapper.owner = nothing
    wrapper.solve_end = Inf
    wrapper.next_event_time = NaN
    wrapper.last_completed_step = NaN
    wrapper.last_step_time = NaN
    wrapper.pending_step_time = NaN
    wrapper.pending_step_result = (false, false)
    wrapper.init_resync! = nothing
    keep_preinit || (wrapper.pending_preinit = nothing)
    instance = wrapper.instance
    instance === nothing && return
    wrapper.instance = nothing
    v2 = fmi_version(wrapper) isa Val{2}
    try
        if terminate
            v2 ? FMI.fmi2Terminate(instance) : FMI.fmi3Terminate(instance)
        end
    finally
        v2 ? FMI.fmi2FreeInstance!(instance) : FMI.fmi3FreeInstance!(instance)
    end
    return nothing
end

"""
    $(TYPEDEF)

A struct which manages instance creation and deallocation for v3 FMUs.

# Fields

$(TYPEDFIELDS)
"""
mutable struct FMI3InstanceWrapper
    """
    The FMU from `FMI.loadFMU`.
    """
    const fmu::FMI.FMU3
    """
    The value references for the states of the FMU.
    """
    const state_value_references::Vector{FMI.fmi3ValueReference}
    """
    The FMU instance, if present, and `nothing` otherwise.
    """
    instance::Union{FMI.FMU3Instance{FMI.FMU3}, Nothing}
    """
    Continuous state buffer pre-allocated to avoid simulation allocations.
    """
    const states_buffer::Vector{FMI.fmi3Float64}
    """
    Output buffer pre-allocated to avoid simulation allocations.
    """
    const outputs_buffer::Vector{FMI.fmi3Float64}
    """
    Return buffer caching state and output arrays to eliminate return vcat allocations.
    """
    const res_buffer::Vector{FMI.fmi3Float64}
    """
    Ports and parameters grouped by FMI type.
    """
    const outputs::TypedValueReferences
    const params::TypedValueReferences
    const tunable_split::ParameterSplit
    const inputs::TypedValueReferences
    const input_split::InputSplit
    """
    Buffer for the FMU's event indicators (Model Exchange).
    """
    const event_indicators::Vector{FMI.fmi3Float64}
    """
    The discrete outputs of a Model Exchange FMU, grouped by FMI type, and a buffer for
    their values. They change only at events and are kept by the system as discrete
    variables, so that a solution reports the values the FMU had during the solve.
    """
    const discrete_outputs::TypedValueReferences
    const discrete_outputs_buffer::Vector{Float64}
    """
    The time of the FMU's next time event, or `NaN` if it has none scheduled (Model
    Exchange).
    """
    next_event_time::Float64
    """
    The parameter values the current instance was created with.
    """
    const instance_params::Vector{Float64}
    """
    Whether a solve is running (Model Exchange): between solves, an instance whose
    parameters differ from the ones asked for is replaced rather than reused.
    """
    in_solve::Bool
    """
    Weak reference to the active integrator for cleanup after a failed FMI call.
    """
    owner::Union{Nothing, WeakRef}
    """
    Last time of the active integration interval, including a new endpoint from `reinit!`.
    """
    solve_end::Float64
    const needs_completed_step::Bool
    last_completed_step::Float64
    last_step_time::Float64
    pending_step_time::Float64
    pending_step_result::Tuple{Bool, Bool}
    pending_preinit::Any
    const archive::MEOutputArchive
    init_resync!::Any
end

"""
    $(TYPEDSIGNATURES)

Create an `FMI3InstanceWrapper` with no instance.
"""
function FMI3InstanceWrapper(
        fmu, states, outputs, params, tunable_params, inputs, discrete_inputs, discrete_outputs
    )
    n = length(states) + length(outputs) + length(discrete_outputs) + number_of_events(fmu)
    return FMI3InstanceWrapper(
        fmu, states, nothing,
        zeros(FMI.fmi3Float64, length(states)), zeros(FMI.fmi3Float64, length(outputs)),
        zeros(FMI.fmi3Float64, n),
        TypedValueReferences(outputs, FMI3_ACCESSORS), TypedValueReferences(params, FMI3_ACCESSORS), ParameterSplit(params, tunable_params, FMI3_ACCESSORS),
        TypedValueReferences(inputs, FMI3_ACCESSORS), InputSplit(inputs, discrete_inputs, FMI3_ACCESSORS),
        zeros(FMI.fmi3Float64, number_of_events(fmu)),
        TypedValueReferences(discrete_outputs, FMI3_ACCESSORS), zeros(length(discrete_outputs)), NaN,
        zeros(length(params)), false, nothing, Inf, needs_completed_step(fmu), NaN, NaN,
        NaN, (false, false), nothing, MEOutputArchive(), nothing
    )
end

Base.nameof(::FMI3InstanceWrapper) = :FMI3InstanceWrapper
fmi_version(::FMI3InstanceWrapper) = Val(3)

function clone_me_wrapper(w::FMI3InstanceWrapper)
    return FMI3InstanceWrapper(
        w.fmu, w.state_value_references, nothing,
        similar(w.states_buffer), similar(w.outputs_buffer), similar(w.res_buffer),
        clone_refs(w.outputs), clone_refs(w.params), clone_parameter_split(w.tunable_split),
        clone_refs(w.inputs), clone_input_split(w.input_split),
        similar(w.event_indicators),
        clone_refs(w.discrete_outputs), similar(w.discrete_outputs_buffer), NaN,
        similar(w.instance_params), false, nothing, Inf, w.needs_completed_step, NaN, NaN,
        NaN, (false, false), nothing, MEOutputArchive(), nothing
    )
end

"""
    $(TYPEDSIGNATURES)

Common functionality for creating an instance of a v3 FMU. Since v3 FMUs need to be
instantiated differently depending on the type, this assumes `wrapper.instance` is a
freshly instantiated FMU. `inputs` and `params` follow the order used to construct the
component. `t` is the current time. Returns `wrapper.instance`.
"""
function get_instance_common!(wrapper::FMI3InstanceWrapper, inputs, params, t, t_end = nothing)
    wrapper.instance_params .= params
    # FMI 3.0 §3.2.2 forbids fmi3Terminate before entering Initialization Mode.
    set_values!(wrapper, wrapper.params, params; terminate_on_error = false)
    stop_time_defined = t_end === nothing ? FMI.fmi3False : FMI.fmi3True
    stop_time = something(t_end, t)
    checked_call!(
        wrapper, FMI.fmi3EnterInitializationMode, wrapper.instance, FMI.fmi3False,
        zero(FMI.fmi3Float64), t, stop_time_defined, stop_time; terminate_on_error = false
    )
    set_values!(wrapper, wrapper.inputs, inputs; terminate_on_error = false)
    wrapper.input_split.last .= inputs

    return wrapper.instance
end

"""
    $(TYPEDSIGNATURES)

Create an instance of a Model Exchange FMU. Use the existing instance in `wrapper` if
present and create a new one otherwise. Return the instance.

See `get_instance_common!` for a description of the arguments.
"""
function get_instance_ME!(wrapper::FMI3InstanceWrapper, inputs, params, t, states = nothing)
    replace_stale_instance!(wrapper, params, inputs)
    if wrapper.instance === nothing
        wrapper.instance = try
            FMI.fmi3InstantiateModelExchange!(wrapper.fmu)::FMI.FMU3Instance
        catch err
            cleanup_failed_instance!(wrapper, err; terminate = false)
            rethrow()
        end
        get_instance_common!(wrapper, inputs, params, t)
        states === nothing || set_initial_states!(wrapper, states)
        checked_call!(wrapper, FMI.fmi3ExitInitializationMode, wrapper.instance; terminate_on_error = false)
        # the instance is now in Event Mode
        leave_event_mode!(wrapper)
    end

    return wrapper.instance
end

"""
    $(TYPEDSIGNATURES)

Create an instance of a CoSimulation FMU. Use the existing instance in `wrapper` if
present and create a new one otherwise. Return the instance.

See `get_instance_common!` for a description of the arguments.
"""
function get_instance_CS!(wrapper::FMI3InstanceWrapper, states, inputs, params, t, t_end)
    replace_stale_instance!(wrapper, params, inputs)
    if wrapper.instance === nothing
        wrapper.instance = try
            FMI.fmi3InstantiateCoSimulation!(
                wrapper.fmu; eventModeUsed = false
            )::FMI.FMU3Instance
        catch err
            cleanup_failed_instance!(wrapper, err; terminate = false)
            rethrow()
        end
        get_instance_common!(wrapper, inputs, params, t, t_end)
        set_initial_states!(wrapper, states)
        checked_call!(wrapper, FMI.fmi3ExitInitializationMode, wrapper.instance; terminate_on_error = false)
    else
        # see the FMI 2 method: states are written only to start the FMU
        set_values!(wrapper, wrapper.inputs, inputs)
        wrapper.input_split.last .= inputs
    end
    return wrapper.instance
end

"""
    $(TYPEDSIGNATURES)
"""
function completed_step!(wrapper::FMI3InstanceWrapper)
    enterEventMode = Ref(FMI.fmi3False)
    terminateSimulation = Ref(FMI.fmi3False)
    @statuscheck FMI.fmi3CompletedIntegratorStep!(
        wrapper.instance, FMI.fmi3False, enterEventMode, terminateSimulation
    )
    return enterEventMode[] == FMI.fmi3True, terminateSimulation[] == FMI.fmi3True
end

@register_array_symbolic (fn::FMI2InstanceWrapper)(
    states::Vector{<:Real}, inputs::Vector{<:Real}, params::Vector{<:Real}, t::Real
) begin
    size = (length(fn.res_buffer),)
    eltype = eltype(states)
    ndims = 1
end

@register_array_symbolic (fn::FMI3InstanceWrapper)(
    states::Vector{<:Real}, inputs::Vector{<:Real}, params::Vector{<:Real}, t::Real
) begin
    size = (length(fn.res_buffer),)
    eltype = eltype(states)
    ndims = 1
end

function deactivate_me_history!(wrapper, history = active_me_history(wrapper))
    if history !== nothing
        history.native_boundary = nothing
        history.pending_pre_affect = nothing
        history.native_affect_depth = 0
        history.flush_pending! = nothing
        if has_me_output_history(history)
            history.pending_params = nothing
        end
        empty!(history.manual_boundaries)
        history.active = false
    end
    wrapper.archive.active_run_id = 0
    return nothing
end

function _with_temp_instance(f, wrapper)
    return if wrapper.in_solve
        tmp = clone_me_wrapper(wrapper)
        try
            return f(tmp)
        finally
            reset_instance!(tmp)
        end
    else
        reset_instance!(wrapper)
        try
            return f(wrapper)
        finally
            reset_instance!(wrapper)
        end
    end
end

function _active_solve_end(integrator)
    tstops = DiffEqBase.get_tstops(integrator)
    return isempty(tstops) ? Float64(integrator.t) :
        Float64(integrator.tdir * DiffEqBase.get_tstops_max(integrator))
end

function _root_system(x)
    while x !== nothing && hasmethod(symbolic_container, Tuple{typeof(x)})
        next = symbolic_container(x)
        (next === nothing || next === x) && return x
        x = next
    end
    return x
end

function _foreach_sibling_wrapper(f, wrapper, integrator; include_all::Bool = false)
    sys = _root_system(SciMLBase.get_sol(integrator).prob)
    buffer = SciMLBase.unwrap_parameters(integrator.p)
    for param in MTKBase.parameters(sys)
        idx = parameter_index(sys, param)
        idx === nothing && continue
        other = parameter_values(buffer, idx)
        other isa Union{FMI2InstanceWrapper, FMI3InstanceWrapper} || continue
        other === wrapper && continue
        (include_all || (other.owner !== nothing && other.owner.value === integrator)) || continue
        f(other)
    end
    return nothing
end

function _cleanup_integrator_siblings!(wrapper, integrator, failures)
    sol_t = SciMLBase.get_sol(integrator).t
    try
        _foreach_sibling_wrapper(wrapper, integrator; include_all = true) do other
            hist = find_sol_history(other, sol_t)
            hist !== nothing && (hist.retained_restart = false)
            if (other.owner !== nothing && other.owner.value === integrator) ||
                    (other.owner === nothing && !other.in_solve && other.instance !== nothing)
                try
                    deactivate_me_history!(other)
                    reset_instance!(other; terminate = true)
                catch err
                    push!(failures, err)
                end
            elseif other.pending_preinit !== nothing &&
                    other.pending_preinit.owner.value === integrator
                other.pending_preinit = nothing
            end
        end
    catch err
        push!(failures, err)
    end
    return nothing
end

function cleanup_failed_instance!(wrapper, cause; terminate)
    failures = Any[cause]
    integrator = isnothing(wrapper.owner) ? nothing : wrapper.owner.value
    if integrator !== nothing
        hist = find_sol_history(wrapper, SciMLBase.get_sol(integrator).t)
        hist !== nothing && (hist.retained_restart = false)
    end
    try
        deactivate_me_history!(wrapper)
        reset_instance!(wrapper; terminate)
    catch err
        push!(failures, err)
    end
    # A failed callback can exit before the solver invokes sibling finalizers.
    integrator !== nothing && _cleanup_integrator_siblings!(wrapper, integrator, failures)
    length(failures) == 1 || throw(CompositeException(failures))
    return nothing
end

function model_exchange_flag(fmu, name, default)
    md = fmu.modelDescription.modelExchange
    md === nothing && return default
    key = Symbol(name)
    if isdefined(md, key) && getproperty(md, key) !== nothing
        return getproperty(md, key)
    end
    # FMIImport may leave this capability unset in the parsed description.
    xml = joinpath(fmu.path, "modelDescription.xml")
    isfile(xml) || return default
    doc = EzXML.readxml(xml)
    mode = findfirst("/fmiModelDescription/ModelExchange", doc)
    return mode === nothing || !haskey(mode, name) ? default : mode[name] in ("true", "1")
end

needs_completed_step(fmu::FMI.FMU2) = !model_exchange_flag(fmu, "completedIntegratorStepNotNeeded", false)
needs_completed_step(fmu::FMI.FMU3) = model_exchange_flag(fmu, "needsCompletedIntegratorStep", false)

function enter_event_mode!(wrapper::FMI2InstanceWrapper)
    return @statuscheck FMI.fmi2EnterEventMode(wrapper.instance)
end
function enter_event_mode!(wrapper::FMI3InstanceWrapper)
    # The released FMI 3 ABI takes only the instance pointer.
    @statuscheck FMI.fmi3EnterEventMode(wrapper.fmu.cEnterEventMode, wrapper.instance.addr)
    return wrapper.instance.state = FMI.fmi3InstanceStateEventMode
end

function schedule_me_time_event!(wrapper, integrator)
    time = wrapper.next_event_time
    in_span = integrator.tdir > 0 ? (integrator.t < time < wrapper.solve_end) :
        (wrapper.solve_end < time < integrator.t)
    in_span && SciMLBase.add_tstop!(integrator, time)
    return nothing
end

"""
    $(TYPEDSIGNATURES)

Iterate the FMU's discrete states until they settle (the event iteration of the FMI
standard), then return to Continuous-Time Mode. Returns whether the FMU changed the values
of its continuous states.
"""
function leave_event_mode!(wrapper::FMI2InstanceWrapper, integrator = nothing)
    info = FMI.fmi2EventInfo()
    info.newDiscreteStatesNeeded = FMI.fmi2True
    changed = false
    while info.newDiscreteStatesNeeded == FMI.fmi2True
        @statuscheck FMI.fmi2NewDiscreteStates!(wrapper.instance, info)
        changed |= info.valuesOfContinuousStatesChanged == FMI.fmi2True
        if info.terminateSimulation == FMI.fmi2True
            if integrator === nothing
                err = ErrorException("The FMU asked to terminate during initialization.")
                cleanup_failed_instance!(wrapper, err; terminate = true)
                throw(err)
            end
            wrapper.in_solve = false
            SciMLBase.terminate!(integrator)
            return changed
        end
    end
    wrapper.next_event_time = info.nextEventTimeDefined == FMI.fmi2True ? info.nextEventTime : NaN
    @statuscheck FMI.fmi2EnterContinuousTimeMode(wrapper.instance)
    return changed
end
function leave_event_mode!(wrapper::FMI3InstanceWrapper, integrator = nothing)
    needed = Ref(FMI.fmi3True)
    terminate = Ref(FMI.fmi3False)
    nominals = Ref(FMI.fmi3False)
    values = Ref(FMI.fmi3False)
    next_defined = Ref(FMI.fmi3False)
    next_time = Ref(zero(FMI.fmi3Float64))
    changed = false
    while needed[] == FMI.fmi3True
        @statuscheck FMI.fmi3UpdateDiscreteStates(
            wrapper.instance, needed, terminate, nominals, values, next_defined, next_time
        )
        changed |= values[] == FMI.fmi3True
        if terminate[] == FMI.fmi3True
            if integrator === nothing
                err = ErrorException("The FMU asked to terminate during initialization.")
                cleanup_failed_instance!(wrapper, err; terminate = true)
                throw(err)
            end
            wrapper.in_solve = false
            SciMLBase.terminate!(integrator)
            return changed
        end
    end
    wrapper.next_event_time = next_defined[] == FMI.fmi3True ? next_time[] : NaN
    @statuscheck FMI.fmi3EnterContinuousTimeMode(wrapper.instance)
    return changed
end

function discrete_inputs_changed(wrapper, inputs)
    split = wrapper.input_split
    return any(i -> !isequal(inputs[i], split.last[i]), split.discrete_positions)
end

struct MEStepDue end

function (::MEStepDue)(wrapper, states, inputs, params, time)
    wrapper.in_solve || return 0.0
    t = Float64(time)
    history = active_me_history(wrapper)
    needs_step = wrapper.needs_completed_step && t != wrapper.last_completed_step
    if history !== nothing && history.flush_pending! !== nothing && history.native_affect_depth == 0
        sol_t = wrapper.instance !== nothing ? history.sol_t.value : nothing
        needs_sample_flush = sol_t !== nothing && history.next_saved <= length(sol_t) && (
            history.native_boundary !== nothing ||
                (
                has_me_output_history(history) && (
                    (
                        history.next_saved > firstindex(sol_t) &&
                            Float64(sol_t[history.next_saved]) == Float64(sol_t[history.next_saved - 1])
                    ) || (
                        length(sol_t) > firstindex(sol_t) &&
                            Float64(sol_t[end]) == Float64(sol_t[end - 1])
                    )
                )
            ) || (
                history.next_saved == history.start_slot && history.start_slot > firstindex(sol_t)
            )
        )
        if needs_sample_flush
            history.flush_pending!(wrapper, history, Val(:flush_samples))
        elseif history.pending_params !== nothing
            history.flush_pending!(wrapper, history)
        end
    end
    wrapper.last_step_time = t
    t == wrapper.next_event_time && return 1.0
    has_disc = !isempty(wrapper.input_split.discrete_positions)
    if !has_disc && !needs_step
        return wrapper.pending_step_time == t &&
            (wrapper.pending_step_result[1] || wrapper.pending_step_result[2]) ? 1.0 : 0.0
    end
    inputs_v = as_fmi_vector(inputs)
    has_disc && discrete_inputs_changed(wrapper, inputs_v) && return 1.0
    if needs_step
        states_v = as_fmi_vector(states)
        params_v = as_fmi_vector(params)
        get_instance_ME!(wrapper, inputs_v, params_v, t)
        sync_me_point!(wrapper, states_v, inputs_v, params_v, t)
        result = completed_step!(wrapper)
        wrapper.last_completed_step = t
        wrapper.pending_step_time = t
        wrapper.pending_step_result = result
        (result[1] || result[2]) && return 1.0
    elseif wrapper.pending_step_time == t &&
            (wrapper.pending_step_result[1] || wrapper.pending_step_result[2])
        return 1.0
    end
    return 0.0
end

struct MEOutputs
    count::Int
end

struct MEScopedWrapper{W}
    wrapper::W
end
Base.close(s::MEScopedWrapper) = reset_instance!(s.wrapper)

function _has_saved_time(ts, t::Float64, tdir)
    isempty(ts) && return false
    idx = searchsortedfirst(ts, t; rev = tdir < 0)
    return idx <= length(ts) && Float64(ts[idx]) == t
end

function _is_saved_history_time(history::MEOutputHistory, t::Float64)
    sol_t = history.sol_t.value
    sol_t === nothing && return false
    stop_slot = min(history.finalized_len, length(sol_t))
    history.start_slot <= stop_slot || return false
    saved_ts = view(sol_t, history.start_slot:stop_slot)
    length(saved_ts) == 1 && return Float64(saved_ts[1]) == t
    tdir = Float64(last(saved_ts)) >= Float64(first(saved_ts)) ? 1 : -1
    return _has_saved_time(saved_ts, t, tdir)
end

function _get_lazy_sample(history::MEOutputHistory, key, states, inputs, params)
    lazy = history.lazy_samples
    lazy === nothing && return nothing
    entry = get(lazy, key, nothing)
    entry === nothing && return nothing
    return (isequal(entry[1], states) && isequal(entry[2], inputs) && isequal(entry[3], params)) ?
        entry[4] : nothing
end

function _store_lazy_sample!(history::MEOutputHistory, key, states, inputs, params, res)
    lazy = history.lazy_samples
    if lazy === nothing
        lazy = Dict{NTuple{3, Float64}, MELazySample}()
        history.lazy_samples = lazy
    end
    out_copy = copy(res)
    lazy[key] = (copy(states), copy(inputs), copy(params), out_copy)
    return out_copy
end

function _ensure_me_replay_instance!(wrapper, history, states, inputs, params, time)
    replace_stale_instance!(wrapper, params, inputs)
    wrapper.instance !== nothing && return wrapper.instance
    init_pt = history === nothing ? nothing : history.init_point
    if init_pt === nothing
        return get_instance_ME!(wrapper, inputs, params, time)
    end
    init_inputs = _discrete_inputs_mutated(wrapper, init_pt.inputs, inputs) ? inputs : init_pt.inputs
    init_params = isequal(init_pt.params, params) ? init_pt.params : params
    return get_instance_ME!(wrapper, init_inputs, init_params, init_pt.time, init_pt.states)
end

@inline function _snap_token(x)
    xf = Float64(x)
    r = round(xf)
    return abs(xf - r) <= 1.0e-4 ? (r + 0.0) : xf
end

@inline _same_token(a, b) = abs(Float64(a) - Float64(b)) < 0.5
@inline _canonical_time(t) = Float64(t) + 0.0
@inline _me_sample_key(epoch, time, phase) = (_snap_token(epoch), _canonical_time(time), _snap_token(phase))

function (::MEOutputs)(wrapper, states, inputs, params, time, run_tok, epoch, phase)
    run_val = Float64(run_tok)
    epoch_val = Float64(epoch)
    phase_val = Float64(phase)
    snapped_run = _snap_token(run_val)
    if !isnan(run_val) && !isfinite(run_val)
        throw(ArgumentError(lazy"FMI Model Exchange has no continuous-output snapshot at time $time. Query a saved point or include this time in saveat."))
    end
    history = nothing
    max_run = Float64(wrapper.archive.next_run_id)
    is_past = false
    is_completed_query = false
    run_id_f = Float64(wrapper.archive.active_run_id)
    run_diff = abs(run_val - run_id_f)
    is_active_run = !isnan(run_val) && wrapper.in_solve && (
        run_diff == 0.0 ||
            (run_diff < 0.5 && (run_diff <= 1.0e-4 || _in_fd_band(run_diff, max(1.0, run_id_f))))
    )
    if isnan(run_val) || isnan(epoch_val) || isnan(phase_val)
        history = !isnan(snapped_run) && isinteger(snapped_run) && 0.0 < snapped_run <= max_run ?
            get(wrapper.archive.histories, round(Int, snapped_run), nothing) : nothing
        if history === nothing
            src = MTKBase.observed_source()
            if src !== nothing && is_timeseries(src) === Timeseries()
                box = find_sol_box(wrapper.archive, current_time(src))
                if box !== nothing
                    if length(box.histories) > 1 || any(has_me_output_history, box.histories)
                        throw(ArgumentError("FMI Model Exchange output replay after events requires saving the FMU's internal tracking states in save_idxs."))
                    end
                    history = isempty(box.histories) ? nothing : only(box.histories)
                end
            end
        end
        if (history !== nothing && has_me_output_history(history)) ||
                (history === nothing && has_untracked_eventful_history(wrapper.archive))
            throw(ArgumentError("FMI Model Exchange output replay after events requires saving the FMU's internal tracking states in save_idxs."))
        end
        is_completed_query = !wrapper.in_solve && (history === nothing || !history.active)
    else
        if is_active_run
            run_id = wrapper.archive.active_run_id
            history = run_id > 0 ? get(wrapper.archive.histories, run_id, nothing) : nothing
            if history !== nothing && history.active
                stale_live_token = abs(epoch_val - history.live_epoch) >= 0.5 ||
                    abs(phase_val - history.live_phase) >= 0.5
                integ = wrapper.owner === nothing ? nothing : wrapper.owner.value
                if integ !== nothing
                    cur_t = Float64(integ.t)
                    ts = SciMLBase.get_sol(integ).t
                    active_ts = history.start_slot <= length(ts) ?
                        view(ts, history.start_slot:lastindex(ts)) : view(ts, 1:0)
                    t_f = Float64(time)
                    has_unsaved_cur = isempty(active_ts) ||
                        integ.tdir * (cur_t - Float64(last(active_ts))) > 0
                    step_floor = isempty(active_ts) ? (integ.tdir > 0 ? -Inf : Inf) : Float64(last(active_ts))
                    if isdefined(integ, :tprev)
                        tprev_f = Float64(integ.tprev)
                        if integ.tdir * (tprev_f - step_floor) > 0
                            step_floor = tprev_f
                        end
                    end
                    in_unsaved_step = cur_t != wrapper.last_step_time &&
                        history.native_affect_depth == 0 &&
                        has_unsaved_cur && phase_val > -0.5 &&
                        isfinite(step_floor) && integ.tdir * (t_f - step_floor) >= 0
                    strictly_past = !in_unsaved_step && integ.tdir * (t_f - cur_t) < 0
                    # Exempt only narrow bands around actual forward/central FD tgrad steps
                    # (including large-|dt| stiff probes) while catching off-grid past queries.
                    abs_dt = abs(t_f - cur_t)
                    integ_dt = isdefined(integ, :dt) ? abs(Float64(integ.dt)) : 0.0
                    is_fd_probe = abs_dt <= 1.0e-10 ||
                        _in_fd_band(abs_dt, max(1.0, abs(cur_t))) ||
                        (abs(cur_t) < 1.0 && _in_fd_band(abs_dt, abs(cur_t))) ||
                        _in_fd_band(abs_dt, integ_dt)
                    is_past = phase_val <= -0.5 || stale_live_token || (
                        strictly_past && (!is_fd_probe || _has_saved_time(active_ts, t_f, integ.tdir))
                    )
                else
                    is_past = phase_val <= -0.5 || stale_live_token
                end
            end
        elseif !isinteger(snapped_run)
            # Only treat run_val >= 0.5 as inter-run interpolation; forward FD perturbations
            # of uninitialized run_tok == 0.0 lie near 0.0 and must not hit eventful run 1.
            if 0.5 <= run_val <= max_run
                floor_id = floor(Int, run_val)
                ceil_id = ceil(Int, run_val)
                floor_h = floor_id > 0 ? get(wrapper.archive.histories, floor_id, nothing) : nothing
                ceil_h = ceil_id > 0 ? get(wrapper.archive.histories, ceil_id, nothing) : nothing
                if (floor_h !== nothing && has_me_output_history(floor_h)) ||
                        (ceil_h !== nothing && has_me_output_history(ceil_h))
                    throw(ArgumentError(lazy"FMI Model Exchange has no continuous-output snapshot at time $time. Query a saved point or include this time in saveat."))
                end
                is_completed_query = !wrapper.in_solve
            end
        elseif 0.0 < snapped_run <= max_run
            run_id = round(Int, snapped_run)
            history = get(wrapper.archive.histories, run_id, nothing)
            is_completed_query = !wrapper.in_solve && (history === nothing || !history.active)
        end
        if history !== nothing && (!history.active || is_past)
            if history.active && wrapper.instance !== nothing && history.flush_pending! !== nothing
                sol_t = history.sol_t.value
                if sol_t !== nothing && history.next_saved <= length(sol_t)
                    history.flush_pending!(wrapper, history, Val(:flush_samples))
                elseif history.pending_params !== nothing
                    history.flush_pending!(wrapper, history)
                end
            end
            samples = history.samples
            if samples !== nothing
                key = _me_sample_key(epoch_val, time, phase_val)
                # The saved state already identifies the sample through its run id, epoch and phase.
                sample = get(samples, key, nothing)
                sample === nothing || return sample
            end
            if has_me_output_history(history)
                throw(ArgumentError(lazy"FMI Model Exchange has no continuous-output snapshot at time $time. Query a saved point or include this time in saveat."))
            end
        end
    end
    states, inputs, params = as_fmi_vector(states), as_fmi_vector(inputs), as_fmi_vector(params)
    can_cache_lazy = is_completed_query && history !== nothing && !history.active &&
        !has_me_output_history(history) && !isnan(run_val) && !isnan(epoch_val) &&
        !isnan(phase_val) && _is_saved_history_time(history, Float64(time))
    lazy_key = can_cache_lazy ? _me_sample_key(epoch_val, time, phase_val) : (0.0, 0.0, 0.0)
    if can_cache_lazy
        cached = _get_lazy_sample(history, lazy_key, states, inputs, params)
        cached === nothing || return cached
    end
    use_temp = is_completed_query || (
        wrapper.in_solve && (
            !is_active_run || (history !== nothing && history.active && is_past)
        )
    )
    if use_temp
        scope_key = history !== nothing ? history : wrapper
        scoped, in_scope = MTKBase.observed_scope_cache(scope_key) do
            MEScopedWrapper(clone_me_wrapper(wrapper))
        end
        if in_scope
            tmp = (scoped::MEScopedWrapper).wrapper
            _ensure_me_replay_instance!(tmp, history, states, inputs, params, time)
            sync_me_point!(tmp, states, inputs, params, time)
            res = get_values!(tmp.outputs_buffer, tmp, tmp.outputs)
            return can_cache_lazy ? _store_lazy_sample!(history, lazy_key, states, inputs, params, res) : res
        end
        tmp = clone_me_wrapper(wrapper)
        try
            _ensure_me_replay_instance!(tmp, history, states, inputs, params, time)
            sync_me_point!(tmp, states, inputs, params, time)
            res = get_values!(tmp.outputs_buffer, tmp, tmp.outputs)
            return can_cache_lazy ? _store_lazy_sample!(history, lazy_key, states, inputs, params, res) : res
        finally
            reset_instance!(tmp)
        end
    end
    get_instance_ME!(wrapper, inputs, params, time)
    sync_me_point!(wrapper, states, inputs, params, time)
    return get_values!(wrapper.outputs_buffer, wrapper, wrapper.outputs)
end

@register_array_symbolic (fn::MEOutputs)(
    wrapper::Union{FMI2InstanceWrapper, FMI3InstanceWrapper}, states::Vector{<:Real},
    inputs::Vector{<:Real}, params::Vector{<:Real}, t::Real, run_tok::Real, epoch::Real, phase::Real
) begin
    size = (fn.count,)
    eltype = Float64
    ndims = 1
end

function save_me_output!(wrapper, history, time, epoch, phase, states, inputs, params; synchronize = false)
    samples = history.samples
    samples === nothing && return zeros(length(wrapper.outputs_buffer))
    key = _me_sample_key(epoch, time, phase)
    return get!(samples, key) do
        synchronize && sync_me_point!(wrapper, as_fmi_vector(states), as_fmi_vector(inputs), as_fmi_vector(params), time)
        get_values!(zeros(length(wrapper.outputs_buffer)), wrapper, wrapper.outputs)
    end
end

me_key(point, time) = _me_sample_key(point.event_epoch, time, point.observation_phase)

function _setter_state_index(setter!, n::Int)
    probe = zeros(Float64, n)
    setter!(probe, 1.0)
    return findfirst(!iszero, probe)
end

function tracking_states_saved(sol, integrator, set_run!, set_epoch!, set_phase!)
    subsystem = SciMLBase.get_saved_subsystem(sol)
    subsystem === nothing && return true
    (set_run! === nothing || set_epoch! === nothing || set_phase! === nothing) && return false
    isempty(integrator.u) && return false
    saved = SciMLBase.get_saved_state_idxs(subsystem)
    n = length(integrator.u)
    for setter! in (set_run!, set_epoch!, set_phase!)
        idx = _setter_state_index(setter!, n)
        (idx === nothing || !(idx in saved)) && return false
    end
    return true
end

function _set_state_vec!(setter!, u, val)
    if ismutable(u)
        setter!(u, val)
        return u
    end
    buf = collect(u)
    setter!(buf, val)
    return convert(typeof(u), buf)
end

function _set_integrator_state!(setter!, integrator, val)
    setter! === nothing && return nothing
    integrator.u = _set_state_vec!(setter!, integrator.u, val)
    if isdefined(integrator, :uprev)
        integrator.uprev = _set_state_vec!(setter!, integrator.uprev, val)
    end
    return nothing
end

function set_saved_slot!(setter!, sol, i, val)
    subsystem = SciMLBase.get_saved_subsystem(sol)
    if subsystem === nothing
        sol.u[i] = _set_state_vec!(setter!, sol.u[i], val)
        return nothing
    end
    # Never collect/mutate SavedStateView (throws on omitted states under partial save_idxs).
    saved_idxs = SciMLBase.get_saved_state_idxs(subsystem)
    idx = _setter_state_index(setter!, length(state_values(sol.prob)))
    idx === nothing && return nothing
    if sol.u[i] isa Number
        any(==(idx), saved_idxs) && (sol.u[i] = convert(typeof(sol.u[i]), val))
    elseif ismutable(sol.u[i])
        for pos in eachindex(saved_idxs)
            saved_idxs[pos] == idx && (sol.u[i][pos] = val)
        end
    else
        any(==(idx), saved_idxs) || return nothing
        buf = collect(sol.u[i])
        for pos in eachindex(saved_idxs)
            saved_idxs[pos] == idx && (buf[pos] = val)
        end
        sol.u[i] = convert(typeof(sol.u[i]), buf)
    end
    return nothing
end

@inline _copy_param_value(v::AbstractArray) = copy(v)
@inline _copy_param_value(v) = v
@inline _copy_param_values(vals::Tuple) = map(_copy_param_value, vals)

function _snapshot_pending_params(observed_at, u, uw_p, t)
    vals = MTKBase.observation_parameters(observed_at, u, uw_p, t)
    return isempty(vals) ? nothing : _copy_param_values(vals)
end

function _snapshot_pending_params(observed_at, integrator)
    uw_p = SciMLBase.unwrap_parameters(integrator.p)
    return _snapshot_pending_params(observed_at, integrator.u, uw_p, integrator.t)
end

struct MEFlushPending{O, S}
    observed_at::O
    set_phase!::S
end

function (fp::MEFlushPending)(wrapper, history)
    integ = wrapper.owner === nothing ? nothing : wrapper.owner.value
    integ === nothing && return false
    uw_p = SciMLBase.unwrap_parameters(integ.p)
    return _sync_pending_params!(fp.observed_at, fp.set_phase!, history, integ, integ.u, uw_p, integ.t)
end

function (fp::MEFlushPending)(wrapper, history, ::Val{:flush_samples}; disambiguate_current::Bool = false)
    integ = wrapper.owner === nothing ? nothing : wrapper.owner.value
    integ === nothing && return false
    _flush_pending_pre_affect!(fp.observed_at, fp.set_phase!, history, integ)
    uw_p = SciMLBase.unwrap_parameters(integ.p)
    _sync_pending_params!(fp.observed_at, fp.set_phase!, history, integ, integ.u, uw_p, integ.t)
    o = fp.observed_at(integ.u, uw_p, integ.t)
    flushed = save_me_points!(fp.observed_at, fp.set_phase!, history, o, integ; disambiguate_current)
    if flushed && wrapper.instance !== nothing
        sync_me_point!(
            wrapper, as_fmi_vector(o.state_values), as_fmi_vector(o.inputs),
            as_fmi_vector(o.params), Float64(integ.t)
        )
    end
    return flushed
end

function (fp::MEFlushPending)(wrapper, history, ::Val{:pre_sibling_event}, src_parts)
    !any(p -> p in src_parts, fp.observed_at.partitions) && return false
    fp(wrapper, history, Val(:flush_samples); disambiguate_current = true)
    history.eventful = true
    return true
end


function _advance_live_phase!(set_phase!, history, integrator)
    set_phase! === nothing && return false
    next_phase = history.live_phase + 1.0
    history.live_phase = next_phase
    _set_integrator_state!(set_phase!, integrator, next_phase)
    SciMLBase.derivative_discontinuity!(integrator, true)
    return true
end

function (fp::MEFlushPending)(wrapper, history, ::Val{:post_sibling_event}, src_parts)
    !any(p -> p in src_parts, fp.observed_at.partitions) && return false
    integ = wrapper.owner === nothing ? nothing : wrapper.owner.value
    integ === nothing && return false
    _advance_live_phase!(fp.set_phase!, history, integ)
    uw_p = SciMLBase.unwrap_parameters(integ.p)
    history.pending_params = _snapshot_pending_params(fp.observed_at, integ.u, uw_p, integ.t)
    return true
end

struct MEInitResync{O, SD}
    observed_at::O
    set_discrete_outputs!::SD
end

_discrete_output_notify_parts(observed_at) = get(observed_at.mod_partitions, :discrete_outputs, Int[])

function _write_init_discrete_outputs!(
        wrapper, integrator, observed_at, set_discrete_outputs!, do_vals, visited
    )
    sol = SciMLBase.get_sol(integrator)
    do_partitions = _discrete_output_notify_parts(observed_at)
    set_discrete_outputs!(integrator, do_vals)
    if is_parameter_timeseries(sol) == Timeseries()
        disc = get_parameter_timeseries_collection(sol)
        save_enabled = !(
            isdefined(integrator, :opts) && hasfield(typeof(integrator.opts), :save_discretes) &&
                !integrator.opts.save_discretes
        )
        if save_enabled
            for idx in do_partitions
                idx in eachindex(disc) || continue
                d = disc[idx]
                if !isempty(d.t) && isequal(last(d.t), integrator.t)
                    cur = SciMLBase.get_saveable_values(sol, parameter_values(integrator), idx)
                    cur !== nothing && isequal(last(d.u), cur) && continue
                end
                SciMLBase.save_discretes!(integrator, idx; skip_duplicates = false)
            end
        end
    end
    isempty(do_partitions) || _notify_sibling_me_init!(wrapper, integrator, do_partitions, visited)
    return nothing
end

function _notify_sibling_me_init!(wrapper, integrator, src_parts, visited)
    _foreach_sibling_wrapper(wrapper, integrator) do other
        resync! = other.init_resync!
        resync! === nothing && return nothing
        resync!(other, integrator, src_parts, visited)
    end
    return nothing
end

function (r::MEInitResync)(wrapper, integ, src_parts, visited)
    haskey(visited, wrapper) && return false
    !any(p -> p in src_parts, r.observed_at.partitions) && return false
    visited[wrapper] = nothing
    uw_p = SciMLBase.unwrap_parameters(integ.p)
    o = r.observed_at(integ.u, uw_p, integ.t)
    t0 = Float64(integ.t)
    inputs = as_fmi_vector(o.inputs)
    params = as_fmi_vector(o.params)
    history = active_me_history(wrapper)
    if history !== nothing && history.active
        history.pending_params = _snapshot_pending_params(r.observed_at, integ.u, uw_p, integ.t)
    end
    if wrapper.instance !== nothing && (
            !isequal(inputs, wrapper.input_split.last) || !isequal(params, wrapper.instance_params)
        )
        saved_resync = wrapper.init_resync!
        reset_instance!(wrapper)
        wrapper.init_resync! = saved_resync
        wrapper.in_solve = true
        wrapper.owner = WeakRef(integ)
        wrapper.solve_end = _active_solve_end(integ)
        wrapper.last_completed_step = t0
        wrapper.last_step_time = t0
        init_states = as_fmi_vector(o.state_values)
        get_instance_ME!(wrapper, inputs, params, t0, init_states)
        if history !== nothing && history.active
            history.init_point = MEInitPoint(t0, copy(init_states), copy(inputs), copy(params))
        end
        schedule_me_time_event!(wrapper, integ)
        if r.set_discrete_outputs! !== nothing && !isempty(wrapper.discrete_outputs.groups)
            do_vals = get_values!(
                zeros(length(wrapper.discrete_outputs_buffer)), wrapper, wrapper.discrete_outputs
            )
            _write_init_discrete_outputs!(
                wrapper, integ, r.observed_at, r.set_discrete_outputs!, do_vals, visited
            )
        end
    end
    if history !== nothing && history.active
        if history.native_boundary !== nothing && history.native_boundary.key[2] == t0
            history.native_boundary = MENativeBoundary(
                history.native_boundary.key, history.native_boundary.slot, copy(inputs)
            )
        end
        sol = SciMLBase.get_sol(integ)
        if !history.eventful && history.samples !== nothing &&
                history.next_saved == firstindex(sol.t) + 1 &&
                !isempty(sol.t) && Float64(first(sol.t)) == t0 &&
                MTKBase.saves_observations(r.observed_at, sol)
            key = _me_sample_key(o.event_epoch, t0, o.observation_phase)
            delete!(history.samples, key)
            save_me_output!(
                wrapper, history, t0, o.event_epoch, o.observation_phase,
                o.state_values, inputs, params; synchronize = true
            )
        end
    end
    return true
end

function _sync_pending_params!(
        observed_at, set_phase!, history, integ, u, uw_p, t;
        stop_slot::Int = length(SciMLBase.get_sol(integ).t)
    )
    old_pending = history.pending_params
    old_pending === nothing && return false
    cur_params = MTKBase.observation_parameters(observed_at, u, uw_p, t)
    isequal(cur_params, old_pending) && return false
    cur_params = _copy_param_values(cur_params)
    history.pending_params = _copy_param_values(cur_params)
    history.eventful = true
    sol = SciMLBase.get_sol(integ)
    flushed = false
    if stop_slot >= history.next_saved && MTKBase.saves_observations(observed_at, sol)
        o = observed_at(u, uw_p, t)
        MTKBase.set_observation_parameters!(observed_at, integ, old_pending)
        try
            flushed = save_me_points!(
                observed_at, set_phase!, history, o, integ; disambiguate_current = true, stop_slot
            )
        finally
            MTKBase.set_observation_parameters!(observed_at, integ, cur_params)
        end
        if flushed && o.wrapper.instance !== nothing
            sync_me_point!(
                o.wrapper, as_fmi_vector(o.state_values), as_fmi_vector(o.inputs),
                as_fmi_vector(o.params), Float64(t)
            )
        end
    end
    return flushed
end

function save_me_points!(
        observed_at, set_phase!, history, o, integrator, before = nothing;
        match_epoch::Bool = true, run_id = history.run_id, disambiguate_current::Bool = false,
        stop_slot::Int = length(SciMLBase.get_sol(integrator).t), init_on_demand::Bool = false
    )
    sol = SciMLBase.get_sol(integrator)
    history.next_saved > stop_slot && return false
    MTKBase.saves_observations(observed_at, sol) || return false
    samples = history.samples
    if samples !== nothing
        sizehint!(samples, length(samples) + stop_slot - history.next_saved + 1)
    end
    uw_p = SciMLBase.unwrap_parameters(integrator.p)
    disambiguate_time = disambiguate_current ? Float64(integrator.t) : NaN
    return _save_me_points_loop!(
        observed_at, set_phase!, history, o.wrapper, sol, uw_p, _snap_token(o.event_epoch), before,
        match_epoch, Float64(run_id),
        SciMLBase.get_saved_subsystem(sol) === nothing && isempty(observed_at.partitions),
        stop_slot, disambiguate_time, integrator.u, init_on_demand, integrator
    )
end

function _save_me_points_loop!(
        observed_at, set_phase!, history, wrapper, sol, uw_p, event_epoch, before,
        match_epoch::Bool, run_id::Float64, direct_slot::Bool, stop_slot::Int,
        disambiguate_time::Float64 = NaN, integ_u = nothing,
        init_on_demand::Bool = false, integrator = nothing
    )
    after = history.native_boundary
    last_epoch = history.last_epoch
    last_neg_phase = history.last_neg_phase
    for i in history.next_saved:stop_slot
        time = Float64(sol.t[i])
        manual = isempty(history.manual_boundaries) ? nothing : pop!(history.manual_boundaries, i, nothing)
        boundary = nothing
        if before !== nothing && i == before.slot && time == before.key[2]
            boundary = before
        elseif manual !== nothing && time == manual.key[2]
            boundary = manual
        elseif after !== nothing && i == after.slot && time == after.key[2]
            boundary = after
        end
        point = direct_slot ? observed_at(sol.u[i], uw_p, sol.t[i]) :
            observed_at(sol, i; live_parameters = uw_p)
        if _same_token(point.run_id, run_id) && (!match_epoch || _same_token(point.event_epoch, event_epoch))
            states = as_fmi_vector(point.state_values)
            params = as_fmi_vector(point.params)
            key = me_key(point, time)
            # Native inputs belong to one save slot. Another callback at the same time
            # can already have changed a clock read by these observations.
            inputs = boundary !== nothing && key == boundary.key ? boundary.inputs : as_fmi_vector(point.inputs)
            same_epoch_prev = i > firstindex(sol.t) && sol.t[i - 1] == time && begin
                prev_pt = direct_slot ? observed_at(sol.u[i - 1], uw_p, sol.t[i - 1]) :
                    observed_at(sol, i - 1; live_parameters = uw_p)
                _same_token(prev_pt.run_id, run_id) && _same_token(prev_pt.event_epoch, point.event_epoch)
            end
            cached_sample = if boundary === nothing && !same_epoch_prev
                s = history.samples === nothing ? nothing : get(history.samples, key, nothing)
                s === nothing ? _get_lazy_sample(history, key, states, inputs, params) : s
            else
                nothing
            end
            if key[1] != last_epoch
                last_epoch = key[1]
                last_neg_phase = 0.0
            end
            if last_neg_phase == 0.0 && i > firstindex(sol.t) && history.samples !== nothing
                previous = -Float64(i - 1)
                if haskey(history.samples, _me_sample_key(key[1], sol.t[i - 1], previous))
                    last_neg_phase = previous
                end
            end
            prev_neg_phase = last_neg_phase
            if boundary !== nothing || cached_sample !== nothing ||
                    (i > firstindex(sol.t) && sol.t[i - 1] == time) ||
                    time == disambiguate_time
                # Keep live integrator.u at its current live phase when disambiguating a saved slot.
                if integ_u !== nothing && ismutable(sol.u[i]) && sol.u[i] === integ_u
                    sol.u[i] = copy(sol.u[i])
                end
                # The saved slot disambiguates two solver saves at one event time.
                set_phase! === nothing || set_saved_slot!(set_phase!, sol, i, -i)
                key = _me_sample_key(key[1], time, -Float64(i))
                last_neg_phase = key[3]
            end
            sample = if cached_sample !== nothing
                history.samples[key] = cached_sample
            else
                if init_on_demand && wrapper.instance === nothing
                    wrapper.owner = WeakRef(integrator)
                    _ensure_me_replay_instance!(wrapper, history, states, inputs, params, time)
                end
                save_me_output!(
                    wrapper, history, time, key[1], key[3], states, inputs, params; synchronize = true
                )
            end
            # Dense output approaches the first save at this time with the preceding
            # slot's phase (including across multiple saveat points in one step).
            orig_phase = _snap_token(point.observation_phase)
            if i > firstindex(sol.t) && sol.t[i - 1] != time &&
                    (boundary === nothing || boundary === before) && history.samples !== nothing
                get!(history.samples, _me_sample_key(key[1], time, orig_phase), sample)
                prev_neg_phase < 0.0 && get!(history.samples, _me_sample_key(key[1], time, prev_neg_phase), sample)
            elseif (manual === nothing || boundary !== manual) &&
                    i > firstindex(sol.t) && sol.t[i - 1] == time &&
                    orig_phase >= 0.0 && history.samples !== nothing
                # Solvers whose dense interpolant reads pre-disambiguation `sol.k` (e.g. FBDF)
                # approach the post-event side with its new live phase rather than `-i`.
                get!(history.samples, _me_sample_key(key[1], time, orig_phase), sample)
            end
        end
    end
    history.last_epoch = last_epoch
    history.last_neg_phase = last_neg_phase
    history.next_saved = stop_slot + 1
    if after !== nothing && stop_slot >= after.slot && history.native_boundary === after
        history.native_boundary = nothing
    end
    return true
end

struct MEAffect{F, O, SR, SE, SP, SD}
    f::F
    observed_at::O
    set_run!::SR
    set_epoch!::SE
    set_phase!::SP
    set_discrete_outputs!::SD
end

function (a::MEAffect)(m, o, ctx, integrator)
    return if a.f === fmiMEInitialize!
        a.f(m, o, ctx, integrator, a.observed_at, a.set_run!, a.set_epoch!, a.set_phase!, a.set_discrete_outputs!)
    elseif a.f === fmiMEEvent!
        a.f(m, o, ctx, integrator, a.observed_at, a.set_phase!, a.set_discrete_outputs!)
    else
        a.f(m, o, ctx, integrator, a.observed_at, a.set_phase!)
    end
end

function prepare_me_affect(f, observed_at, setters)
    set_run! = get(setters, :run, nothing)
    set_epoch! = get(setters, :epoch, nothing)
    set_phase! = get(setters, :phase, nothing)
    set_discrete_outputs! = get(setters, :discrete_outputs, nothing)
    adapt = isnothing(set_phase!) ? nothing : cb -> adapt_me_callback(cb, observed_at, set_phase!)
    return MEAffect(f, observed_at, set_run!, set_epoch!, set_phase!, set_discrete_outputs!), adapt
end

function record_me_native_save!(observed_at, set_phase!, integrator, i, finalizing)
    uw_p = SciMLBase.unwrap_parameters(integrator.p)
    o = observed_at(integrator.u, uw_p, integrator.t)
    wrapper = o.wrapper
    sol = SciMLBase.get_sol(integrator)
    history = i === nothing ? find_sol_history(wrapper, sol.t) : active_me_history(wrapper)
    history === nothing && return nothing
    history.saw_save_hook = true
    if i === nothing
        empty!(history.manual_boundaries)
        history.native_affect_depth = 0
        history.retained_restart = true
        return nothing
    end
    (!finalizing && history.active) || return nothing
    MTKBase.saves_observations(observed_at, sol) || return nothing
    saved_time = Float64(sol.t[i])
    saved_time == Float64(integrator.t) || return nothing
    flushed = false
    if history.native_affect_depth > 0
        flushed = _flush_pending_pre_affect!(observed_at, set_phase!, history, integrator)
        point = observed_at(sol, i; live_parameters = uw_p)
        _same_token(point.run_id, o.run_id) && _same_token(point.event_epoch, o.event_epoch) || return nothing
        history.manual_boundaries[i] = MENativeBoundary(
            me_key(point, saved_time), i, copy(as_fmi_vector(point.inputs))
        )
        if wrapper.in_solve && wrapper.instance !== nothing && history.next_saved <= i
            flushed = save_me_points!(observed_at, set_phase!, history, o, integrator; stop_slot = i) || flushed
        end
    elseif wrapper.in_solve && wrapper.instance !== nothing
        pending_changed = history.pending_params !== nothing &&
            !isequal(
            MTKBase.observation_parameters(observed_at, integrator.u, uw_p, integrator.t),
            history.pending_params
        )
        if pending_changed
            flushed = _sync_pending_params!(
                observed_at, set_phase!, history, integrator, integrator.u, uw_p, integrator.t;
                stop_slot = i - 1
            )
        end
        if history.next_saved <= i && (
                pending_changed ||
                    (
                    history.native_boundary !== nothing && i == history.native_boundary.slot &&
                        saved_time == history.native_boundary.key[2]
                ) || (
                    has_me_output_history(history) && i > firstindex(sol.t) &&
                        Float64(sol.t[i - 1]) == saved_time
                )
            )
            flushed = save_me_points!(
                observed_at, set_phase!, history, o, integrator;
                disambiguate_current = true, stop_slot = i
            ) || flushed
        end
    end
    if flushed && wrapper.instance !== nothing
        sync_me_point!(
            wrapper, as_fmi_vector(o.state_values), as_fmi_vector(o.inputs),
            as_fmi_vector(o.params), saved_time
        )
    end
    return nothing
end

function prepare_me_step(f, observed_at, setters)
    affect, adapt = prepare_me_affect(f, observed_at, setters)
    set_phase! = get(setters, :phase, nothing)
    on_save = adapt === nothing ? nothing :
        (integrator, i, finalizing) -> record_me_native_save!(observed_at, set_phase!, integrator, i, finalizing)
    return affect, adapt, :after_callbacks, on_save
end

function _discrete_inputs_mutated(wrapper, pre_inputs, post_inputs)
    positions = wrapper.input_split.discrete_positions
    isempty(positions) && return false
    return any(i -> !isequal(pre_inputs[i], post_inputs[i]), positions)
end

struct MENativeAffect{F, O, S}
    affect!::F
    observed_at::O
    set_phase!::S
end

function (f::MENativeAffect)(integrator, args...)
    uw_p = SciMLBase.unwrap_parameters(integrator.p)
    return _run_me_native_affect!(f, integrator, uw_p, args...)
end

function _flush_pending_pre_affect!(
        observed_at, set_phase!, history, integrator, pre = history.pending_pre_affect
    )
    pre === nothing && return false
    if history.pending_pre_affect === pre
        history.pending_pre_affect = nothing
    end
    wrapper = pre.o.wrapper
    (active_me_history(wrapper) === history && wrapper.instance !== nothing) || return false
    history.next_saved <= pre.pre_len || return false
    uw_p = SciMLBase.unwrap_parameters(integrator.p)
    cur_params = _copy_param_values(
        MTKBase.observation_parameters(observed_at, integrator.u, uw_p, integrator.t)
    )
    restore = !isempty(pre.pre_ord_params) && !isequal(pre.pre_ord_params, cur_params)
    if restore
        MTKBase.set_observation_parameters!(observed_at, integrator, pre.pre_ord_params)
    end
    flushed = try
        save_me_points!(
            observed_at, set_phase!, history, pre.o, integrator, pre.before;
            stop_slot = pre.pre_len
        )
    finally
        if restore
            MTKBase.set_observation_parameters!(observed_at, integrator, cur_params)
        end
    end
    if flushed && wrapper.instance !== nothing
        sync_me_point!(wrapper, pre.pre_states, pre.pre_inputs, pre.pre_params, pre.pre_t)
    end
    return flushed
end

function _run_me_native_affect!(f::MENativeAffect, integrator, uw_p, args...)
    observed_at = f.observed_at
    o = observed_at(integrator.u, uw_p, integrator.t)
    history = active_me_history(o.wrapper)
    (history === nothing || !history.active) && return f.affect!(integrator, args...)
    times = SciMLBase.get_sol(integrator).t
    pre_inputs = copy(as_fmi_vector(o.inputs))
    pre_params = copy(as_fmi_vector(o.params))
    pre_states = copy(as_fmi_vector(o.state_values))
    pre_epoch = _snap_token(o.event_epoch)
    pre_ord_params = _copy_param_values(
        MTKBase.observation_parameters(observed_at, integrator.u, uw_p, integrator.t)
    )
    has_clocks = !isempty(observed_at.partitions)
    pre_u = has_clocks ? copy(integrator.u) : nothing
    pre_deps = has_clocks ?
        _copy_param_values(MTKBase.observation_dependencies(observed_at, integrator.u, uw_p, integrator.t)) : ()
    before = MENativeBoundary(me_key(o, integrator.t), lastindex(times), pre_inputs)
    flushed_params = _sync_pending_params!(
        observed_at, f.set_phase!, history, integrator, integrator.u, uw_p, integrator.t
    )
    defer_flush = !has_me_output_history(history) && !flushed_params &&
        history.native_boundary === nothing
    prev_pre_affect = history.pending_pre_affect
    if defer_flush
        history.pending_pre_affect = MEPreAffectPending(
            lastindex(times), before, pre_ord_params, pre_inputs, pre_params, pre_states,
            Float64(integrator.t), o
        )
    elseif save_me_points!(observed_at, f.set_phase!, history, o, integrator, before) || flushed_params
        # Saving older points can leave the FMU at a different time.
        sync_me_point!(o.wrapper, pre_states, pre_inputs, pre_params, integrator.t)
    end
    history.native_affect_depth += 1
    pre_pending = nothing
    result = try
        f.affect!(integrator, args...)
    finally
        pre_pending = defer_flush ? history.pending_pre_affect : nothing
        history.pending_pre_affect = prev_pre_affect
        history.native_affect_depth = max(0, history.native_affect_depth - 1)
    end
    post_uw_p = SciMLBase.unwrap_parameters(integrator.p)
    post = observed_at(integrator.u, post_uw_p, integrator.t)
    post_inputs = as_fmi_vector(post.inputs)
    post_params = as_fmi_vector(post.params)
    post_ord_params = MTKBase.observation_parameters(observed_at, integrator.u, post_uw_p, integrator.t)
    clocks_mutated = has_clocks &&
        !isequal(pre_deps, MTKBase.observation_dependencies(observed_at, pre_u, post_uw_p, integrator.t))
    unrecoverable = !(
        isequal(pre_params, post_params) &&
            _same_token(pre_epoch, post.event_epoch) &&
            isequal(pre_ord_params, post_ord_params) &&
            !_discrete_inputs_mutated(o.wrapper, pre_inputs, post_inputs) &&
            !clocks_mutated
    )
    state_or_input_changed = !isequal(pre_inputs, post_inputs) ||
        !isequal(pre_states, as_fmi_vector(post.state_values))
    if (unrecoverable || state_or_input_changed) && pre_pending !== nothing
        _flush_pending_pre_affect!(observed_at, f.set_phase!, history, integrator, pre_pending)
    end
    if unrecoverable
        if _advance_live_phase!(f.set_phase!, history, integrator)
            post = observed_at(integrator.u, post_uw_p, integrator.t)
        end
        history.native_affect_ran = true
        history.native_boundary =
            MENativeBoundary(me_key(post, integrator.t), lastindex(times) + 1, copy(post_inputs))
        history.pending_params = isempty(post_ord_params) ? nothing : _copy_param_values(post_ord_params)
    elseif state_or_input_changed
        history.native_boundary =
            MENativeBoundary(me_key(post, integrator.t), lastindex(times) + 1, copy(post_inputs))
    end
    return result
end

struct MEInitHook{F, C, O}
    init::F
    original_cb::C
    observed_at::O
end

function (h::MEInitHook)(cb, u, t, integrator)
    uw_p = SciMLBase.unwrap_parameters(integrator.p)
    return _run_me_init_hook!(h, cb, u, t, integrator, uw_p)
end

function _run_me_init_hook!(h::MEInitHook, cb, u, t, integrator, uw_p)
    observed_at = h.observed_at
    o = observed_at(u, uw_p, t)
    wrapper = o.wrapper
    has_clocks = !isempty(observed_at.partitions)
    if wrapper.pending_preinit !== nothing && wrapper.pending_preinit.owner.value !== integrator
        wrapper.pending_preinit = nothing
    end
    if wrapper.pending_preinit === nothing && haskey(o, :state_values)
        pre_ord_params = _copy_param_values(
            MTKBase.observation_parameters(observed_at, u, uw_p, t)
        )
        wrapper.pending_preinit = (
            inputs = copy(as_fmi_vector(o.inputs)),
            params = copy(as_fmi_vector(o.params)),
            states = copy(as_fmi_vector(o.state_values)),
            ord_params = pre_ord_params,
            u_pre = has_clocks ? copy(u) : nothing,
            deps = has_clocks ?
                _copy_param_values(MTKBase.observation_dependencies(observed_at, u, uw_p, t)) : (),
            t = Float64(t),
            owner = WeakRef(integrator),
        )
    end
    res = try
        h.init(h.original_cb, u, t, integrator)
    catch err
        wrapper.pending_preinit = nothing
        if wrapper.owner !== nothing && wrapper.owner.value === integrator
            cleanup_failed_instance!(wrapper, err; terminate = true)
            rethrow()
        end
        failures = Any[err]
        hist = find_sol_history(wrapper, SciMLBase.get_sol(integrator).t)
        hist !== nothing && (hist.retained_restart = false)
        if wrapper.owner === nothing && !wrapper.in_solve && wrapper.instance !== nothing
            try
                deactivate_me_history!(wrapper)
                reset_instance!(wrapper; terminate = true)
            catch err2
                push!(failures, err2)
            end
        end
        _cleanup_integrator_siblings!(wrapper, integrator, failures)
        length(failures) == 1 ? rethrow() : throw(CompositeException(failures))
    end
    if wrapper.pending_preinit !== nothing &&
            wrapper.pending_preinit.owner.value === integrator &&
            Float64(t) == wrapper.pending_preinit.t
        post_uw_p = SciMLBase.unwrap_parameters(integrator.p)
        post = observed_at(integrator.u, post_uw_p, t)
        post_inputs = as_fmi_vector(post.inputs)
        post_ord_params = MTKBase.observation_parameters(observed_at, integrator.u, post_uw_p, t)
        pre = wrapper.pending_preinit
        clocks_mutated = has_clocks && pre.u_pre !== nothing &&
            !isequal(pre.deps, MTKBase.observation_dependencies(observed_at, pre.u_pre, post_uw_p, t))
        if isequal(pre.params, as_fmi_vector(post.params)) &&
                isequal(pre.ord_params, post_ord_params) &&
                !_discrete_inputs_mutated(wrapper, pre.inputs, post_inputs) &&
                !clocks_mutated
            wrapper.pending_preinit = nothing
        end
    end
    return res
end

struct MEFinalizeHook{F, C}
    finalize::F
    original_cb::C
end

(h::MEFinalizeHook)(cb, u, t, integrator) = h.finalize(h.original_cb, u, t, integrator)

wrap_me_affect(affect!, observed_at, set_phase!) =
    isnothing(affect!) || affect! === MTKBase.EMPTY_AFFECT || MTKBase.is_prepared_affect(affect!) ? affect! :
    MENativeAffect(affect!, observed_at, set_phase!)

const DEFAULT_CB_INITIALIZE = SciMLBase.DiscreteCallback(Returns(false), identity).initialize
const DEFAULT_CB_FINALIZE = SciMLBase.DiscreteCallback(Returns(false), identity).finalize

wrap_me_initialize(init, original_cb, observed_at) =
    (isnothing(init) || init === DEFAULT_CB_INITIALIZE) ? init :
    MEInitHook(init, original_cb, observed_at)

wrap_me_finalize(fin, original_cb) =
    (isnothing(fin) || fin === DEFAULT_CB_FINALIZE) ? fin :
    MEFinalizeHook(fin, original_cb)

adapt_me_callback(cb, observed_at, set_phase!) = cb
function adapt_me_callback(cb::SciMLBase.CallbackSet, observed_at, set_phase!)
    return SciMLBase.CallbackSet(
        map(cb -> adapt_me_callback(cb, observed_at, set_phase!), cb.continuous_callbacks),
        map(cb -> adapt_me_callback(cb, observed_at, set_phase!), cb.discrete_callbacks)
    )
end
function adapt_me_callback(cb::SciMLBase.DiscreteCallback, observed_at, set_phase!)
    return SciMLBase.DiscreteCallback(
        cb.condition, wrap_me_affect(cb.affect!, observed_at, set_phase!);
        initialize = wrap_me_initialize(cb.initialize, cb, observed_at),
        finalize = wrap_me_finalize(cb.finalize, cb),
        cb.save_positions, cb.initializealg,
        cb.saved_clock_partitions, cb.initialize_save_discretes
    )
end
function adapt_me_callback(cb::SciMLBase.ContinuousCallback, observed_at, set_phase!)
    return SciMLBase.ContinuousCallback(
        cb.condition, wrap_me_affect(cb.affect!, observed_at, set_phase!),
        wrap_me_affect(cb.affect_neg!, observed_at, set_phase!);
        initialize = wrap_me_initialize(cb.initialize, cb, observed_at),
        finalize = wrap_me_finalize(cb.finalize, cb),
        cb.idxs, cb.rootfind, cb.interp_points,
        cb.save_positions, cb.dtrelax, cb.abstol, cb.reltol, cb.repeat_nudge,
        cb.initializealg, cb.saved_clock_partitions, cb.maybe_discontinuity, cb.initialize_save_discretes
    )
end
function adapt_me_callback(cb::SciMLBase.VectorContinuousCallback, observed_at, set_phase!)
    affect! = wrap_me_affect(cb.affect!, observed_at, set_phase!)
    return SciMLBase.VectorContinuousCallback(
        cb.condition, affect!, cb.len;
        initialize = wrap_me_initialize(cb.initialize, cb, observed_at),
        finalize = wrap_me_finalize(cb.finalize, cb),
        cb.idxs, cb.rootfind, cb.interp_points,
        cb.save_positions, cb.dtrelax, cb.abstol, cb.reltol, cb.repeat_nudge,
        cb.initializealg, cb.saved_clock_partitions, cb.maybe_discontinuity, cb.initialize_save_discretes
    )
end

"""
    $(TYPEDSIGNATURES)

Read the FMU's event indicators into `wrapper.event_indicators`.
"""
function get_event_indicators!(wrapper::FMI2InstanceWrapper)
    n = length(wrapper.event_indicators)
    n == 0 && return
    return @statuscheck FMI.fmi2GetEventIndicators!(wrapper.instance, wrapper.event_indicators, Csize_t(n))
end
function get_event_indicators!(wrapper::FMI3InstanceWrapper)
    n = length(wrapper.event_indicators)
    n == 0 && return
    return @statuscheck FMI.fmi3GetEventIndicators!(wrapper.instance, wrapper.event_indicators, Csize_t(n))
end

"""
    $(TYPEDSIGNATURES)

Synchronize a Model Exchange FMU with the solver at an accepted step or a localized
event. Notify the FMU of the completed step if required, then handle any event and
write back the FMU's state resets and discrete outputs.
"""
function fmiMEEvent!(m, o, root, integrator, observed_at, set_phase!, set_discrete_outputs! = nothing)
    wrapper = o.wrapper
    time = Float64(integrator.t)
    inputs = as_fmi_vector(o.inputs)
    params = as_fmi_vector(o.params)
    states = haskey(m, :states) ? as_fmi_vector(m.states) : Float64[]
    history = active_me_history(wrapper)
    get_instance_ME!(wrapper, inputs, params, time)
    if history !== nothing
        uw_p = SciMLBase.unwrap_parameters(integrator.p)
        _sync_pending_params!(observed_at, set_phase!, history, integrator, integrator.u, uw_p, integrator.t)
    end
    sync_me_point!(wrapper, states, inputs, params, time)

    step_event = false
    terminate = false
    if time == wrapper.pending_step_time
        step_event, terminate = wrapper.pending_step_result
        wrapper.pending_step_time = NaN
        wrapper.pending_step_result = (false, false)
    elseif time != wrapper.last_completed_step
        wrapper.last_completed_step = time
        if wrapper.needs_completed_step
            step_event, terminate = completed_step!(wrapper)
        end
    end
    if terminate
        if history !== nothing
            save_me_points!(observed_at, set_phase!, history, o, integrator)
            save_me_output!(
                wrapper, history, time, o.event_epoch, o.observation_phase,
                states, inputs, params; synchronize = true
            )
        end
        SciMLBase.terminate!(integrator)
        return (;)
    end
    input_event = discrete_inputs_changed(wrapper, inputs)
    if !(step_event || input_event || time == wrapper.next_event_time || root !== nothing)
        SciMLBase.derivative_discontinuity!(integrator, false)
        return (;)
    end

    pre_event_sample = nothing
    if history !== nothing
        history.eventful = true
        if save_me_points!(observed_at, set_phase!, history, o, integrator; disambiguate_current = true)
            sync_me_point!(wrapper, states, inputs, params, time)
        end
        save_me_output!(wrapper, history, time, o.event_epoch, o.observation_phase, states, inputs, params)
        if history.samples !== nothing
            pre_event_sample = get(
                history.samples,
                _me_sample_key(o.event_epoch, time, -Float64(length(SciMLBase.get_sol(integrator).t))),
                nothing
            )
            pre_event_sample === nothing &&
                (pre_event_sample = get_values!(zeros(length(wrapper.outputs_buffer)), wrapper, wrapper.outputs))
        end
    end
    enter_event_mode!(wrapper)
    if input_event
        split = wrapper.input_split
        set_values!(wrapper, split.discrete, view(inputs, split.discrete_positions))
        split.last .= inputs
    end
    changed = leave_event_mode!(wrapper, integrator)
    if !wrapper.in_solve
        if history !== nothing && haskey(m, :epoch)
            term_epoch = _snap_token(o.event_epoch) + 1.0
            if history.samples !== nothing && pre_event_sample !== nothing
                history.samples[_me_sample_key(term_epoch, time, o.observation_phase)] = pre_event_sample
            end
            return (; epoch = term_epoch)
        end
        return (;)
    end
    schedule_me_time_event!(wrapper, integrator)
    do_vals = haskey(m, :discrete_outputs) ?
        get_values!(zeros(length(m.discrete_outputs)), wrapper, wrapper.discrete_outputs) : nothing
    updates = (;)
    if changed && haskey(m, :states)
        reset_states = copy(states)
        get_me_states!(wrapper, reset_states)
        updates = (; updates..., states = reset_states)
    end
    if history !== nothing
        epoch = _snap_token(o.event_epoch) + 1.0
        history.live_epoch = Float64(epoch)
        event_states = changed && haskey(m, :states) ? updates.states : states
        save_me_output!(wrapper, history, time, epoch, o.observation_phase, event_states, inputs, params)
        updates = (; updates..., epoch)
    end
    # Flush siblings before writing new discrete_outputs, then resync them immediately
    # so pending_params never goes stale if step! returns before the next MEStepDue.
    if !isempty(wrapper.discrete_outputs.groups)
        notify_parts = _discrete_output_notify_parts(observed_at)
        should_notify = !isempty(notify_parts)
        should_notify &&
            _notify_sibling_me_wrappers!(wrapper, integrator, Val(:pre_sibling_event), notify_parts)
        if set_discrete_outputs! !== nothing && do_vals !== nothing
            set_discrete_outputs!(integrator, do_vals)
            should_notify &&
                _notify_sibling_me_wrappers!(wrapper, integrator, Val(:post_sibling_event), notify_parts)
        elseif do_vals !== nothing
            updates = (; updates..., discrete_outputs = do_vals)
        end
    end
    return updates
end

function _notify_sibling_me_wrappers!(wrapper, integrator, event_tag, src_parts)
    _foreach_sibling_wrapper(wrapper, integrator) do other
        other_hist = active_me_history(other)
        (other_hist === nothing || !other_hist.active || other_hist.flush_pending! === nothing) && return nothing
        other_hist.flush_pending!(other, other_hist, event_tag, src_parts)
    end
    return nothing
end


"""
    $(TYPEDSIGNATURES)

The positions of the states the FMI standard lets the caller set before a CoSimulation FMU
is initialized: those with a `start` value (`initial` exact or approx). The others are
calculated by the FMU (`initial = "calculated"`) and must not be written.
"""
settable_states(wrapper) = findall(
    vr -> any(
        mv -> fmi_kind(wrapper.fmu, mv) === real_kind(wrapper.fmu) && FMI.getStartValue(mv) !== nothing,
        FMI.modelVariablesForValueReference(wrapper.fmu, vr)
    ), wrapper.state_value_references
)

function set_initial_states!(wrapper, states)
    isempty(states) && return
    settable = settable_states(wrapper)
    isempty(settable) && return
    references = wrapper.state_value_references[settable]
    values = try
        collect(Float64, states[settable])
    catch err
        cleanup_failed_instance!(wrapper, err; terminate = false)
        rethrow()
    end
    n = Csize_t(length(references))
    if wrapper isa FMI2InstanceWrapper
        checked_call!(wrapper, FMI.fmi2SetReal, wrapper.instance, references, n, values; terminate_on_error = false)
    else
        checked_call!(wrapper, FMI.fmi3SetFloat64, wrapper.instance, references, n, values, n; terminate_on_error = false)
    end
    return nothing
end

"""
    $(TYPEDEF)

A callable parameter giving the FMU's own initial continuous states: initializes a fresh
instance with the given inputs and parameters and reads its states back. `FMIComponent`
uses it as the default initial value of each state, so a state with no `start` value gets
the value the FMU calculates, and one whose start depends on parameters follows them.
"""
struct FMUInitialStates
    """
    `:ME` or `:CS`, which decides how the instance is created.
    """
    type::Symbol
end

function (fn::FMUInitialStates)(wrapper, inputs, params, t)
    inputs, params = as_fmi_vector(inputs), as_fmi_vector(params)
    out = zeros(length(wrapper.state_value_references))
    t_f = Float64(t)
    # A running solve owns wrapper.instance; clone so mid-solve queries read initial states.
    _with_temp_instance(wrapper) do tmp
        if fn.type == :ME
            get_instance_ME!(tmp, inputs, params, t_f)
            get_me_states!(tmp, out)
        else
            get_instance_CS!(tmp, Float64[], inputs, params, t_f, nothing)
            get_cs_states!(tmp, out)
        end
    end
    return out
end

get_me_states!(wrapper::FMI2InstanceWrapper, out) = @statuscheck FMI.fmi2GetContinuousStates!(
    wrapper.instance, out, Csize_t(length(out))
)
get_me_states!(wrapper::FMI3InstanceWrapper, out) = @statuscheck FMI.fmi3GetContinuousStates!(
    wrapper.instance, out, Csize_t(length(out))
)

get_cs_states!(wrapper::FMI2InstanceWrapper, out) = @statuscheck FMI.fmi2GetReal!(
    wrapper.instance, wrapper.state_value_references, Csize_t(length(out)), out
)
get_cs_states!(wrapper::FMI3InstanceWrapper, out) = @statuscheck FMI.fmi3GetFloat64!(
    wrapper.instance, wrapper.state_value_references, Csize_t(length(out)), out, Csize_t(length(out))
)

"""
    $(TYPEDSIGNATURES)

Between solves, free a Model Exchange instance created with other parameter values than
`params`. Reading a solution after a solve evaluates the FMU, which creates an instance
with that solution's parameters; a later solve of a remade problem would otherwise reuse
it and silently run with the old values. During a solve the instance is kept: a parameter
the solve changes must not discard the FMU's internal state.
"""
function replace_stale_instance!(wrapper, params, inputs)
    if wrapper.instance !== nothing && !wrapper.in_solve && (
            !isequal(wrapper.instance_params, params) ||
                discrete_inputs_changed(wrapper, inputs)
        )
        reset_instance!(wrapper)
    end
    return nothing
end

function save_initial_me_output!(history, wrapper, inputs, params, epoch, integrator, observed_at)
    pre = wrapper.pending_preinit
    wrapper.pending_preinit = nothing
    (isempty(inputs) && isempty(params)) && return false
    sol = SciMLBase.get_sol(integrator)
    isempty(sol.t) && return false
    first(sol.t) == integrator.t || return false
    MTKBase.saves_observations(observed_at, sol) || return false
    before = nothing
    before_params = params
    before_states = nothing
    if pre !== nothing && pre.owner.value === integrator && pre.t == Float64(integrator.t)
        before = pre.inputs
        before_params = pre.params
        before_states = pre.states
    elseif is_parameter_timeseries(sol) == Timeseries()
        # The clock collection holds a copy of the initial parameters even before its first save.
        initial_parameters = parameter_values(get_parameter_timeseries_collection(sol))
        point = observed_at(integrator.u, initial_parameters, first(sol.t))
        candidate = as_fmi_vector(point.inputs)
        cand_params = as_fmi_vector(point.params)
        if !isequal(candidate, inputs) || !isequal(cand_params, params)
            init_point = observed_at(state_values(sol, firstindex(sol.t)), initial_parameters, first(sol.t))
            before = as_fmi_vector(init_point.inputs)
            before_params = as_fmi_vector(init_point.params)
            before_states = as_fmi_vector(init_point.state_values)
        end
    end
    before === nothing && return false
    # A time-zero callback can run after the first save and before the FMU initializes.
    # Discrete inputs can only be supplied to a fresh initialization or in Event Mode.
    time = Float64(integrator.t)
    wrapper.owner = WeakRef(integrator)
    try
        get_instance_ME!(wrapper, before, before_params, time, before_states)
        save_me_output!(wrapper, history, time, epoch, 0.0, before_states, before, before_params)
        history.next_saved += 1
        history.eventful = true
        history.native_boundary = MENativeBoundary(_me_sample_key(epoch, time, 0.0), lastindex(sol.t) + 1, copy(inputs))
    finally
        reset_instance!(wrapper)
    end
    return true
end

"""
    $(TYPEDSIGNATURES)

Save pending observations from the previous run before resetting the FMU for a retained restart.
"""
function seal_retained_history!(existing, wrapper, observed_at, set_phase!, integrator)
    sol = SciMLBase.get_sol(integrator)
    was_eventful = has_me_output_history(existing)
    existing.eventful = true
    existing.retained_restart = false
    existing.flush_pending! = nothing
    if MTKBase.saves_observations(observed_at, sol) && existing.next_saved <= length(sol.t) &&
            ((existing.active && wrapper.instance !== nothing) || !was_eventful)
        uw_p = SciMLBase.unwrap_parameters(integrator.p)
        saved_params = _copy_param_values(
            MTKBase.observation_parameters(observed_at, integrator.u, uw_p, integrator.t)
        )
        restore_params = existing.pending_params !== nothing &&
            !isequal(existing.pending_params, saved_params)
        if restore_params
            MTKBase.set_observation_parameters!(observed_at, integrator, existing.pending_params)
        end
        try
            if !existing.active && wrapper.instance !== nothing
                reset_instance!(wrapper)
            end
            o_seal = observed_at(integrator.u, SciMLBase.unwrap_parameters(integrator.p), integrator.t)
            save_me_points!(
                observed_at, set_phase!, existing, o_seal, integrator;
                match_epoch = false, run_id = Float64(existing.run_id), init_on_demand = true
            )
        finally
            if restore_params
                MTKBase.set_observation_parameters!(observed_at, integrator, saved_params)
            end
        end
    end
    existing.active = false
    existing.lazy_samples = nothing
    existing.pending_params = nothing
    return existing
end

"""
    $(TYPEDSIGNATURES)

An affect function for use inside an `ImperativeAffect`, run when a solve of a
Model Exchange FMU starts, resetting the instance and reading initial discrete outputs.
`o` must contain the wrapper, inputs, and parameters.
"""
function fmiMEInitialize!(
        m, o, ctx, integrator, observed_at, set_run!, set_epoch!, set_phase!, set_discrete_outputs! = nothing
    )
    wrapper = o.wrapper
    pre_init = wrapper.pending_preinit
    if pre_init !== nothing && pre_init.owner.value !== integrator
        wrapper.pending_preinit = nothing
        pre_init = nothing
    end
    pre_init_changed = pre_init !== nothing
    inputs = as_fmi_vector(o.inputs)
    params = as_fmi_vector(o.params)
    sol = SciMLBase.get_sol(integrator)
    existing = haskey(m, :epoch) ? find_sol_history(wrapper, sol.t) : nothing
    # A retained restart keeps the non-empty time vector. Its old saves belong to the
    # previous run and must never be overwritten or sent to the new FMU.
    retained = existing !== nothing && !isempty(sol.t) && (
        existing.retained_restart ||
            (existing.active && (length(sol.t) > 1 || !isequal(first(sol.t), Float64(integrator.t)))) ||
            (existing.finalized_len > 1 && length(sol.t) >= existing.finalized_len) ||
            (
            existing.finalized_len == 1 && length(sol.t) == 1 && (
                !isequal(first(sol.t), Float64(integrator.t)) ||
                    (
                    !(
                        existing.saw_save_hook || (
                            is_parameter_timeseries(sol) == Timeseries() &&
                                isdefined(integrator, :opts) &&
                                hasfield(typeof(integrator.opts), :save_discretes) &&
                                integrator.opts.save_discretes
                        )
                    ) && (
                        MTKBase.saves_observations(observed_at, sol) ?
                            _same_token(observed_at(sol, firstindex(sol.t)).run_id, existing.run_id) :
                            ismutable(sol.u[1]) && existing.finalized_u1.value === sol.u[1]
                    )
                )
            )
        )
    )
    if retained
        seal_retained_history!(existing, wrapper, observed_at, set_phase!, integrator)
    end
    existing !== nothing && (existing.retained_restart = false)
    reset_instance!(wrapper; keep_preinit = true)
    history = if haskey(m, :epoch)
        if retained
            neg_phase = haskey(m, :phase) && m.phase < 0.0
            phase0 = (!haskey(m, :phase) || neg_phase) ? 0.0 : _snap_token(o.observation_phase)
            neg_phase && _set_integrator_state!(set_phase!, integrator, 0.0)
            fresh = allocate_me_history!(wrapper, sol.t)
            fresh.eventful = true
            fresh.live_phase = phase0
            fresh.start_slot = length(sol.t) + 1
            fresh.next_saved = length(sol.t) + 1
            run_val = Float64(fresh.run_id)
            _set_integrator_state!(set_run!, integrator, run_val)
            _set_integrator_state!(set_epoch!, integrator, 0.0)
            fresh.native_boundary = MENativeBoundary(
                _me_sample_key(0.0, integrator.t, phase0),
                fresh.next_saved, copy(inputs)
            )
            fresh
        else
            fresh = allocate_me_history!(wrapper, sol.t; erase_prior = true)
            fresh.start_slot = 1
            run_val = Float64(fresh.run_id)
            for (setter!, val) in ((set_run!, run_val), (set_epoch!, 0.0), (set_phase!, 0.0))
                setter! === nothing && continue
                !isempty(sol.t) && set_saved_slot!(setter!, sol, firstindex(sol.t), val)
                # Update epoch/uprev directly rather than through ImperativeAffect's
                # writeback, which sets derivative_discontinuity=true and forces a duplicate t0 save.
                _set_integrator_state!(setter!, integrator, val)
            end
            save_initial_me_output!(fresh, wrapper, inputs, params, 0.0, integrator, observed_at)
            fresh
        end
    else
        nothing
    end
    wrapper.in_solve = true
    wrapper.owner = WeakRef(integrator)
    wrapper.solve_end = _active_solve_end(integrator)
    wrapper.last_completed_step = Float64(integrator.t)
    wrapper.last_step_time = wrapper.last_completed_step
    init_states = as_fmi_vector(o.state_values)
    get_instance_ME!(wrapper, inputs, params, wrapper.last_completed_step, init_states)
    if history !== nothing
        history.init_point = MEInitPoint(
            wrapper.last_completed_step, copy(init_states), copy(inputs), copy(params)
        )
    end
    schedule_me_time_event!(wrapper, integrator)
    wrapper.init_resync! = MEInitResync(observed_at, set_discrete_outputs!)
    do_vals = haskey(m, :discrete_outputs) ?
        get_values!(zeros(length(m.discrete_outputs)), wrapper, wrapper.discrete_outputs) : nothing
    has_do = do_vals !== nothing
    if set_discrete_outputs! !== nothing && has_do
        updates = (;)
        _write_init_discrete_outputs!(
            wrapper, integrator, observed_at, set_discrete_outputs!, do_vals,
            IdDict{Any, Nothing}(wrapper => nothing)
        )
    else
        updates = has_do ? (; discrete_outputs = do_vals) : (;)
    end
    if history !== nothing && !retained && history.next_saved == firstindex(sol.t) &&
            !isempty(sol.t) && first(sol.t) == integrator.t && MTKBase.saves_observations(observed_at, sol)
        uw_p = SciMLBase.unwrap_parameters(integrator.p)
        init_point = observed_at(integrator.u, uw_p, integrator.t)
        sol_point = observed_at(sol, firstindex(sol.t); live_parameters = uw_p)
        if isequal(as_fmi_vector(sol_point.inputs), inputs) &&
                isequal(as_fmi_vector(sol_point.state_values), as_fmi_vector(init_point.state_values))
            save_me_output!(
                wrapper, history, Float64(integrator.t), init_point.event_epoch,
                init_point.observation_phase, init_point.state_values, inputs, params;
                synchronize = true
            )
            history.next_saved += 1
        end
    end
    had_startup_change = (!retained && history !== nothing && history.eventful) ||
        pre_init_changed || has_do
    SciMLBase.derivative_discontinuity!(
        integrator,
        had_startup_change || (history !== nothing && !isdefined(integrator, :derivative_discontinuity))
    )
    wrapper.pending_preinit = nothing
    history === nothing && return updates
    history.tracked = tracking_states_saved(sol, integrator, set_run!, set_epoch!, set_phase!)
    if pre_init_changed
        history.eventful = true
    end
    history.pending_params = _snapshot_pending_params(observed_at, integrator)
    if set_phase! !== nothing
        history.flush_pending! = MEFlushPending(observed_at, set_phase!)
    end
    history.active = true
    return updates
end

"""
    $(TYPEDSIGNATURES)

The Model Exchange finalizer: marks the solve as over and frees the instance.
"""
function fmiMEFinalize!(m, o, ctx, integrator, observed_at, set_phase!)
    wrapper = o.wrapper
    history = active_me_history(wrapper)
    try
        if history !== nothing && wrapper.instance !== nothing && wrapper.in_solve
            sol = SciMLBase.get_sol(integrator)
            if history.pending_params !== nothing
                uw_p = SciMLBase.unwrap_parameters(integrator.p)
                _sync_pending_params!(observed_at, set_phase!, history, integrator, integrator.u, uw_p, integrator.t)
            end
            # Capture remaining saved points only for unreconstructible history; smooth runs
            # reconstruct lazily and flush only pending state-reset boundaries.
            if MTKBase.saves_observations(observed_at, sol)
                if has_me_output_history(history)
                    save_me_points!(observed_at, set_phase!, history, o, integrator)
                    point = if !isempty(sol.t) && sol.t[end] == integrator.t
                        observed_at(sol, lastindex(sol.t); live_parameters = integrator.p)
                    else
                        o
                    end
                    if _same_token(point.run_id, history.run_id) && _snap_token(point.observation_phase) >= 0
                        save_me_output!(
                            wrapper, history, integrator.t, point.event_epoch, point.observation_phase,
                            point.state_values, point.inputs, point.params; synchronize = true
                        )
                    end
                elseif history.native_boundary !== nothing
                    stop_slot = min(history.native_boundary.slot, length(sol.t))
                    save_me_points!(observed_at, set_phase!, history, o, integrator; stop_slot)
                end
            end
        end
    finally
        if history !== nothing
            sol_fin = SciMLBase.get_sol(integrator)
            history.finalized_len = length(sol_fin.t)
            history.finalized_u1 = isempty(sol_fin.u) ? WeakRef(nothing) : WeakRef(sol_fin.u[1])
        end
        deactivate_me_history!(wrapper, history)
        reset_instance!(wrapper)
        prune_dead_owners!(wrapper.archive)
    end
    return (;)
end

"""
    $(TYPEDSIGNATURES)

`v` as the `Vector{Float64}` FMIBase requires of the values it writes to an FMU. Solvers
can hand other vectors to the registered functions, such as the fixed-size `SVector`s used
for small systems, which FMIBase refuses.
"""
as_fmi_vector(v::Vector{Float64}) = v
as_fmi_vector(v) = Vector{Float64}(v)

function set_me_point!(wrapper::FMI2InstanceWrapper, states, t)
    @statuscheck FMI.fmi2SetTime(wrapper.instance, Float64(t))
    isempty(states) || @statuscheck FMI.fmi2SetContinuousStates(wrapper.instance, states)
    return
end

function set_me_point!(wrapper::FMI3InstanceWrapper, states, t)
    @statuscheck FMI.fmi3SetTime(wrapper.instance, Float64(t))
    isempty(states) || @statuscheck FMI.fmi3SetContinuousStates(wrapper.instance, states)
    return
end

function sync_me_point!(wrapper, states, inputs, params, t)
    set_me_point!(wrapper, states, t)
    split = wrapper.input_split
    continuous = isempty(split.discrete_positions) ? inputs : view(inputs, split.continuous_positions)
    set_values!(wrapper, split.continuous, continuous)
    tsplit = wrapper.tunable_split
    if wrapper.in_solve && wrapper.fmu.executionConfig.set_p_every_step && !isempty(tsplit.positions)
        tunable = length(tsplit.positions) == length(params) ? params : view(params, tsplit.positions)
        set_values!(wrapper, tsplit.tunable, tunable)
    end
    return
end

get_derivatives!(wrapper::FMI2InstanceWrapper, out) =
    @statuscheck FMI.fmi2GetDerivatives!(wrapper.instance, out)
get_derivatives!(wrapper::FMI3InstanceWrapper, out) =
    @statuscheck FMI.fmi3GetContinuousStateDerivatives!(wrapper.instance, out)

"""
    $(TYPEDSIGNATURES)

Update the internal state of the ME FMU and return a vector of updated values
for continuous state derivatives and output variables respectively. Needs to be a
callable struct to enable symbolic registration with an inferred return size.
"""
function (wrapper::Union{FMI2InstanceWrapper, FMI3InstanceWrapper})(
        states, inputs, params, t
    )
    states, inputs, params = as_fmi_vector(states), as_fmi_vector(inputs), as_fmi_vector(params)
    get_instance_ME!(wrapper, inputs, params, t)

    states_buffer = wrapper.states_buffer
    outputs_buffer = wrapper.outputs_buffer
    @assert length(states_buffer) == length(states)
    sync_me_point!(wrapper, states, inputs, params, t)
    # OpenModelica FMUs can clear their update flag when computing derivatives alone.
    get_values!(outputs_buffer, wrapper, wrapper.outputs)
    get_values!(wrapper.discrete_outputs_buffer, wrapper, wrapper.discrete_outputs)
    isempty(states_buffer) || get_derivatives!(wrapper, states_buffer)
    get_event_indicators!(wrapper)
    ns, no = length(states_buffer), length(outputs_buffer)
    nd, ne = length(wrapper.discrete_outputs_buffer), length(wrapper.event_indicators)
    wrapper.res_buffer[1:ns] .= states_buffer
    wrapper.res_buffer[(ns + 1):(ns + no)] .= outputs_buffer
    wrapper.res_buffer[(ns + no + 1):(ns + no + nd)] .= wrapper.discrete_outputs_buffer
    wrapper.res_buffer[(ns + no + nd + 1):(ns + no + nd + ne)] .= wrapper.event_indicators
    return wrapper.res_buffer
end

"""
    $(TYPEDSIGNATURES)

An affect function for use inside an `ImperativeAffect`. This should be triggered at the
end of the solve, regardless of whether it succeeded or failed, to reset `o.wrapper`.
"""
function fmiFinalize!(m, o, ctx, integrator)
    wrapper = o.wrapper
    reset_instance!(wrapper)
    return (;)
end

struct CSStepDue end

(::CSStepDue)(functor, t) = t == functor.step_time[] ? 1.0 : 0.0

variable_communication_step(wrapper) =
    wrapper.fmu.modelDescription.coSimulation.canHandleVariableCommunicationStepSize === true

function schedule_cs_step!(ctx, wrapper, integrator)
    ctx.step_time[] = NaN
    from = ctx.t_last[]
    finish = ctx.communication_end[]
    from < finish || return nothing
    to = ctx.grid_start[] + ctx.dt * (ctx.step_index[] + 1)
    if variable_communication_step(wrapper)
        to = min(to, finish)
    else
        to <= finish || return nothing
        # The native sum can round above the host grid point.
        ctx.stop_time !== nothing && from + ctx.dt > ctx.stop_time && return nothing
    end
    to > from ||
        throw(ArgumentError("The FMU communication period must advance time at $from."))
    ctx.step_time[] = to
    if to < _active_solve_end(integrator)
        SciMLBase.add_tstop!(integrator, to)
    end
    return nothing
end

function initialize_cs_times!(ctx, o, integrator)
    start = Float64(integrator.t)
    finish = _active_solve_end(integrator)
    finish >= start ||
        throw(ArgumentError("The solve endpoint must be at or after the start time for a Co-Simulation FMU."))
    stop_time = ctx.stop_time
    if stop_time !== nothing && stop_time < start
        throw(ArgumentError("The FMU experiment stop_time must be at or after the solve start time."))
    end
    ctx.grid_start[] = start
    ctx.step_index[] = 0
    ctx.communication_end[] = min(Float64(finish), something(stop_time, Inf))
    ctx.t_last[] = o.t
    return schedule_cs_step!(ctx, o.wrapper, integrator)
end

"""
    $(TYPEDEF)

Provides Co-Simulation output values to the initialization problem and tracks the
communication point and experiment limit during a solve.
"""
struct CSFunctor
    output_count::Int
    communication_end::Base.RefValue{Float64}
    t_last::Base.RefValue{Float64}
    stop_time::Union{Nothing, Float64}
    grid_start::Base.RefValue{Float64}
    step_index::Base.RefValue{Int}
    step_time::Base.RefValue{Float64}
    dt::Float64
end

CSFunctor(output_count, stop_time, dt) =
    CSFunctor(output_count, Ref(NaN), Ref(NaN), stop_time, Ref(NaN), Ref(0), Ref(NaN), dt)

function (fn::CSFunctor)(wrapper, states, inputs, params, t)
    states_v = as_fmi_vector(states)
    inputs_v = as_fmi_vector(inputs)
    params_v = as_fmi_vector(params)
    t_f = Float64(t)
    out = zeros(eltype(states), fn.output_count)
    _with_temp_instance(wrapper) do tmp
        get_instance_CS!(tmp, states_v, inputs_v, params_v, t_f, fn.stop_time)
        isempty(out) || get_cs_outputs!(tmp, out)
        return nothing
    end
    return out
end

@register_array_symbolic (fn::CSFunctor)(
    wrapper::Union{FMI2InstanceWrapper, FMI3InstanceWrapper}, states::Vector{<:Real},
    inputs::Vector{<:Real}, params::Vector{<:Real}, t::Real
) begin
    size = (fn.output_count,)
    eltype = eltype(states)
    ndims = 1
end

function real_references(fmu, refs)
    return FMIReference[(real_kind(fmu), vr) for vr in refs]
end

function FMI2InstanceWrapper(fmu, ders, states, outputs, params, inputs, tolerance)
    return FMI2InstanceWrapper(
        fmu, states, real_references(fmu, outputs), real_references(fmu, params),
        falses(length(params)), real_references(fmu, inputs), falses(length(inputs)),
        tolerance, FMIReference[]
    )
end

function FMI3InstanceWrapper(fmu, ders, states, outputs, params, inputs)
    return FMI3InstanceWrapper(
        fmu, states, real_references(fmu, outputs), real_references(fmu, params),
        falses(length(params)), real_references(fmu, inputs), falses(length(inputs)),
        FMIReference[]
    )
end

struct LegacyCSFunctor{W}
    state_value_references::Vector{UInt32}
    output_value_references::Vector{UInt32}
    t_end::Base.RefValue{Float64}
end

Base.@deprecate_binding FMI2CSFunctor LegacyCSFunctor{FMI2InstanceWrapper} false ", use ModelingToolkit.FMIComponent instead."
Base.@deprecate_binding FMI3CSFunctor LegacyCSFunctor{FMI3InstanceWrapper} false ", use ModelingToolkit.FMIComponent instead."

function (fn::LegacyCSFunctor{W})(wrapper::W, states, inputs, params, t) where {W}
    states = states isa SubArray ? copy(states) : states
    inputs = inputs isa SubArray ? copy(inputs) : inputs
    params = params isa SubArray ? copy(params) : params
    stop_time = fn.t_end[]
    get_instance_CS!(wrapper, states, inputs, params, t, isnan(stop_time) ? nothing : stop_time)
    refs = fn.output_value_references
    isempty(refs) && return eltype(states)[]
    out = Vector{Float64}(undef, length(refs))
    get_cs_outputs!(wrapper, out, refs)
    return length(out) == 1 ? only(out) : out
end

@register_array_symbolic (fn::LegacyCSFunctor)(
    wrapper::Union{FMI2InstanceWrapper, FMI3InstanceWrapper}, states::Vector{<:Real},
    inputs::Vector{<:Real}, params::Vector{<:Real}, t::Real
) begin
    size = (length(fn.output_value_references),)
    eltype = eltype(states)
    ndims = 1
end

function fmiCSInitialize!(m, o, _, integrator)
    ctx = o.functor
    wrapper = o.wrapper
    reset_instance!(wrapper)
    wrapper.owner = WeakRef(integrator)
    try
        initialize_cs_times!(ctx, o, integrator)
    catch err
        cleanup_failed_instance!(wrapper, err; terminate = false)
        rethrow()
    end
    wrapper.in_solve = true
    states = haskey(m, :states) ? m.states : ()
    get_instance_CS!(wrapper, states, o.inputs, o.params, Float64(o.t), ctx.stop_time)
    return read_cs_values!(m, wrapper)
end

get_cs_outputs!(wrapper, outputs) = get_values!(outputs, wrapper, wrapper.outputs)

function get_cs_outputs!(wrapper::FMI2InstanceWrapper, outputs, refs)
    return @statuscheck FMI.fmi2GetReal!(wrapper.instance, refs, outputs)
end

function get_cs_outputs!(wrapper::FMI3InstanceWrapper, outputs, refs)
    return @statuscheck FMI.fmi3GetFloat64!(wrapper.instance, refs, outputs)
end

function read_cs_values!(m, wrapper)
    haskey(m, :states) && get_cs_states!(wrapper, m.states)
    haskey(m, :outputs) && get_cs_outputs!(wrapper, m.outputs)
    return m
end

function fmiCSStep!(m, o, _, integrator)
    ctx = o.functor
    from = ctx.t_last[]
    to = ctx.step_time[]
    wrapper = o.wrapper
    variable_step = variable_communication_step(wrapper)
    h = variable_step ? to - from : ctx.dt
    if variable_step && from + h > ctx.communication_end[]
        h = prevfloat(h)
    end
    requested = from + h
    if requested != to
        grid_tol = 4 * max(eps(to), eps(requested), eps(from), variable_step ? 0.0 : eps(ctx.grid_start[]))
        if abs(requested - to) > grid_tol
            err = ErrorException("FMI Co-Simulation step endpoint $requested diverged from scheduled grid time $to.")
            cleanup_failed_instance!(wrapper, err; terminate = true)
            throw(err)
        end
    end
    states = haskey(m, :states) ? m.states : ()
    get_instance_CS!(wrapper, states, o.inputs, o.params, Float64(o.t), ctx.stop_time)
    do_cs_step!(wrapper, from, h)
    ctx.t_last[] = to
    ctx.step_index[] += 1
    try
        schedule_cs_step!(ctx, wrapper, integrator)
    catch err
        cleanup_failed_instance!(wrapper, err; terminate = true)
        rethrow()
    end
    return read_cs_values!(m, wrapper)
end

function do_cs_step!(wrapper::FMI2InstanceWrapper, from, h)
    @statuscheck FMI.fmi2DoStep(wrapper.instance, from, h, FMI.fmi2True)
    return nothing
end

function do_cs_step!(wrapper::FMI3InstanceWrapper, from, h)
    event_encountered = Ref(FMI.fmi3False)
    terminate_simulation = Ref(FMI.fmi3False)
    early_return = Ref(FMI.fmi3False)
    # On success without early return, this internal time may differ from the requested point.
    last_successful_time = Ref(FMI.fmi3Float64(NaN))
    @statuscheck FMI.fmi3DoStep!(
        wrapper.instance, from, h, FMI.fmi3True, event_encountered,
        terminate_simulation, early_return, last_successful_time
    )
    if event_encountered[] != FMI.fmi3False
        err = ErrorException("FMI 3 Co-Simulation step reported event_encountered == true, which is not supported.")
        cleanup_failed_instance!(wrapper, err; terminate = true)
        throw(err)
    end
    if terminate_simulation[] != FMI.fmi3False
        err = ErrorException("FMI 3 Co-Simulation step requested terminate_simulation.")
        cleanup_failed_instance!(wrapper, err; terminate = true)
        throw(err)
    end
    if early_return[] != FMI.fmi3False
        err = ErrorException("FMI 3 Co-Simulation step returned early (early_return == true).")
        cleanup_failed_instance!(wrapper, err; terminate = true)
        throw(err)
    end
    return nothing
end

end
