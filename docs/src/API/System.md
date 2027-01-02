# [The `System` type](@id System_type)

ModelingToolkit.jl uses `System` to symbolically represent all types of numerical problems.
Users create `System`s representing the problem they want to solve and `mtkcompile` transforms
them into a format ModelingToolkit.jl can generate code for (alongside performing other
optimizations).

```@docs
System
ModelingToolkit.AbstractSystem
```

The rules that hold for every `AbstractSystem`, and the generic functions available on any
subtype, are stated in
[The `AbstractSystem` Interface](@ref abstract_system_interface).

## Utility constructors

Several utility constructors also exist to easily construct alternative system formulations.
`NonlinearSystem`, `ODESystem`, `DiscreteSystem` and `ImplicitDiscreteSystem` are deprecated
aliases for `System` kept for compatibility with ModelingToolkit v9; they emit a deprecation
warning and are documented here so that the warning has a target to look up.

```@docs
NonlinearSystem
SDESystem
JumpSystem
OptimizationSystem
ODESystem
DiscreteSystem
ImplicitDiscreteSystem
```

## `getproperty` syntax

ModelingToolkit allows obtaining in a system using `getproperty`. For a system `sys` with a
subcomponent `inner` containing variable `var`, `sys.inner.var` will obtain the appropriately
namespaced version of `var`. Note that this can also be used to access subsystems (`sys.inner`)
or analysis points.

!!! note

    By default, top-level systems not marked as `complete` will apply their namespace. Systems
    marked as `complete` will not do this namespacing. This namespacing behavior can be toggled
    independently of whether the system is completed using [`toggle_namespacing`](@ref) and the
    current namespacing behavior can be queried via [`ModelingToolkit.does_namespacing`](@ref).

```@docs
Base.getproperty(::ModelingToolkit.AbstractSystem, ::Symbol)
```

## Functions for querying system equations

```@docs
has_diff_eqs
has_alg_eqs
get_diff_eqs
get_alg_eqs
has_diff_equations
has_alg_equations
diff_equations
alg_equations
ModelingToolkit.is_alg_equation
ModelingToolkit.is_diff_equation
```

## String parsing

ModelingToolkit can parse system variables from strings.

```@docs
ModelingToolkit.parse_variable
```

## Dumping system data

```@docs
ModelingToolkit.dump_unknowns
ModelingToolkit.dump_parameters
```

```@docs; canonical = false
ModelingToolkit.dump_variable_metadata
```

## Inputs and outputs

```@docs
ModelingToolkit.has_inputs
ModelingToolkit.get_inputs
ModelingToolkit.inputs
ModelingToolkit.has_outputs
ModelingToolkit.get_outputs
ModelingToolkit.outputs
ModelingToolkit.bound_inputs
ModelingToolkit.unbound_inputs
ModelingToolkit.bound_outputs
ModelingToolkit.unbound_outputs
ModelingToolkit.is_bound
```

## Debugging utilities

```@docs
debug_system
```

## Input validation

The following values can be passed to the `check` keyword of `System` to toggle validation
of input. Flags can be combined with bitwise `|` and `&`.

```@docs
ModelingToolkit.CheckAll
ModelingToolkit.CheckNone
ModelingToolkit.CheckComponents
ModelingToolkit.CheckUnits
```

These can also be used by custom `AbstractSystem` subtypes.

## Utility functions

These utility functions can be useful when manipulating systems, especially when building
custom `AbstractSystem` subtypes.

```@docs
ModelingToolkit.collect_scoped_vars!
ModelingToolkit.collect_var_to_name!
ModelingToolkitBase.collect_expression_vars!
ModelingToolkit.collect_vars!
ModelingToolkit.eqtype_supports_collect_vars
ModelingToolkit.modified_unknowns!
ModelingToolkitBase.convert_bindings_for_time_independent_system
ModelingToolkitBase.expand_record_equations
```

## Namespace manipulation

ModelingToolkit namespaces variables from subsystems when using them in a parent system to
disambiguate from identically named variables in other subsystems or the parent system. The
following functions are useful for manipulating namespacing functionality.

```@docs
ModelingToolkit.renamespace
ModelingToolkit.namespace_equations
@nonamespace
@namespace
```

## Linearization and Analysis

Functions for linearization and analysis of systems.

```@docs
AnalysisPoint
ap_var
linearization_ap_transform
get_sensitivity_function
get_comp_sensitivity_function
get_looptransfer_function
get_sensitivity
get_comp_sensitivity
get_looptransfer
open_loop
isolate_subsystem
```

`isolate_subsystem` extracts the plant from an unsimplified feedback system using analysis
points as boundaries.

```@example ISOLATE_SUBSYSTEM
using ModelingToolkit
using ModelingToolkitStandardLibrary.Blocks
using ModelingToolkit: t_nounits as t

@named plant = FirstOrder(k = 1, T = 1)
@named controller = Gain(k = -1)
eqs = [
    connect(controller.output, :plant_input, plant.input)
    connect(plant.output, :plant_output, controller.input)
]
@named closed_loop = System(eqs, t, systems = [plant, controller])

isolated, input_vars, output_vars =
    isolate_subsystem(closed_loop, closed_loop.plant_input, closed_loop.plant_output)
isequal(only(input_vars), plant.input.u), isequal(only(output_vars), plant.output.u)
```
