# [Model building reference](@id model_building_api)

This page lists functionality and utilities related to building hierarchical models. It is
recommended to read the page on the [`System`](@ref System_type) before this.

## Common definitions of `t` and `D`

ModelingToolkit provides common definitions for the independent variable `t` (time) and the
derivative with respect to it `D`.

```@docs
ModelingToolkit.t_nounits
ModelingToolkit.D_nounits
ModelingToolkit.t
ModelingToolkit.D
```

Users are recommended to use the appropriate common definition in their models. The required
definitions can be imported with convenient aliased names. For example:

```julia
using ModelingToolkit: t_nounits as t, D_nounits as D
```

Allows using `t` and `D` to refer to `t_nounits` and `D_nounits` respectively.

## Hierarchical model composition

The `System` data structure can represent a tree-like hierarchy of systems for building models
from composable blocks. The [`ModelingToolkit.get_systems`](@ref) function can be used for
querying the subsystems of a system. The `@component` macro should be used when writing
building blocks for model composition.

```@docs
@component
```

Every constructor function should build either a component or a connector. Components define
the dynamics of the system. Connectors are used to connect components together and propagate
information between them. See also [`@connector`](@ref).

### Scoping of variables

When building hierarchical systems, is is often necessary to pass variables from a parent system
to the subsystems. If done naively, this will result in the child system assuming it "owns" the
variables passed to it and any occurrences of those variables in the child system will be
namespaced. To prevent this, ModelingToolkit has the concept of variable scope. The scope allows
specifying which system a variable belongs to relative to the system in which it is used.

```@docs
LocalScope
ParentScope
GlobalScope
```

Note that the scopes must be applied to _individual variables_ and not expressions. For example,
`ParentScope(x + y)` is incorrect. Instead, `ParentScope(x) + ParentScope(y)` is the correct usage.
Applying the same scope (more generally, the same function) to all variables in an expression is a
common task, and ModelingToolkit exposes a utility for the same:

```@docs
ModelingToolkit.apply_to_variables
```

It is still tedious to manually use `apply_to_variables` on any symbolic expression passed to a
subsystem. The `@named` macro automatically wraps all symbolic arguments in `ParentScope` and
uses the identifier being assigned as the name of the system.

```@docs
@named
```

### Exploring the tree structure

The `System` type implements the `AbstractTrees` interface. This can be used to explore the
hierarchical structure.

```@docs
hierarchy
```

### [Connection semantics](@id connect_semantics)

ModelingToolkit implements connection semantics similar to those in the [Modelica specification](https://specification.modelica.org/maint/3.6/connectors-and-connections.html).
We do not support the concept of `inner` and `outer` elements or `expandable` connectors.
Connectors in ModelingToolkit are systems with the appropriate metadata added via the `@connector`
macro.

```@docs
connect
domain_connect
@connector
Connection
```

Connections can be expanded using `expand_connections`.

```@docs
expand_connections
```

Similar to the `stream` and `flow` keyword arguments in the specification, ModelingToolkit
allows specifying how variables in a connector behave in a connection.

```@docs
ModelingToolkit.Equality
Flow
Stream
```

These are specified using the `connect` metadata. ModelingToolkit also supports `instream`.
Refer to the Modelica specification on [Stream connectors](https://specification.modelica.org/maint/3.6/stream-connectors.html)
for more information.

```@docs
instream
```

Connectors marked as 3D multibody frames carry a rotation matrix, from which the angular
velocity of the frame can be computed.

```@docs
ModelingToolkit.get_w
```

### System composition utilities

```@docs
extend
compose
substitute_component
```

### Flattening systems

The hierarchical structure can be flattened. This operation is performed during simplification.

```@docs
flatten
```

## System simplification

`System`s can be simplified to reformulate them in a way that enables it to be solved numerically,
and also perform other optimizations. This is done via the `mtkcompile` function. Connection expansion
and flattening are preprocessing steps of simplification.

`structural_simplify` and `@mtkbuild` are the deprecated ModelingToolkit v9 spellings. They
forward to `mtkcompile`/`@mtkcompile` after emitting a deprecation warning, and are
documented here so that the warning has a target to look up.

```@docs
mtkcompile
@mtkcompile
structural_simplify
@mtkbuild
```

### Diagnostic output

The `verbose` keyword of `mtkcompile`, of the problem constructors, and of other
functions accepts an `MTKVerbosity`. See [Controlling verbosity](@ref) for examples.

```@docs
MTKVerbosity
ModelingToolkitBase.MTKVerbosityCtx
```

It is also possible (though not always advisable) to build numerical problems from systems without
passing them through `mtkcompile`. To do this, the system must first be marked as "complete" via
the `complete` function. This process is used to indicate that a system will not be modified
further and allows ModelingToolkit to perform any necessary preprocessing to it. `mtkcompile`
calls `complete` internally.

```@docs
complete
@mtkcomplete
```

### Exploring the results of simplification

Similar to how [`full_equations`](@ref) returns the equations of a system with all variables
eliminated during `mtkcompile` substituted, we can perform this substitution on an arbitrary
expression.

```@docs
ModelingToolkit.substitute_observed
ModelingToolkit.empty_substitutions
ModelingToolkit.get_substitutions
```

### Experimental simplification

ModelingToolkit may have a variety of experimental simplification passes. These are not
enabled by default, but can be used by passing to the `additional_passes` keyword argument
of `mtkcompile`.

```@docs
ModelingToolkit.IfLifting
```

## Event handling

Time-dependent systems may have several events. These are used to trigger discontinuities
in the model. They compile to standard callbacks from `DiffEqCallbacks.jl`.

```@docs
ModelingToolkit.SymbolicContinuousCallback
ModelingToolkit.SymbolicDiscreteCallback
ModelingToolkit.AssignmentAffect
```

The affect functions for the above callbacks can be symbolic or user-defined functions.
Symbolic affects are handled using equations as described in the [Events](@ref events)
section of the documentation. User-defined functions can be used via `ImperativeAffect`.

```@docs
ModelingToolkit.ImperativeAffect
```

Components that need to adapt solver callbacks or inspect saved solution observations
can pass `prepare` to `ImperativeAffect`. During callback compilation,
`prepare(f, observe, setters)` returns a four-argument affect and an optional function
that wraps supplied and non-prepared callbacks. For discrete events in an `ODEProblem`,
those problems set `erase_callbacks = false` so the solver can apply the wrapper when it
merges callbacks, an optional third return value of `:after_callbacks` runs the event
after supplied callbacks, and an optional fourth return value `on_save(integrator, i, finalizing)`
receives discrete save-slot notifications from `OrdinaryDiffEqCore`, where `i` is the
saved index (or `nothing` before callbacks restart with `erase_sol = false`) and
`finalizing` is `true` during finalization, including an automatic endpoint save.

A component that records optional output samples can check whether the selected states
and discrete clock partitions suffice before reading `observe(sol, i; live_parameters)`,
which evaluates `state_values(sol, i)` with `live_parameters` (defaulting to
`parameter_values(sol)`).

```@docs
ModelingToolkitBase.saves_observations
ModelingToolkitBase.notify_discrete_save!
ModelingToolkitBase.is_prepared_affect
ModelingToolkitBase.observed_scope_cache
ModelingToolkitBase.observed_source
ModelingToolkitBase.observation_dependencies
ModelingToolkitBase.observation_parameters
ModelingToolkitBase.set_observation_parameters!
```

### Internal event helper

```@docs
ModelingToolkitBase.ZeroCrossing
```

### Running affects outside the integrator

Some packages run the affects of a system's events somewhere other than the integrator they
were compiled for, e.g. inside a GPU kernel that steps many trajectories, while keeping
ModelingToolkit's event timing. The `affect_transform` keyword of the problem constructors
is a function `(affect, event, sys; role) -> affect` that is applied to every compiled
affect before it is put in its callback. `role` is one of `:affect`, `:affect_neg`,
`:initialize` and `:finalize`, and the transform runs once per role even when an event uses
the same affect for both edges. It runs only for the slots an event defines; a slot without
an affect keeps the placeholder its callback uses (e.g. `EMPTY_AFFECT`), which callbacks
recognize by identity. The problem passes `save_discretes` to `solve`. With a solver that
supports it, `save_discretes = false` disables saving the discrete parameters that events
update. JumpProcesses' `SSAStepper` ignores the stored option and rejects it when passed to
`solve`.

A compiled `ImperativeAffect` is a `FunctionalAffect`. `without_parameter_hooks` removes the
integrator-only hooks from its setters, after which it reads and writes only through
`state_values`, `parameter_values` and `current_time` of whatever it is called with
in systems without delays. The readers returned by `functional_affect_parts` take
`(u, p, t)` without delays or `(u, history, p, t)` on delay systems.

```julia
using ModelingToolkit, OrdinaryDiffEq
using ModelingToolkit: t_nounits as t, D_nounits as D

@variables x(t) = 1.0
@discretes h(t) = 0.0
tick = ModelingToolkit.ImperativeAffect(modified = (; h), observed = (; x)) do m, o, c, integ
    (; h = m.h + 0.1 * o.x)
end
@mtkcompile sys = System(
    [D(x) ~ -x + h], t;
    discrete_events = [ModelingToolkit.SymbolicDiscreteCallback(0.1, tick; discrete_parameters = [h])]
)

stripped = []
function strip_hooks(affect, event, sys; role)
    affect isa ModelingToolkit.FunctionalAffect || return affect
    push!(stripped, ModelingToolkit.without_parameter_hooks(affect))
    return last(stripped)
end
prob = ODEProblem(sys, [], (0.0, 1.0); affect_transform = strip_hooks, save_discretes = false)
isbits(only(stripped)) # true
```

```@docs
ModelingToolkit.FunctionalAffect
ModelingToolkit.without_parameter_hooks
ModelingToolkit.functional_affect_parts
ModelingToolkit.EMPTY_AFFECT
```

## Jump processes

Systems can contain jumps, which are handled by
[JumpProcesses.jl](https://docs.sciml.ai/JumpProcesses/stable/). The jump types of that
package are used directly, with the exception of mass action jumps: symbolic rate
expressions must already carry their combinatorial scaling, so ModelingToolkit provides a
constructor that builds a `MassActionJump` without rescaling the rate.

```@docs
SymbolicMassActionJump
```

## Modelingtoolkitize

ModelingToolkit can take some numerical problems created non-symbolically and build a
symbolic representation from them.

```@docs
modelingtoolkitize
```

## Using FMUs

ModelingToolkit is capable of importing FMUs as black-box symbolic models. Currently only
a subset of FMU features are supported. This functionality requires importing `FMI.jl`.

```@docs
ModelingToolkit.FMIComponent
```

## Model transformations

ModelingToolkit exposes a variety of transformations that can be applied to models to aid in
symbolic analysis.

```@docs
liouville_transform
fractional_to_ordinary
linear_fractional_to_ordinary
change_of_variables
stochastic_integral_transform
Girsanov_transform
change_independent_variable
add_accumulations
noise_to_brownians
convert_system_indepvar
subset_tunables
respecialize
```

## Hybrid systems

Hybrid systems are dynamical systems involving one or more discrete-time subsystems. These
discrete time systems follow clock semantics - they are synchronous systems and the relevant
variables are only defined at points where the clock ticks.

While ModelingToolkit is unable to simplify, compile and solve such systems on its own, it
has the ability to represent them. Compilation strategies can be implemented independently
on top of [`ModelingToolkitBase.mtkcompile`](@ref) using the `additional_passes` functionality.

!!! warning

    These operators are considered experimental API.

```@docs; canonical = false
Sample
Hold
SampleTime
```
