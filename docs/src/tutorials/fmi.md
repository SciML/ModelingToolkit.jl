```@meta
Draft = true
```

# Importing FMUs

ModelingToolkit is able to import FMUs following the [FMI Standard](https://fmi-standard.org/) versions 2 and 3.
This integration is done through [FMI.jl](https://github.com/JuliaFMI/FMI.jl) and requires importing it to
enable the relevant functionality. Currently Model Exchange (ME) and CoSimulation (CS) FMUs are supported.
Model Exchange handles time and state events, step events, and changes to discrete inputs
at accepted steps. Scalar ports can carry floating-point, Boolean, integer and enumeration
values. Enumerations must be exactly representable as `Float64`. For FMI 3 `Int64` and
`UInt64` ports and parameters, the supported ranges are `[-2^53, 2^53]` and `[0, 2^53]`.
Pass integer values so the range check runs before conversion to floating point.
FMI array variables and direct time derivatives of FMU outputs remain unsupported.

!!! danger "Experimental"

    This functionality is currently experimental and subject to change without a breaking release of
    ModelingToolkit.jl.

## FMUs of full models

Here, we will demonstrate the usage of an FMU of an entire model (as opposed to a single component).
First, the required libraries must be imported and the FMU loaded using FMI.jl.

```@example fmi
using ModelingToolkit, FMI, FMIZoo, OrdinaryDiffEq
using ModelingToolkit: t_nounits as t, D_nounits as D
using OrdinaryDiffEqNonlinearSolve: BrownFullBasicInit

# This is a spring-pendulum FMU from FMIZoo.jl. It is a v2 FMU
# and we are importing it in ModelExchange format.
fmu = loadFMU("SpringPendulum1D", "Dymola", "2022x"; type = :ME)
```

Following are the variables in the FMU (both states and parameters):

```@example fmi
fmu.modelDescription.modelVariables
```

Next, [`FMIComponent`](@ref ModelingToolkit.FMIComponent) is used to import the FMU as an MTK component. We provide the FMI
major version as a `Val` to the constructor, along with the loaded FMU and the type as keyword
arguments.

```@example fmi
@named model = ModelingToolkit.FMIComponent(Val(2); fmu, type = :ME)
```

Note how hierarchical names in the FMU (e.g. `mass.m` or `spring.f`) are turned into flattened
names, with `__` being the namespace separator (`mass__m` and `spring__f`).

!!! note

    Eventually we plan to reconstruct a hierarchical system structure mirroring the one indicated
    by the variables in the FMU. This would allow accessing the above mentioned variables as
    `model.mass.m` and `model.spring.f` instead of `model.mass__m` and `model.spring__f` respectively.

Derivative variables such as `der(mass.v)` use the dummy derivative notation, and are hence transformed
into a form similar to `mass__vˍt`. However, they can still be referred to as `D(model.mass__v)`.

```@example fmi
equations(model)
```

Since the FMI spec allows multiple names to alias the same quantity, ModelingToolkit.jl creates
equations to alias them. For example, it can be seen above that `der(mass.v)` and `mass.a` have the
same reference, and hence refer to the same quantity. Correspondingly, there is an equation
`mass__vˍt(t) ~ mass__a(t)` in the system.

!!! note

    Any variables and/or parameters that are not part of the FMU should be ignored, as ModelingToolkit
    creates them to manage the FMU. Unexpected usage of these variables/parameters can lead to errors.

```@example fmi
initial_conditions(model)
```

FMU parameters default to their start values. Supply the initial state values when you
construct the problem, or determine them with `initialization_eqs` on the system or
problem. Set `fmu_initial_states = true` on the component to use the FMU's own
initialization for unspecified states. Values supplied in the problem map take precedence.
Leave the option off when initialization equations determine the states.
A Co-Simulation FMU accepts initial writes only for states with a start value. It computes
states declared with `initial = "calculated"` itself.

We can simulate this model like any other ModelingToolkit system.

```@repl fmi
sys = mtkcompile(model)
prob = ODEProblem(sys, [sys.mass__s => 0.5, sys.mass__v => 0.0], (0.0, 5.0))
sol = solve(prob, Tsit5(); saveat = 0.0:0.1:5.0)
```

You can interpolate state variables throughout the solved interval. For continuous outputs,
the available times depend on the events during the solve. When the FMU stays out of
Event Mode and any supplied solver callbacks only leave continuous states changed (or leave
the FMU's states, inputs and parameters unchanged), continuous outputs support
interpolation (including across continuous-state resets with `continuity = :left` and
`continuity = :right`, as well as diagnostic or read-only callbacks). An FMI event or a
callback passed to `ODEProblem`, `solve` or `init` that changes parameters (including
ordinary parameters referenced by input expressions), discrete clocks or discrete FMU
inputs switches queries to replay from saved output samples. For replay, keep callback
merging enabled and leave `erase_callbacks` at the component's setting of `false` so the
solver can wrap each supplied callback before it runs.
Use `continuity = :left` or `continuity = :right` to choose between saved sides of an
event. Queries without a saved sample raise an error because the FMU's internal state
or inputs may be unavailable. Include additional times in `saveat` when needed.

When a callback makes several saves at the same time, use the saved index to read an
intermediate continuous output. For example, `sol[output][i]` returns the value at save
`i` when the callback changes a clocked input again before returning. Register the input
clock on the callback. If one callback writes several values to an ordinary parameter,
the solver does not record its intermediate values. Use a clocked input for that case.
A Model Exchange FMU accepts changes to discrete inputs in Event Mode, so its discrete
outputs can change later than the host input.

Restarting with `erase_sol = false` keeps the samples in the retained solution. A
restart can change the inputs or FMU state. Use saved times for continuous output
queries across a restart, as for other events.

Smooth event-free output queries and indexed reads work without saving discrete clocks
(`save_discretes = false`), during reverse-time integration, and under ordered, reordered,
or numeric state projections that keep the FMU component's states and physical dependencies
(only omitting unrelated host states from `unknowns(sys)`), and under physical-only
`save_idxs` projections for smooth solves. Time queries such as `sol(t; idxs = output)`
work under these projections as well. Under replay after an event or parameter mutation,
keep all FMU component states (including internal tracking states) along with every
discrete clock partition its inputs read; otherwise reading outputs raises an
`ArgumentError`. If a live eventful solve without tracking states shares the same FMU
wrapper as a separate smooth untracked solve, querying either rejects output replay until
the eventful solution is garbage-collected. After mutating an observed ordinary
parameter directly on a live integrator with `setp`, advance the integrator or call
`savevalues!(integrator, true)` before reading the current slot directly via
`integrator.sol[output, end]`, since an un-disambiguated read at `integrator.t`
evaluates the live integrator state. Manual `savevalues!` splitting after an
out-of-callback `setp` requires discrete saving (`save_discretes = true` on a system
with a discrete clock under an `OrdinaryDiffEqCore` solver).

```@repl fmi
sol(0.0:0.1:1.0; idxs = sys.mass__a)
```

FMUs following version 3 of the specification can be simulated with almost the same process. This time,
we will create a model from a CoSimulation FMU.

```@example fmi
fmu = loadFMU("SpringPendulum1D", "Dymola", "2023x", "3.0"; type = :CS)
@named inner = ModelingToolkit.FMIComponent(
    Val(3); fmu, communication_step_size = 0.001, type = :CS,
    reinitializealg = BrownFullBasicInit()
)
nothing # hide
```

This FMU has fewer equations, partly due to missing aliasing variables and partly due to being a CS FMU.
CoSimulation FMUs are bundled with an integrator. As such, they do not function like ME FMUs. Instead,
a callback steps the FMU at periodic intervals in time and obtains the updated state. This state is held
constant until the next time the callback triggers. The periodic interval must be specified through the
`communication_step_size` keyword argument. A smaller step size typically leads to less error but is
more computationally expensive.

The communication period uses `Float64` precision. The host schedules communication
through the solve endpoint or an earlier explicit `stop_time`. An explicit `stop_time`
is passed to the FMU as a hard experiment limit. The FMU's native experiment stop time
is undefined when `stop_time` is omitted or `NaN`.

!!! compat "ModelingToolkit v11.49.0"

    An omitted Co-Simulation `stop_time` stays undefined since v11.49.0. Earlier
    releases passed the solve endpoint `tspan[2]` to the FMU as its stop time.

Variable-step FMUs can take a shorter final step to the communication endpoint. If
rounding would carry the native request past the endpoint, the native step is rounded
down and the host publishes the sample at the scheduled time. Fixed-step FMUs take
full steps on the communication grid as long as the native request stays within any
explicit experiment limit. The host continues to its solve endpoint, holding the last
FMU sample through any remaining interval. The FMU schedules host stops only while
communication steps are due.

A successful FMI 3 step without early return completes the requested communication
point even if `lastSuccessfulTime` reports a different internal time. Early return is
unsupported.

This model alone does not have any differential variables, and calling `mtkcompile` will lead
to an `System` with no unknowns.

```@example fmi
mtkcompile(inner)
```

Simulating this model will cause the OrdinaryDiffEq integrator to immediately finish, and will not
trigger the callback. Thus, we wrap this system in a trivial system with a differential variable.

```@example fmi
@variables x(t) = 1.0
@mtkcompile sys = System([D(x) ~ x], t; systems = [inner])
```

We can now simulate `sys`.

```@example fmi
prob = ODEProblem(sys, [sys.inner.mass__s => 0.5, sys.inner.mass__v => 0.0], (0.0, 5.0))
sol = solve(prob, Tsit5())
```

The variables of the FMU are discrete, and their timeseries can be obtained at intervals of
`communication_step_size`.

```@example fmi
sol[sys.inner.mass__s]
```

## FMUs of components

FMUs can also be imported as individual components. For this example, we will use custom FMUs used
in the test suite of ModelingToolkit.jl.

```@example fmi
fmu = loadFMU(
    joinpath(@__DIR__, "..", "..", "..", "test", "fmi", "fmus", "SimpleAdder.fmu");
    type = :ME
)
fmu.modelDescription.modelVariables
```

With `fmu_initial_states = true`, this FMU computes the initial state `c = 1`.

```@example fmi
@named initial_adder = ModelingToolkit.FMIComponent(
    Val(2); fmu, type = :ME, fmu_initial_states = true
)
@mtkcompile initialized = System(
    [initial_adder.a ~ 1.0, initial_adder.b ~ 2.0], t; systems = [initial_adder]
)
initialized_sol = solve(ODEProblem(initialized, [], (0.0, 0.1)), Tsit5())
@assert initialized_sol[initialized.initial_adder.c][1] == 1.0
initialized_sol
```

This FMU is equivalent to the following model:

```julia
@mtkmodel SimpleAdder begin
    @variables begin
        a(t)
        b(t)
        c(t)
        out(t)
        out2(t)
    end
    @parameters begin
        value = 1.0
    end
    @equations begin
        out ~ a + b + value
        D(c) ~ out
        out2 ~ 2c
    end
end
```

`a` and `b` are inputs, `c` is a state, and `out` and `out2` are outputs of the component.

```@repl fmi
@named adder = ModelingToolkit.FMIComponent(
    Val(2); fmu, type = :ME, reinitializealg = BrownFullBasicInit()
);
isinput(adder.a)
isinput(adder.b)
isoutput(adder.out)
isoutput(adder.out2)
```

ModelingToolkit recognizes input and output variables of the component, and attaches the appropriate
metadata. We can now use this component as a subcomponent of a larger system.

```@repl fmi
@variables a(t) b(t) c(t) [guess = 1.0];
@mtkcompile sys = System(
    [
        adder.a ~ a, adder.b ~ b, D(a) ~ t,
        D(b) ~ adder.out + adder.c, c^2 ~ adder.out + adder.value,
    ],
    t;
    systems = [adder]
)
equations(sys)
```

Note how the output `adder.out` is used in an algebraic equation of the system. We have also given
`sys.c` a guess, expecting it to be solved for by initialization. ModelingToolkit is able to use
FMUs in initialization to solve for initial states. For a solver that needs a Jacobian
through a Model Exchange FMU, select finite differences.

```@example fmi
prob = ODEProblem(
    sys, [sys.adder.c => 2.0, sys.a => 1.0, sys.b => 1.0, sys.adder.value => 2.0],
    (0.0, 1.0)
)
solve(prob, Rodas5P(autodiff = AutoFiniteDiff()))
```

CoSimulation FMUs follow a nearly identical process. Since CoSimulation FMUs operate using callbacks,
after triggering the callbacks and altering the discrete state the algebraic equations may no longer
be satisfied. To resolve for the values of algebraic variables, we use the `reinitializealg` keyword
of `FMIComponent`. This is a DAE initialization algorithm to use at the end of every callback. Since
CoSimulation FMUs are not directly involved in the RHS of the system - instead operating through
callbacks - we can use a solver with automatic differentiation.

```@example fmi
fmu = loadFMU(
    joinpath(@__DIR__, "..", "..", "..", "test", "fmi", "fmus", "SimpleAdder.fmu");
    type = :CS
)
@named adder = ModelingToolkit.FMIComponent(
    Val(2); fmu, type = :CS, communication_step_size = 1.0e-3,
    reinitializealg = BrownFullBasicInit()
)
@mtkcompile sys = System(
    [
        adder.a ~ a, adder.b ~ b, D(a) ~ t,
        D(b) ~ adder.out + adder.c, c^2 ~ adder.out + adder.value,
    ],
    t;
    systems = [adder]
)
prob = ODEProblem(
    sys, [sys.adder.c => 2.0, sys.a => 1.0, sys.b => 1.0, sys.adder.value => 2.0],
    (0.0, 1.0)
)
solve(prob, Rodas5P())
```

Each `FMIComponent` wrapper owns a single mutable native FMU instance and is not
thread-safe for concurrent solves (for example `EnsembleThreads()`) or concurrent
post-solve queries sharing the same problem.
