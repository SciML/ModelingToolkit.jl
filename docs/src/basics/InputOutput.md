# [Input output](@id inputoutput)

An input-output system is a system on the form

```math
\begin{aligned}
M \dot x &= f(x, u, p, t) \\
y &= g(x, u, p, t)
\end{aligned}
```

where ``x`` is the state, ``u`` is the input and ``y`` is an output (in some contexts called an _observed variables_ in MTK).

While many uses of ModelingToolkit for simulation do not require the user to think about inputs and outputs (IO), there are certain situations in which handling IO explicitly may be important, such as

  - Linearization
  - Control design
  - System identification
  - FMU export
  - Real-time simulation with external data inputs
  - Custom interfacing with other simulation tools

This documentation page lists utilities that are useful for working with inputs and outputs in ModelingToolkit.

## [Specifying inputs and outputs to `mtkcompile`](@id connector_flow_io)

The `inputs` and `disturbance_inputs` keywords of [`mtkcompile`](@ref) specify variables
supplied externally. These variables are converted to parameters and excluded from the
equation/unknown balance check. The `outputs` keyword records variables as outputs of the
compiled system (see [`outputs`](@ref)), for use by tools such as linearization and
control-function generation. Apart from the connector-flow handling below, it does not
change how the system is simplified; an output may end up as an unknown or as an observed
variable.

If a `Flow` variable of one of the compiled system's own top-level connectors (including
connector-array elements or a connector nested in one) is listed in any of these keywords,
MTK does not generate the default `0 ~ flow` equations for any flow variables of that
connector. For an array flow, listing even one element omits the default zero-flow equations
for the entire array. Flow inputs and disturbance inputs become parameters supplied
externally; flows listed only as outputs must be determined by the model's other equations.
For example, listing a top-level pin's current `pin.i` as an output omits the default
`0 ~ pin.i` equation.
The omission also applies when that connector is connected inside the model; equations
from explicit connections are still generated. Each nested connector is handled independently: listing a
parent connector's flow does not omit its child connectors' zero-flow equations. Flows of
subcomponents' connectors, such as `R.p.i`, are unaffected.

Listing a potential variable, such as the voltage `pin.v`, does not omit the default
zero-flow equation. A flow input, disturbance input, or output on a connector containing
stream variables, including in nested connectors, throws an error. If compiling a model
with a flow output fails with a structural imbalance, an informational message identifies
the connector whose default zero-flow equations were omitted, and the original error is
preserved. A flow listed as an output and not also as an input or disturbance input must
appear in some equation, even with `fully_determined = false`.

## Generating a dynamics function with inputs, ``f``

ModelingToolkit can generate the dynamics of a system, the function ``M\dot x = f(x, u, p, t)`` above, such that the user can pass not only the state ``x`` and parameters ``p`` but also an external input ``u``. To this end, the function [`ModelingToolkit.generate_control_function`](@ref) exists.

This function takes a vector of variables that are to be considered inputs, i.e., part of the vector ``u``. Alongside returning the function ``f``, [`ModelingToolkit.generate_control_function`](@ref) also returns the chosen state realization of the system after simplification. This vector specifies the order of the state variables ``x``, while the user-specified vector `u` specifies the order of the input variables ``u``.

!!! note "Un-simplified system"

    This function expects `sys` to be un-simplified, i.e., `mtkcompile` or `@mtkcompile` should not be called on the system before passing it into this function. `generate_control_function` calls a special version of `mtkcompile` internally.

### Example:

The following example implements a simple first-order system with an input `u` and state `x`. The function `f` is generated using `generate_control_function`, and the function `f` is then tested with random input and state values.

```@example inputoutput
using ModelingToolkit
import ModelingToolkit: t_nounits as t, D_nounits as D
@variables x(t) = 0 u(t) = 0 y(t)
@parameters k = 1
eqs = [
    D(x) ~ -k * (x + u)
    y ~ x
]

@named sys = System(eqs, t)
(; f, dvs, ps, io_sys) = ModelingToolkit.generate_control_function(
    sys, [u]; simplify = true
)
nothing # hide
```

We can inspect the state realization chosen by MTK

```@example inputoutput
dvs
```

as expected, `x` is chosen as the state variable.

```@example inputoutput
using Test # hide
@test isequal(dvs[], x) # hide
@test isequal(ps, [k]) # hide
nothing  # hide
```

Now we can test the generated function `f` with random input and state values

```@example inputoutput
p = [1]
x_val = [rand()]
u_val = [rand()]
@test f[1](x_val, u_val, p, 1) ≈ -p[] * (x_val + u_val)
```

## Generating an output function, ``g``

ModelingToolkit can also generate a function that computes a specified output of a system, the function ``y = g(x, u, p, t)`` above. This is done using the function [`ModelingToolkit.build_explicit_observed_function`](@ref). When generating an output function, the user must specify the output variable(s) of interest, as well as any inputs if inputs are relevant to compute the output.

The order of the user-specified output variables determines the order of the output vector ``y``.

```@example inputoutput
g = ModelingToolkit.build_explicit_observed_function(io_sys, [x + u * t]; inputs = [u])
@test g([1.0], [2.0], p, 3.0) ≈ [7.0]
```

## Input-output variable metadata

See [Symbolic Metadata](@ref symbolic_metadata). Metadata specified when creating variables is not directly used by any of the functions above, but the user can use the accessor functions `ModelingToolkit.inputs(sys)` and `ModelingToolkit.outputs(sys)` to obtain all variables with such metadata for passing to the functions above. The presence of this metadata is not required for any IO functionality and may be omitted.

## Linearization

See [Linearization](@ref linearization).

## Docstrings

```@index
Pages = ["InputOutput.md"]
```

```@docs; canonical=false
ModelingToolkit.generate_control_function
ModelingToolkit.build_explicit_observed_function
```
