"""
    descriptor_form(sys, inputs, outputs; unknowns = nothing, op = nothing)

Extract the sparse descriptor form

```math
E x' = A x + B u + g(t, p), \\qquad y = C x + D u
```

of the system `sys`, with `E`, `A`, `B`, `C` and `D` free of the independent variable and
of `x` (they may depend on parameters). `sys` is either compiled with `mtkcompile`
(possibly `mtkcompile(sys; inputs, outputs)`) or only completed with `complete(sys)`, which
flattens it and expands its connections; the equations may then be in any user form. Each equation `lhs ~ rhs` gives the row
`lhs - rhs = E x' - A x - B u - g`, so the rows follow the equation order. No dense matrix
is formed and `E` is returned as is: it is singular when the system has algebraic
equations.

The form is checked symbolically, never by sampling: every coefficient is extracted with
`Symbolics.LinearExpander`, as in [`calculate_A_b`](@ref).

- An unknown fixed by an equation that contains no other unknown and no input, with a
  nonzero numeric coefficient (such as a source node `v ~ sin(w * t)` or `v ~ V0`), is
  forcing, not state: it is eliminated, its value is substituted into the other equations,
  and it is listed in the `forcing` field. An unknown whose coefficient depends on
  parameters (`p * z ~ 0`) is kept in the block, since the coefficient could vanish.
- A remainder in the independent variable and parameters only goes into `g(t, p)`.
- An output is substituted with the observed equations and the eliminated forcing; it may
  be an unknown, an observed variable or an expression.

# Arguments

- `sys`: a time-dependent system completed with `split = true` (the default). Its equations
  may contain first derivatives of unknowns; higher derivatives, derivatives of inputs or
  parameters, and other operators such as shifts or `Pre` are refused, as are outputs that
  contain any of them.
- `inputs`: the inputs `u`. They are excluded from `x`. Array inputs are scalarized.
- `outputs`: the outputs `y`. Array outputs are scalarized.

# Keyword arguments

- `unknowns = nothing`: the unknowns of the block, a subset of `unknowns(sys)`; `nothing`
  means all of them. Without `op`, only the equations whose unknowns all lie in the
  block form the rows (so the block may have fewer rows than unknowns); with `op`, the
  block names the unknowns whose equations must be affine.
- `op = nothing`: an operating point, a dictionary or collection of pairs from unknowns
  (and optionally inputs and parameters) to values. If given, `x` is all unknowns, and an
  equation that is not affine (and lies outside the named block, when `unknowns` is
  given) is not refused: it is linearised at `op` with its symbolic Jacobian `J`, so that
  `E`, `A`, `B` hold its small-signal coefficients and `g` its Taylor constant
  `J * w_op - r(w_op)`, where `w = [x'; x; u]` and `r` is the residual of the equation.
  The linearisation is at `x' = 0`, so `op` takes no derivatives, and the equation must be
  affine in `x'` with coefficients free of `x'` (they may depend on `x` and `u`, and are
  evaluated at `op`); missing inputs default to zero. `C` and `D` of a nonlinear output are
  its Jacobian at `op`; the output offset is not represented. Parameters in `op` become
  the default parameter values.

Throws an `ArgumentError` naming every equation (or output) not of the form, including
those that would need a symbol that is not an unknown, input or parameter of `sys` (such as
a delayed state `x(t - 1)`, or the derivative of a callable parameter when linearising), and
for a system without an independent variable.

# Returns

A `DescriptorForm` `ds` with the fields `unknowns` (`x`), `inputs`, `outputs`, `equations`
(one per row), `forcing` (the eliminated forcing unknowns), `linearized` (the rows
linearised at `op`) and `p` (the default parameters). `E, A, B, C, D = ds(p)` returns the
matrices as `SparseMatrixCSC`s for the parameter values `p` (an `MTKParameters`, a map of
parameter values, or nothing for the values `ds` was built with), and `ds.g(t, p)` the
forcing vector. Only the nonzero values are recomputed, so a parameter change needs no
rebuild.

!!! note
    The methods are implemented in a package extension: load them with `using LinearSolve`.

# Examples

```julia
using ModelingToolkit, LinearSolve
using ModelingToolkit: t_nounits as t, D_nounits as D

@parameters R = 1.0 C = 1.0
@variables v(t) = 0.0 u(t) [input = true] y(t) [output = true]
@named rc = System([C * D(v) ~ (u - v) / R, y ~ v], t)
ds = descriptor_form(mtkcompile(rc; inputs = [u], outputs = [y]), [u], [y])
E, A, B, Cy, Dy = ds()
```
"""
function descriptor_form end
