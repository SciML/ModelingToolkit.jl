"""
    input_affine_form(eqs, inputs)

Extract control-affine (input-affine) form from symbolic equations.

Given a system of equations of the form `ẋ = F(x, u)` where `x` is the state
and `u` are the inputs, this function extracts the control-affine representation:
`ẋ = f(x) + g(x)*u`

where:
- `f(x)` is the drift term (dynamics without inputs)
- `g(x)` is the input matrix

# Arguments
- `eqs`: Vector of explicit differential equations `D(state) ~ rhs`. Each left-hand
  side must be a standalone derivative of a state variable, and each right-hand side
  must be free of derivatives. Array equations contribute one row per scalar
  equation in scalarization order. For a higher-order derivative on the left-hand
  side, the function decomposes the right-hand side of that equation directly.
- `inputs`: Vector of scalar symbolic input variables

# Returns
- `f`: The drift vector f(x)
- `g`: The input matrix g(x)

# Example
```julia
using ModelingToolkit, Symbolics
using ModelingToolkit: D_nounits as D

@variables x1 x2 u1 u2
state  = [x1, x2]
inputs = [u1, u2]

# Define system equations: ẋ = F(x, u)
eqs = [
    D(x1) ~ -x1 + 2*x2 + u1,
    D(x2) ~ x1*x2 - x2 + u1 + 2*u2
]

# Extract control-affine form
f, g = input_affine_form(eqs, inputs)
```

# Notes
The equations must be jointly affine in `inputs`. The check is conservative.
Symbolics must be able to extract a drift and gain free of the selected inputs.
An expression can be rejected even if it is mathematically affine.
"""
function input_affine_form(eqs, inputs)
    eqs = scalarize_array_equations(collect(Equation, eqs))
    for eq in eqs
        isdifferential(eq.lhs) && isvariable(only(arguments(eq.lhs))) && !hasderiv(eq.rhs) ||
            error("Expected an explicit differential equation `D(state) ~ rhs`, got $eq.")
    end
    all(isvariable, inputs) || throw(ArgumentError("Expected symbolic input variables."))

    rhs = SymbolicT[eq.rhs for eq in eqs]
    inputs = convert(Vector{Num}, inputs)
    g, f, flag = Symbolics.linear_expansion(rhs, inputs)
    flag || ((g, f, flag) = Symbolics.linear_expansion(simplify.(rhs; expand = true), inputs))
    flag || error("The system is not affine in the inputs.")
    for entry in Iterators.flatten((f, g)), input in inputs
        SU.query(isequal(unwrap(input)), entry) && error("The system is not affine in the inputs.")
    end
    return Num.(f), Num.(g)
end
