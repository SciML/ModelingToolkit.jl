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
  must be free of derivatives.
- `inputs`: Vector of input/control variables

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
The equations must be jointly affine in `inputs`. An error is thrown if an equation
is unsupported or if the drift or gain depends on any of the selected inputs.
"""
function input_affine_form(eqs, inputs)
    for eq in eqs
        isdifferential(eq.lhs) && isvariable(only(arguments(eq.lhs))) && !hasderiv(eq.rhs) ||
            error("Expected an explicit differential equation `D(state) ~ rhs`, got $eq.")
    end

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
