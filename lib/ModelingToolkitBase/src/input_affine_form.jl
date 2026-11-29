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
An unresolved index can alias a selected element of the same array. The check
examines integral bounds and rejects operators whose stored data are opaque to it.
The decomposition is valid on the original expression's domain, since simplification
may cancel removable singularities.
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
        affine_input_occurs(entry, unwrap(input)) && error("The system is not affine in the inputs.")
    end
    return Num.(f), Num.(g)
end

function affine_input_occurs(expr, input::SymbolicT)
    return SU.query(unwrap(expr)) do node
        isequal(node, input) && return true
        node isa SymbolicT && iscall(node) || return false

        op = operation(node)
        if op === getindex
            iscall(input) && operation(input) === getindex || return false
            args, input_args = arguments(node), arguments(input)
            isequal(first(args), first(input_args)) || return false
            fixed_index = index -> unwrap_const(index) isa Integer
            return !(
                all(fixed_index, Iterators.drop(args, 1)) &&
                    all(fixed_index, Iterators.drop(input_args, 1))
            )
        elseif op isa Integral
            domain = op.domain.domain
            domain isa AnyInterval || return true
            return affine_input_occurs(op.domain.variables, input) ||
                any(bound -> affine_input_occurs(bound, input), IntervalSets.endpoints(domain))
        elseif op isa SymbolicT
            return affine_input_occurs(op, input)
        end

        # SU.query visits the arguments. Other operator instance data are opaque.
        return !(op isa Type) && fieldcount(typeof(op)) > 0
    end
end
