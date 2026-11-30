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
A whole array, slice, or unresolved index can alias a selected element of the same array.
Only terms the check can prove derivative-free on the right-hand side and input-free
in the drift and gain are accepted, including dependencies in operator data.
The reconstruction is checked symbolically when possible and at deterministic
numeric points otherwise.
The decomposition is valid on the original expression's domain, since simplification
may cancel removable singularities.
"""
function input_affine_form(eqs, inputs)
    eqs = scalarize_array_equations(collect(Equation, eqs))
    for eq in eqs
        isdifferential(eq.lhs) && isvariable(only(arguments(eq.lhs))) &&
            affine_term_is_clear(eq.rhs, ()) === true ||
            error("Expected an explicit differential equation `D(state) ~ rhs`, got $eq.")
    end
    all(isvariable, inputs) || throw(ArgumentError("Expected symbolic input variables."))

    rhs = SymbolicT[eq.rhs for eq in eqs]
    inputs = convert(Vector{Num}, inputs)
    g, f, flag = Symbolics.linear_expansion(rhs, inputs)
    flag || ((g, f, flag) = Symbolics.linear_expansion(simplify.(rhs; expand = true), inputs))
    flag || error("The system is not affine in the inputs.")
    selected = unwrap.(inputs)
    all(entry -> affine_term_is_clear(entry, selected) === true, Iterators.flatten((f, g))) ||
        error("The system is not affine in the inputs.")
    for i in eachindex(rhs)
        affine_reconstruction_matches(rhs[i], f[i], view(g, i, :), selected) ||
            error("The system is not affine in the inputs.")
    end
    return Num.(f), Num.(g)
end

function affine_reconstruction_matches(rhs, drift, gain, inputs)
    reconstruction = sum(j -> gain[j] * inputs[j], eachindex(inputs); init = drift)
    try
        _iszero(simplify(reconstruction - rhs)) && return true
    catch err
        err isa InterruptException && rethrow()
    end

    try
        variables = sort!(collect(union(get_variables(rhs), get_variables(reconstruction))); by = string)
        all(var -> SU.symtype(var) <: Number, variables) || return false
        # Keep integrals symbolic to preserve the binding of their integration variables.
        can_evaluate(term) = !(iscall(term) && operation(term) isa Integral)
        for sample in (-2, -1, 1, 2)
            # Use distinct values and sample both signs to exercise simple branch conditions.
            point = Dict(var => sample * (1 + i / (length(variables) + 1)) for (i, var) in enumerate(variables))
            original, rebuilt = map((rhs, reconstruction)) do expr
                unwrap_const(substitute(expr, point; fold = Val(true), filterer = can_evaluate))
            end
            original isa Number && rebuilt isa Number && isfinite(original) && isfinite(rebuilt) &&
                isapprox(original, rebuilt; atol = 1.0e-12, rtol = 1.0e-10) || return false
        end
    catch err
        err isa InterruptException && rethrow()
        return false
    end
    return true
end

# Return true for a proven absence, false for a derivative or input, and missing
# when the expression has no supported traversal. Both callers require true.
function affine_term_is_clear(expr, inputs, indices = ())
    node = unwrap_const(unwrap(expr))
    clear(child) = affine_term_is_clear(child, inputs)

    if node isa SymbolicT
        for input in inputs
            isequal(node, input) && return false
            if iscall(input) && operation(input) === getindex
                input_args = arguments(input)
                if isequal(node, first(input_args)) && !disjoint_affine_indices(indices, @view(input_args[2:end]))
                    return false
                end
            end
        end
        return Moshi.Match.@match node begin
            BSImpl.Sym() => true
            BSImpl.Term(; f, args) => begin
                if f === getindex
                    # The parent may itself depend on another input, even at a disjoint index.
                    indices = @view args[2:end]
                    affine_term_is_clear(first(args), inputs, indices) & all(clear, indices)
                else
                    all(clear, Iterators.flatten(((f,), args)))
                end
            end
            BSImpl.AddMul(; coeff, dict) => all(clear, Iterators.flatten(((coeff,), keys(dict), values(dict))))
            BSImpl.Div(; num, den) => all(clear, (num, den))
            # A slice has both an indexing expression and an optional equivalent call.
            BSImpl.ArrayOp(; output_idx, expr, reduce, term, ranges) => all(
                clear, Iterators.flatten((output_idx, (expr, reduce, term), keys(ranges), values(ranges)))
            )
            BSImpl.ArrayMaker(; regions, values) => all(clear, Iterators.flatten((Iterators.flatten(regions), values)))
            _ => missing
        end
    elseif node isa Integral
        domain = node.domain.domain
        domain isa AnyInterval || return missing
        return all(clear, (node.domain.variables, IntervalSets.endpoints(domain)...))
    elseif node isa Differential
        return false
    elseif node isa Function && Base.issingletontype(typeof(node)) && isempty(typeof(node).parameters)
        return true
    elseif node isa Union{Tuple, Array}
        return all(clear, node)
    elseif node isa Union{Number, AbstractRange{<:Integer}} && isbits(node)
        return true
    elseif node isa Union{BigInt, BigFloat, Nothing, Colon}
        return true
    elseif node isa Rational
        return all(clear, (numerator(node), denominator(node)))
    elseif node isa Complex
        return all(clear, (real(node), imag(node)))
    end
    return missing
end

function disjoint_affine_indices(indices, selected)
    length(indices) == length(selected) || return false
    all(i -> unwrap_const(i) isa Integer, Iterators.flatten((indices, selected))) || return false
    return any(i -> unwrap_const(indices[i]) != unwrap_const(selected[i]), eachindex(indices))
end
