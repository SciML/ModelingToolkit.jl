module MTKDynamicQuantitiesExt

using DynamicQuantities: AbstractQuantity, AbstractSymbolicDimensions, Dimensions, Quantity,
    SymbolicDimensions, dimension, uexpand
import ModelingToolkit
using ModelingToolkitBase: getunit
using StateSelection: bareiss
using SymbolicIndexingInterface: hasname
using Symbolics: Num
using SymbolicUtils: BasicSymbolic, infer_vartype, symtype, unwrap, vartype
using TermInterface: arguments, iscall, operation

function buckingham_dimensions(variable)
    unit = getunit(variable)
    if isnothing(unit) && iscall(variable)
        # Scalar indices can inherit unit metadata from the array.
        op = operation(variable)
        indexed = op === getindex ? variable : op
        if iscall(indexed) && operation(indexed) === getindex
            return buckingham_dimensions(first(arguments(indexed)))
        end
    end
    isnothing(unit) && return Dimensions()
    unit isa AbstractQuantity{<:Any, <:Dimensions} && return dimension(unit)
    unit isa AbstractQuantity{<:Any, <:AbstractSymbolicDimensions} ||
        throw(ArgumentError("The unit of $variable must be a DynamicQuantities quantity with SI or symbolic dimensions"))

    # Expand each unit at power one, before applying its exponent or adding
    # contributions from different symbols to the same SI dimension.
    symbolic_dims = dimension(unit)
    dims = dimension(uexpand(Quantity(1.0, symbolic_dims)))
    wide = Dimensions{Rational{BigInt}}
    expected = wide()
    for name in keys(symbolic_dims)
        power = getproperty(symbolic_dims, name)
        iszero(power) && continue
        factor = Quantity(1.0, SymbolicDimensions(; name => 1))
        expected *= wide(dimension(uexpand(factor)))^Rational{BigInt}(power)
    end
    dims == expected ||
        throw(ArgumentError("The symbolic unit of $variable expands inexactly to SI dimensions"))
    return dims
end

function ModelingToolkit.buckingham_pi(variables)
    variables isa Union{AbstractVector, Tuple} ||
        throw(ArgumentError("buckingham_pi expects a vector or tuple of scalar symbolic variables"))
    isempty(variables) && return Num[]

    variant = infer_vartype(Num)
    seen = Set{BasicSymbolic}()
    symbolic_variables = map(collect(variables)) do variable
        symbolic = unwrap(variable)
        symbolic isa BasicSymbolic && symtype(symbolic) <: Number && hasname(symbolic) ||
            throw(ArgumentError("buckingham_pi expects a scalar symbolic variable, received $variable"))
        symbolic isa BasicSymbolic{variant} ||
            throw(ArgumentError("buckingham_pi received $(vartype(symbolic)) variable $variable, expected the configured Symbolics variant ($variant)"))
        symbolic in seen &&
            throw(ArgumentError("buckingham_pi requires distinct variables and received $variable more than once"))
        push!(seen, symbolic)
        return symbolic
    end

    dimensions = buckingham_dimensions.(symbolic_variables)
    powers = [
        Rational{BigInt}(getfield(d, i)) for i in 1:fieldcount(Dimensions), d in dimensions
    ]
    scale = lcm(denominator.(powers))
    matrix = BigInt.(powers .* scale)

    # Bareiss elimination and back-substitution use sums of products of minors.
    # Bound those intermediates before allowing machine-integer arithmetic.
    r = min(size(matrix)...)
    minor_bound = factorial(big(r)) * max(1, maximum(abs, matrix))^r
    safe_to_narrow = max(2, r) * minor_bound^2 <= typemax(Int)
    coeffs = bareiss.nullspace(safe_to_narrow ? Int.(matrix) : matrix)
    for c in eachcol(coeffs)
        c .= c .÷ gcd(c)
    end
    return vec(prod(Num.(symbolic_variables) .^ coeffs; dims = 1))
end

end
