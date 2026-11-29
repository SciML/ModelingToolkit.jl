module MTKDynamicQuantitiesExt

using DynamicQuantities: Dimensions, dimension
import ModelingToolkit
using ModelingToolkitBase: get_unit
using StateSelection: bareiss
using Symbolics: Num

function ModelingToolkit.buckingham_pi(variables)
    variables isa Union{AbstractVector, Tuple} ||
        throw(ArgumentError("buckingham_pi expects a vector or tuple of scalar symbolic variables"))
    isempty(variables) && return Num[]
    variables = collect(variables)

    units = get_unit.(variables)
    dimensions = dimension.(units)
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
    return vec(prod(variables .^ coeffs; dims = 1))
end

end
