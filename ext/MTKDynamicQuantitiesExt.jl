module MTKDynamicQuantitiesExt

using DynamicQuantities: Dimensions, dimension
import ModelingToolkit
using ModelingToolkitBase: get_unit
using StateSelection: bareiss

function ModelingToolkit.buckingham_pi(variables)
    units = get_unit.(variables)
    dimensions = dimension.(units)
    powers = [Rational(getfield(d, i)) for i in 1:fieldcount(Dimensions), d in dimensions]
    scale = lcm(denominator.(powers))
    coeffs = bareiss.nullspace(Int.(isone(scale) ? powers : powers * scale))
    for c in eachcol(coeffs)
        c .= c .÷ gcd(c)
    end
    return vec(prod(variables .^ coeffs; dims = 1))
end

end
