module MTKDescriptorSystemsExt

using ModelingToolkit: DescriptorForm
import ModelingToolkit
import DescriptorSystems

function ModelingToolkit.descriptor_system(ds::DescriptorForm, p = nothing)
    E, A, B, C, D = ds(p)
    size(E) == size(A) == (size(A, 2), size(A, 2)) || throw(ArgumentError(lazy"A descriptor system needs as many equations as unknowns; the block has $(size(A, 1)) equations and $(size(A, 2)) unknowns."))
    return DescriptorSystems.dss(A, E, B, C, D)
end

end
