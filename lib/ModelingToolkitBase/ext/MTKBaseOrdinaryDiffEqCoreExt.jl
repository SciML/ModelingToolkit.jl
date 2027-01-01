module MTKBaseOrdinaryDiffEqCoreExt

using ModelingToolkitBase: AbstractSystem, notify_discrete_save!
using OrdinaryDiffEqCore: OrdinaryDiffEqCore

function OrdinaryDiffEqCore.save_discrete_state!(
        sys::AbstractSystem, integrator, i, finalizing
    )
    return notify_discrete_save!(sys, integrator, i, finalizing)
end

end
