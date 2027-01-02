module MTKOrdinaryDiffEqCoreExt

import ModelingToolkitBase
import OrdinaryDiffEqCore

function OrdinaryDiffEqCore.save_discrete_state!(
        ::ModelingToolkitBase.AbstractSystem, integ, ::Nothing, finalizing
    )
    return ModelingToolkitBase.start_discrete_save_segment!(integ)
end

end
