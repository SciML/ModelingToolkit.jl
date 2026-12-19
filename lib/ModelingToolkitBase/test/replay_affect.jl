struct ReplayAffect{F, O}
    f::F
    observed_at::O
end

ReplayAffect(f) = ReplayAffect(f, nothing)

function ModelingToolkitBase.prepare_imperative_affect(build_observed_at, affect::ReplayAffect)
    return ReplayAffect(affect.f, build_observed_at())
end

function (affect::ReplayAffect)(modified, observed, ctx, integrator)
    return affect.f(modified, observed, ctx, integrator, affect.observed_at)
end
