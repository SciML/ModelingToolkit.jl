module MTKLinearSolveExt

import CommonSolve
using LinearSolve: LinearVerbosity
using ModelingToolkitBase: LinearInitializationBlock
using SCCNonlinearSolve: SCCAlg
using SciMLBase: SCCNonlinearProblem
using SciMLLogging: None, WarnLevel

const LINEAR_INITIALIZATION_VERBOSITY = LinearVerbosity(;
    preset = None(), solver_failure = WarnLevel(),
    convergence_failure = WarnLevel(), max_iters = WarnLevel()
)

function initialization_verbosity(prob)
    only(prob.explictfuns!).default_verbosity && return LINEAR_INITIALIZATION_VERBOSITY
    return get(only(prob.probs).kwargs, :verbose, LINEAR_INITIALIZATION_VERBOSITY)
end

# LinearSolve reads verbosity from solve keywords. The one-block SCC identifies
# affine initialization, so other SCCs and ordinary linear solves keep their defaults.
function CommonSolve.solve(
        prob::SCCNonlinearProblem{U, I, P, Tuple{LinearInitializationBlock}}, alg::SCCAlg;
        verbose = initialization_verbosity(prob), kwargs...
    ) where {U, I, P}
    return invoke(
        CommonSolve.solve, Tuple{SCCNonlinearProblem, SCCAlg}, prob, alg; verbose, kwargs...
    )
end

end
