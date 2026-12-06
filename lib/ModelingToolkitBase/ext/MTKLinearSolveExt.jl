module MTKLinearSolveExt

import CommonSolve
using LinearSolve: LinearVerbosity
using ModelingToolkitBase: LinearInitializationSCC, MTKVerbosity
import ModelingToolkitBase: _initialization_solver_verbosities
using SCCNonlinearSolve: SCCAlg
using SciMLBase: SCCNonlinearProblem
using SciMLLogging: None, WarnLevel

const LINEAR_INITIALIZATION_VERBOSITY = LinearVerbosity(;
    preset = None(), solver_failure = WarnLevel,
    convergence_failure = WarnLevel, max_iters = WarnLevel
)

function _initialization_solver_verbosities(init::LinearVerbosity, verb::MTKVerbosity)
    return (; nonlinear = verb.nonlinear_verbosity, linear = init)
end

# LinearSolve reads verbosity from solve keywords. The one-block SCC identifies
# affine initialization, so other SCCs and ordinary linear solves keep their defaults.
function CommonSolve.solve(
        prob::LinearInitializationSCC, alg::SCCAlg;
        verbose = something(only(prob.explicitfuns!).verbosity, LINEAR_INITIALIZATION_VERBOSITY),
        kwargs...
    )
    return invoke(
        CommonSolve.solve, Tuple{SCCNonlinearProblem, SCCAlg}, prob, alg; verbose, kwargs...
    )
end

end
