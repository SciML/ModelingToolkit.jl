const U0_P_DOCS = """
The order of unknowns is determined by `unknowns(sys)`. If the system is split
[`is_split`](@ref) create an [`MTKParameters`](@ref) object. Otherwise, a parameter vector.
Initial values provided in terms of other variables will be symbolically evaluated.
The type of `op` will be used to determine the type of the containers. For example, if
given as an `SArray` of key-value pairs, `u0` will be an appropriately sized `SVector`
and the parameter object will be an `MTKParameters` object with `SArray`s inside.
"""

const EVAL_EXPR_MOD_KWARGS = """
- `eval_expression`: Whether to compile any functions via `eval` or
  `RuntimeGeneratedFunctions`.
- `eval_module`: If `eval_expression == true`, the module to `eval` into. Otherwise, the
  module in which to generate the `RuntimeGeneratedFunction`.
"""

const INITIALIZEPROB_KWARGS = """
- `guesses`: The guesses for variables in the system, used as initial values for the
  initialization problem.
- `warn_initialize_determined`: (deprecated) Warn if the initialization system is
  under/over-determined. Use `verbose` and the `singular_initialization`/
  `overdetermined_initialization`/`underdetermined_initialization` toggles of
  [`MTKVerbosity`](@ref) instead; when explicitly passed, this boolean overrides those
  toggles.
- `initialization_eqs`: Extra equations to use in the initialization problem.
- `fully_determined`: Override whether the initialization system is fully determined.
- `use_scc`: Whether to use `SCCNonlinearProblem` for initialization if the system is fully
  determined.
"""

const PROBLEM_KWARGS = """
$EVAL_EXPR_MOD_KWARGS
$INITIALIZEPROB_KWARGS
- `check_initialization_units`: Enable or disable unit checks when constructing the
  initialization problem.
- `tofloat`: Passed to [`varmap_to_vars`](@ref) when building the parameter vector of
  a non-split system.
- `u0_eltype`: The `eltype` of the `u0` vector. If `nothing`, finds the promoted floating point
  type from `op`.
- `u0_constructor`: A function to apply to the `u0` value returned from
  [`varmap_to_vars`](@ref).
  to construct the final `u0` value.
- `p_constructor`: A function to apply to each array buffer created when constructing the
  parameter object.
- `verbose`: Controls diagnostic output during problem construction. Accepts an
  [`MTKVerbosity`](@ref) specifier (used by ModelingToolkit; only its solver
  sub-specifier for the problem type is placed in `prob.kwargs`), a `SciMLLogging` preset
  or `Bool` (used by ModelingToolkit *and* forwarded to the solver via `prob.kwargs`, as
  before), or a solver verbosity specifier (forwarded untouched). For
  `InitializationProblem`, the forwarded value is the solver verbosity of the returned
  problem; for other problems, the `initialization_verbosity` of an `MTKVerbosity` is the
  solver verbosity of the initialization problem.
- `warn_cyclic_dependency`: (deprecated) Whether to emit a warning listing out cycles in
  initial conditions provided for unknowns and parameters. Use `verbose` and the
  `cyclic_dependency` toggle of [`MTKVerbosity`](@ref) instead; when explicitly passed,
  this boolean overrides that toggle.
- `circular_dependency_max_cycle_length`: Maximum length of cycle to check for. Only
  applicable if cyclic-dependency reporting is enabled.
- `circular_dependency_max_cycles`: Maximum number of cycles to check for. Only applicable
  if cyclic-dependency reporting is enabled.
- `substitution_limit`: The number times to substitute initial conditions into each other
  to attempt to arrive at a numeric value.
- `missing_guess_value`: An instance of [`MissingGuessValue`](@ref) which indicates what
  happens when the initialization problem is missing guess values for variables.
- `initsys_mtkcompile_kwargs`: A `NamedTuple` of keyword arguments to pass to `mtkcompile`
  when it is called on the initialization system.
"""

const TSPAN_DEFAULT_DOCS = """
`tspan` is optional. When omitted, the timespan stored in `sys` is used - the one given by
the `tspan` keyword argument of [`System`](@ref) and returned by
[`ModelingToolkitBase.get_tspan`](@ref). Omitting it for a system that has no timespan throws
an error.
"""

const TIME_DEPENDENT_PROBLEM_KWARGS = """
- `callback`: An extra callback or `CallbackSet` to add to the problem, in addition to the
  ones defined symbolically in the system.
- `affect_transform`: A function `(affect, event, sys; role) -> affect` applied to every
  compiled affect of the system's symbolic events before it is put in its callback, for
  packages that run affects somewhere other than the integrator they were compiled for
  (e.g. a GPU kernel). `affect` is the compiled callable, called with the integrator, and
  `role` is the slot it fills: one of `:affect`, `:affect_neg`, `:initialize` and
  `:finalize`. `event` is the `SymbolicContinuousCallback` or `SymbolicDiscreteCallback`.
  The transform runs once per slot, also when an event uses one affect for both edges, and
  only for slots the event defines: a slot without an affect keeps the placeholder the
  callback uses for it (`EMPTY_AFFECT`, `SciMLBase.INITIALIZE_DEFAULT` or `nothing`). The
  callbacks themselves (event timing, root finding, reinitialization) are built as usual.
  See also `without_parameter_hooks` and `functional_affect_parts`.
- `save_discretes`: Whether events save the values of the discrete parameters they update,
  as the timeseries of `sol.ps[...]`. It is stored on the problem and passed to `solve` as
  the integrator option of the same name, so a value passed to `solve` takes precedence; the
  callbacks are built the same way either way. `false` disables the saves the events make,
  so the timeseries of the discretes are empty, and reading a value that needs one of them
  at some time (e.g. `sol[z]` or `sol(t; idxs = z)` for an observed `z` that depends on
  one) throws an error. Building the solution still reads and copies the parameter object
  once, to set up those timeseries. The option also applies to the callbacks passed with
  `callback`. It needs a solver that supports it. OrdinaryDiffEq does, though before
  OrdinaryDiffEqCore 4.19 it still saves the discretes at initialization, as DelayDiffEq
  does before 6.4.3. JumpProcesses' `SSAStepper` ignores the value stored on the problem,
  so it saves the discretes anyway, and throws a `MethodError` when it is passed to `solve`.
"""

const PROBLEM_INTERNALS_HEADER = """
# Extended docs

The following API is internal and may change or be removed without notice. Its usage is
highly discouraged.
"""

const INTERNAL_INITIALIZEPROB_KWARGS = """
- `time_dependent_init`: Whether to build a time-dependent initialization for the problem. A
  time-dependent initialization solves for a consistent `u0`, whereas a time-independent one
  only runs parameter initialization.
- `algebraic_only`: Whether to build the initialization problem without the initialization
  equations of the system. Equations passed via `initialization_eqs` are used regardless.
- `allow_incomplete`: Whether to allow incomplete initialization problems.
"""

const PROBLEM_INTERNAL_KWARGS = """
- `build_initializeprob`: If `false`, avoids building the initialization problem.
- `skip_trivial_initialization`: Only for `ODEProblem`. If `true`, the initialization problem is
  not built when the initialization is provably trivial: every unknown has a constant initial
  value (given in `op` or by initialization equations of the form `x ~ value`), there are no
  other initialization equations, `Initial` parameters are not used, and the system has only
  differential equations, constant bindings and no events, delays, inputs or discretes. This
  greatly reduces the time to build large array systems. The problem is then built with a
  placeholder `initialization_data` and the following operations throw an error: `remake` of
  `u0` which changes an unknown fixed by an initialization equation or sets a variable to
  anything other than a number, and solving after modifying an `Initial` parameter of an
  unknown. Defaults to `false`, in which case the behaviour is unchanged. The name of this
  keyword may change.
- `check_length`: Whether to check the number of equations along with number of unknowns and
  length of `u0` vector for consistency. If `false`, do not check with equations. This is
  forwarded to `check_eqs_u0`.
- `return_operating_point`: Whether to also return the updated operating point.
$INTERNAL_INITIALIZEPROB_KWARGS
"""

function problem_ctors(prob, istd, tspan_default = istd)
    return if istd
        tsp = tspan_default ? "[tspan::NTuple{2}]" : "tspan::NTuple{2}"
        """
            SciMLBase.$prob(sys::System, op, $tsp; kwargs...)
            SciMLBase.$prob{iip}(sys::System, op, $tsp; kwargs...)
            SciMLBase.$prob{iip, specialize}(sys::System, op, $tsp; kwargs...)
        """
    else
        """
            SciMLBase.$prob(sys::System, op; kwargs...)
            SciMLBase.$prob{iip}(sys::System, op; kwargs...)
            SciMLBase.$prob{iip, specialize}(sys::System, op; kwargs...)
        """
    end
end

function prob_fun_common_kwargs(T, istd)
    return """
    - `check_compatibility`: Whether to check if the given system `sys` contains all the
      information necessary to create a `$T` and no more. If disabled, assumes that `sys`
      at least contains the necessary information.
    - `expression`: `Val{true}` to return an `Expr` that constructs the corresponding
      problem instead of the problem itself. `Val{false}` otherwise.
      $(istd ? " Constructing the expression does not support callbacks" : "")
    """
end

function problem_docstring(
        prob, func, istd; init = true, extra_body = "",
        extra_kwargs = "", extra_kwargs_desc = "", tspan_default = istd
    )
    if func isa DataType
        func = "`$func`"
    end
    return """
    $(problem_ctors(prob, istd, tspan_default))

    Build a `$prob` given a system `sys` and operating point `op`
    $(istd ? " and timespan `tspan`" : ""). `iip` is a boolean indicating whether the
    problem should be in-place. `specialization` is a `SciMLBase.AbstractSpecalize` subtype
    indicating the level of specialization of the $func. The operating point should be an
    iterable collection of key-value pairs mapping variables/parameters in the system to the
    (initial) values they should take in `$prob`. Any values not provided will fallback to
    the corresponding default (if present).

    $(tspan_default ? TSPAN_DEFAULT_DOCS : "")

    $(init ? istd ? TIME_DEPENDENT_INIT : TIME_INDEPENDENT_INIT : "")

    $extra_body

    # Keyword arguments

    $PROBLEM_KWARGS
    $(istd ? TIME_DEPENDENT_PROBLEM_KWARGS : "")
    $(prob_fun_common_kwargs(prob, istd))
    $(extra_kwargs)
    All other keyword arguments are forwarded to the $func constructor.
    $(extra_kwargs_desc)

    $PROBLEM_INTERNALS_HEADER

    $PROBLEM_INTERNAL_KWARGS
    """
end

const TIME_DEPENDENT_INIT = """
ModelingToolkitBase will build an initialization problem where all initial values for
unknowns or observables of `sys` (either explicitly provided or in defaults) will
be constraints. To remove an initial condition in the defaults (without providing
a replacement) give the corresponding variable a value of `nothing` in the operating
point. The initialization problem will also run parameter initialization. See the
[Initialization](@ref initialization) documentation for more information.
"""

const TIME_INDEPENDENT_INIT = """
ModelingToolkitBase will build an initialization problem that will run parameter
initialization. Since it does not solve for initial values of unknowns, observed
equations will not be initialization constraints. If an initialization equation
of the system must involve the initial value of an unknown `x`, it must be used as
`Initial(x)` in the equation. For example, an equation to be used to solve for parameter
`p` in terms of unknowns `x` and `y` must be provided as `Initial(x) + Initial(y) ~ p`
instead of `x + y ~ p`. See the [Initialization](@ref initialization) documentation
for more information.
"""

const BV_EXTRA_BODY = """
Boundary value conditions are supplied to Systems in the form of a list of constraints.
These equations  should specify values that state variables should take at specific points,
as in `x(0.5) ~ 1`). More general constraints that  should hold over the entire solution,
such as `x(t)^2 + y(t)^2`, should be  specified as one of the equations used to build the
`System`.

If a `System` without `constraints` is specified, it will be treated as an initial value problem.

```julia
    @parameters g t_c = 0.5
    @variables x(..) y(t) λ(t)
    eqs = [D(D(x(t))) ~ λ * x(t)
           D(D(y)) ~ λ * y - g
           x(t)^2 + y^2 ~ 1]
    cstr = [x(0.5) ~ 1]
    @mtkcompile pend = System(eqs, t; constraints = cstrs)

    tspan = (0.0, 1.5)
    u0map = [x(t) => 0.6, y => 0.8]
    parammap = [g => 1]
    guesses = [λ => 1]

    bvp = SciMLBase.BVProblem{true, SciMLBase.AutoSpecialize}(pend, u0map, tspan, parammap; guesses, check_length = false)
```

If the `System` has algebraic equations, like `x(t)^2 + y(t)^2`, the resulting
`BVProblem` must be solved using BVDAE solvers, such as Ascher.
"""

function function_docstring(
        func, istd, optionals; extra_body = "", extra_kwargs = "", extra_kwargs_desc = ""
    )
    return """
        $func(sys::System; kwargs...)
        $func{iip}(sys::System; kwargs...)
        $func{iip, specialize}(sys::System; kwargs...)

    Create a `$func` from the given `sys`. `iip` is a boolean indicating whether the
    function should be in-place. `specialization` is a `SciMLBase.AbstractSpecalize`
    subtype indicating the level of specialization of the $func.

    $(extra_body)

    Beyond the arguments listed below, this constructor accepts all keyword arguments
    supported by the DifferentialEquations.jl `solve` function. For a complete list
    and detailed descriptions, see the [DifferentialEquations.jl solve documentation](https://docs.sciml.ai/DiffEqDocs/stable/basics/common_solver_opts/).

    # Keyword arguments

    - `u0`: The `u0` vector for the corresponding problem, if available. Can be obtained
      using [`ModelingToolkitBase.get_u0`](@ref).
    - `p`: The parameter object for the corresponding problem, if available. Can be obtained
      using [`ModelingToolkitBase.get_p`](@ref).
    $(istd ? TIME_DEPENDENT_FUNCTION_KWARGS : "")
    $EVAL_EXPR_MOD_KWARGS
    - `checkbounds`: Whether to enable bounds checking in the generated code.
    - `simplify`: Whether to `simplify` any symbolically computed jacobians/hessians/etc.
      This typically improves performance of the generated code but reduces readability.
    - `sparse`: Whether to generate jacobian/hessian/etc. functions that return/operate on
      sparse matrices. Also controls whether the mass matrix is sparse, wherever applicable.
    $(prob_fun_common_kwargs(func, istd))
    $(process_optional_function_kwargs(optionals))
    $(extra_kwargs)
    - `kwargs...`: Additional keyword arguments passed to the solver

    All other keyword arguments are forwarded to the `$func` struct constructor.
    $(extra_kwargs_desc)
    """
end

const TIME_DEPENDENT_FUNCTION_KWARGS = """
- `t`: The initial time for the corresponding problem, if available.
"""

const JAC_KWARGS = """
- `jac`: Whether to symbolically compute and generate code for the jacobian function.
"""

const TGRAD_KWARGS = """
- `tgrad`: Whether to symbolically compute and generate code for the `tgrad` function.
"""

const SPARSITY_KWARGS = """
- `sparsity`: Whether to provide symbolically compute and provide sparsity patterns for the
  jacobian/hessian/etc.
"""

const RESID_PROTOTYPE_KWARGS = """
- `resid_prototype`: The prototype of the residual function `f` for a problem involving a
  nonlinear solve where the residual and `u0` have different sizes.
"""

const GRAD_KWARGS = """
- `grad`: Whether the symbolically compute and generate code for the gradient of the cost
  function with respect to unknowns.
"""

const HESS_KWARGS = """
- `hess`: Whether to symbolically compute and generate code for the hessian function.
"""

const CONSH_KWARGS = """
- `cons_h`: Whether to symbolically compute and generate code for the hessian function of
  constraints. Since the constraint function is vector-valued, the hessian is a vector
  of hessian matrices.
"""

const CONSJ_KWARGS = """
- `cons_j`: Whether to symbolically compute and generate code for the jacobian function of
  constraints.
"""

const WEIGHTS_KWARGS = """
- `weights`: An optional vector of weights for scalarizing a system with multiple costs.
  If provided, the generated objective is `sum(weights .* get_costs(sys))` plus the
  recursively consolidated costs of all subsystems, replacing the system's `consolidate`
  function for this lowering. `weights` must have one entry per top-level cost of `sys`.
  Entries may be real numbers or symbolic parameters of `sys`; symbolic weights must be
  declared as `@parameters` of the system so that they are part of the parameter object
  and can be updated via `remake` between solves.
"""

const CONSSPARSE_KWARGS = """
- `cons_sparse`: Identical to the `sparse` keyword, but specifically for jacobian/hessian
  functions of the constraints.
"""

const ADTYPE_KWARGS = """
- `adtype`: The choice of AD backend to use for derivatives of the objective and
  constraints, given as an `ADTypes.AbstractADType` such as `AutoForwardDiff()` or
  `AutoEnzyme()`. This is stored as the `adtype` field of the resulting function, which
  `Optimization.jl` dispatches on when instantiating it for a solver. Defaults to
  `SciMLBase.NoAD()`, which defers the choice of backend to the solver. `adtype` can also
  be passed as the second positional argument of `OptimizationFunction`, matching the
  `SciMLBase.OptimizationFunction` constructor. It is independent of `grad`, `hess`,
  `cons_j` and `cons_h`, which control symbolic generation of derivative functions.
"""

const MULTIOBJECTIVE_KWARGS = """
- `multiobjective`: Whether to build a `SciMLBase.MultiObjectiveOptimizationFunction`
  instead of an `OptimizationFunction`. The generated objective is vector-valued and
  returns [`costs`](@ref) elementwise - each of the system's own costs followed by the
  consolidated cost of each subsystem - rather than scalarizing them through the
  system's `consolidate` function. `weights` cannot be combined with
  `multiobjective = true`.
"""

const ADTYPE_PROBLEM_KWARGS = """
- `adtype`: Forwarded to the `OptimizationFunction` constructor; sets the `adtype` field
  of the resulting function.
"""

const INPUTFN_KWARGS = """
- `inputs`: The variables in the input vector. The system must have been simplified using
  `mtkcompile` with these variables passed as `inputs`. The input argument `u` of `f`,
  `jac`, `tgrad` and `controljac` has one entry per element of `inputs`, in the order
  given. A whole array variable is one entry holding the array, and an indexed scalar
  such as `u[2]` is one scalar entry. The columns of `controljac` are scalar: each whole
  array is expanded into its elements in column-major order, and indexed scalars keep the
  order given.
- `disturbance_inputs`: The disturbance input variables. The system must have been
  simplified using `mtkcompile` with these variables passed as `disturbance_inputs`.
- When `eval_expression = true`, use `Base.invokelatest` to call a derivative from the
  same Julia function that constructed it.
"""

const CONTROLJAC_KWARGS = """
- `controljac`: Whether to symbolically compute and generate code for the jacobian of
  the ODE with respect to the inputs. Like `f`, it is called as `controljac(x, u, p, t)`
  or `controljac(J, x, u, p, t)`. With `sparse = true`, `J` must be a copy of
  `controljac_prototype`.
"""

const PARAMJAC_KWARGS = """
- `paramjac`: Whether to symbolically compute and generate code for the jacobian of the
  ODE right-hand side with respect to the parameters. Column `j` of the result is the
  derivative with respect to entry `j` of
  `SciMLStructures.canonicalize(SciMLStructures.Tunable(), p)[1]`.
"""

const OPTIONAL_FN_KWARGS_DICT = Dict(
    :jac => JAC_KWARGS,
    :tgrad => TGRAD_KWARGS,
    :sparsity => SPARSITY_KWARGS,
    :resid_prototype => RESID_PROTOTYPE_KWARGS,
    :grad => GRAD_KWARGS,
    :hess => HESS_KWARGS,
    :cons_h => CONSH_KWARGS,
    :cons_j => CONSJ_KWARGS,
    :cons_sparse => CONSSPARSE_KWARGS,
    :adtype => ADTYPE_KWARGS,
    :inputfn => INPUTFN_KWARGS,
    :controljac => CONTROLJAC_KWARGS,
    :paramjac => PARAMJAC_KWARGS
)

const SPARSITY_OPTIONALS = Set([:jac, :hess, :cons_h, :cons_j, :controljac])

const CONS_SPARSITY_OPTIONALS = Set([:cons_h, :cons_j])

function process_optional_function_kwargs(choices::Vector{Symbol})
    if !isdisjoint(choices, SPARSITY_OPTIONALS)
        push!(choices, :sparsity)
    end
    if !isdisjoint(choices, CONS_SPARSITY_OPTIONALS)
        push!(choices, :cons_sparse)
    end
    return join(map(Base.Fix1(getindex, OPTIONAL_FN_KWARGS_DICT), choices), "\n")
end
