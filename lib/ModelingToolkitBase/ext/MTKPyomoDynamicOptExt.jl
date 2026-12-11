module MTKPyomoDynamicOptExt
using ModelingToolkitBase
using Pyomo
using DiffEqBase
using UnPack
using NaNMath
using Setfield
using OrderedCollections: OrderedSet
using PythonCall: pyconvert, pyfunc, pyimport
using Symbolics: Num, SymbolicT, unwrap, ≲, ≳
import SymbolicUtils as SU
const MTK = ModelingToolkitBase
const GEQ_RELATIONAL_OP = (0 ≳ 0).relational_op

function __init__()
    # Workaround for Julia 1.10 compiler bug (Issue #4211)
    # On Julia 1.10, loading this extension can cause collect_vars! to fail
    # to properly call collect_var! until collect_var! has been called directly.
    # This forces correct method compilation before user code runs.
    if VERSION < v"1.11"
        _force_collect_var_compilation()
    end
    return nothing
end

# Helper function to force collect_var! compilation on Julia 1.10.
# This works around a method invalidation bug where the mutual recursion between
# collect_vars! and collect_var! breaks after this extension loads.
function _force_collect_var_compilation()
    @variables _dummy_t
    @parameters _dummy_p
    @variables _dummy_x(_dummy_t) = _dummy_p
    _us = OrderedSet{SymbolicT}()
    _ps = OrderedSet{SymbolicT}()
    MTK.collect_var!(_us, _ps, unwrap(_dummy_x), unwrap(_dummy_t); depth = 0)
    return nothing
end

const SPECIAL_FUNCTIONS_DICT = Dict(
    [
        acos => Pyomo.py_acos,
        acosh => Pyomo.py_acosh,
        asin => Pyomo.py_asin,
        tan => Pyomo.py_tan,
        atanh => Pyomo.py_atanh,
        cos => Pyomo.py_cos,
        log => Pyomo.py_log,
        sin => Pyomo.py_sin,
        sqrt => Pyomo.py_sqrt,
        exp => Pyomo.py_exp,
        abs2 => (x -> x^2),
    ]
)

struct PyomoDynamicOptModel{T}
    model::ConcreteModel
    U::PyomoVar
    V::PyomoVar
    P::T
    tₛ::PyomoVar
    is_free_final::Bool
    tsteps::LinRange{Float64, Int}
    solver_model::Union{Nothing, ConcreteModel}
    dU::PyomoVar
    model_sym::Union{Num, Symbolics.BasicSymbolic}
    t_sym::Union{Num, Symbolics.BasicSymbolic}
    dummy_sym::Union{Num, Symbolics.BasicSymbolic}

    function PyomoDynamicOptModel(model, U, V, P, tₛ, is_free_final, tsteps)
        @variables MODEL_SYM::SymbolicConcreteModel T_SYM DUMMY_SYM
        model.dU = dae.DerivativeVar(U, wrt = model.t, initialize = 0)
        return new{typeof(P)}(
            model, U, V, P, tₛ, is_free_final, tsteps, nothing,
            PyomoVar(model.dU), MODEL_SYM, T_SYM, DUMMY_SYM
        )
    end
end

struct PyomoDynamicOptProblem{uType, tType, isinplace, P, F, K} <:
    SciMLBase.AbstractDynamicOptProblem{uType, tType, isinplace}
    f::F
    u0::uType
    tspan::tType
    p::P
    wrapped_model::PyomoDynamicOptModel
    kwargs::K

    function PyomoDynamicOptProblem(f, u0, tspan, p, model, kwargs)
        return new{
            typeof(u0), typeof(tspan), SciMLBase.isinplace(f, 5),
            typeof(p), typeof(f), typeof(kwargs),
        }(f, u0, tspan, p, model, kwargs)
    end
    function PyomoDynamicOptProblem(f, u0, tspan, p, model; kwargs...)
        return PyomoDynamicOptProblem(f, u0, tspan, p, model, kwargs)
    end
end

function MTK.PyomoDynamicOptProblem(
        sys::System, op, tspan;
        dt = nothing, steps = nothing, tune_parameters = false,
        guesses = Dict(), initial_trajectory = Dict(),
        nominal_values = Dict(),
        bounds = Dict(), kwargs...
    )
    prob,
        pmap, nominal_values = MTK.process_DynamicOptProblem(
        PyomoDynamicOptProblem, PyomoDynamicOptModel,
        sys, op, tspan; dt, steps, tune_parameters, guesses, initial_trajectory, nominal_values, bounds, kwargs...
    )
    conc_model = prob.wrapped_model.model
    MTK.add_equational_constraints!(prob.wrapped_model, sys, pmap, tspan, nominal_values)
    return prob
end

function MTK.generate_internal_model(m::Type{PyomoDynamicOptModel})
    return ConcreteModel(pyomo.ConcreteModel())
end

function MTK.generate_time_variable!(m::ConcreteModel, tspan, tsteps)
    m.steps = length(tsteps)
    m.t = dae.ContinuousSet(initialize = tsteps, bounds = tspan)
    return m.time = pyomo.Var(m.t)
end

function MTK.generate_state_variable!(m::ConcreteModel, u0, ns, ts)
    m.u_idxs = pyomo.RangeSet(1, ns)
    init_f = pyfunc((m, i, t) -> u0[pyconvert(Int, i)])
    m.U = pyomo.Var(m.u_idxs, m.t, initialize = init_f)
    return PyomoVar(m.U)
end

function MTK.generate_input_variable!(m::ConcreteModel, c0, nc, ts)
    m.v_idxs = pyomo.RangeSet(1, nc)
    init_f = pyfunc((m, i, t) -> c0[pyconvert(Int, i)])
    m.V = pyomo.Var(m.v_idxs, m.t, initialize = init_f)
    return PyomoVar(m.V)
end

function MTK.generate_tunable_params!(m::ConcreteModel, p0, np)
    m.p_idxs = pyomo.RangeSet(1, np)
    init_f = pyfunc((m, i) -> p0[pyconvert(Int, i)])
    m.P = pyomo.Var(m.p_idxs, initialize = init_f)
    return PyomoVar(m.P)
end

function MTK.generate_timescale!(m::ConcreteModel, guess, is_free_t)
    m.tₛ = is_free_t ? pyomo.Var(initialize = guess, bounds = (0, Inf)) : Pyomo.Py(1)
    return PyomoVar(m.tₛ)
end

function MTK.add_constraint!(pmodel::PyomoDynamicOptModel, cons; n_idxs = 1)
    @unpack model, model_sym, t_sym, dummy_sym = pmodel
    expr = if cons isa Equation
        cons.lhs - cons.rhs == 0
    else
        op = cons.relational_op === GEQ_RELATIONAL_OP ? (>=) : (<=)
        SU.term(op, cons.lhs - cons.rhs, 0; type = Bool)
    end
    expr = Symbolics.substitute(
        Symbolics.unwrap(expr), SPECIAL_FUNCTIONS_DICT, fold = Val(false)
    )

    cons_sym = Symbol("cons", hash(cons))
    return if SU.query(isequal(Symbolics.unwrap(t_sym)), expr)
        f = eval(Symbolics.build_function(expr, model_sym, t_sym))
        setproperty!(model, cons_sym, pyomo.Constraint(model.t, rule = pyfunc(f)))
    else
        f = eval(Symbolics.build_function(expr, model_sym, dummy_sym))
        setproperty!(model, cons_sym, pyomo.Constraint(rule = pyfunc(f)))
    end
end

function MTK.set_variable_bounds!(m::PyomoDynamicOptModel, sys, pmap, tspan, tunable_params, user_bounds = Dict())
    (; state_bounds, input_bounds, param_bounds, tf_bounds) = MTK.extract_variable_bounds(sys, pmap, tspan, tunable_params, user_bounds)
    t = MTK.get_iv(sys)
    for (i, (lo, hi)) in state_bounds
        var = MTK.lowered_var(m, :U, i, t)
        MTK.add_constraint!(m, var ≳ lo)
        MTK.add_constraint!(m, var ≲ hi)
    end
    for (i, (lo, hi)) in input_bounds
        var = MTK.lowered_var(m, :V, i, t)
        MTK.add_constraint!(m, var ≳ lo)
        MTK.add_constraint!(m, var ≲ hi)
    end
    for (i, (lo, hi)) in param_bounds
        P_sym = pysym_getproperty(m.model_sym, :P)
        p_var = pyomo_getindex(P_sym, i)
        MTK.add_constraint!(m, p_var ≳ lo)
        MTK.add_constraint!(m, p_var ≲ hi)
    end
    return if !isnothing(tf_bounds)
        tₛ_sym = pysym_getproperty(m.model_sym, :tₛ)
        MTK.add_constraint!(m, tₛ_sym ≳ tf_bounds[1])
        MTK.add_constraint!(m, tₛ_sym ≲ tf_bounds[2])
    end
end

function MTK.set_objective!(pmodel::PyomoDynamicOptModel, expr)
    @unpack model, model_sym, t_sym, dummy_sym = pmodel
    expr = Symbolics.substitute(expr, SPECIAL_FUNCTIONS_DICT, fold = Val(false))
    return if SU.query(isequal(Symbolics.unwrap(t_sym)), expr)
        f = eval(Symbolics.build_function(expr, model_sym, t_sym))
        model.obj = pyomo.Objective(model.t, rule = pyfunc(f))
    else
        f = eval(Symbolics.build_function(expr, model_sym, dummy_sym))
        model.obj = pyomo.Objective(rule = pyfunc(f))
    end
end

function MTK.add_initial_constraints!(model::PyomoDynamicOptModel, u0, u0_idxs, ts)
    for i in u0_idxs
        model.U[i, 0].fix(u0[i])
    end
    return
end

function MTK.lowered_integral(m::PyomoDynamicOptModel, arg, lo, hi)
    @unpack model, model_sym, t_sym, dummy_sym = m
    total = 0
    dt = pyconvert(Float64, (model.t.at(-1) - model.t.at(1)) / (model.steps - 1))
    f = Symbolics.build_function(arg, model_sym, t_sym, expression = false)
    for (i, t) in enumerate(model.t)
        if Bool(lo < t) && Bool(t < hi)
            t_p = model.t.at(i - 1)
            Δt = min(t - lo, t - t_p)
            total += 0.5 * Δt * (f(model, t) + f(model, t_p))
        elseif Bool(t >= hi) && Bool(t - dt < hi)
            t_p = model.t.at(i - 1)
            Δt = hi - t + dt
            total += 0.5 * Δt * (f(model, t) + f(model, t_p))
        end
    end
    return PyomoVar(model.tₛ * total)
end

function MTK.lowered_derivative(m::PyomoDynamicOptModel, i)
    mdU = pysym_getproperty(m.model_sym, :dU)
    return Symbolics.unwrap(pyomo_getindex(mdU, i, m.t_sym))
end

function MTK.lowered_var(m::PyomoDynamicOptModel, uv, i, t)
    X = pysym_getproperty(m.model_sym, uv)
    var = t isa Union{Num, SymbolicT} ? pyomo_getindex(X, i, m.t_sym) : pyomo_getindex(X, i, t)
    return Symbolics.unwrap(var)
end

# For Pyomo, we need to create symbolic representations for pmap
# This is needed because Pyomo uses symbolic building for constraints
function MTK.get_param_for_pmap(m::ConcreteModel, P::PyomoVar, i)
    # Create a symbolic variable that will be used in the pmap
    # The actual PyomoVar will be accessed via the symbolic representation
    @variables MODEL_SYM::SymbolicConcreteModel
    P_sym = pysym_getproperty(MODEL_SYM, :P)
    return Symbolics.unwrap(pyomo_getindex(P_sym, i))
end

MTK.needs_individual_tunables(m::ConcreteModel) = true

struct PyomoCollocation <: AbstractCollocation
    solver::Union{String, Symbol}
    derivative_method::Pyomo.DiscretizationMethod
end

function MTK.PyomoCollocation(solver, derivative_method = LagrangeRadau(5))
    return PyomoCollocation(solver, derivative_method)
end

function MTK.prepare_and_optimize!(
        prob::PyomoDynamicOptProblem, collocation; verbose, kwargs...
    )
    solver_m = prob.wrapped_model.model.clone()
    dm = collocation.derivative_method
    discretizer = TransformationFactory(dm)
    if MTK.is_free_final(prob.wrapped_model) && !Pyomo.is_finite_difference(dm)
        error("The Lagrange-Radau and Lagrange-Legendre collocations currently cannot be used for free final problems.")
    end
    ncp = Pyomo.is_finite_difference(dm) ? 1 : dm.np
    discretizer.apply_to(
        solver_m, wrt = solver_m.t, nfe = solver_m.steps - 1,
        scheme = Pyomo.scheme_string(dm)
    )

    name = string(collocation.solver)
    solver = SolverFactory(name)
    solve_model() = solver.solve(solver_m, tee = true)
    is_ipopt = first(splitext(basename(name))) == "ipopt"
    results = is_ipopt ? with_default_omp_num_threads(solve_model) : solve_model()
    return PyomoOutput(results, solver_m)
end

# OpenMP builds of the `ipopt` executable otherwise start a thread per visible CPU, even
# when the process may only use a few of them. Pyomo passes Python's `os.environ` to the
# subprocess, which does not see changes made to `ENV` after Python started.
function with_default_omp_num_threads(f)
    environ = pyimport("os").environ
    pyconvert(Bool, environ.__contains__("OMP_NUM_THREADS")) && return f()
    julia_value = get(ENV, "OMP_NUM_THREADS", nothing)
    environ["OMP_NUM_THREADS"] = something(julia_value, "1")
    try
        return f()
    finally
        environ.pop("OMP_NUM_THREADS")
        # Popping from `os.environ` also unsets the process variable backing `ENV`
        julia_value === nothing || (ENV["OMP_NUM_THREADS"] = julia_value)
    end
end

struct PyomoOutput
    result::Pyomo.Py
    model::Pyomo.Py
end

function MTK.get_U_values(output::PyomoOutput)
    m = output.model
    return [[pyconvert(Float64, pyomo.value(m.U[i, t])) for i in m.u_idxs] for t in m.t]
end
function MTK.get_V_values(output::PyomoOutput)
    m = output.model
    return [[pyconvert(Float64, pyomo.value(m.V[i, t])) for i in m.v_idxs] for t in m.t]
end
function MTK.get_P_values(output::PyomoOutput)
    m = output.model
    return [pyconvert(Float64, pyomo.value(m.P[i])) for i in m.p_idxs]
end
function MTK.get_t_values(output::PyomoOutput)
    m = output.model
    return pyconvert(Float64, pyomo.value(m.tₛ)) * [pyconvert(Float64, t) for t in m.t]
end

function MTK.objective_value(output::PyomoOutput)
    return pyconvert(Float64, pyomo.value(output.model.obj))
end

function MTK.successful_solve(output::PyomoOutput)
    r = output.result
    ss = r.solver.status
    tc = r.solver.termination_condition
    if Bool(ss == opt.SolverStatus.ok) && (
            Bool(tc == opt.TerminationCondition.optimal) ||
                Bool(tc == opt.TerminationCondition.locallyOptimal)
        )
        return true
    else
        return false
    end
end
end
