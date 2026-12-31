"""
    $TYPEDEF

Calls `tearing_alg` and keeps a variable as an unknown if solving for it would amplify
rounding errors by more than `max_error_growth`, see `limit_error_growth!`.
"""
struct LimitedGrowthTearing{S <: TearingState, T <: StateSelection.TearingAlgorithm} <:
    StateSelection.TearingAlgorithm
    state::S
    max_error_growth::Float64
    tearing_alg::T
end

function (alg::LimitedGrowthTearing)(structure, dummy_derivatives = (); mm = alg.state.mm)
    tearing_result, extra = alg.tearing_alg(structure, dummy_derivatives; mm)
    limit_error_growth!(alg.state, structure, tearing_result, alg.max_error_growth)
    return tearing_result, extra
end

"""
    $(TYPEDSIGNATURES)

The equations of a strongly connected component are solved one after the other. In a chain
like `x[i + 1] ~ 4x[i] - x[i - 1]` every step multiplies the rounding errors of the earlier
ones. `growth[v]` bounds the factor for `v`. If it exceeds `limit`, `v` is left unassigned,
so the solver finds it together with the other unknowns and the chain starts again from it.
"""
function limit_error_growth!(state::TearingState, structure, tearing_result, limit::Float64)
    (; graph, var_to_diff) = structure
    (; var_eq_matching, full_var_eq_matching, var_sccs) = tearing_result
    diff_to_var = invview(var_to_diff)
    digraph = DiCMOBiGraph{false}(graph, var_eq_matching)
    growth = zeros(ndsts(graph))
    kept = Int[]
    values = merge(parent(bindings(state.sys)), initial_conditions(state.sys))
    values = AtomicArrayDict(filter(kvp -> isparameter(first(kvp)), values))
    subber = Symbolics.FixpointSubstituter{true}(AtomicArrayDictSubstitutionWrapper(values))
    for scc in var_sccs
        length(scc) > 1 || continue
        vars, _ = MTKTearing.get_sorted_scc(digraph, full_var_eq_matching, var_eq_matching, scc)
        for v in vars
            ieq = var_eq_matching[v]
            ieq isa Int || continue
            growth[v] = 1.0
            sources = filter(u -> u != v && !iszero(growth[u]), 𝑠neighbors(graph, ieq))
            isempty(sources) && continue
            eq = equations(state)[ieq]
            expr = SU._iszero(eq.lhs) ? eq.rhs : eq.rhs - eq.lhs
            pivot, expr, islinear = MTKBase.get_linear_expander_for!(state.sys, state.fullvars[v], true)(expr)
            islinear || continue
            for u in sources
                coeff, rest, islinear = MTKBase.get_linear_expander_for!(state.sys, state.fullvars[u], true)(expr)
                # The factor is unknown if it depends on states or on parameters without default values.
                factor = 10.0
                if islinear
                    expr = rest
                    ratio = try
                        SU.unwrap_const(subber(coeff / pivot))
                    catch
                        # A default value can be outside of a function's domain, like in `sqrt(-1.0)`.
                        nothing
                    end
                    ratio isa Real && !isnan(ratio) && (factor = abs(Float64(ratio)))
                end
                growth[v] += factor * growth[u]
            end
            if growth[v] > limit && diff_to_var[v] === nothing
                push!(kept, v)
                growth[v] = 0.0
            end
        end
        growth[scc] .= 0.0
    end
    for v in kept
        var_eq_matching[v] = unassigned
    end
    return kept
end

"""
    $TYPEDEF

Tearing algorithm for stationary (no independent variable) systems. Behaves like the
underlying `tearing_alg` (default `StateSelection.DummyDerivativeTearing()`), except that every strongly connected component with more than
`max_linear_scc_tearing` equations, all of which are linear in the component's own unknowns, is
left untorn. Tearing such a block (for example the interior of a discretized Laplace
equation) selects a few iteration variables and expresses the rest by a recursion whose
conditioning degrades exponentially with the block size, whereas the untorn block is a linear
system the nonlinear solver handles directly.

The underlying algorithm `tearing_alg` is called as `tearing_alg(structure, dummy_derivatives; mm)`
and may be any `StateSelection.TearingAlgorithm`.
"""
struct LinearBlockTearing{S <: TearingState, T <: StateSelection.TearingAlgorithm} <:
    StateSelection.TearingAlgorithm
    state::S
    max_linear_scc_tearing::Int
    tearing_alg::T
end

function LinearBlockTearing(state::TearingState, max_linear_scc_tearing::Int)
    return LinearBlockTearing(
        state, max_linear_scc_tearing, StateSelection.DummyDerivativeTearing()
    )
end

function (alg::LinearBlockTearing)(structure, dummy_derivatives = ())
    (; state, max_linear_scc_tearing, tearing_alg) = alg
    mm = state.mm
    big_linear_vars, big_linear_eqs = large_linear_sccs(state, structure, max_linear_scc_tearing)
    if !isempty(big_linear_vars) && mm !== nothing
        # Without its rows in `mm`, the tearing algorithm does not triangularize these blocks.
        keep = findall(!in(big_linear_eqs), mm.nzrows)
        mm = typeof(mm)(
            mm.nparentrows, mm.ncols, mm.nzrows[keep], mm.row_cols[keep], mm.row_vals[keep]
        )
    end
    tearing_result, extra = tearing_alg(structure, dummy_derivatives; mm)
    # A block with no matched variable is solved all at once by the nonlinear solver.
    for v in big_linear_vars
        tearing_result.var_eq_matching[v] = unassigned
    end
    return tearing_result, extra
end

"""
    $(TYPEDSIGNATURES)

Return the variables and equations of the strongly connected components of more than
`max_size` equations that are all linear in the component's variables. The components are
those the tearing algorithm sees, namely of a maximal matching of the structural graph.
"""
function large_linear_sccs(state::TearingState, structure, max_size::Int)
    (; graph) = structure
    big_linear_vars = BitSet()
    big_linear_eqs = BitSet()
    matching = complete(maximal_matching(graph), ModelingToolkit.nsrcs(graph))
    scc_vars = BitSet()
    scc_symbols = Set{SymbolicT}()
    for scc in StateSelection.find_var_sccs(graph, matching)
        length(scc) > max_size || continue
        empty!(scc_vars)
        empty!(scc_symbols)
        for v in scc
            push!(scc_vars, v)
            push!(scc_symbols, state.fullvars[v])
        end
        all(v -> matching[v] isa Int && is_linear_in(state, graph, matching[v], scc_vars, scc_symbols), scc) || continue
        union!(big_linear_vars, scc)
        union!(big_linear_eqs, matching[v] for v in scc)
    end
    return big_linear_vars, big_linear_eqs
end

"""
    $(TYPEDSIGNATURES)

Check whether equation `ieq` is linear in the variables `scc_vars` it is incident on, with
coefficients that do not depend on any of them. This follows `calculate_A_b`: incidence comes
from `graph`, each variable is expanded with the cached `get_linear_expander_for!`, and
`scc_symbols`, the symbolic form of `scc_vars`, is searched for in each coefficient.
"""
function is_linear_in(
        state::TearingState, graph, ieq::Int, scc_vars::BitSet, scc_symbols::Set{SymbolicT}
    )
    eq = equations(state)[ieq]
    expr = SU._iszero(eq.lhs) ? eq.rhs : eq.rhs - eq.lhs
    query_predicate = in(scc_symbols)
    for v in filter(in(scc_vars), 𝑠neighbors(graph, ieq))
        coeff, expr, islinear = MTKBase.get_linear_expander_for!(state.sys, state.fullvars[v], true)(expr)
        islinear || return false
        SU.isconst(coeff) && continue
        # A coefficient containing an unknown of the block makes the equation nonlinear.
        SU.query(query_predicate, coeff) && return false
    end
    return true
end

function tearing(
        state::TearingState;
        tearing_alg::StateSelection.TearingAlgorithm = StateSelection.DummyDerivativeTearing(),
        kwargs...
    )
    state.structure.solvable_graph === nothing && StateSelection.find_solvables!(state; kwargs...)
    StateSelection.complete!(state.structure)
    return tearing_alg(state.structure)
end

"""
    tearing(sys)

Tear the nonlinear equations in system. When `simplify=true`, we simplify the
new residual equations after tearing. End users are encouraged to call [`ModelingToolkitBase.mtkcompile`](@ref)
instead, which calls this function internally.
"""
function tearing(
        sys::AbstractSystem, state = TearingState(sys);
        reassemble_alg::ReassembleAlgorithm = DefaultReassembleAlgorithm(),
        fully_determined = true,
        # Not forwarded: StateSelection and MTKTearing do not accept `verbose`.
        verbose::MTKVerbosity = MTKVerbosity(),
        kwargs...
    )
    tearing_result, extras = tearing(state; kwargs...)
    return invalidate_cache!(reassemble_alg(state, tearing_result, state.mm; fully_determined, kwargs...))
end

function safe_isinteger(@nospecialize(x::Number))
    if x isa Int64
        return typemin(Int) <= x <= typemax(Int)
    elseif x isa Int32
        return true
    elseif x isa BigInt
        return typemin(Int) <= x <= typemax(Int)
    elseif x isa Float64
        return isinteger(x) && typemin(Int) <= x <= typemax(Int)
    elseif x isa Float32
        return isinteger(x) && typemin(Int) <= x <= typemax(Int)
    elseif x isa BigFloat
        return isinteger(x) && typemin(Int) <= x <= typemax(Int)
    elseif x isa Rational{Int64}
        return isinteger(x) && typemin(Int) <= x <= typemax(Int)
    elseif x isa Rational{Int32}
        return isinteger(x) && typemin(Int) <= x <= typemax(Int)
    elseif x isa Rational{BigInt}
        return isinteger(x) && typemin(Int) <= x <= typemax(Int)
    else
        return isinteger(x)::Bool && (typemin(Int) <= x)::Bool && (x <= typemax(Int))::Bool
    end
end

"""
    dummy_derivative(sys)

Perform index reduction and use the dummy derivative technique to ensure that
the system is balanced.

For systems without an independent variable, strongly connected components of more than
`max_linear_scc_tearing` (default 16) equations that are all linear in their own unknowns
are not torn, see `LinearBlockTearing`. Pass `max_linear_scc_tearing = typemax(Int)` to
tear them as before. The algorithm used for the remaining equations is the keyword
`tearing_alg` (default `StateSelection.DummyDerivativeTearing()`); it is only used for systems
without an independent variable.

Solving equations one after the other can amplify rounding errors. A variable for which the
factor would exceed `max_error_growth` (default 100) stays an unknown. Pass
`max_error_growth = Inf` to always eliminate it.
"""
function dummy_derivative(
        sys, state = TearingState(sys);
        reassemble_alg::ReassembleAlgorithm = DefaultReassembleAlgorithm(),
        fully_determined = true, max_linear_scc_tearing::Int = 16, max_error_growth::Real = 100,
        tearing_alg::StateSelection.TearingAlgorithm = StateSelection.DummyDerivativeTearing(),
        # Not forwarded: StateSelection and MTKTearing do not accept `verbose`.
        verbose::MTKVerbosity = MTKVerbosity(),
        kwargs...
    )
    jac = let state = state
        (eqs, vars) -> begin
            symeqs = equations(state)[eqs]
            _J = Symbolics.jacobian((x -> x.rhs).(symeqs), state.fullvars[vars])
            J = similar(_J, Int)
            for i in eachindex(_J)
                el = _J[i]
                Moshi.Match.@match el begin
                    BSImpl.Const(; val) && if val isa Number end => begin
                        safe_isinteger(val)|| return nothing
                        J[i] = convert(Int, val)::Int
                    end
                    _ => return nothing
                end
            end
            return J
        end
    end
    state_priority = Base.Fix1(getindex, state.structure.state_priorities)
    is_stationary = get_iv(sys) === nothing
    is_stationary || (tearing_alg = StateSelection.DummyDerivativeTearing())
    if max_error_growth < Inf
        tearing_alg = LimitedGrowthTearing(state, Float64(max_error_growth), tearing_alg)
    end
    if is_stationary
        tearing_alg = LinearBlockTearing(state, max_linear_scc_tearing, tearing_alg)
    end
    # `dummy_derivative_graph!(state, jac)` does not forward a tearing algorithm, so
    # replicate its preamble.
    state.structure.solvable_graph === nothing && find_solvables!(state; kwargs...)
    StateSelection.complete!(state.structure)
    var_eq_matching = complete(StateSelection.pantelides!(state; kwargs...))
    tearing_result, extras = StateSelection.dummy_derivative_graph!(
        state.structure, var_eq_matching, jac, state_priority, Val(false);
        tearing_alg, mm = StateSelection.get_mm(state)
    )
    return reassemble_alg(state, tearing_result, state.mm; fully_determined, kwargs...)
end
