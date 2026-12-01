function contains_variable(x, wrt)
    return any(y -> SU.query(isequal(y), x), wrt)
end

"""
Possible reasons why a term is not polynomial
"""
EnumX.@enumx NonPolynomialReason begin
    """
    Exponent of an expression involving unknowns is not an integer.
    """
    NonIntegerExponent
    """
    Exponent is an expression containing unknowns.
    """
    ExponentContainsUnknowns
    """
    The base of an exponent is not a polynomial in the unknowns.
    """
    BaseNotPolynomial
    """
    An expression involves a non-polynomial operation involving unknowns.
    """
    UnrecognizedOperation
end

function display_reason(reason::NonPolynomialReason.T, sym)
    return if reason == NonPolynomialReason.NonIntegerExponent
        pow = arguments(sym)[2]
        "In $sym: Exponent $pow is not an integer"
    elseif reason == NonPolynomialReason.ExponentContainsUnknowns
        pow = arguments(sym)[2]
        "In $sym: Exponent $pow contains unknowns of the system"
    elseif reason == NonPolynomialReason.BaseNotPolynomial
        base = arguments(sym)[1]
        "In $sym: Base $base is not a polynomial in the unknowns"
    elseif reason == NonPolynomialReason.UnrecognizedOperation
        op = operation(sym)
        """
        In $sym: Operation $op is not recognized. Allowed polynomial operations are \
        `*, /, +, -, ^`.
        """
    else
        error("This should never happen. Please open an issue in ModelingToolkitBase.jl.")
    end
end

"""
    $(TYPEDEF)

Information about an expression about its polynomial nature.
"""
mutable struct PolynomialData
    """
    Unknowns that occur outside non-polynomial terms.
    """
    solo_terms::Set{BasicSymbolic}
    """
    A list of all non-polynomial terms in the expression.
    """
    non_polynomial_terms::Vector{BasicSymbolic}
    """
    Corresponding to `non_polynomial_terms`, a list of reasons why they are
    not polynomial.
    """
    reasons::Vector{NonPolynomialReason.T}
    """
    Whether the polynomial contains parametric exponents of unknowns.
    """
    has_parametric_exponent::Bool
end

PolynomialData() = PolynomialData(
    Set{BasicSymbolic}(), BasicSymbolic[], NonPolynomialReason.T[], false
)

abstract type PolynomialTransformationError <: Exception end

struct UnmatchedUnknowns <: PolynomialTransformationError
    unmatched::Vector{BasicSymbolic}
end

function Base.showerror(io::IO, err::UnmatchedUnknowns)
    return println(
        io,
        "Cannot convert system to polynomial: could not find terms to solve for unknowns $(err.unmatched)."
    )
end

struct UnmatchedTerms <: PolynomialTransformationError
    unmatched::Vector{BasicSymbolic}
end

function Base.showerror(io::IO, err::UnmatchedTerms)
    return println(
        io,
        "Cannot convert system to polynomial: too many terms to match to unknowns. Unmatched terms are $(err.unmatched)."
    )
end

struct MultivarTerm <: PolynomialTransformationError
    term::Any
    vars::Any
end

function Base.showerror(io::IO, err::MultivarTerm)
    return println(
        io,
        "Cannot convert system to polynomial: Found term $(err.term) which is a function of multiple unknowns $(err.vars)."
    )
end

struct MultipleTermsOfSameVar <: PolynomialTransformationError
    terms::Any
    var::Any
end

function Base.showerror(io::IO, err::MultipleTermsOfSameVar)
    return println(
        io,
        "Cannot convert system to polynomial: Found multiple non-polynomial terms $(err.terms) involving the same unknown $(err.var)."
    )
end

struct SymbolicSolveFailure <: PolynomialTransformationError
    term::Any
    var::Any
end

function Base.showerror(io::IO, err::SymbolicSolveFailure)
    return println(
        io,
        "Cannot convert system to polynomial: Unable to symbolically solve $(err.term) for $(err.var)."
    )
end

struct NemoNotLoaded <: PolynomialTransformationError end

function Base.showerror(io::IO, err::NemoNotLoaded)
    return println(
        io,
        "ModelingToolkitBase may be able to solve this system as a polynomial system if `Nemo` is loaded. Run `import Nemo` and try again."
    )
end

struct VariablesAsPolyAndNonPoly <: PolynomialTransformationError
    vars::Any
end

function Base.showerror(io::IO, err::VariablesAsPolyAndNonPoly)
    return println(
        io,
        "Cannot convert convert system to polynomial: Variables $(err.vars) occur in both polynomial and non-polynomial terms in the system."
    )
end

struct NotPolynomialError <: Exception
    transformation_err::Union{PolynomialTransformationError, Nothing}
    eq::Vector{Equation}
    data::Vector{PolynomialData}
end

function Base.showerror(io::IO, err::NotPolynomialError)
    if err.transformation_err !== nothing
        Base.showerror(io, err.transformation_err)
    end
    for (eq, data) in zip(err.eq, err.data)
        if isempty(data.non_polynomial_terms)
            continue
        end
        println(
            io,
            "Equation $(eq) is not a polynomial in the unknowns for the following reasons:"
        )
        for (term, reason) in zip(data.non_polynomial_terms, data.reasons)
            println(io, display_reason(reason, term))
        end
    end
    return
end

function is_polynomial!(data, y, wrt)
    process_polynomial!(data, y, wrt)
    return isempty(data.reasons)
end

"""
$(TYPEDSIGNATURES)

Return information about the polynmial `x` with respect to variables in `wrt`,
writing said information to `data`.
"""
function process_polynomial!(data::PolynomialData, x, wrt)
    x = unwrap(x)
    symbolic_type(x) == NotSymbolic() && return true
    if any(isequal(x), wrt)
        push!(data.solo_terms, x)
        return true
    end
    iscall(x) || return true
    contains_variable(x, wrt) || return true

    if operation(x) in (*, +, -, /)
        # `map` because `all` will early exit, but we want to search
        # through everything to get all the non-polynomial terms
        return all(map(y -> is_polynomial!(data, y, wrt), arguments(x)))
    end
    if operation(x) == (^)
        b, p = arguments(x)
        is_pow_integer = symtype(p) <: Integer
        if !is_pow_integer
            push!(data.non_polynomial_terms, x)
            push!(data.reasons, NonPolynomialReason.NonIntegerExponent)
        end
        if symbolic_type(p) != NotSymbolic()
            data.has_parametric_exponent = true
        end

        exponent_has_unknowns = contains_variable(p, wrt)
        if exponent_has_unknowns
            push!(data.non_polynomial_terms, x)
            push!(data.reasons, NonPolynomialReason.ExponentContainsUnknowns)
        end
        # The entire power is substituted when its exponent is non-polynomial.
        # Its base then cannot also supply standalone matching terms.
        (!is_pow_integer || exponent_has_unknowns) && return false
        return is_polynomial!(data, b, wrt)
    end
    push!(data.non_polynomial_terms, x)
    push!(data.reasons, NonPolynomialReason.UnrecognizedOperation)
    return false
end

"""
    $(TYPEDEF)

Information about how an unknown in the system is substituted for a non-polynomial
expression to turn the system into a polynomial. Used in `PolynomialTransformation`.
"""
struct PolynomialTransformationData
    """
    The original unknown recovered by this stage.
    """
    var::BasicSymbolic
    """
    The new variable to use as an unknown of the transformed system.
    """
    new_var::BasicSymbolic
    """
    The non-polynomial expression being substituted.
    """
    term::BasicSymbolic
    """
    A vector of expressions corresponding to the solutions of
    the non-polynomial expression `term` in terms of the new unknown `new_var`,
    used to backsolve for the original unknown of the system.
    """
    inv_term::Vector{BasicSymbolic}
end

"""
    $(TYPEDEF)

Information representing how to transform a `System` into a polynomial
system.
"""
struct PolynomialTransformation
    """
    Substitutions mapping non-polynomial terms to temporary unknowns. The system
    is a polynomial in the new unknowns.
    """
    substitution_rules::Dict{BasicSymbolic, BasicSymbolic}
    """
    Symbolic recovery stages in evaluation order.
    """
    solve_stages::Vector{PolynomialTransformationData}
    """
    Earlier stages whose unknowns are used by each recovery stage.
    """
    stage_dependencies::Vector{Vector{Int}}
    """
    The new unknowns of the transformed system.
    """
    new_dvs::Vector{BasicSymbolic}
    """
    The polynomial data for each equation.
    """
    polydata::Vector{PolynomialData}
end

function PolynomialTransformation(sys::System)
    # we need to consider `full_equations` because observed also should be
    # polynomials (if used in equations) and we don't know if observed is used
    # in denominator.
    # This is not the most efficient, and would be improved significantly with
    # CSE/hashconsing.
    eqs = full_equations(sys)
    dvs = unknowns(sys)

    # Match the terms that remain in the residual used by transform_system.
    polydata = map(eqs) do eq
        data = PolynomialData()
        process_polynomial!(data, eq.rhs - eq.lhs, dvs)
        data
    end

    # Get all unique non-polynomial terms
    # NOTE:
    # Is there a better way to check for uniqueness? `simplify` is relatively slow
    # (maybe use the threaded version?) and `expand` can blow up expression size.
    # Could metatheory help?
    all_non_poly_terms = mapreduce(
        d -> d.non_polynomial_terms, vcat, polydata; init = BasicSymbolic[]
    )
    unique!(all_non_poly_terms)

    all_solo_vars = mapreduce(
        d -> d.solo_terms, union, polydata; init = Set{BasicSymbolic}()
    )
    graph = BipartiteGraph(length(dvs), 0)
    terms = BasicSymbolic[]
    for (i, var) in enumerate(dvs)
        var in all_solo_vars || continue
        push!(terms, var)
        dst = Graphs.add_vertex!(graph, BipartiteGraphs.DST)
        add_edge!(graph, i, dst)
    end
    for term in all_non_poly_terms
        push!(terms, term)
        dst = Graphs.add_vertex!(graph, BipartiteGraphs.DST)
        for (i, var) in enumerate(dvs)
            SU.query(isequal(var), term) && add_edge!(graph, i, dst)
        end
    end

    matching = BipartiteGraphs.complete(
        BipartiteGraphs.maximal_matching(graph), BipartiteGraphs.nsrcs(graph)
    )
    inv_matching = BipartiteGraphs.invview(matching)
    unassigned_dsts = filter(i -> matching[i] == BipartiteGraphs.unassigned, BipartiteGraphs.𝑑vertices(graph))
    unassigned_srcs = filter(i -> inv_matching[i] == BipartiteGraphs.unassigned, 𝑠vertices(graph))
    if !isempty(unassigned_srcs)
        return NotPolynomialError(UnmatchedUnknowns(dvs[unassigned_srcs]), eqs, polydata)
    end
    if !isempty(unassigned_dsts)
        return NotPolynomialError(UnmatchedTerms(terms[unassigned_dsts]), eqs, polydata)
    end

    digraph = DiCMOBiGraph{false}(graph, matching)
    components = Graphs.strongly_connected_components(digraph)
    scc_graph = BipartiteGraphs.MatchedCondensationGraph(digraph, components)
    toporder = Graphs.topological_sort(scc_graph)
    stage_index = invperm(toporder)
    dependencies = map(toporder) do scc
        prerequisites = Int[stage_index[j] for j in Graphs.inneighbors(scc_graph, scc)]
        return sort!(unique!(prerequisites))
    end

    stages = PolynomialTransformationData[]
    subrules = Dict{BasicSymbolic, BasicSymbolic}()
    new_dvs = collect(BasicSymbolic, dvs)
    symbol_names = Set(getname(var) for var in all_symbols(sys) if hasname(var))
    for scc in components[toporder]
        if length(scc) != 1
            dst = inv_matching[first(scc)]
            return NotPolynomialError(MultivarTerm(terms[dst], dvs[𝑑neighbors(graph, dst)]), eqs, polydata)
        end
        varidx = only(scc)
        var = dvs[varidx]
        t = terms[inv_matching[varidx]]
        if isequal(t, var)
            push!(stages, PolynomialTransformationData(var, var, t, BasicSymbolic[var]))
            continue
        end
        name = Symbol("__mtk_polynomial_", varidx)
        suffix = 0
        while name in symbol_names
            suffix += 1
            name = Symbol("__mtk_polynomial_", varidx, "_", suffix)
        end
        push!(symbol_names, name)
        new_var = unwrap(only(@variables $name))
        invterm = Symbolics.ia_solve(
            t - new_var, var; complex_roots = false, periodic_roots = false, warns = false
        )
        if invterm === nothing || isempty(invterm)
            return NotPolynomialError(SymbolicSolveFailure(t, var), eqs, polydata)
        end
        # `ia_solve` returns lazy terms i.e. `asin(1.0)` instead of `pi/2`
        # this just evaluates the constant expressions
        invterm = Symbolics.substitute.(invterm, (Dict(),))
        # RootsOf implies Symbolics couldn't solve the inner polynomial because
        # `Nemo` wasn't loaded.
        if any(x -> iscall(x) && operation(x) === Symbolics.RootsOf, invterm)
            return NotPolynomialError(NemoNotLoaded(), eqs, polydata)
        end
        subrules[t] = new_var
        new_dvs[varidx] = new_var
        push!(stages, PolynomialTransformationData(var, new_var, t, invterm))
    end

    return PolynomialTransformation(subrules, stages, dependencies, new_dvs, polydata)
end

function matches_homotopy_coordinate(value, target, sensitivity = 0)
    T = typeof(float(real(target)))
    return isfinite(value) && isfinite(target) && isfinite(sensitivity) &&
        abs(value - target) <=
        sqrt(eps(T)) * max(abs(target), floatmin(T)) + eps(T) * sensitivity
end

# Some transformed equations directly prescribe a coordinate a*u + b = 0.
# An arbitrary input can round-trip through an inverse even if it violates this target.
function prescribed_homotopy_coordinates(sys, substitution_rules)
    dvs = unknowns(sys)
    coordinates = Dict(var => i for (i, var) in enumerate(dvs))
    substituted = Set(values(substitution_rules))
    indices = Int[]
    targets = BasicSymbolic[]
    vars = Set{BasicSymbolic}()
    for eq in equations(sys)
        empty!(vars)
        SU.search_variables!(vars, eq.rhs)
        intersect!(vars, keys(coordinates))
        length(vars) == 1 || continue
        var = only(vars)
        var in substituted || continue
        a, b, linear = linear_expansion(eq.rhs, var)
        linear && SU.isconst(a) && !_iszero(a) || continue
        push!(indices, coordinates[var])
        push!(targets, -b / a)
    end
    return indices, targets
end

function build_validated_homotopy_recovery(
        sys, sys2, all_solutions, polynomialize, polynomialize_terms, substitution_rules, denominator
    )
    opts = GeneratedFunctionOptions(; expression = Val{false})
    branches = map(all_solutions) do inverse
        return build_explicit_observed_function(sys2, inverse, opts)
    end
    indices, targets = prescribed_homotopy_coordinates(sys2, substitution_rules)
    prescribed = build_explicit_observed_function(sys2, targets, opts)
    cosine_scales = map(polynomialize_terms) do term
        if iscall(term) && operation(term) === cos
            # A relative ulp in the phase changes cos(phase) by approximately
            # eps(T) * abs(phase * sin(phase)), even at a cosine zero.
            phase = only(arguments(term))
            return abs(phase * sin(phase))
        end
        return Symbolics.COMMON_ZERO
    end
    cosine_sensitivity = if !all(_iszero, cosine_scales)
        build_explicit_observed_function(sys, cosine_scales, opts)
    end

    function recover(branch, u, p)
        try
            candidate = branch(u, p)
            all(isfinite, candidate) || return nothing
            if eltype(u) <: Real && !(eltype(candidate) <: Real)
                all(isreal, candidate) || return nothing
                candidate = real.(candidate)
            end
            # Reapply the forward substitutions in solver coordinate order.
            forward = polynomialize(candidate, p)
            if !all(i -> matches_homotopy_coordinate(forward[i], u[i]), eachindex(u))
                cosine_sensitivity === nothing && return nothing
                scales = cosine_sensitivity(candidate, p)
                for i in eachindex(u)
                    matches_homotopy_coordinate(forward[i], u[i], scales[i]) || return nothing
                end
            end
            if !isempty(indices)
                fixed = prescribed(u, p)
                for (i, target) in zip(indices, fixed)
                    matches_homotopy_coordinate(target, u[i]) || return nothing
                end
            end
            return candidate
        catch err
            err isa Union{DomainError, DivideError, OverflowError} || rethrow()
            return nothing
        end
    end

    function unpolynomialize(u, p)
        return filter!(!isnothing, map(branch -> recover(branch, u, p), branches))
    end

    function checked_denominator(u, p)
        values = denominator(u, p)
        # The single-root solver tests the denominator before choosing among
        # inverses, and expects a candidate if that check succeeds.
        if !any(branch -> recover(branch, u, p) !== nothing, branches)
            push!(values, zero(eltype(u)))
        end
        return values
    end
    return unpolynomialize, checked_denominator
end

function recovery_expressions(transformation::PolynomialTransformation, dvs)
    stages = transformation.solve_stages
    recovered = Dict{BasicSymbolic, BasicSymbolic}()
    return map(Iterators.product((stage.inv_term for stage in stages)...)) do inverses
        empty!(recovered)
        for (stage, inverse) in zip(stages, inverses)
            recovered[stage.var] = Symbolics.substitute(inverse, recovered)
        end
        return BasicSymbolic[recovered[var] for var in dvs]
    end |> vec
end

"""
    $(TYPEDEF)

A struct containing the result of transforming a system into a polynomial system
using the appropriate `PolynomialTransformation`. Also contains the denominators
in the equations, to rule out invalid roots.
"""
struct PolynomialTransformationResult
    sys::System
    denominators::Vector{BasicSymbolic}
end

"""
    $(TYPEDSIGNATURES)

Transform the system `sys` with `transformation` and return a
`PolynomialTransformationResult`, or a `NotPolynomialError` if the system cannot
be transformed.
"""
function transform_system(
        sys::System, transformation::PolynomialTransformation;
        fraction_cancel_fn = simplify_fractions
    )
    subrules = transformation.substitution_rules
    dvs = unknowns(sys)
    eqs = full_equations(sys)
    polydata = transformation.polydata
    new_dvs = transformation.new_dvs

    eqs2 = Equation[]
    denoms = BasicSymbolic[]
    for eq in eqs
        t = eq.rhs - eq.lhs
        t = Symbolics.fixpoint_sub(t, subrules; maxiters = length(dvs))
        # the substituted variable occurs outside the substituted term
        poly_and_nonpoly = map(dvs) do x
            all(!isequal(x), new_dvs) && SU.query(isequal(x), t)
        end
        if any(poly_and_nonpoly)
            return NotPolynomialError(
                VariablesAsPolyAndNonPoly(dvs[poly_and_nonpoly]), eqs, polydata
            )
        end
        num, den = handle_rational_polynomials(t, new_dvs; fraction_cancel_fn)
        # make factors different elements, otherwise the nonzero factors artificially
        # inflate the error of the zero factor.
        if iscall(den) && operation(den) == *
            for arg in arguments(den)
                # ignore constant factors
                symbolic_type(arg) == NotSymbolic() && continue
                push!(denoms, abs(arg))
            end
        elseif symbolic_type(den) != NotSymbolic()
            push!(denoms, abs(den))
        end
        push!(eqs2, 0 ~ num)
    end

    sys2 = @set sys.eqs = eqs2
    @set! sys2.unknowns = new_dvs
    # remove observed equations to avoid adding them in codegen
    @set! sys2.observed = Equation[]
    return PolynomialTransformationResult(sys2, denoms)
end

"""
$(TYPEDSIGNATURES)

Given a `x`, a polynomial in variables in `wrt` which may contain rational functions,
express `x` as a single rational function with polynomial `num` and denominator `den`.
Return `(num, den)`.

Keyword arguments:
- `fraction_cancel_fn`: A function which takes a fraction (`operation(expr) == /`) and returns
  a simplified symbolic quantity with common factors in the numerator and denominator are
  cancelled. Defaults to `SymbolicUtils.simplify_fractions`, but can be changed to
  `nothing` to improve performance on large polynomials at the cost of avoiding non-trivial
  cancellation.
"""
function handle_rational_polynomials(x, wrt; fraction_cancel_fn = simplify_fractions)
    x = unwrap(x)
    symbolic_type(x) == NotSymbolic() && return x, 1
    iscall(x) || return x, 1
    contains_variable(x, wrt) || return x, 1
    any(isequal(x), wrt) && return x, 1

    op = operation(x)
    args = arguments(x)

    if op == /
        # numerator and denominator are trivial
        num, den = args
        n1, d1 = handle_rational_polynomials(num, wrt; fraction_cancel_fn)
        n2, d2 = handle_rational_polynomials(den, wrt; fraction_cancel_fn)
        num, den = n1 * d2, d1 * n2
    elseif (op == +) || (op == -)
        num = 0
        den = 1
        if op == -
            args[2] = -args[2]
        end
        for arg in args
            n, d = handle_rational_polynomials(arg, wrt; fraction_cancel_fn)
            num = num * d + n * den
            den *= d
        end
    elseif op == ^
        base, pow = args
        num, den = handle_rational_polynomials(base, wrt; fraction_cancel_fn)
        num ^= pow
        den ^= pow
    elseif op == *
        num = 1
        den = 1
        for arg in args
            n, d = handle_rational_polynomials(arg, wrt; fraction_cancel_fn)
            num *= n
            den *= d
        end
    else
        error("Unhandled operation in `handle_rational_polynomials`. This should never happen. Please open an issue in ModelingToolkitBase.jl with an MWE.")
    end

    if fraction_cancel_fn !== nothing
        expr = fraction_cancel_fn(num / den)
        if iscall(expr) && operation(expr) == /
            num, den = arguments(expr)
        else
            num, den = expr, 1
        end
    end

    # if the denominator isn't a polynomial in `wrt`, better to not include it
    # to reduce the size of the gcd polynomial
    if !contains_variable(den, wrt)
        return num / den, 1
    end
    return num, den
end

"""$(function_docstring(HomotopyNonlinearFunction, false, Symbol[]; extra_kwargs = "- `fraction_cancel_fn`: Function used to simplify fractions in polynomial expressions."))"""
@fallback_iip_specialize function SciMLBase.HomotopyNonlinearFunction{iip, specialize}(
        sys::System; eval_expression = false, eval_module = @__MODULE__,
        p = nothing, fraction_cancel_fn = SymbolicUtils.simplify_fractions,
        kwargs...
    ) where {iip, specialize}
    if !iscomplete(sys)
        error("A completed `System` is required. Call `complete` or `mtkcompile` on the system before creating a `HomotopyContinuationFunction`")
    end
    transformation = PolynomialTransformation(sys)
    if transformation isa NotPolynomialError
        throw(transformation)
    end
    result = transform_system(sys, transformation; fraction_cancel_fn)
    if result isa NotPolynomialError
        throw(result)
    end

    sys2 = result.sys
    denoms = result.denominators
    polydata = transformation.polydata
    new_dvs = transformation.new_dvs
    all_solutions = recovery_expressions(transformation, unknowns(sys))

    # we want to create f, jac etc. according to `sys2` since that will do the solving
    # but the `sys` inside for symbolic indexing should be the non-polynomial system
    fn = NonlinearFunction{iip}(sys2; p, eval_expression, eval_module, kwargs...)
    obsfn = ObservedFunctionCache(
        sys; eval_expression, eval_module, checkbounds = get(kwargs, :checkbounds, false)
    )
    fn = remake(fn; sys = sys, observed = obsfn)

    denominator = build_explicit_observed_function(
        sys2, denoms, GeneratedFunctionOptions(; expression = Val{false})
    )
    inv_mapping = Dict(v => k for (k, v) in transformation.substitution_rules)
    polynomialize_terms = [get(inv_mapping, var, var) for var in unknowns(sys2)]
    polynomialize = build_explicit_observed_function(
        sys, polynomialize_terms, GeneratedFunctionOptions(; expression = Val{false})
    )

    if isempty(transformation.substitution_rules)
        unpolynomialize = build_explicit_observed_function(
            sys2, all_solutions, GeneratedFunctionOptions(; expression = Val{false})
        )
    else
        unpolynomialize, denominator = build_validated_homotopy_recovery(
            sys, sys2, all_solutions, polynomialize, polynomialize_terms,
            transformation.substitution_rules, denominator
        )
    end

    return HomotopyNonlinearFunction{iip, specialize}(
        fn; polynomialize, unpolynomialize, denominator
    )
end

"""
    HomotopyContinuationProblem(sys::System, args...; kwargs...)

Construct a homotopy-continuation problem from a nonlinear `sys`. This problem type is
intended for solvers that track solution paths from a start system to the target system.

# Example

```julia
@variables x = 1.0
@mtkcompile sys = System([x^2 - 1 ~ 0])
prob = HomotopyContinuationProblem(sys, [])
```

See [`NonlinearProblem`](@ref) for the standard nonlinear-problem constructor.
"""
struct HomotopyContinuationProblem{iip, specialization} end

function HomotopyContinuationProblem(sys::System, args...; kwargs...)
    return HomotopyContinuationProblem{true}(sys, args...; kwargs...)
end

function HomotopyContinuationProblem(
        sys::System, t,
        u0map::StaticArray,
        args...;
        kwargs...
    )
    return HomotopyContinuationProblem{false, SciMLBase.FullSpecialize}(
        sys, t, u0map, args...; kwargs...
    )
end

function HomotopyContinuationProblem{true}(sys::System, args...; kwargs...)
    return HomotopyContinuationProblem{true, SciMLBase.AutoDespecialize}(sys, args...; kwargs...)
end

function HomotopyContinuationProblem{false}(sys::System, args...; kwargs...)
    return HomotopyContinuationProblem{false, SciMLBase.FullSpecialize}(sys, args...; kwargs...)
end

function HomotopyContinuationProblem{iip, spec}(
        sys::System, op;
        kwargs...
    ) where {iip, spec}
    if !iscomplete(sys)
        error("A completed `System` is required. Call `complete` or `mtkcompile` on the system before creating a `HomotopyContinuationProblem`")
    end
    # Generic problem setup checks the equation count before building the
    # homotopy function. Give unmatched unknowns their specific diagnostic.
    if count_equation_rows(equations(sys)) < length(unknowns(sys))
        transformation = PolynomialTransformation(sys)
        if transformation isa NotPolynomialError &&
                transformation.transformation_err isa UnmatchedUnknowns
            throw(transformation)
        end
    end
    f, u0,
        p = process_SciMLProblem(
        HomotopyNonlinearFunction{iip, spec}, sys, op; kwargs...
    )

    kwargs = _solver_kwargs(NonlinearProblem, filter_kwargs(kwargs))
    return NonlinearProblem{iip}(f, u0, p; kwargs...)
end
