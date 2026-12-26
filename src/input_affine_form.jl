"""
    f, g = input_affine_form(eqs, inputs)

Decompose the right-hand sides of the differential equations `eqs`, `D(x) ~ F(x, u)`, into
the input-affine (control-affine) form

```math
F(x, u) = f(x) + g(x) u
```

where `u` are the `inputs`, `f` is the drift vector and `g` is the input matrix, whose
column `j` is the coefficient of `inputs[j]`. Neither `f` nor `g` depends on the inputs.

# Arguments

  - `eqs`: vector of equations whose left-hand sides are derivatives of variables, such as
    `full_equations(sys)` of a compiled system `sys` without algebraic equations.
  - `inputs`: vector of input variables, such as `inputs(sys)`.

# Returns

  - `f`: vector of the drift terms, with one element per scalar equation.
  - `g`: matrix with one row per scalar equation and one column per scalar input.

Array equations and array inputs are scalarized, in scalarization order.

The right-hand sides may contain

  - conditional expressions `ifelse(c, a, b)` whose condition `c` does not depend on the
    inputs, where `a` and `b` are affine in the inputs, and
  - elements of the solution `A \\ b` of a linear system of equations, which `mtkcompile`
    generates for a strongly connected component of algebraic equations that is linear in
    its variables (`inline_linear_sccs = true`), where `A` does not depend on the inputs
    and `b` is affine in the inputs. The solution is decomposed as
    `A \\ b₀ + (A \\ B) u`, where `b = b₀ + B u`.

An `ArgumentError` is thrown if an equation is not of the form `D(x) ~ F(x, u)`, if a
right-hand side contains a derivative, if an input is not a variable, or if a right-hand
side is not affine in the inputs. The test is conservative: an expression that is affine
in the inputs is rejected if `Symbolics.semilinear_form` does not separate it, and a
reference to the array of an input element, such as `sum(U)` in an argument of a
registered function or `U[i]` with a symbolic index, counts as a dependence on the input.

# Example

```julia
using ModelingToolkit
using ModelingToolkit: t_nounits as t, D_nounits as D

@variables x1(t) x2(t) u1(t) u2(t)
eqs = [D(x1) ~ -x1 + 2 * x2 + u1
       D(x2) ~ x1 * x2 - x2 + u1 + 2 * u2]
f, g = input_affine_form(eqs, [u1, u2])
# f = [-x1 + 2x2, x1*x2 - x2], g = [1 0; 1 2]
```
"""
function input_affine_form(eqs, inputs)
    # Array equations, array inputs and array reductions such as `sum(u)` are expanded into
    # their elements.
    # Materialize a broadcast of equations before converting its elements.
    eqs = eqs isa AbstractArray ? collect(eqs) : eqs
    eqs = Equation[e for eq in eqs for e in _scalarized(eq)]
    rhss = map(eqs) do eq
        _is_derivative_term(unwrap(eq.lhs)) || throw(
            ArgumentError(
                "The left-hand side of every equation must be a derivative of a variable, `D(x) ~ F(x, u)`; got `$(eq)`."
            )
        )
        rhs = unwrap(Symbolics.scalarize(eq.rhs))
        _any_subexpression(_is_derivative_or_nothing, rhs) && throw(
            ArgumentError(
                "The right-hand side of every equation must not contain derivatives; got `$(eq)`."
            )
        )
        rhs
    end
    u = SymbolicT[unwrap(e) for v in inputs for e in _scalarized(v)]
    all(isvariable, u) || throw(ArgumentError("The inputs must be variables; got $(inputs)."))
    g, f, affine = _affine_expansion(rhss, u, _AffineCache())
    affine || throw(ArgumentError("The equations are not affine in the inputs."))
    return (isempty(f) ? f : wrap.(f)), (isempty(g) ? g : wrap.(g))
end

function _scalarized(x)
    s = Symbolics.scalarize(x)
    return s isa AbstractArray ? vec(s) : [s]
end

function _is_derivative_term(ex)
    iscall(ex) && operation(ex) isa Differential || return false
    arg = only(arguments(ex))
    return _is_derivative_term(arg) || isvariable(arg)
end

function _is_derivative_or_nothing(ex)
    iscall(ex) && operation(ex) isa Differential && return true
    return nothing
end

# Whether `pred` holds for `ex` or one of its subexpressions. `pred` returns `true` or
# `false` to decide for a subexpression, or `nothing` to continue with its arguments. The
# search includes the arrays of inlined linear systems of equations and the bounds of
# integrals. The memo is local to one predicate and expression.
function _any_subexpression(pred, ex)
    return _any_subexpression(pred, ex, Dict{Any, Bool}())
end

function _any_subexpression(pred, ex, memo)
    ex = unwrap(ex)
    haskey(memo, ex) && return memo[ex]
    result = _any_subexpression_uncached(pred, ex, memo)
    memo[ex] = result
    return result
end

function _any_subexpression_uncached(pred, ex, memo)
    ex isa AbstractArray && return any(e -> _any_subexpression(pred, e, memo), ex)
    ex isa SymbolicT || return false
    result = pred(ex)
    result === nothing || return result
    SU.isconst(ex) && return _any_subexpression(pred, SU.unwrap_const(ex), memo)
    iscall(ex) || return false
    args = arguments(ex)
    if _is_linear_solve(ex)
        return any(a -> _any_subexpression(pred, _linear_solve_argument(a), memo), args)
    end
    op = operation(ex)
    if op isa Integral
        # The bounds of an interval are fields of the domain.
        domain = op.domain.domain
        bounds = Any[op.domain.variables]
        append!(bounds, (getfield(domain, f) for f in fieldnames(typeof(domain))))
        _any_subexpression(pred, bounds, memo) && return true
    end
    op isa SymbolicT && _any_subexpression(pred, op, memo) && return true
    return any(a -> _any_subexpression(pred, a, memo), args)
end

# Whether `ex` depends on a variable in `uset`. For an input that is an element of an array,
# a reference to the array, a slice of it or an element with a symbolic index counts as a
# dependence.
function _depends_on(ex, uset, memo = Dict{Any, Bool}())
    parents = SymbolicT[arguments(v)[1] for v in uset if iscall(v) && operation(v) === getindex]
    pred = function (e)
        e in uset && return true
        if iscall(e) && operation(e) === getindex && any(isequal(arguments(e)[1]), parents)
            return !all(i -> SU.unwrap_const(i) isa Integer, arguments(e)[2:end])
        end
        any(isequal(e), parents) && return true
        return nothing
    end
    return _any_subexpression(pred, ex, memo)
end

struct _AffineCache
    solves::Dict{Any, Any}
    conditionals::Dict{Any, Any}
    dependencies::Dict{Any, Bool}
end

function _AffineCache()
    return _AffineCache(Dict{Any, Any}(), Dict{Any, Any}(), Dict{Any, Bool}())
end

_is_linear_solve(ex) = iscall(ex) && operation(ex) === MTKTearing.safe_ldiv

# The matrix or the vector of an inlined linear system of equations; the allocator provides
# storage only.
function _linear_solve_argument(a)
    if iscall(a) && operation(a) === SU.Code.with_allocator
        a = arguments(a)[2]
    end
    return Symbolics.scalarize(SU.isconst(a) ? SU.unwrap_const(a) : a)
end

"""
    A, f, affine = _affine_expansion(exprs, u, cache)

Decompose `exprs = A*u + f`, where `A` and `f` do not depend on `u` if `affine` is true.
`cache` holds the decompositions of inlined linear systems of equations and shared
conditional rewrites.
"""
function _affine_expansion(exprs::AbstractVector, u::AbstractVector, cache)
    n, m = length(exprs), length(u)
    uset = Set{SymbolicT}(u)
    if n == 0
        return zeros(Num, 0, m), Num[], true
    end
    exprs, affine = _affine_surrogates(exprs, u, uset, cache)
    if m == 0
        return zeros(Num, n, 0), wrap.(exprs), affine
    end
    # `semilinear_form` does not separate all products of `u` with the solutions of linear
    # systems of equations, for example in a quotient, so these input-independent
    # subexpressions are replaced by placeholder variables during the decomposition.
    placeholders = _input_free_placeholders(exprs, uset, cache)
    if !isempty(placeholders)
        exprs = [unwrap(Symbolics.substitute(ex, placeholders)) for ex in exprs]
    end
    A, f = Symbolics.semilinear_form(wrap.(exprs), wrap.(u))
    A = Matrix{Num}(A)
    if !isempty(placeholders)
        back = Dict{Any, Any}(v => k for (k, v) in placeholders)
        A = map(a -> wrap(Symbolics.substitute(unwrap(a), back)), A)
        f = map(e -> wrap(Symbolics.substitute(unwrap(e), back)), f)
    end
    affine = affine && !_depends_on(f, uset, cache.dependencies) &&
        !_depends_on(A, uset, cache.dependencies)
    return A, f, affine
end

# Placeholder variables for input-independent compound expressions. Besides keeping the
# elements of solutions of linear systems of equations and conditional expressions opaque,
# the placeholders prevent `semilinear_form` from expanding input-independent factors.
function _input_free_placeholders(exprs, uset, cache)
    placeholders = Dict{Any, Any}()
    seen = Base.IdSet{Any}()
    function visit(ex)
        # The inputs are searched for by `semilinear_form` and are not rewritten.
        (iscall(ex) && !(ex in uset)) || return
        ex in seen && return
        push!(seen, ex)
        haskey(placeholders, ex) && return
        T = symtype(ex)
        if T <: Real && !(T <: Bool) && !isvariable(ex) &&
                !_depends_on(ex, uset, cache.dependencies)
            # A generated name does not coincide with a variable of the equations.
            placeholders[ex] = unwrap(Symbolics.variable(gensym(:affine_form_placeholder)))
            return
        end
        return foreach(visit, arguments(ex))
    end
    foreach(visit, exprs)
    return placeholders
end

# Replace the subexpressions of `exprs` that `semilinear_form` does not decompose by
# expressions that are explicitly affine in `u`: the elements of inlined linear systems of
# equations, and conditional expressions whose condition does not depend on `u`. `affine`
# is false if such a subexpression is not affine in `u`.
function _affine_surrogates(exprs, u, uset, cache)
    subs = Dict{Any, Any}()
    affine = Ref(true)
    seen = Base.IdSet{Any}()
    function visit(ex)
        iscall(ex) || return
        ex in seen && return
        push!(seen, ex)
        haskey(subs, ex) && return
        if haskey(cache.conditionals, ex)
            subs[ex] = cache.conditionals[ex]
            return
        end
        op = operation(ex)
        args = arguments(ex)
        if op === getindex && _is_linear_solve(args[1])
            sol = get!(
                () -> _linear_solve_affine(args[1], u, uset, cache), cache.solves, args[1]
            )
            i = SU.unwrap_const(args[2])
            if sol === nothing || !(i isa Integer)
                affine[] = false
            else
                subs[ex] = sol[i]
            end
            return
        elseif op === ifelse && !_depends_on(args[1], uset, cache.dependencies) &&
                _depends_on(ex, uset, cache.dependencies)
            condition, affine_condition = _affine_surrogates(
                [unwrap(args[1])], u, uset, cache
            )
            A, f, ok = _affine_expansion([unwrap(args[2]), unwrap(args[3])], u, cache)
            if affine_condition && ok
                c = wrap(only(condition))
                acc = ifelse(c, f[1], f[2])
                for j in eachindex(u)
                    _iszero_coefficient(A[1, j]) && _iszero_coefficient(A[2, j]) && continue
                    acc += ifelse(c, A[1, j], A[2, j]) * wrap(u[j])
                end
                subs[ex] = unwrap(acc)
                cache.conditionals[ex] = subs[ex]
            else
                affine[] = false
            end
            return
        end
        return foreach(visit, args)
    end
    exprs = unwrap.(exprs)
    foreach(visit, exprs)
    isempty(subs) && return exprs, affine[]
    return [unwrap(Symbolics.substitute(ex, subs)) for ex in exprs], affine[]
end

_iszero_coefficient(x) = SU._iszero(unwrap(x))

"""
    affine_form_ldiv(A, b)

The solution of `A x = b`, computed like the linear systems of equations that `mtkcompile`
inlines (`inline_linear_sccs = true`), including the minimum-norm least-squares solution
for a singular `A`, but without writing into `b`.
"""
function affine_form_ldiv(A::AbstractMatrix, b::AbstractVector)
    # The solution of a system with integer coefficients is not an integer in general.
    T = typeof(one(eltype(A)) / one(eltype(b)))
    return MTKTearing.safe_ldiv(copyto!(similar(A, T), A), copyto!(similar(b, T), b))
end

# The solution of the inlined linear system of equations `L = A \\ b` as a vector of
# expressions affine in `u`, `A \\ b₀ + Σⱼ (A \\ B[:, j]) uⱼ`, or `nothing` if it is not
# affine in `u`. A solution that does not depend on `u` is also replaced, since the
# allocator of the original expression refers to the compiled system.
function _linear_solve_affine(L, u, uset, cache)
    Ā, b̄ = map(_linear_solve_argument, arguments(L))
    # The solution of one linear system of equations may enter the matrix or the right-hand
    # side of another.
    Ā, affine_A = _affine_surrogates(vec(Ā), u, uset, cache)
    affine_A && !_depends_on(Ā, uset, cache.dependencies) || return nothing
    Ā = reshape(Ā, size(_linear_solve_argument(arguments(L)[1])))
    B, b0, affine_b = _affine_expansion(vec(b̄), u, cache)
    affine_b || return nothing
    solve(rhs) = Symbolics.STerm(
        affine_form_ldiv, Symbolics.SArgsT(
            (
                SU.Const{VartypeT}(unwrap.(Ā)),
                SU.Const{VartypeT}(unwrap.(rhs)),
            )
        );
        type = Vector{Real}, shape = SU.ShapeVecT((1:length(rhs),))
    )
    x0 = solve(b0)
    sol = [wrap(x0[i]) for i in eachindex(b0)]
    for j in eachindex(u)
        all(_iszero_coefficient, view(B, :, j)) && continue
        xj = solve(B[:, j])
        sol .+= [wrap(xj[i]) for i in eachindex(b0)] .* wrap(u[j])
    end
    return unwrap.(sol)
end
