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

  - `f`: vector of the drift terms, of the same length as `eqs`.
  - `g`: matrix of size `(length(eqs), length(inputs))`.

The right-hand sides may contain

  - conditional expressions `ifelse(c, a, b)` whose condition `c` does not depend on the
    inputs, where `a` and `b` are affine in the inputs, and
  - elements of the solution `A \\ b` of a linear system of equations, which `mtkcompile`
    generates for a strongly connected component of algebraic equations that is linear in
    its variables (`inline_linear_sccs = true`), where `A` does not depend on the inputs
    and `b` is affine in the inputs. The solution is decomposed as
    `A \\ b₀ + (A \\ B) u`, where `b = b₀ + B u`.

An `ArgumentError` is thrown if an equation is not of the form `D(x) ~ F(x, u)` or if a
right-hand side is not affine in the inputs.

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
    eqs = Equation[e for eq in eqs for e in _scalarized(eq)]
    rhss = map(eqs) do eq
        _is_derivative_term(unwrap(eq.lhs)) || throw(
            ArgumentError(
                "The left-hand side of every equation must be a derivative of a variable, `D(x) ~ F(x, u)`; got `$(eq)`."
            )
        )
        unwrap(Symbolics.scalarize(eq.rhs))
    end
    u = SymbolicT[unwrap(e) for v in inputs for e in _scalarized(v)]
    g, f, affine = _affine_expansion(rhss, u, Dict{Any, Any}())
    affine || throw(ArgumentError("The equations are not affine in the inputs."))
    return wrap.(f), wrap.(g)
end

function _scalarized(x)
    s = Symbolics.scalarize(x)
    return s isa AbstractArray ? vec(s) : [s]
end

function _is_derivative_term(ex)
    iscall(ex) && operation(ex) isa Differential || return false
    arg = only(arguments(ex))
    return _is_derivative_term(arg) || MTKBase.isvariable(arg)
end

# Whether `ex` depends on a variable in `uset`. The arguments of an inlined linear system of
# equations are arrays wrapped in an allocator, which are searched element by element.
function _depends_on(ex, uset)
    ex = unwrap(ex)
    ex isa AbstractArray && return any(e -> _depends_on(e, uset), ex)
    ex isa SymbolicT || return false
    ex in uset && return true
    if _is_linear_solve(ex)
        return any(a -> _depends_on(_linear_solve_argument(a), uset), arguments(ex))
    end
    SU.isconst(ex) && return _depends_on(SU.unwrap_const(ex), uset)
    iscall(ex) || return false
    return any(a -> _depends_on(a, uset), arguments(ex))
end

function _is_linear_solve(ex)
    return iscall(ex) && operation(ex) === MTKTearing.INLINE_LINEAR_SCC_OP
end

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
`cache` holds the decompositions of inlined linear systems of equations.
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
    A, f = Symbolics.semilinear_form(wrap.(exprs), wrap.(u))
    A = Matrix{Num}(A)
    affine = affine && !_depends_on(f, uset) && !_depends_on(A, uset)
    return A, f, affine
end

# Replace the subexpressions of `exprs` that `semilinear_form` does not decompose by
# expressions that are explicitly affine in `u`: the elements of inlined linear systems of
# equations, and conditional expressions whose condition does not depend on `u`. `affine`
# is false if such a subexpression is not affine in `u`.
function _affine_surrogates(exprs, u, uset, cache)
    subs = Dict{Any, Any}()
    affine = Ref(true)
    function visit(ex)
        iscall(ex) || return
        haskey(subs, ex) && return
        op = operation(ex)
        args = arguments(ex)
        if op === getindex && _is_linear_solve(args[1])
            sol = get!(() -> _linear_solve_affine(args[1], u, uset, cache), cache, args[1])
            i = SU.unwrap_const(args[2])
            if sol === nothing || !(i isa Integer)
                affine[] = false
            else
                subs[ex] = sol[i]
            end
            return
        elseif op === ifelse && !_depends_on(args[1], uset) && _depends_on(ex, uset)
            A, f, ok = _affine_expansion([unwrap(args[2]), unwrap(args[3])], u, cache)
            if ok
                c = wrap(args[1])
                acc = ifelse(c, f[1], f[2])
                for j in eachindex(u)
                    _iszero_coefficient(A[1, j]) && _iszero_coefficient(A[2, j]) && continue
                    acc += ifelse(c, A[1, j], A[2, j]) * wrap(u[j])
                end
                subs[ex] = unwrap(acc)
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
    T = promote_type(eltype(A), eltype(b))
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
    affine_A && !_depends_on(Ā, uset) || return nothing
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
