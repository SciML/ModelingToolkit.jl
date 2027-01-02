using ModelingToolkitBase, Test
using ModelingToolkitBase: value, parse_variable, unwrap
using OrderedCollections: OrderedSet
using SymbolicUtils: <ₑ, BasicSymbolic, SymReal
import SymbolicUtils as SU
using Symbolics: VartypeT
using Symbolics

@variables x
@test ModelingToolkitBase.float_type_from_varmap(
    [x => Union{Nothing, BigFloat}[nothing]]
) == BigFloat
@test ModelingToolkitBase.float_type_from_varmap(
    [x => Union{Nothing, Float32}[nothing]]
) == Float32

@parameters α β δ
expr = (((1 / β - 1) + δ) / α)^(1 / (α - 1))
ref = sort([β, δ, α], lt = <ₑ)
sol = sort(Num.(ModelingToolkitBase.get_variables(expr)), lt = <ₑ)
@test all(x -> x isa Num, sol[i] == ref[i] for i in 1:3)
@test all(isequal(sol[i], ref[i]) for i in 1:3)

@testset "collect_expression_vars!" begin
    @independent_variables τ
    @variables X(τ) Y(τ) Z(τ) = α x(τ) z(..) a
    @parameters k_obs k_ratio eps_val p lag tf k
    iv = unwrap(τ)
    integral = Symbolics.Integral(τ in (0, tf))(x)
    outer = Symbolics.Integral(τ in (0, k))
    compound_endpoint = Symbolics.Integral(τ in (0, k - integral))(x)
    complex_expr = a + im * p

    for (expr, expr_iv, unknowns, parameters) in (
            (k_obs + k_ratio * (X + eps_val) + τ, iv, (X,), (k_obs, k_ratio, eps_val)),
            (Y + Z, iv, (Y, Z), (α,)),
            (Differential(τ)(x) + p, iv, (x,), (p,)),
            (z(τ - lag), iv, (z(τ),), (lag,)),
            (integral, iv, (x,), (tf,)),
            (-integral, iv, (x,), (tf,)),
            (k * integral, iv, (x,), (tf, k)),
            (-outer(integral), iv, (x,), (tf, k)),
            (compound_endpoint, iv, (x,), (k, tf)),
            (sin(compound_endpoint), iv, (x,), (k, tf)),
            (complex_expr, nothing, (a,), (p,)),
            ([complex_expr], nothing, (a,), (p,)),
        )
        us = OrderedSet{BasicSymbolic{SymReal}}()
        ps = OrderedSet{BasicSymbolic{SymReal}}()
        ModelingToolkitBase.collect_expression_vars!(us, ps, expr, expr_iv)
        @test issetequal(us, unwrap.(unknowns))
        @test issetequal(ps, unwrap.(parameters))
    end

    @testset "Shared integral endpoints" begin
        allocations = map((6, 12)) do levels
            chain = foldl(1:levels; init = integral) do inner, _
                Symbolics.Integral(τ in (-inner, inner))(x)
            end
            us = OrderedSet{BasicSymbolic{SymReal}}()
            ps = OrderedSet{BasicSymbolic{SymReal}}()
            ModelingToolkitBase.collect_expression_vars!(us, ps, chain, iv)
            @test issetequal(us, [unwrap(x)])
            @test issetequal(ps, [unwrap(tf)])
            @allocated ModelingToolkitBase.collect_expression_vars!(us, ps, chain, iv)
        end
        @test allocations[2] < 10 * allocations[1]
    end

    @testset "Scoped integral endpoints" begin
        @independent_variables t
        @parameters p
        @variables x(t)
        a = Symbolics.Integral(t in (0, LocalScope(p)))(x)
        b = Symbolics.Integral(t in (0, GlobalScope(p)))(x)

        @testset "$order, depth $depth" for (order, expr) in (
                    ("Local scope first", atan(a, b)), ("Global scope first", atan(b, a)),
                ), depth in (0, -1)
            us = OrderedSet{BasicSymbolic{SymReal}}()
            ps = OrderedSet{BasicSymbolic{SymReal}}()
            ModelingToolkitBase.collect_expression_vars!(us, ps, expr, unwrap(t); depth)
            @test issetequal(ps, [unwrap(p)])
        end
    end
end

@parameters γ
s = α => γ
expr = (((1 / β - 1) + δ) / α)^(1 / (α - 1))
sol = ModelingToolkitBase.substitute(expr, s)
new = (((1 / β - 1) + δ) / γ)^(1 / (γ - 1))
@test iszero(sol - new)

# Continuous
using ModelingToolkitBase: isdifferential, collect_differential_variables,
    collect_ivs
@independent_variables t
@variables u(t) y(t)
D = Differential(t)
eq = D(y) ~ u
v = SU.search_variables(eq)
@test v == Set([D(y), u])

ov = collect_differential_variables(eq)
@test ov == Set(Any[y])

aov = ModelingToolkitBase.collect_applied_operators(eq, Differential)
@test aov == Set(Any[D(y)])

ts = collect_ivs([eq])
@test ts == Set([t])

@testset "collect_differential_variables with array variables" begin
    # A derivative of an array variable or of a slice names the array, not its elements.
    # Callers such as `DAEProblem`'s `differential_vars` test membership of the scalar
    # unknowns, so the elements have to be recorded.
    @variables w(t)[1:4]
    Dt = Differential(t)

    whole = collect_differential_variables(Dt(w) ~ w)
    @test whole == Set(Any[unwrap(el) for el in collect(w)])

    sliced = collect_differential_variables(Dt(w[2:3]) ~ w[1:2])
    @test sliced == Set(Any[unwrap(w[2]), unwrap(w[3])])

    # scalar derivatives are unaffected
    @test collect_differential_variables(Dt(w[1]) ~ w[2]) == Set(Any[unwrap(w[1])])

    # and the elements are exactly what a `differential_vars` style membership test needs
    sts = [unwrap(el) for el in collect(w)]
    @test map(Base.Fix2(in, sliced), sts) == [false, true, true, false]

    # a slice of rank 2 records every element, not just the first column
    @variables z(t)[1:3, 1:2]
    twod = collect_differential_variables(Dt(z[1:2, 1:2]) ~ z[1:2, 1:2])
    @test twod == Set(Any[unwrap(z[i, j]) for i in 1:2, j in 1:2])
end

@testset "parse_variable with scalarized arrays" begin
    @variables scalarized_x(t)[1:2]
    @parameters scalarized_p[1:2]
    scalarized_sys = System(
        Equation[], t, collect(scalarized_x), collect(scalarized_p); name = :scalarized
    )
    @test isequal(parse_variable(scalarized_sys, "scalarized_x"), scalarized_x)
    @test isequal(parse_variable(scalarized_sys, "scalarized_x[2]"), scalarized_x[2])
    @test isequal(parse_variable(scalarized_sys, "scalarized_p"), scalarized_p)
    @test isequal(parse_variable(scalarized_sys, "scalarized_p[2]"), scalarized_p[2])
end

@testset "parse_variable with iv: $iv" for iv in [t, only(@independent_variables tt)]
    D = Differential(iv)
    function Lorenz(; name)
        @variables begin
            x(iv)
            y(iv)
            z(iv)
        end
        @parameters begin
            σ
            ρ
            β
        end
        sys = System(
            [
                D(D(x)) ~ σ * (y - x)
                D(y) ~ x * (ρ - z) - y
                D(z) ~ x * y - β * z
            ], iv; name
        )
    end
    function ArrSys(; name)
        @variables begin
            x(iv)[1:2]
        end
        @parameters begin
            p[1:2, 1:2]
        end
        sys = System([D(D(x)) ~ p * x], iv; name)
    end
    function Outer(; name)
        @named 😄 = Lorenz()
        @named arr = ArrSys()
        sys = System(Equation[], iv; name, systems = [😄, arr])
    end

    @mtkcompile sys = Outer()
    for (str, var) in [
            # unicode system, scalar variable
            ("😄.x", sys.😄.x),
            ("😄.x($iv)", sys.😄.x),
            ("😄₊x", sys.😄.x),
            ("😄₊x($iv)", sys.😄.x),
            # derivative
            ("D(😄.x)", D(sys.😄.x)),
            ("D(😄.x($iv))", D(sys.😄.x)),
            ("D(😄₊x)", D(sys.😄.x)),
            ("D(😄₊x($iv))", D(sys.😄.x)),
            ("Differential($iv)(😄.x)", D(sys.😄.x)),
            ("Differential($iv)(😄.x($iv))", D(sys.😄.x)),
            ("Differential($iv)(😄₊x)", D(sys.😄.x)),
            ("Differential($iv)(😄₊x($iv))", D(sys.😄.x)),
            # other derivative
            ("😄.xˍ$iv", D(sys.😄.x)),
            ("😄.x($iv)ˍ$iv", D(sys.😄.x)),
            ("😄₊xˍ$iv", D(sys.😄.x)),
            ("😄₊x($iv)ˍ$iv", D(sys.😄.x)),
            # scalar parameter
            ("😄.σ", sys.😄.σ),
            ("😄₊σ", sys.😄.σ),
            # array variable
            ("arr.x", sys.arr.x),
            ("arr₊x", sys.arr.x),
            ("arr.x($iv)", sys.arr.x),
            ("arr₊x($iv)", sys.arr.x),
            # getindex
            ("arr.x[1]", sys.arr.x[1]),
            ("arr₊x[1]", sys.arr.x[1]),
            ("arr.x($iv)[1]", sys.arr.x[1]),
            ("arr₊x($iv)[1]", sys.arr.x[1]),
            # derivative
            ("D(arr.x($iv))", D(sys.arr.x)),
            ("D(arr₊x($iv))", D(sys.arr.x)),
            ("D(arr.x[1])", D(sys.arr.x[1])),
            ("D(arr₊x[1])", D(sys.arr.x[1])),
            ("D(arr.x($iv)[1])", D(sys.arr.x[1])),
            ("D(arr₊x($iv)[1])", D(sys.arr.x[1])),
            ("Differential($iv)(arr.x($iv))", D(sys.arr.x)),
            ("Differential($iv)(arr₊x($iv))", D(sys.arr.x)),
            ("Differential($iv)(arr.x[1])", D(sys.arr.x[1])),
            ("Differential($iv)(arr₊x[1])", D(sys.arr.x[1])),
            ("Differential($iv)(arr.x($iv)[1])", D(sys.arr.x[1])),
            ("Differential($iv)(arr₊x($iv)[1])", D(sys.arr.x[1])),
            # other derivative
            ("arr.xˍ$iv", D(sys.arr.x)),
            ("arr₊xˍ$iv", D(sys.arr.x)),
            ("arr.xˍ$iv($iv)", D(sys.arr.x)),
            ("arr₊xˍ$iv($iv)", D(sys.arr.x)),
            ("arr.xˍ$iv[1]", D(sys.arr.x[1])),
            ("arr₊xˍ$iv[1]", D(sys.arr.x[1])),
            ("arr.xˍ$iv($iv)[1]", D(sys.arr.x[1])),
            ("arr₊xˍ$iv($iv)[1]", D(sys.arr.x[1])),
            ("arr.x($iv)ˍ$iv", D(sys.arr.x)),
            ("arr₊x($iv)ˍ$iv", D(sys.arr.x)),
            ("arr.x($iv)ˍ$iv[1]", D(sys.arr.x[1])),
            ("arr₊x($iv)ˍ$iv[1]", D(sys.arr.x[1])),
            # array parameter
            ("arr.p", sys.arr.p),
            ("arr₊p", sys.arr.p),
            ("arr.p[1, 2]", sys.arr.p[1, 2]),
            ("arr₊p[1, 2]", sys.arr.p[1, 2]),
        ]
        @test isequal(parse_variable(sys, str), var)
    end
end

@testset "isinitial" begin
    t = ModelingToolkitBase.t_nounits
    @variables x(t) z(t)[1:5]
    @parameters a b c[1:4]
    @test isinitial(Initial(z))
    @test isinitial(Initial(x))
    @test isinitial(Initial(a))
    @test isinitial(Initial(z[1]))
    @test isinitial(Initial(c[4]))
    @test !isinitial(c)
    @test !isinitial(x)
end

@testset "At" begin
    @independent_variables u
    @variables x(t) v(..) w(t)[1:3]
    @parameters y r[1:3]
    @discretes z(u, t)

    @test EvalAt(1)(x) isa Num
    @test isequal(EvalAt(1)(y), y)
    @test_throws ErrorException EvalAt(1)(z)
    @test isequal(EvalAt(1)(v), v(1))
    @test isequal(EvalAt(1)(v(t)), v(1))
    @test isequal(EvalAt(1)(v(2)), v(2))

    arr = EvalAt(1)(w)
    var = EvalAt(1)(w[1])
    @test arr isa Symbolics.Arr
    @test var isa Num

    @test isequal(EvalAt(1)(r), r)
    @test isequal(EvalAt(1)(r[2]), r[2])

    _x = ModelingToolkitBase.unwrap(x)
    @test EvalAt(1)(_x) isa Symbolics.BasicSymbolic
    @test value(only(arguments(EvalAt(1)(_x)))) == 1
    @test EvalAt(1)(D(x)) isa Num
end

@testset "write_possibly_indexed_array! ignores elements of zero-length parents" begin
    t = ModelingToolkitBase.t_nounits
    @variables a(t)[1:0] b(t)[1:2]
    au = value(a)
    bu = value(b)
    dd = ModelingToolkitBase.AtomicArrayDict{ModelingToolkitBase.SymbolicT}()
    ModelingToolkitBase.write_possibly_indexed_array!(
        dd, au[SU.StableIndex([1])],
        ModelingToolkitBase.COMMON_NOTHING, ModelingToolkitBase.COMMON_NOTHING
    )
    @test isempty(dd)
    ModelingToolkitBase.write_possibly_indexed_array!(
        dd, bu[SU.StableIndex([1])],
        ModelingToolkitBase.COMMON_NOTHING, ModelingToolkitBase.COMMON_NOTHING
    )
    @test haskey(dd, bu)
end

@testset "write_possibly_indexed_array! broadcasts scalars to array-shaped keys" begin
    t = ModelingToolkitBase.t_nounits
    @variables a(t)[1:3]
    au = value(a)
    dd = ModelingToolkitBase.AtomicArrayDict{ModelingToolkitBase.SymbolicT}()
    ModelingToolkitBase.write_possibly_indexed_array!(
        dd, au, ModelingToolkitBase.COMMON_FALSE, ModelingToolkitBase.COMMON_NOTHING
    )
    @test haskey(dd, au)
    @test ModelingToolkitBase.unwrap_const(dd[au]) == [false, false, false]
    for i in 1:3
        @test ModelingToolkitBase.get_possibly_indexed(
            dd, au[SU.StableIndex([i])], ModelingToolkitBase.COMMON_NOTHING
        ) === ModelingToolkitBase.COMMON_FALSE
    end
end

@testset "FixpointSubstituter resolves symbolic array indices" begin
    t = ModelingToolkitBase.t_nounits
    D = ModelingToolkitBase.D_nounits
    Sh = ModelingToolkitBase.Shift
    Init = ModelingToolkitBase.Initial
    @variables a(t)[1:3]
    @parameters i::Int
    au = value(a)
    iu = unwrap(i)
    dd = ModelingToolkitBase.AtomicArrayDict{ModelingToolkitBase.SymbolicT}()
    dd[au] = SU.Const{VartypeT}([1.0, 2.0, 3.0])
    dd[iu] = SU.Const{VartypeT}(2)
    wrapper = ModelingToolkitBase.AtomicArrayDictSubstitutionWrapper(dd)
    # Membership callers still see a symbolic-index lookup as missing.
    @test ModelingToolkitBase.get_possibly_indexed(
        dd, au[iu], ModelingToolkitBase.COMMON_NOTHING
    ) === ModelingToolkitBase.COMMON_NOTHING
    subber = Symbolics.FixpointSubstituter{true}(
        wrapper; maxiters = 10, warn_maxiters = false
    )
    @test ModelingToolkitBase.unwrap_const(subber(au[iu])) == 2.0

    # Operator-wrapped keys: `dd[Op(a)]` is already the Op value, so
    # `index_substituted_array` must not re-apply Op (mirrors `_get_stable_index`).
    function check_op(opkey, query)
        ddop = ModelingToolkitBase.AtomicArrayDict{ModelingToolkitBase.SymbolicT}()
        ddop[opkey] = SU.Const{VartypeT}([1.0, 2.0, 3.0])
        ddop[iu] = SU.Const{VartypeT}(2)
        wrap = ModelingToolkitBase.AtomicArrayDictSubstitutionWrapper(ddop)
        sb = Symbolics.FixpointSubstituter{true}(
            wrap; maxiters = 10, warn_maxiters = false
        )
        return ModelingToolkitBase.unwrap_const(sb(query))
    end
    @test check_op(value(D(a)), value(D(a[i]))) == 2.0
    @test check_op(value(Sh(t, 1)(a)), value(Sh(t, 1)(a[i]))) == 2.0
    # `Initial(arr[idx])` rewrites to `Initial(arr)[idx]`; build that form directly
    # because `Initial(a[i])` itself errors when `i` is symbolic.
    init_a = value(Init()(a))
    @test check_op(init_a, init_a[iu]) == 2.0

    # Slice / ArrayOp keys are rejected on both membership and substitution paths;
    # only scalar getindex uses the symbolic-index branch.
    for slice in (au[2:3], au[1:2], au[1:2:3])
        @test_throws ArgumentError ModelingToolkitBase.get_possibly_indexed(
            dd, slice, ModelingToolkitBase.COMMON_NOTHING
        )
        @test_throws ArgumentError ModelingToolkitBase.missingvars(dd, [slice])
        @test_throws ArgumentError get(wrapper, slice, nothing)
        @test_throws ArgumentError subber(slice)
    end
end

@testset "`AtomicArrayDictSubstitutionWrapper` does not scan array values that are calls" begin
    function lookup(n)
        @parameters A[1:n, 1:n] B[1:n, 1:n] C[1:n, 1:n]
        dd = ModelingToolkitBase.AtomicArrayDict{ModelingToolkitBase.SymbolicT}()
        dd[value(C)] = value(A * B)
        wrapper = ModelingToolkitBase.AtomicArrayDictSubstitutionWrapper(dd)
        res = @timed get(wrapper, value(C), nothing)
        return res.value === dd[value(C)], res.bytes
    end
    lookup(2)
    found, bytes = lookup(300)
    @test found
    @test bytes < 10^6
end

@testset "`shift2term` on an already-shifted array variable" begin
    @independent_variables tt
    @variables arr(tt)[1:2]
    Sh = ModelingToolkitBase.Shift
    # the first lowering attaches `VariableUnshifted`, so the second one takes the
    # branch that merges a new key into the existing metadata
    once = ModelingToolkitBase.shift2term(unwrap(Sh(tt, -1)(arr[1])))
    twice = ModelingToolkitBase.shift2term(unwrap(Sh(tt, -1)(once)))
    @test isequal(twice, ModelingToolkitBase.shift2term(unwrap(Sh(tt, -2)(arr[1]))))
end

@testset "write_possibly_indexed_array! with array slices" begin
    Const = ModelingToolkitBase.BSImpl.Const{ModelingToolkitBase.VartypeT}
    for dims in ((5,), (3, 4)), initialized in (false, true)
        @testset "shape=$dims initialized=$initialized" begin
            @variables a[(1:n for n in dims)...]
            arr = value(a)
            indices = length(dims) == 1 ? (2:2:4,) : (1:2, 2:3)
            slice_shape = map(length, indices)
            values = reshape(collect(1.0:prod(slice_shape)), slice_shape)
            initial = initialized ? 10.0 : -1.0
            dd = ModelingToolkitBase.AtomicArrayDict{ModelingToolkitBase.SymbolicT}()
            initialized && (dd[arr] = Const(fill(initial, dims)))
            key = value(a[indices...])
            ModelingToolkitBase.write_possibly_indexed_array!(dd, key, Const(values), Const(-1.0))
            expected = fill(initial, dims)
            expected[indices...] = values
            @test SU.unwrap_const(dd[arr]) == expected
            @test length(dd) == 1
            @variables replacement[(1:n for n in slice_shape)...]
            ModelingToolkitBase.write_possibly_indexed_array!(dd, key, value(replacement), Const(-1.0))
            @test all(isequal.(collect(dd[arr][indices...]), collect(value(replacement))))
            @test isequal(dd[arr][dims...], Const(initial))
        end
    end
end

@testset "`collect_vars!` searches expressions in operator arguments" begin
    using ModelingToolkitBase: collect_vars!, OrderedSet, SymbolicT
    @variables v(t) w(t) z(t) a(t)
    @parameters p
    clk = Clock(0.1)
    a_p = ParentScope(a)
    function cv(eq; depth = 0)
        us = OrderedSet{SymbolicT}()
        ps = OrderedSet{SymbolicT}()
        collect_vars!(us, ps, eq, unwrap(t); depth)
        return collect(us), collect(ps)
    end

    # All operators use the same code path. Thus, `Hold` is sufficient
    # to test an argument that is an expression. The order of the terms
    # in an expression can change between Julia versions. Thus, compare
    # the unknowns as sets.
    us, ps = cv(y ~ Hold(p * v + w))
    @test issetequal(us, [y, v, w])
    @test isequal(ps, [p])
    # An operator in the argument of an operator
    us, ps = cv(y ~ Sample(clk)(Hold(v + w)))
    @test issetequal(us, [y, v, w])
    @test isempty(ps)
    # Scoped variables in an argument
    @test isequal(cv(y ~ Hold(a_p + v)), ([y, v], []))
    @test isequal(cv(y ~ Hold(a_p + v); depth = 1), ([a], []))
    # The variables in operator arguments come after the other variables.
    @test isequal(cv(D(y) + z ~ 0), ([z, y], []))

    @named sys = System([y ~ Sample(clk)(v + w)], t)
    @test issetequal(unknowns(sys), [y, v, w])
end

@testset "`collect_vars!` does not add per-integral allocations" begin
    @independent_variables it
    @variables ix(it)
    @parameters ip
    iv = unwrap(it)
    p_sym = unwrap(ip)
    x_sym = unwrap(ix)
    num_int = unwrap(Symbolics.Integral(it in (0, 1))(ix))
    sym_int = unwrap(Symbolics.Integral(it in (0, ip))(ix))
    num_op = ModelingToolkitBase.operation(num_int)

    function measure_collect(f::F, us, ps, arg, iv; repeats = 100) where {F}
        for _ in 1:3
            empty!(us)
            empty!(ps)
            f(us, ps, arg, iv)
        end
        total = 0
        for _ in 1:repeats
            empty!(us)
            empty!(ps)
            total += @allocated f(us, ps, arg, iv)
        end
        return total
    end

    us = OrderedSet{ModelingToolkitBase.SymbolicT}()
    ps = OrderedSet{ModelingToolkitBase.SymbolicT}()

    cv_op(us, ps, ex, iv) = ModelingToolkitBase.collect_vars!(us, ps, ex, iv)
    cv_nobounds(us, ps, ex, iv) = ModelingToolkitBase._collect_vars!(
        us, ps, ex, iv, SU.Operator; depth = 0, integral_bounds = false
    )
    cib_op(us, ps, op, iv) = ModelingToolkitBase.collect_integral_bounds!(
        us, ps, op, iv, SU.Operator; depth = 0
    )

    @test measure_collect(cib_op, us, ps, num_op, iv) == 0

    num_allocs = measure_collect(cv_op, us, ps, num_int, iv)
    @test issetequal(us, [x_sym])
    @test isempty(ps)
    @test num_allocs == measure_collect(cv_nobounds, us, ps, num_int, iv)

    sym_allocs = measure_collect(cv_op, us, ps, sym_int, iv)
    @test issetequal(us, [x_sym])
    @test issetequal(ps, [p_sym])
    @test sym_allocs == measure_collect(cv_nobounds, us, ps, sym_int, iv) +
        measure_collect(cv_op, us, ps, p_sym, iv)
end
