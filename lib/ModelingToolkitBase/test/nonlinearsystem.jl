using ModelingToolkitBase, StaticArrays, LinearAlgebra
using Symbolics: hessian_sparsity
using DiffEqBase, SparseArrays
using Test
using NonlinearSolve
using ForwardDiff
using SymbolicIndexingInterface
using ModelingToolkitBase: value
using ModelingToolkitBase: get_default_or_guess, MTKParameters
import SymbolicUtils as SU
using Symbolics: VartypeT, unwrap

missing_guess_value = if @isdefined(ModelingToolkit)
    MissingGuessValue.Error()
else
    MissingGuessValue.Constant(1.0)
end

canonequal(a, b) = isequal(simplify(a), simplify(b))

# Define some variables
@parameters σ ρ β
@constants h = 1
@variables x y z

function test_nlsys_inference(name, sys, vs, ps)
    return @testset "NonlinearSystem construction: $name" begin
        @test Set(unknowns(sys)) == Set(value.(vs))
        @test Set(parameters(sys)) == Set(value.(ps))
    end
end

# Define a nonlinear system
eqs = [
    0 ~ σ * (y - x) * h,
    0 ~ x * (ρ - z) - y,
    0 ~ x * y - β * z,
]
@named ns = System(eqs, [x, y, z], [σ, ρ, β, h], initial_conditions = Dict(x => 2))
ns2 = eval(toexpr(ns))
@test issetequal(equations(ns), equations(ns2))
@test issetequal(unknowns(ns), unknowns(ns2))
@test issetequal(parameters(ns), parameters(ns2))
test_nlsys_inference("standard", ns, (x, y, z), (σ, ρ, β, h))
@test begin
    f = generate_rhs(ns, expression = Val{false})[2]
    du = [0.0, 0.0, 0.0]
    f(du, [1, 2, 3], [1, 2, 3, 1])
    du ≈ [1, -3, -7]
end

# Now nonlinear system with only variables
@variables x y z
@parameters σ ρ β

# Define a nonlinear system
eqs = [
    0 ~ σ * (y - x),
    y ~ x * (ρ - z),
    β * z ~ x * y,
]
@named ns = System(eqs, [x, y, z], [σ, ρ, β])
jac = calculate_jacobian(ns)
@testset "nlsys jacobian" begin
    @test canonequal(jac[1, 1], σ * -1)
    @test canonequal(jac[1, 2], σ)
    @test canonequal(jac[1, 3], SU.Const{VartypeT}(0))
    @test canonequal(jac[2, 1], ρ - z)
    @test canonequal(jac[2, 2], SU.Const{VartypeT}(-1))
    @test canonequal(jac[2, 3], x * -1)
    @test canonequal(jac[3, 1], y)
    @test canonequal(jac[3, 2], x)
    @test canonequal(jac[3, 3], -1 * β)
end

# Intermediate calculations
a = y - x
# Define a nonlinear system
eqs = [
    0 ~ σ * a * h,
    0 ~ x * (ρ - z) - y,
    0 ~ x * y - β * z,
]
@named ns = System(eqs, [x, y, z], [σ, ρ, β, h])
ns = complete(ns)
nlsys_func = generate_rhs(ns)
nf = NonlinearFunction(ns)
jac = calculate_jacobian(ns)

@test ModelingToolkitBase.jacobian_sparsity(ns).colptr == sparse(Num.(jac)).colptr
@test ModelingToolkitBase.jacobian_sparsity(ns).rowval == sparse(Num.(jac)).rowval

jac = generate_jacobian(ns)

sH = calculate_hessian(ns)
@test getfield.(hessian_sparsity(ns), :colptr) ==
    getfield.(sparse.(sH), :colptr)
@test getfield.(hessian_sparsity(ns), :rowval) ==
    getfield.(sparse.(sH), :rowval)

prob = NonlinearProblem(ns, [x => 1.0, y => 1.0, z => 1.0, σ => 1.0, ρ => 1.0, β => 1.0])
@test prob.f.sys === ns
sol = solve(prob, NewtonRaphson())
@test sol.u[1] ≈ sol.u[2]

prob = NonlinearProblem(
    ns, [x => 1.0, y => 1.0, z => 1.0, σ => 1.0, ρ => 1.0, β => 1.0], jac = true
)
@test_nowarn solve(prob, NewtonRaphson())

@variables u F s a
eqs1 = [
    0 ~ σ * (y - x) * h + F,
    0 ~ x * (ρ - z) - u,
    0 ~ x * y - β * z,
    0 ~ x + y - z - u,
]

lorenz = name -> System(eqs1, [x, y, z, u, F], [σ, ρ, β, h], name = name)
lorenz1 = lorenz(:lorenz1)
@test_throws ArgumentError NonlinearProblem(complete(lorenz1), zeros(4))
lorenz2 = lorenz(:lorenz2)
@named connected = System(
    [
        s ~ a + lorenz1.x
        lorenz2.y ~ s * h
        lorenz1.F ~ lorenz2.u
        lorenz2.F ~ lorenz1.u
    ],
    [s, a], [h],
    systems = [lorenz1, lorenz2]
)
if @isdefined(ModelingToolkit)
    @test_nowarn alias_elimination(connected)
end

# system promotion
using OrdinaryDiffEq
@independent_variables t
D = Differential(t)
@named subsys = convert_system_indepvar(lorenz1, t)
@named sys = System([D(subsys.x) ~ subsys.x + subsys.x], t, systems = [subsys])
sys = mtkcompile(sys)
u0 = [subsys.x => 1]
prob = ODEProblem(sys, [u0; [subsys.σ => 1, subsys.ρ => 2, subsys.β => 3]], (0, 1.0); guesses = [subsys.y => 1], missing_guess_value)
sol = solve(prob, FBDF(), reltol = 1.0e-7, abstol = 1.0e-7)
@test sol[subsys.x] + sol[subsys.y] - sol[subsys.z] ≈ sol[subsys.u] atol = 1.0e-7
if @isdefined(ModelingToolkit)
    @test_throws ArgumentError convert_system_indepvar(sys, t)
end

@parameters σ ρ β
@variables x y z

# Define a nonlinear system
eqs = [
    0 ~ σ * (y - x),
    0 ~ x * (ρ - z) - y,
    0 ~ x * y - β * z * h,
]
@named ns = System(eqs, [x, y, z], [σ, ρ, β, h])
np = NonlinearProblem(
    complete(ns), [x => 0, y => 0, z => 0, σ => 1, ρ => 2, β => 3], jac = true, sparse = true
)
@test calculate_jacobian(ns, sparse = true) isa SparseMatrixCSC

# issue #819
@testset "Combined system name collisions" begin
    function makesys(name)
        @parameters a
        @variables x f

        System([0 ~ -a * x + f], [x, f], [a]; name)
    end

    function issue819()
        sys1 = makesys(:sys1)
        sys2 = makesys(:sys1)
        @test_throws ModelingToolkitBase.NonUniqueSubsystemsError System(
            [sys2.f ~ sys1.x, sys1.f ~ 0], [], [],
            systems = [sys1, sys2], name = :foo
        )
    end
    issue819()
end

# issue #1115
@testset "Extending a NonlinearSystem with no iv" begin
    @parameters a b
    @variables x y
    eqs1 = [
        0 ~ a * x,
    ]
    eqs2 = [
        0 ~ b * y,
    ]

    @named sys1 = System(eqs1, [x], [a])
    @named sys2 = System(eqs2, [y], [b])
    @named sys3 = extend(sys1, sys2)

    @test isequal(
        union(Set(parameters(sys1)), Set(parameters(sys2))),
        Set(parameters(sys3))
    )
    @test isequal(union(Set(unknowns(sys1)), Set(unknowns(sys2))), Set(unknowns(sys3)))
    @test isequal(union(Set(equations(sys1)), Set(equations(sys2))), Set(equations(sys3)))
end

# observed variable handling
@independent_variables t
@parameters τ
@variables x(t) RHS(t)
@named fol = System(
    [0 ~ (1 - x * h) / τ], [x], [τ];
    observed = [RHS ~ (1 - x) / τ]
)
@test isequal(RHS, @nonamespace fol.RHS)
RHS2 = RHS
@unpack RHS = fol
@test isequal(RHS, RHS2)

# issue #1358
if @isdefined(ModelingToolkit)
    @independent_variables t
    @variables v1(t) v2(t) i1(t) i2(t)
    eq = [
        v1 ~ sin(2pi * t * h)
        v1 - v2 ~ i1
        v2 ~ i2
        i1 ~ i2
    ]
    @named sys = System(eq, t)
    @test length(equations(mtkcompile(sys))) == 0
end

@testset "Remake" begin
    @parameters a = 1.0 b = 1.0 c = 1.0
    @constants h = 1
    @variables x y z

    eqs = [
        0 ~ a * (y - x) * h,
        0 ~ x * (b - z) - y,
        0 ~ x * y - c * z,
    ]
    @named sys = System(eqs, [x, y, z], [a, b, c, h], initial_conditions = Dict(x => 2.0))
    sys = complete(sys)
    prob = NonlinearProblem(sys, unknowns(sys) .=> ones(length(unknowns(sys))))

    prob_ = remake(prob, u0 = [1.0, 2.0, 3.0], p = [a => 1.1, b => 1.2, c => 1.3])
    @test prob_.u0 == [1.0, 2.0, 3.0]
    initials = unknowns(sys) .=> [1.0, 2.0, 3.0]
    @test prob_.p == MTKParameters(sys, [a => 1.1, b => 1.2, c => 1.3, initials...])

    prob_ = remake(prob, u0 = Dict(y => 2.0), p = Dict(a => 2.0))
    @test prob_.u0 == [1.0, 2.0, 1.0]
    initials = [x => 1.0, y => 2.0, z => 1.0]
    @test prob_.p == MTKParameters(sys, [a => 2.0, b => 1.0, c => 1.0, initials...])
end

@testset "Observed function generation without parameters" begin
    @variables x y z

    eqs = [
        0 ~ x + sin(y),
        0 ~ z - cos(x),
        0 ~ x * y,
    ]
    @named ns = System(eqs, [x, y, z], [])
    ns = complete(ns)
    vs = [unknowns(ns); parameters(ns)]
    ss_mtk = mtkcompile(ns)
    prob = NonlinearProblem(ss_mtk, vs .=> 1.0)
    sol = solve(prob)
    @test_nowarn sol[unknowns(ns)]
end

# Issue#2625
@parameters p d
@variables X(t)
alg_eqs = [0 ~ p - d * X]

sys = @test_nowarn System(alg_eqs; name = :name)
@test isequal(only(unknowns(sys)), X)
@test issetequal(parameters(sys), [p, d])

# Over-determined sys
if @isdefined(ModelingToolkit)
    @variables u1 u2
    @parameters u3 u4
    eqs = [u3 ~ u1 + u2, u4 ~ 2 * (u1 + u2), u3 + u4 ~ 3 * (u1 + u2)]
    @named ns = System(eqs, [u1, u2], [u3, u4])
    sys = mtkcompile(ns; fully_determined = false)
    @test length(unknowns(sys)) == 1
end

# Conservative
if @isdefined(ModelingToolkit)
    @variables X(t)
    alg_eqs = [1 ~ 2X]
    @named ns = System(alg_eqs)
    sys = mtkcompile(ns)
    @test length(equations(sys)) == 0
    sys = mtkcompile(ns; conservative = true)
    @test length(equations(sys)) == 1
end

# https://github.com/SciML/ModelingToolkit.jl/issues/2858
@testset "Jacobian/Hessian with observed equations that depend on unknowns" begin
    @variables x y z
    @parameters σ ρ β
    eqs = [
        0 ~ σ * (y - x)
        0 ~ x * y - β * z
    ]
    obs = [
        y ~ x * (ρ - z),
    ]
    guesses = [x => 1.0, z => 0.0]
    ps = [σ => 10.0, ρ => 26.0, β => 8 / 3]
    @named ns = System(eqs, [x, z], [σ, ρ, β]; observed = obs)
    ns = complete(ns)

    @test isequal(
        calculate_jacobian(ns), [
            (-1 - z + ρ) * σ -x * σ
            2x * (-z + ρ) -β - (x^2)
        ]
    )
    # solve without analytical jacobian
    prob = NonlinearProblem(ns, [guesses; ps])
    sol = solve(prob, NewtonRaphson())
    @test sol.retcode == ReturnCode.Success

    # solve with analytical jacobian
    prob = NonlinearProblem(ns, [guesses; ps], jac = true)
    sol = solve(prob, NewtonRaphson())
    @test sol.retcode == ReturnCode.Success

    # system that contains a chain of observed variables when simplified
    @variables x y z
    eqs = [
        0 ~ y - z,
    ]
    obs = [
        y ~ x
        z ~ (x^2 + y) / (-2)
    ]
    @named ns = System(eqs, [x], []; observed = obs) # solve for y with observed chain z -> y -> x
    ns = complete(ns)
    mtkjac = expand.(calculate_jacobian(ns))
    jac1 = unwrap.([3 // 2 + x;;])
    @test isequal(mtkjac, jac1)
    mtkhess = calculate_hessian(ns)
    hess1 = [Num[1;;]]
    @test isequal(mtkhess, hess1)
    prob = NonlinearProblem(ns, [x => -4.0]) # give guess < -3 to reach -3
    sol = solve(prob, NewtonRaphson())
    @test sol[x] ≈ sol[y] ≈ sol[z] ≈ -3
end

@testset "Passing `nothing` to `u0`" begin
    @variables x = 1
    @mtkcompile sys = System([0 ~ x^2 - x^3 + 3])
    prob = @test_nowarn NonlinearProblem(sys, nothing)
    @test_nowarn solve(prob)
end

@testset "System of linear equations with vector variable" begin
    # 1st example in https://en.wikipedia.org/w/index.php?title=System_of_linear_equations&oldid=1247697953
    @variables x[1:3]
    A = [
        3 2 -1
        2 -2 4
        -1 1 / 2 -1
    ]
    b = [1, -2, 0]
    @named sys = System(A * x ~ b, [x], [])
    sys = mtkcompile(sys)
    prob = NonlinearProblem(sys, unknowns(sys) .=> 0.0)
    sol = solve(prob)
    @test all(sol[x] .≈ A \ b)
end

if @isdefined(ModelingToolkit)
    @testset "resid_prototype when system has no unknowns and an equation" begin
        @variables x
        @parameters p
        @named sys = System([x ~ 1, x^2 - p ~ 0])
        for sys in [
                mtkcompile(sys, fully_determined = false),
                mtkcompile(sys, fully_determined = false, split = false),
            ]
            @test length(equations(sys)) == 1
            @test length(unknowns(sys)) == 0
            T = typeof(ForwardDiff.Dual(1.0))
            prob = NonlinearProblem(sys, [p => ForwardDiff.Dual(1.0)]; check_length = false)
            @test prob.f(Float64[], prob.p) isa Vector{T}
            @test prob.f.resid_prototype isa Vector{T}
            @test_nowarn solve(prob)
        end
    end
end

@testset "IntervalNonlinearProblem" begin
    @variables x
    @parameters p
    @named nlsys = System([0 ~ x * x - p])

    for sys in [complete(nlsys), complete(nlsys; split = false)]
        prob = IntervalNonlinearProblem(sys, (0.0, 2.0), [p => 1.0])
        sol = @test_nowarn solve(prob, ITP())
        @test SciMLBase.successful_retcode(sol)
        @test_nowarn IntervalNonlinearProblem(
            sys, (0.0, 2.0), [p => 1.0]; expression = Val{true}
        )
    end

    @variables y
    @mtkcompile sys = System([0 ~ x * x - p * x + p, 0 ~ x * y + p])
    @test_throws ["single unknown"] IntervalNonlinearProblem(sys, (0.0, 1.0))
    @test_throws ["single unknown"] IntervalNonlinearFunction(sys)
    @test_throws ["single unknown"] IntervalNonlinearProblem(
        sys, (0.0, 1.0); expression = Val{true}
    )
    @test_throws ["single unknown"] IntervalNonlinearFunction(
        sys; expression = Val{true}
    )
end

@testset "Vector parameter used unscalarized and partially scalarized" begin
    @variables x y
    @parameters p[1:2] (f::Function)(..)

    @mtkcompile sys = System([x^2 - p[1]^2 ~ 0, y^2 ~ f(p)])
    @test !any(isequal(p[1]), parameters(sys))
    @test is_parameter(sys, p)
end

@testset "Can convert from `System`" begin
    @variables x(t) y(t)
    @parameters p q r
    @named sys = System(
        [D(x) ~ p * x^3 + q, 0 ~ -y + q * x - r], t;
        initial_conditions = [x => 1.0], bindings = [p => missing, r => 3p], guesses = [p => 1.0],
        initialization_eqs = [p^3 + q^3 ~ 4r]
    )
    nlsys = NonlinearSystem(sys)
    nlsys = complete(nlsys)
    @test value(initial_conditions(nlsys)[x]) == 1.0
    @test value(bindings(nlsys)[p]) === missing
    @test isequal(bindings(nlsys)[r], 3p)
    @test isinf(value(bindings(nlsys)[t]))
    @test length(guesses(nlsys)) == 1
    @test value(guesses(nlsys)[p]) == 1.0
    @test length(initialization_equations(nlsys)) == 1
    @test length(equations(nlsys)) == 2
    @test all(iszero, [value(eq.lhs) for eq in equations(nlsys)])
    @test nameof(nlsys) == nameof(sys)
    @test ModelingToolkitBase.iscomplete(nlsys)

    sys1 = complete(sys; split = false)
    nlsys = NonlinearSystem(sys1)
    @test ModelingToolkitBase.iscomplete(nlsys)
    @test !ModelingToolkitBase.is_split(nlsys)

    sys2 = complete(sys)
    nlsys = NonlinearSystem(sys2)
    @test ModelingToolkitBase.iscomplete(nlsys)
    @test ModelingToolkitBase.is_split(nlsys)

    sys3 = mtkcompile(sys)
    nlsys = NonlinearSystem(sys3)
    if @isdefined(ModelingToolkit)
        @test length(equations(nlsys)) == length(ModelingToolkitBase.observed(nlsys)) == 1
    end

    prob = NonlinearProblem(sys3, [y => 1.0, q => 2.0])
    @test prob.f.initialization_data.initializeprobmap === nothing
    sol = solve(prob)
    @test SciMLBase.successful_retcode(sol)
    @test sol.ps[p^3 + q^3] ≈ sol.ps[4r] atol = 1.0e-10

    @testset "Differential inside expression also substituted" begin
        @named sys = System([0 ~ y * D(x) + x^2 - p, 0 ~ x * D(y) + y * p], t)
        nlsys = NonlinearSystem(sys)
        vs = SU.search_variables(equations(nlsys))
        @test !in(D(x), vs)
        @test !in(D(y), vs)
    end
end

@testset "NonlinearSystem conversion: invalidated bindings graph" begin
    # https://github.com/SciML/ModelingToolkit.jl/issues/5162
    @independent_variables t
    D = Differential(t)
    @variables x(t) y(t)
    @parameters p q r
    @named sys = System(
        [D(x) ~ p * x^3 + q, 0 ~ -y + q * x - r], t;
        bindings = [r => 3p]
    )
    # `complete(flatten = false)` invalidates `parameter_bindings_graph`, but bound
    # parameters remain in `ps`; `bound_parameters` must not be called on it.
    csys = complete(sys; flatten = false)
    @test ModelingToolkitBase.iscomplete(csys)
    @test ModelingToolkitBase.get_parameter_bindings_graph(csys) === nothing
    nlsys = NonlinearSystem(csys)
    @test ModelingToolkitBase.iscomplete(nlsys)
    @test r in ModelingToolkitBase.bound_parameters(nlsys)
end

@testset "NonlinearSystem conversion: initialization equation translation" begin
    # https://github.com/SciML/ModelingToolkit.jl/issues/5162
    @independent_variables t
    D = Differential(t)
    @variables x(t) y(t)
    @parameters p
    @named sys = System(
        [D(x) ~ p * x, D(y) ~ x + y], t;
        initialization_eqs = [
            x ~ 1.0, x + y ~ p, Initial(y) ~ 2.0, D(x) ~ 0, Initial(D(y)) ~ 0,
        ]
    )
    nlsys = NonlinearSystem(sys)
    ieqs = initialization_equations(nlsys)
    # Unknowns wrap in `Initial`, already-`Initial` terms pass through, and
    # derivatives collapse to trivially-true equations which are dropped.
    @test isequal(ieqs, [Initial(x) ~ 1.0, Initial(x) + Initial(y) ~ p, Initial(y) ~ 2.0])
end

@testset "NonlinearSystem conversion: array initialization equation translation" begin
    @independent_variables t
    D = Differential(t)
    @variables y(t)[1:2] z(t)
    @parameters p
    @named sys = System(
        [D(y[1]) ~ 1 - y[1], D(y[2]) ~ y[1] - y[2]], t, [y], [p];
        initialization_eqs = [
            D(y[1]) ~ 0,
            y[1] + y[2] ~ p,
            D(D(y[1])) + y[1] ~ 1,
            Initial(D(D(y[1]))) + y[2] ~ 2,
        ]
    )
    nlsys = NonlinearSystem(sys)
    ieqs = initialization_equations(nlsys)
    # Only one element's first derivative is set. Element derivatives of any order are
    # zero at steady state, while array elements in algebraic constraints initialize as
    # element values.
    @test length(ieqs) == 3
    @test any(eq -> canonequal(eq, Initial(y[1]) + Initial(y[2]) ~ p), ieqs)
    @test any(eq -> canonequal(eq, Initial(y[1]) ~ 1), ieqs)
    @test any(eq -> canonequal(eq, Initial(y[2]) ~ 2), ieqs)

    # A declared unknown whose name looks like a generated derivative is still
    # that unknown, both bare and inside `Initial`.
    @variables x(t) xˍtt(t) yˍtt(t)[1:2]
    scalar_collision_sys = System(
        Equation[], t, [x, xˍtt], []; name = :scalar_collision,
        initialization_eqs = [xˍtt ~ 3, Initial(xˍtt) ~ 4]
    )
    scalar_collision_ieqs = initialization_equations(NonlinearSystem(scalar_collision_sys))
    @test length(scalar_collision_ieqs) == 2
    @test any(eq -> canonequal(eq, Initial(xˍtt) ~ 3), scalar_collision_ieqs)
    @test any(eq -> canonequal(eq, Initial(xˍtt) ~ 4), scalar_collision_ieqs)

    array_collision_sys = System(
        Equation[], t, [y, yˍtt], []; name = :array_collision,
        initialization_eqs = [yˍtt ~ [3, 4], Initial(yˍtt) ~ [5, 6]]
    )
    array_collision_ieqs = initialization_equations(NonlinearSystem(array_collision_sys))
    @test length(array_collision_ieqs) == 2
    @test any(eq -> canonequal(eq, Initial(yˍtt) ~ [3, 4]), array_collision_ieqs)
    @test any(eq -> canonequal(eq, Initial(yˍtt) ~ [5, 6]), array_collision_ieqs)

    # The same holds for a declared parameter.
    @discretes xˍttt(t) yˍttt(t)[1:2]
    parameter_collision_sys = System(
        [D(x) ~ -x], t, [x, y], [xˍttt, yˍttt]; name = :parameter_collision,
        initialization_eqs = [x ~ xˍttt, y ~ yˍttt]
    )
    parameter_collision_ieqs = initialization_equations(NonlinearSystem(parameter_collision_sys))
    @test length(parameter_collision_ieqs) == 2
    @test any(eq -> canonequal(eq, Initial(x) ~ xˍttt), parameter_collision_ieqs)
    @test any(eq -> canonequal(eq, Initial(y) ~ yˍttt), parameter_collision_ieqs)

    # Whole-array derivatives of any order are zero arrays.
    whole_array_sys = System(
        Equation[], t, [y], []; name = :whole_array,
        initialization_eqs = [Initial(D(D(y))) ~ [0, 0], D(D(y)) + y ~ [1, 2]]
    )
    whole_array_ieqs = initialization_equations(NonlinearSystem(whole_array_sys))
    @test length(whole_array_ieqs) == 1
    @test all(
        canonequal.(Symbolics.scalarize(only(whole_array_ieqs)), [Initial(y[1]) ~ 1, Initial(y[2]) ~ 2])
    )

    invalid_sys = complete(
        System(
            [D(y[1]) ~ 1 - y[1], D(y[2]) ~ y[1] - y[2]], t, [y], [];
            name = :invalid, initialization_eqs = [z ~ 1]
        )
    )
    invalid_nlsys = NonlinearSystem(invalid_sys)
    @test_throws ["only contain parameters", "z(t)"] ModelingToolkitBase.generate_initializesystem(
        invalid_nlsys; time_dependent_init = false, op = Dict(y => [0.5, 0.5])
    )
end

@testset "NonlinearSystem conversion: hierarchical bindings" begin
    @independent_variables t
    D = Differential(t)
    @variables x(t) u(t)
    @parameters p q
    @named inner = System([D(u) ~ q - u], t, [u], [q]; bindings = [q => 2.0])
    sys = System(
        [D(x) ~ p * inner.u - x], t, [x], [p]; name = :outer, systems = [inner]
    )
    nlsys = NonlinearSystem(sys)
    # The subsystem's `q` binding is namespaced onto the parent, and `t => Inf` is
    # only bound once - either mistake trips `no_override_merge!` here.
    binds = ModelingToolkitBase.bindings(nlsys)
    @test isequal(value(binds[t]), Inf)
    @test isequal(value(binds[inner.q]), 2.0)
end

@testset "NonlinearSystem conversion: variable bindings become initial conditions" begin
    @independent_variables t
    D = Differential(t)
    @parameters p z0
    @variables x(t) z(t) = z0
    # `z`'s default lives in `bindings` of the time-dependent system, where it is
    # enforced during initialization. A time-independent system cannot enforce it,
    # so the conversion moves it to `initial_conditions`.
    sys = complete(
        System([D(x) ~ p - x, D(z) ~ p - z], t, [x, z], [p, z0]; name = :sys)
    )
    nlsys = NonlinearSystem(sys)
    ics = ModelingToolkitBase.initial_conditions(nlsys)
    @test isequal(ics[z], z0)
    @test !haskey(ModelingToolkitBase.bindings(nlsys), z)
end

@testset "NonlinearSystem conversion: array-element derivatives are zeroed" begin
    @independent_variables t
    D = Differential(t)
    @variables x(t)[1:2] y(t)
    eqs = [D(x[1]) ~ -x[1] + y, D(x[2]) ~ -2x[2] + x[1], 0 ~ y - 1.0 + x[2]]
    sys = complete(System(eqs, t, [x, y], []; name = :A))
    nlsys = NonlinearSystem(sys)
    @test length(equations(nlsys)) == 3
    for eq in equations(nlsys)
        @test isempty(ModelingToolkitBase.collect_applied_operators(eq, Differential))
    end
    compiled = mtkcompile(nlsys)
    @test !is_time_dependent(compiled)
    # Steady state from D≡0: y = x[1] = 2x[2] and y + x[2] = 1 ⇒ x[2]=1/3.
    prob = NonlinearProblem(compiled, [x[1] => 0.0, x[2] => 0.0, y => 0.0])
    sol = solve(prob)
    @test SciMLBase.successful_retcode(sol)
    @test sol[x[1]] ≈ 2 / 3 atol = 1.0e-10
    @test sol[x[2]] ≈ 1 / 3 atol = 1.0e-10
    @test sol[y] ≈ 2 / 3 atol = 1.0e-10
end

@testset "NonlinearSystem conversion: whole-array derivative" begin
    @independent_variables t
    @variables x(t)[1:2]
    D = Differential(t)
    @named sys = System([D(x) ~ [1.0, 2.0] .- x], t, [x], [])
    eq = only(equations(NonlinearSystem(complete(sys))))
    @test isequal(eq.lhs, SU.Const{VartypeT}(zeros(2)))
end

@testset "NonlinearSystem conversion: unknown-shape array unknown" begin
    @independent_variables t
    D = Differential(t)
    @variables q(t) z(t)::Vector{Real}
    sys = System([D(q) ~ 1 - q, z[1] ~ q, z[2] ~ 2q], t, [q, z], []; name = :mixed)
    nlsys = NonlinearSystem(sys)
    @test !is_time_dependent(nlsys)
    @test length(equations(nlsys)) == 3
    for eq in equations(nlsys)
        @test isempty(ModelingToolkitBase.collect_applied_operators(eq, Differential))
    end
end

@testset "NonlinearSystem conversion: connectors" begin
    @independent_variables t
    D = Differential(t)
    @connector function Pin(; name)
        vars = @variables v(t) [guess = 0.0] i(t) [connect = Flow, guess = 0.0]
        System(Equation[], t, vars, []; name)
    end
    function Resistor(; name)
        @named p = Pin()
        @named n = Pin()
        @parameters R = 1.0
        System([0 ~ p.i + n.i, p.v - n.v ~ R * p.i], t, [], [R]; systems = [p, n], name)
    end
    function Capacitor(; name)
        @named p = Pin()
        @named n = Pin()
        @variables vc(t) = 0.0
        @parameters C = 1.0
        System(
            [0 ~ p.i + n.i, vc ~ p.v - n.v, C * D(vc) ~ p.i], t, [vc], [C];
            systems = [p, n], name
        )
    end
    function Source(; name)
        @named p = Pin()
        @named n = Pin()
        @parameters V = 1.0
        System([0 ~ p.i + n.i, p.v - n.v ~ V], t, [], [V]; systems = [p, n], name)
    end
    function Ground(; name)
        @named g = Pin()
        System([g.v ~ 0], t, [], []; systems = [g], name)
    end
    # The pins of `WrappedResistor` are outer connectors of its inner resistor.
    function WrappedResistor(; name)
        @named p = Pin()
        @named n = Pin()
        @named r = Resistor()
        System(
            [connect(p, r.p), connect(r.n, n)], t, [], [];
            systems = [p, n, r], name, description = "wrapped resistor"
        )
    end
    @named w = WrappedResistor()
    @named c = Capacitor()
    @named s = Source()
    @named gnd = Ground()
    @named rc = System(
        [connect(s.p, w.p), connect(w.n, c.p), connect(c.n, s.n, gnd.g)], t;
        systems = [w, c, s, gnd]
    )

    nlrc = NonlinearSystem(rc)
    nlw = only(filter(sub -> nameof(sub) == :w, ModelingToolkitBase.get_systems(nlrc)))
    for (sub, nlsub) in zip(ModelingToolkitBase.get_systems(w), ModelingToolkitBase.get_systems(nlw))
        @test ModelingToolkitBase.get_connector_type(nlsub) ==
            ModelingToolkitBase.get_connector_type(sub)
    end
    @test ModelingToolkitBase.get_connector_type(ModelingToolkitBase.get_systems(nlw)[1]) isa
        ModelingToolkitBase.RegularConnector
    @test ModelingToolkitBase.get_description(nlw) == "wrapped resistor"
    # Connections are expanded after the conversion; without connector types the outer
    # connectors are not recognized and the system is unbalanced.
    @test mtkcompile(nlrc) isa System
end

abstract type AbstractNonlinearMedium end
struct NonlinearMedium <: AbstractNonlinearMedium
    k::Float64
end
medium_gain(m::AbstractNonlinearMedium, x) = m.k * x
@register_symbolic medium_gain(m::AbstractNonlinearMedium, x)

@testset "NonlinearSystem conversion: nonnumeric bound parameters" begin
    # https://github.com/SciML/ModelingToolkit.jl/issues/5066
    # Subsystem parameters bound to a parent-level nonnumeric parameter must
    # stay bound through conversion so `NonlinearProblem` can evaluate them.
    @independent_variables t
    D = Differential(t)
    function Source5066(; name, medium)
        @parameters med::AbstractNonlinearMedium = medium
        @variables u(t)
        System([D(u) ~ 4.0 - medium_gain(med, u)], t, [u], [med]; name)
    end
    function Load5066(; name, medium)
        @parameters med::AbstractNonlinearMedium = medium
        @variables v(t) w(t)
        System([D(v) ~ w - medium_gain(med, v)], t, [v, w], [med]; name)
    end
    @parameters mC::AbstractNonlinearMedium = NonlinearMedium(2.0)
    @named src = Source5066(medium = mC)
    @named ld = Load5066(medium = mC)
    sys = mtkcompile(
        System([ld.w ~ src.u^2], t, [], [mC]; systems = [src, ld], name = :top)
    )
    nlsys = NonlinearSystem(sys)
    prob = NonlinearProblem(nlsys, [src.u => 1.0, ld.v => 1.0])
    sol = solve(prob)
    @test SciMLBase.successful_retcode(sol)
    @test sol[src.u] ≈ 2.0
    @test sol[ld.v] ≈ 2.0
    @test sol.ps[mC] == NonlinearMedium(2.0)
end

@testset "bound parameters with guesses" begin
    # Bound non-floating-point parameters keep their binding in the
    # initialization system; a guess for them must not become a conflicting
    # initial condition.
    @variables x
    @parameters p::Int = 2 q::Int
    sys = complete(
        System(
            [x^2 ~ q], [x], [p, q]; name = :int_guess,
            bindings = [q => 2p], guesses = [q => 999]
        )
    )
    sol = solve(NonlinearProblem(sys, [x => 0.75]))
    @test SciMLBase.successful_retcode(sol)
    @test sol[x] ≈ 2.0
    @test sol.ps[p] == 2
    @test sol.ps[q] == 4

    sol2 = solve(NonlinearProblem(sys, [x => 0.75]; guesses = [q => 999]))
    @test SciMLBase.successful_retcode(sol2)
    @test sol2[x] ≈ 2.0
    @test sol2.ps[p] == 2
    @test sol2.ps[q] == 4
end

@testset "oop `NonlinearLeastSquaresProblem` with `u0 === nothing`" begin
    @variables x y
    @named sys = System([0 ~ x - y], [], []; observed = [x ~ 1.0, y ~ 1.0])
    prob = NonlinearLeastSquaresProblem{false}(complete(sys), nothing)
    sol = solve(prob)
    resid = sol.resid
    @test resid == [0.0]
    @test resid isa Vector
    prob = NonlinearLeastSquaresProblem{false}(
        complete(sys), nothing; u0_constructor = splat(SVector)
    )
    sol = solve(prob)
    resid = sol.resid
    @test resid == [0.0]
    @test resid isa SVector
end

@testset "`ProblemTypeCtx`" begin
    @variables x
    @mtkcompile sys = System(
        [0 ~ x^2 - 4x + 4]; metadata = [ModelingToolkitBase.ProblemTypeCtx => "A"]
    )
    prob = NonlinearProblem(sys, [x => 1.0])
    @test prob.problem_type == "A"
end

@testset "Bounds metadata is forwarded to `NonlinearProblem`/`NonlinearLeastSquaresProblem`" begin
    # The two roots of `x^2 - 4x + 3` are 1 and 3. Bounds select which root the solver
    # can reach, so they double as a check that the bounds actually reach the solver.
    @variables x [bounds = (0.0, 2.0)]
    @mtkcompile sys = System([0 ~ x^2 - 4x + 3])

    prob = NonlinearProblem(sys, [x => 1.5])
    @test prob.lb == [0.0]
    @test prob.ub == [2.0]
    sol = solve(prob)
    @test SciMLBase.successful_retcode(sol)
    @test sol[x] ≈ 1.0 atol = 1.0e-6

    @variables xu [bounds = (2.5, 4.0)]
    @mtkcompile sysu = System([0 ~ xu^2 - 4xu + 3])
    solu = solve(NonlinearProblem(sysu, [xu => 3.5]))
    @test SciMLBase.successful_retcode(solu)
    @test solu[xu] ≈ 3.0 atol = 1.0e-6

    # `NonlinearLeastSquaresProblem` gets the bounds too.
    lsq = NonlinearLeastSquaresProblem(sys, [x => 1.5])
    @test lsq.lb == [0.0]
    @test lsq.ub == [2.0]

    # `remake` keeps the bounds around.
    prob2 = remake(prob; u0 = [1.2])
    @test prob2.lb == [0.0]
    @test prob2.ub == [2.0]

    # Unknowns without bounds metadata produce no bounds, leaving the problem untouched.
    @variables a b
    @mtkcompile nosys = System([0 ~ a^2 - 2, 0 ~ b - a])
    nob = NonlinearProblem(nosys, [a => 1.0, b => 1.0])
    @test nob.lb === nothing
    @test nob.ub === nothing
    @test SciMLBase.successful_retcode(solve(nob))

    # Partial bounds: only the bounded unknown gets finite bounds, aligned to `unknowns`.
    @variables c [bounds = (-1.0, 1.0)] d
    @mtkcompile psys = System([0 ~ c^2 + d^2 - 1, 0 ~ c^2 - d^2 - 0.5])
    pprob = NonlinearProblem(psys, [c => 0.8, d => 0.4])
    dvs = unknowns(psys)
    ci = findfirst(isequal(c), dvs)
    di = findfirst(isequal(d), dvs)
    @test pprob.lb[ci] == -1.0 && pprob.ub[ci] == 1.0
    @test pprob.lb[di] == -Inf && pprob.ub[di] == Inf

    # Explicitly supplied `lb`/`ub` take precedence over the metadata.
    uprob = NonlinearProblem(sys, [x => 1.5]; lb = [-10.0], ub = [10.0])
    @test uprob.lb == [-10.0]
    @test uprob.ub == [10.0]

    # Symbolic bounds are resolved through the operating point, whose values for unknowns
    # are initial guesses: they must not become the bound of an unbounded side.
    @parameters lo = -1.0
    @variables sc [bounds = (lo, 1.0)] sd se [bounds = (0.0, Inf)]
    for (v, vbounds) in [(sd, (-Inf, Inf)), (se, (0.0, Inf))]
        @mtkcompile ssys = System([0 ~ sc^2 + v^2 - 1, 0 ~ sc^2 - v^2 - 0.5])
        sprob = NonlinearProblem(ssys, [sc => 0.8, v => 0.4])
        sdvs = unknowns(ssys)
        sci = findfirst(isequal(sc), sdvs)
        vi = findfirst(isequal(v), sdvs)
        @test sprob.lb[sci] == -1.0 && sprob.ub[sci] == 1.0
        @test (sprob.lb[vi], sprob.ub[vi]) == vbounds
        ssol = solve(sprob)
        @test SciMLBase.successful_retcode(ssol)
        @test !any(isnan, ssol.u)
    end
end

@testset "Array unknowns on a `complete`d system" begin
    @variables z[1:3] w
    @parameters a[1:3] b
    eqs = [
        0 ~ z[1] - a[1],
        0 ~ z[2] - a[2],
        0 ~ z[3] - a[3] * w,
        0 ~ w - b,
    ]
    @named sys = System(eqs, [z, w], [a, b])
    csys = complete(sys)
    op = [z => zeros(3), w => 0.0, a => [1.0, 2.0, 3.0], b => 2.0]

    prob = NonlinearProblem(csys, op)
    @test length(prob.u0) == 4
    @test prob.u0 ≈ zeros(4)
    @test prob.f(prob.u0, prob.p) ≈ [-1.0, -2.0, 0.0, -2.0]
    @test prob[z] ≈ zeros(3)
    @test prob[z[2]] ≈ 0.0

    sol = solve(prob, NewtonRaphson())
    @test SciMLBase.successful_retcode(sol)
    @test sol[z] ≈ [1.0, 2.0, 6.0]
    @test sol[w] ≈ 2.0

    # `mtkcompile` may reorder the unknowns, or eliminate them entirely once tearing is
    # loaded, so only the solution is comparable
    msys = mtkcompile(sys)
    mprob = NonlinearProblem(msys, op)
    msol = solve(mprob, NewtonRaphson())
    @test SciMLBase.successful_retcode(msol)
    @test msol[z] ≈ sol[z]
    @test msol[w] ≈ sol[w]
end

if @isdefined(ModelingToolkit)
    @testset "Standalone nonlinear initialization and seeds" begin
        @testset "Missing parameter inferred from an observed initial value: $Problem" for Problem in [
                NonlinearProblem, NonlinearLeastSquaresProblem,
            ]
            @variables x y
            @parameters p = missing [guess = 0.0]
            @mtkcompile sys = System([x^3 ~ x, p ~ x + y])
            prob = Problem(sys, [x => 1.0, y => 1.0])
            sol = solve(prob)
            @test SciMLBase.successful_retcode(sol)
            @test sol.ps[p] ≈ 2.0
        end

        @testset "Conflicting explicit initialization equation: $Problem" for Problem in [
                NonlinearProblem, NonlinearLeastSquaresProblem,
            ]
            @variables x
            @mtkcompile sys = System([x^2 ~ 4]; initialization_eqs = [Initial(x)^2 ~ 3])
            prob = Problem(sys, [x => 1.0])
            @test solve(prob).retcode == SciMLBase.ReturnCode.InitialFailure
        end

        @testset "Explicit indexed initial value: $Problem" for Problem in [
                NonlinearProblem, NonlinearLeastSquaresProblem,
            ]
            @variables x[1:2] y
            @parameters p = missing [guess = 0.0]
            eqs = [x[1]^3 ~ x[1], x[2] ~ 2]
            obs = [y ~ p + x[1]]
            explicit = p ~ Initial(x)[1]
            @mtkcompile sys = System(eqs, [x], [p]; observed = obs, initialization_eqs = [explicit])
            for seed in (x => [1.0, 2.0], x[1] => 1.0)
                op = [seed, y => 6.0]
                @test isequal(equations(generate_initializesystem(sys; op)), [explicit])
                sol = solve(Problem(sys, op))
                @test sol.retcode == SciMLBase.ReturnCode.Success
                @test sol.ps[p] == 1.0
            end

            @mtkcompile sys = System(
                eqs, [x], [p]; observed = obs, initialization_eqs = [p ~ Initial(x)[2]]
            )
            op = [x[1] => 1.0, y => 6.0]
            @test isequal(equations(generate_initializesystem(sys; op)), [Initial(y) ~ p + Initial(x[1])])
        end

        @testset "Lorenz equilibrium from retained seeds" begin
            @variables x = 8.0 y = 0.0 z = 25.0
            @parameters σ = 10.0 ρ = 26.0 β = 8 / 3
            eqs = [
                0 ~ σ * (y - x),
                0 ~ x * (ρ - z) - y,
                0 ~ x * y - β * z,
            ]
            @mtkcompile sys = System(eqs, [x, y, z], [σ, ρ, β])
            prob = NonlinearProblem(sys, [])
            @test !any(isequal(value(y)), unknowns(sys))
            seeds = Dict(value(x) => 8.0, value(y) => 0.0, value(z) => 25.0)
            @test prob.u0 == [seeds[v] for v in unknowns(sys)]
            data = prob.f.initialization_data
            @test data === nothing || isempty(equations(data.initializeprob.f.sys))

            sol = solve(prob, NewtonRaphson())
            @test SciMLBase.successful_retcode(sol)
            equilibrium_xy = sqrt(200 / 3)
            @test sol[[x, y, z]] ≈ [equilibrium_xy, equilibrium_xy, 25.0]
        end

        @testset "Observed seed precedence: $Problem" for Problem in [
                NonlinearProblem, NonlinearLeastSquaresProblem,
            ]
            @variables x y z

            @testset "Binding fixed by an explicit equation" begin
                @parameters p = missing [guess = 0.0] q
                @mtkcompile sys = System(
                    [x^3 ~ x], [x], [p, q];
                    bindings = [q => 2p], observed = [y ~ p + x], initialization_eqs = [q ~ 4]
                )
                sol = solve(Problem(sys, [x => 1.0, y => 6.0]))
                @test SciMLBase.successful_retcode(sol)
                @test [sol.ps[p], sol.ps[q]] ≈ [2.0, 4.0]
            end

            @testset "Explicit circle constraint" begin
                @parameters p = missing [guess = 0.6] q = missing [guess = 0.8]
                @mtkcompile sys = System(
                    [x^3 ~ x], [x], [p, q];
                    observed = [y ~ p + x], initialization_eqs = [p^2 + q^2 ~ 1]
                )
                sol = solve(Problem(sys, [x => 1.0, y => 3.0]))
                @test SciMLBase.successful_retcode(sol)
                @test [sol.ps[p], sol.ps[q]] ≈ [0.6, 0.8]
            end

            @testset "Coupled explicit equation" begin
                @parameters p = missing [guess = 0.0] q = missing [guess = 0.0]
                @mtkcompile sys = System(
                    [x^3 ~ x], [x], [p, q];
                    observed = [y ~ p - q + x], initialization_eqs = [p + q ~ 3]
                )
                op = [x => 1.0, y => 2.0]
                @test isequal(equations(generate_initializesystem(sys; op)), [p + q ~ 3])
                sol = solve(Problem(sys, op))
                @test SciMLBase.successful_retcode(sol)
                @test sol.ps[p] + sol.ps[q] ≈ 3.0

                @mtkcompile sys = System(
                    [x^3 ~ x], [x], [p, q];
                    observed = [y ~ p + x, z ~ q + x], initialization_eqs = [p + q ~ 3]
                )
                op = [x => 1.0, y => 3.0, z => 3.0]
                @test isequal(equations(generate_initializesystem(sys; op)), [p + q ~ 3])
                sol = solve(Problem(sys, op))
                @test SciMLBase.successful_retcode(sol)
                @test sol.ps[p] + sol.ps[q] ≈ 3.0
            end

            @testset "Symbolic operating-point assignment" begin
                @parameters p = missing [guess = 0.0] q = missing [guess = 0.0]
                @mtkcompile sys = System(
                    [x^3 ~ x], [x], [p, q];
                    observed = [y ~ p + x], initialization_eqs = [q^3 ~ 27]
                )
                sol = solve(Problem(sys, [x => 1.0, y => 6.0, q => p + 1]))
                @test SciMLBase.successful_retcode(sol)
                @test [sol.ps[p], sol.ps[q]] ≈ [2.0, 3.0]
            end

            @testset "Competing observations on a free parameter" begin
                @parameters p = missing [guess = 0.0]
                @mtkcompile sys = System(
                    [x^3 ~ x], [x], [p]; observed = [y ~ p + x, z ~ 2p + x]
                )
                sol = solve(Problem(sys, [x => 1.0, y => 3.0, z => 7.0]))
                @test SciMLBase.successful_retcode(sol)
                @test sol.ps[p] ≈ 0.0

                @variables a[1:2]
                @mtkcompile array_sys = System(
                    [x^3 ~ x], [x], [p]; observed = [a ~ [p + x, 2p + x]]
                )
                array_sol = solve(Problem(array_sys, [x => 1.0, a => [3.0, 7.0]]))
                @test SciMLBase.successful_retcode(array_sol)
                @test array_sol.ps[p] ≈ 0.0
                @test array_sol.ps[p] ≈ sol.ps[p]

                partial_sol = solve(Problem(array_sys, [x => 1.0, a[1] => 3.0]))
                @test SciMLBase.successful_retcode(partial_sol)
                @test partial_sol.ps[p] ≈ 2.0
            end

            @testset "Observed rows follow parameter assignments and bindings" begin
                @parameters p = missing [guess = 0.0] q = missing [guess = 0.0]
                @mtkcompile sys = System(
                    [x^3 ~ x], [x], [p, q]; observed = [y ~ q + x, z ~ p + x]
                )
                op = [x => 1.0, y => 7.0, z => 3.0, q => 2p]
                @test isequal(equations(generate_initializesystem(sys; op)), [q ~ 2p])
                sol = solve(Problem(sys, op))
                @test SciMLBase.successful_retcode(sol)
                @test [sol.ps[p], sol.ps[q]] ≈ [0.0, 0.0]

                @parameters r
                @mtkcompile sys = System(
                    [x^3 ~ x], [x], [p, q, r];
                    bindings = [r => 2q], observed = [y ~ r + x]
                )
                sol = solve(Problem(sys, [x => 1.0, y => 7.0, q => p + 1]))
                @test SciMLBase.successful_retcode(sol)
                @test [sol.ps[p], sol.ps[q], sol.ps[r]] ≈ [2.0, 3.0, 6.0]

                @parameters ordinary_q
                @mtkcompile sys = System(
                    [x^3 ~ x], [x], [p, ordinary_q];
                    observed = [y ~ ordinary_q + x, z ~ p + x]
                )
                op = [x => 1.0, y => 7.0, ordinary_q => 2p]
                @test isempty(equations(generate_initializesystem(sys; op = [op; z => 3.0])))
                sol = solve(Problem(sys, op))
                @test SciMLBase.successful_retcode(sol)
                @test [sol.ps[p], sol.ps[ordinary_q]] ≈ [3.0, 6.0]
            end

            @testset "Missing array parameter elements" begin
                @parameters p[1:2] = missing [guess = [0.0, 0.0]]
                op = [x => 1.0, y => 3.0, z => 6.0]
                obs = [y ~ p[1] + x, z ~ p[2] + x]
                @mtkcompile sys = System([x^3 ~ x], [x], [p]; observed = obs)
                sol = solve(Problem(sys, op))
                @test SciMLBase.successful_retcode(sol)
                @test sol.ps[p] ≈ [2.0, 5.0]

                for rhs in (2p[1], sum(p))
                    @mtkcompile sys = System(
                        [x^3 ~ x], [x], [p]; observed = [y ~ p[1] + x, z ~ rhs + x]
                    )
                    @test isempty(equations(generate_initializesystem(sys; op)))
                    sol = solve(Problem(sys, op))
                    @test SciMLBase.successful_retcode(sol)
                    @test sol.ps[p] ≈ [0.0, 0.0]
                end

                @mtkcompile sys = System(
                    [x^3 ~ x], [x], [p]; observed = obs, initialization_eqs = [p[1] ~ 4]
                )
                sol = solve(Problem(sys, op))
                @test SciMLBase.successful_retcode(sol)
                @test sol.ps[p] ≈ [4.0, 5.0]
            end

            @testset "Observed seeds must be concrete" begin
                @parameters p = missing [guess = 0.0]
                @mtkcompile sys = System([x^3 ~ x], [x], [p]; observed = [y ~ p + x])
                for seed in (missing, x + 2)
                    sol = solve(Problem(sys, [x => 1.0, y => seed]))
                    @test SciMLBase.successful_retcode(sol)
                    @test sol.ps[p] ≈ 0.0
                end
            end
        end

        @testset "Observation also mentions a non-free parameter" begin
            @variables x y
            @parameters p = missing [guess = 0.0] q = missing [guess = 0.0]
            @mtkcompile sys = System(
                [x^3 ~ x], [x], [p, q];
                observed = [y ~ p + q + x], initialization_eqs = [p ~ 2]
            )
            isys = ModelingToolkitBase.generate_initializesystem(sys; op = [x => 1.0, y => 6.0])
            @test isequal(equations(isys), [p ~ 2])
        end

        @testset "A row needs each seed on its right-hand side" begin
            @variables x[1:2] y
            @parameters p = missing [guess = 0.0]
            @mtkcompile sys = System(
                [x[i]^3 ~ x[i] for i in 1:2], [x], [p]; observed = [y ~ p + x[2]]
            )
            isys = generate_initializesystem(sys; op = [x[1] => 1.0, y => 3.0])
            @test isempty(equations(isys))
        end
    end
end
