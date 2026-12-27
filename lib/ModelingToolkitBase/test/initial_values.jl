using ModelingToolkitBase
import SciMLLogging
using ModelingToolkitBase: t_nounits as t, D_nounits as D, get_u0
using SciMLBase
using OrdinaryDiffEq
using DataInterpolations
using StaticArrays
using SymbolicIndexingInterface
using SparseArrays, LinearAlgebra
import SymbolicUtils as SU
using Test

missing_guess_value = if @isdefined(ModelingToolkit)
    MissingGuessValue.Error()
else
    MissingGuessValue.Constant(1.0)
end

@variables x(t)[1:3] = [1.0, 2.0, 3.0] y(t) z(t)[1:2]

@mtkcompile sys = System([D(x) ~ t * x], t) simplify = false
reorderer = getsym(sys, x)
@test reorderer(get_u0(sys, [])) == [1.0, 2.0, 3.0]
@test reorderer(get_u0(sys, [x => [2.0, 3.0, 4.0]])) == [2.0, 3.0, 4.0]
@test reorderer(get_u0(sys, [x[1] => 2.0, x[2] => 3.0, x[3] => 4.0])) == [2.0, 3.0, 4.0]

@mtkcompile sys = System(
    [
        D(x) ~ 3x,
        D(y) ~ t,
        D(z[1]) ~ z[2] + t,
        D(z[2]) ~ y + z[1],
    ], t
) simplify = false

@test_throws ModelingToolkitBase.MissingVariablesError get_u0(sys, [])
getter = getu(sys, [x..., y, z...])
@test getter(get_u0(sys, [y => 4.0, z => [5.0, 6.0]])) == collect(1.0:6.0)
@test getter(get_u0(sys, [y => 4.0, z => [3y, 4y]])) == [1.0, 2.0, 3.0, 4.0, 12.0, 16.0]
@test getter(get_u0(sys, [y => 3.0, z[1] => 3y, z[2] => 2x[1]])) ==
    [1.0, 2.0, 3.0, 3.0, 9.0, 2.0]

@variables w(t)
@parameters p1 p2

@test getter(get_u0(sys, [y => 2p1, z => [3y, 2p2], p1 => 5.0, p2 => 6.0])) ==
    [1.0, 2.0, 3.0, 10.0, 30.0, 12.0]
@test_throws Any getter(get_u0(sys, [y => 2w, w => 3.0, z[1] => 2p1, z[2] => 3p2]))
@test getter(
    get_u0(
        sys, [y => 2w, w => 3.0, z[1] => 2p1, z[2] => 3p2, p1 => 3.0, p2 => 4.0]
    )
) ==
    [1.0, 2.0, 3.0, 6.0, 6.0, 12.0]

# Issue#2566
@variables X(t)
@parameters p1 p2 p3

p_vals = [p1 => 1.0, p2 => 2.0]
u_vals = [X => 3.0]

var_vals = [p1 => 1.0, p2 => 2.0, X => 3.0]
desired_values = [p1, p2, p3]
defaults = Dict([p3 => X])
vals = ModelingToolkitBase.varmap_to_vars(merge(defaults, Dict(var_vals)), desired_values)
@test vals == [1.0, 2.0, 3.0]

# Issue#2565
# Create ODESystem.
@variables X1(t) X2(t)
@parameters k1 k2 Γ[1:1] = missing
eq = D(X1) ~ -k1 * X1 + k2 * (-X1 + Γ[1])
obs = X2 ~ Γ[1] - X1
@mtkcompile osys_m = System([eq, obs], t, [X1, X2], [k1, k2, Γ])

# Creates ODEProblem.
u0 = [X1 => 1.0, X2 => 2.0]
tspan = (0.0, 1.0)
ps = [k1 => 1.0, k2 => 5.0]
oprob = ODEProblem(osys_m, [u0; ps], tspan; guesses = [Γ[1] => 1.0])
@test SciMLBase.successful_retcode(solve(oprob))

# Initialization of ODEProblem with dummy derivatives of multidimensional arrays
# Issue#1283
@variables z(t)[1:2, 1:2]
eqs = [D(D(z)) ~ ones(2, 2)]
@mtkcompile sys = System(eqs, t)
@test_nowarn ODEProblem(sys, [z => zeros(2, 2), D(z) => ones(2, 2)], (0.0, 10.0))

@testset "binding=nothing is skipped" begin
    @parameters p = nothing
    @variables x(t) = nothing y(t)
    @named sys = System(Equation[], t, [x, y], [p]; bindings = [y => nothing])
    @test isempty(ModelingToolkitBase.bindings(sys))
end

# Using indepvar in initialization
# Issue#2799
@variables x(t)
@parameters p
@mtkcompile sys = System([D(x) ~ p], t; bindings = [x => t, p => 2t])
prob = ODEProblem(sys, [], (1.0, 2.0))
@test prob[x] == 1.0
@test prob.ps[p] == 2.0

@testset "Array of symbolics is unwrapped" begin
    @variables x(t)[1:2] y(t)
    @mtkcompile sys = System([D(x) ~ x, D(y) ~ t], t; initial_conditions = [x => [y, 3.0]])
    prob = ODEProblem(sys, [y => 1.0], (0.0, 1.0))
    @test eltype(prob.u0) <: Float64
    prob = ODEProblem(sys, [x => [y, 4.0], y => 2.0], (0.0, 1.0))
    @test eltype(prob.u0) <: Float64
end

@testset "split=false systems with all parameter initial conditions" begin
    @variables x(t) = 1.0
    @parameters p = 1.0 q = 2.0 r = 3.0
    @mtkcompile sys = System(D(x) ~ p * x + q * t + r, t) split = false
    prob = @test_nowarn ODEProblem(sys, [], (0.0, 1.0))
    @test prob.p isa Vector{Float64}
end

@testset "Issue#3153" begin
    @variables x(t) y(t)
    @parameters c1 c2 c3
    eqs = [
        D(x) ~ y,
        y ~ ifelse(t < c1, 0.0, (-c1 + t)^(c3)),
    ]
    sps = [x, y]
    ps = [c1, c2, c3]
    @mtkcompile osys = System(eqs, t, sps, ps)
    u0map = [x => 1.0]
    pmap = [c1 => 5.0, c2 => 1.0, c3 => 1.2]
    oprob = ODEProblem(osys, [u0map; pmap], (0.0, 10.0))
end

@testset "Cyclic dependency checking and substitution limits" begin
    # `irreducible` to make sure they are unknowns of the initialization system
    @variables x(t) [irreducible = true] y(t) [irreducible = true]
    @mtkcompile sys = System(
        [D(x) ~ x, D(y) ~ y], t
    )
    @test_warn ["Cycle", "unknowns", "x", "y"] try
        # This should error. The default substitution limit (100) hides the error because
        # `2^100` evaluates to `0`, though the warning still prints.
        ODEProblem(
            sys, [x => 2y, y => 2x], (0.0, 1.0);
            verbose = MTKVerbosity(cyclic_dependency = SciMLLogging.WarnLevel),
            build_initializeprob = false, substitution_limit = 4
        )
    catch e
    end
    @test_throws ModelingToolkitBase.MissingVariablesError ODEProblem(
        sys, [x => 2y + 1, y => 2x], (0.0, 1.0); build_initializeprob = false,
        substitution_limit = 10
    )

    @parameters p q
    @mtkcompile sys = System(
        [D(x) ~ x * p, D(y) ~ y * q], t; guesses = [p => 1.0, q => 2.0]
    )
    # "unknowns" because they are initialization unknowns
    @test_warn ["Cycle", "parameters", "p", "q"] ODEProblem(
        sys, [x => 1, y => 2, p => 2q, q => 3p],
        (0.0, 1.0); verbose = MTKVerbosity(cyclic_dependency = SciMLLogging.WarnLevel)
    )
end

@testset "`add_fallbacks!` checks scalarized array parameters correctly" begin
    @variables x(t)[1:2]
    @parameters p[1:2, 1:2]
    @mtkcompile sys = System(D(x) ~ p * x, t)
    # used to throw a `MethodError` complaining about `getindex(::Nothing, ::CartesianIndex{2})`
    @test_throws "Could not evaluate" ODEProblem(
        sys, [x => ones(2)], (0.0, 1.0)
    )
end

@testset "Unscalarized default for scalarized observed variable" begin
    @parameters p[1:4] = rand(4)
    @variables x(t)[1:4] y(t)[1:2]
    eqs = [
        D(x) ~ x,
        y[1] ~ x[3],
        y[2] ~ x[4],
    ]
    @mtkcompile sys = System(eqs, t; bindings = [x => vcat(ones(2), y), y => x[1:2] ./ 2])
    prob = ODEProblem(sys, [], (0.0, 1.0))
    sol = solve(prob)
    @test SciMLBase.successful_retcode(sol)
    @test sol[x, 1] ≈ [1.0, 1.0, 0.5, 0.5]
end

# Manually do index reduction to allow testing with MTKBase
function index_reduced_pend(; name)
    @parameters g
    @variables x(t) y(t) [state_priority = 10] λ(t) yˍt(t) xˍt(t) xˍtt(t)
    eqs = [
        0 ~ 1 - y^2 - x^2
        D(y) ~ yˍt
        0 ~ -yˍt * y - xˍt * x
        D(yˍt) ~ -g + y * λ
        0 ~ -yˍt^2 - xˍt^2 - x * xˍtt - y * (-g + y * λ)
    ]
    return System(eqs, t, [xˍt, y, x, yˍt, λ], [g]; observed = [xˍtt ~ λ * x], name)
end

@testset "Missing/cyclic guesses throws error" begin
    @parameters g
    @variables x(t) y(t) [state_priority = 10] λ(t)
    @named pend = index_reduced_pend()
    pend = complete(pend)

    @test_throws ModelingToolkitBase.MissingGuessError ODEProblem(
        pend, [x => 1, g => 1], (0, 1); guesses = [y => λ, λ => y + 1],
        missing_guess_value = MissingGuessValue.Error()
    )
    ODEProblem(
        pend, [x => 1, D(y) => 0, g => 1], (0, 1);
        guesses = [y => λ, λ => 0.5], missing_guess_value
    )

    # Throw multiple if multiple are missing
    @variables a(t) b(t) c(t) d(t) e(t)
    eqs = [D(a) ~ b, D(b) ~ c, D(c) ~ d, D(d) ~ e, D(e) ~ 1]
    @mtkcompile sys = System(eqs, t)
    @test_throws ["Cyclic guesses detected"] ODEProblem(
        sys, [e => 2, a => b, b => a^2 + 1, c => d, d => c^2 + 1], (0, 1); use_scc = false,
        missing_guess_value = MissingGuessValue.Error()
    )
end

@testset "Issue#3490: `remake` works with callable parameters" begin
    ts = collect(0.0:0.1:10.0)
    spline = LinearInterpolation(ts .^ 2, ts)
    Tspline = typeof(spline)
    @variables x(t)
    @parameters (interp::Tspline)(..)

    @mtkcompile sys = System(D(x) ~ interp(t), t)

    prob = ODEProblem(sys, [x => 0.0, interp => spline], (0.0, 1.0))
    spline2 = LinearInterpolation(ts .^ 2, ts .^ 2)
    p_new = [interp => spline2]
    prob2 = remake(prob; p = p_new)
    @test prob2.ps[interp] == spline2
end

@testset "Issue#3523: don't substitute inside initial in `build_operating_point!`" begin
    @variables (X(t))[1:2]
    @parameters p[1:2]
    eqs = [
        0 ~ p[1] - X[1],
        0 ~ p[2] - X[2],
    ]
    @named nlsys = System(eqs)
    nlsys = complete(nlsys)

    # Creates the `NonlinearProblem`.
    u0 = [X => [1.0, 2.0]]
    ps = [p => [4.0, 5.0]]
    @test_nowarn NonlinearProblem(nlsys, [u0; ps])
end

@testset "Issue#3553: Retain `Float32` initial values" begin
    @parameters p d
    @variables X(t)
    eqs = [D(X) ~ p - d * X]
    @mtkcompile osys = System(eqs, t)
    u0 = [X => 1.0f0]
    ps = [p => 1.0f0, d => 2.0f0]
    oprob = ODEProblem(osys, [u0; ps], (0.0f0, 1.0f0))
    sol = solve(oprob)
    @test eltype(oprob.u0) == Float32
    @test eltype(eltype(sol.u)) == Float32
end

@testset "Array initials and scalar parameters with `split = false`" begin
    @variables x(t)[1:2]
    @parameters p
    @mtkcompile sys = System([D(x[1]) ~ x[1], D(x[2]) ~ x[2] + p], t) split = false
    ps = Set(parameters(sys; initial_parameters = true))
    @test length(ps) == 5
    for i in 1:2
        @test Initial(x[i]) in ps
        @test Initial(D(x[i])) in ps
    end
    @test p in ps
    prob = ODEProblem(sys, [x => ones(2), p => 1.0], (0.0, 1.0))
    @test prob.p isa Vector{Float64}
    @test length(prob.p) == 5
end

@testset "Whole array parameters with `split = false` (#5395)" begin
    @variables x(t) = 1.0
    @parameters A[1:2] = [5.0, 7.0] c = 3.0
    eqs = [D(x) ~ A[1] * t + A[2] - x]

    sys = mtkcompile(System(eqs, t, [x], [A]; name = :sys); split = false)
    @test isequal(parameters(sys), [A[1], A[2]])
    prob = ODEProblem(sys, [], (0.0, 1.0))
    @test prob.p isa Vector{Float64}
    @test length(prob.p) == 4
    @test prob.p[1:2] == [5.0, 7.0]
    @test prob.f(prob.u0, prob.p, 0.4) == [8.0]
    @test prob.ps[A] == [5.0, 7.0]
    @test prob.ps[Initial(x)] == 1.0
    @test prob.ps[Initial(D(x))] == 0.0

    prob_ov = ODEProblem(sys, [A => [10.0, 20.0]], (0.0, 1.0))
    @test prob_ov.p[1:2] == [10.0, 20.0]
    @test prob_ov.f(prob_ov.u0, prob_ov.p, 0.4) == [23.0]

    # Preserves first-occurrence order when whole array and elements are mixed.
    sys_mix = mtkcompile(
        System([D(x) ~ A[1] * t + A[2] + c - x], t, [x], [c, A[2], A]; name = :sys_mix);
        split = false
    )
    @test isequal(parameters(sys_mix), [c, A[2], A[1]])
    prob_mix = ODEProblem(sys_mix, [], (0.0, 1.0))
    @test prob_mix.p[1:3] == [3.0, 7.0, 5.0]
    @test prob_mix.f(prob_mix.u0, prob_mix.p, 0.4) == [11.0]

    # `add_initial_parameters = false` still scalarizes array parameters.
    sys_noinit = complete(
        System(eqs, t, [x], [A]; name = :sys_noinit);
        split = false, add_initial_parameters = false
    )
    @test isequal(parameters(sys_noinit), [A[1], A[2]])
    prob_noinit = ODEProblem(sys_noinit, [], (0.0, 1.0); build_initializeprob = false)
    @test prob_noinit.p == [5.0, 7.0]
    @test prob_noinit.f(prob_noinit.u0, prob_noinit.p, 0.4) == [8.0]

    # Nonlinear problems share the same parameter layout.
    nlsys = complete(System([0 ~ A[1] * x + A[2]], [x], [A]; name = :nlsys); split = false)
    nlprob = NonlinearProblem(nlsys, [x => 1.0])
    @test nlprob.p[1:2] == [5.0, 7.0]
    @test nlprob.f(nlprob.u0, nlprob.p) == [12.0]

    # The whole array and its name stay addressable through SymbolicIndexingInterface.
    @test is_parameter(sys_noinit, A)
    @test is_parameter(sys_noinit, :A)
    @test is_parameter(sys_noinit, [1, 2])
    @test !is_parameter(sys_noinit, Int[])
    @test !is_parameter(sys_noinit, [1, 3])
    @test parameter_index(sys_noinit, A) == [1, 2]
    @test parameter_index(sys_noinit, :A) == [1, 2]
    @test parameter_index(sys_noinit, A[2]) == 2
    @test getp(prob_noinit, :A)(prob_noinit) == [5.0, 7.0]
    prob_noinit.ps[:A] = [10.0, 20.0]
    @test prob_noinit.p == [10.0, 20.0]
    prob_noinit.ps[A] = [1.0, 2.0]
    @test prob_noinit.p == [1.0, 2.0]
    prob_noinit = ODEProblem(sys_noinit, [], (0.0, 1.0); build_initializeprob = false)
    @test setp_oop(sys_noinit, :A)(prob_noinit, [10.0, 20.0]) == [10.0, 20.0]
    @test setp_oop(sys_noinit, [:A])(prob_noinit, ([10.0, 20.0],)) == [10.0, 20.0]
    @test remake(prob_noinit; p = [A => [10.0, 20.0]]).ps[A] == [10.0, 20.0]
    @test remake(prob_noinit; p = [:A => [10.0, 20.0]]).ps[A] == [10.0, 20.0]

    # Scalar parameters keep their own position after scalarized array elements.
    sys_after = complete(
        System([D(x) ~ A[1] * t + A[2] + c - x], t, [x], [A, c]; name = :sys_after);
        split = false, add_initial_parameters = false
    )
    prob_after = ODEProblem(sys_after, [], (0.0, 1.0); build_initializeprob = false)
    @test parameter_index(sys_after, :c) == 3
    @test parameter_index(sys_after, c) == 3
    @test parameter_index(sys_after, :A) == [1, 2]
    @test setp_oop(sys_after, [:A, :c])(prob_after, ([10.0, 20.0], 99.0)) ==
        [10.0, 20.0, 99.0]
    @test setp_oop(sys_after, (:A, :c))(prob_after, ([10.0, 20.0], 99.0)) ==
        [10.0, 20.0, 99.0]
    @test setp_oop(sys_after, [A, c])(prob_after, ([10.0, 20.0], 99.0)) ==
        [10.0, 20.0, 99.0]

    # Noncontiguous interleaved elements keep their exact slot order.
    sys_inter = complete(
        System([D(x) ~ A[1] * t + A[2] + c - x], t, [x], [A[2], c, A[1]]; name = :sys_inter);
        split = false, add_initial_parameters = false
    )
    @test parameter_index(sys_inter, A) == [3, 1]
    @test parameter_index(sys_inter, :A) == [3, 1]
    prob_inter = ODEProblem(sys_inter, [], (0.0, 1.0); build_initializeprob = false)
    prob_inter.ps[A] = [10.0, 20.0]
    @test prob_inter.p == [20.0, 3.0, 10.0]

    # Zero-length array parameters behave consistently for symbol and name queries.
    @parameters A0[1:0] = Float64[]
    sys_zero = complete(
        System([D(x) ~ -x], t, [x], [A0]; name = :sys_zero);
        split = false, add_initial_parameters = false
    )
    @test !is_parameter(sys_zero, A0)
    @test !is_parameter(sys_zero, :A0)

    # Declared non-floatable numeric array parameters keep their element type.
    @parameters B[1:2]::Int = [5, 7] flags[1:2]::Bool = [true, false]
    only_int_fn(a::Integer) = a + 1.5
    @register_symbolic only_int_fn(a::Integer)
    sys_int = complete(
        System([D(x) ~ only_int_fn(B[1]) + B[2] - x], t, [x], [B]; name = :sys_int);
        split = false, add_initial_parameters = false
    )
    @test isequal(parameters(sys_int), [B])
    prob_int = ODEProblem(sys_int, [], (0.0, 1.0); build_initializeprob = false)
    @test eltype(prob_int.ps[B]) === Int
    @test prob_int.f(prob_int.u0, prob_int.p, 0.0) == [12.5]

    sys_bool = complete(
        System([D(x) ~ ifelse(flags[1], 1.0, 0.0) - x], t, [x], [flags]; name = :sys_bool);
        split = false, add_initial_parameters = false
    )
    @test isequal(parameters(sys_bool), [flags])
    prob_bool = ODEProblem(sys_bool, [], (0.0, 1.0); build_initializeprob = false)
    @test eltype(prob_bool.ps[flags]) === Bool

    # Scalar symbol lookup stays linear-allocation on large non-split systems.
    sc_ps = [only(@parameters($(Symbol(:s, i)) = 1.0)) for i in 1:3000]
    sys_sc = complete(
        System([D(x) ~ sc_ps[end] - x], t, [x], sc_ps; name = :sys_sc);
        split = false, add_initial_parameters = false
    )
    parameter_index(sys_sc, :s3000)
    alloc_sc = @allocated idx_sc = parameter_index(sys_sc, :s3000)
    @test idx_sc == 3000
    @test alloc_sc < 1_000_000

    # Non-numeric array parameters are not scalarized.
    @parameters (f::Function)[1:2] = [sin, cos]
    sys_fn = complete(
        System([D(x) ~ -x + 0 * length(f)], t, [x], [f]; name = :sys_fn);
        split = false, add_initial_parameters = false
    )
    @test isequal(parameters(sys_fn), [f])
    @test ODEProblem(sys_fn, [], (0.0, 1.0); build_initializeprob = false) isa ODEProblem
end

@testset "Declared Number array parameter element types" begin
    @variables x(t) = 1.0
    @parameters A[1:2]::Number = [5, 7]
    integer_array_rhs(a::Integer) = a + 1.5
    array_element_type_tag(a) = a isa Integer ? 100.0 : 200.0
    @register_symbolic integer_array_rhs(a::Number)::Real
    @register_symbolic array_element_type_tag(a::Number)::Real

    for (rhs, expected) in ((integer_array_rhs(A[1]) + A[2], 12.5), (array_element_type_tag(A[1]), 99.0))
        @named sys = System([D(x) ~ rhs - x], t, [x], [A])
        for split in (true, false)
            csys = complete(sys; split, add_initial_parameters = false)
            prob = ODEProblem(csys, [], (0.0, 1.0); build_initializeprob = false)
            @test prob.f(prob.u0, prob.p, 0.0) == [expected]
        end
    end
end

@testset "Whole array parameter updates allocate linearly" begin
    @variables x(t) = 1.0
    n = 3000
    @parameters A[1:n] = ones(n)
    @named sys = System([D(x) ~ A[end] - x], t, [x], [A])
    csys = complete(sys; split = false, add_initial_parameters = false)
    prob = ODEProblem(csys, [], (0.0, 1.0); build_initializeprob = false)
    replacement = fill(2.0, n)
    for (setter, values) in ((setp_oop(csys, :A), replacement), (setp_oop(csys, [:A]), (replacement,)))
        @test setter(prob, values) == replacement
        @test (@allocated setter(prob, values)) < 2^20
    end
    @test prob.p == ones(n)
end

@testset "Temporary values for solved variables are guesses" begin
    @parameters σ ρ β = missing [guess = 8 / 3]
    @variables x(t) y(t) z(t) w(t) w2(t)

    eqs = [
        D(D(x)) ~ σ * (y - x),
        D(y) ~ x * (ρ - z) - y,
        D(z) ~ x * y - β * z,
        w ~ x + y + z + 2 * β,
        0 ~ x^2 + y^2 - w2^2,
    ]

    if @isdefined(ModelingToolkit)
        @mtkcompile sys = System(eqs, t) reassemble_alg = StructuralTransformations.DefaultReassembleAlgorithm(; inline_linear_sccs = false)
    else
        @mtkcompile sys = System(eqs, t)
    end

    u0 = [
        D(x) => 2.0,
        x => 1.0,
        y => 0.0,
        z => 0.0,
    ]

    p = [
        σ => 28.0,
        ρ => 10.0,
    ]

    tspan = (0.0, 100.0)
    prob = ODEProblem(
        sys, [u0; p], tspan, jac = true, guesses = [w2 => -1.0],
        verbose = MTKVerbosity(initialization = SciMLLogging.Silent)
    )
    @test prob[w2] ≈ -1.0
    @test prob.ps[β] ≈ 8 / 3
end

@testset "MTKParameters uses given `pType` for inner buffers" begin
    @parameters σ ρ β
    @variables x(t) y(t) z(t)

    eqs = [
        D(D(x)) ~ σ * (y - x),
        D(y) ~ x * (ρ - z) - y,
        D(z) ~ x * y - β * z,
    ]

    @mtkcompile sys = System(eqs, t)

    u0 = SA[
        D(x) => 2.0f0,
        x => 1.0f0,
        y => 0.0f0,
        z => 0.0f0,
    ]

    p = SA[
        σ => 28.0f0,
        ρ => 10.0f0,
        β => 8.0f0 / 3,
    ]

    tspan = (0.0f0, 100.0f0)
    prob = ODEProblem(sys, [u0; p], tspan)
    @test prob.p.tunable isa SVector
    @test prob.p.initials isa SVector
end

@testset "`p_constructor` keyword argument" begin
    @parameters g = 1.0
    @variables x(t) y(t) [state_priority = 10] λ(t)
    @named pend = index_reduced_pend()
    pend = complete(pend)
    guesses(pend)[x] = 1.0
    guesses(pend)[λ] = 1.0
    initial_conditions(pend)[g] = 1.0

    u0 = [y => -1.0, D(y) => 0.0]
    u0_constructor = p_constructor = vals -> SVector{length(vals)}(vals...)
    tspan = (0.0, 5.0)
    prob = ODEProblem(pend, u0, tspan; u0_constructor, p_constructor, missing_guess_value)
    @test prob.u0 isa SVector
    @test prob.p.tunable isa SVector
    @test prob.p.initials isa SVector
    initdata = prob.f.initialization_data
    @test state_values(initdata.initializeprob) isa SVector
    if @isdefined(ModelingToolkit)
        @test initdata.initializeprob isa SCCNonlinearProblem
        for prob in initdata.initializeprob.probs
            if prob isa NonlinearProblem
                @test prob.u0 isa SVector
            elseif prob isa LinearProblem
                @test prob.A isa SMatrix
                @test prob.b isa SVector
            else
                @test false
            end
        end
    end
    @test parameter_values(initdata.initializeprob).tunable isa SVector

    pend = complete(pend; split = false)
    prob = ODEProblem(
        pend, u0, tspan; u0_constructor, p_constructor, missing_guess_value,
        guesses = [D(x) => 1.0]
    )
    @test prob.p isa SVector
    initdata = prob.f.initialization_data
    @test state_values(initdata.initializeprob) isa SVector
    @test parameter_values(initdata.initializeprob) isa SVector
end

@testset "Type promotion of `p` works with non-dual types" begin
    @variables x(t) y(t)
    @mtkcompile sys = System([D(x) ~ x + y, y^3 ~ 5t + 3], t; guesses = [y => 1.0])
    prob = ODEProblem(sys, [x => 1.0], (0.0, 1.0))
    prob2 = remake(prob; u0 = BigFloat.(prob.u0))
    @test prob2.p.initials isa Vector{BigFloat}
    sol = solve(prob2)
    @test SciMLBase.successful_retcode(sol)
end

@testset "metadata defaults for variables removed by `mtkcompile` are removed" begin
    @parameters p d
    @variables X(t) Y(t) = 1.0
    eq = [
        D(X) ~ p - d * X,
    ]
    @named sys = System(eq, t, [X, Y], [p, d])
    @test haskey(initial_conditions(sys), Y)
    sys = mtkcompile(sys)
    @test !haskey(initial_conditions(sys), Y)
    @test_nowarn ODEProblem(sys, [X => 0.0, p => 2.0, d => 0.1], (0.0, 1.0))

    @variables X(t) Y(t) = X
    @named sys = System(eq, t, [X, Y], [p, d])
    @test haskey(bindings(sys), Y)
    sys = mtkcompile(sys)
    @test !haskey(bindings(sys), Y)
    @test_nowarn ODEProblem(sys, [X => 0.0, p => 2.0, d => 0.1], (0.0, 1.0))
end

if @isdefined(ModelingToolkit)
    @testset "`missing_guess_value` handles transitive missing values" begin
        @variables x(t) y(t) z(t)
        @mtkcompile sys = System(
            [D(x) ~ 2x + y, y^2 ~ 2sin(x) + 3, z ~ 2y], t;
            guesses = [y => z + 2x]
        )
        # This should not throw
        @test ODEProblem(sys, [], (0, 1); missing_guess_value = MissingGuessValue.Constant(1)) isa ODEProblem
    end
end

@testset "Issue #4168: Guess provided via `Symbol`" begin
    @variables A(t) Y(t)
    @parameters p d k1 k2
    eqs = [
        D(Y) ~ p - d * Y
        0 ~ 3 + k2 * Y - (2 + k1 * A)
    ]
    @named sys = System(eqs, t)
    sys = complete(sys)
    sim_cond = [Y => 100.0, p => 1.0, d => 0.01, k1 => 3.0, k2 => 4.0]
    @test_nowarn ODEProblem(sys, sim_cond, 1.0; guesses = [:A => 1.0])
end

if !@isdefined(ModelingToolkit)
    @testset "Issue#4235: Duplicate initial conditions error" begin
        @variables X(t)
        @parameters p d
        eqs = [D(X) ~ p - d * X]
        @mtkcompile sys = System(eqs, t)
        sim_cond = [X => 1.0, X => 2.0, p => 1.0, d => 2.0] # `X` provide twice, likely a mistake
        @test_throws ["duplicate entries", "X(t)"] ODEProblem(sys, sim_cond, (0.0, 10.0))
    end
    @testset "Issue#4641" begin
        @parameters x0[1:2] = [1.0, 2.0]
        @variables xc(t)[1:2] = x0
        sys = System([D(xc) ~ -(xc .- x0)], t; name = :sys)
        sys′ = ModelingToolkitBase.subset_tunables(mtkcompile(sys), [])
        @test_nowarn ODEProblem(sys′, [], (0.0, 1.0))
    end

    @testset "`Real` discrete obtained via `Int` in initialization" begin
        @variables x(t)
        @parameters a::Int b
        @discretes d(t)
        # `d` must be a discrete, it should be bound to an integer, and the
        # initialization must be non-trivial.
        @mtkcompile sys = System(
            [D(x) ~ d + a + b], t;
            bindings = [d => a, b => missing],
            continuous_events = ModelingToolkitBase.SymbolicContinuousCallback(
                [x ~ 3], [d ~ Pre(d) + 1]; discrete_parameters = d
            ), initialization_eqs = [b^2 ~ 2a]
        )
        prob = ODEProblem(sys, [x => 1, a => 1], (0.0, 3.0))
        # This would build a `BlockedVector{Int, ...}` for the discretes, since `d`
        # is obtained via `a`. However, `prob.p` contains a `BlockedVector{Float64, ..}`
        # and this type mismatch causes an error.
        @test_nowarn solve(prob, Tsit5())
    end

    @testset "`CopyParamsByTemplate` with single `IndepVarTemplate`" begin
        @mtkcomplete sys = System(Equation[], t)
        fn = ModelingToolkitBase.CopyParamsByTemplate(sys, Symbolics.SymbolicT[t])
        pbuf = ProblemState(; u = Float64[], p = nothing, t = 1.0)
        @test fn(pbuf) == [1.0]
    end

    @testset "`CopyParamsByTemplate` with more than four elements of a non-tunable array parameter" begin
        @variables x(t)
        @parameters p[1:5] = collect(1.0:5.0) [tunable = false]
        @mtkcompile sys = System([D(x) ~ -x + sum(p)], t)
        syms = Symbolics.SymbolicT[Symbolics.unwrap(p[i]) for i in 1:5]
        @test all(i -> ModelingToolkitBase.parameter_index(sys, p[i]).idx isa NTuple{3, Int}, 1:5)
        fn = ModelingToolkitBase.CopyParamsByTemplate(sys, syms)
        prob = ODEProblem(sys, [x => 0.0], (0.0, 1.0))
        pbuf = ProblemState(; u = prob.u0, p = prob.p, t = 0.0)
        @test fn(pbuf) == collect(1.0:5.0)
    end
end

@testset "`build_operating_point` array values and sentinels" begin
    @variables x(t)
    @parameters p q[1:3] K[1:50, 1:50]
    @named sys = System([D(x) ~ -p * x], t)
    sys = complete(sys)

    # constant numeric array values pass through untouched
    Kval = sparse(1.0I, 50, 50)
    dense = rand(50, 50)
    op = ModelingToolkitBase.build_operating_point(sys, Dict(x => 1.0, K => Kval))
    @test SU.unwrap_const(op[K]) == Kval
    op = ModelingToolkitBase.build_operating_point(sys, Dict(x => 1.0, K => dense))
    @test SU.unwrap_const(op[K]) == dense

    # sentinels inside symbolic array values are still replaced by `nothing` placeholders
    sentinel_arr = ModelingToolkitBase.SymbolicT[
        SU.Const{ModelingToolkitBase.VartypeT}(1.0), ModelingToolkitBase.COMMON_SENTINEL,
        SU.Const{ModelingToolkitBase.VartypeT}(3.0),
    ]
    inputs = ModelingToolkitBase.anydict(Dict(x => 1.0))
    inputs[q] = SU.Const{ModelingToolkitBase.VartypeT}(sentinel_arr)
    op = ModelingToolkitBase.build_operating_point(sys, inputs; fast_path = true)
    @test op[q][2] === ModelingToolkitBase.COMMON_NOTHING
    @test SU.unwrap_const(op[q][1]) == 1.0
    @test SU.unwrap_const(op[q][3]) == 3.0

    # an explicit `nothing` value is dropped entirely
    op = ModelingToolkitBase.build_operating_point(sys, Dict(x => nothing, p => 2.0))
    @test !haskey(op, x)
    @test SU.unwrap_const(op[p]) == 2.0
end

@testset "`narrow_buffer_type` ignores empty arrays when promoting" begin
    big = 2^53 + 1
    narrowed = ModelingToolkitBase.narrow_buffer_type(AbstractVector[Float64[], [big]])
    @test narrowed[2][1] === big
    @test eltype(narrowed[2]) == Int
end

@testset "Operating point values are converted to declared integer types" begin
    @variables x(t)
    @parameters b::Bool n::Int v[1:2]::Bool p
    @named sys = System([D(x) ~ ifelse(b, n * p, -p)], t)
    sys = complete(sys)

    # `[x => 0.0, b => false]` promotes `false` to `0.0`
    op = ModelingToolkitBase.operating_point_preprocess(
        sys, [x => 0.0, b => false, n => 2.0, v => [1.0, 0.0], p => 1]
    )
    @test op[b] === false
    @test op[n] === 2
    @test op[v] == [true, false] && eltype(op[v]) == Bool
    # values for non-integer declared types are untouched
    @test op[x] === 0.0
    @test op[p] === 1

    @test_throws "cannot be converted to its declared type `Bool`" ModelingToolkitBase.operating_point_preprocess(
        sys, [x => 0.0, b => 0.5]
    )
    @test_throws "cannot be converted to its declared type `$Int`" ModelingToolkitBase.operating_point_preprocess(
        sys, [x => 0.0, n => 2.5]
    )

    # an initial condition evaluated with the promoted values would compute `0.0 | 1.0`
    @parameters c::Bool d::Bool
    @variables y(t) = ifelse(c | d, 1.0, -1.0)
    @named sys = System([D(y) ~ -y], t)
    sys = complete(sys)
    prob = ODEProblem(sys, [c => false, d => 1.0], (0.0, 1.0))
    @test prob[y] == 1.0
    @test prob.ps[c] === false
end
