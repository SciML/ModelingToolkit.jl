using ModelingToolkitBase, DiffEqBase, LinearAlgebra, Test
using ModelingToolkitBase: t_nounits as t, D_nounits as Dt
using Symbolics: getname

# Define some variables
@parameters x
@constants h = 1
@variables u(..)
Dxx = Differential(x)^2
eq = Dt(u(t, x)) ~ h * Dxx(u(t, x))
bcs = [
    u(0, x) ~ -h * x * (x - 1) * sin(x),
    u(t, 0) ~ 0, u(t, 1) ~ 0,
]

domains = [
    t ∈ (0.0, 1.0),
    x ∈ (0.0, 1.0),
]

analytic = [u(t, x) ~ -h * x * (x - 1) * sin(x) * exp(-2 * h * t)]
analytic_function = (ps, t, x) -> -ps[1] * x * (x - 1) * sin(x) * exp(-2 * ps[1] * t)

@named pdesys = PDESystem(eq, bcs, domains, [t, x], [u], [h], analytic = analytic)
@show pdesys

@test all(isequal.(independent_variables(pdesys), [t, x]))

dx = 0:0.1:1
dt = 0:0.1:1

# Test generated analytic_func
@test all(
    pdesys.analytic_func[u(t, x)]([2], disct, discx) ≈
        analytic_function([2], disct, discx) for disct in dt, discx in dx
)

@named pdesys_with_default = PDESystem(
    eq, bcs, domains, [t, x], [u], [h => 1], analytic = analytic
)
@test all(
    pdesys_with_default.analytic_func[u(t, x)]([2], disct, discx) ≈
        analytic_function([2], disct, discx) for disct in dt, discx in dx
)

@testset "PDESystem analytic accessors" begin
    using ModelingToolkitBase: get_analytic, has_analytic, get_analytic_func,
        has_analytic_func
    @test has_analytic(pdesys)
    @test has_analytic_func(pdesys)
    @test isequal(get_analytic(pdesys), getfield(pdesys, :analytic))
    @test get_analytic_func(pdesys) === getfield(pdesys, :analytic_func)
    @test get_analytic_func(pdesys) isa Dict

    @named no_analytic = PDESystem(eq, bcs, domains, [t, x], [u], [h])
    @test get_analytic(no_analytic) === nothing
    @test get_analytic_func(no_analytic) === nothing

    @variables y(t)
    @named odesys = System([Dt(y) ~ -y], t)
    @test !has_analytic(odesys)
    @test !has_analytic_func(odesys)

    @static if VERSION >= v"1.11"
        for name in (:get_analytic, :has_analytic, :get_analytic_func, :has_analytic_func)
            @test Base.ispublic(ModelingToolkitBase, name)
        end
    end
end

# Test sys.x accessor pattern for PDESystem
using ModelingToolkitBase: renamespace, does_namespacing

@testset "PDESystem property accessor (sys.x)" begin
    @parameters y α β
    @variables v(..) w(..)
    Dy = Differential(y)
    eq2 = [
        Dt(v(t, y)) ~ α * Dy(Dy(v(t, y))),
        Dt(w(t, y)) ~ β * Dy(Dy(w(t, y))),
    ]
    bcs2 = [
        v(0, y) ~ sin(y), w(0, y) ~ cos(y),
        v(t, 0) ~ 0, v(t, 1) ~ 0,
        w(t, 0) ~ 1, w(t, 1) ~ 1,
    ]
    domains2 = [t ∈ (0.0, 1.0), y ∈ (0.0, 1.0)]

    @named pdesys2 = PDESystem(eq2, bcs2, domains2, [t, y], [v, w], [α, β])

    # PDESystem does namespacing by default (not complete), matching System behavior
    @test does_namespacing(pdesys2)

    # Access dependent variables (namespaced, matching System behavior)
    @test !isequal(v, pdesys2.v)
    @test isequal(renamespace(pdesys2, v), pdesys2.v)
    @test !isequal(w, pdesys2.w)
    @test isequal(renamespace(pdesys2, w), pdesys2.w)

    # Access parameters (namespaced)
    @test !isequal(α, pdesys2.α)
    @test isequal(renamespace(pdesys2, α), pdesys2.α)
    @test !isequal(β, pdesys2.β)
    @test isequal(renamespace(pdesys2, β), pdesys2.β)

    # Access independent variables — IVs are not namespaced
    @test isequal(t, pdesys2.t)
    @test isequal(y, pdesys2.y)

    # Nonexistent variable throws
    @test_throws ArgumentError pdesys2.nonexistent

    # propertynames lists all accessible names
    pnames = propertynames(pdesys2)
    @test :v ∈ pnames
    @test :w ∈ pnames
    @test :α ∈ pnames
    @test :β ∈ pnames
    @test :t ∈ pnames
    @test :y ∈ pnames

    # Struct field access still works
    @test pdesys2.eqs isa Vector
    @test length(pdesys2.eqs) == 2
    @test pdesys2.bcs isa Vector
end

@testset "PDESystem input and output roles" begin
    @variables state(..) ordinary(..)
    @variables input_field(..) [input = true]
    @variables output_field(..) [output = true]
    @variables input_output_field(..) [input = true, output = true]
    @variables disabled_field(..) [input = false, output = false]
    @variables array_input(..)[1:2] [input = true]

    role_eq = Dt(state(t, x)) ~ input_field(t, x)
    role_dvs = [
        state, output_field, ordinary, input_field, input_output_field,
        disabled_field, array_input,
    ]
    @named role_sys = PDESystem(role_eq, [], domains, [t, x], role_dvs)

    @test isequal(
        ModelingToolkitBase.inputs(role_sys),
        [input_field, input_output_field, array_input]
    )
    @test isequal(ModelingToolkitBase.outputs(role_sys), [output_field])
    @test ModelingToolkitBase.has_inputs(role_sys)
    @test ModelingToolkitBase.has_outputs(role_sys)
    @test isequal(ModelingToolkitBase.unknowns(role_sys), role_dvs)

    called_dvs = [
        state(t, x), input_field(t, x), output_field(t, x), array_input(t, x),
    ]
    @named called_role_sys = PDESystem(role_eq, [], domains, [t, x], called_dvs)
    @test isequal(
        ModelingToolkitBase.inputs(called_role_sys), [input_field(t, x), array_input(t, x)]
    )
    @test isequal(ModelingToolkitBase.outputs(called_role_sys), [output_field(t, x)])

    unwrapped_dvs = ModelingToolkitBase.unwrap.(
        [
            state, input_field, output_field, array_input,
        ]
    )
    @named unwrapped_role_sys = PDESystem(role_eq, [], domains, [t, x], unwrapped_dvs)
    @test isequal(ModelingToolkitBase.inputs(unwrapped_role_sys), unwrapped_dvs[[2, 4]])
    @test isequal(ModelingToolkitBase.outputs(unwrapped_role_sys), unwrapped_dvs[[3]])
    @test isequal(ModelingToolkitBase.unknowns(unwrapped_role_sys), unwrapped_dvs)

    @named no_role_sys = PDESystem(
        Dt(state(t, x)) ~ 0, [], domains, [t, x], [state, ordinary]
    )
    @test isempty(ModelingToolkitBase.inputs(no_role_sys))
    @test isempty(ModelingToolkitBase.outputs(no_role_sys))
    # `has_*` reports accessor availability, as it does for an empty `System` field.
    @test ModelingToolkitBase.has_inputs(no_role_sys)
    @test ModelingToolkitBase.has_outputs(no_role_sys)
end

@testset "PDESystem property accessor without parameters" begin
    @parameters z
    @variables f(..)
    Dz = Differential(z)
    eq3 = Dt(f(t, z)) ~ Dz(Dz(f(t, z)))
    bcs3 = [f(0, z) ~ sin(z), f(t, 0) ~ 0, f(t, 1) ~ 0]
    domains3 = [t ∈ (0.0, 1.0), z ∈ (0.0, 1.0)]

    @named pdesys3 = PDESystem(eq3, bcs3, domains3, [t, z], [f])

    # Access dependent variable (namespaced)
    @test isequal(renamespace(pdesys3, f), pdesys3.f)

    # Access independent variables (not namespaced)
    @test isequal(t, pdesys3.t)
    @test isequal(z, pdesys3.z)
end

@testset "PDESystem property accessor with subsystems" begin
    @parameters s2 γ
    @variables p(..) q(..)
    Ds2 = Differential(s2)

    eq_inner = [Dt(p(t, s2)) ~ γ * Ds2(p(t, s2))]
    bcs_inner = [p(0, s2) ~ sin(s2), p(t, 0) ~ 0, p(t, 1) ~ 0]
    domains_inner = [t ∈ (0.0, 1.0), s2 ∈ (0.0, 1.0)]
    @named inner = PDESystem(eq_inner, bcs_inner, domains_inner, [t, s2], [p], [γ])

    eq_outer = [Dt(q(t, s2)) ~ Ds2(q(t, s2))]
    bcs_outer = [q(0, s2) ~ cos(s2), q(t, 0) ~ 1, q(t, 1) ~ 1]
    domains_outer = [t ∈ (0.0, 1.0), s2 ∈ (0.0, 1.0)]
    @named outer = PDESystem(
        eq_outer, bcs_outer, domains_outer, [t, s2], [q], [γ];
        systems = [inner]
    )

    # Subsystem should be listed in propertynames
    @test :inner ∈ propertynames(outer)

    # Access own variables (namespaced)
    @test isequal(renamespace(outer, q), outer.q)
end

@testset "PDESystem symbolic array inputs" begin
    @parameters z[1:2]
    @variables a(z...)[1:2]
    Dz = Differential(z[1])
    zdomains = [z[1] ∈ (0.0, 1.0), z[2] ∈ (0.0, 1.0)]
    @named sys = PDESystem(Dz.(a) .~ 0, a .~ 0, zdomains, z, a)

    @test sys.eqs isa Vector{Equation}
    @test isequal(sys.eqs, [Dz(a[1]) ~ 0, Dz(a[2]) ~ 0])
    @test sys.bcs isa Vector{Equation}
    @test isequal(sys.bcs, [a[1] ~ 0, a[2] ~ 0])
    @test sys.ivs isa Vector && isequal(sys.ivs, [z[1], z[2]])
    @test sys.dvs isa Vector && isequal(sys.dvs, [a[1], a[2]])

    # Names are looked up as for listed variables: a listed element is returned as given
    @named one_iv = PDESystem(Dz.(a) .~ 0, [], [], [z[2]], [a])
    @test isequal(one_iv.z, z[2])

    # Array equations in a list; an array of variables in a list stays one entry
    @variables w(t, x)[1:2]
    @named nested = PDESystem(
        [Dt(w) ~ [0, 0]], [w ~ [0, 0], u(t, 0) ~ 0], domains, [t, x], [w, u]
    )
    @test isequal(nested.eqs, [Dt(w[1]) ~ 0, Dt(w[2]) ~ 0])
    @test isequal(nested.bcs, [w[1] ~ 0, w[2] ~ 0, u(t, 0) ~ 0])
    @test isequal(nested.dvs, [w, u])

    # One analytic solution for an array of dependent variables, and an array parameter
    @parameters p[1:2]
    @named arr_analytic = PDESystem(
        Dt(w) ~ [0, 0], [], domains, [t, x], [w], [p], analytic = w ~ [p[1] * x, p[2] * x]
    )
    @test arr_analytic.analytic_func[w]([[2, 3]], 0.0, 0.5) ≈ [1.0, 1.5]
    @test isequal(arr_analytic.ps, [p])
end

@testset "PDESystem analytic solutions of array variables" begin
    @variables a(t, x)[1:2]
    @parameters α
    eqs = Dt.(a) .~ 0
    # One solution per element, for the array or its listed elements
    for dependent in (a, collect(a))
        @named sys = PDESystem(
            eqs, [], [], [t, x], dependent, [α], analytic = a .~ [α * x, 2x]
        )
        @test sys.analytic_func[a[1]]([3], 0.0, 0.5) == 1.5
        @test sys.analytic_func[a[2]]([3], 0.0, 0.5) == 1.0
    end

    # One solution per entry of `dvs`, as before: an array equation does not count per element
    for (dependent, solution) in (
            (a, a ~ [x, 2x]), (a, [a[1] ~ x]), ([a], a .~ [x, 2x]),
            ([a], [a[1] ~ x, a[1] ~ 2x]),
        )
        @test_throws ArgumentError PDESystem(
            eqs, [], [], [t, x], dependent, analytic = solution, name = :bad
        )
    end

    # A solution is keyed by its left-hand side
    @variables s(t)[1:1] v(t)
    @named partly = PDESystem(
        s ~ [0], [], [], t, [s[1], v], analytic = [s ~ [t], v ~ 2t]
    )
    @test partly.analytic_func[s]([], 2.0) == [2.0]
    @test partly.analytic_func[v]([], 2.0) == 4.0
end

@testset "PDESystem tuple inputs" begin
    @variables v(..)
    @parameters α
    eqs = (eq, Dt(v(t, x)) ~ α * Dxx(v(t, x)))
    tuple_bcs = (u(0, x) ~ 0, v(0, x) ~ 0)
    @named sys = PDESystem(
        eqs, tuple_bcs, Tuple(domains), (t, x), (u, v), (h => 1, α => 2),
        analytic = (u(t, x) ~ h * x, v(t, x) ~ α * x)
    )

    @test isequal(sys.eqs, collect(eqs))
    @test sys.bcs isa Vector{Equation} && isequal(sys.bcs, collect(tuple_bcs))
    @test isequal(sys.ivs, [t, x]) && isequal(sys.dvs, [u, v])
    @test sys.ps isa Vector && isequal(first.(sys.ps), [h, α])
    @test sys.analytic_func[u(t, x)]([3, 5], 0.0, 0.5) == 1.5
    @test sys.analytic_func[v(t, x)]([3, 5], 0.0, 0.5) == 2.5
end

@testset "PDESystem scalar inputs" begin
    @named sys = PDESystem(eq, bcs[1], domains, x, u(t, x), h)
    @test isequal(sys.eqs, [eq]) && isequal(sys.bcs, [bcs[1]])
    @test isequal(sys.ivs, [x]) && isequal(sys.dvs, [u(t, x)]) && isequal(sys.ps, [h])

    @named paired = PDESystem(eq, [], domains[1], t, u, h => 1)
    @test sys.bcs isa Vector{Equation} && paired.bcs isa Vector{Equation}
    @test isempty(paired.bcs)
    @test isequal(paired.dvs, [u]) && isequal(first.(paired.ps), [h])

    # `ps = nothing` is the same as leaving `ps` unset
    @named no_ps = PDESystem(eq, bcs, domains, [t, x], [u], nothing)
    @test no_ps.ps isa SciMLBase.NullParameters
    @test isempty(parameters(no_ps))

    # ...but still collects the parameters of its subsystems, as `ps = []` does
    @parameters α
    @named child = PDESystem(eq, bcs, domains, [t, x], [u], [α])
    @named parent = PDESystem(eq, bcs, domains, [t, x], [u], nothing; systems = [child])
    @named parent_empty = PDESystem(eq, bcs, domains, [t, x], [u], []; systems = [child])
    @test length(parameters(parent)) == 1
    @test isequal(parameters(parent), parameters(parent_empty))
end

@testset "PDESystem iterator inputs" begin
    @variables v(..)
    @named sys = PDESystem(
        (e for e in [eq, eq]), (b for b in bcs), domains,
        Iterators.flatten(([t], [x])), Iterators.flatten(([u], [v]))
    )
    @test isequal(sys.eqs, [eq, eq]) && isequal(sys.bcs, bcs)
    @test isequal(sys.ivs, [t, x]) && isequal(sys.dvs, [u, v])

    @named large = PDESystem(fill(eq, 10_000), bcs, domains, [t, x], [u])
    @test large.eqs isa Vector{Equation} && length(large.eqs) == 10_000
end

@testset "PDESystem keeps array equations whose sides differ in shape" begin
    @variables a[1:2]
    for given in (Equation(a, [0]), Equation(a, [0, 0, 0]), Equation(a, 0), Equation(0, a))
        @named sys = PDESystem(given, [given], domains, [t, x], [u])
        @test isequal(sys.eqs, [given]) && isequal(sys.bcs, [given])
    end
end

@testset "PDESystem keeps matrix equations that stay symbolic when collected" begin
    @variables a(t)[1:2, 1:2] b(t)[1:2, 1:2]
    for given in (b ~ a^2, b ~ a * a, b ~ transpose(a^2), b ~ sin.(a^2))
        @named sys = PDESystem([given], [], [], [t], [a, b])
        @test length(sys.eqs) == 1 && isequal(only(sys.eqs), given)
    end
end

@testset "PDESystem keeps broadcast equations that cannot be scalarized" begin
    @variables a(t)[1:2, 1:2] b(t)[1:2, 1:2]
    given = a .~ b^t
    @named listed = PDESystem([a ~ b], [given], [], [t], [a, b])
    @test length(listed.bcs) == 1 && isequal(only(listed.bcs), given)
    @named bare = PDESystem([a ~ b], given, [], [t], [a, b])
    @test length(bare.bcs) == 1 && isequal(only(bare.bcs), given)
    @named equation = PDESystem(given, [], [], [t], [a, b])
    @test length(equation.eqs) == 1 && isequal(only(equation.eqs), given)
    @named ic = PDESystem([a ~ b], [a .~ sin.(b^t)], [], [t], [a, b])
    @test length(ic.bcs) == 1
end

@testset "PDESystem keeps arrays that scalarize to themselves" begin
    @variables a(t)[1:2, 1:2] b(t)[1:2, 1:2]
    given = Symbolics.unwrap(b^t)
    @named sys = PDESystem([given], [], [], [t], [a])
    @test length(sys.eqs) == 1 && isequal(only(sys.eqs), given)
    @named direct = PDESystem(given, [], [], [t], [a])
    @test length(direct.eqs) == 1 && isequal(only(direct.eqs), given)
end

@testset "PDESystem accepts array literals of equations" begin
    @variables a(t) b(t)
    literal = Symbolics.Arr([a ~ 0, b ~ 1])
    @named sys = PDESystem(literal, literal, [], [t], [a, b], analytic = literal)
    @test isequal(sys.eqs, [a ~ 0, b ~ 1]) && isequal(sys.bcs, [a ~ 0, b ~ 1])
    @test sys.eqs isa Vector{Equation}
    @named listed = PDESystem([literal], [literal], [], [t], [a, b])
    @test isequal(listed.eqs, [a ~ 0, b ~ 1]) && isequal(listed.bcs, [a ~ 0, b ~ 1])
    @test listed.eqs isa Vector{Equation}
end

@testset "PDESystem keeps nested equations" begin
    @variables ψ(..) a[1:2]
    complex_eq = Dt(ψ(t, x)) ~ im * Dxx(ψ(t, x))
    complex_bc = ψ(t, 0) ~ cos(t) + im * sin(t)
    @named sys = PDESystem([complex_eq], [complex_bc, ψ(t, 1) ~ 0], domains, [t, x], [ψ])
    @test length(sys.eqs) == 1 && isequal(sys.eqs[1], complex_eq)
    @test length(sys.bcs) == 2 && isequal(sys.bcs[1], complex_bc)
    @test isequal(sys.bcs[2], ψ(t, 1) ~ 0)

    # A complex analytic solution with its function supplied
    complex_solution = ψ(t, x) ~ cos(t) + im * sin(t)
    @named solved = PDESystem(
        [complex_eq], [], domains, [t, x], [ψ], analytic = [complex_solution],
        analytic_func = Dict(ψ(t, x) => (ps, t, x) -> cis(t))
    )
    @test length(solved.analytic) == 1 && isequal(only(solved.analytic), complex_solution)
    @test solved.analytic_func[ψ(t, x)]([], 0.0, 0.5) == 1

    # A symbolic array of equations in a list is still expanded
    @named listed = PDESystem(eq, [a .~ 0, bcs[1]], domains, [t, x], [u])
    @test isequal(listed.bcs, [a[1] ~ 0, a[2] ~ 0, bcs[1]])
end

@testset "PDESystem arrays of unknown size" begin
    @variables a(t)::Vector{Real} b(t)::Vector{Real} c(t)[1:2]
    @parameters p::Vector{Real}
    ode = Dt(u(t, x)) ~ 0

    # Equations which cannot be expanded are stored as given
    for given in (
            Equation(a, b), Equation(a, c), Equation(c, a), Equation(a, 0), Equation(0, a),
        )
        @named sys = PDESystem([given], given, [], [t], [a, b])
        @test sys.eqs isa Vector{Equation} && isequal(sys.eqs, [given])
        @test sys.bcs isa Vector{Equation} && isequal(sys.bcs, [given])
    end
    @named single = PDESystem(Equation(a, b), [], [], [t], [a, b])
    @test isequal(single.eqs, [Equation(a, b)])

    # A symbolic array of unknown size stays a single value, alone or in a list
    for container in (a, [a])
        @named sys = PDESystem(container, container, [], [t], [u])
        @test length(sys.eqs) == 1 && isequal(only(sys.eqs), a)
        @test length(sys.bcs) == 1 && isequal(only(sys.bcs), a)
    end
    for container in (p, [p])
        @named sys = PDESystem(ode, [], [], container, [u])
        @test length(sys.ivs) == 1 && isequal(only(sys.ivs), p)
        @named sys = PDESystem(ode, [], [], [t], [u], container)
        @test length(sys.ps) == 1 && isequal(only(sys.ps), p)
    end
    for container in (a, [a])
        @named sys = PDESystem(ode, [], [], [t], container, analytic = Equation(a, b))
        @test length(sys.dvs) == 1 && isequal(only(sys.dvs), a)
    end
end

struct PDERecord
    x::Real
    y::Real
end
@symstruct PDERecord

@testset "PDESystem record equations" begin
    @variables r(t)::PDERecord q(t)::PDERecord
    given = r ~ q
    @named sys = PDESystem([given], given, domains, [t, x], [u])
    @test length(sys.eqs) == 1 && isequal(only(sys.eqs), given)
    @test length(sys.bcs) == 1 && isequal(only(sys.bcs), given)
end

@testset "PDESystem heat mode" begin
    heat_bcs = [u(0, x) ~ sin(π * x), u(t, 0) ~ 0, u(t, 1) ~ 0]
    @named heat = PDESystem(
        eq, heat_bcs, domains, [t, x], [u], [h],
        analytic = u(t, x) ~ sin(π * x) * exp(-h * π^2 * t)
    )
    f(τ, ξ) = heat.analytic_func[u(t, x)]([2], τ, ξ)
    δ = 1.0e-4
    for τ in (0.1, 0.25), ξ in (0.3, 0.5)
        ∂t = (f(τ + δ, ξ) - f(τ - δ, ξ)) / 2δ
        ∂xx = (f(τ, ξ + δ) - 2f(τ, ξ) + f(τ, ξ - δ)) / δ^2
        @test ∂t ≈ 2∂xx rtol = 1.0e-5
    end
end

using DynamicQuantities
using ModelingToolkitBase: ValidationError

@testset "PDESystem unit checks on symbolic arrays" begin
    @parameters y [unit = u"m"]
    @variables c(y)[1:2] [unit = u"K"]
    @constants g = 1.0 [unit = u"K/m"]
    Dy = Differential(y)
    ydomain = [y ∈ (0.0, 1.0)]
    @named sys = PDESystem(Dy.(c) .~ g, [], ydomain, [y], c)
    @test isequal(sys.eqs, [Dy(c[1]) ~ g, Dy(c[2]) ~ g])
    @test_throws ValidationError PDESystem(
        Dy.(c) .~ [g, y], [], ydomain, [y], c, name = :bad
    )

    # The dependent variable array is the only source of units
    @parameters s
    @variables d(s)[1:2] [unit = u"K"]
    @constants k = 1.0 [unit = u"K"]
    sdomain = [s ∈ (0.0, 1.0)]
    @named units = PDESystem(d .~ [k, k], [], sdomain, [s], d)
    @test isequal(units.eqs, [d[1] ~ k, d[2] ~ k])
    @test_throws ValidationError PDESystem(d .~ [1, 1], [], sdomain, [s], d, name = :bad)
end

@testset "PDESystem unit checks on entries of a symbolic array literal" begin
    @variables p(t) [unit = u"K"] q(t) [unit = u"K"]
    literal = Symbolics.Arr([p, q])
    @test_throws ValidationError PDESystem(
        [p ~ 1, q ~ 2], [], [], [t], literal, name = :bad
    )
    @named units = PDESystem([p ~ p, q ~ q], [], [], [t], literal)
    @test length(units.eqs) == 2
end
