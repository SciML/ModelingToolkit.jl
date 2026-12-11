using ModelingToolkitBase, DiffEqBase, LinearAlgebra, Test
using ModelingToolkitBase: t_nounits as t, D_nounits as Dt
using ModelingToolkitBase: VariableUnit, get_unit, setmetadata
using DynamicQuantities: @u_str
using Logging: Warn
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

@testset "PDESystem tuple inputs" begin
    @parameters x a
    @variables u(..) v(..)
    Dxx = Differential(x)^2
    eqs = (Dt(u(t, x)) ~ a * Dxx(u(t, x)), Dt(v(t, x)) ~ a * Dxx(v(t, x)))
    bcs = (
        u(0, x) ~ sin(π * x), u(t, 0) ~ 0, u(t, 1) ~ 0,
        v(0, x) ~ sin(2 * π * x), v(t, 0) ~ 0, v(t, 1) ~ 0,
    )
    domains = [t ∈ (0.0, 1.0), x ∈ (0.0, 1.0)]
    analytic = (
        u(t, x) ~ exp(-a * π^2 * t) * sin(π * x),
        v(t, x) ~ exp(-a * (2 * π)^2 * t) * sin(2 * π * x),
    )

    @named sys = PDESystem(eqs, bcs, domains, (t, x), (u, v), (a => 2,); analytic)
    @test isequal(sys.eqs, [eqs...])
    @test isequal(Tuple(sys.bcs), bcs)
    @test isequal(Tuple(sys.ivs), (t, x))
    @test isequal(Tuple(sys.dvs), (u, v))
    @test isequal(Tuple(sys.ps), (a => 2,))
    @test isequal(independent_variables(sys), [t, x])
    @test isequal(parameters(sys), [a])
    @test length(sys.analytic_func) == 2
    @test sys.analytic_func[u(t, x)]([0.4], 0.25, 0.25) ≈ sqrt(0.5) * exp(-π^2 / 10)
    @test sys.analytic_func[v(t, x)]([0.4], 0.25, 0.25) ≈ exp(-2 * π^2 / 5)

    @named child = PDESystem(eqs[2], collect(bcs[4:6]), domains, [t, x], [v], [a])
    @named parent_sys = PDESystem(
        eqs[1], bcs[1:3], domains, (t, x), (u,), (a,); systems = [child]
    )
    @test getname.(unknowns(parent_sys)) == [:u, :child₊v]
end

@testset "PDESystem explicit absent parameters" begin
    @parameters x
    @variables w(..)
    Dx = Differential(x)
    @named sys = PDESystem(
        Dx(w(x)) ~ 1, [w(0) ~ 0], [x ∈ (0.0, 1.0)], [x], [w], nothing;
        analytic = [w(x) ~ x]
    )
    @test sys.ps === nothing
    @test :w in propertynames(sys)
    @test sys.analytic_func[w(x)]((), 0.25) == 0.25
    @test isempty(parameters(sys))
    @test_throws ArgumentError sys.nonexistent
end

@testset "PDESystem native array equation units" begin
    @parameters z [unit = u"m"] rate [unit = u"m^-1"] bad_rate [unit = u"s^-1"]
    @variables field(z)[1:2]
    Dz = Differential(z)
    eq = Dz(field) ~ [rate, 2 * rate]
    bad_eq = Dz(field) ~ [rate, bad_rate]
    bcs = [field[1] ~ 0, field[2] ~ 0]
    domains = [z ∈ (1.0, 2.0)]
    dvs = [field[1], field[2]]
    ps = [rate, bad_rate]
    scalar_eqs = [Dz(field[1]) ~ rate, Dz(field[2]) ~ 2 * rate]

    @named scalar_sys = PDESystem(scalar_eqs, bcs, domains, [z], dvs, ps)
    @test isequal(scalar_sys.eqs, scalar_eqs)
    @test isequal(
        PDESystem(eq, bcs, domains, [z], dvs, ps; name = :array_sys).eqs, [eq]
    )
    @test_throws ModelingToolkitBase.ValidationError PDESystem(
        (bad_eq,), bcs, domains, (z,), dvs, (rate, bad_rate); name = :incompatible
    )

    @variables A::Vector{Real} B::Vector{Real}
    unknown_shape_eq = Equation(A, B)
    @test isequal(
        PDESystem(
            [unknown_shape_eq], Equation[], domains, [z], [A, B]; name = :unknown_shape
        ).eqs, [unknown_shape_eq]
    )
    @test isequal(
        PDESystem(
            [unknown_shape_eq, eq], bcs, domains, [z], [A, B, dvs...], ps; name = :mixed_shapes
        ).eqs, [unknown_shape_eq, eq]
    )

    @testset "zero-length array equations" begin
        @variables empty_metres[1:0] [unit = u"m"]
        @variables empty_seconds[1:0] [unit = u"s"]
        @variables empty_length[1:0] [unit = u"m"]
        empty_bad = empty_metres ~ empty_seconds
        empty_good = empty_metres ~ empty_length
        empty_dvs = [empty_metres, empty_seconds]

        @test_throws ModelingToolkitBase.ValidationError PDESystem(
            empty_bad, Equation[], domains, [z], empty_dvs; name = :empty_single
        )
        @test_throws ModelingToolkitBase.ValidationError PDESystem(
            [empty_bad], Equation[], domains, [z], empty_dvs; name = :empty_vector
        )
        @test isequal(
            PDESystem(
                empty_good, Equation[], domains, [z], [empty_metres, empty_length];
                name = :empty_compatible
            ).eqs, [empty_good]
        )

        @test_throws ModelingToolkitBase.ValidationError PDESystem(
            [eq, empty_bad, unknown_shape_eq], bcs, domains, [z],
            [dvs..., empty_dvs..., A, B], ps; name = :mixed_incompatible
        )
        mixed = [eq, empty_good, unknown_shape_eq]
        @test isequal(
            PDESystem(
                mixed, bcs, domains, [z], [dvs..., empty_metres, empty_length, A, B], ps;
                name = :mixed_compatible
            ).eqs, mixed
        )
    end
end

@testset "PDESystem units from wrapped arrays" begin
    @parameters z
    @variables A[1:2] [unit = u"m"]
    @variables B[1:2] [unit = u"s"]
    @variables C[1:2] [unit = u"m"]
    domains = [z ∈ (1.0, 2.0)]
    bcs = Equation[]
    incompatible = [A ~ B]
    compatible = [A ~ C]

    @test_logs (:warn, r"units .* do not match") min_level = Warn begin
        @test_throws ModelingToolkitBase.ValidationError PDESystem(
            incompatible, bcs, domains, [z], [A, B]; name = :incompatible
        )
    end
    @test isequal(
        PDESystem(compatible, bcs, domains, [z], [A, C]; name = :compatible).eqs, compatible
    )
    @test isequal(
        PDESystem(
            incompatible, bcs, domains, [z], [A, B]; checks = false, name = :unchecked
        ).eqs, incompatible
    )
end

@testset "PDESystem array validation diagnostics" begin
    @parameters z [unit = u"m"] rate [unit = u"m^-1"] bad_rate [unit = u"s^-1"]
    @variables field(z)[1:2] [unit = u"m"]
    Dz = Differential(z)
    compatible = Dz(field) ~ (rate .* field)
    incompatible = Dz(field) ~ (bad_rate .* field)
    domains = [z ∈ (1.0, 2.0)]
    bcs = Equation[]

    for input in (compatible, [compatible])
        @test_logs min_level = Warn begin
            sys = PDESystem(input, bcs, domains, [z], [field], [rate]; name = :compatible)
            @test isequal(sys.eqs, [compatible])
        end
    end
    for input in (incompatible, [incompatible])
        @test_logs (:warn, r"units .* do not match") min_level = Warn match_mode = :any begin
            @test_throws ModelingToolkitBase.ValidationError PDESystem(
                input, bcs, domains, [z], [field], [bad_rate]; name = :incompatible
            )
        end
    end
end

@testset "PDESystem native validation before scalarization" begin
    @parameters z [unit = u"m"] value_m [unit = u"m"]
    @variables A[1:3] [unit = u"m"] B[1:3] [unit = u"m"] C[1:3] [unit = u"m"]
    @variables S[1:3] [unit = u"s"] T[1:3] [unit = u"s"]
    domains = [z ∈ (1.0, 2.0)]
    bcs = Equation[]

    @testset "explicit array expression units" begin
        rhs = setmetadata(B .+ C, VariableUnit, u"s")
        matching_rhs = setmetadata(S .+ T, VariableUnit, u"m")
        @test get_unit(rhs) == u"s"

        bad = Equation(A, rhs)
        @test_throws ModelingToolkitBase.ValidationError PDESystem(
            [bad], bcs, domains, [z], [A, B, C]; name = :annotated_mismatch
        )
        good = Equation(A, matching_rhs)
        @test isequal(
            PDESystem(good, bcs, domains, [z], [A, S, T]; name = :annotated_match).eqs, [good]
        )

        elementwise = Equation(fill(value_m, 3), [value_m, 2 * value_m, 3 * value_m])
        mixed = [elementwise, good]
        @test isequal(
            PDESystem(mixed, bcs, domains, [z], [A, S, T], [value_m]; name = :mixed_match).eqs, mixed
        )
        @test_throws ModelingToolkitBase.ValidationError PDESystem(
            [elementwise, bad], bcs, domains, [z], [A, B, C], [value_m]; name = :mixed_mismatch
        )
    end

    @testset "direct equations with unequal sizes" begin
        @variables One[1:1] [unit = u"m"] Two[1:2] [unit = u"m"]
        for shorter in (One, Two)
            eq = Equation(shorter, A)
            for input in (eq, [eq])
                @test isequal(
                    PDESystem(input, bcs, domains, [z], [shorter, A]; name = :unequal_size).eqs, [eq]
                )
            end
        end

        # The native validator rejects symbolic array literals even when the elements agree.
        for count in (1, 2)
            eq = Equation(fill(value_m, count), fill(value_m, 3))
            for input in (eq, [eq])
                @test_throws ModelingToolkitBase.ValidationError PDESystem(
                    input, bcs, domains, [z], [A], [value_m]; name = :unequal_literal_size
                )
            end
        end
    end
end
