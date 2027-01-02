using ModelingToolkitBase, Symbolics, Test
using ModelingToolkitBase: get_namespace, has_var, inputs, outputs, is_bound, bound_inputs,
    unbound_inputs, bound_outputs, unbound_outputs, isinput, isoutput,
    ExtraVariablesSystemException
using NonlinearSolve
using SymbolicIndexingInterface: is_parameter
using ModelingToolkitBase: t_nounits as t, D_nounits as D

@variables xx(t) some_input(t) [input = true]
eqs = [D(xx) ~ some_input]
@named model = System(eqs, t)
err = @isdefined(ModelingToolkit) ? ModelingToolkit.StateSelection.ExtraVariablesSystemException : ExtraVariablesSystemException
@test_throws err mtkcompile(model)
if @isdefined(ModelingToolkit)
    err = "In particular, the unset input(s) are:\n some_input(t)"
    @test_throws err mtkcompile(model)
end

# Test input handling
@variables x(t) u(t) [input = true] v(t)[1:2] [input = true]
@test isinput(u)
@test !isoutput(u)

@named sys = System([D(x) ~ -x + u], t) # both u and x are unbound
@named sys1 = System([D(x) ~ -x + v[1] + v[2]], t) # both v and x are unbound
@named sys2 = System([D(x) ~ -sys.x], t, systems = [sys]) # this binds sys.x in the context of sys2, sys2.x is still unbound
@named sys21 = System([D(x) ~ -sys1.x], t, systems = [sys1]) # this binds sys.x in the context of sys2, sys2.x is still unbound
@named sys3 = System([D(x) ~ -sys.x + sys.u], t, systems = [sys]) # This binds both sys.x and sys.u
@named sys31 = System([D(x) ~ -sys1.x + sys1.v[1]], t, systems = [sys1]) # This binds both sys.x and sys1.v[1]

@named sys4 = System([D(x) ~ -sys.x, u ~ sys.u], t, systems = [sys]) # This binds both sys.x and sys3.u, this system is one layer deeper than the previous. u is directly forwarded to sys.u, and in this case sys.u is bound while u is not

@test has_var(x ~ 1, x)
@test has_var(1 ~ x, x)
@test has_var(x + x, x)
@test !has_var(2 ~ 1, x)

@test get_namespace(x) == ""
@test get_namespace(sys.x) == "sys"
@test get_namespace(sys2.x) == "sys2"
@test get_namespace(sys2.sys.x) == "sys2₊sys"
@test get_namespace(sys21.sys1.v) == "sys21₊sys1"

@test !is_bound(sys, u)
@test !is_bound(sys, x)
@test !is_bound(sys, sys.u)
@test is_bound(sys2, sys.x)
@test !is_bound(sys2, sys.u)
@test !is_bound(sys2, sys2.sys.u)
@test is_bound(sys21, sys1.x)
@test !is_bound(sys21, sys1.v[1])
@test !is_bound(sys21, sys1.v[2])
@test is_bound(sys31, sys1.v[1])
@test !is_bound(sys31, sys1.v[2])

# simplification turns input variables into parameters
ssys = mtkcompile(sys, inputs = [u], outputs = [])
@test is_parameter(ssys, unbound_inputs(ssys)[])
@test !is_bound(ssys, u)
@test u ∈ Set(unbound_inputs(ssys))

fsys2 = flatten(sys2)
@test is_bound(fsys2, sys.x)
@test !is_bound(fsys2, sys.u)
@test !is_bound(fsys2, sys2.sys.u)

@test is_bound(sys3, sys.u) # I would like to write sys3.sys.u here but that's not how the variable is stored in the equations
@test is_bound(sys3, sys.x)

@test is_bound(sys4, sys.u)
@test !is_bound(sys4, u)

fsys4 = flatten(sys4)
@test is_bound(fsys4, sys.u)
@test !is_bound(fsys4, u)

@test isequal(inputs(sys), [u])
@test isequal(inputs(sys2), [sys.u])

@test isempty(bound_inputs(sys))
@test isequal(unbound_inputs(sys), [u])

@test isempty(bound_inputs(sys2))
@test isempty(bound_inputs(fsys2))
@test isequal(unbound_inputs(sys2), [sys.u])
@test isequal(unbound_inputs(fsys2), [sys.u])

@test isequal(bound_inputs(sys3), [sys.u])
@test isempty(unbound_inputs(sys3))

# Test output handling
@variables x(t) y(t) [output = true]
@test isoutput(y)
@test !isinput(y)
@named sys = System([D(x) ~ -x, y ~ x], t) # both y and x are unbound
syss = mtkcompile(sys, outputs = [y]) # This makes y an observed variable

@named sys2 = System([D(x) ~ -sys.x, y ~ sys.y], t, systems = [sys])

@test !is_bound(sys, y)
@test !is_bound(sys, x)
@test !is_bound(sys, sys.y)

@test !is_bound(syss, y)
@test !is_bound(syss, x)
@test !is_bound(syss, sys.y)

@test isequal(unbound_outputs(sys), [y])
@test isequal(unbound_outputs(syss), [y])

@test isequal(unbound_outputs(sys2), [y])
@test isequal(bound_outputs(sys2), [sys.y])

syss = mtkcompile(sys2, outputs = [sys.y])

@test !is_bound(syss, y)
@test !is_bound(syss, x)
@test is_bound(syss, sys.y)

#@test isequal(unbound_outputs(syss), [y])
@test isequal(bound_outputs(syss), [sys.y])

if @isdefined(ModelingToolkit)
    using ModelingToolkitStandardLibrary
    using ModelingToolkitStandardLibrary.Mechanical.Rotational
    @named inertia1 = Inertia(; J = 1)
    @named inertia2 = Inertia(; J = 1)
    @named spring = Rotational.Spring(; c = 10)
    @named damper = Rotational.Damper(; d = 3)
    @named torque = Torque(; use_support = false)
    @variables y(t) = 0
    eqs = [
        connect(torque.flange, inertia1.flange_a)
        connect(inertia1.flange_b, spring.flange_a, damper.flange_a)
        connect(inertia2.flange_a, spring.flange_b, damper.flange_b)
        y ~ inertia2.w + torque.tau.u
    ]
    model = System(
        eqs, t; systems = [torque, inertia1, inertia2, spring, damper],
        name = :name, guesses = [spring.flange_a.phi => 0.0]
    )
    model_outputs = [inertia1.w, inertia2.w, inertia1.phi, inertia2.phi]
    model_inputs = [torque.tau.u]
    op = Dict(torque.tau.u => 0.0)
    matrices, ssys = linearize(
        model, model_inputs, model_outputs; op,
        guesses = [inertia2.flange_a.phi => 0.0, inertia1.flange_b.phi => 0.0]
    )
    @test length(ModelingToolkit.outputs(ssys)) == 4

    let # Just to have a local scope for D
        matrices, ssys = linearize(
            model, model_inputs, [y]; op,
            guesses = [inertia2.flange_a.phi => 0.0, inertia1.flange_b.phi => 0.0]
        )
        A, B, C, D = matrices
        obsf = ModelingToolkit.build_explicit_observed_function(
            ssys,
            [y],
            inputs = [torque.tau.u]
        )
        x = randn(size(A, 1))
        u = randn(size(B, 2))
        p = getindex.(
            Ref(ModelingToolkit.initial_conditions_and_guesses(ssys)),
            parameters(ssys)
        )
        y1 = obsf(x, u, p, 0)
        y2 = C * x + D * u
        @test y1[] ≈ y2[]
    end
end

## Code generation with unbound inputs
@testset "generate_control_function with disturbance inputs" begin
    for split in [true, false]
        simplify = true

        @variables x(t) = 0 u(t) = 0 [input = true]
        eqs = [
            D(x) ~ -x + u,
        ]

        @named sys = System(eqs, t)
        f, dvs,
            ps, io_sys = ModelingToolkitBase.generate_control_function(
            sys, [u]; simplify, split
        )

        @test isequal(dvs[], x)
        @test isempty(ps)

        p = [rand()]
        x = [rand()]
        u = [rand()]
        @test f[1](x, u, p, 1) ≈ -x + u

        # With disturbance inputs
        @variables x(t) = 0 u(t) = 0 [input = true] d(t) = 0
        eqs = [
            D(x) ~ -x + u + d^2,
        ]

        @named sys = System(eqs, t)
        f, dvs,
            ps,
            io_sys = ModelingToolkitBase.generate_control_function(
            sys, [u], [d]; simplify, split
        )

        @test isequal(dvs[], x)
        @test isempty(ps)

        p = [rand()]
        x = [rand()]
        u = [rand()]
        @test f[1](x, u, p, 1) ≈ -x + u

        ## With added d argument (deprecated `disturbance_argument` kwarg)
        @variables x(t) = 0 u(t) = 0 [input = true] d(t) = 0
        eqs = [
            D(x) ~ -x + u + d^2,
        ]

        @named sys = System(eqs, t)
        @test_deprecated begin
            f, dvs,
                ps,
                io_sys = ModelingToolkitBase.generate_control_function(
                sys, [u], [d];
                simplify, split, disturbance_argument = true
            )

            @test isequal(dvs[], x)
            @test isempty(ps)

            p = [rand()]
            x = [rand()]
            u = [rand()]
            d = [rand()]
            @test f[1](x, u, p, t, d) ≈ -x + u + [d[]^2]
        end

        ## With added known disturbance argument (known_disturbance_inputs)
        @variables x(t) = 0 u(t) = 0 [input = true] d(t) = 0
        eqs = [
            D(x) ~ -x + u + d^2,
        ]

        @named sys = System(eqs, t)
        f, dvs,
            ps,
            io_sys = ModelingToolkitBase.generate_control_function(
            sys, [u];
            known_disturbance_inputs = [d],
            simplify, split
        )

        @test isequal(dvs[], x)
        @test isempty(ps)

        p = [rand()]
        x = [rand()]
        u = [rand()]
        d = [rand()]
        @test f[1](x, u, p, t, d) ≈ -x + u + [d[]^2]

        ## Test mixed known and unknown disturbances
        @variables x(t) = 0 u(t) = 0 [input = true] d1(t) = 0 d2(t) = 0
        eqs = [
            D(x) ~ -x + u + d1^2 + d2^3,
        ]

        @named sys = System(eqs, t)
        f, dvs,
            ps,
            io_sys = ModelingToolkitBase.generate_control_function(
            sys, [u], [d1];           # d1 is unknown (set to zero)
            known_disturbance_inputs = [d2],     # d2 is known (function argument)
            simplify, split
        )

        @test isequal(dvs[], x)
        @test isempty(ps)

        p = [rand()]
        x = [rand()]
        u = [rand()]
        d2_val = [rand()]
        # d1 is set to zero, so only u and d2 affect the dynamics
        @test f[1](x, u, p, t, d2_val) ≈ -x + u + [d2_val[]^3]
    end
end

## more complicated system

@variables u(t) [input = true]

function Mass(; name, m = 1.0, p = 0, v = 0)
    @variables y(t) = 0 [output = true]
    ps = @parameters m = m
    sts = @variables pos(t) = p vel(t) = v
    eqs = [
        D(pos) ~ vel
        y ~ pos
    ]
    return System(eqs, t, [pos, vel, y], ps; name)
end

function MySpring(; name, k = 1.0e4)
    ps = @parameters k = k
    @variables x(t) = 0 # Spring deflection
    return System(Equation[], t, [x], ps; name)
end

function MyDamper(; name, c = 10)
    ps = @parameters c = c
    @variables vel(t) = 0
    return System(Equation[], t, [vel], ps; name)
end

function SpringDamper(; name, k = false, c = false)
    spring = MySpring(; name = :spring, k)
    damper = MyDamper(; name = :damper, c)
    return compose(
        System(Equation[], t; name),
        spring, damper
    )
end

connect_sd(sd, m1, m2) = [sd.spring.x ~ m1.pos - m2.pos, sd.damper.vel ~ m1.vel - m2.vel]
sd_force(sd) = -sd.spring.k * sd.spring.x - sd.damper.c * sd.damper.vel

# Parameters
m1 = 1
m2 = 1
k = 1000
c = 10

@named mass1 = Mass(; m = m1)
@named mass2 = Mass(; m = m2)
@named sd = SpringDamper(; k, c)

eqs = [
    connect_sd(sd, mass1, mass2)
    D(mass1.vel) ~ (sd_force(sd) + u) / mass1.m
    D(mass2.vel) ~ (-sd_force(sd)) / mass2.m
]
@named _model = System(eqs, t)
@named model = compose(_model, mass1, mass2, sd);

f, dvs, ps, io_sys = ModelingToolkitBase.generate_control_function(
    model, [u]; simplify = true
)
@test length(dvs) == 4
p = MTKParameters(io_sys, [io_sys.u => NaN])
x = ModelingToolkitBase.varmap_to_vars(
    merge(
        ModelingToolkitBase.initial_conditions(model),
        Dict(D.(unknowns(model)) .=> 0.0)
    ), dvs
)
u = [rand()]
out = f[1](x, u, p, 1)
i = findfirst(isequal(u[1]), out)
@test i isa Int
@test iszero(out[[1:(i - 1); (i + 1):end]])

@variables x(t) u(t) [input = true]
eqs = [D(x) ~ u]
@named sys = System(eqs, t)
@test_nowarn mtkcompile(sys, inputs = [u], outputs = [])

@testset "IO canonicalization" begin
    @variables x(t)[1:3] = zeros(3)
    @variables u(t)[1:2]
    y₁, y₂, y₃ = x
    u1, u2 = u
    k₁, k₂, k₃ = 1, 1, 1
    eqs = [
        D(y₁) ~ -k₁ * y₁ + k₃ * y₂ * y₃ + u1
        D(y₂) ~ k₁ * y₁ - k₃ * y₂ * y₃ - k₂ * y₂^2 + u2
        y₁ + y₂ + y₃ ~ 1
    ]

    @named sys = System(eqs, t)

    @test_throws "entire array must be an input" mtkcompile(sys; inputs = [u1])
    @test_throws "entire array must be an disturbance input" mtkcompile(sys; disturbance_inputs = [x[1]])
    @test_throws "sorted order" mtkcompile(sys; inputs = [u2, u1])
    @test_throws "sorted order" mtkcompile(sys; disturbance_inputs = [u2, u1])

    ss1 = mtkcompile(sys; inputs = [u], outputs = [x])
    @test isequal(ModelingToolkitBase.inputs(ss1), [u1, u2])
    @test isequal(ModelingToolkitBase.outputs(ss1), [x[1], x[2], x[3]])
end

@testset "default_codegen_inputs: declared inputs on compiled hierarchical systems" begin
    # After mtkcompile flattens a hierarchical model, an effective input appears
    # in equations together with variables from other namespaces and is therefore
    # classified as bound, so `unbound_inputs` is empty. Input-aware codegen must
    # fall back to the inputs declared to `mtkcompile` instead of silently
    # generating input-free dynamics.
    function TestActuator(; name)
        @variables u(t) [input = true] o(t) [output = true]
        return System([o ~ 2u], t; name)
    end
    function TestPlant(; name)
        @variables y(t) i(t)
        return System([D(y) ~ -y + i], t; name)
    end
    @named act = TestActuator()
    @named plant = TestPlant()
    @named hier = System([plant.i ~ act.o], t; systems = [act, plant])
    hier = complete(hier)
    ss = mtkcompile(hier; inputs = [hier.act.u])

    @test isempty(unbound_inputs(ss))
    @test length(ModelingToolkitBase.default_codegen_inputs(ss)) == 1
    @test isequal(
        collect(ModelingToolkitBase.default_codegen_inputs(ss)),
        ModelingToolkitBase.inputs(ss)
    )

    # The `ODEInputFunction` default must pick up the declared input rather than
    # generating dynamics with the input bound to its operating-point value.
    f = ModelingToolkitBase.SciMLBase.ODEInputFunction(ss)
    p = ModelingToolkitBase.get_p(ss, Dict(hier.act.u => 0.0, hier.plant.y => 1.0))
    @test f([1.0], [0.0], p, 0.0) == [-1.0]
    @test f([1.0], [5.0], p, 0.0) == [9.0]

    # The control jacobian wrt the declared inputs is non-empty.
    @test size(ModelingToolkitBase.calculate_control_jacobian(ss)) == (1, 1)
end

@testset "ODEInputFunction jac/tgrad/controljac (#5382)" begin
    InputFn = ModelingToolkitBase.SciMLBase.ODEInputFunction
    SA = ModelingToolkitBase.SparseArrays
    idx(sys, v) = findfirst(
        s -> isequal(Symbolics.unwrap(s), Symbolics.unwrap(v)), unknowns(sys)
    )

    @testset "scalar input" begin
        @variables x(t) = 1.0 u(t) [input = true]
        @parameters a = 2.0
        # `t * u` makes both tgrad and controljac depend on the input and on time
        sys = mtkcompile(System([D(x) ~ -a * x + t * u], t; name = :sys); inputs = [u])
        p = ModelingToolkitBase.get_p(sys, Dict(u => 0.0))
        xv, uv, tv = [1.5], [5.0], 0.7

        # f = -a*x + t*u, df/dx = -a, df/du = t, df/dt = u (u held fixed)
        for iip in (false, true)
            f = InputFn{iip}(sys; jac = true, tgrad = true, controljac = true)
            if iip
                J = zeros(1, 1); f.jac(J, xv, uv, p, tv)
                @test J ≈ [-2.0;;]
                dT = zeros(1); f.tgrad(dT, xv, uv, p, tv)
                @test dT ≈ [5.0]
                Ju = zeros(1, 1); f.controljac(Ju, xv, uv, p, tv)
                @test Ju ≈ [0.7;;]
            else
                @test f.jac(xv, uv, p, tv) ≈ [-2.0;;]
                @test f.tgrad(xv, uv, p, tv) ≈ [5.0]
                @test f.controljac(xv, uv, p, tv) ≈ [0.7;;]
            end
        end

        fs = InputFn(sys; jac = true, controljac = true, sparse = true, u0 = [1.0])
        @test fs.jac(xv, uv, p, tv) ≈ [-2.0;;]
        @test fs.controljac(xv, uv, p, tv) ≈ [0.7;;]
    end

    @testset "sparse jac keeps the prototype pattern with disturbances" begin
        @variables x(t) = 1.0 y(t) = 1.0 u(t) [input = true] d(t)
        sys = mtkcompile(
            System([D(x) ~ d * x + 2y + u, D(y) ~ 3x + d * y], t; name = :sys);
            inputs = [u], disturbance_inputs = [d]
        )
        p = ModelingToolkitBase.get_p(sys, Dict(u => 0.0, d => 0.0))
        x_index, y_index = idx(sys, x), idx(sys, y)
        xv = zeros(2); xv[x_index] = 4.0; xv[y_index] = 3.0
        uv, tv = [5.0], 0.0
        # d is zero: f = [2y + u, 3x], df/d(x, y) = [0 2; 3 0]
        rhs = zeros(2); rhs[x_index] = 11.0; rhs[y_index] = 12.0
        Jexp = zeros(2, 2); Jexp[x_index, y_index] = 2.0; Jexp[y_index, x_index] = 3.0

        f = InputFn(
            sys; inputs = [u], disturbance_inputs = [d], jac = true, sparse = true,
            u0 = zeros(2), checkbounds = true
        )
        @test f(xv, uv, p, tv) ≈ rhs
        J = copy(f.jac_prototype)
        fill!(SA.nonzeros(J), -91.0)
        f.jac(J, xv, uv, p, tv)
        @test J ≈ Jexp
        Jo = f.jac(xv, uv, p, tv)
        @test Jo ≈ Jexp
        @test SA.findnz(Jo)[1:2] == SA.findnz(f.jac_prototype)[1:2]
    end

    @testset "tgrad keeps callable parameters and zeroes disturbances" begin
        @variables x(t) = 1.0 u(t) [input = true]
        @parameters (afn::Function)(..)
        sys = mtkcompile(System([D(x) ~ -x + t * afn(u)], t; name = :sys); inputs = [u])
        p = ModelingToolkitBase.get_p(sys, Dict(u => 0.0, afn => (z -> 3z + 1)))
        # a(z) = 3z + 1: f(2, 4, 0.5) = -2 + 0.5*13 = 4.5, df/dt = a(4) = 13
        for iip in (false, true)
            f = InputFn{iip}(sys; tgrad = true)
            if iip
                out = zeros(1); f(out, [2.0], [4.0], p, 0.5)
                @test out ≈ [4.5]
                dT = zeros(1); f.tgrad(dT, [2.0], [4.0], p, 0.5)
                @test dT ≈ [13.0]
            else
                @test f([2.0], [4.0], p, 0.5) ≈ [4.5]
                @test f.tgrad([2.0], [4.0], p, 0.5) ≈ [13.0]
            end
        end

        @variables y(t) = 1.0 v(t) [input = true] d(t)
        sys2 = mtkcompile(
            System([D(y) ~ -y + t * v + t * d], t; name = :sys2);
            inputs = [v], disturbance_inputs = [d]
        )
        p2 = ModelingToolkitBase.get_p(sys2, Dict(v => 0.0, d => 0.0))
        # d is zero: f(1, 2, 0.5) = -1 + 0.5*2 = 0, df/dt = v = 2
        for iip in (false, true)
            f = InputFn{iip}(sys2; inputs = [v], disturbance_inputs = [d], tgrad = true)
            if iip
                out = zeros(1); f(out, [1.0], [2.0], p2, 0.5)
                @test out ≈ [0.0] atol = 1.0e-12
                dT = zeros(1); f.tgrad(dT, [1.0], [2.0], p2, 0.5)
                @test dT ≈ [2.0]
            else
                @test f([1.0], [2.0], p2, 0.5) ≈ [0.0] atol = 1.0e-12
                @test f.tgrad([1.0], [2.0], p2, 0.5) ≈ [2.0]
            end
        end
    end

    @testset "sparse controljac prototype matches the callback" begin
        @variables x(t) = 1.0 y(t) = 1.0 u(t) [input = true] v(t) [input = true]
        sys = mtkcompile(
            System([D(x) ~ -x + 2u + v, D(y) ~ -y + 3v], t; name = :sys);
            inputs = [u, v]
        )
        p = ModelingToolkitBase.get_p(sys, Dict(u => 0.0, v => 0.0))
        x_index, y_index = idx(sys, x), idx(sys, y)
        xv = [1.0, 1.0]

        # all inputs: df/d(u, v) = [2 1; 0 3]
        f = InputFn(sys; inputs = [u, v], controljac = true, sparse = true, u0 = zeros(2))
        Jexp = zeros(2, 2)
        Jexp[x_index, 1] = 2.0; Jexp[x_index, 2] = 1.0; Jexp[y_index, 2] = 3.0
        Ju = copy(f.controljac_prototype)
        @test Ju isa SA.SparseMatrixCSC
        @test size(Ju) == (2, 2)
        f.controljac(Ju, xv, [5.0, 7.0], p, 0.0)
        @test Ju ≈ Jexp

        # a subset of the inputs: df/du = [2; 0]
        f1 = InputFn(sys; inputs = [u], controljac = true, sparse = true, u0 = zeros(2))
        Jexp1 = zeros(2, 1); Jexp1[x_index, 1] = 2.0
        Ju1 = copy(f1.controljac_prototype)
        @test Ju1 isa SA.SparseMatrixCSC
        @test size(Ju1) == (2, 1)
        f1.controljac(Ju1, xv, [5.0], p, 0.0)
        @test Ju1 ≈ Jexp1
    end

    @testset "sparse controljac keeps an explicit zero from a disturbance" begin
        @variables x(t) = 1.0 u(t) [input = true] v(t) [input = true] d(t)
        sys = mtkcompile(
            System([D(x) ~ x * d + t * u * d + 2v], t; name = :sys);
            inputs = [u, v], disturbance_inputs = [d]
        )
        p = ModelingToolkitBase.get_p(sys, Dict(u => 0.0, v => 0.0, d => 0.0))
        f = InputFn(
            sys; inputs = [u, v], disturbance_inputs = [d], controljac = true,
            sparse = true, u0 = [1.0]
        )
        # d is zero: df/du = t*d = 0 is a stored zero, df/dv = 2
        Ju = copy(f.controljac_prototype)
        fill!(SA.nonzeros(Ju), -91.0)
        f.controljac(Ju, [1.0], [5.0, 7.0], p, 0.5)
        @test SA.nonzeros(Ju) == [0.0, 2.0]
        @test SA.findnz(Ju)[1:2] == SA.findnz(f.controljac_prototype)[1:2]
        @test SA.findnz(Ju)[1:2] == ([1, 1], [1, 2])
    end

    @testset "array inputs keep the caller's grouping and order" begin
        @variables x(t) = 2.0 u(t)[1:2] [input = true]
        sys = mtkcompile(
            System([D(x) ~ -x + 3u[1] + 7u[2]], t; name = :sys); inputs = [u]
        )
        p = ModelingToolkitBase.get_p(sys, Dict(u => [0.0, 0.0]))
        xv = [2.0]
        # f = -2 + 3*5 + 7*11 = 90, df/d(u[1], u[2]) = [3 7]
        # a whole array is one grouped entry of the input argument
        f = InputFn(sys; inputs = [u])
        @test f(xv, [[5.0, 11.0]], p, 0.0) ≈ [90.0]
        fc = InputFn(sys; inputs = [u], controljac = true)
        @test fc(xv, [[5.0, 11.0]], p, 0.0) ≈ [90.0]
        @test fc.controljac(xv, [[5.0, 11.0]], p, 0.0) ≈ [3.0 7.0]
        # reversed scalars: the input argument and the columns follow the given order
        f = InputFn(sys; inputs = [u[2], u[1]])
        @test f(xv, [11.0, 5.0], p, 0.0) ≈ [90.0]
        fc = InputFn(sys; inputs = [u[2], u[1]], controljac = true)
        @test fc(xv, [11.0, 5.0], p, 0.0) ≈ [90.0]
        @test fc.controljac(xv, [11.0, 5.0], p, 0.0) ≈ [7.0 3.0]
    end

    @testset "a subset of an array input" begin
        @variables y(t) = 2.0 v(t)[1:2] [input = true]
        # ModelingToolkit's `mtkcompile` takes whole arrays whose elements all appear
        sys = mtkcompile(
            System([D(y) ~ -y + 3v[1] + 7v[2]], t; name = :sys); inputs = [v]
        )
        p = ModelingToolkitBase.get_p(sys, Dict(v => [0.0, 0.0]))
        # v[2] is a disturbance, zero in f: f = -2 + 3*5 = 13, df/dv[1] = 3
        f = InputFn(sys; inputs = [v[1]], disturbance_inputs = [v[2]])
        @test f([2.0], [5.0], p, 0.0) ≈ [13.0]
        fc = InputFn(
            sys; inputs = [v[1]], disturbance_inputs = [v[2]], controljac = true
        )
        @test fc([2.0], [5.0], p, 0.0) ≈ [13.0]
        @test fc.controljac([2.0], [5.0], p, 0.0) ≈ [3.0;;]
    end

    @testset "whole array input with a parameter" begin
        @variables x(t) = 3.0 u(t)[1:2] [input = true]
        @parameters a = 2.0
        sys = mtkcompile(
            System([D(x) ~ x * (a + u[1]) + 2t * u[2]], t; name = :sys); inputs = [u]
        )
        p = ModelingToolkitBase.get_p(sys, Dict(u => [0.0, 0.0]))
        # f(3, [5, 7], 0.5) = 3*(2 + 5) + 2*0.5*7 = 28, df/du = [x  2t] = [3 1]
        f = InputFn(sys; inputs = [u], controljac = true)
        @test f([3.0], [[5.0, 7.0]], p, 0.5) ≈ [28.0]
        @test f.controljac([3.0], [[5.0, 7.0]], p, 0.5) ≈ [3.0 1.0]
    end

    @testset "tgrad holds array inputs fixed through reductions" begin
        @variables x(t) = 2.0 u(t)[1:2] [input = true]
        dot = ModelingToolkitBase.LinearAlgebra.dot
        sys = mtkcompile(
            System([D(x) ~ x * sum(u) + t * dot(u, u)], t; name = :sys); inputs = [u]
        )
        p = ModelingToolkitBase.get_p(sys, Dict(u => [0.0, 0.0]))
        # f(2, [3, 5], 0.5) = 2*8 + 0.5*34 = 33, df/dt (u held) = dot(u, u) = 34
        layouts = (([u], [[3.0, 5.0]]), ([u[1], u[2]], [3.0, 5.0]))
        for (ins, uv) in layouts
            fo = InputFn{false}(sys; inputs = ins, tgrad = true)
            @test fo([2.0], uv, p, 0.5) ≈ [33.0]
            dT = fo.tgrad([2.0], uv, p, 0.5)
            @test dT isa Vector{Float64}
            @test dT == [34.0]
            fi = InputFn{true}(sys; inputs = ins, tgrad = true)
            out = [-91.0]
            fi.tgrad(out, [2.0], uv, p, 0.5)
            @test out == [34.0]
        end
    end

    @testset "tgrad allocations grow linearly with the number of equations" begin
        @variables u(t) [input = true]
        function tgrad_bytes(n)
            @variables x(t)[1:n]
            sys = mtkcompile(
                System([D(x[i]) ~ -x[i] + t * u for i in 1:n], t; name = :big);
                inputs = [u]
            )
            calc() = ModelingToolkitBase.calculate_input_tgrad(sys, [u], nothing)
            g = calc() # warm up
            @test all(gi -> isequal(Symbolics.unwrap(gi), Symbolics.unwrap(u)), g)
            return @allocated calc()
        end
        b1 = tgrad_bytes(1024)
        b2 = tgrad_bytes(2048)
        # linear growth doubles the bytes; quadratic growth would quadruple them
        @test b2 < 3 * b1
    end
end

using ModelingToolkitStandardLibrary.Blocks

if @isdefined(ModelingToolkit)
    @testset "Issue#1577" begin
        # https://github.com/SciML/ModelingToolkit.jl/issues/1577
        @named c = Constant(; k = 2)
        @named gain = Gain(1)
        @named int = Integrator(; k = 1)
        @named fb = Feedback()
        @named model = System(
            [
                connect(c.output, fb.input1),
                connect(fb.input2, int.output),
                connect(fb.output, gain.input),
                connect(gain.output, int.input),
            ],
            t,
            systems = [int, gain, c, fb]
        )
        sys = mtkcompile(model)
        @test length(unknowns(sys)) == length(equations(sys)) == 1
    end
end

# Verify using ControlSystemsBase
# P = ss(A,B,C,0)
# G = ss(matrices...)
# @test sminreal(G[1, 3]) ≈ sminreal(P[1,1])*dist

@testset "Observed functions with inputs" begin
    @variables x(t) = 0 u(t) = 0 [input = true]
    eqs = [
        D(x) ~ -x + u,
    ]

    @named sys = System(eqs, t)
    (; io_sys) = ModelingToolkitBase.generate_control_function(
        sys, [u]; simplify = true
    )
    obsfn = ModelingToolkitBase.build_explicit_observed_function(
        io_sys, [x + u * t]; inputs = [u]
    )
    @test obsfn([1.0], [2.0], MTKParameters(io_sys, []), 3.0) ≈ [7.0]
end

# https://github.com/SciML/ModelingToolkit.jl/issues/2896
@testset "Constants substitution" begin
    @constants c = 2.0
    @variables x(t)
    eqs = [D(x) ~ c * x]
    @mtkcompile sys = System(eqs, t, [x], [c])

    f, dvs, ps, io_sys = ModelingToolkitBase.generate_control_function(sys)
    @test f[1]([0.5], nothing, MTKParameters(io_sys, []), 0.0) ≈ [1.0]
end

@testset "With callable symbolic" begin
    @variables x(t) = 0 u(t) = 0 [input = true]
    @parameters p(::Real) = (x -> 2x)
    eqs = [D(x) ~ -x + p(u)]
    @named sys = System(eqs, t)
    f, dvs, ps, io_sys = ModelingToolkitBase.generate_control_function(sys, [u])
    p = MTKParameters(io_sys, [])
    u = [1.0]
    x = [1.0]
    @test_nowarn f[1](x, u, p, 0.0)
end

@testset "Observed inputs and outputs" begin
    @variables x(t) y(t) [input = true] z(t) [output = true]
    eqs = [
        D(x) ~ x + y + z
        y ~ z
    ]
    @named sys = System(eqs, t)
    @test issetequal(ModelingToolkitBase.inputs(sys), [y])
    @test issetequal(ModelingToolkitBase.outputs(sys), [z])

    ss1 = mtkcompile(sys, inputs = [y], outputs = [z])
    @test issetequal(ModelingToolkitBase.inputs(ss1), [y])
    @test issetequal(ModelingToolkitBase.outputs(ss1), [z])

    ss2 = mtkcompile(sys, inputs = [z], outputs = [y])
    @test issetequal(ModelingToolkitBase.inputs(ss2), [z])
    @test issetequal(ModelingToolkitBase.outputs(ss2), [y])
end

@testset "Retain inputs when composing systems" begin
    @variables x(t) y(t) [input = true]
    @named sys = System([D(x) ~ y * x], t)
    csys = compose(System(Equation[], t; name = :outer), sys)
    @test issetequal(ModelingToolkitBase.inputs(csys), [sys.y])

    # More complex hierarchy
    @variables z(t) [input = true] w(t)
    @named sys2 = System([D(w) ~ z - w], t)
    cosys = compose(System(Equation[], t; name = :outermost), [csys, sys2])
    @test issetequal(ModelingToolkitBase.inputs(cosys), [csys.sys.y, sys2.z])
end

if @isdefined(ModelingToolkit)
    @testset "Issue#4244: Scalarized array inputs" begin
        gravity = 9.81
        gain_u1 = 0.89 / 1.4
        d0 = 70
        d1 = 17
        n0 = 55

        @named motor_dynamics = Blocks.FirstOrder(T = 0.001)

        x0 = [0.85, 1, π / 12, π / 2]

        @variables  u(t)[1:2] = zeros(2)
        @variables y(t) = 0.85 v(t) = 1 ϕ(t) = π / 12 ω(t) = π / 2

        eqs = [
            D(y) ~ v,
            D(v) ~ -gravity + gain_u1 * cos(ϕ) * (motor_dynamics.output.u + gravity / gain_u1),
            D(ϕ) ~ ω,
            D(ω) ~ -d0 * ϕ - d1 * ω + n0 * u[2],
            motor_dynamics.input.u ~ u[1],
        ]
        @named model = System(eqs, t; systems = [motor_dynamics])

        f, x, p, simplified_system = ModelingToolkit.generate_control_function(model, [u;])

        x0 = ModelingToolkitBase.get_u0(simplified_system, [])
        p = ModelingToolkitBase.get_p(simplified_system, [])

        @test f[1](x0, zeros(2), p, 0) != f[1](x0, ones(2), p, 0)
    end
end

if !@isdefined(ModelingToolkit)
    @testset "Issue#4352: mtkcompile turns inputs to parameters in purely algebraic systems" begin
        @variables inp(t) out(t)
        @parameters K
        sys_alg = System([out ~ K * inp], t, [inp, out], [K]; name = :io)
        reduced_alg = mtkcompile(sys_alg, inputs = [inp], outputs = [out])
        @test inp in Set(parameters(reduced_alg))
        @test out in Set(unknowns(reduced_alg)) || out in Set(observables(reduced_alg))
    end
end

@testset "Non-floating point inputs are not solvable" begin
    @variables x(t) y(t) u(t)::Bool [input = true] n(t)::Int [input = true]
    @named sys = System([y ~ ifelse(u | (x > 10), 1.0, -1.0) + n, D(x) ~ y], t)
    # Inputs of different types are stored in different buffers; both orders must compile
    @testset "inputs = $inps" for inps in ([u, n], [n, u])
        ssys = mtkcompile(sys; inputs = inps)
        @test !haskey(ModelingToolkitBase.bindings(ssys), u)
        @test !haskey(ModelingToolkitBase.bindings(ssys), n)
        prob = ODEProblem(ssys, [x => 0.0, u => true, n => 2], (0.0, 1.0))
        @test prob.ps[u] === true
        @test prob.ps[n] === 2
        @test prob[y] == 3.0
        @test_throws "Missing values for variables" ODEProblem(ssys, [x => 0.0], (0.0, 1.0))
    end
end

@testset "IncompleteInitializationError with operator terms" begin
    @variables x(t) b(t)::Bool
    @named sys = System([D(x) ~ -x], t)
    ssys = mtkcompile(sys)
    err = ModelingToolkitBase.IncompleteInitializationError(Any[Hold(b)], ssys)
    @test occursin("Hold", sprint(showerror, err))
end

@testset "Issue#5293: inputs keep the given order with `Bool` inputs" begin
    @variables x(t) = 0.0 u(t) [input = true] w(t) [input = true]
    @variables on(t)::Bool [input = true] hw(t)::Bool [input = true]
    @parameters a = 1.0
    @named sys = System([D(x) ~ -a * x + ifelse(on, u, 0.0) + ifelse(hw, w, 0.0)], t)
    vals = Dict(u => 2.0, w => 3.0, on => true, hw => false)
    @testset "inputs = $inps" for inps in (
            [u, w, on, hw], [u, w, hw, on], [on, hw, u, w], [hw, u, on, w], [w, on, u, hw],
        )
        ssys = mtkcompile(sys; inputs = inps)
        @test isequal(inputs(ssys), inps)

        f, dvs, ps, io_sys = ModelingToolkitBase.generate_control_function(sys, inps)
        @test isequal(inputs(io_sys), inps)
        p = MTKParameters(io_sys, [u => 0.0, w => 0.0, on => false, hw => false])
        uvals = Tuple(vals[i] for i in inps)
        @test f[1]([0.5], uvals, p, 0.0) ≈ [-0.5 + 2.0]
        # with `on` and `hw` swapped, only `w` reaches the dynamics
        swapped = Tuple(isequal(i, on) ? false : isequal(i, hw) ? true : vals[i] for i in inps)
        @test f[1]([0.5], swapped, p, 0.0) ≈ [-0.5 + 3.0]
    end
end
