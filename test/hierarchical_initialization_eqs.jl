using ModelingToolkit, OrdinaryDiffEq
using ModelingToolkitStandardLibrary.Blocks: Constant, SISO
using SciMLBase
using Test

t = only(@parameters(t))
D = Differential(t)
"""
A simple linear resistor model

![Resistor](https://encrypted-tbn0.gstatic.com/images?q=tbn:ANd9GcTpJkiEyqh-BRx27pvVH0GLZ4MP_D1oriBwJhnZdgIq7m17z9VKUWaW9MeNQAz1rTML2ho&usqp=CAU)
"""
@component function Resistor(; name, R = 1.0)
    systems = @named begin
        p = Pin()
        n = Pin()
    end
    vars = @variables begin
        v(t), [guess = 0.0]
        i(t), [guess = 0.0]
    end
    params = @parameters begin
        R = R, [description = "Resistance of this Resistor"]
    end
    eqs = [
        v ~ p.v - n.v
        i ~ p.i
        p.i + n.i ~ 0
        # Ohm's Law
        v ~ i * R
    ]
    return System(eqs, t, vars, params; systems, name)
end
@connector function Pin(; name)
    vars = @variables begin
        v(t)
        i(t), [connect = Flow]
    end
    System(Equation[], t, vars, []; name)
end
@component function ConstantVoltage(; name, V = 1.0)
    systems = @named begin
        p = Pin()
        n = Pin()
    end
    vars = @variables begin
        v(t), [guess = 0.0]
        i(t), [guess = 0.0]
    end
    params = @parameters begin
        V = 10
    end
    eqs = [
        v ~ p.v - n.v
        i ~ p.i
        p.i + n.i ~ 0
        v ~ V
    ]
    return System(eqs, t, vars, params; systems, name)
end

@component function Capacitor(; name, C = 1.0)
    systems = @named begin
        p = Pin()
        n = Pin()
    end
    vars = @variables begin
        v(t), [guess = 0.0]
        i(t), [guess = 0.0]
    end
    params = @parameters begin
        C = C
    end
    initialization_eqs = [
        v ~ 0,
    ]
    eqs = [
        v ~ p.v - n.v
        i ~ p.i
        p.i + n.i ~ 0
        C * D(v) ~ i
    ]
    return System(eqs, t, vars, params; systems, name, initialization_eqs)
end

@component function Ground(; name)
    systems = @named begin
        g = Pin()
    end
    eqs = [
        g.v ~ 0,
    ]
    return System(eqs, t, [], []; systems, name)
end

@component function Inductor(; name, L = 1.0)
    systems = @named begin
        p = Pin()
        n = Pin()
    end
    vars = @variables begin
        v(t), [guess = 0.0]
        i(t), [guess = 0.0]
    end
    params = @parameters begin
        (L = L)
    end
    eqs = [
        v ~ p.v - n.v
        i ~ p.i
        p.i + n.i ~ 0
        L * D(i) ~ v
    ]
    return System(eqs, t, vars, params; systems, name)
end

"""
This is an RLC model.  This should support markdown.  That includes
HTML as well.
"""
@component function RLCModel(; name)
    systems = @named begin
        resistor = Resistor(R = 100)
        capacitor = Capacitor(C = 0.001)
        inductor = Inductor(L = 1)
        source = ConstantVoltage(V = 30)
        ground = Ground()
    end
    initialization_eqs = [
        inductor.i ~ 0,
    ]
    eqs = [
        connect(source.p, inductor.n)
        connect(inductor.p, resistor.p, capacitor.p)
        connect(resistor.n, ground.g, capacitor.n, source.n)
    ]
    return System(eqs, t, [], []; systems, name, initialization_eqs)
end
"""Run model RLCModel from 0 to 10"""
function simple()
    @mtkcompile model = RLCModel()
    u0 = []
    prob = ODEProblem(model, u0, (0.0, 10.0))
    return sol = solve(prob)
end
@test SciMLBase.successful_retcode(simple())

@named model = RLCModel()
@test length(ModelingToolkit.get_initialization_eqs(model)) == 1
syslist = ModelingToolkit.get_systems(model)
@test length(ModelingToolkit.get_initialization_eqs(syslist[1])) == 0
@test length(ModelingToolkit.get_initialization_eqs(syslist[2])) == 1
@test length(ModelingToolkit.get_initialization_eqs(syslist[3])) == 0
@test length(ModelingToolkit.get_initialization_eqs(syslist[4])) == 0
@test length(ModelingToolkit.get_initialization_eqs(syslist[5])) == 0
@test length(ModelingToolkit.initialization_equations(model)) == 2

u0 = []
prob = ODEProblem(mtkcompile(model), u0, (0.0, 10.0))
sol = solve(prob, Rodas5P())
@test length(sol.u[end]) == 2
@test length(equations(prob.f.initializeprob.f.sys)) == 0
@test length(unknowns(prob.f.initializeprob.f.sys)) == 0

@testset "Initialize a connected discrete delay" begin
    t = ModelingToolkit.t_nounits
    k = ShiftIndex(t)
    @named delay_base = SISO()
    @named plant_base = SISO()
    delay_u, delay_y = @nonamespace (delay_base.u, delay_base.y)
    plant_u, plant_y = @nonamespace (plant_base.u, plant_base.y)
    @variables x(t) = 0.0
    @named delay_eqs = System([delay_y ~ delay_u(k - 3)], t)
    @named plant_eqs = System([x ~ x(k - 1) + plant_u(k - 1), plant_y ~ x], t)
    @named delay = extend(delay_eqs, delay_base)
    @named plant = extend(plant_eqs, plant_base)
    @named source = Constant(k = 1)
    @mtkcompile model = System(
        [connect(source.output, delay.input), connect(delay.output, plant.input)],
        t; systems = [delay, plant, source]
    )

    u = model.delay.u
    prob = DiscreteProblem(model, [u(k - 3) => 2.0, u(k - 2) => 2.0, u(k - 1) => 2.0], (0, 10))
    @test prob[model.delay.y] == 2.0
    @test prob[model.plant.x] == 2.0
end
