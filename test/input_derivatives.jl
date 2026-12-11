using ModelingToolkit, Test
using ModelingToolkit: t_nounits as t, D_nounits as D

# The value of an input is known, the derivatives of an input that index reduction requires
# are unknowns determined by the equations. A variable equal to an input is replaced by the
# input, so that the input takes its role in index reduction.

@testset "Variables equal to inputs" begin
    # Inverse model of a joint with inertia J whose output r = L sin(phi) has the commanded
    # acceleration acmd. The measured angle q and velocity qd are inputs, equal to the joint
    # variables. The torque is the feedback-linearizing control law.
    @parameters J = 2.0 L = 0.5
    @variables phi(t) w(t) alpha(t) tau(t) r(t) rv(t) acmd(t) q(t) qd(t)
    eqs = [D(phi) ~ w, D(w) ~ alpha, J * alpha ~ tau, r ~ L * sin(phi), D(r) ~ rv,
        D(rv) ~ acmd, phi ~ q, w ~ qd]
    @named sys = System(eqs, t)
    ssys = mtkcompile(sys; inputs = [q, qd, acmd], outputs = [tau])
    @test isempty(unknowns(ssys))
    f = ModelingToolkit.build_explicit_observed_function(
        ssys, [tau, phi, w]; inputs = [q, qd, acmd])
    p = ModelingToolkit.MTKParameters(ssys, Dict(q => 0.3, qd => 0.7, acmd => 1.1))
    @test f(Float64[], [0.3, 0.7, 1.1], p, 0.0) ≈
          [2.0 * (1.1 + 0.5sin(0.3) * 0.7^2) / (0.5cos(0.3)), 0.3, 0.7]

    # A chain of variables equal to the input, and an acceleration variable `alpha` that no
    # other equation uses
    @variables phi2(t)
    eqs = [D(phi) ~ w, D(w) ~ alpha, r ~ L * sin(phi2), D(r) ~ rv, D(rv) ~ acmd,
        J * D(D(phi)) ~ tau, phi2 ~ phi, phi ~ q, w ~ qd]
    @named sys = System(eqs, t)
    ssys = mtkcompile(sys; inputs = [q, qd, acmd], outputs = [tau])
    @test isempty(unknowns(ssys))

    # A differential equation driven by an input is not an alias of the input
    @variables x(t) u(t)
    @named sys = System([D(x) ~ u], t)
    ssys = mtkcompile(sys; inputs = [u])
    @test isequal(unknowns(ssys), [x])
end
