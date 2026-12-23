using ModelingToolkitBase
using ModelingToolkitBase: t_nounits as t, D_nounits as D, MTKParameters, SetInitialUnknowns
using OrdinaryDiffEqTsit5
using SciMLSensitivity
using SciMLStructures
using SymbolicIndexingInterface: getp, setp_oop, parameter_values
using ForwardDiff
using Mooncake
using Zygote

function mooncake_gradient(f, x)
    cache = Mooncake.prepare_gradient_cache(f, x)
    _, (_, dx) = Mooncake.value_and_gradient!!(cache, f, x)
    return dx
end

@parameters α q[1:2]
@variables x(t) y(t)
@mtkcompile sys = System([D(x) ~ -α * x + q[1] * y, D(y) ~ -q[2] * y], t)
prob = ODEProblem(sys, [x => 1.0, y => 0.5, α => 1.0, q => [0.3, 1.0]], (0.0, 1.0))
loss(prob) = sum(abs2, Array(solve(prob, Tsit5(); saveat = 0.1)))

@testset "Parameters set with `setp_oop`" begin # https://github.com/SciML/SciMLSensitivity.jl/issues/1712
    set_αq1 = setp_oop(prob, [α, q[1]])
    loss_αq1(p) = loss(remake(prob; p = set_αq1(prob, p)))
    p0 = [1.0, 0.3]
    @test mooncake_gradient(loss_αq1, p0) ≈ ForwardDiff.gradient(loss_αq1, p0) rtol = 1.0e-6

    # An array parameter set as a whole.
    set_q = setp_oop(prob, q)
    loss_q(p) = loss(remake(prob; p = set_q(prob, p)))
    p0 = [0.3, 1.0]
    @test mooncake_gradient(loss_q, p0) ≈ ForwardDiff.gradient(loss_q, p0) rtol = 1.0e-6

    # Parameters of different index types, set from a `Tuple` of values.
    set_α_q = setp_oop(prob, [α, q])
    get_α, get_q = getp(sys, α), getp(sys, q)
    α_q(c) = (ps = set_α_q(prob, (c[1], c[2:3])); get_α(ps) + sum(get_q(ps)))
    @test mooncake_gradient(α_q, [1.0, 0.3, 1.0]) == ones(3)
    @test Zygote.gradient(α_q, [1.0, 0.3, 1.0])[1] == ones(3)

    # The array as a view, and the values in a `Vector{Any}`.
    weighted(ps) = 3 * get_α(ps) + 5 * get_q(ps)[1] - 7 * get_q(ps)[2]
    from_view(c) = weighted(set_α_q(prob, (c[1], @view(c[3:4]))))
    @test mooncake_gradient(from_view, [1.0, 2.0, 0.3, 1.0, 4.0]) == [3.0, 0.0, 5.0, -7.0, 0.0]
    from_vector(c) = weighted(set_α_q(prob, Any[c[1], c[2:3]]))
    @test mooncake_gradient(from_vector, [1.0, 0.3, 1.0]) == [3.0, 5.0, -7.0]

    # What is not set goes back to the old parameters.
    p = parameter_values(prob)
    kept(v) = weighted(set_αq1(SciMLStructures.replace(SciMLStructures.Tunable(), p, v), [2.0, 3.0]))
    unset = [i for i in eachindex(p.tunable) if p.tunable[i] != set_αq1(prob, [2.0, 3.0]).tunable[i]]
    @test all(iszero, mooncake_gradient(kept, collect(p.tunable))[unset])
    @test sum(mooncake_gradient(kept, collect(p.tunable))) == -7.0
end

@testset "`u0` set with `remake`" begin # https://github.com/SciML/ModelingToolkit.jl/issues/4180
    loss_u0(u0) = loss(remake(prob; u0))
    u0 = [1.0, 0.5]
    @test mooncake_gradient(loss_u0, u0) ≈ ForwardDiff.gradient(loss_u0, u0) rtol = 1.0e-6
end

@testset "`SetInitialUnknowns` gives the values it overwrites no cotangent" begin
    # Replacing the first entry of [4.0, 5.0] by 10.0 leaves only the second in the sum.
    siu_vec = SetInitialUnknowns((p, u0) -> (p[1] = u0[1]; p), [1])
    @test mooncake_gradient(p -> sum(siu_vec(p, [10.0])), [4.0, 5.0]) == [0.0, 1.0]
    @test mooncake_gradient(u0 -> sum(siu_vec([4.0, 5.0], u0)), [10.0]) == [1.0]
    @test Zygote.gradient(p -> sum(siu_vec(p, [10.0])), [4.0, 5.0])[1] == [0.0, 1.0]

    # The initials of an `MTKParameters` also hold values that `u0` does not overwrite.
    siu_sys = SetInitialUnknowns(sys)
    p = parameter_values(prob)
    with_initials(v) = SciMLStructures.replace(SciMLStructures.Initials(), p, v)
    untouched = ones(length(p.initials))
    untouched[siu_sys.idxs_in_initials] .= 0.0
    @test mooncake_gradient(v -> sum(siu_sys(with_initials(v), [2.0, 3.0]).initials), collect(p.initials)) == untouched
    @test mooncake_gradient(u0 -> sum(siu_sys(copy(p), u0).initials), [2.0, 3.0]) == [1.0, 1.0]
end

# The value of a callable parameter sits in the non-numeric portion; a Float64 field in it,
# as in a ModelingToolkitNeuralNets network, gives it a Mooncake tangent of its own.
struct Gain
    k::Float64
end
(gain::Gain)(x) = gain.k * x

@testset "Callable parameter" begin
    @parameters β (gain::Gain)(..) = Gain(2.0)
    @variables z(t)
    @mtkcompile gain_sys = System([D(z) ~ -β * gain(z)], t)
    gain_prob = ODEProblem(gain_sys, [z => 1.0, β => 1.0], (0.0, 1.0))
    set_β = setp_oop(gain_prob, [β])
    loss_β(p) = loss(remake(gain_prob; p = set_β(gain_prob, p)))
    @test mooncake_gradient(loss_β, [1.0]) ≈ ForwardDiff.gradient(loss_β, [1.0]) rtol = 1.0e-6
    loss_z(u0) = loss(remake(gain_prob; u0))
    @test mooncake_gradient(loss_z, [1.0]) ≈ ForwardDiff.gradient(loss_z, [1.0]) rtol = 1.0e-6

    # A fixed callable set in the same call as β: d(β * gain(2.0))/dβ = 6.0 for Gain(3.0).
    set_β_gain = setp_oop(gain_prob, [β, gain])
    get_β, get_gain = getp(gain_sys, β), getp(gain_sys, gain)
    β_gain(c) = (ps = set_β_gain(gain_prob, (c[1], Gain(3.0))); get_β(ps) * get_gain(ps)(2.0))
    @test mooncake_gradient(β_gain, [1.0]) == [6.0]

    # A callable built from the value that is differentiated: d(2βk) at β = 3, k = 4.
    β_k(c) = (ps = set_β_gain(gain_prob, (c[1], Gain(c[2]))); get_β(ps) * get_gain(ps)(2.0))
    @test mooncake_gradient(β_k, [3.0, 4.0]) == [8.0, 6.0]
    p = parameter_values(gain_prob)
    gain_at_3(k) = MTKParameters(p.tunable, p.initials, p.discrete, p.constant, ([Gain(k)],), p.caches).nonnumeric[1][1](3.0)
    @test mooncake_gradient(gain_at_3, 2.0) == 3.0
    @test Zygote.gradient(gain_at_3, 2.0)[1] == 3.0
end
