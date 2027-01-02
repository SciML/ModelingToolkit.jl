function stream_finite_difference(f, x; step = 1.0e-5)
    return reduce(
        hcat, map(eachindex(x)) do i
            xp, xm = copy(x), copy(x)
            xp[i] += step
            xm[i] -= step
            (f(xp) - f(xm)) / (2 * step)
        end
    )
end

@testset "instream runtime derivatives" begin
    for (ni, no, kink_slope) in ((2, 0, 0.5), (3, 0, 0.375), (1, 1, 0.0), (2, 1, 0.5), (0, 2, 0.0))
        n = ni + no
        @variables v[1:(2 * n)]
        vars = collect(v)
        flows = [1:ni; (2 * ni + 1):(2 * ni + no)]
        streams = [(ni + 1):(2 * ni); (2 * ni + no + 1):(2 * n)]
        term = SU.term(
            ModelingToolkitBase.instream_rt, Val(ni), Val(no), vars...; type = Real
        )
        grad = Symbolics.gradient(Num(term), vars)
        gradfun = Symbolics.build_function(grad, vars; expression = Val(false))[1]
        runtime(x) = ModelingToolkitBase.instream_rt(Val(ni), Val(no), x...)
        for flow in [-1.0, -5.0e-5, -1.0e-4 / n, -1.0e-5, 0.0, 1.0]
            x = zeros(2 * n)
            x[flows] .= flow
            x[flows[(ni + 1):end]] .*= -1
            x[streams] .= 2:(n + 1)
            actual = gradfun(x)
            @test all(isfinite, actual)
            # Central differences converge linearly at the C¹ smoothing cutoff.
            expected = vec(stream_finite_difference(runtime, BigFloat.(x); step = big"1e-20"))
            @test actual ≈ expected atol = 1.0e-8 rtol = 1.0e-10
        end
        x = zeros(2 * n)
        x[flows] .= -1.0
        x[streams] .= 2:(n + 1)
        x[first(flows)] = 0.0
        actual = gradfun(x)
        @test all(isfinite, actual)
        @test actual[first(flows)] == kink_slope
    end
end

@testset "instream runtime derivatives with `tol`" begin
    @variables v[1:7]
    vars = collect(v)
    term = SU.term(ModelingToolkitBase.instream_rt, Val(2), Val(1), vars...; type = Real)
    grad = Symbolics.gradient(Num(term), vars)
    gradfun = Symbolics.build_function(grad, vars; expression = Val(false))[1]
    runtime(x) = ModelingToolkitBase.instream_rt(Val(2), Val(1), x...)
    for scale in (0.1, 1.0, 10.0)
        x = [-0.01 * scale, -0.02 * scale, 2.0, 8.0, 0.005 * scale, 3.0, 0.06]
        expected = vec(stream_finite_difference(runtime, BigFloat.(x); step = big"1e-20"))
        @test gradfun(x) ≈ expected rtol = 1.0e-10
    end
end

@testset "two-argument stream weight derivatives" begin
    @variables m si
    vars = [m, si]
    weight(args...) = Num(SU.term(ModelingToolkitBase._positivemax, args...; type = Real))
    gradfun(ex) = Symbolics.build_function(
        Symbolics.gradient(ex, vars), vars; expression = Val(false)
    )[1]
    two_args = gradfun(weight(m, si))
    three_args = gradfun(weight(m, si, ModelingToolkitBase.STREAM_EPS))
    for x in ([2.0e-5, 5.0e-5], [-2.0e-5, 5.0e-5], [1.0, 2.0], [0.0, 0.0])
        @test two_args(x) ≈ three_args(x)
    end
    # Deserializing and substituting rebuild the term.
    @variables a b
    @test isequal(substitute(weight(m, si), Dict(m => 2a, si => b + 1)), weight(2a, b + 1))
end

struct StreamDivisionCounter <: Real
    x::Float64
end
const STREAM_DIVISIONS = Ref(0)
Base.:/(a::StreamDivisionCounter, b::Real) = (STREAM_DIVISIONS[] += 1; a.x / b)
Base.promote_rule(::Type{StreamDivisionCounter}, ::Type{<:Real}) = Float64
Base.Float64(a::StreamDivisionCounter) = a.x
Base.one(::StreamDivisionCounter) = 1.0
Base.zero(::StreamDivisionCounter) = 0.0

@testset "positivemax smoothing is lazy outside the smoothing band" begin
    eps = ModelingToolkitBase.STREAM_EPS
    for (si, alpha, divisions) in [(0.0, 0.0, 0), (eps / 2, 0.5, 1), (1.0, 1.0, 0)]
        for m in (-0.3, 0.7)
            STREAM_DIVISIONS[] = 0
            weight = ModelingToolkitBase._positivemax(m, StreamDivisionCounter(si))
            @test STREAM_DIVISIONS[] == divisions
            @test weight ≈ alpha * max(m, 0) + (1 - alpha) * eps
        end
    end
end

@testset "Symbolic stream smoothing" begin
    @variables m si
    alpha = Num(ModelingToolkitBase._stream_alpha(Symbolics.value(si)))
    alpha_fn = Symbolics.build_function(alpha, si; expression = Val(false))
    @test alpha_fn(0.0) == 0
    @test alpha_fn(5.0e-5) == 0.5
    @test alpha_fn(1.0) == 1

    dweight = Symbolics.derivative(ModelingToolkitBase._positivemax(m, si), si)
    dweight_fn = Symbolics.build_function(dweight, m, si; expression = Val(false))
    @test dweight_fn(2.0e-5, 5.0e-5) ≈ -1.2
end

if @isdefined(ModelingToolkit)
    @connector function JacobianStreamPort(; name)
        @variables p(t) m(t) [connect = Flow] h(t) [connect = Stream]
        return System(Equation[], t, [p, m, h], []; name)
    end

    function JacobianStreamSource(; name, rate, start, variable_flow = false)
        @named port = JacobianStreamPort()
        @variables x(t) = start
        eqs = [port.h ~ x, D(x) ~ -x]
        if variable_flow
            @variables q(t) = rate
            append!(eqs, [port.m ~ -q, D(q) ~ -1])
        else
            push!(eqs, port.m ~ -rate)
        end
        return System(eqs, t; name, systems = [port])
    end

    function JacobianStreamReceiver(; name)
        @named port = JacobianStreamPort()
        @variables z(t) = 3.0
        return System(
            [port.p ~ 1.0, port.h ~ z, D(z) ~ instream(port.h) - z], t;
            name, systems = [port]
        )
    end

    @testset "Multi-source stream Jacobian" begin
        for variable_flow in (false, true)
            @named a = JacobianStreamSource(rate = 1.0, start = 2.0, variable_flow = variable_flow)
            @named b = JacobianStreamSource(rate = 2.0, start = 4.0)
            @named c = JacobianStreamReceiver()
            sys = mtkcompile(
                System(
                    [connect(a.port, b.port, c.port)], t;
                    name = :mixer, systems = [a, b, c]
                )
            )
            prob = ODEProblem(sys, [], (0.0, 2.0); jac = true)
            idx(v) = findfirst(isequal(v), unknowns(sys))
            for rate in (variable_flow ? (1.0, -1.0) : (1.0,))
                u = copy(prob.u0)
                if variable_flow
                    u[idx(sys.a.q)] = rate
                end
                J = zeros(length(u), length(u))
                prob.f.jac(J, u, prob.p, 1 - rate)
                fd = stream_finite_difference(x -> prob.f(x, prob.p, 1 - rate), u)
                @test J ≈ fd atol = 1.0e-8 rtol = 0
                if !variable_flow
                    @test J[idx(sys.c.z), idx(sys.a.x)] ≈ 1 / 3
                    @test J[idx(sys.c.z), idx(sys.b.x)] ≈ 2 / 3
                end
            end
        end
    end

    @testset "Multi-source stream Jacobian at flow reversal" begin
        @variables q(t) = 0.0
        for (rate_ratio, fixed_rate, second_stream, slope) in (
                (1.0, 1.0, 4.0, -1.0),
                (1.0, 5.0e-5, 4.0, -20000 / 7),
                (2.5, 5.0e-5, 5.0, -300000 / 49),
            )
            @named a = JacobianStreamSource(rate = q, start = 2.0)
            @named b = JacobianStreamSource(rate = -rate_ratio * q, start = second_stream)
            @named c = JacobianStreamSource(rate = fixed_rate, start = 3.0)
            @named receiver = JacobianStreamReceiver()
            sys = mtkcompile(
                System(
                    [D(q) ~ -1, connect(a.port, b.port, c.port, receiver.port)], t;
                    name = :reversing_mixer, systems = [a, b, c, receiver]
                )
            )
            row = findfirst(isequal(sys.receiver.z), unknowns(sys))
            col = findfirst(isequal(q), unknowns(sys))
            for sparse in (false, true)
                prob = ODEProblem(sys, [], (0.0, 1.0); jac = true, sparse)
                J = sparse ? copy(prob.f.jac_prototype) : zeros(length(prob.u0), length(prob.u0))
                prob.f.jac(J, prob.u0, prob.p, 0.0)
                @test J[row, col] ≈ slope
            end
        end
    end
end
