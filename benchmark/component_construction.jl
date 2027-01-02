using ModelingToolkitBase
using ModelingToolkitBase: D_nounits as D, t_nounits as t
using ModelingToolkitBase.SciMLBase: successful_retcode
using OrdinaryDiffEqTsit5: Tsit5, solve

macro constructor_compilation(declaration)
    if "--despecialize" in ARGS
        insert!(declaration.args, 3, QuoteNode(:despecialize))
    end
    return esc(declaration)
end

@constructor_compilation @connector function DecayReadout(; name)
    @variables y(t) [output = true]
    return System(Equation[], t, [y], []; name)
end

@constructor_compilation @component function Decay(rate::Float64; name, initial::Float64)
    @named readout = DecayReadout()
    @variables x(t) = initial
    return System([D(x) ~ -rate * x, readout.y ~ x], t, [x], []; name, systems = [readout])
end

@constructor_compilation @component function DecayBank(count::Int; name)
    systems = [
        Decay(0.5 + i / 64; name = Symbol(:decay, i), initial = i / count)
            for i in 1:count
    ]
    return System(Equation[], t, [], []; name, systems)
end

function verify_readouts(model, count)
    times = range(0.0, 2.0; length = 9)
    problem = ODEProblem(mtkcompile(model), [], (first(times), last(times)))
    solution = solve(problem, Tsit5(); saveat = times, abstol = 1.0e-11, reltol = 1.0e-11)
    @assert successful_retcode(solution)
    max_error = maximum(1:count) do i
        readout = getproperty(model, Symbol(:decay, i)).readout.y
        expected = (i / count) .* exp.(-(0.5 + i / 64) .* times)
        maximum(abs, solution[readout] .- expected)
    end
    @assert max_error < 1.0e-8
    return max_error
end

# Run in separate fresh processes with and without --despecialize.
# invokelatest keeps constructor compilation inside the measured call.
count = 32
first_build = @timed Base.invokelatest(DecayBank, count; name = :bank)
warm_builds = [@timed(Base.invokelatest(DecayBank, count; name = :bank)) for _ in 1:10]
max_error = verify_readouts(first_build.value, count)
if hasfield(Method, :compile)
    keywords = (name = :bank,)
    method = which(Core.kwcall, (typeof(keywords), typeof(DecayBank), Int))
    println("method-local minimum compilation: ", method.compile == 3)
end
println("first build seconds: ", first_build.time)
if hasproperty(first_build, :compile_time)
    println("first build compilation seconds: ", first_build.compile_time)
end
println("warm build seconds (minimum of 10): ", minimum(b -> b.time, warm_builds))
println("maximum analytical readout error: ", max_error)
