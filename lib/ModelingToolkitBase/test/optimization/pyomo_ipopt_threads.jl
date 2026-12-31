using ModelingToolkitBase
using ModelingToolkitBase: t_nounits as t, D_nounits as D
using Pyomo
using PythonCall: pyimport, pyconvert
using Test
import DiffEqBase: solve

# A stand-in `ipopt` executable records what the solver subprocess inherits.
@testset "OMP_NUM_THREADS of the Pyomo ipopt subprocess" begin
    ipopt = string(Pyomo.opt.SolverFactory("ipopt").executable())
    dir = mktempdir()
    record = joinpath(dir, "omp_num_threads")
    wrapper = joinpath(dir, "ipopt")
    write(
        wrapper, """
        #!/bin/sh
        echo "\${OMP_NUM_THREADS-unset}" > '$record'
        exec '$ipopt' "\$@"
        """
    )
    chmod(wrapper, 0o755)

    @variables x(t)
    @mtkcompile sys = System([D(x) ~ -x], t)
    prob = PyomoDynamicOptProblem(sys, [x => 1.0], (0.0, 1.0); dt = 0.1)

    function subprocess_threads()
        sol = solve(prob, PyomoCollocation(wrapper, BackwardEuler()))
        @test sol.sol.u[end][1] ≈ 1.1^-10
        return readchomp(record)
    end

    environ = pyimport("os").environ
    pyomp() = pyconvert(Union{Nothing, String}, environ.get("OMP_NUM_THREADS"))
    inherited = pyomp()
    inherited === nothing || environ.pop("OMP_NUM_THREADS")
    try
        withenv("OMP_NUM_THREADS" => nothing) do
            @test subprocess_threads() == "1"
            @test pyomp() === nothing
            @test !haskey(ENV, "OMP_NUM_THREADS")
        end
        # Set from Julia after Python started, so absent from `os.environ`
        withenv("OMP_NUM_THREADS" => "3") do
            @test subprocess_threads() == "3"
            @test ENV["OMP_NUM_THREADS"] == "3"
        end
        environ["OMP_NUM_THREADS"] = "2"
        @test subprocess_threads() == "2"
        @test pyomp() == "2"
    finally
        environ.pop("OMP_NUM_THREADS", nothing)
        inherited === nothing || (environ["OMP_NUM_THREADS"] = inherited)
    end
end
