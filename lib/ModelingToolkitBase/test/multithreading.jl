using ModelingToolkitBase, OrdinaryDiffEqTsit5, SciMLBase
using ModelingToolkitBase: t_nounits as t, D_nounits as D, SymbolicT
using SciMLBase: EnsembleProblem, EnsembleThreads

const TRAJECTORIES = 100

@variables x(t) y(t) z(t)
@parameters sigma rho beta

eqs = [
    D(x) ~ sigma * (y - x),
    D(y) ~ x * (rho - z) - y,
    D(z) ~ x * y - beta * z,
]

@named raw_lorenz = System(eqs, t)
lorenz = mtkcompile(raw_lorenz)
u0_p0 = Dict{SymbolicT, Float64}(
    x => 1.0,
    y => 0.0,
    z => 0.0,
    sigma => 10.0,
    rho => 28.0,
    beta => 8 / 3,
)

base_prob = ODEProblem(lorenz, u0_p0, (0.0, 100.0))

function prob_func(prob, ctx)
    # Intentional symbolic `remake`
    rho_i = 20.0 + 0.01 * ctx.sim_id
    return remake(
        prob; p = Dict{SymbolicT, Float64}(
            sigma => 10.0,
            rho => rho_i,
            beta => 8 / 3,
        )
    )
end

ensemble = EnsembleProblem(
    base_prob;
    prob_func = prob_func,
    safetycopy = false,
)

@test_nowarn solve(
    ensemble, Tsit5(), EnsembleThreads();
    trajectories = TRAJECTORIES,
)

@testset "Observed functions are cached safely from several threads" begin
    @variables w(t) = 1.0
    @mtkcompile obs_sys = System([D(w) ~ -w], t)
    # A fresh problem per round, so that every round grows a new cache from several threads
    for _ in 1:20
        prob = ODEProblem(obs_sys, [], (0.0, 1.0))
        vals = zeros(200)
        Threads.@threads for i in 1:200
            vals[i] = prob[w^2 + i]
        end
        @test vals == 1.0 .+ (1:200)
        dict = prob.f.observed.dict
        @test length(dict) == 200
        @test all(i -> haskey(dict, ModelingToolkitBase.value(w^2 + i)), 1:200)
    end
    prob = ODEProblem(obs_sys, [], (0.0, 1.0))
    @test ModelingToolkitBase.EnzymeCore.EnzymeRules.inactive_type(typeof(prob.f.observed))
    prob[w^3]
    copied = deepcopy(prob)
    @test copied[w^3] == 1.0
    @test copied[w^4] == 1.0
    @test length(prob.f.observed.dict) == 1
    @test length(copied.f.observed.dict) == 2

    insert = ModelingToolkitBase.insert_observed_function!
    fn = prob.f.observed(w^3)
    function fill_cache!(cache, n)
        for i in 1:n
            insert(cache, i, fn)
        end
    end
    fill_cache!(ODEProblem(obs_sys, [], (0.0, 1.0)).f.observed, 16)
    small = ODEProblem(obs_sys, [], (0.0, 1.0)).f.observed
    large = ODEProblem(obs_sys, [], (0.0, 1.0)).f.observed
    small_bytes = @allocated fill_cache!(small, 1024)
    large_bytes = @allocated fill_cache!(large, 4096)
    @test all(i -> get(small.dict, i, nothing) === fn, 1:1024)
    @test all(i -> get(large.dict, i, nothing) === fn, 1:4096)
    @test large_bytes < 8 * small_bytes
end
