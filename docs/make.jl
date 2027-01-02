using Documenter, ModelingToolkit
using ModelingToolkit: SciMLBase
using ModelingToolkitBase
using ModelingToolkitTearing
using StateSelection
# To load docstring from extension
import FMI, CommonSolve, JumpProcesses

MTKFMIExt = Base.get_extension(ModelingToolkit, :MTKFMIExt)

# Make sure that plots don't throw a bunch of warnings / errors!
ENV["GKSwstype"] = "100"
using Plots

cp("./docs/Manifest.toml", "./docs/src/assets/Manifest.toml", force = true)
cp("./docs/Project.toml", "./docs/src/assets/Project.toml", force = true)

include("pages.jl")

mathengine = MathJax3(
    Dict(
        :loader => Dict("load" => ["[tex]/require", "[tex]/mathtools"]),
        :tex => Dict(
            "inlineMath" => [["\$", "\$"], ["\\(", "\\)"]],
            "packages" => [
                "base",
                "ams",
                "autoload",
                "mathtools",
                "require",
            ]
        )
    )
)

makedocs(
    sitename = "ModelingToolkit.jl",
    authors = "Chris Rackauckas",
    modules = [ModelingToolkitBase, ModelingToolkit, ModelingToolkitTearing, StateSelection, MTKFMIExt],
    clean = true, doctest = true, checkdocs = :exports, linkcheck = true,
    linkcheck_ignore = [
        "https://epubs.siam.org/doi/10.1137/0903023",
        # this link tends to fail linkcheck stochastically and often takes much longer to succeed
        # even in the browser it takes ages
        "http://www.scholarpedia.org/article/Differential-algebraic_equations",
        "https://link.springer.com/book/10.1007/978-3-030-91032-7",
        # Coveralls denies automated requests with HTTP 403; keep the README badge.
        "https://coveralls.io/github/SciML/ModelingToolkit.jl?branch=master",
        # The vendor site intermittently returns HTTP 500 to automated link checks.
        "https://www.3ds.com/products/catia/dymola/",
        # The CI link check could not fetch this PDF (curl failed); the host is not reachable from every network.
        "https://ep.liu.se/ecp/043/075/ecp09430097.pdf",
        "https://fmi-standard.org/",
        "https://juliadynamics.github.io/DynamicalSystemsDocs.jl/attractors/stable/",

    ],
    format = Documenter.HTML(;
        assets = ["assets/favicon.ico"],
        mathengine,
        canonical = "https://docs.sciml.ai/ModelingToolkit/stable/",
        prettyurls = (get(ENV, "CI", nothing) == "true"),
        # This page gets especially big with all the problem docstrings
        size_threshold_ignore = ["API/problems.md"]
    ),
    pages = pages
)

deploydocs(
    repo = "github.com/SciML/ModelingToolkit.jl.git";
    push_preview = true
)
