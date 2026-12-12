include("shared/mtktestset.jl")

@safetestset "Deprecated Co-Simulation Functors" include("fmi/deprecated_functors.jl")
@safetestset "FMI Extension Test" include("fmi/fmi.jl")
@safetestset "FMI Regressions" include("fmi/regressions.jl")
@safetestset "FMI Reference FMUs" include("fmi/reference_fmus.jl")
