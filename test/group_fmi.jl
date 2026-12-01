include("shared/mtktestset.jl")

@safetestset "FMI CoSimulation Output Derivatives" include("fmi/output_derivatives.jl")
@safetestset "FMI Extension Test" include("fmi/fmi.jl")
