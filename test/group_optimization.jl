include("shared/mtktestset.jl")

@mtktestset("OptimizationSystem Test", "optimization/optimizationsystem.jl")
@mtktestset("InfiniteOpt Extension Test", "optimization/test_infiniteopt.jl")
