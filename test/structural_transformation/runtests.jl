using SafeTestsets

@safetestset "Utilities" begin
    include("utils.jl")
end
@safetestset "Index Reduction & SCC" begin
    include("index_reduction.jl")
end
@safetestset "Tearing" begin
    include("tearing.jl")
end
@safetestset "Stationary linear tearing" begin
    include("stationary_linear_tearing.jl")
end
@safetestset "Error growth in tearing" begin
    include("error_growth.jl")
end
