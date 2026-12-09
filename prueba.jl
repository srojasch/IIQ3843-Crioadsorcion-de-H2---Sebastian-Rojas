using Pkg
Pkg.activate(".")
Pkg.instantiate()
mkpath("outputs/grid_independence")
mkpath("outputs/extra")

include("finite_model_xiao.jl")