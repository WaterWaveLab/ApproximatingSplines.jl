# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using Test, LinearAlgebra, ApproximatingSplines

const groups = ["basis","fitting","selection","queries","losses","geometry",
                "grids","hydraulics","precision","readers"]
const chosen = isempty(ARGS) ? groups : ARGS
issubset(chosen,groups) || error("Choose among "*join(groups,", "))
@testset "ApproximatingSplines" begin
    for group in chosen
        @testset "$group" begin
            include(group*".jl")
        end
    end
end
