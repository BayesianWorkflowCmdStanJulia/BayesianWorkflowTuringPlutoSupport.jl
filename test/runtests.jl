using BayesianWorkflowTuringPlutoSupport
using CmdStan
using Test

@testset "BayesianWorkflowTuringPlutoSupport" begin
    include(joinpath(@__DIR__, "test_general.jl"))
    include(joinpath(@__DIR__, "test_comparison.jl"))
    include(joinpath(@__DIR__, "test_makie.jl"))
    include(joinpath(@__DIR__, "test_diagnostics.jl"))
    include(joinpath(@__DIR__, "test_sbc.jl"))
    include(joinpath(@__DIR__, "test_cmdstan.jl"))
    include(joinpath(@__DIR__, "test_turing.jl"))
end
