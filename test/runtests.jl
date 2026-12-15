using BayesianWorkflowTuringPlutoSupport
using Test

# Before CmdStan.jl is loaded: the package works without it
@testset "Without CmdStan.jl" begin
    @test Base.get_extension(BayesianWorkflowTuringPlutoSupport, :CmdStanExt) === nothing
    @test_throws MethodError compare_with_stan("m", "", nothing, DataFrame())
    # the shared functions come from BayesianWorkflow.jl
    @test parentmodule(psisloo) === BayesianWorkflow
    @test bw_datadir() == BayesianWorkflow.bw_datadir()
end

using CmdStan

@testset "BayesianWorkflowTuringPlutoSupport" begin
    @test Base.get_extension(BayesianWorkflowTuringPlutoSupport, :CmdStanExt) !== nothing
    include(joinpath(@__DIR__, "test_turing.jl"))
end
