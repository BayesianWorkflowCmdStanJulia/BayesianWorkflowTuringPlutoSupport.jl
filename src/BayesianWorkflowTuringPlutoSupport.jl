"""
    BayesianWorkflowTuringPlutoSupport

Support functions for the BayesianWorkflowTuringPluto notebooks (Bayesian
Workflow, with the models of the BayesianWorkflowCmdStanPluto notebooks
translated to Turing.jl).

It re-exports BayesianWorkflow.jl, the data and sampler-independent functions
shared by the three notebook projects (`bw_datadir`, `model_summary`,
PSIS-LOO, convergence diagnostics, SBC, the Stan-style log densities, the
plots, and the CmdStan.jl methods of `posterior_df`, `fit_summary`, …), so
the notebooks only need this one package. On top of that it re-exports
Turing.jl and MCMCChains.jl, and adds `turing_sample`, `posterior_df` of
Turing chains, `turing_summary`, `sampler_summary`, `pointwise_loglik`,
`turing_quap` (the quadratic approximation) and `Regression` with
`turing_model`. The Turing.jl helpers come from
RegressionAndOtherStoriesTuringPlutoSupport.

`compare_with_stan`, which runs the Stan version of a model next to its
translation, needs `using CmdStan` (a package extension); plotting needs
Makie or CairoMakie.
"""
module BayesianWorkflowTuringPlutoSupport

using Reexport

@reexport using BayesianWorkflow
@reexport using Turing
@reexport using MCMCChains: MCMCChains, Chains, replacenames
using Turing: DynamicPPL
using Bijectors: ordered

# The generic functions of BayesianWorkflow.jl this package adds methods to
import BayesianWorkflow: posterior_df, distr, pointwise_loglik, draws_matrix,
    compare_with_stan, divergences, divergent_draws, diagnostics

using MCMCDiagnosticTools: ess_rhat
import ForwardDiff
import ReverseDiff

# Translated models: sampling with Turing.jl and its results
include("turing/sampling.jl")
include("turing/quap.jl")
include("turing/regression.jl")
include("turing/diagnostics.jl")
include("turing/sbc.jl")

export
    turing_sample,
    turing_summary,
    sampler_summary,
    turing_elapsed,
    draws_nt,
    treedepth_hits,
    turing_sbc_run,
    InitFromUniform,
    draws_array,
    TuringQuap,
    turing_quap,
    quap_summary,
    Regression,
    turing_model,
    ordered

end # module
