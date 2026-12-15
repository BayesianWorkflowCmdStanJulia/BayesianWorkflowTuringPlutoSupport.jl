# The CmdStan.jl part of BayesianWorkflowTuringPlutoSupport: loaded when a
# notebook (or a session) runs `using CmdStan` next to the support package. The
# methods for CmdStan.jl results (`posterior_df`, `fit_summary`, `draws_matrix`,
# `incomplete_chains`, …) come from BayesianWorkflow.jl's own CmdStan extension.

module CmdStanExt

using BayesianWorkflowTuringPlutoSupport
using BayesianWorkflowTuringPlutoSupport: turing_elapsed
import BayesianWorkflowTuringPlutoSupport: compare_with_stan
using BayesianWorkflowTuringPlutoSupport.BayesianWorkflow: incomplete_chains
using BayesianWorkflowTuringPlutoSupport.DataFrames: DataFrame, insertcols!
using CmdStan: CmdStan, StanModel, Sample, stan, stan_metadata

function compare_with_stan(name::AbstractString, prog::AbstractString, data, post::DataFrame;
        method = Sample(), params = Symbol.(names(post)), kwargs...)
    stan_name = replace(name, r"[^A-Za-z0-9_]" => "_") * "s"
    compile_s = @elapsed sm = StanModel(stan_name, prog)
    stan_s = @elapsed fit = stan(sm, method; data, kwargs...)
    comparison = insertcols!(compare_posteriors(post, posterior_df(fit), params;
        labels = ("turing", "stan")), 1, :model => name)
    dropped_chains = incomplete_chains(fit)
    chains_s = sum(t -> get(t, "Total", get(t, "Warm-up", 0.0) + get(t, "Sampling", 0.0)),
        stan_metadata(fit).timing; init = 0.0)
    timing = (model = String(name), turing_s = turing_elapsed(post), stan_s = stan_s,
        stan_chains_s = chains_s, stan_compile_s = compile_s)
    (; comparison, timing, fit, model = sm, dropped_chains)
end

end # module
