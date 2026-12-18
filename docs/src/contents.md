# Contents

After `using BayesianWorkflowTuringPlutoSupport`:

* **Everything BayesianWorkflow.jl exports**: the datasets (`bw_datadir`), summaries
  (`model_summary`, `post_summary`, `hpdi`, `spin`, …), PSIS-LOO and model comparison,
  convergence diagnostics (`rhat`, `ess_bulk`, … on `draws_matrix(chn, "b.1")` or
  `draws_matrix(post, "b.1"; nchains)`), SBC ranks and bands, `compare_posteriors`, the
  Stan-style log densities (`binomial_logit_lpmf`, `poisson_log_lpmf`, …, for
  `@addlogprob!`), and, with Makie or CairoMakie loaded, the plots. Its
  [documentation](https://bayesianworkflowcmdstanjulia.github.io/BayesianWorkflow.jl/dev/functions/) lists them.
  MCMCChains.jl also exports a `rhat`: after `using MCMCChains` write `BayesianWorkflow.rhat`.
* **Turing.jl, and `Chains` and `replacenames` from MCMCChains.jl**, re-exported.
* Translated models, on top of Turing.jl:

  | Function | Does | Stan counterpart |
  |---|---|---|
  | `turing_sample(model; sampler, ndraws, nchains, rng, ensemble, init)` | NUTS on a Turing `@model`, several chains, as `MCMCChains.Chains` | `stan(m, Sample(); data, init)` |
  | `turing_quap(model; init)` | quadratic approximation: posterior mode and covariance; `distr(q)`, `posterior_df(q; draws)`, `quap_summary(q)` | `stan_glm(..., algorithm = "optimizing")`, CmdStan's `laplace` |
  | `Regression(y, (b1 = x1, …), a_sd, b_sd)`, `turing_model(m)` | a Gaussian linear regression and its Turing model; `turing_sample(m)` and `turing_quap(m)` name the slopes `b1`, …; the priors can also be given as `Normal` distributions | a Gaussian linear regression |
  | `posterior_df(chn)` | draws as a DataFrame with Stan-style column names (`mu`, `b.1`, `S.1.2`) | `posterior_df(fit)` |
  | `draws_array(chn)` | draws × chains × parameter elements | |
  | `draws_matrix(chn, name)` | iterations × chains of one parameter element, for `rhat`, `ess_bulk`, … | `draws_matrix(fit, name)` |
  | `turing_summary(chn)` | mean, sd, bulk ESS and R̂ per parameter element | `fit_summary(fit)` |
  | `turing_summary(post)` | the same for a table of draws, including columns computed from them | |
  | `sampler_summary(chn)` | acceptance rate, tree depth, divergences and step size per chain | CmdStan's diagnostics |
  | `pointwise_loglik(model, chn)`, `pointwise_loglik(model, q; draws, rng)` | draws × observations log likelihood, of a NUTS result or of draws from a quadratic approximation `q`, for `psisloo`, `waic` | `log_lik` in `generated quantities` |
  | `ordered(d)` (from Bijectors.jl) | a distribution over increasing vectors | Stan's `ordered[n]` |
  | `compare_with_stan(name, prog, data, post; method, params, kwargs...)` | (needs `using CmdStan`) compiles and runs the Stan program, compares with `post` (`compare_posteriors` with `labels = ("turing", "stan")`); also returns the elapsed times (`turing_s`, `stan_s`, `stan_chains_s`, `stan_compile_s`) and the Stan chains left out because they stopped early (`dropped_chains`) | |
  | `turing_elapsed(chn)`, `turing_elapsed(post)` | elapsed time of a Turing run (kept as metadata of `posterior_df(chn)`) | |

With CmdStan.jl loaded, BayesianWorkflow.jl's own CmdStan extension also adds
`posterior_df`, `fit_summary`, `distr`, `draws_matrix`, `loglik` and `stanc_warnings`
for CmdStan.jl results.

Up to v0.1.0 this package carried its own copies of the datasets and the shared
functions. `PI`, `lin`, `logprob`, `estimparam`, `meanlowerupper`, `scale!`,
`summary_value`, `compare_models`, `categorical_logit_lpmf`, `ordered_logistic_lpmf`,
`softmax`, `pairplot`, `plot_model_coef` and `getellipsepoints`, which no notebook used,
are gone. `compare_posteriors` now needs `labels`, e.g. `labels = ("turing", "stan")`.

The Turing.jl helpers come from RegressionAndOtherStoriesTuringPlutoSupport.jl, the template of
this package, which took them from
[StatisticalRethinkingTuringPlutoSupport.jl](https://github.com/StatisticalRethinkingJulia/StatisticalRethinkingTuringPlutoSupport.jl).
