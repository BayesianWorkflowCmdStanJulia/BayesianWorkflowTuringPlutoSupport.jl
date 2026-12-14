# BayesianWorkflowTuringPlutoSupport.jl

[![CI](https://github.com/BayesianWorkflowCmdStanJulia/BayesianWorkflowTuringPlutoSupport.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/BayesianWorkflowCmdStanJulia/BayesianWorkflowTuringPlutoSupport.jl/actions/workflows/CI.yml)

> **Status:** new, not yet registered. The BayesianWorkflowTuringPluto notebooks that will use it are still being written.

Support functions and datasets for the
BayesianWorkflowTuringPluto.jl notebooks,
which work through *Bayesian Workflow* (Gelman, Vehtari et al.) with Pluto, using
[Turing.jl](https://github.com/TuringLang/Turing.jl) for the models. The models are
translations of the Stan models in
[BayesianWorkflowCmdStanPluto.jl](https://github.com/BayesianWorkflowCmdStanJulia/BayesianWorkflowCmdStanPluto.jl);
Stan (through [CmdStan.jl](https://github.com/StanJulia/CmdStan.jl) v7) remains available to
check a translation against the original: load CmdStan.jl next to this package
(`using CmdStan`) and the CmdStanExt package extension adds the Stan functions.

The datasets, convergence diagnostics, SBC and LOO functions are those of
[BayesianWorkflowCmdStanPlutoSupport.jl](https://github.com/BayesianWorkflowCmdStanJulia/BayesianWorkflowCmdStanPlutoSupport.jl)
(see its `data/README.md` for the sources of the datasets). The Turing.jl helpers come from
RegressionAndOtherStoriesTuringPlutoSupport.jl, the template of this package, which took them from
[StatisticalRethinkingTuringPlutoSupport.jl](https://github.com/StatisticalRethinkingJulia/StatisticalRethinkingTuringPlutoSupport.jl).
Collecting only what the notebooks use in one package keeps their dependency tree small.

The overview of all Bayesian Workflow projects is in [BayesianWorkflow.jl](https://github.com/BayesianWorkflowCmdStanJulia/BayesianWorkflow.jl).

## Installation

The package is not registered yet. The BayesianWorkflowTuringPluto notebooks use a
clone in `~/.julia/dev` next to that project, which finds it there through `[sources]`:

```
$ cd ~/.julia/dev
$ git clone https://github.com/BayesianWorkflowCmdStanJulia/BayesianWorkflowTuringPlutoSupport.jl.git BayesianWorkflowTuringPlutoSupport
```

This package needs Julia 1.11 or later. Running the Stan version of a model also needs
CmdStan.jl in the environment (`using CmdStan`) and a CmdStan installation (≥ 2.40); see the
CmdStan.jl README. The Turing.jl models need neither.

## Contents

Always available after `using BayesianWorkflowTuringPlutoSupport`:

* Data: `bw_datadir` (`bw_datadir("bioassay", "bioassay.csv")` is `data/bioassay/bioassay.csv`); see `data/README.md`.
* Summaries and intervals: `model_summary`, `hpdi`, `PI`, `estimparam`, `meanlowerupper`.
* Posterior helpers: `link`, `lin`, `simulate`, `logprob`, `lppd`, `psisloo`, `pk_qualify`, `waic`, `var2`, `scale!` / `scale_df_cols!`.
* Model checking and comparison: `psis_weights`, `loo_pit`, `importance_weights` (e.g. for power-scaling a prior), `pit_ecdf_band`, `loo_compare` (with `p_better`), `stacking_weights`.
* Convergence diagnostics as in the R `posterior` package, on an iterations × chains matrix (`draws_matrix(chn, "b.1")`, `draws_matrix(post, "b.1"; nchains)`): `rhat`, `rhat_basic`, `rank_normalize`, `ess_bulk`, `ess_tail`, `ess_basic` / `ess_mean`, `ess_quantile`, `mcse_mean`, `mcse_quantile`, `draws_summary`.
  MCMCChains.jl also exports a `rhat`: after `using MCMCChains` write `BayesianWorkflowTuringPlutoSupport.rhat`.
* Simulation-based calibration checking (chapter 14): `sbc_rank`, `sbc_gamma`, `sbc_gamma_threshold`, `sbc_ecdf_band`. (BayesianWorkflowCmdStanPlutoSupport's `sbc_run`, which drives CmdStan, is not included.)
* `logistic` (from StatsFuns) and `default_figure_resolution`.
* Translated models, on top of Turing.jl:

  | Function | Does | Stan counterpart |
  |---|---|---|
  | `turing_sample(model; sampler, ndraws, nchains, rng, ensemble, init)` | NUTS on a Turing `@model`, several chains, as `MCMCChains.Chains` | `stan(m, Sample(); data, init)` |
  | `turing_quap(model; init)` | quadratic approximation: posterior mode and covariance; `distr(q)`, `posterior_df(q; draws)`, `quap_summary(q)` | `stan_glm(..., algorithm = "optimizing")`, CmdStan's `laplace` |
  | `Regression(y, (b1 = x1, …), a_sd, b_sd)`, `turing_model(m)` | a Gaussian linear regression and its Turing model; `turing_sample(m)` and `turing_quap(m)` name the slopes `b1`, …; the priors can also be given as `Normal` distributions | a Gaussian linear regression |
  | `posterior_df(chn)` | draws as a DataFrame with Stan-style column names (`mu`, `b.1`, `S.1.2`) | `posterior_df(fit)` |
  | `draws_array(chn)` | draws × chains × parameter elements | |
  | `turing_summary(chn)` | mean, sd, bulk ESS and R̂ per parameter element | `fit_summary(fit)` |
  | `turing_summary(post)` | the same for a table of draws, including columns computed from them | |
  | `sampler_summary(chn)` | acceptance rate, tree depth, divergences and step size per chain | CmdStan's diagnostics |
  | `pointwise_loglik(model, chn)`, `pointwise_loglik(model, q; draws, rng)` | draws × observations log likelihood, of a NUTS result or of draws from a quadratic approximation `q`, for `compare_models`, `psisloo`, `waic` | `log_lik` in `generated quantities` |
  | `binomial_logit_lpmf`, `poisson_log_lpmf`, `categorical_logit_lpmf`, `neg_binomial_2_log_lpmf`, `ordered_logistic_lpmf` | numerically stable log probabilities on the scale of the linear predictor, for `@addlogprob!` | the Stan functions of the same name |
  | `ordered(d)` (from Bijectors.jl) | a distribution over increasing vectors | Stan's `ordered[n]` |
  | `compare_posteriors(post, post_stan)` | means and sds of two posteriors side by side | |
  | `compare_with_stan(name, prog, data, post; method, params, kwargs...)` | compiles and runs the Stan program, compares with `post`; also returns the elapsed times (`turing_s`, `stan_s`, `stan_chains_s`, `stan_compile_s`) | |
  | `turing_elapsed(chn)`, `turing_elapsed(post)` | elapsed time of a Turing run (kept as metadata of `posterior_df(chn)`) | |

  Also exported: `logsumexp`, `log1pexp` and `softmax` (from StatsFuns).

* Shared notebook code:

  | Function | Does | Replaces (StanSample.jl) |
  |---|---|---|
  | `summary_value(ms, :a, :mean)` | one statistic for one parameter from a `fit_summary`/`model_summary` table | `ms[:a, :mean]` |
  | `compare_models("m1" => ll1, "m2" => ll2)` | WAIC/PSIS comparison of pointwise log likelihoods, as R's `compare()` | |
  | `notebook_layout(; left, right)` | the page-width `<style>` cell | the `html"<style>…"` cell |

* Re-exported: Turing.jl, `Chains` and `replacenames` from MCMCChains.jl, CSV, DataFrames, Distributions, StatsBase, Statistics, Random, LinearAlgebra,
  NamedArrays, KernelDensity, LaTeXStrings.

Through package extensions, once the other packages are loaded:

| Load | Adds |
|---|---|
| CmdStan | `compare_with_stan(name, prog, data, post)`; `stanc_warnings(prog)` (stanc's pedantic warnings); `draws_matrix(fit, name)`; for CmdStan.jl results `posterior_df(fit)` (draws as a DataFrame, no `chain`/`draw`/`__` columns; StanSample.jl's `read_samples(m, :dataframe)`), `posterior_df(q)` and `distr(q)` of a `quap` result (v10's `sample(qm)`, `qm.distr`), `fit_summary(fit, [:a, :b])` (`stansummary` rows; v10's `describe(m, [:a, :b])`), and `loglik(fit)` for `compare_models` |
| Makie (or CairoMakie) | `trankplot`, `plot_chains`, `pairplot`, `plot_model_coef`, `getellipsepoints`, `sbc_plot` (SBC rank histograms and ECDF difference plots) |
| Makie and CmdStan | `plot_model_coef([fit1, fit2], [:a, :b])` for a vector of `StanResult`s |

## Usage

A model is a Turing.jl `@model` function of the data. Constraints come from the
support of the priors: `sigma ~ Exponential(1)` keeps `sigma` positive. The linear
regression of the first pass through the workflow:

```julia
using CairoMakie
using BayesianWorkflowTuringPlutoSupport     # also loads Turing.jl

x = randn(100)
y = 1 .+ 0.5 .* x .+ 0.8 .* randn(100)

@model function linreg(x, y)
    a ~ Normal(0, 2)
    b ~ Normal(0, 1)
    sigma ~ Exponential(1)
    for i in eachindex(y)
        y[i] ~ Normal(a + b * x[i], sigma)
    end
end

chn = turing_sample(linreg(x, y))
turing_summary(chn)
rhat(draws_matrix(chn, "b")), ess_tail(draws_matrix(chn, "b"))

post = posterior_df(chn)
hpdi(post.b)
trankplot(post, "b")

loo, loos, ks = psisloo(pointwise_loglik(linreg(x, y), chn))
```

The same model with Stan, to check the translation:

```julia
using CmdStan     # loads the CmdStanExt extension

stan_linreg = "
data { int N; vector[N] x; vector[N] y; }
parameters { real a; real b; real<lower=0> sigma; }
model {
    a ~ normal(0, 2);
    b ~ normal(0, 1);
    sigma ~ exponential(1);
    y ~ normal(a + b * x, sigma);
}"

res = compare_with_stan("linreg", stan_linreg, (N = 100, x = x, y = y), post)
res.comparison
```

## Issues, comments and questions

Please file issues, comments and questions
[here](https://github.com/BayesianWorkflowCmdStanJulia/BayesianWorkflowTuringPlutoSupport.jl/issues).
Pull requests are also welcome.
