# BayesianWorkflowTuringPlutoSupport.jl

[![CI](https://github.com/BayesianWorkflowCmdStanJulia/BayesianWorkflowTuringPlutoSupport.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/BayesianWorkflowCmdStanJulia/BayesianWorkflowTuringPlutoSupport.jl/actions/workflows/CI.yml)
[![Coverage](https://codecov.io/gh/BayesianWorkflowCmdStanJulia/BayesianWorkflowTuringPlutoSupport.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/BayesianWorkflowCmdStanJulia/BayesianWorkflowTuringPlutoSupport.jl)

> **Status:** not yet registered. The BayesianWorkflowTuringPluto notebooks that will use it are still being written; so far there is one, `00-Getting started`. Since v0.2.0 it builds on BayesianWorkflow.jl.

Support functions for the
BayesianWorkflowTuringPluto.jl notebooks,
which work through *Bayesian Workflow* (Gelman, Vehtari et al.) with Pluto, using
[Turing.jl](https://github.com/TuringLang/Turing.jl) for the models. The models are
translations of the Stan models in
[BayesianWorkflowCmdStanPluto.jl](https://github.com/BayesianWorkflowCmdStanJulia/BayesianWorkflowCmdStanPluto.jl);
Stan (through [CmdStan.jl](https://github.com/StanJulia/CmdStan.jl) v7) remains available to
check a translation against the original: load CmdStan.jl next to this package
(`using CmdStan`) and the CmdStanExt package extension adds `compare_with_stan`.

The package re-exports [BayesianWorkflow.jl](https://github.com/BayesianWorkflowCmdStanJulia/BayesianWorkflow.jl),
which holds the datasets and the sampler-independent functions the three Bayesian
Workflow projects share, and adds what needs Turing.jl. The Turing.jl helpers come from
RegressionAndOtherStoriesTuringPlutoSupport.jl, the template of this package, which took them from
[StatisticalRethinkingTuringPlutoSupport.jl](https://github.com/StatisticalRethinkingJulia/StatisticalRethinkingTuringPlutoSupport.jl).

The overview of all Bayesian Workflow projects is in [BayesianWorkflow.jl](https://github.com/BayesianWorkflowCmdStanJulia/BayesianWorkflow.jl).

## Installation

The package is not registered yet. The BayesianWorkflowTuringPluto notebooks use a
clone in `~/.julia/dev` next to that project, which finds it there through `[sources]`;
this package finds BayesianWorkflow.jl the same way, so clone both:

```
$ cd ~/.julia/dev
$ git clone https://github.com/BayesianWorkflowCmdStanJulia/BayesianWorkflow.jl.git BayesianWorkflow
$ git clone https://github.com/BayesianWorkflowCmdStanJulia/BayesianWorkflowTuringPlutoSupport.jl.git BayesianWorkflowTuringPlutoSupport
```

This package needs Julia 1.11 or later. Running the Stan version of a model also needs
CmdStan.jl in the environment (`using CmdStan`) and a CmdStan installation (≥ 2.40); see the
CmdStan.jl README. The Turing.jl models need neither.

## Contents

After `using BayesianWorkflowTuringPlutoSupport`:

* **Everything BayesianWorkflow.jl exports**: the datasets (`bw_datadir`), summaries
  (`model_summary`, `post_summary`, `hpdi`, `spin`, …), PSIS-LOO and model comparison,
  convergence diagnostics (`rhat`, `ess_bulk`, … on `draws_matrix(chn, "b.1")` or
  `draws_matrix(post, "b.1"; nchains)`), SBC ranks and bands, `compare_posteriors`, the
  Stan-style log densities (`binomial_logit_lpmf`, `poisson_log_lpmf`, …, for
  `@addlogprob!`), and, with Makie or CairoMakie loaded, the plots. Its README lists them.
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
