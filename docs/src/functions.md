```@meta
CurrentModule = BayesianWorkflowTuringPlutoSupport
```

# Functions

The functions this package adds to
[BayesianWorkflow.jl](https://bayesianworkflowcmdstanjulia.github.io/BayesianWorkflow.jl/dev/functions/), which it re-exports.

`draws_matrix` and, with `using CmdStan`, `compare_with_stan` also have methods for
this package's results; [their documentation](https://bayesianworkflowcmdstanjulia.github.io/BayesianWorkflow.jl/dev/functions/) is in BayesianWorkflow.jl.

```@docs
BayesianWorkflowTuringPlutoSupport
```

## Sampling

```@docs
turing_sample
turing_elapsed
```

## Draws and summaries

```@docs
posterior_df
draws_array
pointwise_loglik
turing_summary
sampler_summary
diagnostics
draws_nt
divergences
divergent_draws
treedepth_hits
```

## Simulation-based calibration checking

```@docs
turing_sbc_run
```

## Quadratic approximation

```@docs
turing_quap
TuringQuap
distr
quap_summary
```

## Linear regression

```@docs
Regression
turing_model
```

