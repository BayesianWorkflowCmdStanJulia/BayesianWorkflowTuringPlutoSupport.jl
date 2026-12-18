# Example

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
