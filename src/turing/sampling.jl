# Sampling a Turing.jl model, and the draws in the layout the notebooks use.

"""
    turing_sample(model; sampler = NUTS(1000, 0.8), ndraws = 1000, nchains = 4,
                  rng = default_rng(), ensemble = MCMCSerial(), init = nothing,
                  progress = false, kwargs...) -> MCMCChains.Chains

Sample the Turing.jl `model` with `sampler`, `nchains` chains of `ndraws` draws
each, after warmup. The default is NUTS with Stan's defaults: 1000 warmup
(adaptation) steps and a target acceptance rate of 0.8 (Turing's own default is
0.65). The result is an `MCMCChains.Chains`, which keeps the start and stop time
of each chain (see [`turing_elapsed`](@ref)).

Chains run one after another (`MCMCSerial()`); pass `ensemble = MCMCThreads()`
to run them on threads. The first run of a model includes Julia's compilation
of its code.

`init` is a NamedTuple of starting values, as Stan's `init`: every chain starts
there. A vector of NamedTuples gives every chain its own starting values. Stan's
default, a uniform draw from (-2, 2) on the unconstrained scale, is
`init = InitFromUniform()`, and Stan's `init = 0.1` is `init = InitFromUniform(-0.1, 0.1)`.
By default Turing draws a starting point from the prior.

Turing keeps the last warmup transition as the first draw of a chain. That
transition still has the step size of the adaptation and now and then diverges, so
`turing_sample` discards it too, as Stan does: the draws start with the first
transition after the warmup. (Not when `discard_adapt` or `discard_initial` is given.)

Other keywords go to Turing's `sample`. Stan's `Sample(delta = 0.99)` is
`sampler = NUTS(1000, 0.99)`; for models with hundreds of parameters use
`sampler = NUTS(1000, 0.8; adtype = AutoReverseDiff(; compile = true))`.

### Example
```julia
@model function m4_1(height)
    mu ~ Normal(178, 20)
    sigma ~ Uniform(0, 50)
    height ~ Normal(mu, sigma)    # or a loop over the observations, see the README
end
chn = turing_sample(m4_1(adults.height))
post = posterior_df(chn)
```
"""
function turing_sample(model::DynamicPPL.Model; sampler = NUTS(1000, 0.8), ndraws::Integer = 1000,
        nchains::Integer = 4, rng::AbstractRNG = Random.default_rng(), ensemble = MCMCSerial(),
        init = nothing, progress::Bool = false, kwargs...)
    kw = isnothing(init) ? (; kwargs...) :
        (; initial_params = init isa AbstractVector ? init_strategy.(init) : fill(init_strategy(init), nchains), kwargs...)
    # The first draw Turing keeps is the last warmup transition: discard one more.
    if sampler isa Union{NUTS,HMCDA} && sampler.n_adapts > 0 && !haskey(kw, :discard_adapt) && !haskey(kw, :discard_initial)
        kw = (; kw..., discard_initial = sampler.n_adapts + 1)
    end
    sample(rng, model, sampler, ensemble, ndraws, nchains; chain_type = Chains, progress, kw...)
end

init_strategy(init::NamedTuple) = InitFromParams(init)
init_strategy(init) = init      # e.g. InitFromUniform(-2, 2)

# Stan-style column names: "b[1]" -> "b.1", "S[1, 2]" -> "S.1.2"; the factor
# of a Cholesky parameter (LKJCholesky), "L.L[2, 1]", -> "L.2.1".
stan_name(s) = replace(replace(string(s), r"\.[LU]\[" => "["),
    r"[\[\]]" => (m -> m == "[" ? "." : ""), ", " => ".", "," => ".")

"""
    posterior_df(chn::Chains) -> DataFrame

The draws of the parameters as a `DataFrame`, one column per parameter element,
chains stacked: the layout of `posterior_df` of a CmdStan.jl fit, with Stan-style
names (`"b.1"` for Turing's `b[1]`, `"S.1.2"` for `S[1, 2]`), so `model_summary`,
the plotting functions and `compare_posteriors` work unchanged. The elapsed time
of the run is kept as the metadata `"turing_elapsed"` (see [`turing_elapsed`](@ref)).
"""
function posterior_df(chn::Chains)
    ps = names(chn, :parameters)
    v = chn[ps].value.data                   # draws × parameters × chains
    X = reduce(vcat, [v[:, :, c] for c in axes(v, 3)])
    df = DataFrame(Matrix{Float64}(X), stan_name.(ps))
    metadata!(df, "turing_elapsed", turing_elapsed(chn); style = :note)
end

"""
    draws_array(chn::Chains) -> Array{Float64,3}

The draws of the parameters as a `draws × chains × parameters` array, parameters
in the order of `posterior_df(chn)`.
"""
function draws_array(chn::Chains)
    ps = names(chn, :parameters)
    permutedims(Array{Float64}(chn[ps].value.data), (1, 3, 2))
end

# The draws of one parameter element of a Turing run, iterations × chains
# (docstring with the other methods in diagnostics/posterior.jl).
function draws_matrix(chn::Chains, name)
    ps = names(chn, :parameters)
    i = findfirst(p -> stan_name(p) == string(name) || string(p) == string(name), ps)
    isnothing(i) && throw(ArgumentError("no parameter $(name) in the chains"))
    Matrix{Float64}(chn[ps[i]].data)
end

summary_table(names, A) = begin
    res = ess_rhat(A)
    DataFrame(parameters = names,
              mean = vec(mean(A; dims = (1, 2))),
              std = [std(vec(A[:, :, p])) for p in axes(A, 3)],
              ess = res.ess, rhat = res.rhat)
end

"""
    turing_summary(chn::Chains) -> DataFrame

Mean, standard deviation, bulk ESS and R̂ per parameter element, with the names
of `posterior_df(chn)`.
"""
turing_summary(chn::Chains) = summary_table(stan_name.(names(chn, :parameters)), draws_array(chn))

"""
    turing_summary(post::DataFrame; nchains = 4) -> DataFrame

The same summary for a table of draws with the chains stacked, as
`posterior_df(chn)` returns it, so columns computed from the draws (transformed
parameters, generated quantities) can be summarized too.
"""
function turing_summary(post::DataFrame; nchains::Integer = 4)
    n = nrow(post) ÷ nchains
    summary_table(names(post), reshape(Matrix{Float64}(post), n, nchains, ncol(post)))
end

"""
    sampler_summary(chn::Chains) -> DataFrame

The NUTS statistics of each chain: mean acceptance rate, mean tree depth, the
number of divergent transitions (`numerical_error`) and the adapted step size.
"""
function sampler_summary(chn::Chains)
    has(s) = s in names(chn, :internals)
    col(s, c) = vec(chn[s].data[:, c])
    nc = size(chn, 3)
    DataFrame(chain = 1:nc,
        acceptance_rate = [has(:acceptance_rate) ? mean(col(:acceptance_rate, c)) : missing for c in 1:nc],
        tree_depth = [has(:tree_depth) ? mean(col(:tree_depth, c)) : missing for c in 1:nc],
        divergences = [has(:numerical_error) ? Int(sum(col(:numerical_error, c))) : missing for c in 1:nc],
        step_size = [has(:step_size) ? last(col(:step_size, c)) : missing for c in 1:nc])
end

"""
    turing_elapsed(chn::Chains) -> Float64
    turing_elapsed(post::DataFrame) -> Union{Float64, Missing}

The elapsed time in seconds of all chains of a Turing run: the sum of each
chain's stop minus start time (warmup included). `posterior_df(chn)` keeps it as
the metadata `"turing_elapsed"` of the DataFrame; `missing` for a DataFrame
without it, e.g. draws from a prior or a quadratic approximation.
"""
function turing_elapsed(chn::Chains)
    info = chn.info
    (haskey(info, :start_time) && haskey(info, :stop_time)) || return missing
    sum(info.stop_time .- info.start_time)
end
turing_elapsed(post::DataFrame) = metadata(post, "turing_elapsed", missing)

"""
    pointwise_loglik(model, chn::Chains) -> Matrix{Float64}

The pointwise log likelihood, draws × observations, for PSIS and WAIC, as the
`log_lik` vector of a Stan program's `generated quantities` block. Draws are in
the order of `posterior_df(chn)` (chains stacked), observations in the order the
model observes them.

One column per `~` statement on data: write the likelihood as a loop,
`for i in eachindex(y); y[i] ~ Normal(mu[i], sigma); end`, so that every
observation gets its own column. A single `y ~ MvNormal(...)` gives one column.

The result can be passed to `psisloo` and `waic`.
"""
function pointwise_loglik(model::DynamicPPL.Model, chn::Chains)
    ll = pointwise_loglikelihoods(model, chn[names(chn, :parameters)])
    vs = names(ll)
    reduce(vcat, [Matrix{Float64}(ll[vs].value.data[:, :, c]) for c in 1:size(ll, 3)])
end
