"""
    turing_sbc_run(model, generate, S; vars, M = 100, ndraws = 1000, nchains = 4,
                   seed = 1, derived = identity, fit = nothing, kwargs...) -> DataFrame

Simulation-based calibration checking with Turing.jl: the counterpart of `sbc_run`
of BayesianWorkflowCmdStanPlutoSupport, with the same arguments where possible and
the same result.

* `generate(rng)` returns `(truth, data)`: the true values of the test quantities (a
  NamedTuple) and a simulated dataset, as for `sbc_run`.
* `model(data)` returns the Turing model for a dataset. It takes the place of
  `sbc_run`'s `StanModel`.
* Each dataset is fit with `turing_sample(model(data); ndraws, nchains, rng, kwargs...)`
  (`ndraws` per chain, Stan's `num_samples`); `kwargs` are passed on (`init`,
  `sampler`). `derived(post)` may add columns to the draws, e.g. transformed parameters.
* `fit`, if given, replaces NUTS (`sbc_run`'s `sampler`): `fit(m, rng)` returns a
  DataFrame of draws, e.g. of an ADVI approximation; there are then no divergences and
  `max_rhat` is `NaN`.
* The draws are thinned to `M` equally spaced draws, and the rank of each true value among
  them, in `0:M`, is `sbc_rank(truth, draws)`.

The `S` datasets are drawn one after another from `Xoshiro(seed)`; dataset `s` is fit with
`Xoshiro(seed + s)` and ranked with `Xoshiro(seed + 100_000 + s)`, as in `sbc_run`. A fit that
throws an error is left out.

Returns a DataFrame with one row per simulation and variable: `sim`, `variable`, `rank`,
`truth`, `mean` and `sd` (of all draws), `divergent` (the number of divergent transitions
of the fit) and `max_rhat` (the largest R̂ over `vars`).
"""
function turing_sbc_run(model, generate, S::Integer; vars, M::Integer = 100,
        ndraws::Integer = 1000, nchains::Integer = 4, seed::Integer = 1,
        derived = identity, fit = nothing, kwargs...)
    rng = Xoshiro(seed)
    sims = [generate(rng) for _ in 1:S]
    rows = map(1:S) do s
        truth, data = sims[s]
        m = model(data)
        frng = Xoshiro(seed + s)
        # without the log messages of every fit: the divergences are in the table
        res = try Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
            if isnothing(fit)
                chn = turing_sample(m; ndraws, nchains, rng = frng, kwargs...)
                (post = derived(posterior_df(chn)), div = divergences(chn), nch = nchains)
            else
                (post = derived(fit(m, frng)), div = 0, nch = 0)
            end
            end
        catch err
            err isa InterruptException && rethrow()
            nothing
        end
        isnothing(res) && return NamedTuple[]
        (; post, div, nch) = res
        n = nrow(post)
        keep = round.(Int, range(1, n; length = min(M, n)))
        mr = nch > 1 ? maximum(v -> rhat(reshape(Float64.(post[!, string(v)]), :, nch)), vars) : NaN
        rrng = Xoshiro(seed + 100_000 + s)
        map(vars) do v
            x = post[!, string(v)]
            tv = truth[Symbol(v)]
            (sim = s, variable = string(v), rank = sbc_rank(tv, x[keep]; rng = rrng),
             truth = tv, mean = mean(x), sd = std(x), divergent = div, max_rhat = mr)
        end
    end
    DataFrame(reduce(vcat, rows; init = NamedTuple[]))
end
