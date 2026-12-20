# Diagnostics of Turing chains: the counterparts of the CmdStan and DynamicHMC
# methods declared in BayesianWorkflow.jl.

"""
    divergent_draws(chn::Chains) -> Vector{Bool}

Whether each draw ended with a divergent transition, chains stacked as in
`posterior_df(chn)`.
"""
divergent_draws(chn::Chains) = vec(chn[:numerical_error].data) .== 1

"""
    divergences(chn::Chains) -> Int

The number of divergent transitions of all chains.
"""
divergences(chn::Chains) = count(divergent_draws(chn))

"""
    treedepth_hits(chn::Chains; max_depth = 10) -> Int

The number of transitions that reached the maximum tree depth (10, the default
of Turing's NUTS, as Stan's).
"""
treedepth_hits(chn::Chains; max_depth::Integer = 10) =
    count(>=(max_depth), chn[:tree_depth].data)

"""
    diagnostics(chn::Chains, vars) -> DataFrame

Convergence summary of the parameter elements `vars` (names as the columns of
`posterior_df(chn)`): mean, sd, 5% and 95% quantiles, R-hat, bulk and tail ESS,
and the numbers of divergent transitions and of transitions that hit the maximum
tree depth, as `diagnostics(fit, vars)` in the CmdStan notebooks.
"""
diagnostics(chn::Chains, vars) =
    diagnostics(posterior_df(chn), vars; nchains = size(chn, 3),
        divergent = divergences(chn), treedepth_hits = treedepth_hits(chn))

"""
    diagnostics(post::DataFrame, vars; nchains = 4, divergent = missing, treedepth_hits = missing)

The same summary from a table of draws with the `nchains` chains stacked, e.g.
after adding transformed parameters to it.
"""
diagnostics(post::DataFrame, vars; nchains::Integer = 4, divergent = missing, treedepth_hits = missing) =
    DataFrame(map(vars) do v
        x = reshape(Float64.(post[!, string(v)]), :, nchains)
        (variable = string(v), mean = mean(x), sd = std(vec(x)), q5 = quantile(vec(x), 0.05),
         q95 = quantile(vec(x), 0.95), rhat = rhat(x), ess_bulk = ess_bulk(x), ess_tail = ess_tail(x),
         divergent, treedepth_hits)
    end)

"""
    draws_nt(chn::Chains) -> Vector{NamedTuple}
    draws_nt(post::DataFrame, vars = names(post))

The draws as NamedTuples of the parameters, chains stacked as in `posterior_df(chn)`:
the columns `"b.1"`, `"b.2"`, … become a vector `b`, the columns `"S.1.1"`, `"S.2.1"`, …
a matrix `S` (elements without a column are 0, such as the upper triangle of the
Cholesky factor of `LKJCholesky`). For functions that compute generated quantities
from one draw.
"""
draws_nt(chn::Chains) = draws_nt(posterior_df(chn))
function draws_nt(post::DataFrame, vars = names(post))
    index = Dict{String, Vector{Pair{Tuple, Vector{Float64}}}}()
    order = String[]
    for c in string.(vars)
        base, idx... = split(c, ".")
        haskey(index, base) || (index[base] = []; push!(order, base))
        push!(index[base], Tuple(parse.(Int, idx)) => post[!, c])
    end
    cols = map(order) do base
        elements = index[base]
        isempty(first(elements[1])) && return last(elements[1])
        dims = Tuple(maximum(e -> first(e)[k], elements) for k in eachindex(first(elements[1])))
        map(1:nrow(post)) do s
            A = zeros(dims)
            for (i, v) in elements
                A[i...] = v[s]
            end
            A
        end
    end
    ks = Tuple(Symbol.(order))
    [NamedTuple{ks}(Tuple(c[s] for c in cols)) for s in 1:nrow(post)]
end
