# A test model, the same as the Stan program of "Same posterior as Stan" below
@model function test_model(y)
    mu ~ Normal(0, 5)
    sigma ~ Exponential(1)
    b ~ filldist(Normal(0, 1), 2)
    for i in eachindex(y)
        y[i] ~ Normal(mu, sigma)
    end
end

@testset "Turing.jl helpers" begin
    Random.seed!(1)
    y = randn(50) .+ 3
    m = test_model(y)
    chn = turing_sample(m; ndraws = 500, nchains = 2, rng = Xoshiro(1))

    post = posterior_df(chn)
    @test names(post) == ["mu", "sigma", "b.1", "b.2"]
    @test nrow(post) == 1000
    @test mean(post.mu) ≈ 3 atol = 0.5
    @test all(post.sigma .> 0)
    # chains stacked, in order
    @test post.mu[501:1000] == vec(chn[:mu].data[:, 2])

    # elapsed time, kept with the draws
    @test turing_elapsed(chn) > 0
    @test turing_elapsed(post) == turing_elapsed(chn)
    @test turing_elapsed(post[:, ["mu", "sigma"]]) == turing_elapsed(chn)
    @test ismissing(turing_elapsed(DataFrame(mu = [1.0])))

    s = turing_summary(chn)
    @test s.parameters == names(post)
    @test all(s.rhat .< 1.05)
    ss = sampler_summary(chn)
    @test nrow(ss) == 2 && all(0 .< ss.acceptance_rate .<= 1)
    @test size(draws_array(chn)) == (500, 2, 4)

    # divergences, and the convergence summary of the CmdStan notebooks
    @test divergences(chn) == count(divergent_draws(chn)) == sum(ss.divergences)
    @test length(divergent_draws(chn)) == 1000
    @test treedepth_hits(chn) == 0 && treedepth_hits(chn; max_depth = 1) == 1000
    d = diagnostics(chn, ["mu", "b.2"])
    @test d.mean == [mean(post.mu), mean(post[!, "b.2"])] && all(d.rhat .< 1.05)
    @test d.divergent[1] == divergences(chn)
    @test diagnostics(post, [:mu]; nchains = 2).ess_bulk == d.ess_bulk[1:1]

    # the draws as NamedTuples, with vectors and matrices for the elements
    θs = draws_nt(chn)
    @test length(θs) == 1000 && θs[7] == (mu = post.mu[7], sigma = post.sigma[7], b = [post[7, "b.1"], post[7, "b.2"]])
    L2 = draws_nt(DataFrame("L.1.1" => [1.0, 1.0], "L.2.1" => [0.3, 0.4], "L.2.2" => [0.9, 0.8]))
    @test L2[2].L == [1.0 0.0; 0.4 0.8]

    # starting values: one for all chains, one per chain, Stan's uniform ones
    θ0 = (mu = 3.0, sigma = 1.0, b = [0.0, 0.0])
    for init in (θ0, [θ0, merge(θ0, (mu = 2.0,))], InitFromUniform(-0.1, 0.1))
        c = turing_sample(m; ndraws = 100, nchains = 2, rng = Xoshiro(2), init)
        @test mean(posterior_df(c).mu) ≈ 3 atol = 0.5
    end

    # simulation-based calibration checking
    gen(rng) = (mu = 5randn(rng); (truth = (; mu), data = mu .+ randn(rng, 10)))
    @model function sbc_model(y)
        mu ~ Normal(0, 5)
        for i in eachindex(y)
            y[i] ~ Normal(mu, 1)
        end
    end
    sbc = turing_sbc_run(sbc_model, gen, 5; vars = [:mu], ndraws = 200, nchains = 2)
    @test nrow(sbc) == 5 && all(0 .<= sbc.rank .<= 100) && cor(sbc.truth, sbc.mean) > 0.9

    # draws of one parameter element, iterations × chains, for the diagnostics
    dm = draws_matrix(chn, "b.2")
    @test size(dm) == (500, 2) && dm[:, 1] == post[1:500, "b.2"]
    @test draws_matrix(chn, "b[2]") == dm
    @test draws_matrix(post, "b.2"; nchains = 2) == dm
    @test_throws ArgumentError draws_matrix(chn, "nothere")
    @test rhat(draws_matrix(chn, :mu)) < 1.05
    @test ess_bulk(draws_matrix(chn, :mu)) > 100

    # Stan-style names, matrices column-major as in CmdStan
    sn = BayesianWorkflowTuringPlutoSupport.stan_name
    @test sn(Symbol("b[2]")) == "b.2"
    @test sn("S[1, 2]") == "S.1.2"
    @test sn(:sigma) == "sigma"
    @test sn("L.L[2, 1]") == "L.2.1"

    @testset "init" begin
        ci = turing_sample(m; ndraws = 50, nchains = 2, rng = Xoshiro(3),
            init = (mu = 3.0, sigma = 1.0, b = [0.0, 0.0]))
        @test size(ci, 3) == 2
    end

    @testset "the last warmup transition is not kept" begin
        run(; kw...) = posterior_df(turing_sample(m; nchains = 1, rng = Xoshiro(4), sampler = NUTS(100, 0.8), kw...))
        @test run(ndraws = 50).mu == run(ndraws = 51, discard_initial = 100).mu[2:51]
        @test run(ndraws = 150, discard_adapt = false).mu[102:150] == run(ndraws = 50).mu[1:49]
    end

    @testset "pointwise_loglik" begin
        ll = pointwise_loglik(m, chn)
        @test size(ll) == (1000, 50)
        @test ll[:, 7] ≈ logpdf.(Normal.(post.mu, post.sigma), y[7])
        @test isfinite(first(psisloo(ll)))
    end

    @testset "turing_summary of a DataFrame" begin
        ps = copy(post)
        @test Matrix(turing_summary(ps; nchains = 2)[:, 2:end]) ≈ Matrix(s[:, 2:end])
        ps.two_mu = 2 .* ps.mu
        @test turing_summary(ps; nchains = 2).mean[5] ≈ 2 * s.mean[1]
    end

    @testset "ReverseDiff" begin
        yr = [1.2, 0.3, -0.4, 2.1, 0.9]
        @model function mr(y)
            mu ~ Normal(0, 2)
            sigma ~ Exponential(1)
            for i in eachindex(y)
                y[i] ~ Normal(mu, sigma)
            end
        end
        rf = turing_summary(turing_sample(mr(yr); rng = Xoshiro(3)))
        rr = turing_summary(turing_sample(mr(yr); rng = Xoshiro(3),
            sampler = NUTS(; adtype = AutoReverseDiff(; compile = true))))
        @test rr.mean ≈ rf.mean rtol = 0.1
    end

    @testset "ordered" begin
        @model function mo()
            c ~ ordered(MvNormal(zeros(3), 2.0 * I))
        end
        co = turing_sample(mo(); ndraws = 200, nchains = 1, rng = Xoshiro(2))
        po = posterior_df(co)
        @test names(po) == ["c.1", "c.2", "c.3"]
        @test all(po[!, "c.1"] .< po[!, "c.2"] .< po[!, "c.3"])
    end

    @testset "compare_posteriors" begin
        p1 = DataFrame("a.1" => [1.0, 2.0, 3.0], "a.2" => [0.0, 0.0, 3.0], "b" => [1.0, 1.0, 4.0])
        p2 = DataFrame("a.1" => [2.0, 3.0, 4.0], "b" => [1.0, 2.0, 3.0])
        c = compare_posteriors(p1, p2; labels = ("turing", "stan"))
        @test c.parameters == ["a.1", "b"]
        @test c.z ≈ [-1.0, 0.0]
        @test "mean_turing" in names(c)
        @test compare_posteriors(p1, p2, [:a]; labels = ("turing", "stan")).parameters == ["a.1"]
    end

    @testset "turing_quap" begin
        # Globe tossing (Statistical Rethinking, chapter 2): mode 6/9, sd 0.157 as in the book
        @model function globe(k)
            p ~ Uniform(0, 1)
            k ~ Binomial(9, p)
        end
        q = turing_quap(globe(6))
        @test q.converged
        @test q.mode[1] ≈ 2 / 3 atol = 1e-4
        @test sqrt(q.vcov[1, 1]) ≈ 0.157 atol = 0.001
        @test distr(q) isa Normal
        @test size(posterior_df(q; draws = 10)) == (10, 1)

        # A regression of the Kilpisjärvi summer temperatures on the year, with flat
        # priors: the mode of a and b is the least squares fit, and sigma the maximum
        # likelihood estimate
        kilpis = CSV.read(bw_datadir("kilpisjarvi", "kilpisjarvi-summer-temp.csv"), DataFrame;
            delim = ';')
        xh, yh = kilpis.year .- 1980.0, Float64.(kilpis[!, "temp.summer"])
        X = [ones(length(xh)) xh]
        β = X \ yh
        σ_ml = sqrt(sum(abs2, yh .- X * β) / length(yh))
        @model function m_kilpis(x, y)
            a ~ Flat()
            b ~ Flat()
            sigma ~ FlatPos(0.0)
            for i in eachindex(y)
                y[i] ~ Normal(a + b * x[i], sigma)
            end
        end
        q = turing_quap(m_kilpis(xh, yh); init = (a = 9.0, b = 0.0, sigma = 1.0))
        @test q.converged
        @test q.names == ["a", "b", "sigma"]
        @test q.mode ≈ [β; σ_ml] rtol = 1e-3
        @test distr(q) isa MvNormal
        @test quap_summary(q).parameters == ["a", "b", "sigma"]
        @test occursin("Quadratic approximation", sprint(show, MIME"text/plain"(), q))

        # pointwise log likelihood of quap draws, with a vector parameter
        yq = [0.1, 0.5, 2.1, 1.9]; gq = [1, 1, 2, 2]
        @model function mq(y, g)
            a ~ filldist(Normal(0, 5), 2)
            sigma ~ Exponential(1)
            for i in eachindex(y)
                y[i] ~ Normal(a[g[i]], sigma)
            end
        end
        qq = turing_quap(mq(yq, gq))
        @test qq.names == ["a.1", "a.2", "sigma"]
        # an empty vector parameter (no slopes) has no names, and the names stay Strings
        @model function m0(y)
            a ~ Normal(0, 5)
            b ~ filldist(Normal(0, 1), 0)
            y ~ Normal(a, 1)
        end
        q0 = turing_quap(m0(0.5))
        @test q0.names == ["a"] && q0.names isa Vector{String}
        @test q0.mode[1] ≈ 0.5 / (1 + 1 / 25) atol = 1e-4
        llq = pointwise_loglik(mq(yq, gq), qq; draws = 100, rng = Xoshiro(3))
        pq = posterior_df(qq; draws = 100, rng = Xoshiro(3))
        @test size(llq) == (100, 4)
        @test llq[7, 3] ≈ logpdf(Normal(pq[7, "a.2"], pq[7, "sigma"]), yq[3])
    end

    @testset "Regression" begin
        Random.seed!(5)
        x1, x2 = randn(200), randn(200)
        yreg = 0.3 .+ 0.8 .* x1 .- 0.5 .* x2 .+ 0.4 .* randn(200)
        mreg = Regression(yreg, (b1 = x1, b2 = x2), 1.0, 1.0)
        creg = turing_sample(mreg; ndraws = 500, rng = Xoshiro(5))
        preg = posterior_df(creg)
        @test names(preg) == ["a", "b1", "b2", "sigma"]
        @test turing_summary(creg).mean ≈ [0.3, 0.8, -0.5, 0.4] atol = 0.1
        qreg = turing_quap(mreg)
        @test qreg.names == ["a", "b1", "b2", "sigma"]
        @test qreg.mode ≈ [0.3, 0.8, -0.5, 0.4] atol = 0.1
        @test size(pointwise_loglik(mreg, creg)) == (2000, 200)
        @test size(pointwise_loglik(mreg, qreg; draws = 50)) == (50, 200)
        # The log density by hand
        θ = (a = 0.1, b = [0.2, 0.3], sigma = 0.5)
        lp = logpdf(Normal(0, 1), 0.1) + logpdf(Normal(0, 1), 0.2) + logpdf(Normal(0, 1), 0.3) +
            logpdf(Exponential(1), 0.5) + sum(logpdf.(Normal.(0.1 .+ 0.2 .* x1 .+ 0.3 .* x2, 0.5), yreg))
        @test logjoint(turing_model(mreg), θ) ≈ lp
        # No outcome: the priors
        pr = posterior_df(turing_sample(Regression(Float64[], (b = x1,), 0.2, 0.5); ndraws = 500,
            rng = Xoshiro(1)))
        @test std(pr.a) ≈ 0.2 rtol = 0.2
    end

    if haskey(ENV, "CMDSTAN")
        @testset "Same posterior as Stan" begin
            stan_model = "
            data { int N; vector[N] y; }
            parameters { real mu; real<lower=0> sigma; vector[2] b; }
            model { mu ~ normal(0, 5); sigma ~ exponential(1); b ~ normal(0, 1);
                    y ~ normal(mu, sigma); }"
            post2 = posterior_df(turing_sample(m; rng = Xoshiro(2)))
            res = compare_with_stan("m.test", stan_model, (N = 50, y = y), post2; seed = 1)
            @test res.comparison.model == fill("m.test", 4)
            @test all(abs.(res.comparison.z) .< 0.15)
            @test res.timing.model == "m.test"
            @test res.model isa StanModel
            @test res.timing.turing_s == turing_elapsed(post2)
            @test isempty(res.dropped_chains)
            @test "mean_turing" in names(res.comparison) && "mean_stan" in names(res.comparison)
            @test res.timing.stan_s > 0 && res.timing.stan_chains_s > 0 && res.timing.stan_compile_s >= 0
        end
    end
end
