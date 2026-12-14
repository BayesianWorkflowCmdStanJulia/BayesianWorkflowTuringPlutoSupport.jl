@testset "lppd" begin
    df = DataFrame(:mu => [0.0, 1.0])
    @test lppd(df, (r, x) -> Normal(r.mu + x, 1.0), 0:3, 3:-1:0) ≈
        [-3.5331959794720684, -1.1380087295845114, -1.9106724357818656, -6.082335295491998]
end

@testset "sample rows of a DataFrame" begin
    df = DataFrame(a = 1:10, b = 11:20)
    s = sample(df, 25)
    @test s isa DataFrame
    @test nrow(s) == 25
    @test all(s.b .== s.a .+ 10)          # rows stay intact
    s = sample(Random.Xoshiro(1), df, 10; replace=false, ordered=true)
    @test s.a == 1:10
    @test sample(Random.Xoshiro(2), df, 5) == sample(Random.Xoshiro(2), df, 5)
end

@testset "logistic and summary_value" begin
    @test logistic(0.0) == 0.5
    ms = DataFrame(parameters = ["a", "b"], mean = [1.0, 2.0], std = [0.1, 0.2])
    @test summary_value(ms, :b, :mean) == 2.0
    @test summary_value(ms, "a", "std") == 0.1
    fs = DataFrame(name = ["a", "b[1]"], Mean = [1.0, 3.0])
    @test summary_value(fs, "b[1]", :Mean) == 3.0
    @test_throws ArgumentError summary_value(ms, :c, :mean)
end

@testset "psisloo and waic" begin
    # Normal model with known sd: compare with exact leave-one-out
    rng = Random.Xoshiro(7)
    y = randn(rng, 20)
    n = length(y)
    mu = mean(y) .+ randn(rng, 4000) ./ sqrt(n)
    ll = [logpdf(Normal(m, 1), yi) for m in mu, yi in y]
    exact = [logpdf(Normal((sum(y) - yi) / (n - 1), sqrt(1 + 1 / (n - 1))), yi) for yi in y]

    loo, loos, ks = psisloo(ll)
    @test loos ≈ exact atol = 0.03
    @test loo ≈ sum(loos)
    @test length(ks) == n
    @test psisloo(collect(ll')')[2] ≈ loos     # also accepts an adjoint

    w, ks2 = psis_weights(ll)
    @test vec(sum(w; dims = 1)) ≈ ones(n)
    @test ks2 ≈ ks
    yrep = mu .+ randn(rng, length(mu), n)
    exact_pit = [cdf(Normal((sum(y) - yi) / (n - 1), sqrt(1 + 1 / (n - 1))), yi) for yi in y]
    @test loo_pit(yrep, y, ll) ≈ exact_pit atol = 0.04

    # reweighting a normal(0, 1) sample to normal(0.3, 1)
    θ = randn(rng, 4000)
    iw, k = importance_weights(logpdf.(Normal(0.3, 1), θ) .- logpdf.(Normal(), θ))
    @test sum(iw) ≈ 1
    @test sum(iw .* θ) ≈ 0.3 atol = 0.06
    @test k < 0.7

    w = waic(ll)
    @test w.WAIC ≈ -2loo atol = 0.1
    @test w.WAIC ≈ -2 * (w.lppd - w.penalty)
    @test sum(waic(ll; pointwise = true).WAIC) ≈ w.WAIC

    @test var2([1, 2, 3]) ≈ 2 / 3
    @test pk_qualify([0.1, 0.5, 0.6, 0.7, 0.9, 1.0, 1.1, Inf, NaN]) ==
        (good = 2, ok = 2, bad = 2, very_bad = 3)
end

@testset "compare_models" begin
    Random.seed!(1)
    y = randn(30)
    # Log likelihoods of two models for the same observations: a good and a poor one
    good = [logpdf(Normal(0.0 + 0.05randn(), 1.0), yi) for _ in 1:500, yi in y]
    poor = [logpdf(Normal(2.0 + 0.05randn(), 1.0), yi) for _ in 1:500, yi in y]
    for criterion in (:WAIC, :PSIS)
        c = compare_models("poor" => poor, "good" => good; criterion)
        @test c.model == ["good", "poor"]
        @test names(c) == ["model", string(criterion), "SE", "d$(criterion)", "dSE", "p$(criterion)", "weight"]
        @test ismissing(c.dSE[1]) && c.dSE[2] > 0
        @test c[1, "d$(criterion)"] == 0
        @test c.weight[1] > 0.99
    end
    c = compare_models("good" => good; digits = nothing)
    @test c.WAIC[1] ≈ waic(good).WAIC
    @test loglik(good) === good
    @test_throws ArgumentError compare_models("good" => good; criterion = :LOO)
end

@testset "pit_ecdf_band" begin
    z, lo, hi = pit_ecdf_band(50; K = 40)
    @test length(z) == length(lo) == length(hi) == 40
    @test all(lo .<= z .<= hi)
    # about 95% of uniform samples stay inside the whole band
    rng = Random.Xoshiro(3)
    inside = map(1:500) do _
        u = rand(rng, 50)
        F = [mean(u .<= zi) for zi in z]
        all(lo .<= F .<= hi)
    end
    @test 0.9 < mean(inside) <= 1
end

@testset "loo_compare and stacking_weights" begin
    rng = Random.Xoshiro(9)
    a = -1 .+ 0.1 .* randn(rng, 200)
    b = a .- 0.05 .+ 0.1 .* randn(rng, 200)
    c = loo_compare(["a" => a, "b" => b])
    @test c.elpd_diff[1] == 0 && c.se_diff[1] == 0 && ismissing(c.p_better[1])
    @test c.elpd_diff[2] ≈ sum(b .- a)
    @test c.se_diff[2] ≈ sqrt(200 * var(b .- a))
    @test c.p_better[2] < 0.01
    @test loo_compare(["a" => a, "b" => b]; reference = "b").elpd_diff[1] ≈ sum(a .- b)
    # identical models share the weight; a dominated model gets none
    @test stacking_weights(hcat(a, a)) ≈ [0.5, 0.5]
    @test stacking_weights(hcat(a, a .- 5))[1] > 0.999
    # each model better on its own half: weight near 1/2 each
    x = vcat(fill(0.0, 100), fill(-3.0, 100)); y = reverse(x)
    @test stacking_weights(hcat(x, y)) ≈ [0.5, 0.5] atol = 0.01
end
