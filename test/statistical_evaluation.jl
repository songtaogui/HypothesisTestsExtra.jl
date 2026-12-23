using HypothesisTestsExtra, Random, Statistics, Printf

const HTE = HypothesisTestsExtra

function report_rate(label, count, simulations, target; tolerance=0.015)
    rate = count / simulations
    lower, upper = HTE._clopper_pearson(count, simulations, 0.95)
    @printf("| %s | %.4f | %.4f | [%.4f, %.4f] |\n", label, target, rate, lower, upper)
    @assert abs(rate - target) < tolerance
end

function population_midrank_correlation(probabilities)
    row_probs = vec(sum(probabilities; dims=2))
    col_probs = vec(sum(probabilities; dims=1))
    row_scores = cumsum(row_probs) .- row_probs ./ 2
    col_scores = cumsum(col_probs) .- col_probs ./ 2
    row_scores .-= sum(row_probs .* row_scores)
    col_scores .-= sum(col_probs .* col_scores)
    return sum(probabilities .* (row_scores * col_scores')) /
        sqrt(sum(row_probs .* row_scores.^2) * sum(col_probs .* col_scores.^2))
end

function evaluate_statistics(; simulations=10_000)
    rng = Xoshiro(20261223)
    correlation_covered = 0
    midrank_covered = 0
    slope_covered = 0
    ca_rejections = 0
    lbl_rejections = 0
    jt_rejections = 0
    welch_rejections = 0
    population = HTE.Multinomial(500, [0.45,0.05,0.05,0.45])
    midrank_probabilities = [40. 10 5;8 30 12;4 7 24]
    midrank_probabilities ./= sum(midrank_probabilities)
    midrank_population = HTE.Multinomial(1000,vec(midrank_probabilities))
    true_midrank = population_midrank_correlation(midrank_probabilities)
    slope_totals = [9800,100,100]
    slope_populations = HTE.Binomial.(slope_totals,[0.05,0.5,0.95])
    null_totals = [100,120,80]
    null_populations = HTE.Binomial.(null_totals,0.3)
    independent_table = HTE.Multinomial(500,[0.25,0.25,0.25,0.25])
    for iteration in 1:simulations
        interval = confint(LinearByLinearTest(reshape(rand(rng,population),2,2)))
        correlation_covered += interval[1] <= 0.8 <= interval[2]
        interval = confint(LinearByLinearTest(reshape(rand(rng,midrank_population),3,3);row_scores=:midrank,col_scores=:midrank))
        midrank_covered += interval[1] <= true_midrank <= interval[2]
        interval = confint(CochranArmitageTest([rand(rng,distribution) for distribution in slope_populations],slope_totals))
        slope_covered += interval[1] <= 0.45 <= interval[2]
        ca_rejections += pvalue(CochranArmitageTest([rand(rng,distribution) for distribution in null_populations],null_totals)) < 0.05
        lbl_rejections += pvalue(LinearByLinearTest(reshape(rand(rng,independent_table),2,2))) < 0.05
        jt_rejections += pvalue(JonckheereTerpstraTest([Float64.(rand(rng,HTE.Bernoulli(0.4),30)) for group in 1:3])) < 0.05
        welch_rejections += pvalue(WelchANOVATest(randn(rng,15),2randn(rng,25),3randn(rng,35))) < 0.05
    end
    println("Julia ", VERSION, "; simulations per scenario = ",simulations,"; RNG = Xoshiro(20261223)")
    println("| Scenario | Nominal | Observed | 95% Monte Carlo interval |")
    println("| --- | ---: | ---: | --- |")
    report_rate("LBL fixed-score CI coverage",correlation_covered,simulations,0.95)
    report_rate("LBL estimated-midrank CI coverage",midrank_covered,simulations,0.95)
    report_rate("CA slope CI coverage",slope_covered,simulations,0.95)
    report_rate("CA null rejection rate",ca_rejections,simulations,0.05)
    report_rate("LBL null rejection rate",lbl_rejections,simulations,0.05)
    report_rate("JT tied-response null rejection rate",jt_rejections,simulations,0.05)
    report_rate("Welch heteroscedastic null rejection rate",welch_rejections,simulations,0.05)
    observed = [4 0 0;0 2 2]
    summary = mc_result(FisherExactTestRxC(observed);n_sim=200_000,rng=Xoshiro(20261223))
    @printf("Fisher audit example: exact=%.9f, MC=%.9f, CI=%s\n",2/70,pvalue(summary),string(confint(summary)))
    @assert abs(pvalue(summary) - 2/70) < 0.004
end

evaluate_statistics()
