const HTE = HypothesisTestsExtra

function enumerate_margin_tables(row_totals, col_totals)
    rows, cols = length(row_totals), length(col_totals)
    row_left, col_left = copy(row_totals), copy(col_totals)
    table = zeros(Int, rows, cols)
    tables = Matrix{Int}[]
    function visit(row_index, col_index)
        if row_index == rows
            if sum(col_left) == row_left[row_index]
                table[row_index, :] .= col_left
                push!(tables, copy(table))
            end
            return
        end
        possible = col_index == cols ? (row_left[row_index]:row_left[row_index]) :
            (0:min(row_left[row_index], col_left[col_index]))
        for count in possible
            count <= col_left[col_index] || continue
            table[row_index, col_index] = count
            row_left[row_index] -= count
            col_left[col_index] -= count
            if col_index == cols
                visit(row_index + 1, 1)
            else
                visit(row_index, col_index + 1)
            end
            row_left[row_index] += count
            col_left[col_index] += count
        end
    end
    visit(1, 1)
    weights = [1 // prod(factorial(big(count)) for count in table) for table in tables]
    return tables, Float64.(weights ./ sum(weights))
end

function probability_correlation(probabilities, row_method, col_method)
    probabilities = probabilities ./ sum(probabilities)
    row_probs, col_probs = vec(sum(probabilities; dims=2)), vec(sum(probabilities; dims=1))
    row_scores = row_method == :midrank ? cumsum(row_probs) .- row_probs ./ 2 : collect(1.0:length(row_probs))
    col_scores = col_method == :midrank ? cumsum(col_probs) .- col_probs ./ 2 : collect(1.0:length(col_probs))
    row_scores .-= sum(row_probs .* row_scores)
    col_scores .-= sum(col_probs .* col_scores)
    covariance = sum(probabilities .* (row_scores * col_scores'))
    return covariance / sqrt(sum(row_probs .* row_scores.^2) * sum(col_probs .* col_scores.^2))
end

@testset "Statistical regressions: conditional Fisher" begin
    for (row_totals, col_totals) in (([4,4],[4,2,2]), ([2,2,2],[2,2,2]))
        tables, probabilities = enumerate_margin_tables(row_totals, col_totals)
        lookup = Dict(Tuple(vec(table)) => index for (index, table) in enumerate(tables))
        observed_counts = zeros(Int, length(tables))
        sampled = similar(first(tables))
        remaining_cols = copy(col_totals)
        rng = Xoshiro(20261223)
        simulations = 40_000
        valid_margins = true
        for iteration in 1:simulations
            HTE._rand_fixed_margins!(rng, sampled, row_totals, col_totals, remaining_cols)
            valid_margins &= vec(sum(sampled; dims=1)) == col_totals
            valid_margins &= vec(sum(sampled; dims=2)) == row_totals
            observed_counts[lookup[Tuple(vec(sampled))]] += 1
        end
        @test valid_margins
        for index in eachindex(tables)
            tolerance = 6sqrt(probabilities[index] * (1 - probabilities[index]) / simulations) + 1 / simulations
            @test abs(observed_counts[index] / simulations - probabilities[index]) < tolerance
        end
    end
    observed = [4 0 0; 0 2 2]
    result = mc_result(FisherExactTestRxC(observed); n_sim=100_000, rng=Xoshiro(12345))
    @test pvalue(result) ≈ 2 / 70 atol=0.004
    @test pvalue(result) == (result.n_extreme + 1) / (result.n_sim + 1)
    @test confint(result)[1] <= result.n_extreme / result.n_sim <= confint(result)[2]
    @test mc_result(FisherExactTestRxC(observed); n_sim=1000, rng=Xoshiro(42)).n_extreme ==
          mc_result(FisherExactTestRxC(observed); n_sim=1000, rng=Xoshiro(42)).n_extreme
    @test observed == [4 0 0; 0 2 2]
    @test HTE._clopper_pearson(0,100,0.95)[2] ≈ 1 - 0.025^(1/100)
    @test HTE._clopper_pearson(100,100,0.95)[1] ≈ 0.025^(1/100)
    for tail in (:both, :left, :right)
        @test pvalue(FisherExactTestRxC([10 5;2 15]); tail=tail) == pvalue(FisherExactTest(10,5,2,15); tail=tail)
    end
    @test_throws ArgumentError pvalue(FisherExactTestRxC(observed); tail=:left)
    @test_throws ArgumentError mc_result(FisherExactTestRxC(observed); n_sim=0)
    @test_throws ArgumentError confint(result; level=NaN)
    @test_throws ArgumentError FisherExactTestRxC([0 0;1 2])
    @test_throws ArgumentError FisherExactTestRxC([1 -1;2 3])
    @test_throws ArgumentError FisherExactTestRxC(fill(typemax(Int), 2, 2))
    rng = Xoshiro(55)
    reference_rng = copy(rng)
    @test occursin("mc_result", sprint(show, FisherExactTestRxC(observed)))
    @test rand(rng) == rand(reference_rng)
end

@testset "Statistical regressions: trends and numerical safety" begin
    trend = CochranArmitageTest([2,10,18],[20,20,20])
    @test trend.Z^2 ≈ 25.6
    @test pvalue(trend) ≈ 4.200393976022e-7 rtol=1e-12
    @test trend.slope ≈ 0.4
    @test trend.se_slope^2 ≈ 0.18 / 76
    @test pvalue(CochranArmitageTest([18,10,2],[20,20,20]); tail=:left) ≈ pvalue(trend; tail=:right)
    for (success, total) in (([-1,5],[10,10]), ([11,5],[10,10]), ([1,2],[0,5]), ([0,0],[10,10]), ([10,10],[10,10]), ([1],[10]), ([1,2],[10]))
        @test_throws ArgumentError CochranArmitageTest(success,total)
    end
    @test_throws ArgumentError CochranArmitageTest([1,2],[10,10]; scores=[1])
    @test_throws ArgumentError CochranArmitageTest([1,2],[10,10]; scores=[1,1])
    @test_throws ArgumentError CochranArmitageTest([1,2],[10,10]; scores=[1,Inf])
    @test_throws ArgumentError confint(CochranArmitageTest([0,1],[1,1]))
    @test occursin("unavailable", sprint(show, CochranArmitageTest([0,1],[1,1])))
    groups = [vcat(zeros(520),ones(480)), vcat(zeros(500),ones(500)), vcat(zeros(477),ones(523))]
    result = JonckheereTerpstraTest(groups)
    conditional_variance = 1000.0^2 * 1503 * 1497 / 2999 * (2/3)
    @test result.Z ≈ 43000 / sqrt(conditional_variance)
    @test pvalue(result) ≈ 0.05451751364830349 rtol=1e-12
    permutation_statistics = Float64[]
    values = [0.,0.,1.,1.,2.,2.]
    function visit_permutations(position)
        if position > length(values)
            push!(permutation_statistics, JonckheereTerpstraTest([values[1:2],values[3:4],values[5:6]]).J)
            return
        end
        for index in position:length(values)
            values[position], values[index] = values[index], values[position]
            visit_permutations(position + 1)
            values[position], values[index] = values[index], values[position]
        end
    end
    visit_permutations(1)
    expectation, variance = HTE._jt_moments([2,2,2],[2,2,2])
    @test expectation ≈ mean(permutation_statistics)
    @test variance ≈ var(permutation_statistics; corrected=false)
    @test_throws ArgumentError JonckheereTerpstraTest([[1.],[2.]])
    @test_throws ArgumentError JonckheereTerpstraTest([[1.,1.],[1.]])
    @test_throws ArgumentError JonckheereTerpstraTest([[1.,NaN],[2.]])
    @test_throws ArgumentError WelchANOVATest([1.,1.],[2.,3.])
    @test_throws ArgumentError WelchANOVATest([1.],[2.,3.])
end

@testset "Statistical regressions: correlation delta method" begin
    table = [40 10 5;8 30 12;4 7 24]
    probabilities = table ./ sum(table)
    for row_method in (:equidistant,:midrank), col_method in (:equidistant,:midrank)
        result = LinearByLinearTest(table; row_scores=row_method, col_scores=col_method)
        gradient = similar(probabilities)
        for cell in eachindex(probabilities)
            upper, lower = copy(probabilities), copy(probabilities)
            upper[cell] += 1e-6
            lower[cell] -= 1e-6
            gradient[cell] = (probability_correlation(upper,row_method,col_method) -
                probability_correlation(lower,row_method,col_method)) / 2e-6
        end
        reference_variance = sum(probabilities .* gradient.^2) / (sum(table) - 1)
        @test result.se_r^2 ≈ reference_variance rtol=1e-7
        @test result.r ≈ probability_correlation(probabilities,row_method,col_method)
    end
    result = LinearByLinearTest([225 25;25 225])
    @test result.r ≈ 0.8
    @test result.se_r^2 ≈ (1 - 0.8^2) / 499
    @test_throws ArgumentError confint(LinearByLinearTest([10 0;0 10]))
    @test_throws ArgumentError confint(LinearByLinearTest([2 0 0;0 3 0;0 0 5]))
    @test occursin("unavailable", sprint(show, LinearByLinearTest([10 0;0 10])))
    @test_throws ArgumentError LinearByLinearTest([0 0;1 2])
    @test_throws ArgumentError LinearByLinearTest([1 2;3 4]; row_scores=[1,1])
    @test_throws ArgumentError confint(result; level=1)
end

@testset "Statistical regressions: asymptotic interval coverage" begin
    rng = Xoshiro(12345)
    simulations = 3000
    correlation_covered, slope_covered = 0, 0
    population = HTE.Multinomial(500,[0.45,0.05,0.05,0.45])
    totals = [9800,100,100]
    binomials = HTE.Binomial.(totals,[0.05,0.5,0.95])
    for iteration in 1:simulations
        lower, upper = confint(LinearByLinearTest(reshape(rand(rng,population),2,2)))
        correlation_covered += lower <= 0.8 <= upper
        lower, upper = confint(CochranArmitageTest([rand(rng,distribution) for distribution in binomials],totals))
        slope_covered += lower <= 0.45 <= upper
    end
    @test 0.925 < correlation_covered / simulations < 0.975
    @test 0.925 < slope_covered / simulations < 0.975
end

@testset "R stats reference: Welch and Tukey" begin
    groups = [[1.,2.,4.,7.,9.],[2.,2.,3.,4.,5.,6.],[3.,5.,9.,12.]]
    result = WelchANOVATest(groups)
    @test result.F ≈ 1.3309296115838527 rtol=1e-12
    @test result.df2 ≈ 5.6593880094756805 rtol=1e-12
    @test pvalue(result) ≈ 0.33593525698200355 rtol=1e-12
    tukey = PostHocPar(groups; method=:tukey, alpha_levene=0.0)
    @test [comparison.p_value for comparison in tukey.comparisons] ≈ [0.8653190705495262,0.4108383066320944,0.1935932303363389]
    @test_throws ArgumentError PostHocPar(groups; method=:snk, alpha_levene=0.0)
    @test_throws ArgumentError PostHocPar(groups; method=:duncan, alpha_levene=0.0)
end
