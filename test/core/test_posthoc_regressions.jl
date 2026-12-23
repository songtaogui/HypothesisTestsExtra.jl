using Logging
@testset "Statistical regressions: BH and undefined values" begin
    @test HTE.adjust_pvalues([0.001,0.02,0.03],:bh) ≈ [0.003,0.03,0.03]
    adjusted = HTE.adjust_pvalues([0.01,NaN,0.04],:bh)
    @test adjusted[[1,3]] ≈ [0.03,0.06]
    @test isnan(adjusted[2])
    @test all(isnan, HTE.adjust_pvalues([NaN,NaN],:bh))
    @test_throws ArgumentError HTE.adjust_pvalues([-0.1,0.2],:none)
    @test_throws ArgumentError HTE.adjust_pvalues([Inf],:bh)
    @test_throws ArgumentError HTE.adjust_pvalues(Float64[],:unknown)
    table = [1 0;1 0;0 10]
    result = PostHocContingencyRow(table; method=:chisq_bh)
    @test isnan(result.comparisons[1].p_value)
    @test all(comparison -> isfinite(comparison.p_value), result.comparisons[2:3])
    @test_throws ArgumentError PostHocContingencyRow(table; method=:chisq_bh, cld=true)
    @test_throws ArgumentError PostHocContingencyRow([0 0;10 1;1 10]; method=:chisq_bh)
    @test "NA" in DataFrame(result).Sig
end

@testset "Statistical regressions: CLD edge coverage" begin
    for group_count in 2:5
        pairs = [(first_group,second_group) for first_group in 1:group_count for second_group in (first_group+1):group_count]
        for mask in 0:(2^length(pairs) - 1)
            comparisons = PostHocComparison[]
            for (index,(first_group,second_group)) in enumerate(pairs)
                rejected = !iszero(mask & (1 << (index - 1)))
                push!(comparisons, PostHocComparison(first_group,second_group,0,1,0,0,rejected ? 0.001 : 0.5,NaN,NaN,rejected,""))
            end
            letters = HTE.generate_cld(collect(Float64,group_count:-1:1),comparisons,0.05)
            for comparison in comparisons
                shared = !isempty(intersect(split(letters[comparison.group1]),split(letters[comparison.group2])))
                @test shared == !comparison.rejected
            end
        end
    end
    result = PostHocPar([[-100.,104.],[0.95,1.05],[-0.05,0.05]];method=:tamhane,cld=true,alpha_levene=0.0)
    @test !isempty(intersect(split(result.cld_letters[1]),split(result.cld_letters[3])))
    @test isempty(intersect(split(result.cld_letters[2]),split(result.cld_letters[3])))
    @test_throws ArgumentError PostHocPar([[1.,2.],[3.,4.],[5.,6.]];pairs=[(1,2)],cld=true,alpha_levene=0.0)
    @test_throws ArgumentError PostHocNonPar([[1.,2.],[3.,4.]];pairs=[(1,2),(2,1)])
    @test_throws ArgumentError PostHocNonPar([[1.,1.],[1.,1.]])
    @test HTE._cld_label(27,false) == "aa"
    @test HTE._cld_label(52,true) == "AZ"
end

@testset "Statistical regressions: step-down decisions" begin
    residuals = collect(range(-1.,1.;length=20))
    residuals ./= std(residuals)
    for (method,centers) in ((:snk,[0.,0.01,0.7]),(:duncan,[0.,0.36,0.72]))
        groups = [residuals .+ center for center in centers]
        baseline = PostHocPar(groups;method=method,alpha_levene=0.0)
        if method == :snk
            @test baseline.comparisons[3].p_value ≈ 0.0774350581590888
        else
            @test baseline.comparisons[2].p_value ≈ 1 - sqrt(1 - 0.06729920108708243)
        end
        for alpha in (0.01,0.025,0.05,0.1)
            result = PostHocPar(groups;method=method,alpha=alpha,alpha_levene=0.0)
            for (comparison, reference) in zip(result.comparisons,baseline.comparisons)
                @test comparison.rejected == (comparison.p_value < alpha)
                @test comparison.p_value ≈ reference.p_value
                @test isnan(comparison.lower_ci) && isnan(comparison.upper_ci)
            end
        end
    end
    result = PostHocPar([[1.,2.,3.],[2.,4.,6.]];method=:tukey,alpha=0.1,alpha_levene=0.0)
    @test "Lower 90%" in names(DataFrame(result))
    @test_throws ArgumentError PostHocPar([[1.,2.],[2.,3.]];alpha=0)
    @test_throws ArgumentError PostHocPar([[1.,2.],[2.,3.]];pairs=Tuple{Int,Int}[])
    @test_throws ArgumentError PostHocContingencyCell([1 2;3 4];row_labels=["only one"])
end

@testset "Statistical regressions: Fisher row RNG and cell effect sizes" begin
    table = [4 1 1;1 3 2;2 2 2]
    first_result = PostHocContingencyRow(table;method=:fisher,n_sim=2000,rng=Xoshiro(4))
    second_result = PostHocContingencyRow(table;method=:fisher,n_sim=2000,rng=Xoshiro(4))
    @test [comparison.p_value for comparison in first_result.comparisons] ==
          [comparison.p_value for comparison in second_result.comparisons]
    @test first_result.comparisons[1].p_value == pvalue(FisherExactTestRxC(table[1:2,:]);n_sim=2000,rng=Xoshiro(4))
    cell_result = PostHocContingencyCell([0 5;4 1];method=:fisher)
    @test cell_result.stats_matrix[1,1] == 0
    @test isinf(cell_result.stats_matrix[1,2])
    @test cell_result.pvals_matrix[1,1] == pvalue(FisherExactTest(0,5,4,1))
end

@testset "Variance warnings respect the selected method" begin
    groups = [collect(1.0:20.0), 100 .* collect(1.0:20.0)]
    result = @test_logs min_level=Logging.Warn PostHocPar(groups; method=:tamhane)
    quiet = PostHocPar(groups; method=:tamhane, alpha_levene=0)
    @test getproperty.(result.comparisons, :p_value) == getproperty.(quiet.comparisons, :p_value)
    @test_logs (:warn, r"Unequal variances.*:tamhane") PostHocPar(groups; method=:tukey)
end
