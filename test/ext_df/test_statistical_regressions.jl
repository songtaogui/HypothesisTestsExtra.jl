@testset "Statistical regressions: DataFrame event definition" begin
    frame = DataFrame(outcome=vcat(fill("Yes",8),fill("No",2)))
    @test_throws ArgumentError BinomialTest(frame,:outcome,0.8)
    @test pvalue(BinomialTest(frame,:outcome,0.8;success="Yes")) == 1
    @test pvalue(BinomialTest(frame[10:-1:1,:],:outcome,0.8;success="Yes")) == 1
    @test pvalue(BinomialTest(DataFrame(outcome=fill(true,10)),:outcome)) == pvalue(BinomialTest(10,10,0.5))
    @test pvalue(BinomialTest(DataFrame(outcome=fill("No",10)),:outcome;success="Yes")) == pvalue(BinomialTest(0,10,0.5))
    @test_throws ArgumentError BinomialTest(frame,:outcome;success="unknown")
end

@testset "Statistical regressions: paired alignment and joint cleaning" begin
    first_values = Union{Missing,Float64}[isodd(index) ? 0.0 : 100.0 for index in 1:20]
    second_values = Union{Missing,Float64}[value + 1 for value in first_values]
    first_values[1] = missing
    second_values[end] = missing
    frame = DataFrame(group=repeat(["A","B"],inner=20),id=repeat(1:20,2),value=vcat(first_values,second_values))
    expected_rank = pvalue(SignedRankTest(Float64.(first_values[2:19]),Float64.(second_values[2:19])))
    expected_sign = pvalue(SignTest(fill(-1.,18)))
    @test pvalue(SignedRankTest(frame,:group,:value)) ≈ expected_rank
    @test pvalue(SignedRankTest(groupby(frame,:group),:value)) ≈ expected_rank
    @test pvalue(SignTest(frame,:group,:value)) ≈ expected_sign
    @test pvalue(SignTest(groupby(frame,:group),:value)) ≈ expected_sign
    shuffled = frame[randperm(Xoshiro(12),nrow(frame)),:]
    @test pvalue(SignedRankTest(shuffled,:group,:value;pair_col=:id)) ≈ expected_rank
    @test pvalue(SignedRankTest(groupby(shuffled,:group;sort=true),:value;pair_col=:id)) ≈ expected_rank
    @test pvalue(SignTest(shuffled,:group,:value;pair_col=:id)) ≈ expected_sign
    @test_throws ArgumentError SignedRankTest(vcat(frame,frame[2:2,:]),:group,:value;pair_col=:id)
    @test_throws ArgumentError SignedRankTest(frame[2:end,:],:group,:value)
    @test pvalue(SignedRankTest(frame[2:end,:],:group,:value;pair_col=:id)) ≈ expected_rank
end

@testset "Statistical regressions: grouped trends and counts" begin
    frame = DataFrame(dose=categorical(repeat(["low","mid","high"],inner=2);ordered=true),
        outcome=repeat([false,true],3),freq=[18,2,10,10,2,18])
    levels!(frame.dose,["low","mid","high"])
    reference = CochranArmitageTest([2,10,18],[20,20,20])
    weighted = CochranArmitageTest(frame,:dose,:outcome,:freq)
    grouped = CochranArmitageTest(groupby(frame,:dose;sort=true),:outcome,:freq)
    expanded = frame[reduce(vcat,[fill(index,frame.freq[index]) for index in 1:nrow(frame)]),:]
    for result in (weighted,grouped,CochranArmitageTest(expanded,:dose,:outcome),
                   CochranArmitageTest(groupby(expanded,:dose;sort=true),:outcome))
        @test result.n_success == reference.n_success
        @test result.Z ≈ reference.Z
        @test pvalue(result) ≈ pvalue(reference)
        @test confint(result) == confint(reference)
    end
    counts = DataFrame(row=["A","A","B","B"],col=["X","Y","X","Y"],freq=[1.,2.,3.,4.])
    for invalid in (-1.,1.5,Inf,NaN)
        counts.freq[1] = invalid
        @test_throws ArgumentError FisherExactTestRxC(counts,:row,:col,:freq)
        @test_throws ArgumentError FisherExactTestRxC(groupby(counts,:row),:col,:freq)
    end
    result = PostHocContingencyCell([20 10;10 20];method=:asr_bonferroni)
    @test "ASR (Z)" in names(DataFrame(result))
    @test !("OddsRatio" in names(DataFrame(result)))
    @test occursin("Table content: Z",sprint(show,result))
end
