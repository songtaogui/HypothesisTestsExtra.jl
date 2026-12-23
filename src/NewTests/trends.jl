function _get_scores(counts::AbstractVector{Int}, method::Symbol)
    if method == :equidistant
        return collect(1.0:length(counts))
    elseif method == :midrank
        frequencies = Float64.(counts)
        return cumsum(frequencies) .- (frequencies .- 1) ./ 2
    end
    throw(ArgumentError("unknown score method: $method; use :equidistant, :midrank or a vector"))
end

function _validated_scores(counts, specification)
    scores = specification isa Symbol ? _get_scores(counts, specification) : Float64.(specification)
    scores isa AbstractVector && length(scores) == length(counts) ||
        throw(ArgumentError("one score is required per level"))
    all(isfinite, scores) || throw(ArgumentError("scores must be finite"))
    length(unique(scores)) >= 2 || throw(ArgumentError("scores must not be constant"))
    return Vector{Float64}(scores)
end

"""
    CochranArmitageTest(success, total; scores=:equidistant)

Asymptotic trend test for independent binomial counts at ordered score levels.
Totals must be positive, with `0 <= success <= total` and both outcomes present.
Scores may be `:equidistant`, `:midrank`, or a numeric vector.

`pvalue(test; tail=:both)` uses the pooled variance under equal proportions.
`confint(test; level=0.95)` is a separate, asymptotic interval for the
sample-size-weighted linear probability slope. Its standard error uses the
unbiased within-group Bernoulli variances, not the pooled null variance.
The interval requires at least two observations per group and a positive
estimated slope variance. Neither inference is exact for sparse samples.
"""
struct CochranArmitageTest <: HypothesisTest
    n_success::Vector{Int}
    n_total::Vector{Int}
    scores::Vector{Float64}
    score_method::Any
    Z::Float64
    slope::Float64
    se_slope::Float64
    n::Int
end

function CochranArmitageTest(success::AbstractVector{<:Integer},
                             total::AbstractVector{<:Integer}; scores=:equidistant)
    length(success) == length(total) >= 2 || throw(ArgumentError("success and total must have equal length >= 2"))
    all(>(0), total) || throw(ArgumentError("group totals must be positive"))
    all(0 .<= success .<= total) || throw(ArgumentError("require 0 <= success <= total in every group"))
    sample_size = sum(big, total)
    sample_size <= typemax(Int) || throw(ArgumentError("total sample size must fit in Int"))
    successes = Vector{Int}(success)
    totals = Vector{Int}(total)
    pooled = sum(successes) / Int(sample_size)
    0 < pooled < 1 || throw(ArgumentError("both successes and failures must be observed"))
    actual_scores = _validated_scores(totals, scores)
    centered = actual_scores .- sum(totals .* actual_scores) / Int(sample_size)
    score_ss = sum(totals .* centered.^2)
    isfinite(score_ss) && score_ss > 0 || throw(ArgumentError("score variance must be finite and positive"))
    numerator = sum(successes .* centered)
    statistic = numerator / sqrt(pooled * (1 - pooled) * score_ss)
    slope = numerator / score_ss
    proportions = successes ./ totals
    slope_variance = all(>(1), totals) ?
        sum(totals .* centered.^2 .* proportions .* (1 .- proportions) .* (totals ./ (totals .- 1))) / score_ss^2 : NaN
    return CochranArmitageTest(successes, totals, actual_scores, scores, statistic,
                               slope, sqrt(slope_variance), Int(sample_size))
end

HypothesisTests.testname(::CochranArmitageTest) = "Cochran-Armitage Trend Test"
HypothesisTests.default_tail(::CochranArmitageTest) = :both
HypothesisTests.teststatisticname(::CochranArmitageTest) = "Z"
HypothesisTests.teststatistic(test::CochranArmitageTest) = test.Z
HypothesisTests.population_param_of_interest(test::CochranArmitageTest) = ("Slope", 0.0, test.slope)
StatsAPI.pvalue(test::CochranArmitageTest; tail=:both) = pvalue(Normal(), test.Z; tail=tail)

function StatsAPI.confint(test::CochranArmitageTest; level::Real=0.95)
    _check_level(level)
    isfinite(test.se_slope) && test.se_slope > 0 ||
        throw(ArgumentError("slope interval requires group totals >= 2 and positive estimated variance"))
    margin = cquantile(Normal(), (1 - level) / 2) * test.se_slope
    return (test.slope - margin, test.slope + margin)
end

function HypothesisTests.show_params(io::IO, test::CochranArmitageTest, indent="")
    println(io, indent, "Z-statistic:         ", test.Z)
    println(io, indent, "Trend Slope:         ", test.slope)
    println(io, indent, "Scores Method:       ", test.score_method)
    println(io, indent, "Total Observations:  ", test.n)
end

"""
    JonckheereTerpstraTest(groups)

Tie-corrected, asymptotic trend test for independent samples in the supplied
group order. Requires at least two nonempty groups, at least three observations,
and a nonconstant response. The default p-value is two-sided; `tail=:right`
tests increasing responses. Small-sample p-values are normal approximations,
not permutation-exact results.
"""
struct JonckheereTerpstraTest <: HypothesisTest
    J::Float64
    Z::Float64
    n_groups::Int
    n_total::Int
end

function _jt_moments(group_sizes, tie_sizes)
    sizes = BigInt.(group_sizes)
    ties = BigInt.(tie_sizes)
    total = sum(sizes)
    expectation = (total^2 - sum(sizes.^2)) // 4
    variance = (total * (total - 1) * (2total + 5) -
        sum(sizes .* (sizes .- 1) .* (2sizes .+ 5)) -
        sum(ties .* (ties .- 1) .* (2ties .+ 5))) // 72
    variance += (sum(sizes .* (sizes .- 1) .* (sizes .- 2)) *
        sum(ties .* (ties .- 1) .* (ties .- 2))) // (36total * (total - 1) * (total - 2))
    variance += (sum(sizes .* (sizes .- 1)) * sum(ties .* (ties .- 1))) // (8total * (total - 1))
    return Float64(expectation), Float64(variance)
end

function JonckheereTerpstraTest(groups::AbstractVector{<:AbstractVector{<:Real}})
    _validate_groups(groups)
    sizes = length.(groups)
    sample_size = sum(sizes)
    sample_size >= 3 || throw(ArgumentError("at least three observations are required"))
    ties = collect(values(countmap(vcat(groups...))))
    length(ties) > 1 || throw(ArgumentError("the response must not be constant"))
    statistic = 0.0
    for first_group in 1:(length(groups) - 1), second_group in (first_group + 1):length(groups)
        for first_value in groups[first_group], second_value in groups[second_group]
            statistic += second_value > first_value ? 1.0 : second_value == first_value ? 0.5 : 0.0
        end
    end
    expectation, variance = _jt_moments(sizes, ties)
    variance > 0 || throw(ArgumentError("the conditional variance must be positive"))
    return JonckheereTerpstraTest(statistic, (statistic - expectation) / sqrt(variance), length(groups), sample_size)
end

HypothesisTests.testname(::JonckheereTerpstraTest) = "Jonckheere-Terpstra Trend Test"
HypothesisTests.default_tail(::JonckheereTerpstraTest) = :both
HypothesisTests.teststatisticname(::JonckheereTerpstraTest) = "J"
HypothesisTests.teststatistic(test::JonckheereTerpstraTest) = test.J
HypothesisTests.population_param_of_interest(test::JonckheereTerpstraTest) = ("Standardized trend", 0.0, test.Z)
StatsAPI.pvalue(test::JonckheereTerpstraTest; tail=:both) = pvalue(Normal(), test.Z; tail=tail)

function HypothesisTests.show_params(io::IO, test::JonckheereTerpstraTest, indent="")
    println(io, indent, "J-statistic:         ", test.J)
    println(io, indent, "Standardized Z:      ", test.Z)
    println(io, indent, "Tie-corrected:       Yes")
end

"""
    LinearByLinearTest(table; row_scores=:equidistant, col_scores=:equidistant)

Asymptotic linear-by-linear association test, with statistic `(n - 1) * r^2`.
The table must have non-negative integer counts and positive margins.

`confint(test; level=0.95)` uses a multinomial delta-method variance and a
Fisher transformation, without assuming bivariate normal observations.
For `:midrank`, the variance includes estimation of the marginal scores.
The interval assumes independent multinomial observations, requires `n > 3`,
and is unavailable for perfect correlation or zero estimated variance.
It is not an exact small-sample or fixed-margin confidence interval.
"""
struct LinearByLinearTest <: HypothesisTest
    M2::Float64
    r::Float64
    n::Int
    row_score_method::Any
    col_score_method::Any
    se_r::Float64
end

function LinearByLinearTest(table::AbstractMatrix{<:Integer}; row_scores=:equidistant, col_scores=:equidistant)
    sample_size = _validate_table(table)
    row_margins = Int.(vec(sum(table; dims=2)))
    col_margins = Int.(vec(sum(table; dims=1)))
    row_values = _validated_scores(row_margins, row_scores)
    col_values = _validated_scores(col_margins, col_scores)
    probabilities = Float64.(table) ./ sample_size
    row_probs = row_margins ./ sample_size
    col_probs = col_margins ./ sample_size
    row_centered = row_values .- sum(row_probs .* row_values)
    col_centered = col_values .- sum(col_probs .* col_values)
    row_variance = sum(row_probs .* row_centered.^2)
    col_variance = sum(col_probs .* col_centered.^2)
    isfinite(row_variance) && isfinite(col_variance) && row_variance > 0 && col_variance > 0 ||
        throw(ArgumentError("score variances must be finite and positive"))
    row_standard = row_centered ./ sqrt(row_variance)
    col_standard = col_centered ./ sqrt(col_variance)
    correlation = clamp(sum(probabilities .* (row_standard * col_standard')), -1.0, 1.0)
    influence = row_standard * col_standard' .-
        (correlation / 2) .* (row_standard.^2 .+ (col_standard.^2)')
    if row_scores === :midrank
        score_derivative = (probabilities * col_standard .- correlation .* row_probs .* row_standard) ./ sqrt(row_variance)
        influence .+= sample_size .* (reverse(cumsum(reverse(score_derivative))) .- score_derivative ./ 2)
    end
    if col_scores === :midrank
        score_derivative = (probabilities' * row_standard .- correlation .* col_probs .* col_standard) ./ sqrt(col_variance)
        influence .+= (sample_size .* (reverse(cumsum(reverse(score_derivative))) .- score_derivative ./ 2))'
    end
    influence .-= sum(probabilities .* influence)
    standard_error = sqrt(sum(probabilities .* influence.^2) / (sample_size - 1))
    return LinearByLinearTest((sample_size - 1) * correlation^2, correlation, sample_size,
                              row_scores, col_scores, standard_error)
end

HypothesisTests.testname(::LinearByLinearTest) = "Linear-by-Linear Association Test"
HypothesisTests.teststatisticname(::LinearByLinearTest) = "M²"
HypothesisTests.teststatistic(test::LinearByLinearTest) = test.M2
HypothesisTests.population_param_of_interest(test::LinearByLinearTest) = ("Pearson Correlation", 0.0, test.r)
StatsAPI.pvalue(test::LinearByLinearTest) = pvalue(Chisq(1), test.M2; tail=:right)
HypothesisTests.default_tail(::LinearByLinearTest) = :right

function StatsAPI.confint(test::LinearByLinearTest; level::Real=0.95)
    _check_level(level)
    test.n > 3 && abs(test.r) < 1 - 8eps(Float64) && isfinite(test.se_r) && test.se_r > 0 ||
        throw(ArgumentError("correlation interval requires n > 3, |r| < 1 and positive estimated variance"))
    transformed = atanh(test.r)
    margin = cquantile(Normal(), (1 - level) / 2) * test.se_r / (1 - test.r^2)
    return (tanh(transformed - margin), tanh(transformed + margin))
end

function HypothesisTests.show_params(io::IO, test::LinearByLinearTest, indent="")
    println(io, indent, "M² statistic:        ", test.M2)
    println(io, indent, "Pearson correlation: ", test.r)
    println(io, indent, "Row Score Method:    ", test.row_score_method)
    println(io, indent, "Col Score Method:    ", test.col_score_method)
    println(io, indent, "Sample size:         ", test.n)
end

function Base.show(io::IO, test::Union{CochranArmitageTest,LinearByLinearTest})
    println(io, HypothesisTests.testname(test))
    HypothesisTests.show_params(io, test, "    ")
    println(io, "    p-value:             ", pvalue(test))
    try
        println(io, "    95% confidence interval: ", confint(test))
    catch exception
        exception isa ArgumentError || rethrow()
        println(io, "    confidence interval unavailable: ", exception.msg)
    end
end
