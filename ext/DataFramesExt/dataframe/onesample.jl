#FILEPATH: ext/DataFramesExt/dataframe/onesample.jl

"""
    HypothesisTests.OneSampleTTest(df::DataFrame, data_col::Symbol, mu::Real=0)

One-sample Student t-test on `data_col` against mean `mu`.
Type requirements: `data_col` (Numeric).
Missing/invalid values are removed before testing.
"""
function HypothesisTests.OneSampleTTest(df::DataFrame, data_col::Symbol, mu::Real = 0)
    _validate_columns(df, data_col => :numeric)
    data = _get_clean_data(df[:, data_col])
    return HypothesisTests.OneSampleTTest(data, mu)
end

"""
    HypothesisTests.OneSampleZTest(df::DataFrame, data_col::Symbol, mu::Real=0)

One-sample z-test on `data_col` against mean `mu`.
Type requirements: `data_col` (Numeric).
Missing/invalid values are removed before testing.
"""
function HypothesisTests.OneSampleZTest(df::DataFrame, data_col::Symbol, mu::Real = 0)
    _validate_columns(df, data_col => :numeric)
    data = _get_clean_data(df[:, data_col])
    return HypothesisTests.OneSampleZTest(data, mu)
end

"""
    HypothesisTests.SignTest(df::DataFrame, data_col::Symbol, median::Real=0)

One-sample sign test on `data_col` against `median`.
Type requirements: `data_col` (Numeric).
Missing/invalid values are removed before testing.
"""
function HypothesisTests.SignTest(df::DataFrame, data_col::Symbol, median::Real = 0)
    _validate_columns(df, data_col => :numeric)
    data = _get_clean_data(df[:, data_col])
    return HypothesisTests.SignTest(data, median)
end

"""
    HypothesisTests.SignedRankTest(df::DataFrame, data_col::Symbol)

One-sample Wilcoxon signed-rank test on `data_col`.
Type requirements: `data_col` (Numeric).
Missing/invalid values are removed before testing.
"""
function HypothesisTests.SignedRankTest(df::DataFrame, data_col::Symbol)
    _validate_columns(df, data_col => :numeric)
    data = _get_clean_data(df[:, data_col])
    return HypothesisTests.SignedRankTest(data)
end

"""
    HypothesisTests.BinomialTest(df::DataFrame, data_col::Symbol, p::Real=0.5)

Exact binomial test for a binary column against success probability `p`.
At most two observed levels are allowed. Bool and numeric 0/1 data default
to success=true/1. Other labels require an explicit `success` keyword, e.g.
`BinomialTest(df, :outcome, 0.8; success="Yes")`. One observed outcome is valid.
"""
function HypothesisTests.BinomialTest(df::DataFrame, data_col::Symbol, p::Real = 0.5; success=nothing)
    data = _get_clean_data(df[:, data_col])
    observed = unique(data)
    _assert_requirement(1 <= length(observed) <= 2, "BinomialTest requires nonempty data with at most two observed levels.")
    _assert_requirement(isfinite(p) && 0 <= p <= 1, "Null success probability must be in [0, 1].")
    if isnothing(success)
        _assert_requirement(all(value -> value isa Real && value in (0, 1), data), "Specify success explicitly for labeled binary data.")
        success = 1
    else
        _assert_requirement(_is_valid_value(success), "success must be nonmissing and finite.")
        _assert_requirement(length(observed) == 1 || success in observed, "success must identify an observed level when two levels are present.")
    end
    return HypothesisTests.BinomialTest(data .== success, p)
end
