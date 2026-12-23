const _FISHER_MODE_EXACT2X2 = :exact2x2
const _FISHER_MODE_MC = :mc

_lgamma(value::Real) = logabsgamma(value)[1]
_fisher_log_denom(table::AbstractMatrix{<:Integer}) = sum(count -> _lgamma(Float64(count) + 1), table)

"""
    FisherExactTestRxC(table::AbstractMatrix{<:Integer})

Fisher's conditional test for a contingency table with positive margins.
The 2×2 case delegates to `FisherExactTest`. Larger tables use independent
conditional-hypergeometric draws with the observed row and column margins.
Two-sided extremeness is defined by table probability, not a chi-square score.

Use `mc_result(test; n_sim=100_000, rng=Random.default_rng())` to reuse one
simulation for both `pvalue(summary)` and `confint(summary)`. The latter is a
Clopper–Pearson interval for simulation error, not an effect-size interval.
"""
struct FisherExactTestRxC <: HypothesisTest
    mode::Symbol
    tbl::Matrix{Int}
    exact2x2::Union{Nothing, FisherExactTest}
    log_denom_obs::Float64
end

function FisherExactTestRxC(table::AbstractMatrix{<:Integer})
    _validate_table(table)
    observed = Matrix{Int}(table)
    if size(observed) == (2, 2)
        exact = FisherExactTest(vec(observed')...)
        return FisherExactTestRxC(_FISHER_MODE_EXACT2X2, observed, exact, NaN)
    end
    return FisherExactTestRxC(_FISHER_MODE_MC, observed, nothing, _fisher_log_denom(observed))
end

HypothesisTests.testname(::FisherExactTestRxC) = "Fisher's Exact Test for Contingency Tables"
HypothesisTests.default_tail(::FisherExactTestRxC) = :both

function HypothesisTests.population_param_of_interest(test::FisherExactTestRxC)
    return test.mode == _FISHER_MODE_EXACT2X2 ?
        ("Odds ratio (ω)", 1.0, NaN) : ("Independence", "independent", NaN)
end

function HypothesisTests.show_params(io::IO, test::FisherExactTestRxC, indent="")
    println(io, indent, "contingency table (size $(size(test.tbl))):")
    Base.print_matrix(io, test.tbl, repeat(indent, 2))
    println(io)
    println(io, indent, "mode: ", test.mode == _FISHER_MODE_EXACT2X2 ? "exact 2x2" : "independent Monte Carlo RxC")
end

function Base.show(io::IO, test::FisherExactTestRxC)
    if test.mode == _FISHER_MODE_EXACT2X2
        return show(io, test.exact2x2)
    end
    println(io, HypothesisTests.testname(test))
    HypothesisTests.show_params(io, test, "    ")
    print(io, "Use mc_result(test) to estimate a p-value and its Monte Carlo uncertainty.")
end

function _rand_fixed_margins!(rng::AbstractRNG, table::Matrix{Int}, row_totals, col_totals, remaining_cols)
    copyto!(remaining_cols, col_totals)
    rows, cols = size(table)
    remaining_total = sum(row_totals)
    for row_index in 1:(rows - 1)
        remaining_row = row_totals[row_index]
        population = remaining_total
        for col_index in 1:(cols - 1)
            available = remaining_cols[col_index]
            count = remaining_row == 0 ? 0 :
                rand(rng, Hypergeometric(available, population - available, remaining_row))
            table[row_index, col_index] = count
            remaining_row -= count
            population -= available
            remaining_cols[col_index] -= count
        end
        table[row_index, cols] = remaining_row
        remaining_cols[cols] -= remaining_row
        remaining_total -= row_totals[row_index]
    end
    table[rows, :] .= remaining_cols
    return table
end

"""
    FisherMCSummary

Independent Monte Carlo results: number of draws, number of extreme tables,
and the add-one p-value `(n_extreme + 1) / (n_sim + 1)`.
"""
struct FisherMCSummary
    n_sim::Int
    n_extreme::Int
    p_hat::Float64
end

"""
    mc_result(test::FisherExactTestRxC; n_sim=100_000, rng=Random.default_rng())

Draw independent tables from the fixed-margin conditional null distribution.
Legacy `burnin` and `thin` keywords are deprecated and ignored after validation;
the sampler is no longer a Markov chain.
"""
function mc_result(test::FisherExactTestRxC; n_sim::Int=100_000,
                   rng::AbstractRNG=Random.default_rng(),
                   burnin::Union{Nothing,Int}=nothing, thin::Union{Nothing,Int}=nothing)
    test.mode == _FISHER_MODE_MC || throw(ArgumentError("mc_result requires an RxC table larger than 2x2"))
    n_sim > 0 || throw(ArgumentError("n_sim must be positive"))
    isnothing(burnin) || burnin >= 0 || throw(ArgumentError("burnin must be non-negative"))
    isnothing(thin) || thin > 0 || throw(ArgumentError("thin must be positive"))
    if !isnothing(burnin) || !isnothing(thin)
        Base.depwarn("burnin and thin are ignored: Fisher draws are now independent", :mc_result)
    end
    row_totals = vec(sum(test.tbl; dims=2))
    col_totals = vec(sum(test.tbl; dims=1))
    remaining_cols = similar(col_totals)
    sampled = similar(test.tbl)
    tolerance = 64eps(Float64) * max(1.0, abs(test.log_denom_obs))
    n_extreme = 0
    for iteration in 1:n_sim
        _rand_fixed_margins!(rng, sampled, row_totals, col_totals, remaining_cols)
        n_extreme += _fisher_log_denom(sampled) >= test.log_denom_obs - tolerance
    end
    return FisherMCSummary(n_sim, n_extreme, (Float64(n_extreme) + 1) / (Float64(n_sim) + 1))
end

StatsAPI.pvalue(summary::FisherMCSummary) = summary.p_hat

function StatsAPI.pvalue(test::FisherExactTestRxC; tail=:both, kwargs...)
    if test.mode == _FISHER_MODE_EXACT2X2
        return pvalue(test.exact2x2; tail=tail)
    end
    tail == :both || throw(ArgumentError("RxC Fisher inference supports only tail=:both"))
    return pvalue(mc_result(test; kwargs...))
end

function _clopper_pearson(successes::Int, trials::Int, level::Real)
    _check_level(level)
    trials > 0 && 0 <= successes <= trials || throw(ArgumentError("require trials > 0 and 0 <= successes <= trials"))
    alpha = 1.0 - level
    lower = successes == 0 ? 0.0 : quantile(Beta(successes, trials - successes + 1), alpha / 2)
    upper = successes == trials ? 1.0 : cquantile(Beta(successes + 1, trials - successes), alpha / 2)
    return (lower, upper)
end

"""
    confint(summary::FisherMCSummary; level=0.95)

Clopper–Pearson interval for the conditional tail probability using independent
simulation counts. It quantifies Monte Carlo uncertainty, not an odds ratio.
"""
StatsAPI.confint(summary::FisherMCSummary; level::Real=0.95) =
    _clopper_pearson(summary.n_extreme, summary.n_sim, level)

"""
    confint(test::FisherExactTestRxC; level=0.95, kwargs...)

For 2×2 tables return the upstream odds-ratio interval. For larger tables run
`mc_result` and return its simulation-error interval. To avoid running a fresh
simulation for each query, call `pvalue` and `confint` on one `FisherMCSummary`.
"""
function StatsAPI.confint(test::FisherExactTestRxC; level::Real=0.95, kwargs...)
    _check_level(level)
    if test.mode == _FISHER_MODE_EXACT2X2
        return confint(test.exact2x2; level=level)
    end
    return confint(mc_result(test; kwargs...); level=level)
end
