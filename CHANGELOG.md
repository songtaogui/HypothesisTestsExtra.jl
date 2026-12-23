# Changelog

## v0.4.0 — 2026-12-23

### Statistical corrections

- Fisher RxC now draws independent tables from the correct fixed-margin
  conditional-hypergeometric law, rather than uniformly over feasible tables.
  Clopper–Pearson simulation intervals therefore use independent Bernoulli
  counts. `mc_result` accepts an RNG; its summary supports `pvalue` and `confint`.
  Printing an RxC test does not silently run fresh simulations.
- GroupedDataFrame Cochran–Armitage methods now extract the success column
  and row totals, matching raw and DataFrame methods.
- Jonckheere–Terpstra moments use exact integer/rational arithmetic before
  conversion to floating point, avoiding overflow in tie corrections.
- Cochran–Armitage slope intervals use group-specific, unbiased Bernoulli
  variance estimates rather than the pooled null variance.
- Linear-by-linear correlation intervals use a multinomial delta-method
  variance, including estimated-score derivatives for midranks, rather than
  the bivariate-normal Fisher-Z standard error.
- Paired sign/rank wrappers align pairs before jointly removing incomplete
  observations. Optional `pair_col=:id` provides ID-based alignment.
- Binomial success labels no longer depend on row order.
- CLD uses insert-and-absorb splitting and covers every nonsignificant edge.
  Partial comparison families and undefined p-values cannot produce CLD.
- SNK/Duncan p-values include their complete enclosing-range protection;
  Duncan p-values are transformed to the input-alpha scale. Unjustified
  confidence intervals and unequal-size harmonic-mean approximations are removed.
- BH/FDR preserves NaN positions without contaminating valid comparisons;
  undefined comparisons still count toward the original family size.
- ASR outputs retain Z-score labels with adjustment suffixes. Interval headings
  reflect the selected alpha, and undefined comparisons display `NA`.
- Fisher cell odds ratios now report the sample cross-product ratio (including
  0/Inf) without silently replacing individual zero cells with 0.5.
- Sidak adjustments use numerically stable formulas, and range-distribution
  p-values request the upper tail directly.

### Validation and compatibility

- Reject invalid counts, nonfinite observations, degenerate margins, constant
  scores/responses where inference is undefined, invalid levels and pairs,
  duplicate labels, and insufficient within-group sample sizes/variances.
- Weighted DataFrame interfaces validate nonmissing frequencies before
  conversion or cleaning; negative, fractional, NaN, and infinite counts fail.
- Labeled `BinomialTest` calls must specify `success`; Bool and numeric 0/1
  still default to true/1. Samples with only one observed outcome are supported.
- Positional paired tests require equal original group lengths. ID-based tests
  reject duplicate/missing IDs and retain only matched complete pairs.
- `burnin`/`thin` are deprecated, validated, and ignored by the independent
  Fisher sampler. RxC tests support only probability-ordered two-sided inference.
- SNK/Duncan require equal group sizes; CI fields are NaN. Use Tukey or Tamhane
  for supported unequal-size comparisons.
- CLD labels are space-separated, including labels beyond `z`.
- Undefined boundary/small-sample confidence intervals throw `ArgumentError`;
  printing the test still works and identifies the unavailable interval.
- Julia minimum version is 1.12, consistent with the existing LinearAlgebra
  compatibility bound. CI covers Julia 1.12 and the current stable channel.
- Added independent table enumeration, permutation moments, R stats reference
  fixtures, finite-difference variance checks, exhaustive small-graph CLD tests,
  interface regressions, and reproducible coverage/calibration experiments.

See `docs/src/man/v0.4.0.md` for numerical results, assumptions, and migration.
This release corrects known errors; it does not make asymptotic procedures exact
or guarantee coverage for arbitrary sample sizes and sampling designs.
