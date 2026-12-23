# src/PostHoc/utils/pvalue_adj.jl

"""
    parse_method_adjustment(method::Symbol)
    
Parse a method symbol with optional adjustment suffix.
Examples:
  :chisq              -> (:chisq, :none)
  :chisq_bonferroni   -> (:chisq, :bonferroni)
  :chisq_bh           -> (:chisq, :bh)
  :chisq_fdr          -> (:chisq, :bh)
"""
function parse_method_adjustment(method::Symbol)
    s = String(method)
    parts = split(s, "_")
    base = Symbol(parts[1])

    if length(parts) == 1
        return base, :none
    end

    adj_str = join(parts[2:end], "_")
    if adj_str == "bonferroni"
        return base, :bonferroni
    elseif adj_str == "bh" || adj_str == "fdr"
        return base, :bh
    else
        error("Unknown adjustment suffix in method :$method. Supported suffixes: _bonferroni, _bh, _fdr")
    end
end


"""
    adjust_pvalues(pvals::Vector{Float64}, method::Symbol)

Adjust a vector of p-values for multiple comparisons to control the family-wise error rate or false discovery rate.
NaN entries remain NaN, but still count toward the original family size.
Finite entries must lie in [0, 1].

# Arguments
- `pvals`: A vector of raw p-values.
- `method`: The adjustment method.
    - `:bonferroni`: Bonferroni correction (p * n). Strong control of FWER.
    - `:bh` (or `:fdr`): Benjamini-Hochberg procedure. Controls False Discovery Rate.
    - `:none`: Returns p-values unchanged.
"""
function adjust_pvalues(pvals::Vector{Float64}, method::Symbol)
    method in (:none, :bonferroni, :bh, :fdr) ||
        throw(ArgumentError("unknown adjustment method: $method"))
    all(value -> isnan(value) || (isfinite(value) && 0 <= value <= 1), pvals) ||
        throw(ArgumentError("p-values must be in [0, 1] or NaN"))
    n = length(pvals)
    if n <= 1
        return pvals
    end

    adj_p = copy(pvals)

    if method == :bonferroni
        adj_p .= min.(1.0, pvals .* n)
    elseif method == :bh || method == :fdr
        valid_indices = findall(!isnan, pvals)
        perm = valid_indices[sortperm(pvals[valid_indices])]
        cummin_val = 1.0
        for rank_index in length(perm):-1:1
            original_index = perm[rank_index]
            value = pvals[original_index] * (n / rank_index)
            cummin_val = min(cummin_val, value)
            adj_p[original_index] = min(1.0, cummin_val)
        end
    elseif method == :none
        return pvals
    else
        error("Unknown adjustment method: :$method. Supported: :bonferroni, :bh (fdr), :none")
    end
    return adj_p
end
