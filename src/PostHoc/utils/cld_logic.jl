function _cld_label(index::Int, uppercase::Bool)
    base = uppercase ? 'A' : 'a'
    label = ""
    while index > 0
        index, remainder = divrem(index - 1, 26)
        label = string(Char(base + remainder), label)
    end
    return label
end

function _absorb_cld_columns(columns)
    unique!(columns)
    return [column for column in columns if
        !any(other -> length(other) > length(column) && issubset(column, other), columns)]
end

function generate_cld(means::Vector{Float64}, comparisons::Vector{PostHocComparison}, alpha::Real)
    _check_level(alpha, "alpha")
    group_count = length(means)
    all(isfinite, means) || throw(ArgumentError("CLD ordering statistics must be finite"))
    pairs = [(comparison.group1, comparison.group2) for comparison in comparisons]
    _validate_pairs(pairs, group_count)
    length(pairs) == group_count * (group_count - 1) ÷ 2 ||
        throw(ArgumentError("CLD requires all pairwise comparisons; untested pairs are not nonsignificant"))
    all(comparison -> isfinite(comparison.p_value), comparisons) ||
        throw(ArgumentError("CLD is unavailable when any comparison has an undefined p-value"))
    columns = [BitSet(1:group_count)]
    for comparison in comparisons
        comparison.rejected || continue
        split_columns = BitSet[]
        for column in columns
            if comparison.group1 in column && comparison.group2 in column
                push!(split_columns, setdiff(column, BitSet([comparison.group1])))
                push!(split_columns, setdiff(column, BitSet([comparison.group2])))
            else
                push!(split_columns, column)
            end
        end
        columns = _absorb_cld_columns(split_columns)
    end
    sort!(columns; by=column -> maximum(means[collect(column)]), rev=true)
    labels = [_cld_label(index, alpha <= 0.01) for index in eachindex(columns)]
    return Dict(group => join([labels[index] for index in eachindex(columns) if group in columns[index]], " ")
        for group in 1:group_count)
end
