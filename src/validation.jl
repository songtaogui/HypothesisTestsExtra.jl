function _check_level(level::Real, name="level")
    isfinite(level) && 0 < level < 1 || throw(ArgumentError("$name must be finite and in (0, 1)"))
    return Float64(level)
end

function _validate_groups(groups; min_size=1)
    length(groups) >= 2 || throw(ArgumentError("at least two groups are required"))
    all(group -> length(group) >= min_size, groups) ||
        throw(ArgumentError("each group must contain at least $min_size observations"))
    all(group -> all(isfinite, group), groups) ||
        throw(ArgumentError("observations must be finite"))
    return nothing
end

function _validate_table(table::AbstractMatrix{<:Integer})
    all(size(table) .>= 2) || throw(ArgumentError("table must have at least two rows and columns"))
    all(>=(0), table) || throw(ArgumentError("counts must be non-negative"))
    total = sum(big, table)
    0 < total <= typemax(Int) || throw(ArgumentError("total count must be positive and fit in Int"))
    all(>(0), sum(table; dims=1)) && all(>(0), sum(table; dims=2)) ||
        throw(ArgumentError("row and column margins must be positive; remove unused levels first"))
    return Int(total)
end

function _validate_pairs(pairs, group_count)
    group_count > 1 && isempty(pairs) && throw(ArgumentError("at least one comparison is required"))
    seen = Set{Tuple{Int,Int}}()
    for (first_group, second_group) in pairs
        1 <= first_group <= group_count && 1 <= second_group <= group_count ||
            throw(ArgumentError("pair index is outside the group range"))
        first_group != second_group || throw(ArgumentError("a group cannot be compared with itself"))
        canonical = minmax(first_group, second_group)
        canonical in seen && throw(ArgumentError("duplicate comparison: $canonical"))
        push!(seen, canonical)
    end
    return nothing
end

function _validate_labels(labels, count)
    length(labels) == count || throw(ArgumentError("expected $count labels"))
    allunique(labels) || throw(ArgumentError("labels must be unique"))
    return nothing
end
