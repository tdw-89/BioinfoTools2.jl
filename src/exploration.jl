module Exploration

# Scoped, not a blanket `using DataFrames` — that would also pull in
# `DataFrames.leftjoin`, colliding with `Data.leftjoin`.
using DataFrames: DataFrame, nrow
using Interpolations
using KernelDensity
using SparseArrays
using StatsBase

using ..Reference
using ..Data

# Scoped for the same reason as the DataFrames import above: `Methylation`
# exports a large surface (`merge_calls`, `load_bismark`, …) that this module
# has no use for.
using ..Data.Methylation:
    MethylationData, CTX_CPG, find_calls_in_range, get_context, get_depth, meth_fraction
using ..Data.Mappability:
    MappabilityChannel,
    MappabilityData,
    expand_counts,
    mapq_confidence,
    metric_function,
    runs_in_range

#= Feature regions =#

"""
Given one feature's interval, work out the region a profile covers. Returns
`(feature_id, negative, region_start, region_end)`, or `nothing` when the
feature's metadata ID does not resolve.

`clip` holds `region_start` at 1: the methylation path leaves it unclipped, so
that index `flank + 1` is the feature's first base for every feature.
"""
function _feature_region(genome::Genome, interval, flank::Integer; clip::Bool)
    found = Reference.feature_id(genome, interval)
    isnothing(found) && return nothing

    region_start = Int(interval.first) - Int(flank)
    clip && (region_start = max(1, region_start))
    return (
        found,
        Reference.parse_strand(interval.value) == get_strand('-'),
        region_start,
        Int(interval.last) + Int(flank),
    )
end

"""
Given a genomic base, map it into the region. Returns its 1-based index there,
counted from the region's far end for a `negative`-strand feature so that index
1 is always the feature's 5' end.
"""
@inline _region_index(base::Integer, region_start::Int, region_end::Int, negative::Bool) =
    negative ? region_end - Int(base) + 1 : Int(base) - region_start + 1

#= Per-feature coverage =#

"""
    coverage(data::BedData, feature; filter_zeros = false)

Given BED intervals, score how much of each `feature`-type feature of
`data.genome` they cover. Returns a `Dict` mapping scaffold name to a vector of
`covered_length / feature_length` fractions in `[0, 1]`, one per feature in tree
order; scaffolds absent from `data` are omitted.

A base under several intervals counts once. Set `filter_zeros = true` to drop the
uncovered (`0.0`) entries.
"""
function coverage(
    data::BedData,
    feature::Union{AbstractString,Symbol};
    filter_zeros::Bool = false,
)::Dict{String,Vector{Float64}}
    scaffolds = Dict{String,Vector{Float64}}()
    for (scaffold_name, tree) in get_feature(data.genome, feature)
        haskey(data.scaffolds, scaffold_name) || continue
        fractions = _covered_fractions(merge_segments(data.scaffolds[scaffold_name]), tree)
        filter_zeros && filter!(!iszero, fractions)
        scaffolds[scaffold_name] = fractions
    end
    return scaffolds
end

"""
Given one scaffold's disjoint, sorted `(start, stop)` segments and a tree of its
features, find the fraction of each feature's bases they cover. Returns one value
per feature, in tree order.
"""
function _covered_fractions(segments::Vector{Tuple{Int,Int}}, tree)
    fractions = sizehint!(Float64[], length(tree))
    for interval in tree
        feature_start, feature_stop = Int(interval.first), Int(interval.last)
        covered = 0
        # Disjoint segments sorted by start are sorted by stop too.
        segment = searchsortedfirst(segments, (0, feature_start); by = last)
        while segment <= length(segments) && segments[segment][1] <= feature_stop
            segment_start, segment_stop = segments[segment]
            covered +=
                min(segment_stop, feature_stop) - max(segment_start, feature_start) + 1
            segment += 1
        end
        push!(fractions, covered / (feature_stop - feature_start + 1))
    end
    return fractions
end

"""
    coverage(genome, data::MethylationData, feature; filter_zeros = false)

Given single-base methylation calls, score each `feature`-type feature of
`genome` by them. Returns a `Dict` mapping scaffold name to its vector of mean
per-base levels in `[0, 1]`, on the same scale as the [`BedData`](@ref) method;
scaffolds absent from `data` are omitted.

**NOTE:** a feature's score is the summed methylation fraction over its whole
length, so **bases with no call count as zero** and the score reflects
methylation level and cytosine density together. Strand and context are ignored.
"""
function coverage(
    genome::Genome,
    data::MethylationData,
    feature::Union{AbstractString,Symbol};
    filter_zeros::Bool = false,
)::Dict{String,Vector{Float64}}
    scaffolds = Dict{String,Vector{Float64}}()

    for (scaffold_name, tree) in get_feature(genome, feature)
        haskey(data, scaffold_name) || continue
        mean_levels = _mean_levels(data[scaffold_name], tree)
        filter_zeros && filter!(!iszero, mean_levels)
        scaffolds[scaffold_name] = mean_levels
    end
    return scaffolds
end

"""
Given one scaffold's calls and a tree of its features, score each feature by its
summed methylation fraction over its length. Returns the scores in tree order.

**NOTE:** `MethylationData` types its columns abstractly, so this loop has to be
its own function; inlined into the caller it dispatches on every call.
"""
function _mean_levels(calls, tree)
    mean_levels = sizehint!(Float64[], length(tree))
    for interval in tree
        total_fraction = 0.0
        for call in find_calls_in_range(calls, interval.first, interval.last)
            fraction = meth_fraction(call)
            # `meth_fraction` is NaN for a site with no coverage at all.
            isnan(fraction) || (total_fraction += fraction)
        end
        push!(mean_levels, total_fraction / (Int(interval.last) - Int(interval.first) + 1))
    end
    return mean_levels
end

#= Density estimates =#

"""
Given per-scaffold score vectors, fit a kernel density estimate to each.
Returns a `Dict` mapping scaffold name to its `UnivariateKDE`, or to `nothing`
where there was nothing to fit.
"""
_kde_by_scaffold(by_scaffold::Dict{String,Vector{Float64}}) =
    Dict{String,Union{Nothing,UnivariateKDE}}(
        name => isempty(scores) ? nothing : KernelDensity.kde(scores) for
        (name, scores) in by_scaffold
    )

"""
    kde(data::BedData, feature; filter_zeros = false)

Given BED intervals, estimate the distribution of the per-feature coverage
fractions [`coverage`](@ref) scores them at. Returns a `Dict` mapping scaffold
name to a `UnivariateKDE`, or to `nothing` where there was nothing to fit.
"""
kde(data::BedData, feature::Union{AbstractString,Symbol}; filter_zeros::Bool = false) =
    _kde_by_scaffold(coverage(data, feature; filter_zeros = filter_zeros))

"""
    kde(genome, data::MethylationData, feature; filter_zeros = false)

Given methylation calls, estimate the distribution of the per-feature mean
levels [`coverage`](@ref) scores them at. Returns a `Dict` mapping scaffold name
to a `UnivariateKDE`, or to `nothing` where there was nothing to fit.
"""
kde(
    genome::Genome,
    data::MethylationData,
    feature::Union{AbstractString,Symbol};
    filter_zeros::Bool = false,
) = _kde_by_scaffold(coverage(genome, data, feature; filter_zeros = filter_zeros))

"""
    kde(data::TabularData; filter_zeros = false, transform = identity)

Given a table, estimate the distribution of every value in it after applying
`transform`. Returns a `UnivariateKDE`, or `nothing` when nothing is left to
fit. Non-finite values are dropped, as are zeros when `filter_zeros = true`.
"""
function kde(data::TabularData; filter_zeros::Bool = false, transform::Function = identity)
    flat = [transform(value) for value in data.table]
    filter!(value -> isfinite(value) && !(filter_zeros && iszero(value)), flat)
    return isempty(flat) ? nothing : KernelDensity.kde(flat)
end

#= Quantile binning =#

"""
Given the sorted quantile `edges` (length `n_bins + 1`), bin `value`. Returns
its 1-based bin; a value on an edge falls into the lower bin, and anything at or
above the top edge into the last one.
"""
_quantile_bin(edges::AbstractVector, value::Real, n_bins::Int) =
    min(searchsortedfirst(view(edges, 2:lastindex(edges)), value), n_bins)

"""
Given the arguments the rank-based `quantiles` methods share, validate them.
Returns `nothing`; `noun` names what `ranking` selects, for the error message.
"""
function _check_ranking(n_bins::Int, ranking::Vector{String}, noun::String)
    n_bins >= 1 ||
        throw(ArgumentError("`quantiles` must be a positive integer (got $n_bins)"))
    isempty(ranking) && throw(ArgumentError("`ranking` must name at least one $noun"))
    return nothing
end

"""
Given ranking keys — tuples of ranking values with the original row index last —
sort them and cut the ranking into `n_bins` equal-sized (up to an off-by-one)
bins. Returns `(row, bin)` pairs in ranked order.
"""
function _ranked_bins(ranking_keys::Vector, n_bins::Int)
    sort!(ranking_keys)
    n_rows = length(ranking_keys)
    return [
        (key[end]::Int, cld(rank_pos * n_bins, n_rows)) for
        (rank_pos, key) in enumerate(ranking_keys)
    ]
end

"""
    quantiles(data::TabularData; quantiles = 4, merge = mean)

Given a table, bin each sample by a scalar summary of its row: `merge` (default
`mean`) collapses the row, and the merged values define `quantiles + 1` quantile
edges. Returns `(FeatureRecord, merged_value, quantile_index)` tuples in the
sample order of `data`, bin `1` holding the lowest values.

Each `FeatureRecord` is looked up in `data.genome` by the sample's 32-bit
metadata index; unmatched samples and unresolvable features are skipped.
"""
function quantiles(data::TabularData; quantiles::Int = 4, merge = mean)
    quantiles >= 1 ||
        throw(ArgumentError("`quantiles` must be a positive integer (got $quantiles)"))

    # Collapse each matched sample's row to a scalar, remembering its metadata index.
    indices = UInt32[]
    merged = Float64[]
    for (row, sample) in enumerate(data.samples)
        isnothing(sample) && continue
        push!(indices, Reference.parse_index(sample[2].value))
        push!(merged, Float64(merge(data.table[row, :])))
    end

    result = Tuple{FeatureRecord,Float64,Int}[]
    isempty(merged) && return result

    # `quantiles + 1` edges spanning the observed range of merged values.
    edges = quantile(merged, range(0, 1; length = quantiles + 1))

    # One genome walk for every index at once; a lookup per index would be
    # O(rows * features).
    records = data.genome[indices]

    for (meta_index, value) in zip(indices, merged)
        record = get(records, meta_index, nothing)
        isnothing(record) && continue
        push!(result, (record, value, _quantile_bin(edges, value, quantiles)))
    end

    return result
end

"""
    quantile_map(data::TabularData; quantiles = 4, merge = mean)

Given a table, bin its features as the value-based [`quantiles`](@ref) does.
Returns a `feature ID => quantile` `Dict` (1 = lowest), the shape
[`quantile_profiles`](@ref) and [`values_by_quantile`](@ref) take.

**NOTE:** a feature absent from `data` gets no entry; treat a missing key as
unranked, not as quantile 0.
"""
function quantile_map(data::TabularData; quantiles::Int = 4, merge = mean)
    # The keyword shadows the function, so the function is reached through the module.
    binned = Exploration.quantiles(data; quantiles = quantiles, merge = merge)
    return Dict{String,Int}(record.id => bin for (record, _, bin) in binned)
end

"""
    quantiles(data::TabularData, ranking::Vector{String}; quantiles::Int = 4)

Given a table and the variables to rank its samples by — the first primary, each
later one breaking ties in the one before it, original sample order last — cut
that ranking into `quantiles` equal-sized (up to an off-by-one) bins. Returns
`(FeatureRecord, quantile_index)` tuples in ranked order.

**NOTE:** samples whose feature does not resolve are skipped from the result but
still occupy a rank position, and so still affect bin sizing.
"""
function quantiles(data::TabularData, ranking::Vector{String}; quantiles::Int = 4)
    _check_ranking(quantiles, ranking, "variable")

    columns = map(ranking) do name
        column = findfirst(==(name), data.variables)
        isnothing(column) && throw(ArgumentError("Unknown ranking variable: \"$name\""))
        column
    end

    # Matched samples only; the row index itself is the final tie-break.
    rows = findall(!isnothing, data.samples)
    isempty(rows) && return Tuple{FeatureRecord,Int}[]
    ranked = _ranked_bins(
        [(Tuple(data.table[row, c] for c in columns)..., row) for row in rows],
        quantiles,
    )

    # Resolve every ranked sample's feature in one genome walk; a lookup per rank
    # position would be O(rows * features).
    meta_indices =
        UInt32[Reference.parse_index(data.samples[row][2].value) for (row, _) in ranked]
    records = data.genome[meta_indices]

    result = Tuple{FeatureRecord,Int}[]
    sizehint!(result, length(ranked))
    for (meta_index, (_, bin)) in zip(meta_indices, ranked)
        record = get(records, meta_index, nothing)
        isnothing(record) || push!(result, (record, bin))
    end
    return result
end

"""
    quantiles(pairs::DataFrame, ranking::Vector{String}; quantiles::Int = 4) -> DataFrame

Given a paralog-pair table (shaped like `ParalogGroup`'s constructor input, or
`rbh`'s output) and the columns to rank its rows by — the first primary, each
later one breaking ties in the one before it, original row order last — cut that
ranking into `quantiles` equal-sized (up to an off-by-one) bins. Returns `pairs`
with a 1-based `"quantile"` column appended; row order is unchanged.
"""
function quantiles(pairs::DataFrame, ranking::Vector{String}; quantiles::Int = 4)
    _check_ranking(quantiles, ranking, "column")
    for name in ranking
        name in names(pairs) || throw(ArgumentError("Unknown ranking column: \"$name\""))
    end

    n_rows = nrow(pairs)
    bins = Vector{Int}(undef, n_rows)
    if n_rows > 0
        ranked = _ranked_bins(
            [(Tuple(pairs[row, name] for name in ranking)..., row) for row = 1:n_rows],
            quantiles,
        )
        for (row, bin) in ranked
            bins[row] = bin
        end
    end

    result = copy(pairs)
    result.quantile = bins
    return result
end

#= Genome-wide coverage frequency =#

"""
Given a measurement count, pick the narrowest element type that can hold it.
Returns `UInt8` up to 255 measurements and `UInt16` up to 65535; more is an
error.
"""
function _frequency_eltype(n_measurements::Int)
    n_measurements <= typemax(UInt8) && return UInt8
    n_measurements <= typemax(UInt16) && return UInt16
    error(
        "calculate_frequency supports at most $(Int(typemax(UInt16))) BedData measurements (received $n_measurements)",
    )
end

"""
Given a set of measurements, list every scaffold at least one of them covers.
Returns the names as a `Vector`, which `Threads.@threads` needs in place of a
`Set`.
"""
function _measured_scaffolds(measurements::Vector{BedData})
    scaffold_names = String[]
    seen = Set{String}()
    for measurement in measurements, name in keys(measurement.scaffolds)
        name in seen || (push!(seen, name); push!(scaffold_names, name))
    end
    return scaffold_names
end

"""
Given one scaffold, collect the measurements' segment boundaries over it.
Returns `(events, scaffold_length)`, the events a sorted difference array of
`(position, delta)`: `+1` where a segment starts, `-1` just past its end.

`merge` merges the intervals within a measurement first, so that it contributes
at most 1 to a base.
"""
function _coverage_events(measurements::Vector{BedData}, name::String, merge::Bool)
    events = Tuple{Int,Int}[]
    scaffold_length = 0

    for measurement in measurements
        tree = get(measurement.scaffolds, name, nothing)
        isnothing(tree) && continue
        segments =
            merge ? merge_segments(tree) : [(Int(iv.first), Int(iv.last)) for iv in tree]
        for (start_pos, end_pos) in segments
            push!(events, (start_pos, 1))
            push!(events, (end_pos + 1, -1))
            scaffold_length = max(scaffold_length, end_pos)
        end
    end
    return sort!(events), scaffold_length
end

"""
Given a scaffold's sorted difference array, call `visit(first_base, last_base,
depth)` on each stretch of equal, nonzero depth, in order.
"""
function _each_covered_run(visit::V, events::Vector{Tuple{Int,Int}}) where {V}
    depth = 0
    event = 1
    n_events = length(events)

    while event <= n_events
        position = events[event][1]
        while event <= n_events && events[event][1] == position
            depth += events[event][2]
            event += 1
        end
        # The final breakpoint always closes the last segment (depth 0).
        depth > 0 && event <= n_events && visit(position, events[event][1] - 1, depth)
    end
    return nothing
end

"""
Given a scaffold's difference array, sweep its breakpoints in order. Returns a
`SparseVector{T}` holding, for every covered base, how many measurements cover
it.
"""
function _sweep_events(
    events::Vector{Tuple{Int,Int}},
    scaffold_length::Int,
    ::Type{T},
) where {T}
    n_covered = Ref(0)
    _each_covered_run(events) do first_base, last_base, _
        n_covered[] += last_base - first_base + 1
    end
    indices, counts = Vector{Int}(undef, n_covered[]), Vector{T}(undef, n_covered[])
    filled = Ref(0)
    _each_covered_run(events) do first_base, last_base, depth
        entries = (filled[]+1):(filled[]+last_base-first_base+1)
        indices[entries] .= first_base:last_base
        counts[entries] .= T(depth)
        filled[] = last(entries)
    end
    # Already ascending and unique, which `sparsevec` would sort and copy to ensure.
    return SparseVector(scaffold_length, indices, counts)
end

"""
    calculate_frequency(measurements; merge = true)

Given a set of `BedData` measurements, count how many of them cover each base of
the genome. Returns a `Dict` mapping scaffold name to a `SparseVector` of
per-base frequencies, as long as the largest interval end seen on that scaffold.

`merge = true` (the default) merges the overlapping intervals *within* one
measurement first, capping the result at the measurement count; set it to
`false` for already-disjoint intervals (e.g. ChIP-seq peak calls), which then
stack.
"""
function calculate_frequency(measurements::Vector{BedData}; merge::Bool = true)
    T = _frequency_eltype(length(measurements))
    scaffold_names = _measured_scaffolds(measurements)

    # Pre-populate every key so the parallel loop only overwrites existing
    # entries. Inserting new keys concurrently would race on the Dict's internal
    # structure; overwriting the value of an existing key does not.
    genome =
        Dict{String,SparseVector{T,Int}}(name => spzeros(T, 0) for name in scaffold_names)

    Threads.@threads for name in scaffold_names
        events, scaffold_length = _coverage_events(measurements, name, merge)
        isempty(events) || (genome[name] = _sweep_events(events, scaffold_length, T))
    end

    return genome
end

"""
Per-feature, per-base coverage counts across a set of `BedData` measurements,
together with the number of measurements (`n`) they were computed from.

`features` maps a feature ID to a `SparseVector{UInt32}` of raw overlap counts —
one entry per base of the (flanked) feature, oriented in the direction of
transcription (index 1 is the feature's 5' end). Dividing a count by `n` gives
the fraction of measurements covering that base.
"""
struct FeatureFrequency
    n::Int
    features::Dict{String,SparseVector{UInt32,Int}}
end

"""
Given `scaffold_features(name, tree)`, which builds a `feature ID => value` `Dict`
of `V` for one scaffold's `feature`-type features, run it for every scaffold of
`genome` on its own task. Returns the merged `Dict`, folded in scaffold order so
the result does not depend on scheduling.
"""
function _by_scaffold(scaffold_features::F, genome::Genome, feature, ::Type{V}) where {F,V}
    tasks = [
        Threads.@spawn(scaffold_features(name, tree)) for
        (name, tree) in get_feature(genome, feature)
    ]
    return foldl(merge!, fetch.(tasks); init = Dict{String,V}())
end

"""
Given a scaffold's covered bases (ascending) and their counts, cut out one padded
region. Returns it as a `SparseVector` indexed from the feature's 5' end.
"""
function _region_counts(
    base_indices::AbstractVector,
    base_counts::AbstractVector,
    region_start::Int,
    region_end::Int,
    negative::Bool,
)
    inside =
        searchsortedfirst(base_indices, region_start):searchsortedlast(
            base_indices,
            region_end,
        )
    # Read 3' to 5' on the negative strand, so the region indices still ascend.
    entries = negative ? reverse(inside) : inside
    return SparseVector(
        region_end - region_start + 1,
        Int[
            _region_index(base_indices[e], region_start, region_end, negative) for
            e in entries
        ],
        UInt32[base_counts[e] for e in entries],
    )
end

"""
    feature_frequency(genome, feature, frequency, n; flank = 500)

Given a per-base `frequency` dictionary (as [`calculate_frequency`](@ref)
returns), project it onto every `feature`-type feature of `genome`. Returns a
[`FeatureFrequency`](@ref) carrying the measurement count `n`, so that per-base
frequencies can be recovered by division.

Each feature holds the padded region `[first - flank, last + flank]`, re-indexed
from 1 and reversed on the negative strand so index 1 is its 5' end. Features
whose metadata ID cannot be resolved are skipped.
"""
function feature_frequency(
    genome::Genome,
    feature::Union{AbstractString,Symbol},
    frequency::AbstractDict{String,<:AbstractVector},
    n::Integer;
    flank::Integer = 500,
)
    features =
        _by_scaffold(genome, feature, SparseVector{UInt32,Int}) do scaffold_name, tree
            counts = get(frequency, scaffold_name, nothing)
            # Nonzero (base, count) pairs for this scaffold, ascending by position.
            base_indices, base_counts =
                isnothing(counts) ? (Int[], UInt32[]) :
                (SparseArrays.nonzeroinds(counts), nonzeros(counts))
            scaffold_features = Dict{String,SparseVector{UInt32,Int}}()

            for interval in tree
                region = _feature_region(genome, interval, flank; clip = true)
                isnothing(region) && continue
                feature_id, negative, region_start, region_end = region
                scaffold_features[feature_id] = _region_counts(
                    base_indices,
                    base_counts,
                    region_start,
                    region_end,
                    negative,
                )
            end
            scaffold_features
        end

    return FeatureFrequency(n, features)
end

#= Per-feature methylation levels =#

"""
Minimum read depth a call must have to enter a methylation profile. Shallow
sites carry a level that is mostly sampling noise — a 1-read site reads as 0% or
100% — so they are dropped rather than weighted down.
"""
const DEFAULT_MIN_DEPTH = UInt32(5)

"""
    weight_of(depth, weight_transform)

Given a read depth, turn it into the statistical weight the profile functions
give it. Returns `weight_transform(depth)` as a `Float64`, throwing an
`ArgumentError` for a weight that is negative or not finite.

**NOTE:** a transform may legitimately return `0` — `log(1) == 0` — which drops
that observation; prefer `log1p` over `log` unless that is what you want.
"""
@inline function weight_of(depth::Real, weight_transform)
    weight = Float64(weight_transform(Float64(depth)))
    (isfinite(weight) && weight >= 0) || throw(
        ArgumentError(
            "`weight_transform` returned $weight for depth $depth; weights must be finite and non-negative",
        ),
    )
    return weight
end

"""
One feature's measured bases over a flanked region `region_length` bases long,
oriented in the direction of transcription (base 1 is the 5' end): parallel
`bases` (ascending), depth-weighted `levels` in `[0, 1]` and total-depth
`weights`. `fl[base]` reads one base as `(level, weight)`.

**NOTE:** only measured bases are stored — that is what tells a base measured at
0% from one with no cytosine — so an unmeasured base reads as `(0, 0)`.
"""
struct FeatureLevels
    region_length::Int
    bases::Vector{Int32}
    levels::Vector{Float32}
    weights::Vector{UInt32}
end

"""
Given a region's per-base `levels` and `weights` as `SparseVector`s, keep the
bases with a nonzero weight. Returns their [`FeatureLevels`](@ref).
"""
function FeatureLevels(levels::SparseVector, weights::SparseVector)
    bases, depths = findnz(weights)
    measured = findall(!iszero, depths)
    return FeatureLevels(
        length(weights),
        Int32.(bases[measured]),
        Float32[levels[base] for base in bases[measured]],
        UInt32.(depths[measured]),
    )
end

Base.length(feature_levels::FeatureLevels) = feature_levels.region_length

function Base.getindex(feature_levels::FeatureLevels, base::Integer)
    entry = searchsortedfirst(feature_levels.bases, base)
    (entry <= length(feature_levels.bases) && feature_levels.bases[entry] == base) ||
        return (level = 0.0f0, weight = UInt32(0))
    return (level = feature_levels.levels[entry], weight = feature_levels.weights[entry])
end

"""
Given a range of region bases, locate the measured ones inside it. Returns the
range of entries of `feature_levels.bases` that fall there.
"""
_entries_within(feature_levels::FeatureLevels, bases::AbstractUnitRange) =
    searchsortedfirst(feature_levels.bases, first(bases)):searchsortedlast(
        feature_levels.bases,
        last(bases),
    )

"""
One feature's region as runs of equal level, for dense signals where per-base
[`FeatureLevels`](@ref) would cost too much (mappability: every base measured).
Run `k` covers region indices `starts[k]:stops[k]` (ascending, strand-oriented
like `FeatureLevels`) at `levels[k]` with weight `weights[k]` per base.
"""
struct FeatureRuns
    region_length::Int
    starts::Vector{Int32}
    stops::Vector{Int32}
    levels::Vector{Float32}
    weights::Vector{UInt32}
end

Base.length(feature_runs::FeatureRuns) = feature_runs.region_length

"""
Given a `FeatureRuns`, expand it to one entry per base. Returns the equivalent
[`FeatureLevels`](@ref).
"""
function FeatureLevels(feature_runs::FeatureRuns)
    spans = map((start, stop) -> start:stop, feature_runs.starts, feature_runs.stops)
    return FeatureLevels(
        feature_runs.region_length,
        reduce(vcat, collect.(spans); init = Int32[]),
        reduce(vcat, fill.(feature_runs.levels, length.(spans)); init = Float32[]),
        reduce(vcat, fill.(feature_runs.weights, length.(spans)); init = UInt32[]),
    )
end

"""
Given a `FeatureLevels` or `FeatureRuns`, iterate its measured bases as
`(base, level, weight)`, ascending. The one place the two layouts differ for
[`gene_profile`](@ref) and the window summaries.
"""
_base_entries(feature_levels::FeatureLevels) =
    zip(feature_levels.bases, feature_levels.levels, feature_levels.weights)

_base_entries(feature_runs::FeatureRuns) = (
    (base, level, weight) for (start, stop, level, weight) in zip(
        feature_runs.starts,
        feature_runs.stops,
        feature_runs.levels,
        feature_runs.weights,
    ) for base = start:stop
)

"""
Given a feature's levels and a range of region indices, total the measured bases
there. Returns `(weighted, weight)`: the sum of `level * weight` and of `weight`.
"""
function _window_totals(feature_levels::FeatureLevels, positions::AbstractUnitRange)
    weighted_total, weight_total = 0.0, 0.0
    for entry in _entries_within(feature_levels, positions)
        weight = Float64(feature_levels.weights[entry])
        weighted_total += feature_levels.levels[entry] * weight
        weight_total += weight
    end
    return (weighted_total, weight_total)
end

function _window_totals(feature_runs::FeatureRuns, positions::AbstractUnitRange)
    weighted_total, weight_total = 0.0, 0.0
    first_run = searchsortedfirst(feature_runs.stops, first(positions))
    last_run = searchsortedlast(feature_runs.starts, last(positions))
    for run = first_run:last_run
        weight = Float64(feature_runs.weights[run])
        # Per base, as `FeatureLevels` would add them, so the two agree exactly.
        for _ =
                max(feature_runs.starts[run], first(positions)):min(
                    feature_runs.stops[run],
                    last(positions),
                )

            weighted_total += feature_runs.levels[run] * weight
            weight_total += weight
        end
    end
    return (weighted_total, weight_total)
end

"""
Per-feature levels — each base a value with a weight behind it, unmeasured bases
absent — as opposed to a [`FeatureFrequency`](@ref)'s overlap counts. Subtypes
hold them in `features`, a `gene ID => FeatureLevels` or `=> FeatureRuns`
`Dict`; `mean_gene_profile`, `quantile_profiles`, `tss_window` and `body_mean`
work on any of them.
"""
abstract type LevelFrequency end

"""
Per-feature, per-base methylation levels, together with the filters they were
built under.

The methylation counterpart of [`FeatureFrequency`](@ref), kept separate because
the two carry different quantities: `FeatureFrequency` holds overlap *counts* to
be divided by a measurement count, whereas this holds a *level* per base plus
the depth it rests on, and must distinguish an unmeasured base from one measured
at zero.
"""
struct MethylationFrequency <: LevelFrequency
    min_depth::UInt32
    context::Union{Nothing,UInt8}
    features::Dict{String,FeatureLevels}
end

"""
Given the calls over one region, pool them per base. Returns the region's
[`FeatureLevels`](@ref), several calls on one base — the two strands of a CpG,
say — combining in proportion to their depths.

Calls shallower than `min_depth`, or outside `context` when one is given, are
dropped.
"""
function _region_levels(
    region_calls,
    region_start::Int,
    region_end::Int,
    negative::Bool,
    min_depth::UInt32,
    context::Union{Nothing,UInt8},
)
    indices = sizehint!(Int32[], length(region_calls))
    level_values = sizehint!(Float32[], length(region_calls))
    weight_values = sizehint!(UInt32[], length(region_calls))

    # Calls are position-sorted, so the (rare) several calls sharing a base form
    # one contiguous run.
    index = 1
    n_calls = length(region_calls)
    while index <= n_calls
        position = region_calls.pos[index]
        weighted_fraction = 0.0
        depth_total = 0

        while index <= n_calls && region_calls.pos[index] == position
            call = region_calls[index]
            index += 1
            depth = get_depth(call)
            depth < min_depth && continue
            isnothing(context) || get_context(call) == context || continue
            fraction = meth_fraction(call)
            isnan(fraction) && continue
            # Always linear in depth: this pools reads at one cytosine back into
            # that cytosine's own methylation fraction, which only comes out
            # right weighted by read count.
            weighted_fraction += fraction * Int(depth)
            depth_total += Int(depth)
        end
        depth_total == 0 && continue

        push!(indices, _region_index(position, region_start, region_end, negative))
        push!(level_values, Float32(weighted_fraction / depth_total))
        push!(weight_values, UInt32(min(depth_total, Int(typemax(UInt32)))))
    end
    # Calls run in genomic order, so a negative-strand region was filled 3' first.
    negative && foreach(reverse!, (indices, level_values, weight_values))
    return FeatureLevels(
        region_end - region_start + 1,
        indices,
        level_values,
        weight_values,
    )
end

"""
    feature_frequency(genome, feature, data::MethylationData; flank = 500,
                      min_depth = DEFAULT_MIN_DEPTH, context = CTX_CPG)

Given single-base methylation calls, project them onto every `feature`-type
feature of `genome`. Returns a [`MethylationFrequency`](@ref) holding each
feature's padded region `[first - flank, last + flank]`, re-indexed from 1 and
reversed on the negative strand.

**NOTE:** unlike the [`BedData`](@ref) pipeline the region is *not* clipped at
the scaffold start, so index `flank + 1` is the feature's first base for every
feature.
"""
function feature_frequency(
    genome::Genome,
    feature::Union{AbstractString,Symbol},
    data::MethylationData;
    flank::Integer = 500,
    min_depth::Integer = DEFAULT_MIN_DEPTH,
    context::Union{Nothing,Integer} = CTX_CPG,
)
    min_depth_bits = UInt32(min_depth)
    context_bits = isnothing(context) ? nothing : UInt8(context)
    features = _by_scaffold(genome, feature, FeatureLevels) do scaffold_name, tree
        haskey(data, scaffold_name) || return Dict{String,FeatureLevels}()
        calls = data[scaffold_name]
        _scaffold_levels(genome, tree, calls, flank, min_depth_bits, context_bits)
    end

    return MethylationFrequency(min_depth_bits, context_bits, features)
end

"""
Given one scaffold's features and calls, build each feature's
[`FeatureLevels`](@ref). Returns them by feature ID. Its own function so that it
specializes on `calls`, which `MethylationData` types abstractly.
"""
function _scaffold_levels(genome, tree, calls, flank, min_depth, context)
    scaffold_levels = Dict{String,FeatureLevels}()
    for interval in tree
        region = _feature_region(genome, interval, flank; clip = false)
        isnothing(region) && continue
        feature_id, negative, region_start, region_end = region
        scaffold_levels[feature_id] = _region_levels(
            find_calls_in_range(calls, max(1, region_start), region_end),
            region_start,
            region_end,
            negative,
            min_depth,
            context,
        )
    end
    return scaffold_levels
end

"""
Per-feature mappability as [`FeatureRuns`](@ref): one channel's `metric` per base
(`levels`) with `n_simulated` as the weight, plus the `channel` and `metric`.
"""
struct MappabilityFrequency <: LevelFrequency
    channel::MappabilityChannel
    metric::Symbol
    features::Dict{String,FeatureRuns}
end

"""
Given the runs overlapping a region and the metric to take from them, clip them
to the region. Returns its [`FeatureRuns`](@ref), strand-oriented, skipping runs
whose metric is not finite.
"""
function _region_runs(
    runs,
    region_start::Int,
    region_end::Int,
    negative::Bool,
    value_of::V,
) where {V}
    starts, stops = Int32[], Int32[]
    levels, weights = Float32[], UInt32[]
    for run in runs
        level = value_of(run)
        isfinite(level) || continue
        first_index = _region_index(
            max(Int(run.start), region_start),
            region_start,
            region_end,
            negative,
        )
        last_index = _region_index(
            min(Int(run.stop), region_end),
            region_start,
            region_end,
            negative,
        )
        push!(starts, min(first_index, last_index))
        push!(stops, max(first_index, last_index))
        push!(levels, level)
        push!(weights, UInt32(run.n_simulated))
    end
    negative && foreach(reverse!, (starts, stops, levels, weights))
    return FeatureRuns(region_end - region_start + 1, starts, stops, levels, weights)
end

"""
    feature_frequency(genome, feature, data::MappabilityData; flank = 500,
                      metric = :map_back)

Given one mappability channel, project it onto every `feature`-type feature of
`genome`. Returns a [`MappabilityFrequency`](@ref) of each feature's padded,
strand-oriented region, unclipped like the methylation method; `metric` is
`:map_back`, `:ectopic_rate` or `:log2_ratio`.
"""
function feature_frequency(
    genome::Genome,
    feature::Union{AbstractString,Symbol},
    data::MappabilityData;
    flank::Integer = 500,
    metric::Symbol = :map_back,
)
    value_of = metric_function(metric, data.pseudocount)
    features = _by_scaffold(genome, feature, FeatureRuns) do scaffold_name, tree
        scaffold_runs = Dict{String,FeatureRuns}()
        haskey(data, scaffold_name) || return scaffold_runs
        runs = data[scaffold_name]
        for interval in tree
            region = _feature_region(genome, interval, flank; clip = false)
            isnothing(region) && continue
            feature_id, negative, region_start, region_end = region
            scaffold_runs[feature_id] = _region_runs(
                runs_in_range(runs, max(1, region_start), region_end),
                region_start,
                region_end,
                negative,
                value_of,
            )
        end
        scaffold_runs
    end
    return MappabilityFrequency(data.channel, metric, features)
end

"""
Given channels for one `(L, F)`, check they run from MAPQ cutoff 0 upwards with
no repeats. Returns their cutoffs, or throws an `ArgumentError`.
"""
function _check_recall_channels(channels)
    isempty(channels) && throw(ArgumentError("`channels` must be non-empty"))
    cutoffs = [data.channel.mapq_cutoff for data in channels]
    (issorted(cutoffs) && allunique(cutoffs) && first(cutoffs) == 0) ||
        throw(ArgumentError("channels must run from MAPQ cutoff 0 upwards, got $cutoffs"))
    allequal([(data.channel.L, data.channel.F) for data in channels]) || throw(ArgumentError("channels must share one L and F"))
    return cutoffs
end

"""
Given MAPQ cutoffs, weigh the band from each cutoff up to the next. Returns one
weight per band: [`mapq_confidence`](@ref) of the band's lowest MAPQ with
`bound = :lower`, of the next cutoff up (1 for the top band) with `:upper`.
"""
function _band_weights(cutoffs::AbstractVector{<:Integer}, bound::Symbol)
    bound === :lower && return mapq_confidence.(cutoffs)
    bound === :upper && return [mapq_confidence.(cutoffs[2:end]); 1.0]
    throw(ArgumentError("`bound` must be :lower or :upper"))
end

"""
Given each channel's `(n_simulated, n_correct, n_ectopic)` over one span (as
`expand_counts` returns, cutoffs ascending) and the band weights, total the
weighted correct fragments per base. Returns a `Vector{Float64}`.
"""
function _weighted_correct(counts, band_weights)
    weighted = zeros(Float64, length(first(counts)[1]))
    for band in eachindex(counts)
        correct = counts[band][2]
        above = band < length(counts) ? counts[band+1][2] : nothing
        for offset in eachindex(weighted)
            # Correct at this cutoff but not at the next: the fragments in this band.
            in_band = Int(correct[offset]) - (isnothing(above) ? 0 : Int(above[offset]))
            weighted[offset] += band_weights[band] * in_band
        end
    end
    return weighted
end

"""
Given each channel's runs over one region and the band weights, score each
measured base as weighted correct fragments over `n_simulated`. Returns the
region's [`FeatureRuns`](@ref), strand-oriented, weighted by `n_simulated`, with
equal neighbours sharing a run.
"""
function _weighted_recall_runs(
    channel_runs,
    band_weights,
    region_start::Int,
    region_end::Int,
    negative::Bool,
)
    first_base = max(1, region_start)
    counts = [expand_counts(runs, first_base, region_end) for runs in channel_runs]
    simulated = first(counts)[1]
    weighted = _weighted_correct(counts, band_weights)

    starts, stops, levels, weights = Int[], Int[], Float32[], UInt32[]
    for (offset, n_simulated) in enumerate(simulated)
        n_simulated == 0 && continue
        base = first_base + offset - 1
        level = Float32(weighted[offset] / n_simulated)
        if !isempty(stops) &&
           stops[end] == base - 1 &&
           levels[end] == level &&
           weights[end] == n_simulated
            stops[end] = base
        else
            push!(starts, base)
            push!(stops, base)
            push!(levels, level)
            push!(weights, n_simulated)
        end
    end
    # A run's genomic stop is its region start on the negative strand.
    to_region(bases) = _region_index.(bases, region_start, region_end, negative)
    region_starts, region_stops =
        negative ? (to_region(stops), to_region(starts)) :
        (to_region(starts), to_region(stops))
    negative && foreach(reverse!, (region_starts, region_stops, levels, weights))
    return FeatureRuns(
        region_end - region_start + 1,
        region_starts,
        region_stops,
        levels,
        weights,
    )
end

"""
    mapq_weighted_recall(genome, feature, channels; flank = 500, bound = :lower,
                         features = nothing)

Given one `(L, F)` at several MAPQ cutoffs from 0 up, score each base of every
`feature`'s padded, strand-oriented region: correct fragments, each counting
[`mapq_confidence`](@ref) of its MAPQ, over `n_simulated`. Returns a
[`MappabilityFrequency`](@ref), limited to the IDs in `features` when given.

**NOTE:** a MAPQ is known only by band between cutoffs. `bound = :lower` counts a
band at its lowest MAPQ, `:upper` at the next cutoff (1 for the top band).
"""
function mapq_weighted_recall(
    genome::Genome,
    feature::Union{AbstractString,Symbol},
    channels::AbstractVector{<:MappabilityData};
    flank::Integer = 500,
    bound::Symbol = :lower,
    features = nothing,
)
    band_weights = _band_weights(_check_recall_channels(channels), bound)
    recall = _by_scaffold(genome, feature, FeatureRuns) do scaffold_name, tree
        scaffold_runs = Dict{String,FeatureRuns}()
        all(data -> haskey(data, scaffold_name), channels) || return scaffold_runs
        for interval in tree
            region = _feature_region(genome, interval, flank; clip = false)
            isnothing(region) && continue
            feature_id, negative, region_start, region_end = region
            isnothing(features) || feature_id in features || continue
            channel_runs = [
                runs_in_range(data[scaffold_name], max(1, region_start), region_end) for data in channels
            ]
            scaffold_runs[feature_id] = _weighted_recall_runs(
                channel_runs,
                band_weights,
                region_start,
                region_end,
                negative,
            )
        end
        scaffold_runs
    end
    return MappabilityFrequency(first(channels).channel, :mapq_weighted_recall, recall)
end

#= Metagene profiles =#

"""
The body of one gene's per-base `counts` as frequencies, computed as they are
read: element `i` is `counts[flank + i] / n_measurements`. Interpolating over it
reads two bases per bin instead of filling a vector as long as the gene.
"""
struct _BodyFrequencies{C<:AbstractVector} <: AbstractVector{Float64}
    counts::C
    flank::Int
    n_measurements::Int
    body_length::Int
end

Base.size(body::_BodyFrequencies) = (body.body_length,)
Base.@propagate_inbounds Base.getindex(body::_BodyFrequencies, base::Int) =
    Float64(body.counts[body.flank+base]) / body.n_measurements

"""
Given a vector of per-base counts, iterate the `(position, count)` pairs that
could contribute a nonzero frequency, ascending. A `SparseVector` yields its
stored entries directly (a stored zero is harmless, only wasted work); any other
vector is scanned with its zeros skipped.
"""
_nonzero_bases(counts::SparseVector) =
    zip(SparseArrays.nonzeroinds(counts), SparseArrays.nonzeros(counts))

_nonzero_bases(counts::AbstractVector) =
    ((base, count) for (base, count) in enumerate(counts) if count != 0)

"""
Given base `base` of a `2 * flank + body_length` region, find its slot in a
`2 * flank + body_bins` profile. Returns `0` for a base inside the body, which
each caller then reduces its own way; the flanks stay per base.
"""
@inline function _flank_slot(
    base::Integer,
    flank::Integer,
    body_length::Integer,
    body_bins::Integer,
)
    base <= flank && return Int(base)
    # Past the body: shift by however much the body shrank.
    base > flank + body_length && return Int(base) - Int(body_length) + Int(body_bins)
    return 0
end

"""
    gene_profile(counts, n_measurements; flank = 500, body_bins = 100)

Given one feature's per-base overlap `counts` — `flank` bp upstream, the body,
then `flank` bp downstream — reduce them to a frequency profile. Returns a
vector of length `2 * flank + body_bins`, the flanks per base and the body
interpolated onto `body_bins` evenly spaced points, every value divided by
`n_measurements`; or `nothing` when `counts` is shorter than `2 * flank + 2`.

**NOTE:** a position with no count takes `0.0 / n_measurements`, which is `NaN`
rather than `0.0` when `n_measurements` is `0`.
"""
function gene_profile(
    counts::AbstractVector,
    n_measurements::Integer;
    flank::Integer = 500,
    body_bins::Integer = 100,
)
    length(counts) < 2 * flank + 2 && return nothing
    profile = Vector{Float64}(undef, 2 * flank + body_bins)
    return _count_profile!(profile, counts, n_measurements, flank, body_bins)
end

"""
Given a `profile` buffer of length `2 * flank + body_bins`, overwrite it with the
[`gene_profile`](@ref) of `counts`. Returns `profile`, so one buffer can serve
every gene.
"""
function _count_profile!(profile, counts, n_measurements, flank, body_bins)
    # Interpolating onto a single point is not defined; checked up front so a
    # feature with an empty body fails the same way as a covered one.
    body_bins >= 2 ||
        throw(ArgumentError("`body_bins` must be at least 2 (got $body_bins)"))
    fill!(profile, 0.0 / n_measurements)
    body_length = length(counts) - 2 * flank
    body_covered = false
    for (base, count) in _nonzero_bases(counts)
        slot = _flank_slot(base, flank, body_length, body_bins)
        slot == 0 ? (body_covered = true) :
        (profile[slot] = Float64(count) / n_measurements)
    end
    # An all-zero body interpolates to the fill above, whatever its length.
    body_covered || return profile

    body = _BodyFrequencies(counts, Int(flank), Int(n_measurements), body_length)
    # `interpolate!` reads `body` in place, where `interpolate` would copy it.
    interpolated =
        scale(interpolate!(body, BSpline(Linear())), range(0, 1; length = body_length))
    for (bin, point) in enumerate(range(0, 1; length = body_bins))
        profile[flank+bin] = interpolated(point)
    end
    return profile
end

"""
    gene_profile(feature_levels::Union{FeatureLevels,FeatureRuns}; flank = 500,
                 body_bins = 100, weight_by_depth = true, weight_transform = identity)

Given one feature's per-base levels (methylation, or mappability runs), reduce it to a profile of length
`2 * flank + body_bins`. Returns a `NamedTuple` of `levels` and `weights`, or
`nothing` when the region is shorter than `2 * flank + 2`. The body is
**binned**, not interpolated: interpolating would invent levels across the long
uncovered stretches between cytosines. See `docs/weighting.md` for the weighting.

**NOTE:** `weights[i]` is zero wherever nothing was measured, and `levels[i]` is
meaningless there; a metagene needs both (see [`mean_gene_profile`](@ref)).
"""
function gene_profile(
    feature_levels::Union{FeatureLevels,FeatureRuns};
    flank::Integer = 500,
    body_bins::Integer = 100,
    weight_by_depth::Bool = true,
    # Typed so the method specializes on it: an argument only passed on is
    # otherwise dispatched dynamically, boxing every weight.
    weight_transform::T = identity,
) where {T}
    length(feature_levels) < 2 * flank + 2 && return nothing

    profile_levels = zeros(Float64, 2 * flank + body_bins)
    profile_weights = zeros(Float64, 2 * flank + body_bins)
    _each_slot(
        feature_levels,
        flank,
        body_bins,
        weight_by_depth,
        weight_transform,
    ) do slot, level, weight
        profile_levels[slot] = level
        profile_weights[slot] = weight
    end
    return (levels = profile_levels, weights = profile_weights)
end

"""
Given one feature's levels, call `visit(slot, level, weight)` on each measured
slot of its [`gene_profile`](@ref), ascending. Allocates nothing.

**NOTE:** bases ascend, so a slot's bases are contiguous and one running total
serves every slot.
"""
function _each_slot(
    visit::V,
    feature_levels,
    flank::Integer,
    body_bins::Integer,
    weight_by_depth::Bool,
    weight_transform::T,
) where {V,T}
    body_length = length(feature_levels) - 2 * flank
    open_slot, weighted_sum, weight_sum = 0, 0.0, 0.0
    for (base, level, depth) in _base_entries(feature_levels)
        weight = weight_by_depth ? weight_of(depth, weight_transform) : 1.0
        weight == 0 && continue

        slot = _flank_slot(Int(base), flank, body_length, body_bins)
        slot == 0 && (slot = flank + cld((Int(base) - flank) * body_bins, body_length))
        if slot != open_slot
            open_slot > 0 && visit(open_slot, weighted_sum / weight_sum, weight_sum)
            open_slot, weighted_sum, weight_sum = slot, 0.0, 0.0
        end
        weighted_sum += Float64(level) * weight
        weight_sum += weight
    end
    open_slot > 0 && visit(open_slot, weighted_sum / weight_sum, weight_sum)
    return nothing
end

"""
Given per-gene coverage counts and `group_of`, which maps a gene ID to a 1-based
group (`0` skipping the gene), average each group's [`gene_profile`](@ref)s.
Returns an `n_groups × (2 * flank + body_bins)` matrix, all-zero in a row no
gene reached.
"""
function _group_profiles(
    frequency::FeatureFrequency,
    group_of::F,
    n_groups::Integer;
    flank::Integer = 500,
    body_bins::Integer = 100,
) where {F}
    # One column per group while summing, so that each gene writes contiguously.
    sums = zeros(Float64, 2 * flank + body_bins, n_groups)
    profile = Vector{Float64}(undef, 2 * flank + body_bins)
    n_genes = zeros(Int, n_groups)
    for (gene_id, counts) in frequency.features
        group = group_of(gene_id)
        (group == 0 || length(counts) < 2 * flank + 2) && continue
        _count_profile!(profile, counts, frequency.n, flank, body_bins)
        view(sums, :, group) .+= profile
        n_genes[group] += 1
    end
    return permutedims(sums) ./ max.(n_genes, 1)
end

"""
Given per-gene methylation levels and `group_of`, which maps a gene ID to a
1-based group (`0` skipping the gene), average each group's
[`gene_profile`](@ref)s by weight. Returns an `n_groups × (2 * flank + body_bins)`
matrix, `NaN` wherever no gene of the group was measured.
"""
function _group_profiles(
    frequency::LevelFrequency,
    group_of::F,
    n_groups::Integer;
    flank::Integer = 500,
    body_bins::Integer = 100,
    weight_by_depth::Bool = true,
    weight_transform::T = identity,
) where {F,T}
    # One column per group while summing, so that each gene writes contiguously.
    weighted_sums = zeros(Float64, 2 * flank + body_bins, n_groups)
    weight_totals = zeros(Float64, 2 * flank + body_bins, n_groups)

    for (gene_id, feature_levels) in frequency.features
        group = group_of(gene_id)
        (group == 0 || length(feature_levels) < 2 * flank + 2) && continue
        _each_slot(
            feature_levels,
            flank,
            body_bins,
            weight_by_depth,
            weight_transform,
        ) do slot, level, slot_weight
            # `_each_slot` already applied `weight_transform` to each base, so
            # this sum is used as-is: transforming it again would give
            # `f(Σ f(depth))`, which is not a weight on any observation.
            weight = weight_by_depth ? slot_weight : 1.0
            weighted_sums[slot, group] += level * weight
            weight_totals[slot, group] += weight
        end
    end

    return permutedims(
        map(
            (total, weight) -> weight == 0 ? NaN : total / weight,
            weighted_sums,
            weight_totals,
        ),
    )
end

"""
    mean_gene_profile(feature_frequency; exclude = Set{String}(), flank = 500,
                      body_bins = 100)

Given per-gene coverage counts, average their [`gene_profile`](@ref)s into one
metagene profile. Returns a vector of length `2 * flank + body_bins`, all-zero
when no gene qualifies; genes listed in `exclude`, or whose stored vector is too
short for a body, are skipped.
"""
mean_gene_profile(
    feature_frequency::FeatureFrequency;
    exclude = Set{String}(),
    flank::Integer = 500,
    body_bins::Integer = 100,
) = vec(
    _group_profiles(
        feature_frequency,
        gene_id -> gene_id in exclude ? 0 : 1,
        1;
        flank,
        body_bins,
    ),
)

"""
    mean_gene_profile(methylation_frequency; exclude = Set{String}(), flank = 500,
                      body_bins = 100, weight_by_depth = true,
                      weight_transform = identity)

Given per-gene methylation levels, average their [`gene_profile`](@ref)s into one
metagene profile. Returns a vector of length `2 * flank + body_bins`; genes in
`exclude`, or too short for a body, are skipped, and weighting is as in
[`gene_profile`](@ref) (see `docs/weighting.md`).

**NOTE:** each position averages only over the genes measured there, so the curve
reads as mean level among measured cytosines, not level times cytosine density;
a position no gene measured comes back as `NaN`.
"""
mean_gene_profile(
    methylation_frequency::LevelFrequency;
    exclude = Set{String}(),
    flank::Integer = 500,
    body_bins::Integer = 100,
    weight_by_depth::Bool = true,
    weight_transform = identity,
) = vec(
    _group_profiles(
        methylation_frequency,
        gene_id -> gene_id in exclude ? 0 : 1,
        1;
        flank,
        body_bins,
        weight_by_depth,
        weight_transform,
    ),
)

"""
    quantile_profiles(frequency, feature_quantile; exclude = Set{String}(),
                      n_quantiles = maximum(values(feature_quantile)), kwargs...)

Given per-gene frequencies and a `gene ID => quantile` map (1 = lowest), average
each quantile's genes into one metagene profile, exactly as
[`mean_gene_profile`](@ref) averages all of them. Returns an
`n_quantiles × (2 * flank + body_bins)` matrix; `kwargs` are that function's.

A gene missing from `feature_quantile`, or listed in `exclude` (see
[`clipped_features`](@ref)), is skipped.
"""
function quantile_profiles(
    frequency::Union{FeatureFrequency,LevelFrequency},
    feature_quantile::AbstractDict{String,<:Integer};
    exclude = Set{String}(),
    n_quantiles::Integer = maximum(values(feature_quantile); init = 0),
    kwargs...,
)
    all(bin -> 1 <= bin <= n_quantiles, values(feature_quantile)) || throw(
        ArgumentError("every quantile in `feature_quantile` must lie in 1:$n_quantiles"),
    )
    group_of(gene_id) = gene_id in exclude ? 0 : Int(get(feature_quantile, gene_id, 0))
    return _group_profiles(frequency, group_of, n_quantiles; kwargs...)
end

"""
Given a `flank`, the step `flank_bin` to pool it in and the body bin count, list
the profile slots each [`profile_matrix`](@ref) column pools. Returns a vector of
ranges: the upstream flank in `flank_bin`-base steps, each body bin on its own,
then the downstream flank.
"""
function _profile_columns(flank::Integer, flank_bin::Integer, body_bins::Integer)
    (flank_bin >= 1 && flank % flank_bin == 0) || throw(
        ArgumentError("`flank` ($flank) must be a multiple of `flank_bin` ($flank_bin)"),
    )
    flank_steps(offset) =
        [(offset+step-flank_bin+1):(offset+step) for step = flank_bin:flank_bin:flank]
    return [
        flank_steps(0)
        [slot:slot for slot = (flank+1):(flank+body_bins)]
        flank_steps(flank + body_bins)
    ]
end

"""
Given one feature's levels and the [`_profile_columns`](@ref) `columns`, reduce
its profile to one value per column, the weighted mean of the slots it pools.
Returns a `Float32` vector, `NaN` where nothing was measured, or `nothing` when
the region is too short for a profile.
"""
function _binned_profile(feature_levels, columns; flank::Integer, body_bins::Integer)
    profile = gene_profile(feature_levels; flank = flank, body_bins = body_bins)
    isnothing(profile) && return nothing
    return map(columns) do slots
        weight = sum(view(profile.weights, slots))
        weight == 0 && return NaN32
        return Float32(
            sum(view(profile.levels, slots) .* view(profile.weights, slots)) / weight,
        )
    end
end

"""
    profile_matrix(frequency, ids; flank, flank_bin, body_bins = 100,
                   exclude = Set{String}())

Given per-feature levels and an ordered list of feature `ids`, lay each profile
out as a matrix row, row `r` holding `ids[r]`: the flanks pooled into
`flank_bin`-base columns, the body bins one per column. Returns `(matrix,
n_missing)`; widen the body for display with `Plotting.stretch_body_columns`.

**NOTE:** an ID in `exclude`, absent from `frequency` or too short for a profile
keeps an all-`NaN` row, so rows stay aligned with `ids`; `n_missing` counts them.
"""
function profile_matrix(
    frequency::LevelFrequency,
    ids::AbstractVector;
    flank::Integer,
    flank_bin::Integer,
    body_bins::Integer = 100,
    exclude = Set{String}(),
)
    columns = _profile_columns(flank, flank_bin, body_bins)
    matrix = fill(NaN32, length(ids), length(columns))
    # Not a `BitVector`: threads writing neighbouring bits would race on one word.
    found = fill(false, length(ids))
    Threads.@threads for row = 1:length(ids)
        feature_id = String(ids[row])
        (feature_id in exclude || !haskey(frequency.features, feature_id)) && continue
        profile = _binned_profile(
            frequency.features[feature_id],
            columns;
            flank = flank,
            body_bins = body_bins,
        )
        isnothing(profile) && continue
        matrix[row, :] .= profile
        found[row] = true
    end
    return matrix, count(!, found)
end

"""
Given a flank and the `feature`-type features of `genome`, find those whose
padded region `[first - flank, last + flank]` runs off the start of their
scaffold. Returns their IDs as a `Set{String}`, ready to pass as `exclude`.

**NOTE:** scaffold lengths are not recorded, so a flank running off the far end
of a scaffold is not detected.
"""
function clipped_features(
    genome::Genome,
    feature::Union{AbstractString,Symbol},
    flank::Integer,
)
    clipped = Set{String}()
    for tree in values(get_feature(genome, feature)), interval in tree
        Int(interval.first) <= flank || continue
        found = Reference.feature_id(genome, interval)
        isnothing(found) || push!(clipped, found)
    end
    return clipped
end

#= TSS windows =#

"""
Given a flank and an even `window`, locate the window centred on a region's 5'
end — half in the upstream flank, half in the body. Returns its region indices,
throwing when half the window would not fit inside `flank`.
"""
function _tss_window(flank::Integer, window::Integer)
    iseven(window) || throw(ArgumentError("`window` must be even (got $window)"))
    half_window = window ÷ 2
    half_window <= flank ||
        throw(ArgumentError("window ÷ 2 ($half_window) must not exceed flank ($flank)"))
    return (flank-half_window+1):(flank+half_window)
end

"""
Given `(upstream, downstream)` base counts and `flank`, locate an asymmetric
TSS window. Returns its region indices, with the first body base included in
`downstream`.
"""
function _tss_window(flank::Integer, window::Tuple{<:Integer,<:Integer})
    upstream, downstream = window
    0 <= upstream <= flank && downstream >= 0 && upstream + downstream > 0 || throw(
        ArgumentError(
            "`window` must have 0 <= upstream <= flank and a positive total width",
        ),
    )
    return (flank-upstream+1):(flank+downstream)
end

"""
    tss_window(frequency; exclude = Set{String}(), flank = 500, window = 500)

Given per-gene frequencies, summarise each gene over an even `window` centred
on its TSS, or `(upstream, downstream)` base counts. Returns a `gene ID => value` `Dict` in `[0, 1]`:
the mean per-base frequency for a [`FeatureFrequency`](@ref), the depth-weighted
methylation fraction for a [`MethylationFrequency`](@ref).

Genes in `exclude`, and genes whose body is shorter than the downstream span, are
left out; so is a methylation gene with no measured base in the window.
"""
function tss_window(
    frequency::FeatureFrequency;
    exclude = Set{String}(),
    flank::Integer = 500,
    window = 500,
)
    positions = _tss_window(flank, window)
    summaries = Dict{String,Float64}()
    for (gene_id, counts) in frequency.features
        (gene_id in exclude || length(counts) - 2 * flank < last(positions) - flank) &&
            continue
        summaries[gene_id] =
            sum(view(counts, positions)) / (length(positions) * frequency.n)
    end
    return summaries
end

function tss_window(
    frequency::LevelFrequency;
    exclude = Set{String}(),
    flank::Integer = 500,
    window = 500,
)
    positions = _tss_window(flank, window)
    summaries = Dict{String,Float64}()
    for (gene_id, feature_levels) in frequency.features
        gene_id in exclude && continue
        length(feature_levels) - 2 * flank < last(positions) - flank && continue
        weighted_total, weight_total = _window_totals(feature_levels, positions)
        weight_total == 0 || (summaries[gene_id] = weighted_total / weight_total)
    end
    return summaries
end

"""
    body_mean(frequency::LevelFrequency; exclude = Set{String}(), flank = 500)

Given per-gene levels built with this `flank`, average each gene's body — its
region less the flanks — weighting each measured base by its weight. Returns a
`gene ID => value` `Dict`; genes in `exclude`, or with nothing measured in the
body, are left out.
"""
function body_mean(frequency::LevelFrequency; exclude = Set{String}(), flank::Integer = 500)
    summaries = Dict{String,Float64}()
    for (gene_id, feature_levels) in frequency.features
        gene_id in exclude && continue
        body = (flank+1):(length(feature_levels)-flank)
        isempty(body) && continue
        weighted_total, weight_total = _window_totals(feature_levels, body)
        weight_total == 0 || (summaries[gene_id] = weighted_total / weight_total)
    end
    return summaries
end

"""
Given a `gene ID => value` `Dict` and a `gene ID => quantile` map, pair each
value with its gene's quantile. Returns `(bins, values)` as parallel vectors,
ready for a boxplot or [`Plotting.violin_box!`](@ref); unranked genes are
dropped.
"""
function values_by_quantile(
    gene_values::AbstractDict{String,<:Real},
    feature_quantile::AbstractDict{String,<:Integer},
)
    bins = Int[]
    binned_values = Float64[]
    for (gene_id, value) in gene_values
        bin = get(feature_quantile, gene_id, 0)
        bin == 0 && continue
        push!(bins, bin)
        push!(binned_values, value)
    end
    return bins, binned_values
end

"""
Given a `gene ID => value` `Dict` and a `gene ID => rank` map, pair each value
with its gene's rank. Returns `(ranks, values)` sorted by rank, ready for
[`moving_average`](@ref); unranked genes are dropped.
"""
function values_by_rank(
    gene_values::AbstractDict{String,<:Real},
    gene_rank::AbstractDict{String,<:Integer},
)
    ranks, ranked_values = values_by_quantile(gene_values, gene_rank)
    order = sortperm(ranks)
    return ranks[order], ranked_values[order]
end

"""
Given ordered `values`, smooth each with a centred moving average over the
`half_width` values either side of it, the window shrinking at either end.
Returns a vector of the same length; non-finite values are skipped, and a window
holding none gives `NaN`.
"""
function moving_average(values::AbstractVector{<:Real}, half_width::Integer)
    half_width >= 0 ||
        throw(ArgumentError("`half_width` must be non-negative (got $half_width)"))
    finite = isfinite.(values)
    # Summing offsets from one of the values keeps the running sums small, so a
    # constant stretch averages to exactly its value instead of rounding noise.
    shift = any(finite) ? Float64(values[findfirst(finite)]) : 0.0
    sums = cumsum([0.0; ifelse.(finite, Float64.(values) .- shift, 0.0)])
    counts = cumsum([0; finite])
    n_values = length(values)
    return map(1:n_values) do index
        low, high = max(1, index - half_width), min(n_values, index + half_width)
        n_finite = counts[high+1] - counts[low]
        n_finite == 0 ? NaN : shift + (sums[high+1] - sums[low]) / n_finite
    end
end

#= Nearest intervals =#

"""
    flanking_intervals(positions, starts, stops)

Given positions and closed intervals `[starts[k], stops[k]]` on the same
sequence, sorted by `starts` (they may overlap or nest), find each position's
nearest interval on either side. Returns a NamedTuple of vectors parallel to
`positions`:

- `left_index`, `left_distance`: the interval ending closest before the position
  and `position - stop`;
- `right_index`, `right_distance`: the interval starting closest after it and
  `start - position`.

A side with no interval has index `0` and distance `typemax(Int)`. A position
inside an interval has distance `0` on both sides, and both indices name the
covering interval reaching furthest right. So `min(left_distance,
right_distance)` is the distance to the nearest interval edge, `0` inside one.
"""
function flanking_intervals(
    positions::AbstractVector{<:Integer},
    starts::AbstractVector{<:Integer},
    stops::AbstractVector{<:Integer},
)
    length(starts) == length(stops) ||
        throw(DimensionMismatch("starts ($(length(starts))) and stops ($(length(stops))) must have equal length"))
    issorted(starts) || throw(ArgumentError("`starts` must be sorted"))
    all(k -> starts[k] <= stops[k], eachindex(starts)) ||
        throw(ArgumentError("each interval must satisfy `start <= stop`"))

    # Of the intervals starting at or before each one, which reaches furthest
    # right: with overlaps, the last to start need not be the last to end.
    furthest = similar(Vector{Int}, length(starts))
    for k in eachindex(starts)
        furthest[k] = (k == 1 || stops[k] >= stops[furthest[k-1]]) ? k : furthest[k-1]
    end

    n = length(positions)
    left_index, right_index = zeros(Int, n), zeros(Int, n)
    left_distance, right_distance = fill(typemax(Int), n), fill(typemax(Int), n)
    for (slot, position) in enumerate(positions)
        before = searchsortedlast(starts, position) # The last interval starting at or before it.
        if before >= 1 && stops[furthest[before]] >= position
            covering = furthest[before]
            left_index[slot] = right_index[slot] = covering
            left_distance[slot] = right_distance[slot] = 0
            continue
        end
        if before >= 1
            left_index[slot] = furthest[before]
            left_distance[slot] = Int(position) - Int(stops[furthest[before]])
        end
        if before < length(starts)
            right_index[slot] = before + 1
            right_distance[slot] = Int(starts[before+1]) - Int(position)
        end
    end
    return (; left_index, left_distance, right_index, right_distance)
end

#= Panel statistics =#

"""
Given values whose non-finite entries mark unmeasured ones, summarise the finite
ones. Returns their `(mean, std)`, `NaN` where there are too few to define it.
Internal to [`zscore_finite`](@ref).
"""
function finite_moments(values)
    measured = [value for value in values if isfinite(value)]
    isempty(measured) && return NaN, NaN
    return mean(measured), std(measured)
end

"""
Given values and the `center` and `spread` to measure them against, standardise
them. Returns `(value - center) / spread` for each finite value and `NaN` for the
rest; with no spread at all, every finite value is `0`. Internal to
[`zscore_finite`](@ref).
"""
function standardize(values, center::Real, spread::Real)
    flat = spread == 0 || !isfinite(spread)
    return map(values) do value
        !isfinite(value) ? NaN : flat ? 0.0 : (value - center) / spread
    end
end

"""
Given an array (e.g. a metagene matrix) whose non-finite cells mark unmeasured
positions, standardise it against the mean and standard deviation of its own
finite cells. Returns an array of the same shape (see [`standardize`](@ref)).

**NOTE:** colour or height then encodes deviation from the array's own mean,
never absolute magnitude.
"""
zscore_finite(values::AbstractArray{<:Real}) =
    standardize(values, finite_moments(values)...)

"""
Given a `gene ID => value` `Dict`, standardise its values across every gene in
it. Returns a `Dict` with the same keys (see [`standardize`](@ref)).
"""
function zscore_finite(gene_values::AbstractDict{String,<:Real})
    center, spread = finite_moments(values(gene_values))
    return Dict(
        zip(keys(gene_values), standardize(collect(values(gene_values)), center, spread)),
    )
end

"""
Given several same-shaped matrices, average them cell by cell over the finite
cells only. Returns a matrix of that shape, `NaN` where no input was finite, so
an unmeasured cell neither counts as a zero nor erases the others.
"""
function mean_finite(matrices)
    isempty(matrices) && throw(ArgumentError("`matrices` must be non-empty"))
    sums = zeros(Float64, size(first(matrices)))
    counts = zeros(Int, size(sums))
    for matrix in matrices
        size(matrix) == size(sums) ||
            throw(DimensionMismatch("every matrix must be $(size(sums))"))
        for index in eachindex(sums, matrix)
            isfinite(matrix[index]) || continue
            sums[index] += matrix[index]
            counts[index] += 1
        end
    end
    return map((total, count) -> count == 0 ? NaN : total / count, sums, counts)
end

"""
Given a matrix, average consecutive rows in blocks of `block` over finite cells
only, starting a new block at every row in `breaks` as well, so none straddles
one (the block before a break may be shorter). Returns `(blocked, edges)`, block
`k` spanning rows `edges[k]:edges[k + 1] - 1`; a cell with nothing finite is `NaN`.
"""
function block_rows(matrix::AbstractMatrix, block::Integer; breaks = Int[])
    block >= 1 || throw(ArgumentError("`block` must be positive (got $block)"))
    n_rows = size(matrix, 1)
    segment_starts = sort!(unique!([1; filter(row -> 1 < row <= n_rows, collect(breaks))]))
    segment_stops = [segment_starts[2:end] .- 1; n_rows]
    edges = [
        reduce(
            vcat,
            [
                collect(start:block:stop) for
                (start, stop) in zip(segment_starts, segment_stops)
            ],
        )
        n_rows + 1
    ]
    blocked = map(
        Iterators.product(1:(length(edges)-1), axes(matrix, 2)),
    ) do (block_index, column)
        finite = filter(
            isfinite,
            view(matrix, edges[block_index]:(edges[block_index+1]-1), column),
        )
        isempty(finite) ? NaN32 : Float32(mean(finite))
    end
    return blocked, edges
end

export coverage,
    kde,
    quantiles,
    calculate_frequency,
    feature_frequency,
    flanking_intervals,
    FeatureFrequency,
    FeatureLevels,
    FeatureRuns,
    LevelFrequency,
    MappabilityFrequency,
    MethylationFrequency,
    body_mean,
    DEFAULT_MIN_DEPTH,
    gene_profile,
    mean_gene_profile,
    quantile_profiles,
    clipped_features,
    mapq_weighted_recall,
    profile_matrix,
    quantile_map,
    tss_window,
    values_by_quantile,
    values_by_rank,
    moving_average,
    zscore_finite,
    mean_finite,
    block_rows

end
