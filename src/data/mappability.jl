"""
Per-base empirical mappability from UniMap.jl, as runs of identical counts.

A positional signal like [`Methylation`](@ref): nothing here touches a `Genome`.
A UniMap `mappability.zarr` is converted once into a cache of Arrow files — one
per scaffold per channel `(L, F, mapq_cutoff)` — by [`convert_unimap`](@ref)
(load `Zarr` to enable it), and read back lazily by [`read_mappability`](@ref).
See `docs/mappability.md` for the layout and the reasons for it.
"""
module Mappability

using Arrow
using CSV
using DataFrames
using DuckDB
using StructArrays
using TOML

using ..Methylation: MethylationData, AggregatedCall, sanitize_name, _unique_stem!

#= Types =#

"""
A run of consecutive bases with identical UniMap counts, exactly 16 bytes:

| field | type | meaning |
|---|---|---|
| `start`, `stop` | `UInt32` | 1-based closed span on the scaffold |
| `n_simulated` | `UInt16` | simulated fragments covering each base |
| `n_correct` | `UInt16` | of those, placed back correctly at MAPQ ≥ cutoff |
| `n_ectopic` | `UInt32` | misplaced fragments landing on each base at MAPQ ≥ cutoff |

A base absent from every run had all three counts zero (unsimulated, or N).
"""
struct MappabilityRun
    start::UInt32
    stop::UInt32
    n_simulated::UInt16
    n_correct::UInt16
    n_ectopic::UInt32
end

"""The grid point `(L, F, mapq_cutoff)` a set of runs belongs to."""
const MappabilityChannel = @NamedTuple{L::Int, F::Int, mapq_cutoff::Int}

"""
One channel's runs, per scaffold, each a `StructArray{MappabilityRun}` sorted
by `start` and non-overlapping (so `stop` is sorted too), plus the `channel` and
the `pseudocount` [`log2_ratio`](@ref) uses.
"""
struct MappabilityData
    scaffolds::Dict{String,StructArray{MappabilityRun}}
    channel::MappabilityChannel
    pseudocount::Float64
end

Base.getindex(data::MappabilityData, scaffold::AbstractString) =
    data.scaffolds[String(scaffold)]
Base.haskey(data::MappabilityData, scaffold::AbstractString) =
    haskey(data.scaffolds, String(scaffold))
Base.keys(data::MappabilityData) = keys(data.scaffolds)
Base.length(data::MappabilityData) = length(data.scaffolds)

"""Total number of runs across every scaffold."""
n_runs(data::MappabilityData) = sum(length, values(data.scaffolds); init = 0)

#= Metrics =#

"""
Given a run, the fraction of its simulated fragments placed back correctly.
Returns `NaN32` when nothing was simulated there.
"""
map_back(run) = map_back(run.n_correct, run.n_simulated)

"""
Given integer counts `n_correct` and `n_simulated`, return the map-back fraction
as `Float32`, or `NaN32` when `n_simulated == 0`.
"""
map_back(n_correct::Integer, n_simulated::Integer) =
    n_simulated == 0 ? NaN32 : Float32(n_correct / n_simulated)

"""
Given a run, misplaced fragments landing on it per fragment simulated there.
Returns `NaN32` when nothing was simulated there.
"""
ectopic_rate(run) = ectopic_rate(run.n_ectopic, run.n_simulated)

"""
Given integer counts `n_ectopic` and `n_simulated`, return the ectopic landing
rate as `Float32`, or `NaN32` when `n_simulated == 0`.
"""
ectopic_rate(n_ectopic::Integer, n_simulated::Integer) =
    n_simulated == 0 ? NaN32 : Float32(n_ectopic / n_simulated)

"""
Given a run, `log2((n_correct + pseudocount) / (n_ectopic + pseudocount))`, the
log2 odds that a kept fragment there is native (UniMap's definition). Returns
`NaN32` when both counts are zero.
"""
log2_ratio(run, pseudocount::Real) = log2_ratio(run.n_correct, run.n_ectopic, pseudocount)

"""
Given integer counts `n_correct` and `n_ectopic` with `pseudocount` (default `0.5`),
return `log2((n_correct + pseudocount) / (n_ectopic + pseudocount))` as `Float32`,
or `NaN32` when both counts are zero.
"""
log2_ratio(n_correct::Integer, n_ectopic::Integer, pseudocount::Real = 0.5) =
    n_correct == 0 && n_ectopic == 0 ? NaN32 :
    Float32(log2((n_correct + pseudocount) / (n_ectopic + pseudocount)))

"""
Given a Bowtie2 MAPQ, the probability that a fragment with it was placed
correctly. Returns `1 - 10^(-mapq / 10)`, Bowtie2 reporting MAPQ as
`-10 log10(Pr(placed wrongly))`.
"""
mapq_confidence(mapq::Real) = 1 - 10.0^(-mapq / 10)

"""
Given a metric name — `:map_back`, `:ectopic_rate` or `:log2_ratio` — and the
data's `pseudocount`, return a function from a run to that metric. Build it
once, outside a loop: the `Symbol` dispatch is not free.
"""
function metric_function(metric::Symbol, pseudocount::Real)
    metric === :map_back && return map_back
    metric === :ectopic_rate && return ectopic_rate
    metric === :log2_ratio && return run -> log2_ratio(run, pseudocount)
    throw(
        ArgumentError(
            "unknown metric :$metric (use :map_back, :ectopic_rate or :log2_ratio)",
        ),
    )
end

#= Queries =#

"""
    runs_in_range(runs, start_pos, stop_pos)

Given one scaffold's runs, find those overlapping `[start_pos, stop_pos]`.
Returns a view (nothing copied), empty when none overlap or `stop_pos < start_pos`.
Binary searches `stop` for the first and `start` for the last, `O(log n)`.
"""
function runs_in_range(
    runs::StructArray{MappabilityRun},
    start_pos::Integer,
    stop_pos::Integer,
)
    stop_pos < start_pos && return view(runs, 1:0)
    return view(
        runs,
        searchsortedfirst(runs.stop, start_pos):searchsortedlast(runs.start, stop_pos),
    )
end

"""
    runs_in_range(data, scaffold, start_pos, stop_pos)

Range query against one scaffold of a [`MappabilityData`](@ref). Returns
`nothing` when `scaffold` isn't present.
"""
function runs_in_range(
    data::MappabilityData,
    scaffold::AbstractString,
    start_pos::Integer,
    stop_pos::Integer,
)
    runs = get(data.scaffolds, String(scaffold), nothing)
    runs === nothing && return nothing
    return runs_in_range(runs, start_pos, stop_pos)
end

"""
    mappability_at(data, scaffold, positions; metric = :map_back)

Given 1-based `positions` on `scaffold`, look up `metric` at each. Returns a
`Vector{Float32}`, `NaN` at a position no run covers (or on a missing scaffold).
"""
function mappability_at(
    data::MappabilityData,
    scaffold::AbstractString,
    positions::AbstractVector{<:Integer};
    metric::Symbol = :map_back,
)
    value_of = metric_function(metric, data.pseudocount)
    values = fill(NaN32, length(positions))
    haskey(data, scaffold) || return values
    return _fill_positions!(values, data[scaffold], positions, value_of)
end

"""
Given one scaffold's `runs`, write `value_of` the run covering each of
`positions` into `values`. Returns `values`. Its own function, like the other
loops over a scaffold's runs, because `MappabilityData` types them abstractly.
"""
function _fill_positions!(values, runs, positions, value_of::F) where {F}
    for (slot, position) in enumerate(positions)
        entry = searchsortedlast(runs.start, position)
        entry > 0 && runs.stop[entry] >= position && (values[slot] = value_of(runs[entry]))
    end
    return values
end

"""
    per_base(data, scaffold, start_pos, stop_pos; metric = :map_back)

Given a span of `scaffold`, expand its runs to one `metric` value per base.
Returns a `Vector{Float32}` of length `stop_pos - start_pos + 1`, `NaN` where
no run covers a base.
"""
function per_base(
    data::MappabilityData,
    scaffold::AbstractString,
    start_pos::Integer,
    stop_pos::Integer;
    metric::Symbol = :map_back,
)
    value_of = metric_function(metric, data.pseudocount)
    values = fill(NaN32, max(0, stop_pos - start_pos + 1))
    runs = runs_in_range(data, scaffold, start_pos, stop_pos)
    isnothing(runs) && return values
    return _fill_bases!(values, runs, start_pos, stop_pos, value_of)
end

"""
Given the `runs` over `start_pos:stop_pos`, write `value_of` each into the bases
of `values` it covers. Returns `values`.
"""
function _fill_bases!(values, runs, start_pos, stop_pos, value_of::F) where {F}
    for run in runs
        first_base = max(Int(run.start), start_pos)
        last_base = min(Int(run.stop), stop_pos)
        values[(first_base-start_pos+1):(last_base-start_pos+1)] .= value_of(run)
    end
    return values
end

#= Building runs =#

"""
    append_runs!(runs, first_base, n_simulated, n_correct, n_ectopic)

Given per-base counts for consecutive bases starting at 1-based `first_base`,
extend `runs` with them: a base equal to, and adjacent to, the last run lengthens
it; an all-zero base is skipped. Returns `runs`. Feed bases in ascending order.
"""
function append_runs!(
    runs::Vector{MappabilityRun},
    first_base::Integer,
    n_simulated::AbstractVector,
    n_correct::AbstractVector,
    n_ectopic::AbstractVector,
)
    for offset in eachindex(n_simulated, n_correct, n_ectopic)
        simulated, correct, ectopic =
            n_simulated[offset], n_correct[offset], n_ectopic[offset]
        simulated == 0 && ectopic == 0 && continue
        base = UInt32(first_base + offset - firstindex(n_simulated))
        if !isempty(runs)
            last_run = runs[end]
            if last_run.stop + 1 == base &&
               last_run.n_simulated == simulated &&
               last_run.n_correct == correct &&
               last_run.n_ectopic == ectopic
                runs[end] =
                    MappabilityRun(last_run.start, base, simulated, correct, ectopic)
                continue
            end
        end
        push!(runs, MappabilityRun(base, base, simulated, correct, ectopic))
    end
    return runs
end

"""
Given one scaffold's runs and a span, expand the three counts to one value per
base of `[start_pos, stop_pos]`. Returns `(n_simulated, n_correct, n_ectopic)`
vectors, zero where no run covers a base.
"""
function expand_counts(
    runs::AbstractVector{MappabilityRun},
    start_pos::Integer,
    stop_pos::Integer,
)
    span = max(0, stop_pos - start_pos + 1)
    simulated, correct, ectopic =
        zeros(UInt16, span), zeros(UInt16, span), zeros(UInt32, span)
    for run in runs
        first_base, last_base = max(Int(run.start), start_pos), min(Int(run.stop), stop_pos)
        first_base > last_base && continue
        slots = (first_base-start_pos+1):(last_base-start_pos+1)
        simulated[slots] .= run.n_simulated
        correct[slots] .= run.n_correct
        ectopic[slots] .= run.n_ectopic
    end
    return (simulated, correct, ectopic)
end

#= Cache I/O =#

"""Name of the cache's manifest, holding its provenance and grid."""
const MANIFEST_FILE = "manifest.toml"

"""Name of the cache's scaffold table (scaffold name, file stem)."""
const SCAFFOLD_FILE = "scaffolds.tsv"

"""Identifies the cache layout; bump it when the layout changes."""
const CACHE_FORMAT = "BioinfoTools2 mappability runs v1"

"""Given a channel, the cache subdirectory holding it, e.g. `L150_F300_q2`."""
channel_dirname(channel) = "L$(channel.L)_F$(channel.F)_q$(channel.mapq_cutoff)"

"""
    write_mappability_arrow(filepath, runs; compress = :zstd)

Write one scaffold's runs to an Arrow file as five columns, the struct-of-arrays
layout of [`MappabilityRun`](@ref). `compress` is `:zstd`, `:lz4` or `nothing`;
only an uncompressed file can be memory-mapped on reading.
"""
function write_mappability_arrow(
    filepath::AbstractString,
    runs::AbstractVector{MappabilityRun};
    compress::Union{Nothing,Symbol} = :zstd,
)
    Arrow.write(filepath, StructArray(runs); compress = compress)
    return filepath
end

"""
    read_mappability_arrow(filepath; materialize = false)

Read an Arrow file written by [`write_mappability_arrow`](@ref) into a
`StructArray{MappabilityRun}` over the Arrow columns. An uncompressed file is
memory-mapped; `materialize = true` copies the columns into `Vector`s.
"""
function read_mappability_arrow(filepath::AbstractString; materialize::Bool = false)
    table = Arrow.Table(filepath)
    names = fieldnames(MappabilityRun)
    issubset(names, propertynames(table)) || throw(
        ArgumentError(
            "\"$filepath\" is not a mappability Arrow file (columns $(propertynames(table)))",
        ),
    )
    columns = map(
        name ->
            materialize ? collect(getproperty(table, name)) : getproperty(table, name),
        names,
    )
    return StructArray{MappabilityRun}(NamedTuple{names}(columns))
end

"""
Given a cache directory, read its `manifest.toml`. Returns the parsed `Dict`,
throwing when the directory is not a complete cache of this format.
"""
function mappability_manifest(dir::AbstractString)
    path = joinpath(dir, MANIFEST_FILE)
    isfile(path) ||
        throw(ArgumentError("no mappability cache at \"$dir\" (no $MANIFEST_FILE)"))
    manifest = TOML.parsefile(path)
    get(manifest, "format", "") == CACHE_FORMAT || throw(
        ArgumentError(
            "\"$dir\" is a cache of another format: $(get(manifest, "format", "?"))",
        ),
    )
    return manifest
end

"""
    mappability_channels(dir)

Given a cache directory, list the channels converted into it. Returns a
`Vector` of `(L, F, mapq_cutoff)` named tuples.
"""
mappability_channels(dir::AbstractString) = [
    MappabilityChannel((Int(L), Int(F), Int(cutoff))) for
    (L, F, cutoff) in mappability_manifest(dir)["channels"]
]

"""Given a cache directory, read its scaffold table. Returns `scaffold => stem` pairs."""
function scaffold_table(dir::AbstractString)
    pairs = Pair{String,String}[]
    for line in eachline(joinpath(dir, SCAFFOLD_FILE))
        tab = findfirst('\t', line)
        tab === nothing && continue
        push!(
            pairs,
            String(SubString(line, 1, tab - 1)) => String(SubString(line, tab + 1)),
        )
    end
    return pairs
end

"""
    read_mappability(dir; L, F, mapq_cutoff, materialize = false)

Given a cache written by [`convert_unimap`](@ref), open one channel. Returns a
[`MappabilityData`](@ref) whose scaffolds are memory-mapped when the cache is
uncompressed (decompressed into memory otherwise), copied when `materialize`.
"""
function read_mappability(
    dir::AbstractString;
    L::Integer,
    F::Integer,
    mapq_cutoff::Integer,
    materialize::Bool = false,
)
    manifest = mappability_manifest(dir)
    channel = MappabilityChannel((Int(L), Int(F), Int(mapq_cutoff)))
    channel in mappability_channels(dir) || throw(
        ArgumentError(
            "channel $channel is not in the cache; see mappability_channels(dir)",
        ),
    )
    channel_dir = joinpath(dir, channel_dirname(channel))
    scaffolds = Dict{String,StructArray{MappabilityRun}}(
        scaffold =>
            read_mappability_arrow(joinpath(channel_dir, "$stem.arrow"); materialize)
        for (scaffold, stem) in scaffold_table(dir)
    )
    return MappabilityData(scaffolds, channel, Float64(manifest["log_ratio_pseudocount"]))
end

"""
Given the scaffold names to be written, assign each a file stem. Returns
`scaffold => stem` pairs in sorted scaffold order (see `Methylation.sanitize_name`).
"""
function scaffold_stems(scaffolds)
    used = Set{String}()
    return [
        scaffold => _unique_stem!(used, sanitize_name(scaffold)) for
        scaffold in sort!(collect(scaffolds))
    ]
end

"""
Given a cache directory, its `scaffold => stem` pairs and the `manifest`, write
the scaffold table and then the manifest — last, so an interrupted conversion
leaves no manifest and [`read_mappability`](@ref) refuses the cache.
"""
function write_cache_index(dir::AbstractString, stems, manifest::AbstractDict)
    open(joinpath(dir, SCAFFOLD_FILE), "w") do io
        foreach(((scaffold, stem),) -> println(io, scaffold, '\t', stem), stems)
    end
    open(io -> TOML.print(io, manifest), joinpath(dir, MANIFEST_FILE), "w")
    return dir
end

"""
    convert_unimap(zarr_path, cache_dir, genome; channels, loci = nothing,
                   compress = :zstd, overwrite = false)

Given a UniMap `mappability.zarr` (directory, `.zarr.tar` archive, or run
directory) and the `Genome` it was built against, convert `channels` into an
Arrow run cache at `cache_dir`. **Needs `using Zarr`.** Returns `cache_dir`.
"""
function convert_unimap end

"""
    open_unimap_store(path) -> Zarr.ZGroup

Given a `mappability.zarr` directory, `mappability.zarr.tar` archive, or UniMap
run directory, open its Zarr group read-only without unpacking `.tar` archives.
**Needs `using Zarr`.** Close tar-backed stores with [`close_unimap_store`](@ref).
"""
function open_unimap_store end

"""
    close_unimap_store(store)

Given a Zarr group returned by [`open_unimap_store`](@ref), close any underlying
archive handle. A no-op for directory-backed stores. **Needs `using Zarr`.**
"""
function close_unimap_store end

"""
    read_unimap_locus(path_or_store, locus_id; L, F, mapq_cutoff)

Given a UniMap store (path or open `ZGroup`) and `locus_id`, read raw per-base
counts for one `(L, F, mapq_cutoff)` channel directly without Arrow conversion.
**Needs `using Zarr`.** Returns `(; locus, channel, n_simulated, n_correct, n_ectopic, pseudocount)`.
"""
function read_unimap_locus end

#= UniMap run directory readers (metadata, loci, tiling, Parquet summaries) =#

"""
One target locus from a UniMap `loci.tsv` (0-based half-open `[start0, end0)`),
paired with its 0-based `zarr_offset` along `mappability.zarr`'s `position` axis.
"""
struct UnimapLocus
    locus_id::String
    chrom::String
    start0::Int
    end0::Int
    strand::Char
    gene_start0::Int
    gene_end0::Int
    zarr_offset::Int
end

Base.length(locus::UnimapLocus) = locus.end0 - locus.start0

"""Resolve the first existing relative candidate path under `run_dir`."""
function _resolve_run_file(run_dir::AbstractString, candidates::Tuple{Vararg{String}})
    for relative_path in candidates
        candidate = joinpath(run_dir, relative_path)
        isfile(candidate) && return candidate
    end
    return nothing
end

"""
    read_unimap_metadata(run_dir)

Given a UniMap or Nextflow `mappability` run directory, parse `score.toml` (and
`simulate.toml` when present). Returns a named tuple holding `reference`, `grid`,
`scoring`, `alignment`, and `bam_stats`.
"""
function read_unimap_metadata(run_dir::AbstractString)
    score_path = _resolve_run_file(run_dir, ("scores/score.toml", "score.toml"))
    sim_path = _resolve_run_file(run_dir, ("simulation/simulate.toml", "simulate.toml"))
    isnothing(score_path) && isnothing(sim_path) &&
        throw(ArgumentError("no score.toml or simulate.toml found under \"$run_dir\""))
    score_meta = isnothing(score_path) ? Dict{String,Any}() : TOML.parsefile(score_path)
    sim_meta = isnothing(sim_path) ? Dict{String,Any}() : TOML.parsefile(sim_path)
    ref_raw = get(score_meta, "reference", get(sim_meta, "reference", Dict{String,Any}()))
    grid_raw = haskey(score_meta, "simulation") ? score_meta["simulation"]["grid"] :
               get(sim_meta, "grid", Dict{String,Any}())
    scoring_raw = get(score_meta, "scoring", Dict{String,Any}())
    fragment_lengths = Int.(grid_raw["fragment_lengths"])
    return (
        reference = (
            fasta = String(ref_raw["fasta"]),
            sha256 = String(ref_raw["sha256"]),
        ),
        grid = (
            read_lengths = Int.(grid_raw["read_lengths"]),
            fragment_lengths = fragment_lengths,
            max_insert = maximum(fragment_lengths),
            step = Int(grid_raw["step"]),
            orientation = String(grid_raw["orientation"]),
            dedup_channels = Bool(get(grid_raw, "dedup_channels", false)),
        ),
        scoring = isempty(scoring_raw) ? nothing : (
            mapq_cutoffs = Int.(scoring_raw["mapq_cutoffs"]),
            tolerance = Int(scoring_raw["tolerance"]),
            fragment_mapq_rule = Symbol(scoring_raw["fragment_mapq_rule"]),
            site_bin = Int(get(scoring_raw, "site_bin", 1000)),
        ),
        alignment = get(score_meta, "alignment", nothing),
        bam_stats = get(score_meta, "bam_stats", nothing),
    )
end

"""
    read_unimap_loci(run_dir; store = nothing) -> Vector{UnimapLocus}

Given a UniMap run directory (or direct `loci.tsv` path), load every target locus.
Populates `zarr_offset` from `store.attrs["loci"]` when `store` is supplied, else
from cumulative locus lengths.
"""
function read_unimap_loci(
    run_dir::AbstractString;
    store = nothing,
)::Vector{UnimapLocus}
    loci_path = isfile(run_dir) ? String(run_dir) :
                _resolve_run_file(run_dir, ("loci/loci.tsv", "simulation/loci.tsv", "loci.tsv"))
    isnothing(loci_path) &&
        throw(ArgumentError("no loci.tsv found under \"$run_dir\""))
    table = CSV.read(loci_path, DataFrame; delim = '\t', stringtype = String)
    offset_map = Dict{String,Int}()
    if !isnothing(store) && haskey(store.attrs, "loci")
        for entry in store.attrs["loci"]
            offset_map[String(entry["locus_id"])] = Int(entry["offset"])
        end
    end
    loci = Vector{UnimapLocus}(undef, nrow(table))
    running_offset = 0
    for row_index in 1:nrow(table)
        locus_id = String(table.locus_id[row_index])
        start0 = Int(table.start0[row_index])
        end0 = Int(table.end0[row_index])
        strand_text = String(table.strand[row_index])
        strand = isempty(strand_text) ? '.' : first(strand_text)
        zarr_offset = get(offset_map, locus_id, running_offset)
        loci[row_index] = UnimapLocus(
            locus_id,
            String(table.chrom[row_index]),
            start0,
            end0,
            strand,
            Int(table.gene_start0[row_index]),
            Int(table.gene_end0[row_index]),
            zarr_offset,
        )
        running_offset += end0 - start0
    end
    return loci
end

"""Resolve the simulation `region_id` containing `locus_id` in `regions.tsv`."""
function _region_id_for_locus(run_dir::AbstractString, locus_id::AbstractString)
    regions_path = _resolve_run_file(run_dir, ("simulation/regions.tsv", "regions.tsv"))
    isnothing(regions_path) && return locus_id
    for (line_number, line) in enumerate(eachline(regions_path))
        line_number == 1 && continue
        fields = split(line, '\t')
        length(fields) >= 8 || continue
        query_field = fields[8]
        if query_field == locus_id || locus_id in split(query_field, ',')
            return String(fields[1])
        end
    end
    return nothing
end

"""
    read_unimap_tiling(run_dir, locus_id; L, F)

Given a UniMap run directory and `locus_id`, resolve its simulation region in
`regions.tsv` and stream-read the matching `(region_id, L, F)` row of `tiling.tsv`.
Returns a named tuple or `nothing` when absent.
"""
function read_unimap_tiling(
    run_dir::AbstractString,
    locus_id::AbstractString;
    L::Integer,
    F::Integer,
)
    tiling_path = _resolve_run_file(run_dir, ("simulation/tiling.tsv", "tiling.tsv"))
    isnothing(tiling_path) && return nothing
    region_id = _region_id_for_locus(run_dir, locus_id)
    isnothing(region_id) && return nothing
    read_text, frag_text = string(L), string(F)
    for (line_number, line) in enumerate(eachline(tiling_path))
        line_number == 1 && continue
        startswith(line, region_id) || continue
        fields = split(line, '\t')
        if fields[1] == region_id && fields[2] == read_text && fields[3] == frag_text
            return (
                region_id = String(fields[1]),
                L = parse(Int, fields[2]),
                F = parse(Int, fields[3]),
                step = parse(Int, fields[4]),
                first_start0 = parse(Int, fields[5]),
                last_start0 = parse(Int, fields[6]),
                n_starts = parse(Int, fields[7]),
                n_skipped_N = parse(Int, fields[8]),
                n_pairs = parse(Int, fields[9]),
            )
        end
    end
    return nothing
end

"""Execute a parameterized DuckDB query over one Parquet file and return a `DataFrame`."""
function _query_parquet(filepath::AbstractString, clauses::Vector{String}, params::Vector{Any})
    sql_path = replace(String(filepath), "'" => "''")
    where_sql = isempty(clauses) ? "" : " WHERE " * join(clauses, " AND ")
    sql = "SELECT * FROM read_parquet('$sql_path')$where_sql"
    database = DuckDB.DB()
    try
        return DataFrame(DuckDB.execute(database, sql, params))
    finally
        DuckDB.close(database)
    end
end

"""
    read_unimap_summary(run_dir; locus_id = nothing, L = nothing, F = nothing,
                        mapq_cutoff = nothing) -> DataFrame

Given a UniMap run directory (or Parquet file path), query
`misplacement_summary.parquet` via DuckDB with optional pushdown filters.
"""
function read_unimap_summary(
    run_dir::AbstractString;
    locus_id::Union{Nothing,AbstractString} = nothing,
    L::Union{Nothing,Integer} = nothing,
    F::Union{Nothing,Integer} = nothing,
    mapq_cutoff::Union{Nothing,Integer} = nothing,
)::DataFrame
    filepath = isfile(run_dir) ? String(run_dir) :
               _resolve_run_file(
                   run_dir,
                   ("scores/misplacement_summary.parquet", "misplacement_summary.parquet"),
               )
    isnothing(filepath) && return DataFrame()
    clauses, params = String[], Any[]
    isnothing(locus_id) || (push!(clauses, "locus_id = ?"); push!(params, String(locus_id)))
    isnothing(L) || (push!(clauses, "L = ?"); push!(params, Int32(L)))
    isnothing(F) || (push!(clauses, "F = ?"); push!(params, Int32(F)))
    isnothing(mapq_cutoff) ||
        (push!(clauses, "mapq_cutoff = ?"); push!(params, Int32(mapq_cutoff)))
    return _query_parquet(filepath, clauses, params)
end

"""
    read_unimap_bleed(run_dir; locus_id = nothing, L = nothing, F = nothing,
                      mapq_cutoff = nothing) -> DataFrame

Given a UniMap run directory (or Parquet file path), query `bleed_matrix.parquet`
via DuckDB. When `locus_id` is given, keeps rows where it is origin or destination.
"""
function read_unimap_bleed(
    run_dir::AbstractString;
    locus_id::Union{Nothing,AbstractString} = nothing,
    L::Union{Nothing,Integer} = nothing,
    F::Union{Nothing,Integer} = nothing,
    mapq_cutoff::Union{Nothing,Integer} = nothing,
)::DataFrame
    filepath = isfile(run_dir) ? String(run_dir) :
               _resolve_run_file(
                   run_dir,
                   ("scores/bleed_matrix.parquet", "bleed_matrix.parquet"),
               )
    isnothing(filepath) && return DataFrame()
    clauses, params = String[], Any[]
    if !isnothing(locus_id)
        push!(clauses, "(origin_locus = ? OR dest_locus = ?)")
        push!(params, String(locus_id), String(locus_id))
    end
    isnothing(L) || (push!(clauses, "L = ?"); push!(params, Int32(L)))
    isnothing(F) || (push!(clauses, "F = ?"); push!(params, Int32(F)))
    isnothing(mapq_cutoff) ||
        (push!(clauses, "mapq_cutoff = ?"); push!(params, Int32(mapq_cutoff)))
    return _query_parquet(filepath, clauses, params)
end

"""
    read_unimap_sites(run_dir; locus_id = nothing, L = nothing) -> DataFrame

Given a UniMap run directory (or Parquet file path), query `misplaced_sites.parquet`
via DuckDB with optional `locus_id` (origin) and `L` filters.
"""
function read_unimap_sites(
    run_dir::AbstractString;
    locus_id::Union{Nothing,AbstractString} = nothing,
    L::Union{Nothing,Integer} = nothing,
)::DataFrame
    filepath = isfile(run_dir) ? String(run_dir) :
               _resolve_run_file(
                   run_dir,
                   ("scores/misplaced_sites.parquet", "misplaced_sites.parquet"),
               )
    isnothing(filepath) && return DataFrame()
    clauses, params = String[], Any[]
    isnothing(locus_id) ||
        (push!(clauses, "origin_locus = ?"); push!(params, String(locus_id)))
    isnothing(L) || (push!(clauses, "L = ?"); push!(params, Int32(L)))
    return _query_parquet(filepath, clauses, params)
end

#= Masking and summaries =#

"""
    mask_calls(calls, data; below = 0.9, metric = :map_back, unmeasured = :drop)

Given methylation `calls`, drop those at bases whose `metric` is under `below`.
Calls on bases no run covers are dropped too, unless `unmeasured = :keep`.
Returns a new `MethylationData`. Each scaffold walks its calls and runs together.
"""
function mask_calls(
    calls::MethylationData,
    data::MappabilityData;
    below::Real = 0.9,
    metric::Symbol = :map_back,
    unmeasured::Symbol = :drop,
)
    unmeasured in (:drop, :keep) ||
        throw(ArgumentError("`unmeasured` must be :drop or :keep"))
    value_of = metric_function(metric, data.pseudocount)
    keep_unmeasured = unmeasured === :keep
    scaffold_names = sort!(collect(keys(calls.scaffolds)))
    tasks = map(scaffold_names) do scaffold
        Threads.@spawn begin
            scaffold_calls = calls.scaffolds[scaffold]
            runs = get(data.scaffolds, scaffold, nothing)
            keep =
                _keep_mask(scaffold_calls.pos, runs, value_of, below, keep_unmeasured)
            scaffold => scaffold_calls[keep]
        end
    end
    return MethylationData(Dict{String,StructArray{AggregatedCall}}(fetch.(tasks)))
end

"""
Given sorted call positions and one scaffold's runs (or `nothing`), decide per
call whether it stays. Returns a `BitVector`; one forward pass over both.
"""
function _keep_mask(
    positions,
    runs,
    value_of::V,
    below::Real,
    keep_unmeasured::Bool,
) where {V}
    keep = falses(length(positions))
    isnothing(runs) && return keep_unmeasured ? .!keep : keep
    entry = 1
    for (index, position) in enumerate(positions)
        while entry <= length(runs) && runs.stop[entry] < position
            entry += 1
        end
        covered = entry <= length(runs) && runs.start[entry] <= position
        keep[index] = covered ? !(value_of(runs[entry]) < below) : keep_unmeasured
    end
    return keep
end

"""
    binned_mappability(data; bin_size = 1000, metric = :map_back)

Given one channel, average `metric` over fixed bins of each scaffold, weighting
each base by its `n_simulated`. Returns `scaffold => Vector{Float32}` (bin `k`
covers bases `(k - 1) * bin_size + 1 : k * bin_size`), `NaN` where nothing was measured.
**NOTE:** scaffold lengths aren't known, so the bins stop at the last run.
"""
function binned_mappability(
    data::MappabilityData;
    bin_size::Integer = 1000,
    metric::Symbol = :map_back,
)
    bin_size >= 1 || throw(ArgumentError("`bin_size` must be positive"))
    value_of = metric_function(metric, data.pseudocount)
    binned = Dict{String,Vector{Float32}}()
    for (scaffold, runs) in data.scaffolds
        binned[scaffold] = _binned_runs(runs, bin_size, value_of)
    end
    return binned
end

"""
Given one scaffold's `runs`, average `value_of` them into `bin_size`-base bins,
weighted by simulated reads. Returns a `Vector{Float32}`, `NaN` where unmeasured.
"""
function _binned_runs(runs, bin_size::Integer, value_of::F) where {F}
    n_bins = isempty(runs) ? 0 : cld(Int(runs.stop[end]), bin_size)
    sums, weights = zeros(Float64, n_bins), zeros(Float64, n_bins)
    for run in runs
        value = value_of(run)
        isfinite(value) || continue
        for bin = cld(Int(run.start), bin_size):cld(Int(run.stop), bin_size)
            overlap =
                min(Int(run.stop), bin * bin_size) -
                max(Int(run.start), (bin - 1) * bin_size + 1) + 1
            sums[bin] += value * run.n_simulated * overlap
            weights[bin] += run.n_simulated * overlap
        end
    end
    return Float32.(
        map((total, weight) -> weight == 0 ? NaN : total / weight, sums, weights),
    )
end

#= Base.show overloads =#

function Base.show(io::IO, run::MappabilityRun)
    print(
        io,
        "MappabilityRun(",
        Int(run.start),
        ":",
        Int(run.stop),
        ", ",
        Int(run.n_correct),
        "/",
        Int(run.n_simulated),
        " correct, ",
        Int(run.n_ectopic),
        " ectopic)",
    )
end

function Base.show(io::IO, data::MappabilityData)
    (; L, F, mapq_cutoff) = data.channel
    print(
        io,
        "MappabilityData(L=$L F=$F MAPQ≥$mapq_cutoff, $(length(data)) scaffold",
        length(data) == 1 ? "" : "s",
        ", $(n_runs(data)) runs)",
    )
end

export MappabilityRun,
    MappabilityChannel,
    MappabilityData,
    UnimapLocus,
    append_runs!,
    binned_mappability,
    close_unimap_store,
    convert_unimap,
    ectopic_rate,
    expand_counts,
    log2_ratio,
    map_back,
    mappability_at,
    mappability_channels,
    mappability_manifest,
    mapq_confidence,
    mask_calls,
    metric_function,
    n_runs,
    open_unimap_store,
    per_base,
    read_mappability,
    read_mappability_arrow,
    read_unimap_bleed,
    read_unimap_loci,
    read_unimap_locus,
    read_unimap_metadata,
    read_unimap_sites,
    read_unimap_summary,
    read_unimap_tiling,
    runs_in_range,
    write_mappability_arrow

end
