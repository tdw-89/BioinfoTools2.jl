"""
Reads of one library in blocks around each gene's start site, as counted by
UniMap.jl's `unimap count`, for estimating levels at recently duplicated genes.

Reads that occur once in the genome (*unique*) are kept apart from reads that
occur in a few places (*shared*). See `docs/start_sites.md` for the workflow;
`Modeling.start_site_levels` turns the counts into levels.
"""
module StartSites

using CSV
using DataFrames
using DuckDB
using Graphs
using TOML

"""Count columns of `block_counts.parquet`, each a matrix in [`BlockCounts`](@ref)."""
const COUNT_COLUMNS =
    (:unique_positions, :unique_reads, :shared_positions, :shared_places, :shared_reads)

"""
One library's counts around the start sites of `gene_ids`. Each matrix has one
column per gene and one row per block of `blocks`; block 0 is the first
`block_size` bp of the gene and block -1 ends at its start site.

A *position* is one read start on one strand, so a block has `2 * block_size`.
`shared_reads` were counted at all `shared_places` of the `shared_positions`
together, so they belong to all copies jointly.
"""
struct BlockCounts
    gene_ids::Vector{String}
    block_size::Int
    blocks::UnitRange{Int}
    unique_positions::Matrix{Int32}
    unique_reads::Matrix{Int32}
    shared_positions::Matrix{Int32}
    shared_places::Matrix{Int32}
    shared_reads::Matrix{Int32}
end

Base.length(counts::BlockCounts) = length(counts.gene_ids)

"""Given a file path, quote it as an SQL string literal."""
_sql_path(path::AbstractString) = "'" * replace(String(path), "'" => "''") * "'"

"""Given an SQL query, run it on an in-memory DuckDB. Returns a `DataFrame`."""
function _run_query(sql::AbstractString)
    database = DuckDB.DB()
    try
        return DataFrame(DuckDB.execute(database, sql))
    finally
        DuckDB.close(database)
    end
end

"""Given an output directory of UniMap, find `name` in it or throw."""
function _output_file(directory::AbstractString, name::AbstractString)
    path = joinpath(directory, name)
    isfile(path) || throw(ArgumentError("no $name in \"$directory\""))
    return path
end

"""
    load_block_counts(directory; reach = 50_000) -> BlockCounts

Given an output directory of `unimap count`, load its counts within `reach` bp
of each start site. A block the scan did not cover reads as zero positions.

**NOTE:** gene IDs are UniMap's locus IDs, which lack NCBI's `gene-` prefix.
"""
function load_block_counts(directory::AbstractString; reach::Integer = 50_000)
    settings = TOML.parsefile(_output_file(directory, "count.toml"))["count"]
    block_size = Int(settings["block"])
    n_blocks = fld(Int(reach), block_size)
    n_blocks > 0 || throw(ArgumentError("`reach` is under one block ($block_size bp)"))
    blocks = (-n_blocks):(n_blocks-1)
    source = _sql_path(_output_file(directory, "block_counts.parquet"))
    table = _run_query(
        "SELECT locus_id, block, $(join(COUNT_COLUMNS, ", ")) FROM read_parquet($source) " *
        "WHERE block BETWEEN $(first(blocks)) AND $(last(blocks))",
    )
    gene_ids = unique(String.(table.locus_id))
    column_of = Dict(gene => column for (column, gene) in enumerate(gene_ids))
    cells = [
        CartesianIndex(block - first(blocks) + 1, column_of[gene]) for
        (gene, block) in zip(table.locus_id, table.block)
    ]
    allunique(cells) || throw(ArgumentError("\"$directory\" repeats a gene's block"))
    matrices = map(COUNT_COLUMNS) do name
        matrix = zeros(Int32, length(blocks), length(gene_ids))
        matrix[cells] .= table[!, name]
        return matrix
    end
    return BlockCounts(gene_ids, block_size, blocks, matrices...)
end

"""
Given two libraries, throw unless they were counted over the same `unimap
matches` output with the same settings, so their counts can be divided.
"""
function check_comparable(first_library::BlockCounts, second_library::BlockCounts)
    same = all(
        name -> getfield(first_library, name) == getfield(second_library, name),
        (:gene_ids, :block_size, :blocks, :unique_positions, :shared_positions),
    )
    same || throw(
        ArgumentError(
            "the libraries were not counted over the same matches with the same settings",
        ),
    )
    return nothing
end

"""
SQL listing the pairs of genes (`gene_a`, `gene_b`) with a read in common in
their windows. `clipped` cuts each shared stretch to its gene's window, and
`places` moves that cut to where the stretch also occurs.
"""
_shared_pairs_sql(matches::AbstractString, excluded::AbstractString) = """
WITH shared AS (SELECT * FROM read_parquet($matches)),
kept AS (
    SELECT * FROM shared ANTI JOIN
        (SELECT DISTINCT locus_id, L, segment_start0 FROM shared WHERE chrom IN ($excluded))
        USING (locus_id, L, segment_start0)),
clipped AS (
    SELECT kept.*, greatest(0, window_start - segment_start0) AS first_offset,
        least(n_starts, window_stop - segment_start0) AS stop_offset
    FROM kept JOIN windows USING (locus_id)),
places AS (
    SELECT locus_id, chrom,
        CASE strand WHEN '+' THEN start0 + first_offset ELSE start0 - stop_offset + 1 END AS place_start,
        CASE strand WHEN '+' THEN start0 + stop_offset ELSE start0 - first_offset + 1 END AS place_stop
    FROM clipped WHERE stop_offset > first_offset)
SELECT DISTINCT places.locus_id AS gene_a, windows.locus_id AS gene_b
FROM places JOIN windows ON places.chrom = windows.chrom
    AND place_start < window_stop AND place_stop > window_start
WHERE places.locus_id <> windows.locus_id
"""

"""
    start_site_families(directory, gene_ids; window = 2000, exclude = String[])

Given an output directory of `unimap matches`, group `gene_ids` that have a read
in common in the first `window` bp of the gene. Returns `gene ID => family
number`; genes of one family share (part of) their family average, so count it
once. Reads with a match on a scaffold in `exclude` are ignored.
"""
function start_site_families(
    directory::AbstractString,
    gene_ids::AbstractVector{<:AbstractString};
    window::Integer = 2000,
    exclude::AbstractVector{<:AbstractString} = String[],
)
    loci = CSV.read(_output_file(directory, "loci.tsv"), DataFrame; delim = '\t')
    row_of = Dict(String(id) => row for (row, id) in enumerate(loci.locus_id))
    absent = filter(id -> !haskey(row_of, id), gene_ids)
    isempty(absent) || throw(ArgumentError("not in the matches: $(first(absent, 5))"))
    loci = loci[[row_of[id] for id in gene_ids], :]
    is_reverse = first.(string.(loci.strand)) .== '-'
    windows = DataFrame(;
        locus_id = String.(loci.locus_id),
        chrom = String.(loci.chrom),
        window_start = ifelse.(is_reverse, loci.gene_end0 .- window, loci.gene_start0),
        window_stop = ifelse.(is_reverse, loci.gene_end0, loci.gene_start0 .+ window),
    )
    pairs = _shared_pairs(directory, windows, exclude)
    index_of = Dict(String(id) => index for (index, id) in enumerate(gene_ids))
    graph = SimpleGraph(length(gene_ids))
    for (gene_a, gene_b) in zip(pairs.gene_a, pairs.gene_b)
        add_edge!(graph, index_of[gene_a], index_of[gene_b])
    end
    return Dict(
        String(gene_ids[index]) => family for
        (family, members) in enumerate(connected_components(graph)) for index in members
    )
end

"""
Given the start-site `windows` of some genes, list the pairs with a read in
common. Returns a `DataFrame` of `gene_a`, `gene_b`; empty when `unimap matches`
wrote no shared places.
"""
function _shared_pairs(directory::AbstractString, windows::DataFrame, exclude)
    path = joinpath(directory, "shared_places.parquet")
    isfile(path) || return DataFrame(; gene_a = String[], gene_b = String[])
    excluded = isempty(exclude) ? "NULL" : join(_sql_path.(exclude), ", ")
    database = DuckDB.DB()
    try
        DuckDB.register_data_frame(database, windows, "windows")
        return DataFrame(
            DuckDB.execute(database, _shared_pairs_sql(_sql_path(path), excluded)),
        )
    finally
        DuckDB.close(database)
    end
end

export BlockCounts, check_comparable, load_block_counts, start_site_families

end
