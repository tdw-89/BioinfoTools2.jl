"""
How alike the log level of two spots near a start site is: a variance of `near`
that fades as `exp(-distance / reach_kb)`, plus `broad` shared by the whole
surroundings, plus `patch` private to each block. `centre` is the typical log
level, relative to an ordinary spot in the genome.
"""
Base.@kwdef struct SpreadModel
    near::Float64
    reach_kb::Float64
    broad::Float64
    patch::Float64
    centre::Float64
end

"""
Fitted to H3K27me3 around ordinary gorilla genes, 1 kb blocks.

**NOTE:** another mark, or a species with other domain sizes, needs its own fit.
"""
const GORILLA_H3K27ME3 =
    SpreadModel(; near = 0.8, reach_kb = 16.0, broad = 0.3, patch = 0.08, centre = -0.4)

"""A level relative to an ordinary spot in the genome, with its 95% range."""
const LevelRange = @NamedTuple{level::Float64, low::Float64, high::Float64}

"""Half-width of a 95% range, in standard deviations."""
const RANGE_WIDTH = 1.96

"""Input reads the copy-number estimate starts from, at the ordinary level."""
const INPUT_PRIOR_READS = 20

"""Expected reads below which a block is treated as not visible."""
const MIN_EXPECTED_READS = 0.02

"""Given a log level and its variance, the level and its 95% range."""
function _log_range(log_level::Real, variance::Real)::LevelRange
    margin = RANGE_WIDTH * sqrt(variance)
    return (
        level = exp(log_level),
        low = exp(log_level - margin),
        high = exp(log_level + margin),
    )
end

"""How many times higher the top of a range is than its bottom."""
fold_width(range::LevelRange) = range.high / range.low

"""Given a model and block centres in kb, the covariance of the log levels."""
function _prior_covariance(model::SpreadModel, centres_kb::AbstractVector{<:Real})
    return [
        model.near * exp(-abs(centre_a - centre_b) / model.reach_kb) +
        model.broad +
        (index_a == index_b) * model.patch for (index_a, centre_a) in enumerate(centres_kb),
        (index_b, centre_b) in enumerate(centres_kb)
    ]
end

"""
Given the `reads` seen and the number `expected` at level 1 in some blocks, find
their most likely log levels under Poisson counting and a Gaussian prior with
mean `centre` and inverse covariance `precision`. Newton's method, halving a
step that overshoots.
"""
function _peak_log_levels(reads, expected, precision, centre::Real)
    objective(levels) =
        sum(reads .* levels .- expected .* exp.(levels)) -
        sum((levels .- centre) .* (precision * (levels .- centre))) / 2
    levels = fill(Float64(centre), length(reads))
    score = objective(levels)
    for _ = 1:100
        rates = expected .* exp.(levels)
        gradient = reads .- rates .- precision * (levels .- centre)
        step = _add_diagonal(precision, rates) \ gradient
        while !(objective(levels .+ step) >= score) && maximum(abs, step) > 1e-9
            step ./= 2
        end
        gain = objective(levels .+ step) - score
        gain >= 0 || break
        levels .+= step
        score += gain
        gain < 1e-8 && break
    end
    return levels
end

"""Given a square `matrix`, return a copy with `values` added to its diagonal."""
function _add_diagonal(matrix::AbstractMatrix, values::AbstractVector)
    result = copy(matrix)
    for index in eachindex(values)
        result[index, index] += values[index]
    end
    return result
end

"""
Given the `reads` seen and the number `expected` at level 1 in every block,
estimate the log level of the blocks `wanted` from all visible ones. Returns
their mean and covariance (a Gaussian approximation around the peak).
"""
function _log_levels(model::SpreadModel, prior::AbstractMatrix, reads, expected, wanted)
    visible = findall(>(MIN_EXPECTED_READS), expected)
    isempty(visible) && return fill(model.centre, length(wanted)), prior[wanted, wanted]
    precision = inv(prior[visible, visible])
    levels = _peak_log_levels(reads[visible], expected[visible], precision, model.centre)
    spread = inv(_add_diagonal(precision, expected[visible] .* exp.(levels)))
    weights = prior[wanted, visible] * precision
    covariance =
        prior[wanted, wanted] .- weights * prior[visible, wanted] .+
        weights * spread * permutedims(weights)
    return model.centre .+ weights * (levels .- model.centre), covariance
end

"""
Given the mean and covariance of some blocks' log levels, the log of their
average level, weighted by `weights`, and its variance. An average of correlated
log-normal values is treated as log-normal with the same mean and variance.
"""
function _average_log_level(means, covariance, weights = ones(length(means)))
    block_means = [
        weights[index] * exp(means[index] + covariance[index, index] / 2) for
        index in eachindex(means)
    ]
    second_moment = sum(block_means .* permutedims(block_means) .* exp.(covariance))
    variance = log(second_moment / sum(block_means)^2)
    return log(sum(block_means) / sum(weights)) - variance / 2, variance
end

"""
Given reads shared between copies in a ChIP and an Input library, and the reads
each has in a fully visible block at level 1, the average level of the copies.
How many copies there are cancels out. The range covers counting noise only.
"""
function family_average(
    chip_reads::Real,
    input_reads::Real,
    chip_depth::Real,
    input_depth::Real,
)::LevelRange
    ratio = (chip_reads + 0.5) / (input_reads + 0.5) * input_depth / chip_depth
    return _log_range(log(ratio), 1 / (chip_reads + 0.5) + 1 / (input_reads + 0.5))
end

"""
Given a library and the columns of `ordinary` genes, its mean number of unique
reads per fully visible block. That is what level 1 looks like.
"""
function _block_depth(counts::BlockCounts, ordinary::AbstractVector{<:Integer})
    n_positions = sum(Int, @view counts.unique_positions[:, ordinary])
    n_reads = sum(Int, @view counts.unique_reads[:, ordinary])
    n_reads > 0 || throw(ArgumentError("the ordinary genes have no unique reads"))
    return n_reads / (n_positions / 2counts.block_size)
end

"""Given a sample's two libraries and `ordinary` columns, both depths."""
_sample_depths(chip::BlockCounts, input::BlockCounts, ordinary) =
    (chip = _block_depth(chip, ordinary), input = _block_depth(input, ordinary))

"""Given gene IDs, the columns that hold them; throws when there are none."""
function _gene_columns(counts::BlockCounts, gene_ids)
    columns = findall(in(Set{String}(gene_ids)), counts.gene_ids)
    isempty(columns) && throw(ArgumentError("none of the given genes is in the counts"))
    return columns
end

"""One gene's visible share of every block, and its unique reads there."""
struct BlockReads
    share::Vector{Float64}
    chip::Vector{Int}
    input::Vector{Int}
end

"""Given a sample's two libraries and a gene's column, its [`BlockReads`](@ref)."""
BlockReads(chip::BlockCounts, input::BlockCounts, gene::Integer) = BlockReads(
    view(chip.unique_positions, :, gene) ./ 2chip.block_size,
    view(chip.unique_reads, :, gene),
    view(input.unique_reads, :, gene),
)

"""
Given one gene's reads and the sample's depths, the ChIP reads expected in every
block at level 1. Input over the same sequence corrects for copy number.
"""
function _expected_reads(reads::BlockReads, depths)
    input_ratio =
        (sum(reads.input) + INPUT_PRIOR_READS) /
        (depths.input * sum(reads.share) + INPUT_PRIOR_READS)
    return reads.share .* depths.chip .* input_ratio
end

"""Rows of the two blocks that meet at the start site."""
_site_rows(blocks) = findall(in((-1, 0)), blocks)

"""Centres of `counts.blocks` in kb from the start site."""
_centres_kb(counts::BlockCounts) = (counts.blocks .+ 0.5) .* counts.block_size ./ 1000

"""
Given one gene's reads, the range of its own level over the blocks in rows
`site`, relative to Input over the same unique sequence.
"""
function _own_level(reads::BlockReads, depths, model, prior, site)
    expected = _expected_reads(reads, depths)
    levels = _log_levels(model, prior, reads.chip, expected, site)
    return _log_range(_average_log_level(levels...)...)
end

"""
    start_site_levels(chip, input, ordinary_genes; model, shared_blocks = 0:1,
                      min_shared_positions = 600) -> DataFrame

Given one sample's ChIP and Input [`BlockCounts`](@ref), estimate each gene's
level around its start site, `1` being the average over `ordinary_genes` (genes
that are unique throughout). One row per gene, with two separate estimates:
`own_*` from its unique reads nearby, and `family_*`, the average of all copies,
from the shared reads in `shared_blocks` (`NaN` under `min_shared_positions`).

**NOTE:** every gene gets an own level, however wide its range; decide with
[`report_levels`](@ref) which to use. See `docs/start_sites.md`.
"""
function start_site_levels(
    chip::BlockCounts,
    input::BlockCounts,
    ordinary_genes;
    model::SpreadModel,
    shared_blocks::AbstractUnitRange{<:Integer} = 0:1,
    min_shared_positions::Integer = 600,
)
    check_comparable(chip, input)
    depths = _sample_depths(chip, input, _gene_columns(chip, ordinary_genes))
    centres_kb = _centres_kb(chip)
    prior = _prior_covariance(model, centres_kb)
    rows = findall(in(shared_blocks), chip.blocks)
    shared(matrix, gene) = sum(Int, @view matrix[rows, gene])

    own = Vector{LevelRange}(undef, length(chip))
    Threads.@threads for gene in eachindex(own)
        reads = BlockReads(chip, input, gene)
        own[gene] = _own_level(reads, depths, model, prior, _site_rows(chip.blocks))
    end
    n_shared = [shared(chip.shared_positions, gene) for gene in eachindex(own)]
    family = map(eachindex(own)) do gene
        n_shared[gene] < min_shared_positions && return LevelRange((NaN, NaN, NaN))
        return family_average(
            shared(chip.shared_reads, gene),
            shared(input.shared_reads, gene),
            depths.chip,
            depths.input,
        )
    end
    return DataFrame(;
        gene = chip.gene_ids,
        own_level = getfield.(own, :level),
        own_low = getfield.(own, :low),
        own_high = getfield.(own, :high),
        family_level = getfield.(family, :level),
        family_low = getfield.(family, :low),
        family_high = getfield.(family, :high),
        shared_positions = n_shared,
        mean_places = [
            shared(chip.shared_places, gene) / n_shared[gene] for gene in eachindex(own)
        ],
        nearest_unique_kb = [
            _nearest_unique(
                view(chip.unique_positions, :, gene),
                centres_kb,
                chip.block_size,
            ) for gene in eachindex(own)
        ],
    )
end

"""
Given one gene's unique positions per block, the distance in kb from its start
site to the centre of the nearest block that is at least a quarter unique.
Returns `Inf` when there is none.
"""
function _nearest_unique(positions::AbstractVector, centres_kb, block_size::Integer)
    return minimum(
        abs(centre) for
        (centre, count) in zip(centres_kb, positions) if count >= block_size / 2;
        init = Inf,
    )
end

"""
    report_levels(samples; max_own_fold = 5, max_family_fold = 3) -> DataFrame

Given `sample name => `[`start_site_levels`](@ref) pairs, decide per gene what
can be reported: `"own level"`, `"family average"` or `"can't tell"`. An estimate
is usable when the top of its range is under `max_*_fold` times the bottom **in
every sample**; own level goes first. Level columns are prefixed with the sample
name.
"""
function report_levels(samples; max_own_fold::Real = 5, max_family_fold::Real = 3)
    tables = [String(name) => table for (name, table) in samples]
    isempty(tables) && throw(ArgumentError("no samples given"))
    genes = last(first(tables)).gene
    all(table -> table.gene == genes, last.(tables)) ||
        throw(ArgumentError("the samples do not cover the same genes in the same order"))
    widest(kind) = reduce(
        (widths, other) -> max.(widths, other),
        table[!, "$(kind)_high"] ./ table[!, "$(kind)_low"] for (_, table) in tables
    )
    own_fold, family_fold = widest("own"), widest("family")
    own_usable, family_usable = own_fold .< max_own_fold, family_fold .< max_family_fold
    report = map(own_usable, family_usable) do own, family
        return own ? "own level" : family ? "family average" : "can't tell"
    end
    result =
        DataFrame(; gene = genes, report, own_usable, family_usable, own_fold, family_fold)
    for (name, table) in tables, kind in ("own", "family"), part in ("level", "low", "high")
        result[!, "$(name)_$(kind)_$(part)"] = table[!, "$(kind)_$(part)"]
    end
    return result
end
