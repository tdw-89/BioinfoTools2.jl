#= Projecting gene pairs of one species onto another through their orthologs.
   Included into `Orthologs`; see "Projecting gene pairs" in `docs/clade.md`. =#

"""The columns [`project_pairs`](@ref) adds for each side of a pair, suffixed `_1` and `_2`."""
const PROJECTION_COLUMNS = [
    "orthogroup",
    "source_protein",
    "target_gene",
    "target_protein",
    "one_to_one",
    "n_orthologs",
    "status",
]

"""
Given the path to an OrthoFinder `Duplications.tsv`, read which gene-tree nodes
it lists. Returns a `Set` of `(orthogroup, node_label)`, as [`node_label`](@ref)
names nodes.
"""
function duplication_nodes(path::AbstractString)
    columns = ["Orthogroup", "Gene Tree Node"]
    table = CSV.read(path, DataFrame; delim = '\t', select = columns, types = String)
    issubset(columns, names(table)) || throw(
        ArgumentError(
            "\"$path\" lacks $(join(columns, " or ")); is it a Duplications.tsv?",
        ),
    )
    return Set(zip(table[!, "Orthogroup"], table[!, "Gene Tree Node"]))
end

"""
Given a clade and a species that must have a genome, find its position. Returns
it; throws when none of the species' gene-tree leaves is placed on a gene.
"""
function _placed_position(clade::Clade, species::AbstractString)
    position = _species_position(clade, species)
    isempty(clade.genes[position].keys) && throw(
        ArgumentError("project_pairs needs gene IDs, but `$species` has no genome loaded"),
    )
    return position
end

"""
Given ortholog pairs, check that each pair's common ancestor is a speciation
absent from `duplications`. Returns `nothing`; throws on the first that is not.
"""
function _check_speciations(clade::Clade, source, target, edges::DataFrame, duplications)
    for edge in eachrow(edges)
        ancestor =
            common_ancestor(clade, source => edge.protein_a, target => edge.protein_b)
        label = node_label(gene_tree(clade, edge.orthogroup), ancestor.node)
        ancestor.event == :speciation &&
            !((edge.orthogroup, label) in duplications) &&
            continue
        throw(
            ArgumentError(
                "$(edge.orthogroup) $label is a duplication, but separates the orthologs " *
                "$(edge.protein_a) and $(edge.protein_b)",
            ),
        )
    end
    return nothing
end

"""
Given source `genes`, list their orthologs in `target`, one row each, sorted by
gene. Returns a `DataFrame` (`source_gene`, `target_gene`, `target_protein`,
`one_to_one`, `n_orthologs`); throws on an ortholog placed on no gene, or a gene
pair joined by several protein pairs.
"""
function _projection_edges(clade::Clade, source, target, genes::Set{String}, duplications)
    edges = filter(:gene_a => in(genes), ortholog_pairs(clade, source, target))
    unplaced = findfirst(ismissing, edges.gene_b)
    isnothing(unplaced) || throw(
        ArgumentError("$target protein $(edges.protein_b[unplaced]) is placed on no gene"),
    )
    isnothing(duplications) ||
        _check_speciations(clade, source, target, edges, duplications)
    sort!(edges, [:gene_a, :gene_b, :protein_b])
    allunique(edges, [:gene_a, :gene_b]) || throw(
        ArgumentError("several protein pairs join one $source gene to one $target gene"),
    )
    counts = Dict{String,Int}()
    foreach(gene -> counts[gene] = get(counts, gene, 0) + 1, edges.gene_a)
    return DataFrame(
        source_gene = edges.gene_a,
        target_gene = edges.gene_b,
        target_protein = edges.protein_b,
        one_to_one = edges.one_to_one,
        n_orthologs = Int[counts[gene] for gene in edges.gene_a],
    )
end

"""Given one side's source gene, orthogroup and ortholog count, why it is or isn't mapped."""
_side_status(gene, orthogroup, n_orthologs) =
    ismissing(gene) ? "no_source_gene" :
    ismissing(orthogroup) ? "source_not_in_orthogroups" :
    n_orthologs == 0 ? "no_target_ortholog" : "mapped"

"""Given a projected row, classify the pair its two target genes make."""
function _pair_status(row)
    n_mapped = count(>(0), (row.n_orthologs_1, row.n_orthologs_2))
    n_mapped == 0 && return "neither_mapped"
    n_mapped == 1 && return "one_side_mapped"
    row.target_gene_1 == row.target_gene_2 && return "same_target_locus"
    return row.one_to_one_1 && row.one_to_one_2 ? "strict_1to1_pair" : "distinct_non_1to1"
end

"""
    project_pairs(clade, source, target, pairs; columns, duplications = nothing)

Given a table of `source` gene pairs, their gene IDs (or `missing`) in the two
`columns`, map each side to its `target` orthologs independently. Returns `pairs`
with [`PROJECTION_COLUMNS`](@ref) per side and a `pair_status`. With
`duplications` (see [`duplication_nodes`](@ref)), throws if an ortholog pair
meets at a listed node.

**NOTE:** a pair becomes one row per combination of target genes, so don't count
rows as pairs. An unmapped side stays, with its reason in `status_1`/`status_2`.
"""
function project_pairs(
    clade::Clade,
    source::AbstractString,
    target::AbstractString,
    pairs::DataFrame;
    columns,
    duplications = nothing,
)
    added = ["$(name)_$side" for side = 1:2 for name in PROJECTION_COLUMNS]
    clashes = intersect(names(pairs), [added; "pair_status"])
    isempty(clashes) || throw(
        ArgumentError(
            "`pairs` already has $(join(clashes, ", ")), which project_pairs adds",
        ),
    )
    index = clade.genes[_placed_position(clade, source)]
    _placed_position(clade, target)
    forest = clade.gene_trees

    genes =
        Set{String}(skipmissing(Iterators.flatten(pairs[!, column] for column in columns)))
    leaves = Dict(gene => _lookup(index, gene) for gene in genes)
    filter!(entry -> entry.second != 0, leaves)
    orthogroups =
        Dict(gene => forest.orthogroups[_tree_of(forest, leaf)] for (gene, leaf) in leaves)
    proteins = Dict(gene => forest.protein[leaf] for (gene, leaf) in leaves)
    edges = _projection_edges(clade, source, target, genes, duplications)

    result = copy(pairs)
    for (side, column) in enumerate(String.(columns))
        result[!, "orthogroup_$side"] =
            [get(orthogroups, gene, missing) for gene in result[!, column]]
        result[!, "source_protein_$side"] =
            [get(proteins, gene, missing) for gene in result[!, column]]
        result = leftjoin(
            result,
            rename(name -> "$(name)_$side", edges);
            on = column => "source_gene_$side",
            matchmissing = :notequal,
            order = :left,
        )
        counts = coalesce.(result[!, "n_orthologs_$side"], 0)
        result[!, "n_orthologs_$side"] = counts
        result[!, "status_$side"] =
            _side_status.(result[!, column], result[!, "orthogroup_$side"], counts)
    end
    result.pair_status = String[_pair_status(row) for row in eachrow(result)]
    return result
end
