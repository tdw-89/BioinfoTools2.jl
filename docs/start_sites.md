# Levels at the start sites of recent duplicates

`Data.StartSites` loads read counts made by [UniMap.jl](https://github.com/tdw-89/UniMap.jl), and
`Modeling.start_site_levels` turns them into a ChIP level per gene, relative to Input, with a 95% range. It is
meant for genes with near-identical copies, where most reads cannot be assigned to one copy.

## Workflow

```sh
unimap matches -f genome.fa -l genes.bed -o matches -L 50              # once per genome and gene set
unimap count -m matches -b chip.bam -o counts/a_chip --exclude-chroms chrX,chrY    # once per library
unimap count -m matches -b input.bam -o counts/a_input --exclude-chroms chrX,chrY
```

```julia
using BioinfoTools2.StartSites, BioinfoTools2.Modeling

chip, input = load_block_counts("counts/a_chip"), load_block_counts("counts/a_input")
sample_a = start_site_levels(chip, input, ordinary_genes; model = GORILLA_H3K27ME3)
report = report_levels(["a" => sample_a, "b" => sample_b])
families = start_site_families("matches", report.gene; exclude = ["chrX", "chrY"])
```

- **Level 1 is the average over `ordinary_genes`**: genes that are unique throughout, given to `unimap matches`
  along with the duplicates. A few hundred is plenty.
- Gene IDs are UniMap's locus IDs. For NCBI annotations these lack the `gene-` prefix that `Reference` keeps.
- Reads are single-end. `unimap count` refuses read pairs.

## The two estimates

**A gene's own level** comes from its unique reads within 50 kb. The log level is taken to vary smoothly along the
chromosome, so nearby blocks count for more. A `SpreadModel` describes how alike two blocks are:

| field | meaning | `GORILLA_H3K27ME3` |
|---|---|---|
| `near`, `reach_kb` | variance shared by nearby blocks, fading as `exp(-distance / reach_kb)` | 0.8, 16 |
| `broad` | variance shared by the whole surroundings | 0.3 |
| `patch` | variance private to a block | 0.08 |
| `centre` | typical log level | -0.4 |

Counts are Poisson. The result is the average of the two blocks that meet at the start site, divided by Input over
the same unique sequence, which allows for a different copy number in the sample. With no unique sequence nearby, the
range is about as wide as the prior: that means "we don't know".

**The family average** is shared ChIP reads over shared Input reads in the first two blocks of the gene. How many copies
there are cancels out, even copies missing from the reference. It cannot say which copy carries the mark, and a
high average does not mean every copy is high. Its range covers counting noise only.

`report_levels` uses a gene's own level if its range is under 5-fold in every sample, else the family average if that is
under 3-fold, else `"can't tell"`. These limits are a choice.

Genes of one family share reads, so their family averages are not independent. Count each family once, using
`start_site_families`.

## Before using it on other data

`GORILLA_H3K27ME3` was fitted to one mark, in one species, with 1 kb blocks. Another mark needs its own values. The
fit, and the tests that hide unique reads and predict them, are still in
[UniMapSandbox.jl](https://github.com/tdw-89/UniMapSandbox.jl) (`scripts/12_start_sites.jl`, `fit` and `hidden`), with the
results in section 14 of its write-up.

## Accuracy of the ranges

- **Family average:** the range is `log ratio ± 1.96 * sqrt(1/(chip + 0.5) + 1/(input + 0.5))`. For true levels of 0.3 to 3
  and 15 to 200 Input reads, it held the truth in 94.9-96.3% of 4,000 simulations each.
- **Own level:** for counts simulated from the model itself, with random gaps, it held the truth in 95.0% of 1,200 genes.
  That checks the arithmetic, not whether the model suits real genes; the sandbox tests do that.
- The average of two blocks is treated as log-normal. Against 100,000 random draws for 593 gorilla genes, the ends of
  the range were off by at most 6%, and by over 2% at the low end in 3% of genes.
