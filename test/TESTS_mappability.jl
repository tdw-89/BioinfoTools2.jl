using BioinfoTools2.Reference
using BioinfoTools2.Data
using BioinfoTools2.Data.Methylation
using BioinfoTools2.Data.Mappability
using BioinfoTools2.Exploration
using IntervalTrees
using StructArrays
using Test
using Zarr

# A UniMap run on the mappability pipeline's test fixture (three chromosomes,
# seven protein-coding genes, 1 kb flanks so that uniqB and nearC overlap), with
# the loci.tsv and GFF3 it was built from. dupA has a paralog on chr2.
const MP_DIR = joinpath(@__DIR__, "data", "unimap")
const MP_ZARR = joinpath(MP_DIR, "mappability.zarr")
const MP_LOCI = joinpath(MP_DIR, "loci.tsv")
const MP_GFF = joinpath(MP_DIR, "annotation.gff3")

"""Load a GFF3 into a fresh genome."""
function mp_genome(path)
    species = Species("fixture")
    add_features!(path, species.genome)
    return species.genome
end

"""Write a copy of the fixture GFF3 with `edit` applied to each gene line."""
function mp_edited_gff(edit)
    path = tempname() * ".gff3"
    open(path, "w") do io
        for line in eachline(MP_GFF)
            fields = split(line, '\t')
            println(io, length(fields) == 9 && fields[3] == "gene" ? edit(fields) : line)
        end
    end
    return path
end

"""Shift a GFF3 feature line by `offset` bases."""
mp_shifted(fields, offset) = join(
    [
        fields[1:3];
        string(parse(Int, fields[4]) + offset);
        string(parse(Int, fields[5]) + offset);
        fields[6:9]
    ],
    '\t',
)

@testset "Mappability" begin
    genome = mp_genome(MP_GFF)
    store = zopen(MP_ZARR; consolidated = true)
    store_loci = store.attrs["loci"]
    read_lengths, fragment_lengths, cutoffs = (
        Int.(store.attrs[key]) for
        key in ("read_lengths", "fragment_lengths", "mapq_cutoffs")
    )
    cache = convert_unimap(MP_ZARR, mktempdir(), genome; channels = :all, loci = MP_LOCI)
    channels = mappability_channels(cache)

    @testset "conversion is lossless" begin
        @test length(channels) ==
              length(read_lengths) * length(fragment_lengths) * length(cutoffs)
        matches = Bool[]
        for channel in channels
            data = read_mappability(cache; channel...)
            iL, iF, ic = findfirst(==(channel.L), read_lengths),
            findfirst(==(channel.F), fragment_lengths),
            findfirst(==(channel.mapq_cutoff), cutoffs)
            for locus in store_loci
                first_base, last_base = locus["start0"] + 1, locus["end0"]
                rows = (locus["offset"]+1):(locus["offset"]+last_base-first_base+1)
                expected = (
                    store["n_simulated"][rows, iF, iL],
                    store["n_correct"][rows, iF, ic, iL],
                    store["n_ectopic"][rows, iF, ic, iL],
                )
                runs = runs_in_range(data, locus["chrom"], first_base, last_base)
                push!(matches, expand_counts(runs, first_base, last_base) == expected)
            end
        end
        @test all(matches)
    end

    @testset "overlapping loci are stored once" begin
        span(id) = (
            locus = only(filter(l -> l["locus_id"] == id, store_loci));
            (locus["start0"], locus["end0"])
        )
        @test span("uniqB")[2] > span("nearC")[1]   # the fixture really overlaps them
        disjoint = Bool[]
        for channel in channels,
            runs in values(read_mappability(cache; channel...).scaffolds)

            push!(
                disjoint,
                issorted(runs.start) && all(runs.start[2:end] .> runs.stop[1:(end-1)]),
            )
        end
        @test all(disjoint)
    end

    @testset "genome matching" begin
        manifest = mappability_manifest(cache)
        @test manifest["genome_match"]["n_matched"] == length(store_loci)
        loose = convert_unimap(MP_ZARR, mktempdir(), genome; channels = [(50, 200, 2)])
        @test occursin(
            "inside locus span",
            mappability_manifest(loose)["genome_match"]["method"],
        )

        no_chr3 = tempname() * ".gff3"
        write(
            no_chr3,
            join(filter(line -> !startswith(line, "chr3"), readlines(MP_GFF)) .* '\n'),
        )
        @test_throws ArgumentError convert_unimap(
            MP_ZARR,
            mktempdir(),
            mp_genome(no_chr3);
            channels = :all,
        )

        shifted = mp_genome(mp_edited_gff(fields -> mp_shifted(fields, 25_000)))
        @test_throws ArgumentError convert_unimap(
            MP_ZARR,
            mktempdir(),
            shifted;
            channels = :all,
            loci = MP_LOCI,
        )
        one_off = mp_genome(
            mp_edited_gff(
                fields ->
                    occursin("ID=gene-dupA", fields[9]) ? mp_shifted(fields, 1) :
                    join(fields, '\t'),
            ),
        )
        @test_logs (:warn, r"1 of 7 loci") match_mode = :any convert_unimap(
            MP_ZARR,
            mktempdir(),
            one_off;
            loci = MP_LOCI,
            channels = [(50, 200, 2)],
        )
    end

    @testset "channels, adding, overwrite and compression" begin
        @test_throws ArgumentError convert_unimap(MP_ZARR, mktempdir(), genome)   # no channels named
        @test_throws ArgumentError convert_unimap(
            MP_ZARR,
            mktempdir(),
            genome;
            channels = [(50, 999, 2)],
        )
        subset_dir = mktempdir()
        convert_unimap(
            MP_ZARR,
            subset_dir,
            genome;
            channels = [(50, 200, 2), (30, 80, 0)],
            compress = nothing,
        )
        @test mappability_channels(subset_dir) ==
              [(L = 50, F = 200, mapq_cutoff = 2), (L = 30, F = 80, mapq_cutoff = 0)]
        @test_throws ArgumentError read_mappability(
            subset_dir;
            L = 50,
            F = 50,
            mapq_cutoff = 2,
        )

        # A second call adds only the channels the cache lacks, leaving the rest.
        first_file = joinpath(subset_dir, "L50_F200_q2", "chr1.arrow")
        written = mtime(first_file)
        convert_unimap(MP_ZARR, subset_dir, genome; channels = [(50, 200, 2), (50, 50, 2)])
        @test length(mappability_channels(subset_dir)) == 3 && mtime(first_file) == written
        @test mappability_manifest(subset_dir)["compress"] == "none"
        added = read_mappability(subset_dir; L = 50, F = 50, mapq_cutoff = 2)
        @test all(
            scaffold ->
                collect(added[scaffold]) ==
                collect(read_mappability(cache; L = 50, F = 50, mapq_cutoff = 2)[scaffold]),
            keys(added),
        )

        # Uncompressed and memory-mapped, or compressed and converted with every
        # other channel: the same runs either way.
        mapped = read_mappability(subset_dir; L = 50, F = 200, mapq_cutoff = 2)
        full = read_mappability(cache; L = 50, F = 200, mapq_cutoff = 2)
        @test all(
            scaffold -> collect(mapped[scaffold]) == collect(full[scaffold]),
            keys(full),
        )

        # A cache of another store is refused unless replaced; a non-cache never is.
        other = mktempdir()
        cp(subset_dir, other; force = true)
        manifest_path = joinpath(other, "manifest.toml")
        write(
            manifest_path,
            replace(
                read(manifest_path, String),
                r"genome_checksum = \"[0-9a-f]*\"" => "genome_checksum = \"other\"",
            ),
        )
        @test_throws ArgumentError convert_unimap(
            MP_ZARR,
            other,
            genome;
            channels = [(30, 50, 0)],
        )
        convert_unimap(MP_ZARR, other, genome; channels = [(30, 50, 0)], overwrite = true)
        @test mappability_channels(other) == [(L = 30, F = 50, mapq_cutoff = 0)]
        not_a_cache = mktempdir()
        touch(joinpath(not_a_cache, "keep.txt"))
        @test_throws ArgumentError convert_unimap(
            MP_ZARR,
            not_a_cache,
            genome;
            channels = :all,
            overwrite = true,
        )
        @test isfile(joinpath(not_a_cache, "keep.txt"))
    end

    data = read_mappability(cache; L = 50, F = 200, mapq_cutoff = 2)

    @testset "queries" begin
        @test isempty(runs_in_range(data, "chr1", 20, 10))
        @test isnothing(runs_in_range(data, "chrX", 1, 10))
        positions = collect(9_000:14_000)   # dupA's locus, and a little either side
        @test isequal(
            mappability_at(data, "chr1", positions),
            per_base(data, "chr1", 9_000, 14_000),
        )
        @test all(isnan, per_base(data, "chr1", 45_000, 45_100))   # no locus there
        @test all(isnan, mappability_at(data, "chrX", [1, 2]))
        run = data["chr1"][1]
        @test map_back(run) == run.n_correct / run.n_simulated
        @test log2_ratio(run, 0.5) ==
              Float32(log2((run.n_correct + 0.5) / (run.n_ectopic + 0.5)))
        @test_throws ArgumentError metric_function(:nonsense, 0.5)
    end

    frequency = feature_frequency(genome, :gene, data; flank = 500)

    @testset "feature_frequency" begin
        @test sort!(collect(keys(frequency.features))) == sort!(
            [
                "gene-" .* ["dupA", "uniqB", "nearC", "edgeD", "revE", "nblkF", "sameG"];
                "gene-pseudo1";
                "rna-lnc1"
            ],
        )
        # Brute force: each region base's genomic position, read back per base.
        agrees = Bool[]
        for (scaffold, tree) in get_feature(genome, :gene), interval in tree
            gene_id = feature_id(genome, interval)
            negative = parse_strand(interval.value) == get_strand('-')
            region_start, region_end = Int(interval.first) - 500, Int(interval.last) + 500
            genomic = negative ? (region_end:-1:region_start) : (region_start:region_end)
            values = [
                base < 1 ? NaN32 : only(mappability_at(data, scaffold, [base])) for
                base in genomic
            ]
            measured = findall(isfinite, values)
            levels = FeatureLevels(frequency.features[gene_id])
            push!(agrees, levels.bases == measured && levels.levels == values[measured])
        end
        @test all(agrees)
    end

    @testset "mapq_weighted_recall" begin
        @test mapq_confidence(0) == 0 &&
              mapq_confidence(10) ≈ 0.9 &&
              mapq_confidence(30) ≈ 0.999
        recall_channels = [
            read_mappability(cache; L = 50, F = 200, mapq_cutoff = cutoff) for
            cutoff in cutoffs
        ]
        expand(recall) = Dict(id => FeatureLevels(runs) for (id, runs) in recall.features)
        lower = expand(mapq_weighted_recall(genome, :gene, recall_channels; flank = 500))
        upper = expand(
            mapq_weighted_recall(
                genome,
                :gene,
                recall_channels;
                flank = 500,
                bound = :upper,
            ),
        )
        @test keys(lower) == keys(frequency.features)
        bracketed = [
            lower[id].bases == upper[id].bases &&
                all(0 .<= lower[id].levels .<= upper[id].levels .<= 1) for
            id in keys(lower)
        ]
        @test all(bracketed)
        @test lower["gene-dupA"].levels != upper["gene-dupA"].levels

        # A single band counted at weight 1 is plain map_back at cutoff 0.
        at_zero = first(recall_channels)
        single = expand(
            mapq_weighted_recall(genome, :gene, [at_zero]; flank = 500, bound = :upper),
        )
        plain = expand(feature_frequency(genome, :gene, at_zero; flank = 500))
        same_as_map_back = [
            single[id].bases == plain[id].bases &&
                single[id].levels == plain[id].levels &&
                single[id].weights == plain[id].weights for id in keys(plain)
        ]
        @test all(same_as_map_back)
        only_unique = mapq_weighted_recall(
            genome,
            :gene,
            recall_channels;
            flank = 500,
            features = Set(["gene-uniqB"]),
        )
        @test collect(keys(only_unique.features)) == ["gene-uniqB"]
        @test only_unique.metric === :mapq_weighted_recall

        @test_throws ArgumentError mapq_weighted_recall(
            genome,
            :gene,
            recall_channels[2:end],
        )
        @test_throws ArgumentError mapq_weighted_recall(
            genome,
            :gene,
            reverse(recall_channels),
        )
        @test_throws ArgumentError mapq_weighted_recall(
            genome,
            :gene,
            [at_zero, read_mappability(cache; L = 50, F = 120, mapq_cutoff = 2)],
        )
        @test_throws ArgumentError mapq_weighted_recall(
            genome,
            :gene,
            recall_channels;
            bound = :middle,
        )
    end

    @testset "runs summarise exactly as per-base levels" begin
        per_base_frequency = MethylationFrequency(
            0,
            nothing,
            Dict(id => FeatureLevels(runs) for (id, runs) in frequency.features),
        )
        profiles_agree = [
            isequal(
                gene_profile(runs; flank = 500, body_bins = 20),
                gene_profile(FeatureLevels(runs); flank = 500, body_bins = 20),
            ) for runs in values(frequency.features)
        ]
        @test all(profiles_agree)
        @test isequal(
            mean_gene_profile(frequency; flank = 500, body_bins = 20),
            mean_gene_profile(per_base_frequency; flank = 500, body_bins = 20),
        )
        @test tss_window(frequency; flank = 500, window = 400) ==
              tss_window(per_base_frequency; flank = 500, window = 400)
        @test body_mean(frequency) == body_mean(per_base_frequency)
    end

    @testset "biology: the paralog maps poorly, unique genes don't" begin
        body = body_mean(frequency)
        @test body["gene-dupA"] < 0.5 &&
              body["gene-uniqB"] > 0.99 &&
              body["gene-revE"] > 0.99
        low = mappability_intervals(data, genome; below = 0.5)
        overlaps(scaffold, first_base, last_base) =
            !isempty(
                collect(
                    IntervalTrees.intersect(
                        low.scaffolds[scaffold],
                        (UInt32(first_base), UInt32(last_base)),
                    ),
                ),
            )
        @test overlaps("chr1", 10_500, 12_500) && !overlaps("chr1", 30_001, 33_000)
        intervals_low = [
            map_back(run) < 0.5 for run in data["chr1"] if any(
                interval -> interval.first <= run.start && run.stop <= interval.last,
                low.scaffolds["chr1"],
            )
        ]
        @test all(intervals_low)
    end

    @testset "mask_calls" begin
        # Calls in dupA (low), uniqB (high) and outside any locus, on two scaffolds.
        positions = UInt32[2_000, 11_000, 11_500, 31_000, 45_000]
        payloads = UInt32[pack_payload(3, 1) for _ in positions]
        calls = MethylationData(
            Dict(
                "chr1" => aggregated_calls(positions, payloads),
                "chr9" => aggregated_calls(UInt32[5], UInt32[pack_payload(1, 1)]),
            ),
        )
        values = mappability_at(data, "chr1", positions)
        for (unmeasured, keep_nan) in ((:drop, false), (:keep, true))
            masked = mask_calls(calls, data; below = 0.5, unmeasured)
            expected =
                positions[[isnan(value) ? keep_nan : value >= 0.5 for value in values]]
            @test collect(masked["chr1"].pos) == expected
            @test length(masked["chr9"]) == (keep_nan ? 1 : 0)
        end
    end

    @testset "binned_mappability" begin
        binned = binned_mappability(data; bin_size = 1000)
        # Bin 11 of chr1 is bases 10_001-11_000, inside dupA.
        runs = runs_in_range(data, "chr1", 10_001, 11_000)
        simulated, correct, _ = expand_counts(runs, 10_001, 11_000)
        measured = simulated .> 0
        @test binned["chr1"][11] ≈ sum(correct[measured]) / sum(simulated[measured])
        @test isnan(binned["chr1"][20])   # 19_001-20_000: between loci
        @test length(binned["chr1"]) == 36   # bins stop at the last run (nearC's locus ends at 36_000)
    end

    @testset "scalar metrics and read_fai" begin
        @test map_back(8, 10) == Float32(0.8) && isnan(map_back(0, 0))
        @test ectopic_rate(3, 10) == Float32(0.3) && isnan(ectopic_rate(0, 0))
        @test log2_ratio(8, 0) == Float32(log2(8.5 / 0.5)) && isnan(log2_ratio(0, 0))

        fai_path = tempname() * ".fai"
        write(fai_path, "chr1\t50000\t6\t60\t61\nchr2\t25000\t50840\t60\t61\n")
        @test read_fai(fai_path) == Dict("chr1" => 50_000, "chr2" => 25_000)
    end

    @testset "tar-backed Zarr store and read_unimap_locus" begin
        tar_work = mktempdir()
        tar_path = joinpath(tar_work, "mappability.zarr.tar")
        run(`tar -cf $tar_path -C $MP_DIR mappability.zarr`)

        dir_locus = read_unimap_locus(MP_ZARR, "dupA"; L = 50, F = 200, mapq_cutoff = 2)
        tar_locus = read_unimap_locus(tar_path, "dupA"; L = 50, F = 200, mapq_cutoff = 2)
        @test tar_locus.locus == dir_locus.locus
        @test tar_locus.channel == (L = 50, F = 200, mapq_cutoff = 2)
        @test tar_locus.n_simulated == dir_locus.n_simulated
        @test tar_locus.n_correct == dir_locus.n_correct
        @test tar_locus.n_ectopic == dir_locus.n_ectopic

        tar_cache = convert_unimap(
            tar_path,
            mktempdir(),
            genome;
            channels = [(50, 200, 2)],
            loci = MP_LOCI,
        )
        tar_data = read_mappability(tar_cache; L = 50, F = 200, mapq_cutoff = 2)
        @test all(
            scaffold -> collect(tar_data[scaffold]) == collect(data[scaffold]),
            keys(data),
        )
    end

    @testset "run metadata, loci, tiling and Parquet readers" begin
        run_dir = mktempdir()
        mkpath(joinpath(run_dir, "loci"))
        mkpath(joinpath(run_dir, "simulation"))
        mkpath(joinpath(run_dir, "scores"))
        cp(MP_LOCI, joinpath(run_dir, "loci", "loci.tsv"))
        write(
            joinpath(run_dir, "simulation", "regions.tsv"),
            "locus_id\tchrom\tstart0\tend0\tstrand\tgene_start0\tgene_end0\tquery\tupstream_flank_overlaps\tdownstream_flank_overlaps\n" *
            "dupA\tchr1\t9000\t14000\t.\t9000\t14000\tdupA\t\t\n",
        )
        write(
            joinpath(run_dir, "simulation", "tiling.tsv"),
            "region_id\tL\tF\tstep\tfirst_start0\tlast_start0\tn_starts\tn_skipped_N\tn_pairs\n" *
            "dupA\t50\t200\t10\t8806\t13996\t520\t0\t520\n",
        )
        write(
            joinpath(run_dir, "scores", "score.toml"),
            "[reference]\nfasta = \"ref.fna\"\nsha256 = \"abc123\"\n" *
            "[simulation.grid]\nread_lengths = [50]\nfragment_lengths = [100, 200]\n" *
            "step = 10\norientation = \"plus\"\ndedup_channels = true\n" *
            "[scoring]\nmapq_cutoffs = [2, 10]\ntolerance = 0\nfragment_mapq_rule = \"min\"\n",
        )

        ddb = BioinfoTools2.Data.Mappability.DuckDB
        conn = ddb.DB()
        try
            sum_pq = joinpath(run_dir, "scores", "misplacement_summary.parquet")
            bleed_pq = joinpath(run_dir, "scores", "bleed_matrix.parquet")
            sites_pq = joinpath(run_dir, "scores", "misplaced_sites.parquet")
            ddb.execute(
                conn,
                "COPY (SELECT 'dupA' AS locus_id, 'chr1' AS chrom, CAST(50 AS INT) AS L, " *
                "CAST(200 AS INT) AS F, CAST(2 AS INT) AS mapq_cutoff, CAST(520 AS BIGINT) AS n_fragments, " *
                "CAST(0 AS BIGINT) AS n_skipped_N, CAST(0 AS BIGINT) AS n_missing, " *
                "CAST(2 AS BIGINT) AS n_not_proper, CAST(400 AS BIGINT) AS n_kept, " *
                "CAST(390 AS BIGINT) AS n_correct_kept, CAST(10 AS BIGINT) AS n_wrong_kept, " *
                "0.025 AS frac_wrong_kept, 0.75 AS frac_correct, CAST(4 AS BIGINT) AS n_ectopic_landed, " *
                "CAST(20 AS INT) AS min_denominator) TO '$sum_pq' (FORMAT PARQUET)",
            )
            ddb.execute(
                conn,
                "COPY (SELECT 'dupA' AS origin_locus, 'dupB' AS dest_locus, CAST(50 AS INT) AS L, " *
                "CAST(200 AS INT) AS F, CAST(2 AS INT) AS mapq_cutoff, CAST(10 AS BIGINT) AS n_fragments) " *
                "TO '$bleed_pq' (FORMAT PARQUET)",
            )
            ddb.execute(
                conn,
                "COPY (SELECT 'dupA' AS origin_locus, CAST(50 AS INT) AS L, 'chr2' AS dest_chrom, " *
                "CAST(1000 AS BIGINT) AS dest_bin_start0, CAST(2000 AS BIGINT) AS dest_bin_end0, " *
                "'dupB' AS dest_locus, CAST(6 AS INT) AS fragment_mapq, CAST(10 AS BIGINT) AS n_fragments) " *
                "TO '$sites_pq' (FORMAT PARQUET)",
            )
        finally
            ddb.close(conn)
        end

        meta = read_unimap_metadata(run_dir)
        @test meta.reference.sha256 == "abc123"
        @test meta.grid.max_insert == 200 && meta.scoring.mapq_cutoffs == [2, 10]

        loaded_loci = read_unimap_loci(run_dir; store = store)
        @test length(loaded_loci) == length(store_loci)
        @test first(loaded_loci).zarr_offset == Int(first(store_loci)["offset"])

        trow = read_unimap_tiling(run_dir, "dupA"; L = 50, F = 200)
        @test !isnothing(trow) && trow.first_start0 == 8806 && trow.n_skipped_N == 0

        sdf = read_unimap_summary(run_dir; locus_id = "dupA", L = 50, F = 200, mapq_cutoff = 2)
        bdf = read_unimap_bleed(run_dir; locus_id = "dupB", L = 50, F = 200, mapq_cutoff = 2)
        stdf = read_unimap_sites(run_dir; locus_id = "dupA", L = 50)
        @test size(sdf, 1) == 1 && sdf.n_correct_kept[1] == 390
        @test size(bdf, 1) == 1 && bdf.origin_locus[1] == "dupA"
        @test size(stdf, 1) == 1 && stdf.dest_chrom[1] == "chr2"
    end
end
