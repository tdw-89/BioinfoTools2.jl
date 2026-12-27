using BioinfoTools2.StartSites
using BioinfoTools2.Modeling
using DataFrames
using Random
using Test

const _start_site_duckdb = StartSites.DuckDB

"""Write a `DataFrame` as a Parquet file, the way `unimap` leaves its tables."""
function _write_parquet(path, table)
    database = _start_site_duckdb.DB()
    _start_site_duckdb.register_data_frame(database, table, "source")
    _start_site_duckdb.execute(database, "COPY source TO '$path' (FORMAT PARQUET)")
    _start_site_duckdb.close(database)
    return path
end

"""A library whose genes are the columns of `unique_reads`, with no shared reads by default."""
function _library(
    positions,
    unique_reads;
    shared_positions = zero(positions),
    shared_reads = zero(positions),
)
    gene_ids = ["g$column" for column in axes(positions, 2)]
    half = size(positions, 1) ÷ 2
    return BlockCounts(
        gene_ids,
        1000,
        (-half):(half-1),
        positions,
        unique_reads,
        shared_positions,
        2 .* shared_positions,
        shared_reads,
    )
end

"""A Poisson count, by adding up waiting times."""
function _poisson_draw(rng, average)
    count, elapsed = -1, 0.0
    while elapsed <= average
        elapsed += randexp(rng)
        count += 1
    end
    return count
end

"""
ChIP and Input counts of `n_genes` genes in 24 blocks, with levels drawn from
`model` and 12 and 16 reads per block at the average level. The second half of
the genes has no unique sequence in some blocks around the start site.
"""
function _simulated_sample(rng, model, n_genes)
    n_blocks = 24
    positions = fill(Int32(2000), n_blocks, n_genes)
    for gene = (n_genes÷2+1):n_genes
        positions[(12-rand(rng, 0:3)):(13+rand(rng, 0:3)), gene] .= rand(rng, (0, 200))
    end
    chip, input = zero(positions), zero(positions)
    carry = exp(-1 / model.reach_kb)
    for gene = 1:n_genes
        # A covariance that fades exponentially is a walk along the blocks.
        near = randn(rng)
        whole = sqrt(model.broad) * randn(rng)
        for block = 1:n_blocks
            block > 1 && (near = carry * near + sqrt(1 - carry^2) * randn(rng))
            level = exp(
                model.centre +
                sqrt(model.near) * near +
                whole +
                sqrt(model.patch) * randn(rng),
            )
            share = positions[block, gene] / 2000
            chip[block, gene] = _poisson_draw(rng, 12 * share * level)
            input[block, gene] = _poisson_draw(rng, 16 * share)
        end
    end
    return (_library(positions, chip), _library(positions, input))
end

@testset "Start sites" begin
    @testset "load_block_counts" begin
        directory = mktempdir()
        write(joinpath(directory, "count.toml"), "[count]\nblock = 500\n")
        # g2 lies near a scaffold end, so its first block is missing; block 2 is
        # out of reach.
        table = DataFrame(;
            locus_id = ["g1", "g1", "g1", "g1", "g1", "g2", "g2", "g2"],
            block = Int32[-2, -1, 0, 1, 2, -1, 0, 1],
            unique_positions = Int32[1, 2, 3, 4, 99, 6, 7, 8],
            unique_reads = Int32[10, 20, 30, 40, 99, 60, 70, 80],
            shared_positions = Int32[0, 0, 5, 5, 99, 0, 1, 0],
            shared_places = Int32[0, 0, 10, 15, 99, 0, 4, 0],
            shared_reads = Int32[0, 0, 7, 8, 99, 0, 9, 0],
        )
        _write_parquet(joinpath(directory, "block_counts.parquet"), table)
        counts = load_block_counts(directory; reach = 1000)
        @test counts.gene_ids == ["g1", "g2"] &&
              counts.blocks == -2:1 &&
              counts.block_size == 500
        @test counts.unique_positions == [1 0; 2 6; 3 7; 4 8]
        @test counts.unique_reads == [10 0; 20 60; 30 70; 40 80]
        @test counts.shared_places == [0 0; 0 0; 10 4; 15 0]
        @test_throws ArgumentError load_block_counts(directory; reach = 100)
        @test_throws ArgumentError load_block_counts(mktempdir())
        @test isnothing(StartSites.check_comparable(counts, counts))
        @test_throws ArgumentError StartSites.check_comparable(
            counts,
            load_block_counts(directory; reach = 500),
        )
    end

    @testset "start_site_families" begin
        directory = mktempdir()
        genes = ["fwd", "rev", "third", "late", "sex"]
        open(joinpath(directory, "loci.tsv"), "w") do handle
            println(handle, "locus_id\tchrom\tstrand\tgene_start0\tgene_end0")
            println(handle, "fwd\tc1\t+\t10000\t20000")
            println(handle, "rev\tc2\t-\t30000\t50000")
            println(handle, "third\tc3\t+\t5000\t9000")
            println(handle, "late\tc3\t+\t60000\t70000")
            println(handle, "sex\tx\t+\t1000\t9000")
        end
        # `fwd` starts 11,900-12,099 match `rev`, reversed: only the first 100
        # are in its window, and they lie at 48,000-48,099, just inside rev's.
        shared = DataFrame(;
            locus_id = ["fwd", "fwd", "late", "sex", "fwd"],
            L = fill(Int32(50), 5),
            segment_start0 = [11_900, 12_500, 60_100, 1_500, 10_100],
            n_starts = Int32[200, 100, 50, 80, 30],
            chrom = ["c2", "c3", "c3", "c3", "x"],
            start0 = [48_099, 5_000, 8_000, 5_500, 1_200],
            strand = ["-", "+", "+", "+", "+"],
        )
        _write_parquet(joinpath(directory, "shared_places.parquet"), shared)
        families = start_site_families(directory, genes)
        # fwd-rev, fwd-sex and sex-third overlap at the start sites; `late` only
        # matches the end of `third`.
        @test allequal(families[gene] for gene in ("fwd", "rev", "sex", "third"))
        @test families["late"] != families["fwd"]
        apart = start_site_families(directory, genes[1:4]; exclude = ["x"])
        @test apart["fwd"] == apart["rev"] && length(unique(values(apart))) == 3
        # A reversed 100-start stretch slid across rev's window, 48,000-49,999: it
        # must share a base with it, at either end.
        linked = map([48_000, 47_999, 50_098, 50_099]) do place
            one_stretch = shared[1:1, :]
            one_stretch.start0 .= place
            one_stretch.n_starts .= 100
            _write_parquet(joinpath(directory, "shared_places.parquet"), one_stretch)
            families = start_site_families(directory, genes)
            return families["fwd"] == families["rev"]
        end
        @test linked == [true, false, true, false]
        @test_throws ArgumentError start_site_families(directory, ["absent"])
        rm(joinpath(directory, "shared_places.parquet"))
        @test length(unique(values(start_site_families(directory, genes)))) == 5
    end

    @testset "own level" begin
        # g1 is the ordinary gene, 15 ChIP and 20 Input reads per block; g2 has
        # three times the ChIP; g3 the same with half the copies; g4 and g5 are
        # g2 seen through gaps, near and far from the start site; g6 is hidden.
        n_blocks = 100
        full, none = fill(Int32(2000), n_blocks), zeros(Int32, n_blocks)
        near, far = copy(none), copy(none)
        near[53:56] .= 2000
        far[93:96] .= 2000
        positions = hcat(full, full, full, near, far, none)
        reads(per_block) = round.(Int32, positions .* permutedims(per_block) ./ 2000)
        chip = _library(positions, reads([15, 45, 22.4, 45, 45, 0]))
        input = _library(positions, reads([20, 20, 10, 20, 20, 0]))
        levels = start_site_levels(chip, input, ["g1"]; model = GORILLA_H3K27ME3)
        folds = levels.own_high ./ levels.own_low
        @test 0.8 < levels.own_level[1] < 1.1
        @test all(2.5 .< levels.own_level[2:3] .< 3.5)
        @test folds[2] < 2 && issorted(folds[[2, 4, 5, 6]])
        # Nothing visible: the prior, unmoved.
        @test folds[6] > 30
        @test levels.own_level[6] ≈ exp(-0.4) rtol = 0.05
        @test levels.nearest_unique_kb == [0.5, 0.5, 0.5, 2.5, 42.5, Inf]
        @test all(isnan, levels.family_level)
        @test_throws ArgumentError start_site_levels(
            chip,
            input,
            ["absent"];
            model = GORILLA_H3K27ME3,
        )
        other = _library(positions[:, 1:5], positions[:, 1:5])
        @test_throws ArgumentError start_site_levels(
            chip,
            other,
            ["g1"];
            model = GORILLA_H3K27ME3,
        )
    end

    @testset "peak and average agree with direct computation" begin
        # One visible block with a flat-ish prior: the peak solves
        # reads - expected * exp(level) - (level - centre) / variance = 0.
        model = SpreadModel(;
            near = 0.5,
            reach_kb = 10,
            broad = 0.3,
            patch = 0.2,
            centre = -0.5,
        )
        prior = Modeling._prior_covariance(model, [-0.5, 0.5])
        means, _ = Modeling._log_levels(model, prior, [40, 0], [10.0, 0.0], [1])
        @test abs(40 - 10 * exp(means[1]) - (means[1] + 0.5) / 1.0) < 1e-3
        # Far too many reads for the prior must still converge.
        steep, _ = Modeling._log_levels(model, prior, [5000, 0], [1.0, 0.0], [1])
        @test 8 < steep[1] < log(5000)
        # Average of two correlated log-normal blocks, against a fine grid.
        covariance = [0.10 0.06; 0.06 0.08]
        lower = [sqrt(0.10) 0; 0.06/sqrt(0.10) sqrt(0.08 - 0.036)]
        grid = -5:0.02:5
        points = [
            (
                (
                    exp(0.2 + lower[1, 1] * u) +
                    exp(0.5 + lower[2, 1] * u + lower[2, 2] * v)
                ) / 2,
                exp(-(u^2 + v^2) / 2),
            ) for u in grid for v in grid
        ]
        sort!(points)
        cumulative = cumsum(last.(points)) ./ sum(last, points)
        quantile_at(p) = first(points[searchsortedfirst(cumulative, p)])
        range = Modeling._log_range(Modeling._average_log_level([0.2, 0.5], covariance)...)
        @test range.level ≈ quantile_at(0.5) rtol = 0.01
        @test range.low ≈ quantile_at(0.025) rtol = 0.03
        @test range.high ≈ quantile_at(0.975) rtol = 0.03
    end

    @testset "family average" begin
        two_copies = family_average(600, 400, 15, 20)
        # A third copy, missing from the reference, adds to both counts.
        three_copies = family_average(900, 600, 15, 20)
        @test two_copies.level ≈ three_copies.level rtol = 0.01
        @test two_copies.level ≈ 2 rtol = 0.01
        @test fold_width(three_copies) <
              fold_width(two_copies) <
              fold_width(family_average(6, 4, 15, 20))
        @test fold_width(family_average(0, 0, 15, 20)) > 20
        # The range holds the truth 95% of the time: sum over all Poisson counts.
        poisson(mean, count) = exp(count * log(mean) - mean - sum(log, 1:count; init = 0.0))
        holds = sum(
            poisson(60, chip) * poisson(30, input) for chip = 0:150 for input = 0:100 if
            (range = family_average(chip, input, 1, 1); range.low <= 2 <= range.high)
        )
        @test 0.94 < holds < 0.965
    end

    @testset "hiding reads" begin
        rng = Xoshiro(1)
        reads = Modeling.BlockReads([1.0, 0.5, 1.0], [1000, 40, 7], [10, 20, 30])
        kept = Modeling._through_gaps(rng, reads, [0.25, 0.0, 1.0])
        @test kept.share == [0.25, 0.0, 1.0] &&
              kept.chip[2:3] == [0, 7] &&
              kept.input[2:3] == [0, 30]
        @test 200 < kept.chip[1] < 300
        only_middle = Modeling._only_blocks(reads, [false, true, false])
        @test only_middle.share == [0, 0.5, 0] && only_middle.chip == [0, 40, 0]
        # Every read at the start site is either seen or hidden, never both.
        positions = Int32[2000 1000; 2000 1000; 2000 1000; 2000 1000]
        library = _library(positions, Int32[90 0; 90 0; 110 0; 90 0])
        cases = Modeling._start_site_cases(rng, [(library, library)], [1], [2], 20)
        @test length(cases) == 20
        @test all(case.hidden + sum(case.seen.chip[2:3]) == 200 for case in cases)
        @test all(sum(case.hidden_expected) ≈ 95 for case in cases)
        # A stretch's level leans to the blocks where more reads are expected.
        separate = SpreadModel(;
            near = 1e-6,
            reach_kb = 1.0,
            broad = 1e-6,
            patch = 4.0,
            centre = 0.0,
        )
        seen = Modeling.BlockReads([1.0, 1.0], [4000, 1000], [0, 0])
        uneven = Modeling.HiddenReads(seen, [1000.0, 1000.0], 0, [90.0, 10.0])
        prior = Modeling._prior_covariance(separate, [-0.5, 0.5])
        @test exp(first(Modeling._predicted_level(uneven, separate, prior))) ≈ 3.7 rtol =
            0.01
        # A certain level gives plain Poisson counts; an uncertain one, wider ones.
        certain = Modeling._count_probabilities(0:200, 10, log(2), 0.0)
        uncertain = Modeling._count_probabilities(0:2000, 10, log(2), 0.25)
        @test certain[21] ≈ exp(20 * log(20) - 20 - sum(log, 1:20))
        @test [sum(certain), sum(uncertain)] ≈ [1, 1] atol = 1e-3
        @test sum((0:2000) .* uncertain) ≈ 20 * exp(0.125) rtol = 0.01
    end

    @testset "fitting and testing a model" begin
        # Levels that fade much faster than the gorilla defaults the search
        # starts from. Their average is 1, as level 1 is defined.
        truth = SpreadModel(;
            near = 1.0,
            reach_kb = 4.0,
            broad = 0.1,
            patch = 0.1,
            centre = -0.6,
        )
        samples = [_simulated_sample(Xoshiro(seed), truth, 600) for seed = 1:2]
        names = first(first(samples)).gene_ids
        fitting, testing, gapped = names[1:150], names[151:300], names[301:600]
        fit = fit_spread_model(Xoshiro(3), samples, fitting, gapped; repeats = 3)
        centres_kb = Modeling._centres_kb(first(first(samples)))
        cases = Modeling._start_site_cases(Xoshiro(4), samples, 151:300, 301:600, 3)
        held_out(model) = Modeling._prediction_score(model, cases, centres_kb)
        @test fit.n_cases > 300 && fit.score > fit.start_score
        # At short distances only the ratio of `near` to `reach_kb` shows, so
        # the two trade off; it is 0.25 here, and 0.05 where the search starts.
        @test 0.12 < fit.model.near / fit.model.reach_kb < 0.5
        @test fit.model.centre == -(fit.model.near + fit.model.broad + fit.model.patch) / 2
        # On genes it never saw, the fit is about as good as the truth.
        @test held_out(GORILLA_H3K27ME3) < held_out(fit.model) - 0.05
        @test held_out(fit.model) ≈ held_out(truth) atol = 0.03

        named = ["one" => samples[1], "two" => samples[2]]
        # The start site is unique in these, so there is something to hide.
        hide(model; seed = 5) = hide_and_predict(
            Xoshiro(seed),
            named,
            fitting,
            testing;
            model,
            hidden = ["1 kb" => -1:0, "2 kb" => -2:1],
            controls = 1,
        )
        predictions = hide(truth)
        summary = summarize_predictions(predictions)
        @test summary.region == ["1 kb", "1 kb", "2 kb", "2 kb"]
        @test summary.kind == repeat(["duplicate", "ordinary"], 2)
        @test all(summary.n .> 250) && 0.93 < Modeling.mean(predictions.inside) < 0.975
        @test all(0.85 .< summary.seen_over_predicted .< 1.18)
        # Ordinary genes are seen through the duplicate's gaps: about as many of
        # their reads get hidden, though they have unique sequence throughout.
        region = ["5 kb" => -5:4]
        gappy = hide_and_predict(
            Xoshiro(6),
            named,
            gapped,
            testing;
            model = truth,
            hidden = region,
        )
        expected(kind) = Modeling.mean(gappy.expected[gappy.kind .== kind])
        @test expected("ordinary") ≈ expected("duplicate") rtol = 0.05
        @test expected("duplicate") < 0.8 * 10 * 12
        # A model that is too sure of itself is found out.
        too_sure = SpreadModel(;
            near = 0.05,
            reach_kb = 50.0,
            broad = 0.9,
            patch = 0.01,
            centre = -0.6,
        )
        @test all(summarize_predictions(hide(too_sure)).inside .< 0.8)
        # Same seed, same answer, whatever the threads did.
        @test hide(truth) == predictions
        narrow =
            summarize_predictions(predictions; max_fold = Modeling.median(predictions.fold))
        @test sum(narrow.n) <= nrow(predictions) / 2 &&
              all(narrow.fold .< maximum(summary.fold))
        @test_throws ArgumentError fit_spread_model(Xoshiro(1), samples, ["absent"], gapped)
    end

    @testset "report_levels" begin
        positions = fill(Int32(2000), 100, 3)
        positions[:, 2:3] .= 0
        shared_positions = zero(positions)
        shared_positions[51:52, 2] .= 1500
        shared_positions[51:52, 3] .= 200
        reads(per_block) = round.(Int32, positions .* per_block ./ 2000)
        shared(per_block) = round.(Int32, shared_positions .* per_block ./ 2000)
        library(per_block) = _library(
            positions,
            reads(per_block);
            shared_positions,
            shared_reads = shared(per_block),
        )
        deep =
            start_site_levels(library(200), library(150), ["g1"]; model = GORILLA_H3K27ME3)
        shallow =
            start_site_levels(library(3), library(3), ["g1"]; model = GORILLA_H3K27ME3)
        @test deep.family_level[2] ≈ 1 rtol = 0.05
        # Too few shared positions for a family average.
        @test isnan(deep.family_level[3]) && deep.shared_positions == [0, 3000, 400]
        @test deep.mean_places[2] == 2
        report = report_levels(["one" => deep, "two" => deep])
        @test report.report == ["own level", "family average", "can't tell"]
        @test report.two_family_level[2] == deep.family_level[2]
        # One shallow sample is enough to withhold the family average.
        @test report_levels(["one"=>deep, "two"=>shallow]).report[2] == "can't tell"
        @test_throws ArgumentError report_levels(["one" => deep, "two" => deep[1:2, :]])
    end
end
