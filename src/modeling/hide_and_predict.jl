#= Hiding unique reads and predicting them, to fit a `SpreadModel` and to test it =#

"""Fewest reads expected at level 1 for a hidden stretch to be worth predicting."""
const MIN_HIDDEN_READS = 5

"""Standard-normal grid points and their weights, for averaging over a level's uncertainty."""
const NORMAL_GRID = -5:0.1:5
const NORMAL_WEIGHTS = exp.(-abs2.(NORMAL_GRID) ./ 2) ./ sum(exp.(-abs2.(NORMAL_GRID) ./ 2))

"""
A prediction to make: from the reads `seen`, how many ChIP reads were `hidden`,
given that `hidden_expected` of them were expected in each block at level 1.
"""
struct HiddenReads
    seen::BlockReads
    seen_expected::Vector{Float64}
    hidden::Int
    hidden_expected::Vector{Float64}
end

"""How one prediction turned out; see [`hide_and_predict`](@ref)."""
const PredictionRow =
    @NamedTuple{expected::Float64, seen::Int, level::Float64, fold::Float64, inside::Bool}

"""Given a read `count`, keep each read with probability `share`."""
_thin(rng, count::Integer, share::Real) = sum(_ -> rand(rng) < share, 1:count; init = 0)

"""
Given one gene's reads and the visible `share` of another gene's blocks, look at
the first through the gaps of the second. Returns its remaining `BlockReads`.
"""
_through_gaps(rng, reads::BlockReads, share::AbstractVector{<:Real}) = BlockReads(
    reads.share .* share,
    _thin.(Ref(rng), reads.chip, share),
    _thin.(Ref(rng), reads.input, share),
)

"""Given one gene's reads, keep those in the blocks where `keep` is true."""
_only_blocks(reads::BlockReads, keep::AbstractVector{Bool}) =
    BlockReads(reads.share .* keep, reads.chip .* keep, reads.input .* keep)

"""Given a sample's reads split in two, set up the prediction of the `hidden` half."""
function HiddenReads(seen::BlockReads, hidden::BlockReads, hidden_expected, depths)
    return HiddenReads(
        seen,
        _expected_reads(seen, depths),
        sum(hidden.chip),
        hidden_expected,
    )
end

"""Given a prediction to make, the log of the hidden stretch's level and its variance."""
function _predicted_level(case::HiddenReads, model::SpreadModel, prior::AbstractMatrix)
    rows = findall(>(0), case.hidden_expected)
    means, covariance = _log_levels(model, prior, case.seen.chip, case.seen_expected, rows)
    return _average_log_level(means, covariance, case.hidden_expected[rows])
end

"""
Given a log level with its variance and the reads `expected` at level 1, the
probability of each read count in `counts`: Poisson, averaged over the level.
"""
function _count_probabilities(counts, expected::Real, log_level::Real, variance::Real)
    log_rates = log(expected) .+ log_level .+ sqrt(variance) .* NORMAL_GRID
    return map(counts) do count
        log_factorial = sum(log, 1:count; init = 0.0)
        return sum(
            weight * exp(count * log_rate - exp(log_rate) - log_factorial) for
            (weight, log_rate) in zip(NORMAL_WEIGHTS, log_rates)
        )
    end
end

"""Given a model and predictions to make, the mean log probability of what was hidden."""
function _prediction_score(model::SpreadModel, cases, centres_kb)
    prior = _prior_covariance(model, centres_kb)
    scores = Vector{Float64}(undef, length(cases))
    Threads.@threads for index in eachindex(cases)
        case = cases[index]
        level = _predicted_level(case, model, prior)
        expected = sum(case.hidden_expected)
        scores[index] =
            log(only(_count_probabilities(case.hidden, expected, level...)) + 1e-300)
    end
    return mean(scores)
end

"""
Given `samples`, look at every ordinary gene whose start site is visible through
the gaps of `repeats` random genes in `gapped`. Returns the start-site reads
hidden each time as [`HiddenReads`](@ref), leaving out those too few to predict.
"""
function _start_site_cases(rng, samples, ordinary, gapped, repeats::Integer)
    cases = HiddenReads[]
    for (chip, input) in samples
        depths = _sample_depths(chip, input, ordinary)
        site = in.(chip.blocks, Ref((-1, 0)))
        for gene in ordinary, _ = 1:repeats
            whole = BlockReads(chip, input, gene)
            minimum(whole.share[site]) > 0.8 || continue
            gaps = BlockReads(chip, input, rand(rng, gapped)).share
            seen = _through_gaps(rng, whole, gaps)
            hidden_share = (whole.share .- seen.share) .* site
            hidden_expected =
                _expected_reads(whole, depths) ./ max.(whole.share, eps()) .* hidden_share
            sum(hidden_expected) > MIN_HIDDEN_READS || continue
            hidden = BlockReads(
                hidden_share,
                (whole.chip .- seen.chip) .* site,
                (whole.input .- seen.input) .* site,
            )
            push!(cases, HiddenReads(seen, hidden, hidden_expected, depths))
        end
    end
    return cases
end

"""
Given the three variances and the reach, the `SpreadModel` whose average level
is 1. Level 1 is defined as the average over ordinary genes, which fixes `centre`;
left free, it drifts, since the hidden reads hardly depend on it.
"""
_centred_model(near, reach_kb, broad, patch) =
    SpreadModel(; near, reach_kb, broad, patch, centre = -(near + broad + patch) / 2)

"""
Given a `score` to maximize and a `start` model, multiply or divide one parameter
at a time, by ever smaller steps, for as long as it helps. `centre` follows from
the variances. Returns the best model and its score.
"""
function _search_model(score, start::SpreadModel)
    to_model(point) = _centred_model(exp.(point)...)
    point = log.([start.near, start.reach_kb, start.broad, start.patch])
    best, step = score(to_model(point)), log(1.6)
    while step > log(1.05)
        improved = false
        for parameter in eachindex(point), change in (step, -step)
            trial = copy(point)
            trial[parameter] += change
            trial_score = score(to_model(trial))
            trial_score > best + 1e-4 || continue
            point, best, improved = trial, trial_score, true
        end
        improved || (step /= 2)
    end
    return to_model(point), best
end

"""
    fit_spread_model(rng, samples, ordinary_genes, gapped_genes;
                     start = GORILLA_H3K27ME3, repeats = 6)

Given `samples`, each a `(chip, input)` pair of [`BlockCounts`](@ref), find the
[`SpreadModel`](@ref) that best predicts hidden start-site reads: each ordinary
gene is looked at through the gaps of a random gene in `gapped_genes`. Returns
`(model, score, start_score, n_cases)`; scores are mean log probabilities.

**NOTE:** keep some ordinary genes out, to test with [`hide_and_predict`](@ref).
"""
function fit_spread_model(
    rng,
    samples,
    ordinary_genes,
    gapped_genes;
    start::SpreadModel = GORILLA_H3K27ME3,
    repeats::Integer = 6,
)
    foreach(sample -> check_comparable(sample...), samples)
    chip = first(first(samples))
    ordinary = _gene_columns(chip, ordinary_genes)
    # A gene with hardly any unique sequence nearby hides everything: no lesson.
    gapped = filter(_gene_columns(chip, gapped_genes)) do gene
        return sum(@view chip.unique_positions[:, gene]) > 2chip.block_size
    end
    isempty(gapped) && throw(ArgumentError("no gapped gene has any unique sequence"))
    cases = _start_site_cases(rng, samples, ordinary, gapped, repeats)
    isempty(cases) && throw(ArgumentError("too few reads to predict any start site"))
    length(cases) < 200 &&
        @warn "Only $(length(cases)) start sites to fit on; the model will be rough"
    centres_kb = _centres_kb(chip)
    score(model) = _prediction_score(model, cases, centres_kb)
    model, best = _search_model(score, start)
    return (; model, score = best, start_score = score(start), n_cases = length(cases))
end

"""
Given one gene's reads, hide the blocks where `hide` is true. Returns the
prediction to make, or `nothing` when too few reads are expected there.
"""
function _hide_blocks(reads::BlockReads, hide::AbstractVector{Bool}, depths)
    hidden = _only_blocks(reads, hide)
    hidden_expected = _expected_reads(hidden, depths)
    sum(hidden_expected) >= MIN_HIDDEN_READS || return nothing
    return HiddenReads(_only_blocks(reads, .!hide), hidden, hidden_expected, depths)
end

"""
    hide_and_predict(rng, samples, duplicates, ordinary_genes; model,
                     hidden = ["2 kb" => -2:1, "5 kb" => -5:4], controls = 3)

Given `sample name => (chip, input)` pairs, hide the unique reads of each
duplicate in the `hidden` blocks and predict them from the rest. Each test is
repeated on `controls` random ordinary genes seen through the same gaps. Returns
a `DataFrame` with one row per prediction, for [`summarize_predictions`](@ref).

**NOTE:** use ordinary genes the model was not fitted on.
"""
function hide_and_predict(
    rng,
    samples,
    duplicates,
    ordinary_genes;
    model::SpreadModel,
    hidden = ["2 kb" => -2:1, "5 kb" => -5:4],
    controls::Integer = 3,
)
    keys, cases = NamedTuple[], HiddenReads[]
    for (name, (chip, input)) in samples
        check_comparable(chip, input)
        ordinary = _gene_columns(chip, ordinary_genes)
        depths = _sample_depths(chip, input, ordinary)
        for (region, blocks) in hidden, gene in _gene_columns(chip, duplicates)
            hide = in.(chip.blocks, Ref(blocks))
            reads = BlockReads(chip, input, gene)
            case = _hide_blocks(reads, hide, depths)
            isnothing(case) && continue
            key =
                (sample = String(name), gene = chip.gene_ids[gene], region = String(region))
            push!(keys, (; key..., kind = "duplicate"))
            push!(cases, case)
            for _ = 1:controls
                control = BlockReads(chip, input, rand(rng, ordinary))
                case = _hide_blocks(_through_gaps(rng, control, reads.share), hide, depths)
                isnothing(case) && continue
                push!(keys, (; key..., kind = "ordinary"))
                push!(cases, case)
            end
        end
    end
    isempty(cases) && throw(ArgumentError("too few reads to hide any start site"))
    centres_kb = _centres_kb(first(last(first(samples))))
    return hcat(DataFrame(keys), _predict_cases(cases, model, centres_kb))
end

"""
Given predictions to make, compare each with what was hidden. Returns a
`DataFrame` of the reads `expected` at level 1 and `seen`, the predicted `level`,
its `fold` width, and whether the count was `inside` the 95% range.
"""
function _predict_cases(cases::Vector{HiddenReads}, model::SpreadModel, centres_kb)
    prior = _prior_covariance(model, centres_kb)
    rows = Vector{PredictionRow}(undef, length(cases))
    Threads.@threads for index in eachindex(cases)
        case = cases[index]
        expected = sum(case.hidden_expected)
        log_level, variance = _predicted_level(case, model, prior)
        range = _log_range(log_level, variance)
        probabilities = _count_probabilities(0:case.hidden, expected, log_level, variance)
        at_most, below = sum(probabilities), sum(probabilities) - last(probabilities)
        inside = at_most > 0.025 && 1 - below > 0.025
        rows[index] = (;
            expected,
            seen = case.hidden,
            level = range.level,
            fold = fold_width(range),
            inside,
        )
    end
    return DataFrame(rows)
end

"""
    summarize_predictions(predictions; max_fold = Inf) -> DataFrame

Given the result of [`hide_and_predict`](@ref), summarize the predictions whose
range is under `max_fold` wide, per region and kind of gene. `inside` should be
near 0.95, and `duplicate` rows should look like `ordinary` ones.
`typical_error` is a fold difference; `seen_over_predicted` shows a lean.
"""
function summarize_predictions(predictions::DataFrame; max_fold::Real = Inf)
    kept = predictions[predictions.fold .< max_fold, :]
    return DataFrames.combine(groupby(kept, [:region, :kind]; sort = false)) do group
        errors = log2.((group.seen .+ 0.25) ./ (group.expected .+ 0.25) ./ group.level)
        return (
            n = nrow(group),
            inside = mean(group.inside),
            typical_error = 2^median(abs.(errors)),
            seen_over_predicted = 2^median(errors),
            fold = median(group.fold),
        )
    end
end
