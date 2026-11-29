using BioinfoTools2.BitCodes
using BioinfoTools2.Methylation
using Arrow
using CodecZlib
using GFF3
using Random
using StructArrays
using Test

const MT_DATA_DIR = joinpath(@__DIR__, "data")
const MICRO_BISMARK = joinpath(MT_DATA_DIR, "micro_CpG_OT.txt")
const MICRO_COV = joinpath(MT_DATA_DIR, "micro.cov")

# The payload stores an 8-bit methylation level, so a decoded level sits within
# half a quantization step of the truth. The slack is the exact half-step plus a
# hair, since the two sides of a comparison are computed differently and can
# land an ulp apart at an exact tie.
const PCT_TOL = 100 / 255 / 2 + 1e-9
const FRAC_TOL = 1 / 255 / 2 + 1e-12

# Reference counts for micro_CpG_OT.txt (chromosome 15, 406 records over 76
# sites), computed independently of the loader by scanning the fixture here.
function reference_counts(path)
    counts = Dict{UInt32,Tuple{Int,Int}}()
    for (i, line) in enumerate(eachline(path))
        i == 1 && continue   # Bismark version header
        fields = split(line, '\t')
        pos = parse(UInt32, fields[4])
        meth, unmeth = get(counts, pos, (0, 0))
        counts[pos] = fields[5] == "Z" ? (meth + 1, unmeth) : (meth, unmeth + 1)
    end
    return counts
end

# Reference counts for micro.cov (the same chromosome-15 window as
# micro_CpG_OT.txt, 151 cytosines on both strands), read straight out of the
# fixture's count columns rather than through the loader.
function reference_cov_counts(path)
    counts = Dict{UInt32,Tuple{Int,Int}}()
    for line in eachline(path)
        fields = split(line, '\t')
        counts[parse(UInt32, fields[2])] = (parse(Int, fields[5]), parse(Int, fields[6]))
    end
    return counts
end

@testset "Methylation" begin

    # -------------------------------------------------------------------------
    @testset "module placement" begin
        # Methylation lives inside Data, but stays reachable by its old
        # top-level name — both must denote the same module, and `using
        # BioinfoTools2.Methylation` (as at the head of this file) must resolve
        # through the re-export.
        @test BioinfoTools2.Data.Methylation === Methylation
        @test BioinfoTools2.Methylation === Methylation
        @test parentmodule(Methylation) === BioinfoTools2.Data
        @test load_bismark_cov === BioinfoTools2.Data.Methylation.load_bismark_cov

        # It must not have picked up a dependency on Data's genome-anchored
        # types: methylation is positional and needs no Genome.
        @test !isdefined(Methylation, :BedData)
        @test !isdefined(Methylation, :Genome)
    end

    # -------------------------------------------------------------------------
    @testset "payload encoding / decoding" begin
        payload = pack_payload(10, 5, CTX_CPG, STRAND_FWD)
        @test get_depth(payload) == 15
        @test get_meth(payload) == 10
        @test get_unmeth(payload) == 5
        @test get_context(payload) == CTX_CPG
        @test context_label(payload) == :CpG
        @test is_forward(payload)
        @test get_strand(payload) == GFF3.GenomicFeatures.STRAND_POS
        # The level is what is stored, quantized to one of 256 codes.
        @test Methylation.get_percent_code(payload) == round(UInt8, 255 * 10 / 15)
        @test meth_fraction(payload) ≈ Methylation.get_percent_code(payload) / 255
        @test meth_percent(payload) ≈ 100 * meth_fraction(payload)
        @test abs(meth_percent(payload) - 100 * 10 / 15) < PCT_TOL

        # An AggregatedCall is exactly 8 bytes: two UInt32s, no padding.
        @test sizeof(AggregatedCall) == 8
        @test isbitstype(AggregatedCall)
    end

    # -------------------------------------------------------------------------
    @testset "percentage field" begin
        # The field is a plain linear map of [0, 100] onto [0, 255].
        @test encode_percent(0) == 0
        @test encode_percent(100) == MAX_PERCENT_CODE == 255
        @test encode_percent(50) == round(UInt8, 127.5)
        @test decode_percent(0) == 0.0
        @test decode_percent(MAX_PERCENT_CODE) == 100.0
        @test decode_percent(128) ≈ 128 * 100 / 255

        # Out-of-range percentages clamp rather than wrapping.
        @test encode_percent(-10) == 0
        @test encode_percent(140) == MAX_PERCENT_CODE
        @test encode_percent(NaN) == 0

        # Every code decodes into [0, 100] and re-encodes to itself.
        pct_in_range = Bool[]
        pct_roundtrips = Bool[]
        for code = 0:255
            pct = decode_percent(code)
            push!(pct_in_range, 0 <= pct <= 100)
            push!(pct_roundtrips, encode_percent(pct) == code)
        end
        @test all(pct_in_range)
        @test all(pct_roundtrips)

        # Packing a level and a depth directly is the same as packing the
        # equivalent counts.
        @test pack_percent_payload(100, 8, CTX_CPG, STRAND_FWD) ==
              pack_payload(8, 0, CTX_CPG, STRAND_FWD)
        @test pack_percent_payload(0, 8, CTX_CPG, STRAND_FWD) ==
              pack_payload(0, 8, CTX_CPG, STRAND_FWD)
        @test pack_percent_payload(25, 8, CTX_CHG, STRAND_REV) ==
              pack_payload(2, 6, CTX_CHG, STRAND_REV)

        direct = pack_percent_payload(37.5, 1000, CTX_CHH, STRAND_BOTH)
        @test get_depth(direct) == 1000
        @test abs(meth_percent(direct) - 37.5) < PCT_TOL
        @test get_context(direct) == CTX_CHH
        @test Methylation.get_strand_code(direct) == STRAND_BOTH
        # Depth clamps here too.
        @test get_depth(pack_percent_payload(50, 10^9)) == MAX_COUNT
    end

    # -------------------------------------------------------------------------
    @testset "counts round-trip exactly up to depth 255" begin
        # The whole point of storing a level plus a depth: for any site shallow
        # enough that 8 bits can name its level unambiguously — which is every
        # realistic bisulfite site — the counts come back exactly as they went
        # in. This is exhaustive over all (meth, unmeth) with a depth <= 255.
        worst_percent_error = 0.0
        depth_exact = Bool[]
        meth_exact = Bool[]
        unmeth_exact = Bool[]
        for depth = 1:255, meth = 0:depth
            payload = pack_payload(meth, depth - meth, CTX_CPG, STRAND_FWD)
            push!(depth_exact, get_depth(payload) == depth)
            push!(meth_exact, get_meth(payload) == meth)
            push!(unmeth_exact, get_unmeth(payload) == depth - meth)
            worst_percent_error =
                max(worst_percent_error, abs(meth_percent(payload) - 100 * meth / depth))
        end
        @test all(depth_exact)
        @test all(meth_exact)
        @test all(unmeth_exact)
        # ...and the level is always within half a quantization step.
        @test worst_percent_error <= PCT_TOL

        # Beyond 255 the depth stays exact and the level stays within half a
        # step, while the counts may drift by a read or two.
        rng = Random.MersenneTwister(451)
        deep_depth_exact = Bool[]
        deep_percent_ok = Bool[]
        deep_meth_close = Bool[]
        deep_counts_partition = Bool[]
        for _ = 1:2000
            depth = rand(rng, 256:65535)
            meth = rand(rng, 0:depth)
            payload = pack_payload(meth, depth - meth, CTX_CPG, STRAND_FWD)
            push!(deep_depth_exact, get_depth(payload) == depth)
            push!(
                deep_percent_ok,
                abs(meth_percent(payload) - 100 * meth / depth) <= PCT_TOL,
            )
            push!(
                deep_meth_close,
                abs(Int(get_meth(payload)) - meth) <= cld(depth, 510) + 1,
            )
            # The two reconstructed counts always partition the depth exactly.
            push!(deep_counts_partition, get_meth(payload) + get_unmeth(payload) == depth)
        end
        @test all(deep_depth_exact)
        @test all(deep_percent_ok)
        @test all(deep_meth_close)
        @test all(deep_counts_partition)
    end

    # -------------------------------------------------------------------------
    @testset "encoding edge cases" begin
        # Zero coverage
        zero_payload = pack_payload(0, 0, CTX_CPG, STRAND_FWD)
        @test get_meth(zero_payload) == 0
        @test get_unmeth(zero_payload) == 0
        @test get_depth(zero_payload) == 0
        @test isnan(meth_fraction(zero_payload))
        @test isnan(meth_percent(zero_payload))

        # Exactly at the 16-bit depth maximum
        max_payload = pack_payload(MAX_COUNT, 0, CTX_CHH, STRAND_REV)
        @test get_depth(max_payload) == MAX_COUNT == 65535
        @test get_meth(max_payload) == MAX_COUNT
        @test get_unmeth(max_payload) == 0
        @test meth_percent(max_payload) == 100.0
        @test get_context(max_payload) == CTX_CHH
        @test !is_forward(max_payload)

        # Depth saturates instead of wrapping into the neighbouring field — and
        # crucially, the level stays accurate even when it does, because it is
        # computed from the counts as given.
        clamp_depth_ok = Bool[]
        clamp_percent_ok = Bool[]
        clamp_context_ok = Bool[]
        clamp_strand_ok = Bool[]
        for (meth, unmeth) in
            ((65536, 0), (0, 65536), (100_000, 900_000), (typemax(Int32), 7))
            clamped = pack_payload(meth, unmeth, CTX_CHG, STRAND_BOTH)
            push!(
                clamp_depth_ok,
                get_depth(clamped) == min(Int128(meth) + unmeth, MAX_COUNT),
            )
            push!(
                clamp_percent_ok,
                abs(meth_percent(clamped) - 100 * Int128(meth) / (Int128(meth) + unmeth)) <=
                PCT_TOL,
            )
            # The fields must not have bled into context/strand.
            push!(clamp_context_ok, get_context(clamped) == CTX_CHG)
            push!(clamp_strand_ok, Methylation.get_strand_code(clamped) == STRAND_BOTH)
        end
        @test all(clamp_depth_ok)
        @test all(clamp_percent_ok)
        @test all(clamp_context_ok)
        @test all(clamp_strand_ok)

        # Negative counts floor at zero rather than wrapping
        @test get_depth(pack_payload(-5, 3, CTX_CPG, STRAND_FWD)) == 3
        @test get_meth(pack_payload(-5, 3, CTX_CPG, STRAND_FWD)) == 0
        @test get_unmeth(pack_payload(-5, 3, CTX_CPG, STRAND_FWD)) == 3

        # Every context / strand combination round-trips, and fields are
        # independent of one another.
        combo_depth_ok = Bool[]
        combo_percent_ok = Bool[]
        combo_context_ok = Bool[]
        combo_strand_ok = Bool[]
        combo_decoded_strand_ok = Bool[]
        combo_forward_ok = Bool[]
        combo_reserved_clear = Bool[]
        for context in (CTX_CPG, CTX_CHG, CTX_CHH, CTX_UNKNOWN),
            strand in (STRAND_FWD, STRAND_REV, STRAND_BOTH, STRAND_NA)

            payload = pack_payload(1234, 2345, context, strand)
            push!(combo_depth_ok, get_depth(payload) == 3579)
            push!(
                combo_percent_ok,
                abs(meth_percent(payload) - 100 * 1234 / 3579) <= PCT_TOL,
            )
            push!(combo_context_ok, get_context(payload) == context)
            push!(combo_strand_ok, Methylation.get_strand_code(payload) == strand)
            push!(combo_decoded_strand_ok, get_strand(payload) == decode_strand(strand))
            push!(combo_forward_ok, is_forward(payload) == (strand == STRAND_FWD))
            # Bits 28-31 are reserved and must stay clear.
            push!(combo_reserved_clear, (payload >> 28) == 0)
        end
        @test all(combo_depth_ok)
        @test all(combo_percent_ok)
        @test all(combo_context_ok)
        @test all(combo_strand_ok)
        @test all(combo_decoded_strand_ok)
        @test all(combo_forward_ok)
        @test all(combo_reserved_clear)
    end

    # -------------------------------------------------------------------------
    @testset "AggregatedCall constructor and accessors" begin
        call = AggregatedCall(1_000_000, 3, 9, CTX_CHG, STRAND_REV)
        @test call.pos == 1_000_000
        @test get_meth(call) == 3
        @test get_unmeth(call) == 9
        @test get_depth(call) == 12
        @test get_context(call) == CTX_CHG
        @test context_label(call) == :CHG
        @test !is_forward(call)
        @test get_strand(call) == GFF3.GenomicFeatures.STRAND_NEG
        # The level is quantized to one of 256 codes, so it lands within half a
        # step of 25% rather than exactly on it — while the counts, at this
        # depth, come back exactly.
        @test meth_fraction(call) ≈ 0.25 atol = FRAC_TOL
        @test meth_percent(call) ≈ 25 atol = PCT_TOL

        # Positions near the top of the UInt32 range are representable
        @test AggregatedCall(typemax(UInt32), 1, 1).pos == typemax(UInt32)
    end

    # -------------------------------------------------------------------------
    @testset "StructArray construction" begin
        calls = alloc_calls(10)
        @test calls isa StructArray{AggregatedCall}
        @test length(calls) == 10
        @test calls.pos isa Vector{UInt32}
        @test calls.payload isa Vector{UInt32}

        @test length(alloc_calls()) == 0

        positions = UInt32[10, 20, 30]
        payloads = [pack_payload(i, i, CTX_CPG, STRAND_FWD) for i = 1:3]
        wrapped = aggregated_calls(positions, payloads)
        @test length(wrapped) == 3
        @test wrapped[2] == AggregatedCall(20, 2, 2, CTX_CPG, STRAND_FWD)
        # Wrapping is a view of the same columns, not a copy.
        @test wrapped.pos === positions

        @test_throws DimensionMismatch aggregated_calls(positions, payloads[1:2])
    end

    # -------------------------------------------------------------------------
    @testset "find_calls_in_range" begin
        positions = UInt32.(collect(100:100:1000))
        payloads = [pack_payload(i, 0, CTX_CPG, STRAND_FWD) for i = 1:10]
        calls = aggregated_calls(positions, payloads)

        # Inclusive on both ends
        hit = find_calls_in_range(calls, 300, 500)
        @test [c.pos for c in hit] == UInt32[300, 400, 500]

        # Bounds that fall between sites
        @test [c.pos for c in find_calls_in_range(calls, 301, 499)] == UInt32[400]

        # Whole array, and beyond either end
        @test length(find_calls_in_range(calls, 0, 100_000)) == 10
        @test isempty(find_calls_in_range(calls, 1, 99))
        @test isempty(find_calls_in_range(calls, 1001, 2000))

        # Single-site and degenerate ranges
        @test length(find_calls_in_range(calls, 700, 700)) == 1
        @test isempty(find_calls_in_range(calls, 700, 699))

        # The result is still a StructArray, but one whose columns are views
        # into the original (no copying), and it decodes correctly.
        @test hit isa StructArray{AggregatedCall}
        @test hit.pos isa SubArray
        @test get_meth(hit[1]) == 3
        # A view can itself be range-queried.
        @test [c.pos for c in find_calls_in_range(hit, 400, 500)] == UInt32[400, 500]

        @test isempty(find_calls_in_range(alloc_calls(0), 1, 10))
    end

    # -------------------------------------------------------------------------
    @testset "find_calls_in_range - millions of positions" begin
        n = 2_000_000
        # Sites every 3bp, so expected hit counts are known exactly.
        positions = UInt32.(1:3:(3n-2))
        payloads = fill(pack_payload(4, 1, CTX_CPG, STRAND_FWD), n)
        calls = aggregated_calls(positions, payloads)

        @test length(find_calls_in_range(calls, 1, 3n)) == n
        @test length(find_calls_in_range(calls, 1, 300)) == 100
        @test length(find_calls_in_range(calls, 4, 300)) == 99

        rng = Random.MersenneTwister(20260727)
        hit_count_ok = Bool[]
        hit_bounds_ok = Bool[]
        for _ = 1:200
            lo = rand(rng, 1:(3n))
            hi = lo + rand(rng, 0:10_000)
            hits = find_calls_in_range(calls, lo, hi)
            # Sites sit at 3k + 1 for k in 0:n-1, so the expected hit count is
            # just how many k fall in the window.
            first_k = max(0, cld(lo - 1, 3))
            last_k = min(n - 1, fld(hi - 1, 3))
            push!(hit_count_ok, length(hits) == max(0, last_k - first_k + 1))
            push!(hit_bounds_ok, all(lo <= c.pos <= hi for c in hits))
        end
        @test all(hit_count_ok)
        @test all(hit_bounds_ok)
    end

    # -------------------------------------------------------------------------
    @testset "infer_strand" begin
        @test infer_strand("CpG_OT_sample_bismark_bt2_pe.deduplicated.txt") == STRAND_FWD
        @test infer_strand("CpG_CTOT_sample.txt") == STRAND_FWD
        @test infer_strand("CHH_OB_sample.txt") == STRAND_REV
        @test infer_strand("CHG_CTOB_sample.txt") == STRAND_REV
        @test infer_strand("/some/dir/CpG_OT_sample.txt.gz") == STRAND_FWD
        @test infer_strand("unlabelled_calls.txt") == STRAND_NA
    end

    # -------------------------------------------------------------------------
    @testset "load_bismark - micro_CpG_OT.txt" begin
        data = load_bismark(MICRO_BISMARK)

        @test data isa MethylationData
        @test length(data) == 1
        @test haskey(data, "15")
        @test collect(keys(data)) == ["15"]

        calls = data["15"]
        @test calls isa StructArray{AggregatedCall}
        @test length(calls) == 76
        @test n_sites(data) == 76

        # Positions must come out sorted (the fixture is in read order).
        @test issorted(calls.pos)
        @test allunique(calls.pos)

        # Total depth equals the number of records in the file.
        @test sum(Int(get_depth(c)) for c in calls) == 406

        # Strand comes from the "CpG_OT" file name, context from the call letter.
        @test all(is_forward, calls)
        @test all(c -> get_context(c) == CTX_CPG, calls)

        # Per-site counts match an independent tally of the fixture.
        expected = reference_counts(MICRO_BISMARK)
        @test length(expected) == 76
        meth_ok = Bool[]
        unmeth_ok = Bool[]
        for call in calls
            meth, unmeth = expected[call.pos]
            push!(meth_ok, get_meth(call) == meth)
            push!(unmeth_ok, get_unmeth(call) == unmeth)
        end
        @test all(meth_ok)
        @test all(unmeth_ok)

        # Range queries against real coordinates
        window = find_calls_in_range(data, "15", 31971000, 31971100)
        @test [Int(c.pos) for c in window] == [31971008, 31971022, 31971030, 31971047, 31971069, 31971077]
        @test find_calls_in_range(data, "no_such_scaffold", 1, 100) === nothing
    end

    # -------------------------------------------------------------------------
    @testset "load_bismark - parsing rules" begin
        # All four contexts, both methylation states, from an in-memory file.
        text = """
        Bismark methylation extractor version v0.25.1
        read1\t+\tchr1\t100\tZ
        read2\t-\tchr1\t100\tz
        read3\t+\tchr1\t100\tZ
        read4\t+\tchr1\t200\tX
        read5\t-\tchr1\t200\tx
        read6\t+\tchr2\t50\tH
        read7\t-\tchr2\t50\th
        read8\t+\tchr2\t60\tU
        read9\t-\tchr2\t60\tu
        """
        data = load_bismark(IOBuffer(text); strand = STRAND_REV)

        @test sort(collect(keys(data))) == ["chr1", "chr2"]
        chr1 = data["chr1"]
        @test length(chr1) == 2
        @test chr1[1] == AggregatedCall(100, 2, 1, CTX_CPG, STRAND_REV)
        @test chr1[2] == AggregatedCall(200, 1, 1, CTX_CHG, STRAND_REV)

        chr2 = data["chr2"]
        @test get_context(chr2[1]) == CTX_CHH
        @test get_context(chr2[2]) == CTX_UNKNOWN

        # The same position in two contexts stays two entries, ordered by
        # position, and both are still reachable by a range query.
        mixed = load_bismark(
            IOBuffer("r1\t+\tc\t10\tZ\nr2\t+\tc\t10\tH\nr3\t+\tc\t10\tZ\n");
            strand = STRAND_FWD,
        )
        entries = mixed["c"]
        @test length(entries) == 2
        @test all(e -> e.pos == 10, entries)
        @test sort([get_context(e) for e in entries]) == [CTX_CPG, CTX_CHH]
        @test length(find_calls_in_range(entries, 10, 10)) == 2

        # Header, blank lines, short lines and unknown call letters are skipped.
        messy = load_bismark(
            IOBuffer(
                "Bismark methylation extractor version v0.25.1\n" *
                "\n" *
                "truncated\tline\n" *
                "r1\t+\tc\t5\tQ\n" *          # unrecognised call letter
                "r2\t+\tc\tnotanumber\tZ\n" * # unparseable position
                "r3\t+\tc\t7\tZ\n",
            ),
        )
        @test n_sites(messy) == 1
        @test messy["c"][1] == AggregatedCall(7, 1, 0, CTX_CPG, STRAND_NA)

        # A file with no usable records yields an empty dataset.
        @test n_sites(load_bismark(IOBuffer("Bismark methylation extractor v0.25.1\n"))) ==
              0
    end

    # -------------------------------------------------------------------------
    @testset "load_bismark - gzipped input" begin
        plain = load_bismark(MICRO_BISMARK)

        gz_path = joinpath(mktempdir(), "CpG_OT_micro.txt.gz")
        open(GzipCompressorStream, gz_path, "w") do io
            write(io, read(MICRO_BISMARK))
        end

        gzipped = load_bismark(gz_path)
        @test n_sites(gzipped) == n_sites(plain)
        # The strand is still inferred from the name, ".gz" suffix and all.
        @test all(is_forward, gzipped["15"])
        @test all(gzipped["15"][i] == plain["15"][i] for i in eachindex(plain["15"]))
    end

    # -------------------------------------------------------------------------
    @testset "load_bismark - saturating aggregation" begin
        # 5000 reads at one site is well past the old 12-bit count ceiling but
        # comfortably inside the 16-bit depth field, so the depth is now exact.
        io = IOBuffer()
        println(io, "Bismark methylation extractor version v0.25.1")
        for i = 1:5000
            println(io, "read$i\t+\tchr1\t42\tZ")
        end
        seekstart(io)
        data = load_bismark(io; strand = STRAND_FWD)

        call = data["chr1"][1]
        @test get_depth(call) == 5000
        @test get_meth(call) == 5000
        @test get_unmeth(call) == 0
        @test meth_percent(call) == 100.0
        @test get_context(call) == CTX_CPG
        @test is_forward(call)

        # Past 65535 the depth does saturate — but the level survives intact,
        # which is the whole reason for spending the bits this way.
        io = IOBuffer()
        println(io, "Bismark methylation extractor version v0.25.1")
        for i = 1:80_000
            println(io, "read$i\t+\tchr1\t42\t", isodd(i) ? "Z" : "z")
        end
        seekstart(io)
        deep = load_bismark(io; strand = STRAND_FWD)["chr1"][1]
        @test get_depth(deep) == MAX_COUNT
        @test meth_percent(deep) ≈ 50 atol = PCT_TOL
        @test get_meth(deep) + get_unmeth(deep) == MAX_COUNT
    end

    # -------------------------------------------------------------------------
    @testset "load_bismark - multiple files merged" begin
        # Reuse the fixture as a second, reverse-strand file: same sites, so the
        # merge must keep the two strands as separate entries.
        dir = mktempdir()
        ob_path = joinpath(dir, "CpG_OB_micro.txt")
        cp(MICRO_BISMARK, ob_path)

        merged = load_bismark([MICRO_BISMARK, ob_path])
        @test n_sites(merged) == 152          # 76 sites × 2 strands
        calls = merged["15"]
        @test issorted(calls.pos)
        @test count(is_forward, calls) == 76
        @test count(!is_forward, calls) == 76
        @test sum(Int(get_depth(c)) for c in calls) == 812

        # Merging a file with itself (same strand) sums the counts instead.
        doubled = merge_calls([load_bismark(MICRO_BISMARK), load_bismark(MICRO_BISMARK)])
        single = load_bismark(MICRO_BISMARK)
        @test n_sites(doubled) == 76
        pos_ok = Bool[]
        meth_doubled_ok = Bool[]
        unmeth_doubled_ok = Bool[]
        for (a, b) in zip(doubled["15"], single["15"])
            push!(pos_ok, a.pos == b.pos)
            push!(meth_doubled_ok, get_meth(a) == 2 * get_meth(b))
            push!(unmeth_doubled_ok, get_unmeth(a) == 2 * get_unmeth(b))
        end
        @test all(pos_ok)
        @test all(meth_doubled_ok)
        @test all(unmeth_doubled_ok)

        @test n_sites(load_bismark(String[])) == 0
    end

    # -------------------------------------------------------------------------
    @testset "load_bismark_cov - micro.cov" begin
        data = load_bismark_cov(MICRO_COV)

        @test data isa MethylationData
        @test collect(keys(data)) == ["15"]

        calls = data["15"]
        @test calls isa StructArray{AggregatedCall}
        @test length(calls) == 151
        @test n_sites(data) == 151
        @test issorted(calls.pos)
        @test allunique(calls.pos)

        # Coverage files carry counts, not per-read calls, so the total depth is
        # the sum of the two count columns.
        @test sum(Int(get_depth(c)) for c in calls) == 776
        @test sum(Int(get_meth(c)) for c in calls) == 656

        # Neither context nor strand is recorded in a .cov file: the context
        # comes from the default and the strand stays NA for this file name.
        @test all(c -> get_context(c) == CTX_CPG, calls)
        @test all(c -> Methylation.get_strand_code(c) == STRAND_NA, calls)
        @test all(c -> get_strand(c) == GFF3.GenomicFeatures.STRAND_NA, calls)

        # Per-site counts match an independent read of the fixture.
        expected = reference_cov_counts(MICRO_COV)
        @test length(expected) == 151
        cov_meth_ok = Bool[]
        cov_unmeth_ok = Bool[]
        for call in calls
            meth, unmeth = expected[call.pos]
            push!(cov_meth_ok, get_meth(call) == meth)
            push!(cov_unmeth_ok, get_unmeth(call) == unmeth)
        end
        @test all(cov_meth_ok)
        @test all(cov_unmeth_ok)

        # Coordinates are already 1-based, so they line up with the
        # methylation-extractor fixture covering the same window: every one of
        # its 76 forward-strand sites appears in the coverage file with exactly
        # the same counts.
        extractor = load_bismark(MICRO_BISMARK)["15"]
        @test length(extractor) == 76
        extractor_hit_unique = Bool[]
        extractor_meth_ok = Bool[]
        extractor_unmeth_ok = Bool[]
        for call in extractor
            hit = find_calls_in_range(calls, call.pos, call.pos)
            push!(extractor_hit_unique, length(hit) == 1)
            push!(extractor_meth_ok, get_meth(hit[1]) == get_meth(call))
            push!(extractor_unmeth_ok, get_unmeth(hit[1]) == get_unmeth(call))
        end
        @test all(extractor_hit_unique)
        @test all(extractor_meth_ok)
        @test all(extractor_unmeth_ok)

        window = find_calls_in_range(data, "15", 31971000, 31971100)
        @test [Int(c.pos) for c in window] == [
            31971008,
            31971009,
            31971022,
            31971023,
            31971030,
            31971031,
            31971047,
            31971048,
            31971069,
            31971070,
            31971077,
            31971078,
        ]
        @test find_calls_in_range(data, "no_such_scaffold", 1, 100) === nothing

        # Explicit context / strand override the defaults.
        typed = load_bismark_cov(MICRO_COV; context = CTX_CHH, strand = STRAND_FWD)
        @test all(c -> get_context(c) == CTX_CHH, typed["15"])
        @test all(is_forward, typed["15"])
    end

    # -------------------------------------------------------------------------
    @testset "load_bismark_cov - parsing rules" begin
        data = load_bismark_cov(
            IOBuffer(
                "chr1\t100\t100\t75\t3\t1\n" *
                "chr1\t200\t200\t0\t0\t5\n" *
                "chr2\t50\t50\t100\t2\t0\n",
            ),
        )
        @test sort(collect(keys(data))) == ["chr1", "chr2"]
        @test data["chr1"][1] == AggregatedCall(100, 3, 1, CTX_CPG, STRAND_NA)
        @test data["chr1"][2] == AggregatedCall(200, 0, 5, CTX_CPG, STRAND_NA)
        @test meth_fraction(data["chr1"][1]) ≈ 0.75 atol = FRAC_TOL
        # The percentage column is ignored; the counts are authoritative.
        @test data["chr2"][1] == AggregatedCall(50, 2, 0, CTX_CPG, STRAND_NA)

        # Unsorted input comes out sorted, and repeated positions are summed.
        messy = load_bismark_cov(
            IOBuffer(
                "c\t30\t30\t100\t2\t0\n" *
                "c\t10\t10\t50\t1\t1\n" *
                "c\t30\t30\t100\t4\t3\n" *
                "c\t20\t20\t0\t0\t9\n",
            ),
        )
        calls = messy["c"]
        @test [Int(c.pos) for c in calls] == [10, 20, 30]
        @test calls[3] == AggregatedCall(30, 6, 3, CTX_CPG, STRAND_NA)

        # Blank, truncated and unparseable lines are skipped; extra trailing
        # columns are tolerated.
        skipped = load_bismark_cov(
            IOBuffer(
                "\n" *
                "chr1\t100\t100\n" *                  # too few fields
                "chr1\tnotanumber\t100\t50\t1\t1\n" * # unparseable position
                "chr1\t300\t300\t50\tone\t1\n" *      # unparseable count
                "chr1\t400\t400\t50\t1\t\n" *         # empty count
                "\t500\t500\t50\t1\t1\n" *            # empty scaffold name
                "chr1\t600\t600\t50\t3\t3\textra\n",
            ),
        )
        @test n_sites(skipped) == 1
        @test skipped["chr1"][1] == AggregatedCall(600, 3, 3, CTX_CPG, STRAND_NA)

        # A file with no usable records yields an empty dataset.
        @test n_sites(load_bismark_cov(IOBuffer(""))) == 0

        # Deep sites: the 16-bit depth field swallows counts that the old 12-bit
        # count fields would have clipped, and repeated lines are summed before
        # anything saturates.
        big = load_bismark_cov(
            IOBuffer(
                "c\t1\t1\t100\t9000\t20\n" *
                "c\t2\t2\t50\t3000\t2000\nc\t2\t2\t50\t3000\t2000\n" *
                "c\t3\t3\t50\t60000\t60000\n",
            ),
        )
        @test get_depth(big["c"][1]) == 9020
        @test meth_percent(big["c"][1]) ≈ 100 * 9000 / 9020 atol = PCT_TOL
        @test get_depth(big["c"][2]) == 10_000
        @test meth_percent(big["c"][2]) == 60.0
        @test get_meth(big["c"][2]) == 6000
        @test get_unmeth(big["c"][2]) == 4000

        # Only past 65535 does the depth saturate, with the level intact.
        @test get_depth(big["c"][3]) == MAX_COUNT
        @test meth_percent(big["c"][3]) ≈ 50 atol = PCT_TOL
    end

    # -------------------------------------------------------------------------
    @testset "load_bismark_cov - fast field parsing" begin
        bytes(s) = Vector{UInt8}(codeunits(s))
        parse_all(s) = Methylation.parse_uint32(bytes(s), 1, ncodeunits(s))

        @test parse_all("0") === UInt32(0)
        @test parse_all("42") === UInt32(42)
        @test parse_all("00042") === UInt32(42)
        @test parse_all("4294967295") === typemax(UInt32)

        # Out of range, rather than wrapping.
        @test parse_all("4294967296") === nothing
        @test parse_all("99999999999999999999999") === nothing

        # Digits only — stricter than `tryparse`, which takes a sign and
        # surrounding whitespace.
        @test parse_all("") === nothing
        @test parse_all("one") === nothing
        @test parse_all("1e3") === nothing
        @test parse_all("12x") === nothing
        @test parse_all("+7") === nothing
        @test parse_all(" 7") === nothing
        @test parse_all("7 ") === nothing
        @test parse_all("-1") === nothing

        # Confined to the requested byte range.
        buf = bytes("chr1\t100\t100")
        @test Methylation.parse_uint32(buf, 6, 8) === UInt32(100)
        @test Methylation.parse_uint32(buf, 5, 8) === nothing   # includes the tab
        @test Methylation.parse_uint32(buf, 7, 6) === nothing   # empty range
    end

    # -------------------------------------------------------------------------
    @testset "load_bismark_cov - line chunking" begin
        # `chunk_lines!` must hand the workers whole lines, in file order,
        # losing nothing.
        function collect_chunks(text, chunk_bytes)
            channel = Channel{Methylation.CovChunk}(Inf)
            pool = Methylation.ChunkPool(chunk_bytes, 8)
            Methylation.chunk_lines!(channel, IOBuffer(text), pool)
            close(channel)
            return collect(channel)
        end

        # Only `bytes[start_index:stop_index]` belongs to a chunk; the rest of a
        # pooled buffer is stale.
        chunk_text(chunk) = String(copy(chunk.bytes[chunk.start_index:chunk.stop_index]))

        function chunks_ok(text, chunk_bytes)
            chunks = collect_chunks(text, chunk_bytes)
            indices_ok = [c.index for c in chunks] == collect(1:length(chunks))
            rejoined = join(chunk_text(c) for c in chunks)
            # Every chunk but the last must end on a line boundary.
            whole = all(last(chunk_text(c)) == '\n' for c in chunks[1:(end-1)])
            return indices_ok && rejoined == text && whole
        end

        lines = join(("c\t$(i)\t$(i)\t50\t1\t1\n" for i = 1:200))
        # Cuts landing mid-line, on a newline, and past the end of the stream.
        @test all(chunks_ok(lines, n) for n in (1, 7, 12, 13, 64, 1000, 1 << 20))

        # Final line with no trailing newline.
        @test chunks_ok("a\t1\t1\t50\t1\t1\nb\t2\t2\t50\t1\t1", 16)
        # A line longer than the chunk size accumulates into one chunk.
        @test length(collect_chunks("c\t1\t1\t50\t1\t1\n", 3)) == 1
        @test isempty(collect_chunks("", 64))
    end

    # -------------------------------------------------------------------------
    @testset "load_bismark_cov - chunk buffer pooling" begin
        pool = Methylation.ChunkPool(64, 4)

        # An empty pool mints a buffer; a recycled one comes back.
        first_buffer = Methylation.take_chunk!(pool)
        @test length(first_buffer) == 64
        Methylation.recycle_chunk!(pool, first_buffer)
        @test Methylation.take_chunk!(pool) === first_buffer

        # Undersized buffers (straddling-line copies) are dropped, not pooled.
        Methylation.recycle_chunk!(pool, UInt8[1, 2, 3])
        @test !isready(pool.free)

        # A recycled buffer still holds the previous chunk's bytes, so parsing
        # must stop dead at `stop_index` rather than reading into the tail.
        stale = Vector{UInt8}(codeunits("a\t1\t1\t50\t1\t1\nb\t9\t9\t50\t7\t7\n"))
        live = Methylation.CovChunk(1, stale, 1, 14)   # first line only
        parsed = Methylation.parse_cov_chunk(live)
        @test collect(keys(parsed)) == ["a"]
        @test parsed["a"].positions == UInt32[1]

        # The reader recycles buffers, so a load must survive many reuses with
        # its output unchanged.
        text = join(("c\t$(i)\t$(i)\t50\t$(i % 5)\t1\n" for i = 1:5_000))
        reference = load_bismark_cov(IOBuffer(text))
        @test length(reference["c"]) == 5_000
        @test load_bismark_cov(IOBuffer(text))["c"] == reference["c"]
    end

    # -------------------------------------------------------------------------
    @testset "load_bismark_cov - multi-chunk input" begin
        # The only test exceeding `COV_CHUNK_BYTES`, i.e. the only one parsing
        # several chunks concurrently and stitching them back together. Two
        # scaffolds alternate line by line (defeating the scaffold-name cache)
        # and every site is written twice (so duplicates straddle chunk
        # boundaries).
        n = 60_000
        io = IOBuffer()
        for i = 1:n, chrom in ("chrA", "chrB")
            print(io, chrom, '\t', i, '\t', i, "\t33\t1\t2\n")
            print(io, chrom, '\t', i, '\t', i, "\t75\t3\t4\n")
        end
        text = String(take!(io))
        @test sizeof(text) > Methylation.COV_CHUNK_BYTES

        data = load_bismark_cov(IOBuffer(text))
        @test sort(collect(keys(data))) == ["chrA", "chrB"]
        @test n_sites(data) == 2n

        pos_ok = Bool[]
        meth_ok = Bool[]
        unmeth_ok = Bool[]
        for chrom in ("chrA", "chrB")
            calls = data[chrom]
            push!(pos_ok, length(calls) == n)
            push!(pos_ok, [Int(c.pos) for c in calls] == collect(1:n))
            # Each site's two lines summed: (1, 2) + (3, 4).
            push!(meth_ok, all(c -> get_meth(c) == 4, calls))
            push!(unmeth_ok, all(c -> get_unmeth(c) == 6, calls))
        end
        @test all(pos_ok)
        @test all(meth_ok)
        @test all(unmeth_ok)

        # Chunks reassemble in file order, so the load is scheduling-independent.
        repeat_load = load_bismark_cov(IOBuffer(text))
        @test all(repeat_load[c] == data[c] for c in ("chrA", "chrB"))

        # Same input chunked out of a decompressor stream rather than a file.
        gz_path = joinpath(mktempdir(), "big.cov.gz")
        open(GzipCompressorStream, gz_path, "w") do stream
            write(stream, text)
        end
        gzipped = load_bismark_cov(gz_path)
        @test all(gzipped[c] == data[c] for c in ("chrA", "chrB"))
    end

    # -------------------------------------------------------------------------
    @testset "load_bismark_cov - many interleaved scaffolds" begin
        # More scaffolds in one chunk than `COV_NAME_SCAN_LIMIT`, interleaved so
        # neither the name cache nor the scan can answer a lookup and every
        # record falls back to the `Dict`.
        nscaffolds = Methylation.COV_NAME_SCAN_LIMIT + 40
        nsites = 30
        io = IOBuffer()
        for i = 1:nsites, s = 1:nscaffolds
            print(io, "scaffold_", s, '\t', i, '\t', i, "\t50\t", s, '\t', 1, "\n")
        end
        data = load_bismark_cov(IOBuffer(String(take!(io))))

        @test length(data) == nscaffolds
        counts_ok = Bool[]
        for s = 1:nscaffolds
            calls = data["scaffold_$(s)"]
            push!(counts_ok, [Int(c.pos) for c in calls] == collect(1:nsites))
            push!(counts_ok, all(c -> get_meth(c) == s && get_unmeth(c) == 1, calls))
        end
        @test all(counts_ok)
    end

    # -------------------------------------------------------------------------
    @testset "load_bismark_cov - gzipped input" begin
        plain = load_bismark_cov(MICRO_COV)

        gz_path = joinpath(mktempdir(), "micro.cov.gz")
        open(GzipCompressorStream, gz_path, "w") do io
            write(io, read(MICRO_COV))
        end

        gzipped = load_bismark_cov(gz_path)
        @test n_sites(gzipped) == n_sites(plain)
        @test all(gzipped["15"][i] == plain["15"][i] for i in eachindex(plain["15"]))
    end

    # -------------------------------------------------------------------------
    @testset "load_bismark_cov - multiple files merged" begin
        dir = mktempdir()
        ob_path = joinpath(dir, "CpG_OB_micro.cov")
        cp(MICRO_COV, ob_path)

        # The strand of each file is inferred from its name by default, so the
        # copy lands on the reverse strand and stays separate from the original.
        merged = load_bismark_cov([MICRO_COV, ob_path])
        @test n_sites(merged) == 302
        @test issorted(merged["15"].pos)
        @test count(c -> Methylation.get_strand_code(c) == STRAND_NA, merged["15"]) == 151
        @test count(
            c -> !is_forward(c) && get_strand(c) == GFF3.GenomicFeatures.STRAND_NEG,
            merged["15"],
        ) == 151

        # A fixed strand instead makes the two files sum into one set of sites.
        doubled = load_bismark_cov([MICRO_COV, ob_path]; strand = STRAND_FWD)
        single = load_bismark_cov(MICRO_COV)
        @test n_sites(doubled) == 151
        cov_pos_ok = Bool[]
        cov_meth_doubled_ok = Bool[]
        cov_unmeth_doubled_ok = Bool[]
        for (a, b) in zip(doubled["15"], single["15"])
            push!(cov_pos_ok, a.pos == b.pos)
            push!(cov_meth_doubled_ok, get_meth(a) == 2 * get_meth(b))
            push!(cov_unmeth_doubled_ok, get_unmeth(a) == 2 * get_unmeth(b))
        end
        @test all(cov_pos_ok)
        @test all(cov_meth_doubled_ok)
        @test all(cov_unmeth_doubled_ok)

        # `context` accepts a function of the path too.
        by_name = load_bismark_cov(
            [MICRO_COV, ob_path];
            context = p -> occursin("OB", basename(p)) ? CTX_CHG : CTX_CPG,
        )
        @test count(c -> get_context(c) == CTX_CHG, by_name["15"]) == 151
        @test count(c -> get_context(c) == CTX_CPG, by_name["15"]) == 151

        @test n_sites(load_bismark_cov(String[])) == 0
    end

    # -------------------------------------------------------------------------
    @testset "load_bismark_cov - concurrent files" begin
        # Files load concurrently under a semaphore, but merge in `paths` order,
        # so the result must not depend on the bound — including a bound of one
        # (fully sequential) and one well above the file count.
        dir = mktempdir()
        paths = String[]
        for file = 1:6
            path = joinpath(dir, "sample_$(file).cov")
            open(path, "w") do io
                for site = 1:400
                    println(
                        io,
                        "chr",
                        1 + site % 3,
                        '\t',
                        site,
                        '\t',
                        site,
                        "\t50\t",
                        file,
                        "\t1",
                    )
                end
            end
            push!(paths, path)
        end

        sequential = load_bismark_cov(paths; max_concurrent_files = 1)
        scaffolds = sort(collect(keys(sequential)))
        @test scaffolds == ["chr1", "chr2", "chr3"]
        # Each site is written once per file, so counts sum over 1:6.
        @test all(c -> get_meth(c) == sum(1:6) && get_unmeth(c) == 6, sequential["chr1"])

        bound_ok = Bool[]
        for bound in (2, 4, 8, 100)
            concurrent = load_bismark_cov(paths; max_concurrent_files = bound)
            push!(bound_ok, sort(collect(keys(concurrent))) == scaffolds)
            push!(bound_ok, all(concurrent[s] == sequential[s] for s in scaffolds))
        end
        @test all(bound_ok)

        # Gzipped input takes the same path, and is the case per-file
        # concurrency exists for — decompression is serial within a stream.
        gz_paths = map(paths) do path
            gz_path = path * ".gz"
            open(GzipCompressorStream, gz_path, "w") do io
                write(io, read(path))
            end
            gz_path
        end
        gzipped = load_bismark_cov(gz_paths)
        @test all(gzipped[s] == sequential[s] for s in scaffolds)
    end

    # -------------------------------------------------------------------------
    @testset "load_bismark_cov - Arrow round-trip" begin
        data = load_bismark_cov(MICRO_COV)
        dir = joinpath(mktempdir(), "cov")
        write_methylation(dir, data)

        restored = read_methylation(dir)
        @test collect(keys(restored)) == ["15"]
        @test all(restored["15"][i] == data["15"][i] for i in eachindex(data["15"]))
    end

    # -------------------------------------------------------------------------
    @testset "Arrow round-trip" begin
        data = load_bismark(MICRO_BISMARK)
        calls = data["15"]
        dir = mktempdir()

        write_returns_path = Bool[]
        file_created = Bool[]
        restored_is_structarray = Bool[]
        restored_length_ok = Bool[]
        restored_pos_ok = Bool[]
        restored_payload_ok = Bool[]
        restored_elements_ok = Bool[]
        decoded_meth_ok = Bool[]
        decoded_unmeth_ok = Bool[]
        decoded_context_ok = Bool[]
        decoded_strand_ok = Bool[]
        search_matches = Bool[]
        for compress in (:zstd, :lz4, nothing)
            path = joinpath(dir, "calls_$(something(compress, :none)).arrow")
            push!(
                write_returns_path,
                write_methylation_arrow(path, calls; compress = compress) == path,
            )
            push!(file_created, isfile(path))

            restored = read_methylation_arrow(path)
            push!(restored_is_structarray, restored isa StructArray{AggregatedCall})
            push!(restored_length_ok, length(restored) == length(calls))
            push!(restored_pos_ok, collect(restored.pos) == collect(calls.pos))
            push!(restored_payload_ok, collect(restored.payload) == collect(calls.payload))
            push!(
                restored_elements_ok,
                all(restored[i] == calls[i] for i in eachindex(calls)),
            )

            # Decoded values survive the round-trip, not just the raw bits.
            for (a, b) in zip(restored, calls)
                push!(decoded_meth_ok, get_meth(a) == get_meth(b))
                push!(decoded_unmeth_ok, get_unmeth(a) == get_unmeth(b))
                push!(decoded_context_ok, get_context(a) == get_context(b))
                push!(
                    decoded_strand_ok,
                    Methylation.get_strand_code(a) == Methylation.get_strand_code(b),
                )
            end

            # And binary search still works on the mapped columns.
            push!(
                search_matches,
                [c.pos for c in find_calls_in_range(restored, 31971000, 31971100)] == [c.pos for c in find_calls_in_range(calls, 31971000, 31971100)],
            )
        end
        @test all(write_returns_path)
        @test all(file_created)
        @test all(restored_is_structarray)
        @test all(restored_length_ok)
        @test all(restored_pos_ok)
        @test all(restored_payload_ok)
        @test all(restored_elements_ok)
        @test all(decoded_meth_ok)
        @test all(decoded_unmeth_ok)
        @test all(decoded_context_ok)
        @test all(decoded_strand_ok)
        @test all(search_matches)

        # An empty array is still a valid (readable) file.
        empty_path = joinpath(dir, "empty.arrow")
        write_methylation_arrow(empty_path, alloc_calls(0))
        @test length(read_methylation_arrow(empty_path)) == 0

        # A file that isn't methylation data is rejected rather than mis-read.
        other_path = joinpath(dir, "other.arrow")
        Arrow.write(other_path, (a = [1, 2, 3], b = [4, 5, 6]))
        @test_throws ArgumentError read_methylation_arrow(other_path)
    end

    # -------------------------------------------------------------------------
    @testset "Arrow round-trip - large, zstd, memory-mapped" begin
        # Large enough to exercise multi-batch writing and real compression.
        n = 1_000_000
        rng = Random.MersenneTwister(89)
        positions = UInt32.(cumsum(rand(rng, 1:20, n)))
        payloads = [
            pack_payload(rand(rng, 0:60), rand(rng, 0:60), CTX_CPG, STRAND_FWD) for _ = 1:n
        ]
        calls = aggregated_calls(positions, payloads)

        path = joinpath(mktempdir(), "big.arrow")
        write_methylation_arrow(path, calls; compress = :zstd)
        restored = read_methylation_arrow(path)

        @test length(restored) == n
        @test collect(restored.pos) == positions
        @test collect(restored.payload) == payloads

        # Zstd should comfortably beat the 8-bytes-per-site in-memory footprint.
        @test filesize(path) < 8 * n

        lo, hi = positions[400_000], positions[600_000]
        @test length(find_calls_in_range(restored, lo, hi)) ==
              length(find_calls_in_range(calls, lo, hi))
    end

    # -------------------------------------------------------------------------
    @testset "dataset round-trip (one file per scaffold)" begin
        data = load_bismark(
            IOBuffer(
                "r1\t+\tchr1\t10\tZ\nr2\t+\tchr1\t20\tz\n" *
                "r3\t+\tchr2\t30\tZ\nr4\t+\tscaffold|weird:name\t40\tZ\n",
            );
            strand = STRAND_FWD,
        )

        dir = joinpath(mktempdir(), "methylation")
        @test write_methylation(dir, data) == dir
        @test isfile(joinpath(dir, "scaffolds.tsv"))

        restored = read_methylation(dir)
        @test sort(collect(keys(restored))) == sort(collect(keys(data)))
        @test n_sites(restored) == n_sites(data)
        length_matches = Bool[]
        elements_match = Bool[]
        for chrom in keys(data)
            original, back = data[chrom], restored[chrom]
            push!(length_matches, length(back) == length(original))
            push!(elements_match, all(back[i] == original[i] for i in eachindex(original)))
        end
        @test all(length_matches)
        @test all(elements_match)

        # Scaffold names that aren't valid file names survive via the manifest.
        @test haskey(restored, "scaffold|weird:name")

        @test_throws ArgumentError read_methylation(mktempdir())
    end

    @testset "write helpers" begin
        M = BioinfoTools2.Methylation

        @testset "_unique_stem! - two names sanitizing alike" begin
            used = Set{String}()
            stems = [M._unique_stem!(used, "chr_1") for _ = 1:3]
            @test stems == ["chr_1", "chr_1_1", "chr_1_2"]
            @test used == Set(stems)
        end

        @testset "_per_file - fixed value or function of the path" begin
            @test M._per_file(CTX_CHG, "any.cov") == CTX_CHG
            @test M._per_file(M.infer_strand, "sample_OB.cov") == STRAND_REV
            @test M._per_file(path -> length(path), "abcd") == 4
        end
    end

    @testset "merge_calls - single_rounding packs each site once" begin
        # Two datasets deep enough at one site for re-rounding to matter, plus
        # a site only one of them holds.
        left = MethylationData(
            Dict(
                "c" => aggregated_calls(
                    UInt32[5, 9],
                    [pack_payload(700, 300), pack_payload(1, 1)],
                ),
            ),
        )
        right = MethylationData(
            Dict("c" => aggregated_calls(UInt32[5], [pack_payload(333, 667)])),
        )
        once = merge_calls([left, right]; single_rounding = true)["c"]
        expected = pack_payload(
            Int(get_meth(left["c"][1])) + Int(get_meth(right["c"][1])),
            Int(get_unmeth(left["c"][1])) + Int(get_unmeth(right["c"][1])),
        )
        @test collect(once.pos) == UInt32[5, 9]
        @test once.payload[1] == expected
        @test once.payload[2] == pack_payload(1, 1)
        # One dataset is returned untouched either way.
        @test merge_calls([left]; single_rounding = true)["c"] === left["c"]
        # The default fold is exact for shallow sites, so both agree there.
        shallow = [load_bismark(MICRO_BISMARK), load_bismark(MICRO_BISMARK)]
        @test merge_calls(shallow; single_rounding = true)["15"] ==
              merge_calls(shallow)["15"]
    end

    @testset "load_bismark_cov - Arrow cache" begin
        cache = mktempdir()
        plain = load_bismark_cov(MICRO_COV)
        cold = load_bismark_cov(MICRO_COV; cache)
        warm = load_bismark_cov(MICRO_COV; cache)
        same(a, b) =
            keys(a) == keys(b) && all(
                collect(a[k].pos) == collect(b[k].pos) &&
                collect(a[k].payload) == collect(b[k].payload) for k in keys(a)
            )
        @test same(plain, cold) && same(plain, warm)
        # The warm load is the cached copy, memory-mapped rather than parsed.
        @test !(first(values(warm.scaffolds)).pos isa Vector)
        # Context and strand are baked into the payloads, so each gets its own copy.
        load_bismark_cov(MICRO_COV; cache, context = CTX_CHG)
        @test length(readdir(cache)) == 2
        # A source newer than its copy is re-parsed.
        source = cp(MICRO_COV, joinpath(mktempdir(), "sample.cov"))
        load_bismark_cov(source; cache)
        manifest = joinpath(
            Methylation._cache_dir(cache, source, CTX_CPG, STRAND_NA),
            "scaffolds.tsv",
        )
        built = mtime(manifest)
        sleep(1.1)   # past any filesystem's timestamp resolution
        touch(source)
        @test same(plain, load_bismark_cov(source; cache))
        @test mtime(manifest) > built
        # The multi-file loader goes through the same cache, in `paths` order.
        @test same(
            load_bismark_cov([MICRO_COV, MICRO_COV]),
            load_bismark_cov([MICRO_COV, MICRO_COV]; cache),
        )
    end

    @testset "over_all_reads" begin
        calls(positions, counts) = aggregated_calls(UInt32.(positions), [pack_payload(m, u) for (m, u) in counts])
        counts_of(scaffold) = [(Int(get_meth(c)), Int(get_depth(c))) for c in scaffold]
        # 5hmC files leaving out the 5mC reads, and 5mC files leaving out the 5hmC:
        # 10 has 2 5mC, 1 5hmC, 3 unmodified; 20 no 5mC, yet absent from the 5mC
        # file despite 3 unmodified reads (inconsistent when the 5mC file is the
        # target); 30 all 5mC (absent from the 5hmC file); 40 all 5hmC (absent from
        # the 5mC file).
        hmc = MethylationData(Dict("a" => calls([10, 20, 40], [(1, 3), (2, 3), (4, 0)])))
        mc = MethylationData(Dict(
            "a" => calls([10, 30], [(2, 3), (6, 0)]),
            "only_mc" => calls([5], [(3, 0)]),
        ))
        rebased, n_inconsistent = over_all_reads(hmc, mc)
        @test n_inconsistent == 0
        @test collect(rebased["a"].pos) == UInt32[10, 20, 30, 40]
        @test counts_of(rebased["a"]) == [(1, 6), (2, 5), (0, 6), (4, 4)]
        @test counts_of(rebased["only_mc"]) == [(0, 3)]

        rebased_mc, n_mc = over_all_reads(mc, hmc)
        @test n_mc == 1 # site 20
        @test counts_of(rebased_mc["a"]) == [(2, 6), (0, 5), (6, 6), (0, 4)]
        # The two rebased files share every site and total depth, as `:total` files would.
        @test collect(rebased["a"].pos) == collect(rebased_mc["a"].pos)
        @test [get_depth(c) for c in rebased["a"]] == [get_depth(c) for c in rebased_mc["a"]] == [6, 5, 6, 4]
        @test Int.(get_meth.(rebased["a"])) .+ Int.(get_meth.(rebased_mc["a"])) == [3, 2, 6, 4]

        # Unmodified counts that disagree are counted.
        _, n_bad = over_all_reads(MethylationData(Dict("a" => calls([10], [(1, 2)]))), mc)
        @test n_bad == 1
    end

    @testset "read_methylation - materialize" begin
        dir =
            write_methylation(mktempdir(), load_bismark_cov(MICRO_COV); compress = nothing)
        copied = first(values(read_methylation(dir; materialize = true).scaffolds))
        mapped = first(values(read_methylation(dir).scaffolds))
        @test copied.pos isa Vector{UInt32} && copied.payload isa Vector{UInt32}
        @test copied == mapped
    end
end
