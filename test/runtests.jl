using BioinfoTools2
using Test

@testset "BioinfoTools.jl" begin
    include("TESTS_sofa_lookup.jl")
    include("TESTS_bit_codes.jl")
    include("TESTS_paralogs.jl")
    include("TESTS_orthologs.jl")
    include("TESTS_reference.jl")
    include("TESTS_data.jl")
    include("TESTS_methylation.jl")
    include("TESTS_mappability.jl")
    include("TESTS_exploration.jl")
    include("TESTS_plotting.jl")
    include("TESTS_modeling.jl")
    include("TESTS_start_sites.jl")
end
