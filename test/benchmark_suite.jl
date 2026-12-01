using Test, BenchmarkTools

include(joinpath(@__DIR__, "..", "benchmark", "benchmarks.jl"))

@test run(SUITE["dstar_jacobian"]["simple/jacobian"]; samples = 1, evals = 1) isa BenchmarkTools.Trial

dstar_leaves = [leaf for (path, leaf) in BenchmarkTools.leaves(SUITE) if occursin("dstar", last(path))]
@test !isempty(dstar_leaves)
for leaf in dstar_leaves
    @test run(leaf; samples = 1, evals = 1) isa BenchmarkTools.Trial
end
