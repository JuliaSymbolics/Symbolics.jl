function stage_benchmark_suite(pkgpath::AbstractString)
    staged = mktempdir()
    cp(joinpath(pkgpath, "benchmark"), staged; force = true)
    return joinpath(staged, "benchmarks.jl")
end
