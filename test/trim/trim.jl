# Builds `main.jl` (`using Symbolics` and a `@main` that prints "ok") with
# `juliac --trim` and runs the executable. Code that `__init__` runs is part of
# every trimmed executable that loads Symbolics, so it must survive trimming.
using Test

const HERE = @__DIR__

# Run `cmd` and return its exit code and its combined stdout and stderr. The
# `IOBuffer` is drained while the process runs, so a large verifier log cannot
# block it.
function run_capture(cmd::Cmd)
    buf = IOBuffer()
    p = run(pipeline(ignorestatus(cmd); stdout = buf, stderr = buf))
    return p.exitcode, String(take!(buf))
end

outdir = mktempdir()
juliac = `$(Base.julia_cmd()) --startup-file=no --color=no --project=$HERE -m JuliaC
          --experimental --trim=unsafe-warn --project $HERE
          --output-exe symbolics_trim --bundle $outdir $(joinpath(HERE, "main.jl"))`
# The child Julia must use the trim environment, not the one of this process.
env = copy(ENV)
delete!(env, "JULIA_PROJECT")
delete!(env, "JULIA_LOAD_PATH")
# Build for this machine. With the default (the CPU targets of the system
# image) juliac precompiles every dependency again.
env["JULIA_CPU_TARGET"] = "native"
code, buildlog = run_capture(setenv(juliac, env; dir = outdir))
verify = match(r"Trim verify finished with \d+ errors?, \d+ warnings?", buildlog)
@info "juliac exited with $code; $(verify === nothing ? "no verifier summary" : verify.match)"
code == 0 || println(last(buildlog, 20_000))
@test code == 0

exe = joinpath(outdir, "bin", Sys.iswindows() ? "symbolics_trim.exe" : "symbolics_trim")
@test isfile(exe)
if isfile(exe)
    code, out = run_capture(`$exe`)
    code == 0 || println(out)
    @test code == 0
    @test strip(out) == "ok"
end
