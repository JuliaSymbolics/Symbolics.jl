using Test
using Symbolics

@testset "Lazy Laplace rule sets" begin
    Threads.nthreads() >= 2 || error("Run this test with at least two Julia threads")
    no_reduce = Symbolics._LAPLACE_RULESET_NOREDUCE
    reduce = Symbolics._LAPLACE_RULESET_REDUCE
    inverse = Symbolics._INVERSE_LAPLACE_RULESET
    @test (@atomic no_reduce.ruleset) === nothing
    @test (@atomic reduce.ruleset) === nothing
    @test (@atomic inverse.ruleset) === nothing

    @variables t s
    @syms f(t) F(s)
    modes = (false, true)
    workspaces = Vector{Symbolics.MatchMaker.RuleWorkspace}(undef, length(modes))
    thread_ids = Vector{Int}(undef, length(modes))
    ready = Threads.Atomic{Int}(0)

    Threads.@threads :static for i in eachindex(modes)
        thread_ids[i] = Threads.threadid()
        Threads.atomic_add!(ready, 1)
        while ready[] < length(modes)
            yield()
        end
        workspaces[i] = Symbolics.transform_rules(f, t, F, s; trig_reduce = modes[i])
    end

    @test thread_ids[1] != thread_ids[2]
    @test workspaces[1].set !== workspaces[2].set
    for (mode, workspace) in zip(modes, workspaces)
        next_workspace = Symbolics.transform_rules(f, t, F, s; trig_reduce = mode)
        @test workspace.set === next_workspace.set
        @test workspace !== next_workspace
        @test workspace.params !== next_workspace.params
        @test isequal(laplace(t, f, t, F, s; rules = workspace, trig_reduce = mode), 1 /
                                                                                     s^2)
    end
end
