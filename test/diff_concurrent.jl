using Symbolics, Test

function run()
    variables = @variables t[1:12]
    xs = collect(first(variables))
    p = prod(xs)
    operators = Differential.(xs)
    expected = [prod(xs[eachindex(xs) .!= i]) for i in eachindex(xs)]
    @test all(isequal(Symbolics.executediff(operators[i], p), Symbolics.unwrap(expected[i])) for i in eachindex(xs))
    mismatches = Threads.Atomic{Int}(0)
    Threads.@threads :static for worker in 1:Threads.nthreads()
        for repeat in 1:10_000
            i = mod1(worker + repeat, length(xs))
            result = Symbolics.executediff(operators[i], p)
            if !isequal(result, Symbolics.unwrap(expected[i]))
                Threads.atomic_add!(mismatches, 1)
            end
        end
    end
    println("THREADS ", Threads.nthreads(), " MISMATCHES ", mismatches[])
    return @test mismatches[] == 0
end
run()
