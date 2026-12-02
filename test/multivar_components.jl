using Symbolics, Groebner, Nemo, Test

@testset "Multivar components" begin
    @variables x y z a
    polynomial = (x - y) * (x - z) * (y - z)
    witnesses = [Dict(x => 1, y => 1, z => 2), Dict(x => 1, y => 2, z => 1), Dict(x => 2, y => 1, z => 1)]
    for expression in (polynomial, expand(polynomial)), vars in ([x, y, z], [z, y, x])
        solutions = symbolic_solve([expression], vars; warns = false)
        @test length(solutions) == 3
        @test all(solution -> issetequal(keys(solution), vars), solutions)
        @test all(solution -> isequal(simplify(expand(substitute(expression, solution))), 0), solutions)
        for witness in witnesses
            @test any(solution -> all(v -> isequal(Symbolics.value(substitute(solution[v], witness)), witness[v]), vars), solutions)
        end
    end

    equations = [x * y, z * (x - 1)]
    solutions = symbolic_solve(equations, [x, y, z]; warns = false)
    @test length(solutions) == 3
    @test all(solution -> all(eq -> isequal(simplify(expand(substitute(eq, solution))), 0), equations), solutions)
    for witness in (Dict(x => 0, y => 2, z => 0), Dict(x => 2, y => 0, z => 0), Dict(x => 1, y => 0, z => 2))
        @test any(solution -> all(v -> isequal(Symbolics.value(substitute(solution[v], witness)), witness[v]), [x, y, z]), solutions)
    end

    solutions = symbolic_solve([a * polynomial], [x, y, z]; warns = false)
    @test length(solutions) == 3
    @test all(solution -> !haskey(solution, a), solutions)
end

@testset "Factored axis families" begin
    @variables x y z a

    function check_families(equations, vars, expected)
        solutions = symbolic_solve(equations, vars; warns = false)
        @test solutions isa Vector
        if solutions isa Vector
            @test length(solutions) == length(expected)
            @test all(solution -> issetequal(keys(solution), vars), solutions)
            @test all(solutions) do solution
                all(eq -> isequal(simplify(expand(substitute(eq, solution))), 0), equations)
            end
            for family in expected
                @test any(solutions) do solution
                    all(v -> isequal(Symbolics.value(simplify(expand(solution[v] - family[v]))), 0), vars)
                end
            end
        end
    end

    @testset "Generic external parameters" begin
        check_families(
            [a * x * y, z - a], [x, y, z],
            [Dict(x => 0, y => y, z => a), Dict(x => x, y => 0, z => a)]
        )
    end
    @testset "Free coordinate in order $(vars)" for vars in ([x, y], [y, x])
        check_families([x * y], vars, [Dict(x => 0, y => y), Dict(x => x, y => 0)])
    end
    @testset "Axis generators $(equations)" for equations in ([x * y, z], [x * y, z, x^2 * y])
        check_families(
            equations, [x, y, z],
            [Dict(x => 0, y => y, z => 0), Dict(x => x, y => 0, z => 0)]
        )
    end
    @testset "Finite systems" begin
        @test isnothing(symbolic_solve([x * y, x^2 + y^2], [x, y]; warns = false))
        check_families(
            [x^2 - 1, y - x], [x, y], [Dict(x => 1, y => 1), Dict(x => -1, y => -1)]
        )
    end
end
