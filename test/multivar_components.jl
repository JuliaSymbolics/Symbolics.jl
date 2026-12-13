using Symbolics, Groebner, Nemo, Test

function contains_witness(solutions, vars, coordinates)
    witness = Dict(zip(vars, coordinates))
    return any(solutions) do solution
        all(vars) do v
            value_at_witness = Symbolics.value(substitute(solution[v], witness))
            isequal(value_at_witness, witness[v])
        end
    end
end

@testset "Multivar components" begin
    @variables x y z a
    vars = [x, y, z]
    polynomial = (x - y) * (x - z) * (y - z)
    expressions = (polynomial, expand(polynomial))
    for (order, expression) in Iterators.product((vars, reverse(vars)), expressions)
        solutions = symbolic_solve([expression], order; warns = false)
        @test length(solutions) == 3
        @test all(solution -> issetequal(keys(solution), order), solutions)
        @test all(solution -> isequal(simplify(expand(substitute(expression, solution))), 0), solutions)
        for witness in ((1, 1, 2), (1, 2, 1), (2, 1, 1))
            @test contains_witness(solutions, vars, witness)
        end
    end

    equations = [x * y, z * (x - 1)]
    solutions = symbolic_solve(equations, vars; warns = false)
    @test length(solutions) == 3
    @test all(solutions) do solution
        all(eq -> isequal(simplify(expand(substitute(eq, solution))), 0), equations)
    end
    for witness in ((0, 2, 0), (2, 0, 0), (1, 0, 2))
        @test contains_witness(solutions, vars, witness)
    end

    solutions = symbolic_solve([a * polynomial], vars; warns = false)
    @test length(solutions) == 3
    @test all(solution -> !haskey(solution, a), solutions)
end

@testset "Factor branch regressions" begin
    @variables x y z

    @testset "Fallback after an incomplete split" begin
        equations = [x * y^2, z^2]
        solutions = symbolic_solve(equations, [x, z, y]; warns = false)
        @test solutions isa Vector
        if solutions isa Vector
            @test any(solutions) do solution
                coordinates = map(v -> Symbolics.value(solution[v]), (x, z, y))
                isequal(coordinates, (0, 0, Symbolics.value(y)))
            end
            @test all(solutions) do solution
                all(eq -> isequal(simplify(expand(substitute(eq, solution))), 0), equations)
            end
        end
    end

    @testset "Linear separating polynomial over the parameter field" begin
        equation = y * (x * z - 1)
        solutions = symbolic_solve([equation], [y, x, z]; warns = false)
        @test solutions isa Vector
        if solutions isa Vector
            @test all(solutions) do solution
                isequal(simplify_fractions(expand(substitute(equation, solution))), 0)
            end
            for witness in ((0, 0, 0), (2, 3, 1 // 2))
                @test contains_witness(solutions, [x, y, z], witness)
            end
        end
    end

    quadratic = y * (x^2 * z - 1)
    @testset "Quadratic separator for $equation" for equation in (quadratic, expand(quadratic))
        solutions = symbolic_solve([equation], [y, x, z]; warns = false)
        @test solutions isa Vector
        if solutions isa Vector
            @test any(solutions) do solution
                coordinates = map(v -> Symbolics.value(solution[v]), (x, y, z))
                isequal(coordinates, (Symbolics.value(x), 0, Symbolics.value(z)))
            end
            @test all(solutions) do solution
                isequal(simplify_fractions(expand(substitute(equation, solution))), 0)
            end
        end
    end

    @testset "Scalar ideals" begin
        for equations in ([1], [1 ~ 0], [0])
            @test symbolic_solve(equations, [x, y, z]; warns = false) === nothing
        end
    end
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
                    all(vars) do v
                        difference = simplify(expand(solution[v] - family[v]))
                        isequal(Symbolics.value(difference), 0)
                    end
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
    axis_systems = ([x * y, z], [x * y, z, x^2 * y])
    @testset "Axis generators $(equations)" for equations in axis_systems
        check_families(
            equations, [x, y, z],
            [Dict(x => 0, y => y, z => 0), Dict(x => x, y => 0, z => 0)]
        )
    end
    lines = (x - y) * (x - z), (y - z) * x
    line_orders = (
        [x, y, z], [x, z, y], [y, x, z], [y, z, x], [z, x, y], [z, y, x],
    )
    @testset "Three lines in order $(vars)" for vars in line_orders
        solutions = symbolic_solve([lines...], vars; warns = false)
        @test all(solution -> issetequal(keys(solution), vars), solutions)
        @test all(solutions) do solution
            all(eq -> isequal(simplify(expand(substitute(eq, solution))), 0), lines)
        end
        for witness in ((2, 2, 2), (0, 2, 0), (0, 0, 2))
            @test contains_witness(solutions, [x, y, z], witness)
        end
    end
    @testset "Non-reduced line in order $(vars)" for vars in ([x, y], [y, x])
        equations = [x * y, x^2]
        solutions = symbolic_solve(equations, vars; warns = false)
        @test contains_witness(solutions, [x, y], (0, 2))
        @test all(solutions) do solution
            all(eq -> isequal(simplify(expand(substitute(eq, solution))), 0), equations)
        end
    end
    @testset "Line and point" begin
        solutions = symbolic_solve([x * y, y * (y - 1), z], [x, y, z]; warns = false)
        for witness in ((2, 0, 0), (0, 1, 0))
            @test contains_witness(solutions, [x, y, z], witness)
        end
    end
    @testset "One warning for $(equations)" for (equations, vars) in (
            ([x * y^2, z^2], [x, z, y]),
            ([(x - y) * (x - z) * (y - z)], [x, y, z]),
        )
        @test_logs (:warn, "Infinite number of solutions") symbolic_solve(equations, vars)
    end
    @testset "Finite systems" begin
        @test isnothing(symbolic_solve([x * y, x^2 + y^2], [x, y]; warns = false))
        check_families(
            [x^2 - 1, y - x], [x, y], [Dict(x => 1, y => 1), Dict(x => -1, y => -1)]
        )
    end
end

@testset "Finite solver dispatch" begin
    @variables x y
    vars = [x, y]
    linear = [x - 1, y - 2]
    @test_throws DomainError symbolic_solve(linear, [x, x, y]; warns = false)
    solution = only(symbolic_solve(linear, vars; warns = false))
    @test isequal(Dict(v => Symbolics.value(root) for (v, root) in solution), Dict(x => 1, y => 2))

    cubic = [x^3 - x - 1, y - x]
    extension = Base.get_extension(Symbolics, :SymbolicsGroebnerExt)
    direct() = extension.solve_zerodim(cubic, vars; warns = false)
    dispatch() = Symbolics.solve_multivar(cubic, vars; warns = false)
    @test length(symbolic_solve(cubic, vars; warns = false)) == 3
    @test length(direct()) == 3
    @test length(dispatch()) == 3
    direct_bytes = @allocated direct()
    dispatch_bytes = @allocated dispatch()
    @test dispatch_bytes <= 1.05 * direct_bytes
end
