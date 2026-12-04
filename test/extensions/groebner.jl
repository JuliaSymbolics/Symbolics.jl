using Symbolics
using Symbolics: symbol_to_poly, poly_to_symbol
using Groebner
using Test

@variables x y z

syms = [
    [1], [1, BigInt(2)], [x], [x^2 + 2], [x + (5 // 8)y],
    [1 - x * y * z], [(x + y + z)^5], [0, BigInt(0)y^2, Rational(1)z^3],
    [x, sin((44 // 31)y) * z]
]
for sym in syms
    polynoms, poly_to_bs = Symbolics.symbol_to_poly(sym)
    sym2 = Symbolics.poly_to_symbol(polynoms, poly_to_bs)
    @test isequal(expand.(sym2), expand.(sym))
end

@test isequal(expand.(groebner_basis([x, y])), [y, x])
@test isequal(expand.(groebner_basis([y, x])), [y, x])
@test isequal(expand.(groebner_basis([x])), [x])
@test isequal(expand.(groebner_basis([x, x^2])), [x])
@test isequal(expand.(groebner_basis([BigInt(1)x + 2 // 3])), [x + 2 // 3])

@test Symbolics.is_groebner_basis([x, y, z])
@test Symbolics.is_groebner_basis([x^2 - x, y^2 - y])
@test !Symbolics.is_groebner_basis([x^2 + y, x * y^3 - 1, y^4 - 1])

@variables x1 x2 x3 x4
@test isequal(expand.(groebner_basis([x1, x, y])), [y, x1, x])

# input unchanged
f1 = [x2, x1, x4, x3]
f2 = [x2, x1, x4, x3]
groebner_basis(f1)
@test isequal(expand.(f1), expand.(f2))

@variables x1 x2 x3 x4 x5
system = [
    x1 + x2 + x3 + x4 + x5,
    x1 * x2 + x1 * x3 + x1 * x4 + x1 * x5 + x2 * x3 + x2 * x4 + x2 * x5 + x3 * x4 + x3 * x5 + x4 * x5,
    x1 * x2 * x3 + x1 * x2 * x4 + x1 * x2 * x5 + x1 * x3 * x4 + x1 * x3 * x5 + x1 * x4 * x5 + x2 * x3 * x4 + x2 * x3 * x5 + x2 * x4 * x5 + x3 * x4 * x5,
    x1 * x2 * x3 * x4 + x1 * x2 * x3 * x5 + x1 * x2 * x4 * x5 + x1 * x3 * x4 * x5 + x2 * x3 * x4 * x5,
    x1 * x2 * x3 * x4 * x5 - 1
]
truebasis = [
    x1 + x2 + x3 + x4 + x5,
    x2^2 + x2 * x3 + x2 * x4 + x2 * x5 + x3^2 + x3 * x4 + x3 * x5 + x4^2 + x4 * x5 + x5^2,
    x3^3 + x3 * (x4^2) + x3 * (x5^2) + x4^3 + x4 * (x3^2) + x5 * (x4^2) + x4 * (x5^2) + x5^3 + x5 * (x3^2) + x3 * x4 * x5,
    x4^4 + x4 * (x5^3) + x5^4 + x5 * (x4^3) + (x4^2) * (x5^2),
    x5^5 - 1
]
basis = expand.(groebner_basis(system))
@test isequal(basis, truebasis)
@test Symbolics.is_groebner_basis(basis)

basis = expand.(groebner_basis(system, linalg=:deterministic))
@test isequal(basis, truebasis)
@test Symbolics.is_groebner_basis(basis)

N = 45671930739135174346839766056203605080877915151
system = [
    x1 + x2 + x3 + x4,
    x1 * x2 + x1 * x3 + x1 * x4 + x2 * x3 + x2 * x4 + x3 * x4,
    x1 * x2 * x3 + x1 * x2 * x4 + x1 * x3 * x4 + x2 * x3 * x4,
    x1 * x2 * x3 * x4 + N
]
truebasis = [
    x1 + x2 + x3 + x4,
    x2^2 + x2 * x3 + x3^2 + x2 * x4 + x3 * x4 + x4^2,
    x3^3 + x3^2 * x4 + x3 * x4^2 + x4^3,
    x4^4 - N
]
basis = expand.(groebner_basis(system))
@test isequal(expand.(basis), truebasis)
@test Symbolics.is_groebner_basis(basis)

# issues/1323
@variables t S(t) R(t)
sys = [-12 + 5S, 2 + 5R]
@test isequal(expand.(groebner_basis(sys, ordering=Lex(S, R))), [2//5 + R, -12//5 + S])
sys = [S^2 + 2*R^2 - 1, S*R - 1]
res = [(1//2) - (1//2)*(R^2) + R^4, S - R + (2//1)*(R^3)]
@test isequal(expand.(groebner_basis(sys, ordering=Lex(S, R))), res)

# Groebner does not yet work with constant ideals
@test_broken groebner_basis([1])

@testset "symbolic_solve through quartic elimination" begin
    vars = [x, y]
    system = [x^4 + 1, y - x]
    default_roots = @test_logs symbolic_solve(system, vars)
    roots, conditions = @test_logs symbolic_solve(system, vars; return_assumptions = true)
    @test isempty(conditions)

    @variables A1 A4
    param_system = [A1^2 * x^4 + A4^2, y - x]
    point = Dict(A1 => 2, A4 => 3)
    zero_point = Dict(A1 => 2, A4 => 0)
    param_default = @test_logs (:info, r"Assuming .* != 0") symbolic_solve(param_system, vars)
    param_roots, conditions = @test_logs symbolic_solve(param_system, vars; return_assumptions = true)
    @test length(conditions) == 1
    condition = only(conditions)
    @test Symbolics.operation(condition) === (!=)
    @test Set(Symbolics.get_variables(condition)) == Set(Symbolics.unwrap.((A1, A4)))
    holds_at(values) = Symbolics.unwrap_const(substitute(condition, values; fold = Val(true)))
    @test holds_at(point) === true
    @test holds_at(zero_point) === false

    tolerance(z) = 128 * eps(one(real(float(z))))
    function checked_solutions(solutions, parameters, a, c)
        @test length(solutions) == 4
        values = map(solutions) do solution
            xv, yv = map((x, y)) do variable
                Symbolics.symbolic_to_float(substitute(solution[variable], parameters; fold = Val(true)))
            end
            tol = tolerance(xv)
            quartic_term = a * xv^4
            @test abs(quartic_term + c) <= tol * (abs(quartic_term) + c)
            @test abs(yv - xv) <= tol * max(abs(xv), abs(yv))
            return (xv, yv)
        end
        @test length(unique(first.(values))) == 4
        return sort!(values; by = solution -> angle(first(solution)))
    end

    for (default, collected, parameters, a, c) in (
        (default_roots, roots, Dict{Num, Int}(), 1, 1),
        (param_default, param_roots, point, 4, 9)
    )
        default_values = checked_solutions(default, parameters, a, c)
        collected_values = checked_solutions(collected, parameters, a, c)
        for (lhs, rhs) in zip(default_values, collected_values)
            @test all(isapprox.(lhs, rhs; rtol = tolerance(first(lhs))))
        end
    end
end
