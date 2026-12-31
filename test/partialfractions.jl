using Test
using Symbolics
import Nemo, Groebner
import Symbolics: partial_frac_decomposition

@variables x

# https://en.neurochispas.com/algebra/4-types-of-partial-fractions-decomposition-with-examples/
@test isequal(partial_frac_decomposition((3x - 1) / (x^2 + x - 6), x), 2 / (x + 3) + 1 / (x - 2))
@test isequal(partial_frac_decomposition((9x^2 + 34x + 14) / ((x + 2) * (x^2 - x - 12)), x), expand(3 / (x + 2) + 7 / (x - 4) - 1 / (x + 3)))

# https://tutorial.math.lamar.edu/Problems/Alg/PartialFractions.aspx
@test isequal(partial_frac_decomposition((17x - 53) / (x^2 - 2x - 15), x), expand(4 / (x - 5) + 13 / (x + 3)))
@test isequal(partial_frac_decomposition((34 - 12x) / (3x^2 - 10x - 8), x), (-3) / (2 // 3 + x) + -1 / (-4 + x))
@test isequal(partial_frac_decomposition((125 + 4x - 9x^2) / ((x - 1) * (x + 3) * (x + 4)), x), expand(6 / (x - 1) - 8 / (x + 3) - 7 / (x + 4)))
@test isequal(partial_frac_decomposition((10x + 35) / ((x + 4)^2), x), 10 / (x + 4) + -5 / (x + 4)^2)
@test isequal(partial_frac_decomposition((6x + 5) / ((2x - 1)^2), x), 3 / (2 * (x - 1 // 2)) + 2 / (x - 1 // 2)^2)
@test isequal(partial_frac_decomposition((7x^2 - 17x + 38) / ((x + 6) * (x - 1)^2), x), 8 / (x + 6) + -1 / (x - 1) + 4 / (x - 1)^2)
@test isequal(partial_frac_decomposition((4x^2 - 22x + 7) / ((2x + 3) * (x - 2)^2), x), 2 / (x + 3 // 2) + -3 / (x - 2)^2)
@test_broken isequal(partial_frac_decomposition((3x^2 + 7x + 28) / (x * (x^2 + x + 7)), x, warns = false), expand(4 / x + (3 - x) / (x^2 + x + 7))) # irrational roots
@test isequal(partial_frac_decomposition((4x^3 + 16x + 7) / (x^2 + 4)^2, x), 4x / (x^2 + 4) + 7 / (x^2 + 4)^2)

# check valid expressions
@test partial_frac_decomposition(sin(x), x) === nothing
@test partial_frac_decomposition(x^2 / (x - 1), x) === nothing
@test isequal(partial_frac_decomposition(1 / (x^2 + 2), x, warns = false), 1 / (x^2 + 2))

@testset "linear factors over the complex numbers" begin
    @variables z::Complex
    evaluate(expr, var, val) = ComplexF64(eval(Symbolics.toexpr(substitute(expr, Dict(var => val)))))
    for expr in (
            (z + 2) / (z^2 + 1), 1 / (z^2 + 1)^2, 1 / (z * (z - im)), 1 / (z^2 + 2),
            1 / ((z^2 + 1) * (z - 2im)^2),
        )
        res = partial_frac_decomposition(expr, z)
        @test !isequal(res, expr)
        @test evaluate(res, z, 0.37 + 0.61im) ≈ evaluate(expr, z, 0.37 + 0.61im)
    end
    @test isequal(partial_frac_decomposition(1 / (z^2 + 1), z), (-im // 2) / (z - im) + (im // 2) / (z + im))
    # A complex pole of a real variable has no conjugate partner.
    @test isequal(partial_frac_decomposition(1 / ((x - im) * (x + 2)), x), (2 // 5 - im // 5) / (x - im) + (-2 // 5 + im // 5) / (x + 2))
end
