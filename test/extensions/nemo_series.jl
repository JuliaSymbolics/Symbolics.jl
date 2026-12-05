using Symbolics
import Nemo
using Test

@testset "Exact series constants with Nemo" begin
    @variables x a
    p = Num(π)
    c = Symbolics.term(cos, 2)
    r = Symbolics.term(sqrt, 2)
    z = cos(p / 3) - 1//2

    @test_throws ArgumentError expand_series(log(c + x), x, 2)
    @test_throws ArgumentError expand_series(sqrt(1 - r + x), x, 2)
    @test expand_series(1 / (z + x), x, 2).coeffs == Dict(-1//1 => 1)
    @test expand_series(1 / (z * x + x^2), x, 2).coeffs == Dict(-2//1 => 1)
    @test isempty(expand_series(z, x, 2))
    @test_throws ArgumentError expand_series(x / z, x, 2)
    @test_throws ArgumentError expand_series(log(z + x), x, 2)

    θ = 4 * Symbolics.term(atan, 1)
    coeffs = expand_series(1 / sin(θ + x), x, 2).coeffs
    @test Set(keys(coeffs)) == Set((-1//1, 1//1))
    for (e, c) in ((-1//1, -1), (1//1, -1//6))
        @test Symbolics._certified_sign(Num(coeffs[e]) - c) === 0
    end

    log_slope = expand_series(log(r - 1 + x), x, 2).coeffs[1 // 1]
    @test isequal(log_slope, Symbolics.value(1 / (r - 1)))
    @test Symbolics._certified_sign(a + c) === nothing
    @test Symbolics._certified_sign(Symbolics.term(asin, 2)) === nothing
    @test Symbolics._certified_sign(Symbolics.term(log, 0)) === nothing
    invalid_root = Symbolics.term(sqrt, -2)
    invalid_zero = Symbolics.term(^, invalid_root, 2) + 2
    @test Symbolics._certified_sign(invalid_zero) === nothing
    @test_throws ArgumentError expand_series(invalid_zero * x, x, 2)
    # max and min order closed constants by their certified sign
    @test string(expand_series(max(r - 1 + x, p / 4), x, 2)) == "π / 4 + O(x^2)"
    # log(1) is exactly 0, so the tie with x^2 is decided by the x^2 term
    @test string(expand_series(min(p, max(log(Num(1)), x^2)), x, 3)) == "x^2 + O(x^3)"
    # a certified branch point of acos
    e = Symbolics.term(sqrt, 2) * Symbolics.term(sqrt, 8) / 4
    @test isequal(expand_series(acos(e - x), x, 1).coeffs, expand_series(acos(1 - x), x, 1).coeffs)
    zero_cmp = ifelse(log(Num(1)) * x == 0, x, x^2)
    @test expand_series(zero_cmp, x, 3).coeffs == Dict(1//1 => 1)
end
