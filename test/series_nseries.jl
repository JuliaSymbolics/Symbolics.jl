# Tests for _nseries: cross-checks vs taylor_coeff (analytic) and hand-known series.

using Symbolics
using Symbolics: _nseries, _series_coeff_at, _series_valuation, value
using Test

@variables x a b

# 1.0 at 0 in floating point, but not exactly 1
_near_one(y) = 1 + 1.0e-20 * cos(y)
@register_symbolic _near_one(y)

# a registered function with a derivative rule, expanded through the generic derivative loop
_cubic(y) = 1 + 2y + 3y^2 + 4y^3
@register_symbolic _cubic(y)
Symbolics.@register_derivative _cubic(y) 1 2 + 6y + 12y^2
# a registered function whose derivative is a chain of operators that are expanded by composition
_chain(y) = y
@register_symbolic _chain(y)
Symbolics.@register_derivative _chain(y) 1 exp(sin(y)^2) / (1 + y^2)

# coeff of x^e from _nseries, as a plain value
nc(expr, e, order) = value(_series_coeff_at(_nseries(expr, x, order), Rational{Int}(e)))

# compare _nseries coeffs 0..hi against taylor_coeff
function matches_taylor(expr, hi)
    s = _nseries(expr, x, hi + 1)
    tc = Symbolics.taylor_coeff(expr, x, 0:hi; rationalize = true)
    return all(isequal(value(_series_coeff_at(s, k)), value(tc[k + 1])) for k in 0:hi)
end

@testset "_nseries series expansion" begin
    @testset "variable, const, polynomial" begin
        @test nc(x, 1, 3) == 1
        @test nc(x, 0, 3) == 0
        @test nc(3, 0, 3) == 3
        @test nc(1 + x + x^2, 2, 5) == 1
        @test nc(2x, 1, 3) == 2
    end

    @testset "exp / sin / cos vs taylor_coeff" begin
        @test matches_taylor(exp(x), 8)
        @test matches_taylor(sin(x), 8)
        @test matches_taylor(cos(x), 8)
        @test matches_taylor(exp(x) + sin(x), 7)
        @test matches_taylor(exp(x) * cos(x), 7)
        @test matches_taylor(sin(x^2), 8)       # vanishing inner arg of degree 2
        @test matches_taylor(exp(x^2), 8)
    end

    @testset "log vs taylor_coeff" begin
        @test matches_taylor(log(1 + x), 7)
        @test matches_taylor(log(1 - x), 7)
        @test matches_taylor(log(1 + x^2), 7)
        @test isempty(_nseries(log(1 + x), x, 0))
        @test isequal(nc(log2(1 + x), 1, 3), value(1 / Symbolics.term(log, 2)))  # exact, no Float64
        @test nc(log1p(x), 22, 24) == -1 // 22 && nc(log1p(x), 23, 24) == 1 // 23
        # the constant 1e-20 is kept, not rounded away in 1 + 1e-20
        s = expand_series(1 / log1p(1.0e-20 + x), x, 2)
        @test minimum(keys(s.coeffs)) == 0
        @test isapprox(s.coeffs[0 // 1], Float64(1 / log1p(big(1.0e-20))); rtol = 4eps())
        @test isapprox(s.coeffs[1 // 1], Float64(-1 / log1p(big(1.0e-20))^2); rtol = 4eps())
        @test nc(log1p(1.0e-20 + x), 0, 2) == log1p(1.0e-20)
        @test_throws ArgumentError expand_series(log1p(-1 + x), x, 2)
    end

    @testset "integer powers / sqrt (Puiseux) vs taylor_coeff" begin
        @test matches_taylor((1 + x)^3, 5)
        @test matches_taylor((1 + x)^(-1), 6)     # geometric series, isdiv? ispow(-1)
        @test matches_taylor(sqrt(1 + x), 6)      # (1+x)^(1/2), analytic at 0
        # sqrt(x) itself is Puiseux: leading x^(1/2)
        @test nc(sqrt(x), 1 // 2, 3) == 1
        @test _series_valuation(_nseries(sqrt(x), x, 3)) == 1 // 2
    end

    @testset "Laurent poles (true poles, where taylor_coeff errors)" begin
        # exp(x)/x = x^-1 + 1 + x/2 + x^2/6 + ...
        @test nc(exp(x) / x, -1, 3) == 1
        @test nc(exp(x) / x, 0, 3) == 1
        @test nc(exp(x) / x, 1, 3) == 1 // 2
        @test nc(exp(x) / x, 2, 3) == 1 // 6
        @test _series_valuation(_nseries(exp(x) / x, x, 3)) == -1

        # exp(x)/x^2 = x^-2 + x^-1 + 1/2 + ...
        @test nc(exp(x) / x^2, -2, 2) == 1
        @test nc(exp(x) / x^2, -1, 2) == 1
        @test nc(exp(x) / x^2, 0, 2) == 1 // 2

        # 1/x
        @test nc(1 / x, -1, 2) == 1
        @test nc(1 / x, 0, 2) == 0

        # 1/sin(x) = x^-1 + x/6 + 7x^3/360 + ...
        @test nc(1 / sin(x), -1, 4) == 1
        @test nc(1 / sin(x), 1, 4) == 1 // 6
        @test nc(1 / sin(x), 3, 4) == 7 // 360

        # non-monomial denominator: exp(x)/(x(1+x)) = x^-1 + 0 + x/2 - x^2/3 + ...
        @test nc(exp(x) / (x * (1 + x)), -1, 3) == 1
        @test nc(exp(x) / (x * (1 + x)), 0, 3) == 0
        @test nc(exp(x) / (x * (1 + x)), 1, 3) == 1 // 2
        @test nc(exp(x) / (x * (1 + x)), 2, 3) == -1 // 3
    end

    @testset "removable singularity" begin
        # sin(x)/x = 1 - x^2/6 + x^4/120
        @test nc(sin(x) / x, 0, 5) == 1
        @test nc(sin(x) / x, 2, 5) == -1 // 6
        @test nc(sin(x) / x, 4, 5) == 1 // 120
        # (1-cos(x))/x^2 = 1/2 - x^2/24 + ...
        @test nc((1 - cos(x)) / x^2, 0, 4) == 1 // 2
        @test nc((1 - cos(x)) / x^2, 2, 4) == -1 // 24
    end

    @testset "symbolic coefficients / free parameter" begin
        # a + sin(x)/x = (1+a) - x^2/6
        @test isequal(value(nc(a + sin(x) / x, 0, 3) - (1 + a)), 0)
        @test nc(a + sin(x) / x, 2, 3) == -1 // 6
        # a*exp(x)/x : pole with a parametric coefficient
        @test isequal(value(nc(a * exp(x) / x, -1, 2) - a), 0)
    end

    @testset "exact irrational coefficients (#1299)" begin
        # sin(x+1) coefficients (sin(1), cos(1), …) must stay exact-symbolic, never floats.
        s = _nseries(sin(x + 1), x, 4)
        c0 = _series_coeff_at(s, 0 // 1)
        c1 = _series_coeff_at(s, 1 // 1)
        c2 = _series_coeff_at(s, 2 // 1)
        c3 = _series_coeff_at(s, 3 // 1)
        for c in (c0, c1, c2, c3)
            @test !(c isa AbstractFloat)
            @test c isa Symbolics.SymbolicT
        end
        @test occursin("sin(1)", string(c0))
        @test occursin("cos(1)", string(c1))
        @test isequal(c2, -Symbolics.term(sin, 1) / 2)
        @test isequal(c3, -Symbolics.term(cos, 1) / 6)
        @test !(nc(cos(x + 1 // 10^10), 0, 2) isa Number)          # below 1, not the integer 1
        @test !(nc(exp(x + 1 // 10^17), 0, 2) isa Number)
        @test !(nc(_near_one(x), 0, 1) isa Number)                # only known identities fold
    end

    @testset "Puiseux reciprocal" begin
        # 1/(1+sqrt(x)) = 1 - x^(1/2) + x - x^(3/2) + …
        @test nc(1 / (1 + sqrt(x)), 0, 2) == 1
        @test nc(1 / (1 + sqrt(x)), 1 // 2, 2) == -1
        @test nc(1 / (1 + sqrt(x)), 1, 2) == 1
        @test nc(1 / (1 + sqrt(x)), 3 // 2, 2) == -1
        @test _series_valuation(_nseries(1 / (1 + sqrt(x)), x, 2)) == 0 // 1
        # cube-root grid
        cbrt_x = Symbolics.term(^, Symbolics.unwrap(x), 1 // 3)
        @test nc(1 / (1 + cbrt_x), 1 // 3, 1) == -1
        @test nc(1 / (1 + cbrt_x), 2 // 3, 1) == 1
        # 1/(x^2(1+x)) keeps all terms below the cutoff
        @test nc(1 / (x^2 * (1 + x)), -2, 2) == 1
        @test nc(1 / (x^2 * (1 + x)), -1, 2) == -1
        @test nc(1 / (x^2 * (1 + x)), 0, 2) == 1
        @test nc(1 / (x^2 * (1 + x)), 1, 2) == -1
        @test string(expand_series(1 / (1 + x^(999999 // 1000000)), x, 2)) ==
            "1 - x^(999999//1000000) + x^(999999//500000) + O(x^2)"
        n = 2 * isqrt(typemax(Int)) + 1                  # sums of these exponents overflow Int
        ea, eb = (n - 1) // n, (n - 3) // (n - 2)
        left = expand_series(1 + x^ea, x, 1)
        right = expand_series(1 + x^eb, x, 1)
        @test (left * right).coeffs == Dict(0 // 1 => 1, ea => 1, eb => 1)

        s = expand_series(1 / (1 + x^ea + x^eb), x, 1)
        @test s.coeffs == Dict(0 // 1 => 1, ea => -1, eb => -1) && s.order == 1
    end

    @testset "leading exponent found by probing" begin
        # 1/(sin(x^3)-x^3): den leads at x^9, so 1/den leads at x^-9
        @test nc(1 / (sin(x^3) - x^3), -9, -7) == -6
        @test _series_valuation(_nseries(1 / (sin(x^3) - x^3), x, -7)) == -9 // 1
        @test nc(1 / (sin(x^85) - x^85), -255, -254) == -6
        @test_throws ArgumentError _nseries(1 / (sin(x^86) - x^86), x, -257)  # x^258: beyond the probe
    end

    @testset "trig of a non-analytic argument with a nonzero constant" begin
        # sin(1+sqrt(x)) via angle addition; coeffs stay exact-symbolic
        s = _nseries(sin(1 + sqrt(x)), x, 2)
        c_h = _series_coeff_at(s, 1 // 2)   # cos(1)
        c_1 = _series_coeff_at(s, 1 // 1)   # -sin(1)/2
        @test !(value(c_h) isa AbstractFloat)
        @test occursin("cos(1)", string(c_h))
        @test isequal(c_1, -Symbolics.term(sin, 1) / 2)
        @test !any(occursin("1//0", string(value(c))) for c in values(s.coeffs))
    end

    @testset "parameter cancellation gives an exact zero" begin
        # x^1 coefficient must collapse to a true zero; leading exponent is 2, not a phantom
        e = (a + b) * x - a * x - b * x + x^2
        @test _series_valuation(_nseries(e, x, 3)) == 2 // 1
        @test nc(e, 2, 3) == 1
        @test value(_series_coeff_at(_nseries(e, x, 3), 1 // 1)) == 0
    end

    @testset "high-order coefficients beyond Int64" begin
        # Coefficients widen to BigInt as needed and narrow back when they fit.
        @test nc(exp(x), 20, 21) == 1 // factorial(big(20))
        @test nc(exp(x), 25, 26) == 1 // factorial(big(25))
        s = _nseries(exp(sqrt(x)), x, 30)   # Puiseux + high order: no overflow
        @test _series_valuation(s) == 0 // 1
        @test nc(exp(sqrt(x)), 10, 30) == 1 // factorial(big(20))
        @test _series_coeff_at(_nseries(exp(x), x, 5), 2 // 1) isa Rational{Int}   # narrows back
        # reciprocal recurrence and binomial coefficients (SymPy values)
        @test nc(x / sin(x), 20, 22) == 91546277357 // big(401428831349145600000)
        @test nc((1 + x)^(1 // 2), 39, 40) ==
            big(22091732848375837675) // big(18889465931478580854784)
    end

    @testset "unary functions of non-analytic arguments" begin
        # Reference values from SymPy series().
        @test nc(tan(sqrt(x)), 1 // 2, 2) == 1 && nc(tan(sqrt(x)), 3 // 2, 2) == 1 // 3
        @test nc(sinh(sqrt(x)), 1 // 2, 2) == 1 && nc(sinh(sqrt(x)), 3 // 2, 2) == 1 // 6
        s = _nseries(atan(1 + sqrt(x)), x, 2)   # atan(1) + x^(1/2)/2 - x/4 + x^(3/2)/12
        @test isequal(value(_series_coeff_at(s, 0)), value(atan(Num(1))))
        @test [value(_series_coeff_at(s, e)) for e in (1 // 2, 1, 3 // 2)] ==
            [1 // 2, -1 // 4, 1 // 12]
        @test nc(tanh(x^2), 6, 7) == -1 // 3
        @test nc(asin(x / 2), 3, 4) == 1 // 48
        @test matches_taylor(tan(x), 6) && matches_taylor(atan(x), 6)
        @test isequal(nc(tan(a * x), 3, 4), value((1 // 3) * a^3))
        @test nc(tan(x) / x^2, -1, 3) == 1 && nc(tan(x) / x^2, 1, 3) == 1 // 3
        @test nc(atan(x, 1 + x), 2, 3) == -1                    # two-argument term
        @test nc(atan(x, 1 + x), 1, 3 // 2) == 1                  # fractional cutoff
        @test string(nc(atan(1 + x, 1 + x^2), 0, 1 // 2)) == "atan(1, 1)"
        f = sqrt(sin(x^88) - x^88 + 2x^264)              # base leads at (11//6)*x^264
        s = _nseries(f, x, 132)
        @test isempty(s) && s.order == 132
        @test isequal(nc(f, 132, 133), Symbolics.term(sqrt, 11 // 6))
    end

    @testset "atan and conditional branch boundaries" begin
        for order in (1, 3)
            @test_throws ArgumentError _nseries(atan(x, -1), x, order)
            @test_throws ArgumentError _nseries(atan(x, x), x, order)
            @test_throws ArgumentError _nseries(atan(-x^2, -1), x, order)
        end
        @test nc(atan(x^2, -1), 2, 3) == -1
        @test nc(atan(sqrt(x), 1), 1 // 2, 1) == 1
        @test nc(atan(1, sqrt(x)), 1 // 2, 1) == -1
        @test nc(atan(1.0 + x, 1.0), 0, 2) == atan(1.0, 1.0)
        @test_throws ArgumentError _nseries(atan(1 / x, 1), x, 2)
        for c in (1.0e-200, 1.0e200)
            @test nc(atan(c + x, c), 0, 1) === atan(c, c)
            @test nc(atan(c + x, c), 1, 2) === (0.5 / c)
        end
        for r in (1.0e-320, 1.0e308)
            @test nc(atan(r + r * x, r), 1, 2) === 0.5
            @test nc(atan(r, r + r * x), 1, 2) === -0.5
        end
        r = Rational{BigInt}(1.0e-320)
        for (expr, slope) in (
                (atan(r + Float64(r) * x, r), 0.5),
                (atan(r, r + Float64(r) * x), -0.5),
            )
            @test nc(expr, 1, 2) === slope
            @test isequal(nc(expr, 0, 2), nc(atan(r + x, r), 0, 2))
        end
        for z in (3, big(1) // big(10)^320), order in (2, 3)

            c1 = nc(atan(x + 0.5x^2, z), 1, order)
            @test c1 isa Union{Integer, Rational} && c1 == inv(big(z) // 1)
        end
        z = big(1) // big(10)^320
        f = atan(x + 1.0e-320x^2, z)
        @test nc(f, 1, 3) == inv(z)
        @test nc(f, 2, 3) === Float64(Rational{BigInt}(1.0e-320) / z)
        c = Int64(4_000_000_000)
        @test nc(atan(c + x, c), 1, 2) == 1 // (2c)
        # a float center with a symbolic increment: the weights are rounded
        for f in (atan(0.3 + a * x, 1.0), atan(0.3 + x, a), atan(a + x, 0.3))
            @test !any(
                c -> occursin(r"\d{25,}", string(c)),
                values(expand_series(f, x, 4).coeffs)
            )
        end
        for op in (ifelse, Symbolics.ifelse_eager, Symbolics.ifelse_branching)
            @test_throws ArgumentError _nseries(op(x < 0, -x, x), x, 3)
            @test_throws ArgumentError _nseries(op(x^2 <= 0, 1, x), x, 3)
            @test nc(op(x < 1, x^2, -x), 2, 3) == 1
            @test nc(op(x^2 > 0, x, -x), 1, 3) == 1
            @test nc(op((x < 0) | (x < 1), x, x^2), 1, 3) == 1
            @test nc(op((x < 0) & (x > 1), x, x^2), 2, 3) == 1
            @test_throws ArgumentError _nseries(op((x < 0) & (x < 1), -x, x), x, 3)
            # a condition free of `x`: decided, or undecided and applied to each coefficient
            p = Num(π)
            for f in (
                    op(p > 0, sign(x), 0), op(p > 0, abs(x), 0),
                    op(p > 0, floor(1 + x), 0), op(a > 0, abs(x), 0),
                )
                @test_throws ArgumentError expand_series(f, x, 4)
            end
            @test expand_series(op(p > 0, 1 / x, 0), x, 2).coeffs == Dict(-1 // 1 => 1)
            @test expand_series(op(p < 0, 1 / x, exp(x)), x, 3).coeffs ==
                expand_series(exp(x), x, 3).coeffs
            cond = value(a > 0)
            @test isequal(nc(op(a > 0, 1 / x, x), -1, 2), Symbolics.term(op, cond, 1, 0))
            @test isequal(nc(op(a > 0, 1 / x, x), 1, 2), Symbolics.term(op, cond, 0, 1))
        end
    end

    @testset "non-analytic and non-real expansions are rejected" begin
        @test_throws ArgumentError _nseries(asin(1 + x), x, 2)   # branch point of asin at 1
        @test_throws ArgumentError _nseries(atan(1 / x), x, 2)     # pole inside the function
        @test_throws ArgumentError _nseries(abs(x), x, 2)        # kink
        @test_throws ArgumentError _nseries(sign(x), x, 2)       # jump
        @test nc(abs(1 + x), 1, 3) == 1                          # smooth away from the kink
        for f in (
                floor(1 + x), ceil(1 + x), max(x, -x), sqrt(-1 + x), sqrt(-2x), log(
                    -1 +
                        x
                ),
            )
            @test_throws ArgumentError _nseries(f, x, 2)         # jump, kink, or not real
        end
        @test nc(max(x, 1 + x), 0, 2) == 1
        # piecewise functions whose piece does not change at the expansion point
        @test nc(max(sqrt(x), -1), 1 // 2, 1) == 1 && nc(min(sqrt(x), 1), 1 // 2, 1) == 1
        @test nc(max(x^2, 0), 2, 3) == 1 && nc(min(x^2, 2x^2, -x^4), 4, 6) == -1
        @test nc(max(x, x + x^5), 1, 3) == 1                    # branches differ beyond the cutoff
        @test nc(floor(1 + x^2), 0, 3) == 1 && nc(ceil(1 - x^2), 0, 3) == 1
        @test nc(floor(1 + sqrt(x)), 0, 3) == 1                 # real only for x > 0
        @test nc(abs(-x^2 + x^3), 2, 4) == 1 && nc(abs(-x^2 + x^3), 3, 4) == -1
        for f in (max(x, x + x^5), floor(1 - x^2), floor(1 + cbrt(x)), abs(x^3), sign(x^2))
            @test_throws ArgumentError _nseries(f, x, 6)       # piece changes, or jump at x = 0
        end
        sqrt2 = Symbolics.term(sqrt, 2)
        @test_throws ArgumentError expand_series(sqrt(-1 + x), x, 0)
        @test_throws ArgumentError expand_series(log(-sqrt2 + x), x, 2)
        @test_throws ArgumentError expand_series(sqrt(-sqrt2 + x), x, 2)
        @test string(nc(log(sqrt2 + x), 0, 2)) == "log(sqrt(2))"
        @test_throws ArgumentError _nseries(1 / (x - x), x, 2)     # not finite
        @test_throws ArgumentError expand_series(sin(x), x + 1, 2)
        @test_throws ArgumentError expand_series(sin(x), x, 2; x0 = x)
    end

    @testset "piecewise series at symbolic and floating-point boundaries" begin
        for g in (min, max)
            @test_throws ArgumentError expand_series(g(a + x, a - x), x, 3)
            @test nc(g(a + x^2, a - x^2), 2, 3) == (g === max ? 1 : -1)
        end
        held_trunc(y) = Symbolics.term(trunc, y)
        for c in (Symbolics.term(sqrt, 4), 2.0^60), g in (floor, ceil, held_trunc)

            @test_throws ArgumentError expand_series(g(c + x), x, 3)
            s = g === ceil ? -1 : 1
            @test nc(g(c + s * x^2), 0, 3) == (c isa Float64 ? c : 2)
        end
        @test nc(held_trunc(x), 0, 3) == 0
        @test nc(held_trunc(-2 - x^2), 0, 3) == -2
        @test_throws ArgumentError expand_series(held_trunc(-2 + x^2), x, 3)
        # held constants with exact integer values
        for (c, v) in (
                    (Symbolics.term(^, 4, 1 // 2), 2), (Symbolics.term(^, 8, 1 // 3), 2),
                    (Symbolics.term(sqrt, 2) * Symbolics.term(sqrt, 8), 4),
                ),
                g in (floor, ceil, held_trunc)

            s = g === ceil ? -1 : 1
            @test_throws ArgumentError expand_series(g(Num(c) + x), x, 3)
            @test_throws ArgumentError expand_series(g(Num(c) - s * x^2), x, 3)
            @test nc(g(Num(c) + s * x^2), 0, 3) == v
        end
        @test string(expand_series(held_trunc(1.5 + x), x, 3)) == "1.0 + O(x^3)"
        @test string(expand_series(held_trunc(Num(Symbolics.term(sqrt, 2)) + x), x, 3)) ==
            "floor(sqrt(2)) + O(x^3)"
        @test nc(abs(1.5 + x), 1, 3) === 1
        # rational expressions of held roots: (sqrt(2)*sqrt(8) + 1)/5 == 1
        c = (Num(Symbolics.term(sqrt, 2) * Symbolics.term(sqrt, 8)) + 1) / 5
        @test_throws "not smooth" expand_series(floor(c + x), x, 3)
        @test nc(floor(c + x^2), 0, 3) == 1
        @test_throws "not smooth" expand_series(floor(c - x^2), x, 3)
    end

    @testset "principal fractional powers" begin
        for f in (
                sqrt(x^2), sqrt(x^2 + x^3), (x^2 + x^3)^(3 // 2), (x^2 + x^3)^(-1 // 2),
                sqrt(x^2 * (1 + cbrt(x))), (x^2 + x^4)^(1 // 6),
                (x^2 + x^4)^(1 // 4), sqrt(cbrt(x)^2),
            )
            @test_throws ArgumentError expand_series(f, x, 4)
        end
        @test_throws ArgumentError expand_series(sqrt(x^2), x, 0)
        @test_throws ArgumentError expand_series(x * sqrt(x^2 + x^3), x, 1)
        @test expand_series(sqrt(x^4), x, 3).coeffs == Dict(2 // 1 => 1)
        @test expand_series(sqrt(x), x, 2).coeffs == Dict(1 // 2 => 1)
        @test expand_series(sqrt(x^3), x, 2).coeffs == Dict(3 // 2 => 1)
        @test expand_series((x^4 + x^6)^(1 // 6), x, 1).coeffs == Dict(2 // 3 => 1)
        @test expand_series((x^4 + x^5)^(-1 // 2), x, 0).coeffs ==
            Dict(-2 // 1 => 1, -1 // 1 => -1 // 2)
        @test expand_series(sqrt(x^2 + x^(5 // 2)), x, 3).coeffs ==
            Dict(1 // 1 => 1, 3 // 2 => 1 // 2, 2 // 1 => -1 // 8, 5 // 2 => 1 // 16)
        @test expand_series(sqrt(x^2 + x^(101 // 2)), x, 3).coeffs == Dict(1 // 1 => 1)
        r = sqrt(x^typemax(Int))
        for f in (r, (1 + x) * r, r / (1 + x))
            @test isempty(expand_series(f, x, 1))
        end
    end

    @testset "real domains at a truncated factor" begin
        @test_throws ArgumentError expand_series(x * sqrt(-1 + x), x, 1)
        @test isempty(expand_series(x * sqrt(1 + x), x, 1))

        r = Symbolics.term(sqrt, 2)
        @test_throws ArgumentError expand_series(log(1 - r + x), x, 2)
        @test isequal(nc(log(r - 1 + x), 1, 2), value(1 / (r - 1)))
        n = big(10)^40
        nearby_root = Symbolics.term(sqrt, n^2 + 1)
        @test_throws ArgumentError expand_series(log(n - nearby_root + x), x, 2)
    end

    @testset "real domains beyond the initial valuation cutoff" begin
        for r in (1 - cos(x^128), x^88 - sin(x^88))
            @test isempty(expand_series(sqrt(r), x, 1))
            @test_throws ArgumentError expand_series(sqrt(-r), x, 1)
            @test_throws ArgumentError expand_series(x * sqrt(-r), x, 2)
        end
        r = sin(x^200) - x^200
        @test_throws ArgumentError expand_series(sqrt(r), x, 1)

        r = 1 - cos(x^256)
        nested = sqrt(sqrt(r))
        c = Symbolics.term(sqrt, Symbolics.term(sqrt, 1 // 2))
        @test isequal(expand_series(nested, x, 129).coeffs, Dict(128 // 1 => value(c)))
        @test isequal(
            expand_series(1 / nested, x, -127).coeffs, Dict(
                -128 // 1 =>
                    value(1 / c)
            )
        )
        @test_throws ArgumentError expand_series(1 / sqrt(r), x, -255)
    end

    @testset "leading exponents beyond a nested root's search cap" begin
        f = sin(x^88) - x^88 + 2x^264
        @test let s = expand_series(sqrt(sqrt(f)), x, 65)
            isempty(s) && s.order == 65
        end
        c = value(Symbolics.term(sqrt, Symbolics.term(sqrt, 11 // 6)))
        @test isequal(expand_series(sqrt(sqrt(f)), x, 67).coeffs, Dict(66 // 1 => c))

        c = value(-Symbolics.term(^, 11 // 6, 1 // 3))
        @test isequal(expand_series(cbrt(-f), x, 89).coeffs, Dict(88 // 1 => c))

        c = value(1 / Symbolics.term(sqrt, 11 // 6))
        for g in (1 / sqrt(f), f^(-1 // 2))
            @test isequal(expand_series(g, x, -131).coeffs, Dict(-132 // 1 => c))
        end
        for g in (1 / f, f^(-3 // 2), Symbolics.term(^, f, -1 // 2))
            @test_throws ArgumentError expand_series(g, x, 1)
        end
    end

    @testset "branch points of acos, asin and acosh" begin
        # SymPy: acosh(1 + x) = sqrt(2)*x^(1/2) - sqrt(2)*x^(3/2)/12
        @test string(expand_series(acosh(1 + x), x, 2)) ==
            "(2sqrt((1//2)))*x^(1//2) + ((-1//6)*sqrt((1//2)))*x^(3//2) + O(x^2)"
        # the x^(1//2) term lies below the cutoff even though x itself does not
        @test string(expand_series(acos(1 - x), x, 1)) == "(2sqrt((1//2)))*x^(1//2) + O(x)"
        @test string(expand_series(asin(-1 + x), x, 1)) ==
            "(-1//2)*π + (2sqrt((1//2)))*x^(1//2) + O(x)"
        @test string(expand_series(acosh(x^2), x, 1; x0 = 1)) ==
            "2*(x - 1)^(1//2) + O((x - 1))"
        # √2*|x| + ...: a kink at the point
        @test_throws ArgumentError expand_series(acosh(1 + x^2), x, 4)
        @test_throws ArgumentError expand_series(acos(-1 + x^2), x, 2)
        # the argument leaves the real domain on the right of the branch point
        for f in (asin(1 + x), acos(1 + x^2), acosh(1 - x), asin(-1 - x))
            @test_throws ArgumentError expand_series(f, x, 3)
        end
        # a variable part beyond the cutoff does not matter away from a branch point
        @test nc(exp(x^5), 0, 3) == 1 && isempty(_nseries(sin(x^5), x, 3).coeffs)
    end

    @testset "max and min with constant arguments" begin
        Psym, r2 = Num(Symbolics.pi), Num(Symbolics.term(sqrt, 2))
        @test string(expand_series(min(-x, Psym^(2 // 3)), x, 3)) == "-x + O(x^3)"
        @test string(expand_series(max(r2, x), x, 3)) == "sqrt(2) + O(x^3)"
        @test string(expand_series(max(x, -r2), x, 3)) == "x + O(x^3)"
        @test string(expand_series(min(x^2, cos(Psym)), x, 3)) == "-1 + O(x^3)"
        # the argument is -x, so cot has its pole
        @test string(expand_series(cot(min(-x, Psym^(2 // 3))), x, 2)) ==
            "-x^-1 + (1//3)*x + O(x^2)"
        # the argument of abs is exactly tan(π) = 0
        @test isempty(expand_series(abs(tan(max(Psym, -x))), x, 2; x0 = 1 // 2).coeffs)
        # free parameters stay symbolic
        @test occursin("ifelse", string(expand_series(max(a, x), x, 2)))
        # log2 and log10 have the sign of their argument minus 1
        @test Symbolics._certified_sign(log10(Num(1 // 2))) == -1
        @test Symbolics._certified_sign(log2(Num(3 // 2))) == 1
        @test string(expand_series(cbrt(max(x^3, log10(Num(1 // 2)))), x, 3)) == "x + O(x^3)"
    end

    @testset "constants that are not finite" begin
        Psym = Num(Symbolics.pi)
        @test_throws ArgumentError expand_series(csc(Psym) + x, x, 2)
        @test_throws ArgumentError expand_series(x / sin(Psym), x, 2)
        # symbolic arguments proven outside the real domain: r - 4 == 0 and r - 5 < 0
        r = Symbolics.term(sqrt, 2) * Symbolics.term(sqrt, 8)
        @test_throws ArgumentError expand_series(Symbolics.term(log, r - 4) + x, x, 2)
        @test_throws ArgumentError expand_series(Symbolics.term(/, 1, r - 4) + x, x, 2)
        @test_throws ArgumentError expand_series(Symbolics.term(sqrt, r - 5) + x, x, 2)
        r2 = Symbolics.term(sqrt, 2)
        @test_throws ArgumentError expand_series(acos(r2 + x), x, 3)
        @test_throws ArgumentError expand_series(Symbolics.term(acos, r2) + x, x, 2)
        @test_throws ArgumentError expand_series(asin(-r2 + x), x, 3)
        @test_throws ArgumentError expand_series(acosh(r2 / 2 + x), x, 3)
        @test_throws ArgumentError expand_series(atanh(r2 + x), x, 3)
        for f in (
                log2(1 - Num(r2)) + x, log10(1 - Num(r2)) + x,
                Symbolics.term(log2, r - 4) + x, log10(log(Num(1 // 2))),
                log1p(-Num(r2) + x), acoth(Num(r2) / 2 + x),
                Symbolics.term(asec, r2 / 2) + x, Symbolics.term(acsc, r2 / 2) + x,
                1 / csc(Psym) + x, 1 / tan(Psym / 2) + x, log(log1p(Num(-1 // 2)) + x),
            )
            @test_throws ArgumentError expand_series(f, x, 2)
        end
    end

    @testset "exponents that do not fit Rational{Int}" begin
        n = 2 * isqrt(typemax(Int)) + 1               # the sum a + b has a denominator beyond Int
        a, b = (n - 1) // n, (n - 3) // (n - 2)
        @test_throws ArgumentError expand_series((1 + x^a) * (1 + x^b), x, 2)
        s = _nseries(1 / (1 + x^a + x^b), x, 1)       # sums at or beyond the cutoff are dropped
        @test s.coeffs == Symbolics.SeriesDict(0 // 1 => 1, a => -1, b => -1)
    end

    @testset "integer powers keep the requested precision" begin
        s = _nseries((1 / x + 1)^3, x, 3)
        @test s.order == 3 // 1 && nc((1 / x + 1)^3, 0, 3) == 1 && nc((1 / x + 1)^3, -3, 3) == 1
        s = _nseries((x + x^2)^3, x, 5)
        @test s.order == 5 // 1 && maximum(keys(s.coeffs)) == 4 // 1
        @test nc((1 / sin(x))^2, 2, 3) == 1 // 15  # SymPy: x^-2 + 1/3 + x^2/15
        @test nc(sin(x)^2, 6, 7) == 2 // 45
        @test _nseries(x^6, x, 5).order == 5 // 1 && isempty(_nseries(x^6, x, 5))
        @test nc((1 + x)^1000, 9, 10) == binomial(big(1000), 9)
    end

    @testset "factors and numerators with poles keep the requested precision" begin
        s = _nseries((1 / x^2 + x) / (1 + x), x, 2)    # SymPy: x^-2 - 1/x + 1 + O(x^2)
        @test s.order == 2 // 1 && nc((1 / x^2 + x) / (1 + x), 0, 2) == 1
        s = _nseries(exp(x) * x^-2, x, 2)            # SymPy: x^-2 + 1/x + 1/2 + x/6 + O(x^2)
        @test s.order == 2 // 1 && nc(exp(x) * x^-2, 1, 2) == 1 // 6
        @test nc(sin(x) * x^-3, 0, 2) == -1 // 6
        @test _nseries(x^-2 * sqrt(sin(x)), x, 0).order == 0 // 1
        s = _nseries(x^5 * sqrt(sin(x)), x, 3)       # SymPy: O(x^3)
        @test s.order == 3 // 1 && isempty(s)
        @test _nseries((sin(x)^2 + cos(x)^2 - 1) / (1 + x), x, 3).order == 3 // 1
    end

    @testset "fractional power truncated below its leading term" begin
        for (f, o) in (
                (sqrt(sin(x)), 0 // 1), (sqrt(sin(x)), 1 // 2), (x^(1 // 3), 1 // 3), (
                    sin(x)^(-1 // 2), -1 // 1,
                ),
            )
            s = _nseries(f, x, o)
            @test s.order == o && isempty(s)
        end
        @test string(expand_series(sqrt(sin(x)) + 1, x, 0)) == "O(x^0)"
    end

    @testset "exact constant roots" begin
        @test !(nc(sqrt(big(10)^18 + 1 + x), 0, 2) isa Number)      # not a perfect square
        @test nc(sqrt(big(10)^18 + x), 0, 2) == 10^9
        @test nc(sqrt(1 // 4 + x), 0, 2) == 1 // 2 && nc(sqrt(1 // 4 + x), 1, 2) == 1
        @test nc((8 // 27 + x)^(1 // 3), 1, 2) == 3 // 4
        @test nc((big(10)^10 + x)^(-3), 1, 2) == -3 // big(10)^40     # beyond Int64
        @test Symbolics._pow_const(big(3)^90, 1 // 3) == big(3)^30
        @test_throws ArgumentError Symbolics._pow_const(-8, 1 // 3)  # principal root is complex
        m = Int64(10)^10                                         # Int64 also on 32-bit systems
        @test nc(sqrt(1 // m + m * x), 0, 2) == 1 // 100000 &&
            nc(sqrt(1 // m + m * x), 1, 2) == 500000000000000
        @test Symbolics._iroot(big(3)^700, 7) == big(3)^100 &&
            Symbolics._iroot(big(10)^1000 + 1, 2) === nothing
    end

    @testset "pole rewrites and real roots at a zero of the argument" begin
        # SymPy: cot = 1/x - x/3 - x^3/45, csc = 1/x + x/6 + 7x^3/360, coth/csch alternate
        for (f, c) in (
                (cot(x), (1, -1 // 3, -1 // 45)), (csc(x), (1, 1 // 6, 7 // 360)),
                (coth(x), (1, 1 // 3, -1 // 45)), (csch(x), (1, -1 // 6, 7 // 360)),
            )
            @test (nc(f, -1, 4), nc(f, 1, 4), nc(f, 3, 4)) == c
        end
        @test nc(cot(2x), -1, 2) == 1 // 2 && nc(cot(2x), 1, 2) == -2 // 3
        @test nc(csc(sin(x)), 1, 2) == 1 // 3
        @test nc(cot(x)^2, 0, 1) == -2 // 3
        @test string(nc(cot(1 + x), 0, 2)) == "cot(1)"         # unchanged at a nonzero point
        @test string(expand_series(cbrt(-x + x^2), x, 2)) ==
            "-x^(1//3) + (1//3)*x^(4//3) + O(x^2)"
        @test nc(cbrt(sin(x)), 7 // 3, 3) == -1 // 18
        @test nc(cbrt(1 / x), -1 // 3, 2) == 1
        @test nc(cbrt(-8 + x), 0, 2) == -2
        @test_throws ArgumentError expand_series(cot(1 / x), x, 2)
        # about π (SymPy): poles of 1/sin, csc and cot, and exact sin, tan, sec
        P = Symbolics.pi
        @test string(expand_series(sin(x), x, 4; x0 = P)) ==
            "-(x - π) + (1//6)*(x - π)^3 + O((x - π)^4)"
        @test string(expand_series(1 / sin(x), x, 2; x0 = P)) ==
            "-(x - π)^-1 + (-1//6)*(x - π) + O((x - π)^2)"
        @test string(expand_series(csc(x), x, 2; x0 = P)) ==
            string(expand_series(1 / sin(x), x, 2; x0 = P))
        @test string(expand_series(cot(x), x, 2; x0 = P)) ==
            "(x - π)^-1 + (-1//3)*(x - π) + O((x - π)^2)"
        @test string(expand_series(tan(x), x, 4; x0 = P)) ==
            "(x - π) + (1//3)*(x - π)^3 + O((x - π)^4)"
        @test string(expand_series(sec(x), x, 3; x0 = P)) ==
            "-1 + (-1//2)*(x - π)^2 + O((x - π)^3)"
        @test nc(cot(0.5x), -1, 2) == 2.0 && nc(cot(0.5x), 1, 2) ≈ -1 / 6
        # exact multiples of π/2: coefficients of (x - x0)^-1, 1, (x - x0) (SymPy)
        Psym = Num(P)                                          # `2P` and `P/2` stay exact
        for (f, x0, c) in (
                (1 / sin(x), 2Psym, (1, 0, 1 // 6)), (tan(x), Psym / 2, (-1, 0, 1 // 3)),
                (sec(x), Psym / 2, (-1, 0, -1 // 6)), (cot(x), 3Psym / 2, (0, 0, -1)),
                (tan(x), Psym / 3 + Psym / 6, (-1, 0, 1 // 3)),
                (tan(3x + Psym / 6), Psym / 9, (-1 // 3, 0, 1)),
            )
            s = expand_series(f, x, 2; x0)
            @test Tuple(value(_series_coeff_at(s, e)) for e in -1:1) == c
        end
        x0 = Float64(P) / 2
        s = expand_series(tan(x), x, 2; x0)
        @test _series_coeff_at(s, -1) == 0
        @test _series_coeff_at(s, 0) == tan(x0)
        @test expand_series(sin(x), x, 3; x0 = Psym / 2).coeffs ==
            Dict(0 // 1 => 1, 2 // 1 => -1 // 2)
    end

    @testset "Float inputs (SymPy / Mathematica values)" begin
        isf(c) = value(c) isa Float64
        @test nc(exp(0.1x), 1, 3) ≈ 0.1 && nc(exp(0.1x), 2, 3) ≈ 0.005 &&
            isf(nc(exp(0.1x), 2, 3))
        @test nc(sin(x) + 0.5x, 1, 4) == 1.5 && nc(sin(x) + 0.5x, 3, 4) == -1 // 6
        @test nc(sqrt(2.0 + x), 0, 2) ≈ sqrt(2.0) &&
            nc(sqrt(2.0 + x), 1, 2) ≈ 0.3535533905932738
        @test nc(log(1.5 + x), 0, 2) ≈ log(1.5) && nc(1 / (2.0 + x), 2, 3) == 0.125
        @test nc(sin(0.5 + x), 2, 3) ≈ -0.2397127693021015
        @test nc(log(cos(0.5x)), 4, 5) ≈ -0.005208333333333334
        @test nc(cos(0.5x) / sin(0.5x), -1, 2) == 2.0 && nc(cos(0.5x) / sin(0.5x), 1, 2) ≈ -1 / 6
        @test nc(1 / (2.0 + sqrt(x)), 1 // 2, 2) == -0.25
        @test nc(1 + 0.5 / x, -1, 3) == 0.5
        @test nc((1 + x)^0.5, 2, 3) == -0.125                  # float exponent, rationalized
        @test nc(x^1.5, 3 // 2, 3) == 1 && nc(x^0.1, 1 // 10, 1) == 1 &&
            nc(sqrt(x)^3.0, 3 // 2, 3) == 1
        @test nc((-2.0 + x)^3.0, 1, 2) == 12
        @test string(expand_series(exp(x), x, 2; x0 = 0.5)) ==
            "1.6487212707001282 + 1.6487212707001282*(x - 0.5) + O((x - 0.5)^2)"
        for (f, o) in (
                (exp(0.1x), 30), (0.5a * exp(x), 25), (exp(0.5a * x), 24), (
                    x / sin(0.5x), 24,
                ),
            )
            s = _nseries(f, x, o)                              # no BigFloat promotion
            @test !any(
                c -> occursin("BigFloat", string(typeof(value(c)))) ||
                    occursin(r"\d{25,}", string(c)),
                values(s.coeffs)
            )
        end
        @test nc(Float32(0.5) * x + 1, 1, 2) === 0.5 && nc(big"0.5" * x, 1, 2) === 0.5
    end

    @testset "printing: variable, expansion point, fractional exponents" begin
        @variables t
        @test string(expand_series(sin(t), t, 4)) == "t + (-1//6)*t^3 + O(t^4)"
        @test string(expand_series(1 / x, x, 3; x0 = 2)) ==
            "1//2 + (-1//4)*(x - 2) + (1//8)*(x - 2)^2 + O((x - 2)^3)"
        @test string(expand_series(exp(x), x, 2; x0 = -1)) ==
            "exp(-1) + (exp(-1))*(x + 1) + O((x + 1)^2)"
        @test string(expand_series(1 / (1 + sqrt(x)), x, 2)) ==
            "1 - x^(1//2) + x - x^(3//2) + O(x^2)"
        @test string(expand_series(exp(x) / x, x, 2)) == "x^-1 + 1 + (1//2)*x + O(x^2)"
        @test string(expand_series(sin(x), x, 0)) == "O(x^0)"
        @test string(expand_series(t, t, 2) + expand_series(t, t, 2)) == "2*t + O(t^2)"
        @test_throws ArgumentError expand_series(x, x, 2) + expand_series(x, x, 2; x0 = 1)
        u1, u2 = Symbolics.variable(:u; T = Real), Symbolics.variable(:u; T = Int)
        for op in (+, *)
            @test_throws ArgumentError op(expand_series(u1, u1, 2), expand_series(u2, u2, 2))
            s = op(expand_series(x, x, 2; x0 = 1), expand_series(x, x, 2; x0 = 1.0))
            @test (_series_coeff_at(s, 0), _series_coeff_at(s, 1)) ==
                (op === (+) ? (2, 2) : (1, 2))
        end
        @test string(Symbolics._series_scale(2, expand_series(sin(t), t, 2))) ==
            "2*t + O(t^2)"
    end
end

@testset "held exact powers, symbolic root signs and constant poles" begin
    p = Num(π)
    # exact arithmetic on held constants does not wrap at machine width
    c = Symbolics.term(^, 10, 20)
    @test nc(c + x, 0, 2) == big(10)^20
    @test nc(x / c, 1, 2) == 1 // big(10)^20
    @test nc(Symbolics.term(^, 2, Sys.WORD_SIZE) + x, 0, 2) == big(2)^Sys.WORD_SIZE
    # exact powers that are not folded stay exact
    @test isequal(nc(log((2 + x)^(1 // 3)), 0, 2), value(log(Symbolics.term(^, 2, 1 // 3))))
    @test nc(log((2 + x)^(1 // 3)), 1, 2) == 1 // 6
    big_power = Symbolics.term(^, 2, 2^20 + 1)
    @test isequal(nc(big_power + x, 0, 2), value(big_power))
    @test isequal(nc(Symbolics.term(^, 4, 1 // 2) + x, 0, 2), value(Symbolics.term(^, 4, 1 // 2)))
    # a held perfect root is still exact in sign and zero checks: 4^(1//2) - 2 == 0
    s = expand_series(1 / (Symbolics.term(^, 4, 1 // 2) - 2 + x), x, 2)
    @test s.coeffs == Dict(-1 // 1 => 1) && s.order == 2
    s = expand_series(1 / (Symbolics.term(^, 4, 1 // 2) + Symbolics.term(^, 8, 1 // 3) - 4 + x), x, 2)
    @test s.coeffs == Dict(-1 // 1 => 1)
    @test Symbolics._certified_sign(Symbolics.term(sqrt, Symbolics.term(^, 4, 1 // 2)) - Symbolics.term(sqrt, 2)) == 0
    # high derivatives at an exact center are evaluated in BigInt, not wrapping Int
    @test length(expand_series(acos(Num(1 // 2) + x), x, 8).coeffs) == 8
    r = Symbolics.term(^, -4, 1 // 2)
    @test_throws ArgumentError expand_series(r + x, x, 2)
    @test_throws ArgumentError expand_series(r * x, x, 1)
    @test_throws ArgumentError expand_series(Symbolics.term(^, 0, -1 // 2) + x, x, 2)
    # a symbolic leading coefficient can be positive, so |a x| is a kink
    @test_throws ArgumentError expand_series(sqrt(a^2 * x^2), x, 3)
    @test_throws ArgumentError expand_series(Symbolics.term(^, a^2 * x^2, -1 // 2), x, 3)
    @test isequal(nc(sqrt(a^2 * x^4), 2, 3), value(sqrt(a^2)))
    @test nc(sqrt(x^2 + x^(5 // 2)), 3 // 2, 3) == 1 // 2
    # a constant pole or a zero denominator is rejected at any cutoff
    @test_throws ArgumentError expand_series(x * csc(p), x, 1)
    @test_throws ArgumentError expand_series(x / sin(p), x, 1)
    @test nc(csc(p / 2) * x, 1, 2) == 1
    @test value(_series_coeff_at(expand_series(csc(x), x, 1; x0 = p), -1)) == -1
end

@testset "constants proven zero are zero everywhere" begin
    p = Num(π)
    # a comparison whose difference is identically zero has the same value on both sides
    @test nc(ifelse(log(Num(1)) * x == 0, x, x^2), 1, 3) == 1
    @test nc(ifelse(log(Num(1)) * a * x == 0, x, x^2), 1, 3) == 1
    # a difference that is not identically zero still makes a jump at the center
    @test_throws ArgumentError expand_series(ifelse(log(Num(1)) * a * x + x^3 == 0, 1, x^2), x, 3)
    # a branch point that only follows from exact arithmetic, here sqrt(2)*sqrt(8)/4 == 1
    c = Symbolics.term(sqrt, 2) * Symbolics.term(sqrt, 8) / 4
    @test isequal(nc(acos(c - x), 1 // 2, 1), nc(acos(1 - x), 1 // 2, 1))
    # exact zeros of sinpi and cospi: residue 1/π, no constant term, linear coefficient π/6
    s = expand_series(1 / sinpi(x), x, 3)
    @test string(s) == "(1 / π)*x^-1 + ((1//6)*π)*x + O(x^3)"
    @test nc(cospi(x), 0, 2) == 1
    # rational values of sin and cos at multiples of π/6 (Niven): cos(2π/3) + 1//2 == 0
    z = cos(2p / 3) + 1 // 2
    @test expand_series(1 / (z + x), x, 2).coeffs == Dict(-1 // 1 => 1)
    @test expand_series(x / (z + x), x, 2).coeffs == Dict(0 // 1 => 1)
    @test Symbolics._fold_exact_numeric(value(sin(p / 6))) == 1 // 2
    @test Symbolics._fold_exact_numeric(value(tan(3p / 4))) == -1
    @test Symbolics._fold_exact_numeric(value(sin(p / 3))) isa Symbolics.SymbolicT
    @test Symbolics._fold_exact_numeric(value(tan(p / 6))) isa Symbolics.SymbolicT
    # sec(π/3) == 2 and csc(5π/6) == 2
    @test expand_series(1 / (sec(p / 3) - 2 + x), x, 2).coeffs == Dict(-1 // 1 => 1)
    @test expand_series(1 / (csc(5p / 6) - 2 + x), x, 2).coeffs == Dict(-1 // 1 => 1)
    @test_throws ArgumentError expand_series(x / (sec(p / 3) - 2), x, 2)
    @test_throws ArgumentError expand_series(log(sec(p / 3) - 3 + x), x, 2)
    # the sign of log of an exact number
    @test Symbolics._certified_sign(log(Num(1 // 2))) == -1
    @test_throws ArgumentError expand_series(log(log(Num(1)) + x), x, 2)
end

@testset "float coefficients do not overflow before 1/k! is applied" begin
    # (100x)^k overflows near k = 154, while 100^k/k! stays finite
    s = expand_series(exp(100.0x), x, 161)
    for k in (155, 160)
        @test isapprox(s.coeffs[k // 1], Float64(big(100)^k // factorial(big(k))); rtol = 200eps())
    end
    for (f, k) in ((sin, 159), (cos, 160), (cosh, 160), (expm1, 160))
        exact = Float64(big(100)^k // factorial(big(k)))
        @test isapprox(abs(expand_series(f(100.0x), x, 161).coeffs[k // 1]), exact; rtol = 200eps())
    end
    @test isapprox(
        expand_series(log(1 + 100.0x), x, 156).coeffs[155 // 1],
        Float64(big(100)^155 // 155); rtol = 200eps()
    )
    # a float center: the Taylor coefficients cosh(0.5)/k! are floats
    exact = Float64(cosh(big(0.5)) * big(100)^160 / factorial(big(160)))
    @test isapprox(expand_series(cosh(0.5 + 100.0x), x, 161).coeffs[160 // 1], exact; rtol = 200eps())
    # cosh(0.5)/180! underflows Float64, but its product with 100^180 does not
    exact = Float64(cosh(big(0.5)) * big(100)^180 / factorial(big(180)))
    for f in (cosh(0.5 + 100.0x), cosh(0.5 + 100x))
        c = expand_series(f, x, 181).coeffs[180 // 1]
        @test c isa Float64 && isapprox(c, exact; rtol = 200eps())
    end
    @test expand_series(cosh(0.5 + a * x), x, 3).coeffs[0 // 1] === cosh(0.5)
end

@testset "a float makes only the coefficients it reaches inexact" begin
    # the float 0.5x^6 first contributes at degree 7, so degree 4 cancels exactly
    g = cos(x + 0.5x^6) + cos(2x) - 2 + (5 // 2) * x^2 - (17 // 24) * x^4
    sg = expand_series(g, x, 8)
    @test !haskey(sg.coeffs, 4 // 1)
    @test sg.coeffs[6 // 1] === -13 // 144
    @test sg.coeffs[7 // 1] === -0.5
    s = expand_series(1 / g, x, 0)
    @test minimum(keys(s.coeffs)) == -6
    @test s.coeffs[-6 // 1] === -144 // 13
    @test expand_series(exp(x + 0.5x^4), x, 5).coeffs[3 // 1] === 1 // 6
    @test nc(exp(x + 0.5x^6), 4, 7) === 1 // 24 && nc(exp(x + 0.5x^6), 6, 7) isa Float64
    @test nc(log(1 + x + 0.5x^6), 4, 7) === -1 // 4 && nc(log(1 + x + 0.5x^6), 6, 7) isa Float64
    @test nc(sqrt(1 + x + 0.5x^6), 4, 7) === -5 // 128 && nc(sqrt(1 + x + 0.5x^6), 6, 7) isa Float64
    @test nc(tanh(x + 0.5x^6), 5, 7) === 2 // 15 && nc(tanh(x + 0.5x^6), 6, 7) === 0.5
end

@testset "a cutoff below 0 gives an empty series" begin
    # `sqrt(x)` has valuation 1//2: without the clamp, `ceil(-1 / (1//2)) = -2` terms
    for f in (atan(sqrt(x)), cot(sqrt(x)), asin(sqrt(x)), cosh(0.5 + sqrt(x)))
        @test isempty(expand_series(f, x, -1))
    end
end

@testset "derivatives and integrals agree with taylor_coeff" begin
    @variables ϵ
    D = Differential(x)
    @test expand_series(D(sin(x)), x, 4).coeffs == expand_series(cos(x), x, 4).coeffs
    @test isequal(
        expand_series(D(sin(x)), x, 4; x0 = 1).coeffs,
        expand_series(cos(x), x, 4; x0 = 1).coeffs
    )
    @test nc(D(x^2) + x, 1, 3) == 3
    @test expand_series(Differential(a)(a * sin(x)), x, 4).coeffs ==
        expand_series(sin(x), x, 4).coeffs
    @test expand_series(D(exp(x) / x), x, 3).coeffs ==
        Dict(-2 // 1 => -1, 0 // 1 => 1 // 2, 1 // 1 => 1 // 3, 2 // 1 => 1 // 8)
    # `x` stays bound inside the integral; taylor_coeff writes `(1//2)*I(2x)` as `I(2x) / 2`
    I = Integral(x in (0, 2a))
    c = _series_coeff_at(expand_series(I(ϵ^2 * x + 1), ϵ, 3), 2 // 1)
    @test isequal(2 * Num(c), 2 * taylor_coeff(I(ϵ^2 * x + 1), ϵ, 2))
end

# a coefficient in Float64, also when it holds a call such as `trigamma(1)`
function fval(c)
    u = value(c)
    Symbolics.SymbolicUtils.isconst(u) && (u = Symbolics.unwrap_const(u))
    u isa Number && return Float64(u)
    op = Symbolics.operation(u)
    # integer arguments outside arithmetic stay `Int`, as the order in `polygamma(2, 1)`
    keep(v) = v isa Integer && !(op in (+, -, *, /, ^))
    args = map(Symbolics.arguments(u)) do t
        v = value(t)
        Symbolics.SymbolicUtils.isconst(v) && (v = Symbolics.unwrap_const(v))
        keep(v) ? Int(v) : fval(v)
    end
    return Float64(op(args...))
end

@testset "hypot, clamp and signbit" begin
    @test fval(nc(hypot(x^2, x^2), 2, 3)) ≈ sqrt(2)
    s = expand_series(hypot(1 + x, 2 + x), x, 2)
    @test fval(s.coeffs[0 // 1]) ≈ sqrt(5) && fval(s.coeffs[1 // 1]) ≈ 3 / sqrt(5)
    s = expand_series(hypot(1.0e200 + x, 1.0e200), x, 2)
    @test s.coeffs[0 // 1] ≈ sqrt(2) * 1.0e200 && s.coeffs[1 // 1] ≈ 1 / sqrt(2)
    for f in (
            hypot(x, x), hypot(x, 0), 1 / hypot(x, 0), hypot(1 / (-x + x^2), x^(1 // 3)),
            clamp(x, 0, 1), signbit(x), signbit(-x^2),
        )
        @test_throws ArgumentError expand_series(f, x, 3)
    end
    @test expand_series(clamp(1 // 2 + x, 0, 1), x, 3).coeffs == Dict(0 // 1 => 1 // 2, 1 // 1 => 1)
    @test isempty(expand_series(signbit(x^2), x, 3))
    @test expand_series(signbit(-1 + x), x, 3).coeffs == Dict(0 // 1 => 1)
    @test expand_series(signbit(-Num(π) + x), x, 3).coeffs == Dict(0 // 1 => 1)
end

@testset "exact values at 0 and certified signs give poles" begin
    SF = Symbolics.SpecialFunctions
    lead(f) = minimum(keys(expand_series(f, x, 1).coeffs))
    s2 = Num(Symbolics.term(sqrt, 2))
    for f in (
            1 / (exp2(x) - 1), 1 / (exp10(x) - 1), 1 / (exp2(1 + x) - 2), 1 / sind(x),
            1 / tand(x), 1 / SF.erf(x), 1 / (SF.erfc(x) - 1),
            1 / (abs(Num(π) + x) - Num(π)), 1 / (abs(s2 + x) - s2),
            1 / (sign(Num(π) + x) - 1 + x),
        )
        @test lead(f) == -1
    end
    @test lead(1 / (cosd(x) - 1)) == -2
    @test nc(exp2(-1 + x), 0, 2) == 1 // 2
    # 100^160 / 160! times log(2)^160, without overflow in (100x)^160
    c = expand_series(exp2(100.0x), x, 161).coeffs[160 // 1]
    @test c isa Float64 && isapprox(
        c, Float64((100log(big(2)))^160 / factorial(big(160)));
        rtol = 200eps()
    )
    s = expand_series(abs(-Num(π) + x), x, 2)
    @test fval(s.coeffs[0 // 1]) ≈ π && s.coeffs[1 // 1] == -1
end

@testset "a nonzero expansion point keeps held constants" begin
    @test isequal(
        expand_series(sin(x), x, 3; x0 = Symbolics.unwrap(a)).coeffs,
        expand_series(sin(x), x, 3; x0 = a).coeffs
    )
    @test expand_series(Symbolics.term(^, 10, 20) + x, x, 2; x0 = 1).coeffs[0 // 1] ==
        big(10)^20 + 1
    @test expand_series(Symbolics.term(^, 2, 64) + x, x, 2; x0 = 1).coeffs[0 // 1] ==
        big(2)^64 + 1
    @test_throws ArgumentError expand_series(Symbolics.term(^, -4, 1 // 2) + x, x, 2; x0 = 1)
    c = expand_series((2 + x)^(1 // 3), x, 2).coeffs[0 // 1]
    @test expand_series(Num(c) + x, x, 2; x0 = 1).coeffs[0 // 1] isa Symbolics.SymbolicT
    for x0 in (im, NaN)
        @test_throws ArgumentError expand_series(1, x, 3; x0)
    end
end

@testset "SpecialFunctions at exact centers" begin
    SF = Symbolics.SpecialFunctions
    for f in (
            SF.gamma(1 + x), SF.loggamma(1 + x), SF.digamma(1 + x), SF.trigamma(1 + x),
            SF.besseli(0, 1 + x), SF.besseli(0, 1.0 + x), SF.besselk(0, 1 + x),
        )
        s = expand_series(f, x, 3)
        tc = Symbolics.taylor_coeff(f, x, 0:2; rationalize = false)
        @test all(
            isapprox(fval(get(s.coeffs, k // 1, 0)), fval(tc[k + 1]); rtol = 1.0e-12)
                for k in 0:2
        )
    end
    @test_throws ArgumentError expand_series(SF.gamma(x), x, 3)
    @test_throws ArgumentError expand_series(SF.loggamma(x), x, 3)
    # finite in BigFloat, although `cosh(1000.0)` is `Inf`
    s = expand_series(cosh(1000 + x), x, 2)
    @test string(s) == "cosh(1000) + (sinh(1000))*x + O(x^2)"
end

@testset "constants: irrationals, complex numbers, float factors" begin
    @test isequal(expand_series(π, x, 3).coeffs[0 // 1], Symbolics.unwrap(Num(π)))
    @test_throws ArgumentError expand_series(1 + 0im, x, 3)
    # no BigFloat digits from `deg2rad(1.0)` times `1 // k!`
    for f in (sind(x), cosd(x), tand(x))
        cs = values(expand_series(f, x, 4).coeffs)
        @test !any(c -> occursin(r"\d{25}", string(c)), cs)
    end
end

@testset "integrals with x in a limit or as their own variable" begin
    @variables t e
    I = Integral(t in (0, e))
    # `e` is put into the limits, so no coefficient holds `e`
    @test expand_series(I(t^2), e, 5).coeffs == Dict(3 // 1 => 1 // 3)
    @test expand_series(I(e * t), e, 5).coeffs == Dict(3 // 1 => 1 // 2)
    @test expand_series(Integral(t in (e, 2e))(t), e, 4).coeffs == Dict(2 // 1 => 3 // 2)
    @test expand_series(1 / I(t^2), e, 0).coeffs == Dict(-3 // 1 => 3)
    s = expand_series(I(t^2), e, 5; x0 = 1)
    @test s.coeffs[1 // 1] == 1 && s.coeffs[2 // 1] == 1 && s.coeffs[3 // 1] == 1 // 3
    @test isequal(s.coeffs[0 // 1], value(Integral(t in (0, 1))(t^2)))
    # exact values are not rounded
    @test expand_series(I(exp(t)), e, 4).coeffs == Dict(1 // 1 => 1, 2 // 1 => 1 // 2, 3 // 1 => 1 // 6)
    s = expand_series(I(log(Num(2)) + t), e, 4)
    @test isequal(s.coeffs[1 // 1], value(log(Num(2)))) && s.coeffs[2 // 1] == 1 // 2
    # `t` is bound by the integral, so it is a constant in `t`
    g = Integral(t in (0, 1))(t)
    h = expand_series(g, t, 3)
    @test collect(keys(h.coeffs)) == [0 // 1] && isequal(h.coeffs[0 // 1], value(g))
    # a fixed-limit integral of a number is evaluated, and unchanged limits keep their hash
    J = Integral(t in (0, 1))
    for c in (0, 1)
        @test expand_series(J(t + e), e, 2; x0 = c).coeffs[1 // 1] === 1
    end
    q = J(t + e) - J(t) - e + e^2
    @test expand_series(q, e, 3).coeffs == Dict(2 // 1 => 1)
    @test expand_series(1 / q, e, 0).coeffs == Dict(-2 // 1 => 1)
end

@testset "clamp at equal bounds, Bool centers and sums without Core.Box" begin
    @test expand_series(clamp(1 + x, 1.0, 1), x, 3).coeffs[0 // 1] === 1.0
    @test expand_series(clamp(1 + x, 1, 1.0), x, 3).coeffs[0 // 1] === 1.0
    @test_throws ArgumentError expand_series(clamp(sqrt(-1 + x), 1, 1), x, 3)
    # the operand is checked on the real domain, without a series of `abs` or `sign`
    for f in (abs, sign)
        @test expand_series(clamp(f(x), 1, 1), x, 3).coeffs == Dict(0 // 1 => 1)
    end
    @test_throws ArgumentError expand_series(clamp(abs(sqrt(-1 + x)), 1, 1), x, 3)
    # a discarded `signbit` jump, with its argument still checked
    @test expand_series(clamp(Symbolics.term(signbit, x), 1, 1), x, 3).coeffs == Dict(0 // 1 => 1)
    @test_throws ArgumentError expand_series(clamp(Symbolics.term(signbit, sqrt(-1 + x)), 1, 1), x, 3)
    @test_throws ArgumentError expand_series(sin(x), x, 2; x0 = true)
    args = Symbolics.arguments(value(x + x^2))
    T = Tuple{typeof(args), Symbolics.SymbolicT, Rational{Int}}
    @test !occursin("Core.Box", string(only(code_typed(Symbolics._nseries_sum, T))[1]))
end

@testset "float factors in symbolic coefficients are composed exactly" begin
    # `100.0a` is expanded as `100a` and rounded at the end, so `(100.0a)^160` does not overflow
    ref(k) = Float64(big(100)^k / factorial(big(k)))
    for (f, g, k) in (
            (exp(100.0a * x), exp(100.0x), 160), (exp2(100.0a * x), exp2(100.0x), 160),
            (cosh(100.0a * x), cosh(100.0x), 160), (hypot(0.01, a * x), hypot(0.01, x), 156),
        )
        c = expand_series(f, x, k + 1).coeffs[k // 1]
        c1 = Symbolics.value(substitute(Num(c), a => 1; fold = Val(true)))
        @test isfinite(c1) && isapprox(c1, expand_series(g, x, k + 1).coeffs[k // 1]; rtol = 1.0e-12)
    end
    @test isapprox(Symbolics.value(substitute(Num(expand_series(exp(100.0a * x), x, 161).coeffs[160 // 1]), a => 1)), ref(160); rtol = 1.0e-12)
    # a wide sum with float factors, `0.5q₁ + … + 0.5q₃₀`, is exactified term by term
    qs = Symbolics.variables(:q, 1:30)
    c = expand_series(exp(0.5 * sum(qs) * x), x, 7).coeffs[6 // 1]
    @test isapprox(Symbolics.value(substitute(Num(c), Dict(qs .=> 1); fold = Val(true))), 15^6 / 720; rtol = 1.0e-12)
    # a symbolic center with a float increment
    c = expand_series(cosh(1 + 100.0x), x, 161).coeffs[160 // 1]
    @test isapprox(fval(c), Float64(cosh(big(1)) * big(100)^160 / factorial(big(160))); rtol = 1.0e-12)
    @test isapprox(
        fval(expand_series(cosh(1 + 100.0x), x, 181).coeffs[180 // 1]),
        Float64(cosh(big(1)) * big(100)^180 / factorial(big(180))); rtol = 1.0e-12
    )
end

@testset "arithmetic held by Symbolics.term" begin
    cases = (
        (Symbolics.term(/, 1, x), 1 / x, 0), (Symbolics.term(+, 1, 1 / x), 1 + 1 / x, 0),
        (Symbolics.term(*, 1 / x, x + x^2), 1 + x, 2), (Symbolics.term(-, x, 1 / x), x - 1 / x, 1),
        (Symbolics.term(^, x, -1), 1 / x, 1),
    )
    for (held, canonical, n) in cases
        @test expand_series(held, x, n).coeffs == expand_series(canonical, x, n).coeffs
    end
    @test expand_series(Symbolics.term(/, 1, x), x, 0).coeffs == Dict(-1 // 1 => 1)
    # terms of one exponent are added once, and cancel exactly
    @test isempty(expand_series(Symbolics.term(+, sin(x), -x, x^3 / 6, a * x^2, -a * x^2), x, 5))
end

@testset "exp2 and exp10 keep the terms a float does not reach exact" begin
    l2 = Symbolics.term(log, 2)
    for f in (exp2, exp10)
        s4, s5 = expand_series(f(x + 0.5x^4), x, 4), expand_series(f(x + 0.5x^4), x, 5)
        @test !any(c -> c isa Float64, values(s4.coeffs))
        @test all(isequal(s4.coeffs[k], s5.coeffs[k]) for k in keys(s4.coeffs))
    end
    lg = log(2)
    s = expand_series(1 / (exp2(x + 0.5x^2) - 1 - l2 * x), x, 0)
    @test minimum(keys(s.coeffs)) == -2 && fval(s.coeffs[-2 // 1]) ≈ 1 / (lg^2 / 2 + lg / 2)
    s = expand_series(1 / (exp2(x + 0.5x^3) - 1 - l2 * x), x, 0)
    @test minimum(keys(s.coeffs)) == -2 && fval(s.coeffs[-2 // 1]) ≈ 2 / lg^2
    c = expand_series(exp10(100.0x), x, 161).coeffs[160 // 1]
    exact = Float64((100log(big(10)))^160 / factorial(big(160)))
    @test c isa Float64 && isapprox(c, exact; rtol = 200eps())
    # `log(b)` stays exact next to the float in `0.5a`, so the linear term cancels
    for (f, b) in ((exp2, 2), (exp10, 10))
        h = 0.5a * x
        d = f(h) - 1 - Symbolics.term(log, b) * h
        @test !haskey(expand_series(d, x, 3).coeffs, 1 // 1)
        s = expand_series(1 / d, x, 0)
        @test minimum(keys(s.coeffs)) == -2
        c2 = Symbolics.value(substitute(Num(s.coeffs[-2 // 1]), a => 1; fold = Val(true)))
        @test isapprox(c2, 8 / log(big(b))^2; rtol = 1.0e-12)
        # at a float center `log(b)` stays exact, so a held linear term still cancels
        d = f(1.0 + x) - b - b * Symbolics.term(log, b) * x
        @test minimum(keys(expand_series(1 / d, x, 0).coeffs)) == -2
    end
    # `2^1000.0` scales the exact composition before rounding, so degree 200 does not underflow
    c = expand_series(exp2(1000.0 + x), x, 201).coeffs[200 // 1]
    ref = Float64(big(2)^1000 * log(big(2))^200 / factorial(big(200)))
    @test isapprox(Symbolics.value(substitute(Num(c), Dict(); fold = Val(true))), ref; rtol = 200eps())
end

@testset "hypot with a float constant is scaled in exact arithmetic" begin
    s = expand_series(hypot(0.01, x), x, 157)
    @test all(isfinite, values(s.coeffs))
    m = 78
    binom = prod(big(1) // 2 - j for j in 0:(m - 1)) / factorial(big(m))
    @test isapprox(s.coeffs[156 // 1], Float64(binom * big(0.01)^(1 - 2m)); rtol = 1.0e-12)
    @test isapprox(expand_series(hypot(1.0e200, x), x, 3).coeffs[2 // 1], 5.0e-201; rtol = 1.0e-12)
    # equal bounds of `clamp` give a constant, also at a kink of the inner `max`
    @test expand_series(clamp(1 + x, 1, 1), x, 3).coeffs == Dict(0 // 1 => 1)
end

@testset "nested roots are expanded once per level" begin
    nest(d) = foldl((f, _) -> sqrt(1 + sin(f)) - 1, 1:d; init = x)
    f8, f12 = nest(8), nest(12)
    @test expand_series(f12, x, 2).coeffs == Dict(1 // 1 => 1 // 4096)
    expand_series(f8, x, 2)
    a8, a12 = @allocated(expand_series(f8, x, 2)), @allocated(expand_series(f12, x, 2))
    # repeated expansion at each level made this ratio 16
    @test a12 < 3a8
    # a shared integral is shifted to `x0 = 1` once per node; revisiting it made 3 more
    # levels cost 8x the allocations
    @variables t
    shared(f, n) = foldl((p, _) -> Symbolics.term(+, p, p), 1:n; init = f)
    g8, g14 = shared(Integral(t in (0, x))(t^2), 8), shared(Integral(t in (0, x))(t^2), 14)
    @test expand_series(g14, x, 4; x0 = 1).coeffs[3 // 1] == 2^14 // 3
    expand_series(g8, x, 4; x0 = 1)
    b8, b14 = @allocated(expand_series(g8, x, 4; x0 = 1)), @allocated(expand_series(g14, x, 4; x0 = 1))
    @test b14 < 2b8
    # the operand of an equal-bound `clamp` is checked once per shared node
    sh(n) = shared(abs(1 + x), n)
    @test expand_series(clamp(sh(14), 1, 1), x, 3).coeffs == Dict(0 // 1 => 1)
    expand_series(clamp(sh(8), 1, 1), x, 3)
    c8, c14 = @allocated(expand_series(clamp(sh(8), 1, 1), x, 3)), @allocated(expand_series(clamp(sh(14), 1, 1), x, 3))
    @test c14 < 2c8
end

@testset "query-based traits and error messages" begin
    @test Symbolics._has_float(value(a * Symbolics.term(sin, 0.5)))
    @test Symbolics._has_float(value(0.5a)) && !Symbolics._has_float(value(2a))
    @test !Symbolics._has_float(value(a * Symbolics.term(sin, 1)))
    @test Symbolics._requires_positive_x(sqrt(x) + 1, x)
    @test !Symbolics._requires_positive_x(ifelse(x > 0, sqrt(x), 0), x)
    err = try
        expand_series(abs(x), x, 3)
    catch e
        e
    end
    msg = sprint(showerror, err)
    @test err isa ArgumentError && occursin("abs(x)", msg) && occursin("x = 0", msg)
    for (f, text) in (
            (() -> expand_series(sin(x), x + 1, 3), "got 1 + x"),
            (() -> expand_series(sin(x), x, 3; x0 = a * x), "point a*x depends on x"),
            (() -> expand_series(exp(1 / x), x, 3), "exp of an expression with a pole"),
        )
        err = try
            f()
        catch e
            e
        end
        @test err isa ArgumentError && occursin(text, sprint(showerror, err))
    end
end

@testset "generic derivative loop, wide sums and docstring examples" begin
    # registered function: coefficients through degree 3, and no `Core.Box` for the loop state
    @test expand_series(_cubic(x), x, 4).coeffs ==
        Dict(0 // 1 => 1, 1 // 1 => 2, 2 // 1 => 3, 3 // 1 => 4)
    # a derivative built from composed operators is expanded by composition
    s = expand_series(_chain(1 + x), x, 2)
    @test isapprox(fval(s.coeffs[1 // 1]), exp(sin(1.0)^2) / 2; rtol = 1.0e-12)
    T = Tuple{Symbolics.SymbolicT, Symbolics.SymbolicT, Int, Int}
    @test !occursin("Core.Box", string(only(code_typed(Symbolics._taylor_derivs, T))[1]))
    # a sum of n terms with distinct exponents: copying the partial sum per term made 4x the
    # terms cost about 10x the allocations
    wide(n) = sum(x^k for k in 1:n)
    w100, w400 = wide(100), wide(400)
    expand_series(w100, x, 101)
    a100, a400 = @allocated(expand_series(w100, x, 101)), @allocated(expand_series(w400, x, 401))
    @test a400 < 7a100
    # the outputs shown in the `expand_series` docstring
    binding = Base.Docs.Binding(Symbolics, :expand_series)
    doc = join(join(string.(d.text)) for d in values(Base.Docs.meta(Symbolics)[binding].docs))
    for m in eachmatch(r"julia> (expand_series\(.*?\))\s+#[^\n]*\n([^\n]+)", doc)
        @test string(eval(Meta.parse(m.captures[1]))) == strip(m.captures[2])
    end
    @test length(collect(eachmatch(r"julia> expand_series", doc))) == 3
end

@testset "high orders, no BigFloat digits, non-finite floats and input checks" begin
    # high derivatives of `tan` had `Int` coefficients that wrapped around from degree 25; `atan`
    # is expanded from the series of `atan' = 1/(1 + x^2)`, without repeated derivatives
    s = expand_series(tan(x), x, 41)
    p, ref = BigInt[0, 1], Rational{BigInt}[]    # tan^(k) = p_k(tan), p_{k+1} = p_k' * (1 + t^2)
    for k in 1:40
        d = [p[i] * (i - 1) for i in 2:length(p)]
        p = [get(d, i, 0) + get(d, i - 2, 0) for i in 1:(length(d) + 2)]
        push!(ref, p[1] // factorial(big(k)))
    end
    @test all(get(s.coeffs, k // 1, 0) == ref[k] for k in 1:40)
    s = expand_series(atan(x), x, 101)
    @test all(s.coeffs[k // 1] == (-1)^((k - 1) ÷ 2) // k for k in 1:2:99) && length(s.coeffs) == 50
    # an exact `1 // 23!` in a symbolic coefficient becomes `Float64` next to a float
    long(c) = occursin(r"\d{25}", string(c))
    s = expand_series((a * exp(x)) * (1 + 0.5x), x, 25)
    @test !any(long, values(s.coeffs))
    c = Symbolics.value(substitute(Num(s.coeffs[24 // 1]), a => 1))
    @test isapprox(c, 1 / factorial(big(24)) + 0.5 / factorial(big(23)); rtol = 1.0e-12)
    # a float center keeps `log(2)` exact, with `Float64` factors
    s = expand_series(exp2(1.0 + x), x, 25)
    @test !any(long, values(s.coeffs))
    c = Symbolics.value(substitute(Num(s.coeffs[24 // 1]), Dict(); fold = Val(true)))
    @test isapprox(c, 2 * log(big(2))^24 / factorial(big(24)); rtol = 1.0e-12)
    # a float times an exact factor out of the `Float64` range, with a product in range
    for (c, d) in ((1 // big(10)^330, 1.0e300), (big(10)^330, 1.0e-300))
        s = expand_series(Symbolics.term(*, c * a, d * x), x, 2)
        c1 = Symbolics.value(substitute(Num(s.coeffs[1 // 1]), a => 1))
        @test isapprox(c1, Float64(Rational{BigInt}(d) * c); rtol = 1.0e-12)
    end
    # a user variable named like an internal one stays a parameter
    @variables __series_t
    for s in (expand_series(atan(__series_t + x), x, 3), expand_series(atan(x), x, 3; x0 = __series_t))
        v(k) = Symbolics.value(substitute(Num(s.coeffs[k // 1]), __series_t => 2; fold = Val(true)))
        @test isapprox(v(1), 1 / 5) && isapprox(v(2), -2 / 25)
    end
    @test all(c -> c isa Float64, values(expand_series(acos(1.0 - x), x, 2).coeffs))
    # coefficients that overflow `Float64` are rejected, as for `cosh(1000.0 + x)`
    for f in (exp(1000.0 + x), (1.0e200 + x)^2, 1 / (1.0e-320 + x))
        @test_throws ArgumentError expand_series(f, x, 3)
    end
    @test_throws ArgumentError expand_series(exp(1000.0x), x, 401)
    @test expand_series(exp(1000 + x), x, 2).coeffs[1 // 1] isa Symbolics.SymbolicT
    # invalid cutoffs and centers
    for order in (Inf, NaN, true)
        @test_throws ArgumentError expand_series(sin(x), x, order)
    end
    @test_throws ArgumentError expand_series(sin(x), x, 3; x0 = 0 + 0im)
    s = expand_series(sin(x), x, 3; x0 = log(Num(1)))
    @test s.x0 === 0 && string(s) == "x + O(x^3)"
    # the domain of the base of a held zeroth power is checked
    @test_throws ArgumentError expand_series(Symbolics.term(^, sqrt(-1 + x), 0), x, 2)
    @test expand_series(Symbolics.term(^, sqrt(1 + x), 0), x, 2).coeffs == Dict(0 // 1 => 1)
    # `ifelse_eager` is a conditional like `ifelse`
    for op in (ifelse, Symbolics.ifelse_eager)
        @test !Symbolics._requires_positive_x(Symbolics.term(op, x > 0, sqrt(x), 0), x)
    end
    # constant helpers
    @test Symbolics._exact_square(Symbolics.term(^, -4, 1 // 2)) === nothing
    @test Symbolics._exact_square(Symbolics.term(^, 4, 1 // 2)) == 4
    @test Symbolics._pi_multiple(Symbolics.unwrap(Symbolics.term(*, 1 // 0, Symbolics.term(identity, π)))) === nothing
    # an error at a nonzero center names the shifted variable
    err = try
        expand_series(abs(x - 1), x, 3; x0 = 1)
    catch e
        e
    end
    @test err isa ArgumentError && occursin("where x stands for (x - 1)", sprint(showerror, err))
end
