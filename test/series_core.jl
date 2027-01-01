# Unit tests for the TruncatedSeries core, on hand-built series; `expand_series` is only used to
# check that results have their own dictionaries and that its cache is removed.

using Symbolics
using Symbolics: TruncatedSeries, _series_monomial, _series_valuation, _ts_clean,
    _series_coeff_at, _series_scale, SeriesDict
using Test

@variables a b

# build a series from `exponent => coefficient` pairs, truncated at `order`
function _truncated_series(pairs, order)
    return TruncatedSeries(
        _ts_clean(Dict(Rational{Int}(e) => c for (e, c) in pairs), Rational{Int}(order)),
        Rational{Int}(order)
    )
end

@testset "TruncatedSeries core" begin
    @testset "construction + cleaning" begin
        s = _truncated_series([0 => 1, 1 => 2, 2 => 0, 3 => 4], 3)
        @test _series_coeff_at(s, 0) == 1
        @test _series_coeff_at(s, 1) == 2
        @test !haskey(s.coeffs, 2 // 1)   # zero coeff dropped
        @test !haskey(s.coeffs, 3 // 1)   # truncated at order 3
        @test s.order == 3
    end

    @testset "valuation" begin
        @test _series_valuation(_truncated_series([0 => 1, 1 => 2], 3)) == 0
        @test _series_valuation(_truncated_series([-2 => 1, 0 => 2], 3)) == -2   # Laurent
        @test _series_valuation(_truncated_series([1 // 2 => 1], 3)) == 1 // 2       # Puiseux
        @test _series_valuation(_truncated_series(SeriesDict(), 3)) == 3  # empty -> order
    end

    @testset "addition" begin
        s1 = _truncated_series([0 => 1, 1 => 2, 2 => 3], 4)
        s2 = _truncated_series([0 => 10, 1 => 20], 4)
        s = s1 + s2
        @test _series_coeff_at(s, 0) == 11
        @test _series_coeff_at(s, 1) == 22
        @test _series_coeff_at(s, 2) == 3
        @test s.order == 4

        s3 = _truncated_series([0 => 1, 1 => 5], 4)
        s4 = _truncated_series([0 => -1, 1 => 5], 4)
        sc = s3 + s4
        @test !haskey(sc.coeffs, 0 // 1)   # cancelled
        @test _series_coeff_at(sc, 1) == 10

        lo = _truncated_series([0 => 1, 1 => 1, 2 => 1], 2)
        hi = _truncated_series([0 => 1, 1 => 1, 2 => 1], 5)
        @test (lo + hi).order == 2   # order is the min
        @test !haskey((lo + hi).coeffs, 2 // 1)
    end

    @testset "multiplication" begin
        s = _truncated_series([0 => 1, 1 => 1], 3) * _truncated_series([0 => 1, 1 => 1], 3)
        @test _series_coeff_at(s, 0) == 1   # (1+x)^2 = 1 + 2x + x^2
        @test _series_coeff_at(s, 1) == 2
        @test _series_coeff_at(s, 2) == 1

        lau = _series_monomial(1, -1, 3)    # (x^-1)(1+x+x^2) = x^-1 + 1 + x
        tay = _truncated_series([0 => 1, 1 => 1, 2 => 1], 3)
        p = lau * tay
        @test _series_coeff_at(p, -1) == 1
        @test _series_coeff_at(p, 0) == 1
        @test _series_coeff_at(p, 1) == 1
        @test _series_valuation(p) == -1
        @test p.order == 2   # min(3+0, 3+(-1))

        ph = _series_monomial(1, 1 // 2, 2)   # x^(1/2) * x^(1/2) = x
        sq = ph * ph
        @test _series_coeff_at(sq, 1) == 1
        @test _series_valuation(sq) == 1
    end

    @testset "symbolic coefficients" begin
        s = _truncated_series([0 => a, 1 => 1], 3) * _truncated_series([0 => b, 1 => 1], 3)
        @test isequal(Symbolics.value(_series_coeff_at(s, 0)), Symbolics.value(a * b))
        @test isequal(Symbolics.value(_series_coeff_at(s, 1) - (a + b)), 0)
        @test _series_coeff_at(s, 2) == 1

        z = _truncated_series([0 => a], 2) + _truncated_series([0 => -a], 2)
        @test isempty(z)   # a + (-a) drops
    end

    @testset "_series_scale" begin
        s = _truncated_series([0 => 1, 1 => 2, -1 => 3], 3)
        t = _series_scale(5, s)
        @test _series_coeff_at(t, -1) == 15
        @test _series_coeff_at(t, 0) == 5
        @test _series_coeff_at(t, 1) == 10
        @test _series_scale(0, s) |> isempty
    end
    @testset "result dictionaries" begin
        d = Symbolics.SeriesDict(0 // 1 => 1, 1 // 1 => 2)
        s = TruncatedSeries(d, 3 // 1)
        @test s.coeffs === d    # the constructor keeps the dictionary
        @test (s + s).coeffs !== d && (s * s).coeffs !== d
        @test d == Symbolics.SeriesDict(0 // 1 => 1, 1 // 1 => 2)
        @variables y
        p, q = expand_series(sin(y), y, 4), expand_series(sin(y), y, 4)
        @test p.coeffs !== q.coeffs && p.coeffs == q.coeffs
        delete!(p.coeffs, 1 // 1)
        @test expand_series(sin(y), y, 4).coeffs == q.coeffs
    end
    @testset "the series cache is removed after an error" begin
        @variables y
        t = Task() do
            threw = try
                expand_series(log(y), y, 3)
                false
            catch e
                e isa ArgumentError
            end
            leaked = haskey(task_local_storage(), Symbolics._SERIES_CACHE)
            return threw, leaked, expand_series(sin(y), y, 4).coeffs
        end
        schedule(t)
        threw, leaked, coeffs = fetch(t)
        @test threw && !leaked && coeffs == Dict(1 // 1 => 1, 3 // 1 => -1 // 6)
    end
    @testset "expansions in separate tasks share the derivative seed" begin
        @variables y
        seed = copy(Symbolics._DERIV_SEED)
        tasks = [Threads.@spawn(expand_series(cosh(y), y, 4; x0 = c)) for c in (1, 2)]
        s1, s2 = fetch.(tasks)
        for (s, c) in ((s1, 1), (s2, 2))
            @test isapprox(Symbolics.value(substitute(Num(s.coeffs[1 // 1]), Dict(); fold = Val(true))), sinh(c))
        end
        @test Symbolics._DERIV_SEED == seed
        delete!(s1.coeffs, 1 // 1)
        @test haskey(expand_series(cosh(y), y, 4; x0 = 1).coeffs, 1 // 1)
    end
end
