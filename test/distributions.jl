using Symbolics, Test, ForwardDiff
using Symbolics: heaviside, dirac, rect, tri, diraccomb, rootfunction,
    left_continuous_function, right_continuous_function

@variables t a T q[1:3]
D = Differential(t)
d(ex) = expand_derivatives(D(ex))
at(ex, dict) = Symbolics.value(substitute(ex, dict; fold = Val(true)))

@testset "numeric values" begin
    @test heaviside.([-Inf, -1.0, -0.0, 0.0, 1.0, Inf]) == [0, 0, 0.5, 0.5, 1, 1]
    @test heaviside(0) == 0.5
    @test heaviside(1.0f0) isa Float32
    @test heaviside(0 // 1) === 1 // 2

    @test rect.([-1.0, -0.5, -0.25, 0.0, 0.25, 0.5, 1.0]) == [0, 0.5, 1, 1, 1, 0.5, 0]
    @test rect(prevfloat(0.5)) == rect(-prevfloat(0.5)) == 1
    @test rect(nextfloat(0.5)) == rect(-nextfloat(0.5)) == 0
    @test rect(1.0f0) isa Float32

    @test tri.([-2.0, -1.0, -0.5, 0.0, 0.25, 1.0, 2.0]) == [0, 0, 0.5, 1, 0.75, 0, 0]

    @test dirac(1.0) == dirac(-2) == dirac(1.0, 3) == 0
    @test_throws DomainError dirac(0)
    @test_throws DomainError dirac(-0.0)
    @test_throws DomainError dirac(0.0, 2)
    @test_throws DomainError dirac(1.0, -1)

    @test diraccomb(0.5, 1.0) == diraccomb(-2.5, 2) == 0
    @test_throws DomainError diraccomb(0.0, 1.0)
    @test_throws DomainError diraccomb(-6, 2)
    @test_throws DomainError diraccomb(1.0, -1.0)

    for f in (heaviside, rect, tri, dirac, Base.Fix2(diraccomb, 1.0))
        @test isnan(f(NaN))
    end
end

@testset "integer extremes" begin
    for x in (typemin(Int), typemax(Int), typemin(Int8), UInt(2), typemax(UInt), big(2)^80, 3 // 1, UInt(3) // UInt(1))
        @test rect(x) == tri(x) == 0
    end
    @test rect(UInt(0)) == tri(UInt(0)) == 1
    @test tri(UInt(1)) == 0
    @test rect(UInt(1) // UInt(2)) == 1 // 2
    @test heaviside(typemin(Int)) == 0
    @test heaviside(typemax(UInt)) == 1
    @test dirac(typemin(Int)) == dirac(typemax(UInt)) == 0
end

@testset "exact arguments near discontinuities and corners" begin
    m = typemax(Int)
    xs = (
        (m - 1) // m, -(m - 1) // m, m // (m - 1), 1 // m, -1 // m, (m ÷ 2) // m, m // 2,
        typemax(Int) // 1, (typemin(Int) + 1) // 1, typemin(Int) // 1, 1 // 0, -1 // 0,
        0 // 1, 1 // 1, -1 // 1, 1 // 2, -1 // 2, UInt(0) // UInt(1), typemax(UInt) // UInt(2),
        typemin(Int), typemax(Int), UInt(0), UInt(1), typemax(UInt), big(10)^100, true,
    )
    for x in xs, f in (heaviside, rect, tri)
        exact = big(x)
        @test f(x) ≈ f(exact isa Integer ? BigFloat(exact) : exact)
        root = rootfunction(f)(x)
        sides = (left_continuous_function(f)(x), right_continuous_function(f)(x))
        # the rebuilt piecewise form agrees away from the jumps
        (root == 0 && f !== tri) || @test sides[root < 0 ? 1 : 2] == f(x)
    end
    @test tri((m - 1) // m) === 1 // m
end

@testset "values at ±Inf" begin
    for x in (Inf, -Inf, Inf32, big(Inf))
        @test heaviside(x) == (x > 0)
        @test rect(x) == tri(x) == dirac(x) == 0
        @test isnan(diraccomb(x, 1))
        for f in (heaviside, rect, tri)
            side = rootfunction(f)(x) < 0 ? left_continuous_function(f) : right_continuous_function(f)
            @test side(x) == f(x)
        end
    end
end

@testset "diraccomb divisibility of exact arguments" begin
    m = typemax(Int)
    @test diraccomb(1 // m, 1 // (m - 1)) === 0 // 1
    @test_throws DomainError diraccomb(m // 1, 1 // m)
    @test diraccomb(Int64(2)^53 + 1, 2.0) === 0.0
    @test diraccomb(2.0^53, 3) === 0.0
    @test diraccomb(Float32(0.5), 1) === 0.0f0
    @test diraccomb(1 // 3, 1.0) === 0.0
    @test_throws DomainError diraccomb(2 // m, 1 // m)
    @test_throws DomainError diraccomb(Int64(2)^53 + 2, 2.0)
    @test_throws DomainError diraccomb(typemin(Int), UInt(2))
    @test_throws DomainError diraccomb(1.5, 1 // 2)
    for s in (1.0, -1.0)
        T = ForwardDiff.Dual(2.0, s)
        @test diraccomb(Int64(2)^53 + 1, T) === ForwardDiff.Dual(0.0, 0.0)
        @test diraccomb(ForwardDiff.Dual(2.0^53, s), 3) === ForwardDiff.Dual(0.0, 0.0)
        @test_throws DomainError diraccomb(Int64(2)^53 + 2, T)
    end
    @test isnan(diraccomb(1 // 0, 1))
    @test diraccomb(3, Inf) == 0
    # an off-grid argument stays off the grid at any `BigFloat` precision
    @test setprecision(() -> diraccomb(nextfloat(1.0), BigFloat(1)), BigFloat, 24) == 0
    # nor does one with more precision than the current one
    wide, grid = nextfloat(BigFloat(1; precision = 512)), (big(2)^511 + 1) // big(2)^511
    for bits in (24, 256)
        setprecision(BigFloat, bits) do
            @test diraccomb(wide, 1) == diraccomb(1, wide) == diraccomb(prevfloat(wide, 2), 1) == 0
            @test_throws DomainError diraccomb(wide, grid)
            @test_throws DomainError diraccomb(-grid, wide)
            @test_throws DomainError diraccomb(3 * grid, wide)
        end
    end
    # exponents too large to expand into an integer
    tiny, huge = floatmin(BigFloat), floatmax(BigFloat)
    for (x, T) in ((tiny, 1), (-tiny, 1 // 3), (1 // 3, tiny), (tiny, huge), (huge, 7 // 1), (nextfloat(tiny), tiny))
        @test diraccomb(x, T) == 0
    end
    for (x, T) in ((huge, 1), (huge, 3 // 1), (huge, 1 // 3), (1, tiny), (0.75, tiny), (huge, tiny), (3 * tiny, tiny), (0, tiny), (big(0.0), huge))
        @test_throws DomainError diraccomb(x, T)
    end
    # a nonzero float is never a multiple of an irrational period
    @test diraccomb(Float64(π), π) == diraccomb(2.0, π) == diraccomb(-3, π) == 0
    @test_throws DomainError diraccomb(0.0, π)
    @test isnan(diraccomb(Inf, π))
    # nor an irrational location of a rational period
    generated(x, T) = build_function(diraccomb(t, T), t; expression = Val{false})(x)
    folded(x, T) = at(diraccomb(t, T), t => x)
    for comb in (diraccomb, generated, folded)
        for (x, T) in ((π, Float64(π)), (ℯ, Float64(ℯ)), (π, big(π)), (π, 1), (π, 22 // 7))
            @test comb(x, T) == 0
        end
        @test_throws DomainError comb(Float64(π), Float64(π))
        @test_throws DomainError comb(π, π)
    end
    allocated(x, T) = @allocated diraccomb(x, T)
    allocated(0.25, 1)
    @test allocated(0.25, 1) == 0
end

@testset "BigFloats wider than the current precision next to the boundaries" begin
    dt, dr, d2t = (build_function(ex, t; expression = Val{false}) for ex in (d(tri(t)), d(rect(t)), d(d(tri(t)))))
    wide(x) = BigFloat(x; precision = 512)
    for bits in (24, 256)
        setprecision(BigFloat, bits) do
            for b in (-0.5, 0.5), x in (prevfloat(wide(b)), nextfloat(wide(b)))
                inside = -0.5 < x < 0.5
                @test rect(x) == inside
                @test (rootfunction(rect)(x) < 0) == inside
                @test rootfunction(rect)(x) != 0
                @test dr(x) == 0
            end
            for b in (-1, 0, 1), x in (prevfloat(wide(b)), nextfloat(wide(b)))
                inside = -1 < x < 1
                @test (tri(x) > 0) == inside
                @test dt(x) == inside * (x < 0 ? 1 : -1)
                @test heaviside(x) == (x > 0)
                @test dirac(x) == d2t(x) == 0
                root = rootfunction(tri)(x)
                @test sign(root) == (x > 0 ? 1 : -1) * (inside ? -1 : 1)
                side = root < 0 ? left_continuous_function(tri) : right_continuous_function(tri)
                @test side(x) == tri(x)
            end
            for x in (wide(-0.5), wide(0.5))
                @test rect(x) == 0.5
                @test rootfunction(rect)(x) == 0
                @test_throws DomainError dr(x)
            end
            @test_throws DomainError d2t(wide(1))
        end
    end
end

@testset "derivative of tri near its corners" begin
    f = build_function(d(tri(t)), t; expression = Val{false})
    @test f.([-2.0, -1.0, -0.5, 0.0, 0.5, 1.0, 2.0]) == [0, 0.5, 1, 0, -1, -0.5, 0]
    m = typemax(Int)
    for x in (2.0^-60, nextfloat(0.0), 1 // m, prevfloat(1.0), (m - 1) // m, UInt(1) // UInt(m))
        @test f(x) == -1
    end
    @test f(-2.0^-60) == f(-1 // m) == 1
    for x in (nextfloat(1.0), m // (m - 1), m, typemin(Int), typemax(UInt), UInt(2), Inf, -Inf)
        @test f(x) == 0
    end
    @test f(0.25f0) === -1.0f0
    @test isnan(f(NaN))
end

@testset "argument types are kept" begin
    for f in (heaviside, rect, tri), T in (Float16, Float32, Float64, BigFloat)
        @test f(T(0.25)) isa T
        @test f(T(2)) isa T
        @test isnan(f(T(NaN)))
    end
    x = ForwardDiff.Dual(0.25, 1.0)
    @test ForwardDiff.partials(tri(x), 1) == -1
    @test ForwardDiff.value(rect(x)) == 1
end

@testset "dual perturbations do not move point values" begin
    Dual = ForwardDiff.Dual
    for s in (1.0, -1.0)
        @test_throws DomainError dirac(Dual(0.0, s))
        @test_throws DomainError dirac(Dual(0.0, s), 1)
        @test_throws DomainError diraccomb(Dual(1.0, s), 1.0)
        @test_throws DomainError diraccomb(1.0, Dual(1.0, s))
        @test_throws DomainError diraccomb(Dual(1.0, s), Dual(1.0, -s))
        @test_throws DomainError diraccomb(1.0, Dual(0.0, s))
        @test ForwardDiff.value(dirac(Dual(0.5, s))) == 0
        for (f, x, v) in ((heaviside, 0.0, 0.5), (rect, 0.5, 0.5), (rect, -0.5, 0.5))
            @test f(Dual(x, s)) === Dual(v, 0.0)
        end
        for (x, mean) in ((-1.0, 0.5), (0.0, 0.0), (1.0, -0.5))
            @test Symbolics.dtri(Dual(x, s)) === Dual(mean, 0.0)
            @test tri(Dual(x, s)) === Dual(tri(x), mean * s)
        end
    end
    @test ForwardDiff.derivative.(tri, [-2.0, -0.5, 0.5, 2.0]) == [0, 1, -1, 0]
    @test ForwardDiff.derivative(x -> ForwardDiff.derivative(tri, x), 0.5) == 0
    @test heaviside(Dual(2, 1)) === Dual(1.0, 0.0)
end

@testset "ForwardDiff keeps exact rational values" begin
    Dual, fd = ForwardDiff.Dual, ForwardDiff.derivative
    composed(u) = tri(tri(u))
    generated = build_function(composed(t), t; expression = Val{false})
    x = 1 // 10^17
    for f in (composed, generated), (v, slope) in ((x, 1), (-x, -1))
        @test fd(f, v) == slope
        @test ForwardDiff.value(f(Dual(v, one(v)))) === x
    end
    @test fd(u -> fd(composed, u), x) == 0
    @test fd(u -> diraccomb(tri(u), 1), x) == 0
    # a jump discontinuity next to a corner
    @test fd(u -> tri(heaviside(u) - u), x) == 1
    # the mean of the one-sided limits at each corner, as an exact slope
    for (v, mean) in ((-1, 1 // 2), (0, 0 // 1), (1, -1 // 2))
        @test fd(tri, v // 1) === mean
    end

    for U in (UInt, UInt8, UInt128, Bool)
        @test fd(composed, one(U) // one(U)) == 0
        @test fd(tri, one(U) // one(U)) == -1 // 2
        @test fd(tri, zero(U) // one(U)) == 0
        for f in (
                heaviside, rect, Symbolics.dtri, rootfunction(rect), rootfunction(tri),
                left_continuous_function(tri), right_continuous_function(tri),
            )
            v = zero(U) // one(U)
            @test ForwardDiff.value(f(Dual(v, one(v)))) == f(0 // 1)
        end
    end
    @test fd(tri, UInt(1) // UInt(4)) == -1
    @test fd(u -> fd(tri, u), UInt(1) // UInt(4)) == 0
end

# Every value and slope on exact arguments that wrap, overflow or cannot hold a sign, against
# the same formula in `Rational{BigInt}`.
@testset "hostile exact arguments" begin
    fd = ForwardDiff.derivative
    m, u = typemax(Int), typemax(UInt)
    inputs = (
        UInt(0), UInt(1), u, UInt8(0), UInt8(1), UInt128(0), typemax(UInt128), false, true,
        0, 1, -1, typemin(Int), m, typemin(Int8), 1 // m, -1 // m, typemin(Int) // 1, m // 1,
        (m - 1) // m, UInt(0) // UInt(1), UInt(1) // u, u // UInt(1), UInt(1) // UInt(2),
        false // true, true // true, big(0), big(2)^80, 1 // big(10)^40,
    )
    half = 1 // 2
    mean_slope(q) = -1 < q < 0 ? 1 : 0 < q < 1 ? -1 : q == -1 ? half : q == 1 ? -half : 0
    # (function, value, slope, where the distributional derivative is singular)
    table = (
        (heaviside, q -> (1 + sign(q)) // 2, q -> 0, q -> q == 0),
        (rect, q -> abs(q) < half ? 1 : abs(q) == half ? half : 0, q -> 0, q -> abs(q) == half),
        (tri, q -> max(1 - abs(q), 0), mean_slope, q -> false),
        (Symbolics.dtri, mean_slope, q -> 0, q -> q in (-1, 0, 1)),
        (rootfunction(rect), q -> abs(q) - half, sign, q -> false),
        (rootfunction(tri), q -> (q - 1) * q * (q + 1), q -> 3q^2 - 1, q -> false),
        (left_continuous_function(tri), q -> 0 <= q < 1 ? 1 - q : 0, q -> q < 0 ? 0 : -1, q -> false),
        (right_continuous_function(tri), q -> -1 < q <= 0 ? 1 + q : 0, q -> q <= 0 ? 1 : 0, q -> false),
    )
    compile(ex) = build_function(ex, t; expression = Val{false})
    for (f, value, slope, singular) in table
        g, dg = compile(f(t)), compile(d(f(t)))
        for x in inputs
            q = Rational{BigInt}(x)
            @test f(x) == value(q)
            @test g(x) == value(q)
            @test fd(f, x) == slope(q)
            if singular(q)
                @test_throws DomainError dg(x)
            else
                @test dg(x) == slope(q)
            end
        end
    end
    root = rootfunction(tri)
    d2root = compile(d(d(root(t))))
    for x in inputs
        q = Rational{BigInt}(x)
        @test d2root(x) == 6q
        @test fd(v -> fd(root, v), x) == 6q
    end
end

@testset "exact and floating-point roots agree" begin
    for f in (rootfunction(rect), rootfunction(tri))
        for x in (1 // 4, 5 // 4, -3 // 4, 2 // 1, 3)
            @test f(x) == f(float(x))
        end
    end
end

@testset "Bool arguments give one type" begin
    fs = (tri, left_continuous_function(tri), right_continuous_function(tri))
    for f in fs, (z, o, T) in ((false, true, Int), (false // true, true // true, Rational{Int}))
        @test f(z) isa T
        @test f(o) isa T
    end
end

@testset "diraccomb NaN keeps the promoted type" begin
    for (t, T) in ((NaN32, 1.0f0), (big(NaN), 1), (Inf32, 1 // 1), (1 // 0, 1.0f0))
        @test diraccomb(t, T) isa float(promote_type(typeof(t), typeof(T)))
        @test isnan(diraccomb(t, T))
    end
    value = diraccomb(ForwardDiff.Dual(NaN32, 1.0f0), 1)
    @test value isa ForwardDiff.Dual
    @test isnan(ForwardDiff.value(value))
    @test diraccomb(1 // 0, 1) isa Float64
end

@testset "rational arguments stay rational" begin
    fd = ForwardDiff.derivative
    x = 1 // 10^17
    for f in (heaviside, rect, tri, dirac, u -> dirac(u, 2), u -> diraccomb(u, 3))
        @test f(x) isa Rational
        @test f(-x) isa Rational
        @test ForwardDiff.value(f(ForwardDiff.Dual(x, x))) === f(x)
    end
    for U in (Int, UInt, Bool)
        @test rect(zero(U) // one(U)) isa Rational
    end
    # subtracting a regular distribution value or an off-support zero must not round onto a corner
    for (f, v, slope) in (
            (u -> tri(rect(u) - u), x, 1),
            (u -> tri(heaviside(u) - u), x, 1),
            (u -> tri(tri(u) - u), x // 1, 2),
            (u -> tri(1 - u + dirac(u)), x, 1),
            (u -> tri(1 - u + diraccomb(u, 3)), x, 1),
        )
        for g in (f, build_function(f(t), t; expression = Val{false}))
            @test g(v) isa Rational
            @test fd(g, v) == slope
        end
        # the comb's own derivative stays unevaluated, so it cannot be compiled
        occursin("diraccomb", string(f(t))) && continue
        @test build_function(d(f(t)), t; expression = Val{false})(v) == slope
    end
    @test tri(rect(x) - x) === x
end

@testset "substitution into distributions with several arguments" begin
    @variables b
    for ex in (
            dirac(a, 1), dirac(a, 2), d(dirac(t)), d(d(dirac(t))), diraccomb(a, T), d(diraccomb(t, T)),
            Symbolics._dirac_at(a, 0.5, 0), d(rect(t)), d(Symbolics.dtri(t)), d(d(tri(t))),
        )
        vars = Symbolics.get_variables(ex)
        renamed = substitute(ex, Dict(v => b for v in vars if !isequal(v, T)))
        @test any(isequal(b), Symbolics.get_variables(renamed))
    end
    @test isequal(substitute(dirac(a, 1), a => b), dirac(b, 1))
    @test isequal(substitute(d(dirac(t)), t => b), dirac(b, 1))
    @test at(dirac(a, 1), a => 2) == 0
    @test at(d(dirac(t)), t => 2) == 0
    @test at(d(rect(t)), t => 2) == 0
    @test at(diraccomb(a, T), Dict(a => 1, T => 3)) == 0
    @test_throws DomainError at(dirac(a, 1), a => 0)
end

Base.@irrational thirdπ big(π) / 3

@testset "diraccomb with two irrationals" begin
    comb = build_function(diraccomb(t, T), t, T; expression = Val{false})
    for f in (diraccomb, comb)
        @test_throws DomainError f(π, π)
        for (x, period) in ((π, thirdπ), (thirdπ, π), (π, ℯ))
            @test_throws ArgumentError f(x, period)
        end
    end
end

@testset "Boolean rationals" begin
    one_, zero_ = true // true, false // true
    @test rect(one_) == 0
    @test rect(zero_) == 1
    @test diraccomb(one_, 2) == 0
    @test diraccomb(1, one_ + one_) == 0
    @test_throws DomainError diraccomb(one_, one_)
    @test_throws DomainError diraccomb(zero_, 1)
    f, df = (build_function(ex, t; expression = Val{false}) for ex in (rect(t), d(rect(t))))
    @test f(one_) == 0
    @test df(one_) == df(zero_) == 0
    @test ForwardDiff.derivative(rect, one_) == 0
end

@testset "ForwardDiff of dirac at the largest order" begin
    m, fd = typemax(Int), ForwardDiff.derivative
    for f in (u -> dirac(u, m), u -> Symbolics._dirac_at(u, 0, m))
        @test fd(f, 1.0) == 0
        @test fd(u -> fd(f, u), 1.0) == 0
        @test isnan(fd(f, NaN))
        @test_throws DomainError fd(f, 0.0)
    end
end

@testset "ForwardDiff with symbolic values keeps the terms" begin
    fd = ForwardDiff.derivative
    order2(u) = dirac(u, 2)
    shifted(u) = Symbolics._dirac_at(u, -0.5, 1)
    sides = (left_continuous_function(tri), right_continuous_function(tri))
    fs = (heaviside, rect, tri, Symbolics.dtri, dirac, order2, shifted, rootfunction(rect), rootfunction(tri), sides...)
    same(x, y) = Symbolics._iszero(Symbolics.unwrap(simplify(x - y; expand = true)))
    da(ex) = expand_derivatives(Differential(a)(ex))
    for f in fs
        dual = f(ForwardDiff.Dual(a, Num(1)))
        @test isequal(ForwardDiff.value(dual), f(a))
        @test same(ForwardDiff.partials(dual, 1), da(f(a)))
        @test same(fd(u -> f(2u), a), da(f(2a)))
        @test same(fd(u -> fd(f, u), a), da(da(f(a))))
    end

    Da, DT = Differential(a), Differential(T)
    @test isequal(ForwardDiff.value(diraccomb(ForwardDiff.Dual(a, Num(1)), 1)), diraccomb(a, 1))
    @test isequal(fd(u -> diraccomb(u, 1), a), Da(diraccomb(a, 1)))
    @test isequal(fd(u -> diraccomb(1, u), a), Da(diraccomb(1, a)))
    @test isequal(fd(u -> diraccomb(u, T), a), Da(diraccomb(a, T)))
    @test isequal(fd(u -> diraccomb(a, u), T), DT(diraccomb(a, T)))
    @test isequal(fd(u -> fd(v -> diraccomb(v, 1), u), a), Da(Da(diraccomb(a, 1))))
    @test isequal(fd(u -> fd(v -> diraccomb(u, v), T), a), DT(Da(diraccomb(a, T))))
    # a symbolic partial is not provably zero: it stays as the chain rule factor
    x, b = a^2, T
    Dx = Differential(x)
    @test same(fd(u -> diraccomb(u^2, 1), a), 2a * Dx(diraccomb(x, 1)))
    @test same(fd(u -> diraccomb(1, u^2), a), 2a * Dx(diraccomb(1, x)))
    @test same(fd(u -> diraccomb(u^2, b), a), 2a * Dx(diraccomb(x, b)))
    @test same(
        fd(u -> fd(v -> diraccomb(v^2, 1), u), a),
        2 * Dx(diraccomb(x, 1)) + 4a^2 * Differential(x, 2)(diraccomb(x, 1)),
    )
    @test_throws ArgumentError fd(u -> diraccomb(u^2, a), a)
    @test same(fd(u -> diraccomb(a * u, 1), b), a * Differential(a * b)(diraccomb(a * b, 1)))
    # no term represents these partial derivatives, so they must not come out as zero
    for k in (1, 2)
        @test_throws ArgumentError fd(u -> diraccomb(k * u, 2 - k * u), a)
    end
    @test_throws ArgumentError fd(u -> diraccomb(u, T), 0.3)
    @test_throws ArgumentError fd(u -> diraccomb(a, u), 0.3)
end

@testset "expanded distributional derivatives at exact extreme arguments" begin
    m = typemax(Int64)
    exs = (d(rect(t)), d(d(rect(t))), d(d(tri(t))), d(d(d(tri(t)))))
    off = (m, typemin(Int64), typemax(UInt), m // 1, typemin(Int64) // 1, 1 // m, UInt(2), 2.0^70)
    for ex in exs
        f = build_function(ex, t; expression = Val{false})
        for x in off
            @test f(x) == 0
            @test at(ex, t => x) == 0
        end
    end
    supports = ((1 // 2, -1 // 2, 0.5, -0.5f0), (-1, 0, 1, UInt(0), UInt(1), Int64(-1) // Int64(1), -1.0))
    for (ex, xs) in zip(exs, (supports[1], supports[1], supports[2], supports[2]))
        f = build_function(ex, t; expression = Val{false})
        for x in xs
            @test_throws DomainError f(x)
            @test_throws DomainError at(ex, t => x)
        end
    end
    for ex in exs[1:2]
        f = build_function(ex, t; expression = Val{false})
        @test f(UInt(0)) == 0
        @test at(ex, t => UInt(0)) == 0
    end
end

@testset "symbolic application" begin
    for f in (heaviside, rect, tri, dirac)
        ex = f(t)
        @test ex isa Num
        @test Symbolics.operation(Symbolics.unwrap(ex)) === f
        @test f(Symbolics.unwrap(t)) isa Symbolics.SymbolicT
        @test isequal(f.(collect(q)), [f(q[i]) for i in 1:3])
    end
    @test Symbolics.operation(Symbolics.unwrap(dirac(t, 2))) === dirac
    @test Symbolics.operation(Symbolics.unwrap(diraccomb(t, T))) === diraccomb
    @test diraccomb(t, 2) isa Num
    @test diraccomb(1.5, T) isa Num
    @test endswith(string(heaviside(t)), "heaviside(t)")
end

@testset "derivatives" begin
    @test isequal(d(heaviside(t)), dirac(t))
    @test isequal(d(heaviside(2t - a)), 2dirac(2t - a))
    δ = Symbolics._dirac_at  # `δ(t, a, n)` is `dirac(t - a, n)`
    @test isequal(d(rect(t)), δ(t, -0.5, 0) - δ(t, 0.5, 0))
    @test isequal(d(d(rect(t))), δ(t, -0.5, 1) - δ(t, 0.5, 1))
    @test isequal(d(rect(a * t)), a * (δ(a * t, -0.5, 0) - δ(a * t, 0.5, 0)))
    @test isequal(d(tri(t)), Symbolics.dtri(t))
    @test isequal(d(d(tri(t))), δ(t, -1, 0) - 2dirac(t) + δ(t, 1, 0))
    for x in (-2.0, -1.5, -0.5, 0.25, 0.75, 1.5)
        @test at(d(tri(t)), t => x) ≈ (tri(x + 1.0e-6) - tri(x - 1.0e-6)) / 2.0e-6 atol = 1.0e-8
    end
    @test isequal(d(dirac(t)), dirac(t, 1))
    @test isequal(d(d(heaviside(t))), dirac(t, 1))
    @test isequal(d(dirac(t, 1)), dirac(t, 2))
    # no rule for the comb: the whole derivative stays unevaluated, without a chain rule factor
    for ex in (diraccomb(t, T), diraccomb(2t, 1), diraccomb(t, 2 - t), diraccomb(1, t^2))
        @test isequal(d(ex), D(ex))
        @test isequal(d(d(ex)), D(D(ex)))
        @test isequal(d(a * ex), a * D(ex))
    end
    @test iszero(d(diraccomb(a, T)))
    @test_throws OverflowError d(dirac(t, typemax(Int)))
    for x in (t, Symbolics.unwrap(t))
        @test_throws DomainError dirac(x, -1)
    end
end

@testset "substitute" begin
    @test at(heaviside(t), t => 0) == 0.5
    @test at(rect(t / a), Dict(t => 1, a => 2)) == 0.5
    @test at(tri(t), t => 0.25) == 0.75
    @test at(dirac(t - a), Dict(t => 1.0, a => 0.0)) == 0
    @test at(dirac(t, 1), t => 2.0) == 0
    @test at(diraccomb(t, T), Dict(t => 0.5, T => 1.0)) == 0
    @test_throws DomainError at(dirac(t), t => 0)
    # without folding, a singular distribution at 0 stays symbolic
    @test isequal(substitute(dirac(t), t => 0), dirac(Num(0)))
end

@testset "build_function" begin
    exs = [heaviside(t), rect(t), tri(t)]
    fns = (heaviside, rect, tri)
    for (ex, f) in zip(exs, fns)
        compiled = build_function(ex, t; expression = Val{false})
        evaled = eval(build_function(ex, t))
        for x in (-1.0, -0.5, 0.0, 0.3, 0.5, 2.0)
            @test compiled(x) == f(x)
            @test Base.invokelatest(evaled, x) == f(x)
        end
    end
    for ex in (dirac(t), dirac(t, 1), diraccomb(t, 1.0))
        compiled = build_function(ex, t; expression = Val{false})
        @test compiled(0.5) == 0
        @test_throws DomainError compiled(0.0)
    end
end

@testset "discontinuities" begin
    piecewise(f, args...) = rootfunction(f)(args...) < 0 ?
        left_continuous_function(f)(args...) : right_continuous_function(f)(args...)
    for x in -2.0:0.125:2.0
        x == 0 || @test piecewise(heaviside, x) == heaviside(x)
        abs(x) == 0.5 || @test piecewise(rect, x) == rect(x)
        @test piecewise(tri, x) == tri(x)
    end
    @test rootfunction(heaviside)(0.0) == 0
    @test rootfunction(rect)(0.5) == rootfunction(rect)(-0.5) == 0
    @test all(iszero ∘ rootfunction(tri), (-1.0, 0.0, 1.0))
    for x in (Int64(2)^32, -Int64(2)^32, typemax(Int), typemin(Int), typemax(UInt), UInt(2))
        @test rootfunction(tri)(x) != 0
        @test sign(rootfunction(tri)(x)) == sign(x)
        @test rootfunction(rect)(x) > 0
        @test piecewise(tri, x) == tri(x) == 0
        @test piecewise(rect, x) == rect(x) == 0
    end
    # A root and two sides cannot express a point value: exactly at a jump the
    # reconstructed form takes a one-sided value instead of 1/2.
    @test piecewise(heaviside, 0.0) == 1
    @test heaviside(0.0) == 0.5
    @test piecewise(rect, 0.5) == piecewise(rect, -0.5) == 0
    @test rect(0.5) == rect(-0.5) == 0.5

    x = Symbolics.unwrap(t)
    compiled(g, f) = build_function(g(f)(x), t; expression = Val{false})
    for f in (heaviside, rect, tri)
        for g in (rootfunction, left_continuous_function, right_continuous_function)
            @test g(f)(x) isa Symbolics.SymbolicT
        end
    end
    # both sides of a discontinuity or corner keep the type of the argument
    for f in (rect, tri, Symbolics.dtri, left_continuous_function(tri), right_continuous_function(tri)),
            v in (-2.0, -0.5f0, 0.5, big"2.0", Float16(2))
        @test @inferred(f(v)) isa typeof(v)
    end
    # generated code must reach the methods for exact arguments
    generated(f, v) = compiled(rootfunction, f)(v) < 0 ?
        compiled(left_continuous_function, f)(v) : compiled(right_continuous_function, f)(v)
    @test generated(tri, Int64(2)^32) == 0
    @test generated(rect, typemin(Int)) == 0
    @test generated(rect, 1 // typemax(Int)) == 1
    @test generated(tri, 1 // typemax(Int)) == (typemax(Int) - 1) // typemax(Int)
    for (g, f, v, slope) in (
            (rootfunction, rect, -2.0, -1), (rootfunction, tri, 2.0, 11),
            (left_continuous_function, tri, 0.5, -1), (right_continuous_function, tri, -0.5, 1),
        )
        @test at(d(g(f)(t)), t => v) == slope
    end
end

# Singular distributions vanish on both sides of every point in their support, so a
# registration would let a piecewise rewrite replace them by zero. They must stay opaque.
@testset "singular distributions are not registered discontinuities" begin
    for f in (dirac, diraccomb),
            g in (rootfunction, left_continuous_function, right_continuous_function)
        @test_throws MethodError g(f)
    end
end
