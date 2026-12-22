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

@testset "exact arguments near the kinks and their limits" begin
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
        @test rect(x) == tri(x) == dirac(x) == Symbolics.dsinc(x, 2) == 0
        @test isnan(diraccomb(x, 1))
        for f in (heaviside, rect, tri)
            side = rootfunction(f)(x) < 0 ? left_continuous_function(f) : right_continuous_function(f)
            @test side(x) == f(x)
        end
    end
end

@testset "second derivative of sinc at extreme arguments" begin
    dcosc(x) = Symbolics.dsinc(x, 2)
    reference(x) = setprecision(BigFloat, 4096) do
        y = x isa Rational ? big(x.num) / big(x.den) : BigFloat(x)
        s, c = sinpi(y), cospi(y)
        (-big(π) * s - 2 * (c - s / big(π) / y) / y) / y
    end
    for x in (
            Int64(2)^53 + 1, -(Int64(2)^53 + 1), typemax(Int), typemin(Int), typemax(UInt),
            (Int64(2)^54 + 1) // 2, typemax(Int) // 2, (typemax(Int) - 1) // typemax(Int), 7 // 2,
            1.0e155, -1.0e155, floatmax(Float64), floatmax(Float32), floatmax(Float16),
        )
        expected = oftype(float(x), reference(x))
        @test dcosc(x) isa typeof(float(x))
        @test dcosc(x) ≈ expected rtol = 8 * eps(typeof(float(x)))
        @test signbit(dcosc(x)) == signbit(expected)
    end
    @test dcosc(Int64(2)^53 + 1) > 0
    @test dcosc(1.0e155) ≈ -2.0e-310
    @test isnan(dcosc(NaN))
end

@testset "diraccomb divisibility of exact arguments" begin
    m = typemax(Int)
    @test diraccomb(1 // m, 1 // (m - 1)) === 0.0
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

@testset "sinc's second derivative does not allocate for machine integers" begin
    allocated(x) = @allocated Symbolics.dsinc(x, 2)
    # only types no wider than a word on any build: `Int128` is wider on 32-bit ones
    for x in (0, 3, -4, typemax(Int), typemin(Int), UInt(7), Int8(5))
        allocated(x)
        @test allocated(x) == 0
    end
end

@testset "derivative of tri near its kinks" begin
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

@testset "complex arguments of the sinc second derivative" begin
    reference(z) = setprecision(BigFloat, 512) do
        y = Complex{BigFloat}(z)
        s, c = sinpi(y), cospi(y)
        (-(big(π) * s) - 2 * (c - s / big(π) / y) / y) / y
    end
    f = build_function(d(d(sinc(t))), t; expression = Val{false})
    for z in (1.0 + 1.0im, 0.1 + 0.2im, -0.3im, 2.5 - 3.0im, 1 + 0im, 0.25f0 + 1.0f0im)
        @test f(z) isa typeof(float(z))
        @test f(z) ≈ reference(z) rtol = 16 * eps(typeof(real(float(z))))
    end
    # `sinpi` and `cospi` overflow here although the derivative still fits
    for z in (226.0im, 0.5 + 226.0im, -226.0im, 227.0im, 15.0f0im)
        @test isfinite(f(z))
        @test f(z) isa typeof(z)
        @test f(z) ≈ reference(z) rtol = 16 * eps(typeof(real(z)))
    end
    # exact complex parts
    @test Symbolics.dsinc(complex(typemax(Int64) // 3, Int64(0) // 1), 2) ≈
        reference(complex(big(typemax(Int64)) // 3, 0)) rtol = 1.0e-14
    @test f(0.0 + 0.0im) ≈ -π^2 / 3
    @test isnan(f(complex(NaN, 0.0)))
end

@testset "sinc's second derivative next to large integers and half-integers" begin
    reference(x) = setprecision(BigFloat, 4096) do
        y = big(x.num) / big(x.den)
        s, c = sinpi(y), cospi(y)
        (-(big(π) * s) - 2 * (c - s / big(π) / y) / y) / y
    end
    ε = 1 // big(10)^90
    for x in (big(10)^100 - ε, big(10)^100 + 1 + ε, big(10)^100 + 1 // 2 - ε, 1 - ε)
        @test Symbolics.dsinc(x, 2) ≈ reference(x) rtol = 1.0e-60
    end
end

@testset "rational sinc derivatives do not depend on the BigFloat precision" begin
    # next to a zero of the first derivative, and of the sine and cosine
    for x in (3575741633 // 2500000000, typemax(Int64) // 2, (typemax(Int64) - 1) // typemax(Int64)), n in 1:3
        for y in (x, -x, complex(x, 1 // 3))
            @test setprecision(() -> Symbolics.dsinc(y, n), BigFloat, 24) === Symbolics.dsinc(y, n)
        end
    end
    @test Symbolics.dsinc(3575741633 // 2500000000, 1) ≈ 1.625100432580937e-10 atol = 4 * eps()
end

@testset "argument types are kept" begin
    for f in (heaviside, rect, tri, x -> Symbolics.dsinc(x, 2)), T in (Float16, Float32, Float64, BigFloat)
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

@testset "second derivative of sinc" begin
    d2 = d(d(sinc(t)))
    @test isequal(d2, d(cosc(t)))
    f = build_function(d2, t; expression = Val{false})
    @test f(0.0) ≈ f(0) ≈ -π^2 / 3
    @test at(d2, t => 0) ≈ -π^2 / 3
    # series and closed form against a high-precision reference
    reference(x) = setprecision(BigFloat, 512) do
        y = big(x)
        -big(π)^2 * sinpi(y) / (big(π) * y) - 2 * (cospi(y) - sinpi(y) / (big(π) * y)) / y^2
    end
    for x in (1.0e-12, 1.0e-4, 0.1, -0.3, 0.4999, 0.5, 1.0, 7.25)
        @test f(x) ≈ reference(x) rtol = 1.0e-13
        @test Symbolics.dsinc(big(x), 2) ≈ reference(x) rtol = 1.0e-60
    end
    @test Symbolics.dsinc(Inf, 2) == 0
end

@testset "higher derivatives of sinc" begin
    d3 = d(d(d(sinc(t))))
    @test build_function(d3, t; expression = Val{false})(1.0) ≈ π^2 - 6
    @test at(d3, t => 0) == 0
    # the Taylor series at high precision converges everywhere
    reference(x, n) = setprecision(BigFloat, 1024) do
        u = big(π) * big(x)
        big(π)^n * sum(
            (-1)^k * u^(2k - n) / factorial(big(2k - n)) / (2k + 1) for k in cld(n, 2):200
        )
    end
    ex = d3
    for n in 3:8
        f = build_function(ex, t; expression = Val{false})
        for x in (0.0, 1.0e-8, -0.3, 0.4, 0.4999, 0.5, 0.74, 0.75, 1.0, 2.5, -7.25)
            @test f(x) ≈ reference(x, n) rtol = 1.0e-11
            @test Symbolics.dsinc(big(x), n) ≈ reference(x, n) rtol = 1.0e-60
        end
        @test f(0.25f0) isa Float32
        @test f(Inf) == 0
        @test isnan(f(NaN))
        ex = d(ex)
    end
    @test_throws OverflowError d(Symbolics.dsinc(t, typemax(Int)))

    # the highest order, and narrow types whose intermediates do not fit
    dsinc = Symbolics.dsinc
    for x in (0.0, 0.4, 2.4999, 2.5, 12.5, -30.0)
        @test dsinc(x, 20) ≈ reference(x, 20) atol = 1.0e-11 * π^20 / 21
    end
    for T in (Float16, Float32)
        @test dsinc(T(0), 10) isa T
        @test dsinc(T(0), 10) ≈ T(-big(π)^10 / 11)
        @test dsinc(T(0), 11) === zero(T)
    end
    # above order 20, folded and generated, and in the Taylor branch
    ex = sinc(t)
    for _ in 1:21
        ex = d(ex)
    end
    @test reference(12.5, 21) ≈ big"-298534906.692738268843333" rtol = 1.0e-20
    @test at(ex, t => 12.5) ≈ reference(12.5, 21) rtol = 1.0e-12
    @test build_function(ex, t; expression = Val{false})(12.5) ≈ reference(12.5, 21) rtol = 1.0e-12
    for n in (21, 40, 100), x in (0.0, 0.4, 2.5, -3.0, 10.0, 0.5im)
        @test dsinc(x, n) ≈ reference(x, n) atol = 1.0e-12 * π^n / (n + 1)
    end
    # just past the switch from the series to the recurrence, which is unstable there
    for n in (21, 40, 100)
        @test dsinc(n / 8 + 0.01, n) ≈ reference(n / 8 + 0.01, n) rtol = 1.0e-12
    end
    @test dsinc(Float32(0.4), 21) isa Float32
    @test dsinc(Float32(0.4), 21) ≈ reference(0.4f0, 21) rtol = 1.0e-5
    @test dsinc(big(0.5), 21) ≈ reference(0.5, 21) rtol = 1.0e-60
    @test dsinc(0.0, 22) ≈ -π^22 / 23
    @test dsinc(nextfloat(0.0), 5) ≈ -big(π)^6 * nextfloat(0.0) / 7 atol = 2 * nextfloat(0.0)
    @test dsinc(complex(Inf, 1.0), 2) == dsinc(complex(-Inf, -1.0), 3) == 0
    @test isnan(dsinc(complex(Inf, Inf), 1)) && isnan(dsinc(complex(0.0, Inf), 1))
end

@testset "high-order sinc derivatives do not depend on the BigFloat precision" begin
    dsinc = Symbolics.dsinc
    # Leibniz rule for `sinpi(y) * (π * y)^-1`, independent of both branches of `dsinc`
    reference(x, n) = setprecision(BigFloat, 8192) do
        y = big(x)
        sum(
            binomial(big(n), k) * big(π)^(n - k - 1) * sinpi(y + (n - k) // 2) *
                (-1)^k * factorial(big(k)) / y^(k + 1) for k in 0:n
        )
    end
    cases = (
        (74.0, 600), (12.5, 21), (2.635, 21), (5.01, 40), (0.3, 100), (31.0, 100),
        (200.0, 600), (0.7, 2), (1.5, 5), (Int64(3), 30), (1.0 + 2.0im, 30),
    )
    for (x, n) in cases
        expected = reference(x, n)
        @test dsinc(x, n) ≈ expected rtol = 1.0e-12
        @test setprecision(() -> dsinc(x, n), BigFloat, 24) ≈ expected rtol = 1.0e-12
    end
    # both sides of the switch from the series to the recurrence at `|πx| = n + 1`
    for n in (1, 2, 5, 21, 100), side in (0.999, 1.001), direction in (1, cispi(0.25), im)
        x = side * (n + 1) / π * direction
        @test dsinc(x, n) ≈ reference(x, n) atol = 1.0e-13 * π^n / (n + 1) * cosh(π * imag(x))
    end
    # `π^n` overflows `Float64` here although the derivative fits
    @test dsinc(1000.0, 625) ≈ reference(1000.0, 625) rtol = 1.0e-12
    @test setprecision(() -> dsinc(1000.0, 625), BigFloat, 24) ≈ reference(1000.0, 625) rtol = 1.0e-12
    generated(n) = build_function(
        expand_derivatives(Differential(t, n)(sinc(t))), t; expression = Val{false}
    )
    # `π^n` and the complex sine fit on their own, their product does not
    for (x, n) in ((100.0im, 348), (200.0 + 100.0im, 350))
        expected = ComplexF64(reference(x, n))
        @test isfinite(expected)
        @test generated(n)(x) ≈ expected rtol = 1.0e-12
        @test at(expand_derivatives(Differential(t, n)(sinc(t))), t => x) ≈ expected rtol = 1.0e-12
    end
    # terms far below the leading one survive where `π^n` lifts them back into range
    for (x, n) in ((1.0e200, 600), (1.0e300, 1200))
        @test dsinc(x, n) ≈ reference(x, n) rtol = 1.0e-12
    end
    # results that do not fit
    @test dsinc(500.0im, 1) == complex(0.0, -Inf)
    @test dsinc(0.0, 1300) == Inf
    @test dsinc(0.0, 1301) == 0
    # dual numbers get the same range
    @test ForwardDiff.derivative(generated(625), 1000.0) ≈ reference(1000.0, 626) rtol = 1.0e-12
    @test ForwardDiff.derivative(generated(21), 1000.0) ≈ reference(1000.0, 22) rtol = 1.0e-12
end

@testset "first derivative of sinc at large imaginary arguments" begin
    f = build_function(d(sinc(t)), t; expression = Val{false})
    reference(y) = setprecision(BigFloat, 512) do
        b = big(y)
        -im * (cosh(big(π) * b) / b - sinh(big(π) * b) / (big(π) * b^2))
    end
    for y in (100.0, 115.0, 150.0, 225.0, 226.0, -226.0)
        @test isfinite(f(y * im))
        @test f(y * im) ≈ reference(y) rtol = 1.0e-12
        @test setprecision(() -> f(y * im), BigFloat, 64) == f(y * im)
    end
    @test isequal(d(d(sinc(t))), Symbolics.dsinc(t, 2))
    # the smaller component does not underflow
    small(z) = setprecision(() -> Float64(imag(cospi(big(z)) / big(z) - sinpi(big(z)) / (big(π) * big(z)^2))), BigFloat, 2048)
    for z in (1.0e200 + 100im, 1.0e200 + 200im, 1.0e200 + 290im, 1.0e200 + 300im)
        @test imag(f(z)) ≈ small(z) rtol = 1.0e-12
    end
end

@testset "first derivative of sinc on both sides of its switches" begin
    f = build_function(d(sinc(t)), t; expression = Val{false})
    reference(x) = setprecision(() -> Float64(cosc(big(x))), BigFloat, 512)
    for b in (0.5, 2 / π), x in (prevfloat(b), b, nextfloat(b), b - 0.01, b + 0.01)
        @test f(x) ≈ reference(x) rtol = 8 * eps()
        @test f(-x) == -f(x)
    end
end

@testset "nested dual numbers in the sinc derivatives" begin
    f = build_function(d(sinc(t)), t; expression = Val{false})
    derivative(g) = x -> ForwardDiff.derivative(g, x)
    f4 = derivative(derivative(derivative(f)))
    @test f4(0.0) ≈ π^4 / 5
    @test f4(0.1) ≈ Symbolics.dsinc(0.1, 4)
    @test f4(0.6) ≈ Symbolics.dsinc(0.6, 4)
end

@testset "exact complex arguments of the sinc second derivative" begin
    f = build_function(d(d(sinc(t))), t; expression = Val{false})
    m = Int64(2)^53 + 1
    # `sinpi(x)` is `π x sinc(x)`, so the second derivative at a nonzero integer is `-2 (-1)^m / m^2`
    @test f(complex(m, 0)) ≈ 2 / big(m)^2 rtol = 1.0e-14
    @test f(complex(-m, Int64(0))) ≈ 2 / big(m)^2 rtol = 1.0e-14
end

@testset "expanded pulse derivatives at exact extreme arguments" begin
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
    impulses = ((1 // 2, -1 // 2, 0.5, -0.5f0), (-1, 0, 1, UInt(0), UInt(1), Int64(-1) // Int64(1), -1.0))
    for (ex, xs) in zip(exs, (impulses[1], impulses[1], impulses[2], impulses[2]))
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
    for f in (heaviside, rect, tri, dirac, sinc, cosc)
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

@testset "sinc(::Num)" begin
    @test string(sinc(t)) == "sinc(t)"
    @test at(sinc(t), t => 0) == 1
    @test at(sinc(t), t => 0.5) ≈ 2 / π
    @test at(d(sinc(t)), t => 0) == 0
    @test build_function(sinc(t), t; expression = Val{false})(0.0) == 1
    # complex arguments still go through Base
    @test sinc(Complex(t, t)) isa Complex{Num}
end

@testset "derivatives" begin
    @test isequal(d(heaviside(t)), dirac(t))
    @test isequal(d(heaviside(2t - a)), 2dirac(2t - a))
    δ = Symbolics._dirac_at  # `δ(t, a, n)` is `dirac(t - a, n)`
    @test isequal(d(rect(t)), δ(t, -1 // 2, 0) - δ(t, 1 // 2, 0))
    @test isequal(d(d(rect(t))), δ(t, -1 // 2, 1) - δ(t, 1 // 2, 1))
    @test isequal(d(rect(a * t)), a * (δ(a * t, -1 // 2, 0) - δ(a * t, 1 // 2, 0)))
    @test isequal(d(tri(t)), Symbolics.dtri(t))
    @test isequal(d(d(tri(t))), δ(t, -1, 0) - 2dirac(t) + δ(t, 1, 0))
    for x in (-2.0, -1.5, -0.5, 0.25, 0.75, 1.5)
        @test at(d(tri(t)), t => x) ≈ (tri(x + 1.0e-6) - tri(x - 1.0e-6)) / 2.0e-6 atol = 1.0e-8
    end
    @test isequal(d(dirac(t)), dirac(t, 1))
    @test isequal(d(d(heaviside(t))), dirac(t, 1))
    @test isequal(d(dirac(t, 1)), dirac(t, 2))
    @test isequal(d(sinc(t)), Symbolics.dsinc(t, 1))
    @test isequal(d(sinc(a * t)), a * Symbolics.dsinc(a * t, 1))
    @test Symbolics.is_derivative(Symbolics.unwrap(d(diraccomb(t, T))))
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
    # without folding, an impulse at 0 stays symbolic
    @test isequal(substitute(dirac(t), t => 0), dirac(Num(0)))
end

@testset "build_function" begin
    exs = [heaviside(t), rect(t), tri(t), sinc(t), cosc(t)]
    fns = (heaviside, rect, tri, sinc, cosc)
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

# Both sides of an impulse are zero, so a registration would let a piecewise rewrite
# replace it by zero. They must stay opaque.
@testset "impulses are not registered discontinuities" begin
    for f in (dirac, diraccomb),
            g in (rootfunction, left_continuous_function, right_continuous_function)
        @test_throws MethodError g(f)
    end
end
