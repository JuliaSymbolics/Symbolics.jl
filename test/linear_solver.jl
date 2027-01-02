using Symbolics
using Symbolics: value, unwrap
import SymbolicUtils as SU
using LinearAlgebra
using SparseArrays: sparse
using Test

@variables t p(t) x y(t)
D = Differential(t)

# Test division by zero gives a NaN
# https://github.com/JuliaSymbolics/Symbolics.jl/issues/1540
@test value(Symbolics.symbolic_linear_solve((x ~ 0), y)) === NaN

expr = x * p + y * (1 - p) ~ 0
sol = Symbolics.symbolic_linear_solve(expr, p)
@test sol isa Num
@test isequal(sol, y / (y - x))
a, b, islinear = Symbolics.linear_expansion(expr, p)
@test eltype((a, b)) <: Num
@test isequal((a, b, islinear), (-(x - y), -y, true))
@test isequal(unwrap_const(unwrap(Symbolics.symbolic_linear_solve(x * p ~ 0, p))), 0)
@test_throws Any Symbolics.symbolic_linear_solve(1 / x + p * p / x ~ 0, p)
@test isequal(Symbolics.symbolic_linear_solve(x * y ~ p, x), p / y)
@test isequal(Symbolics.symbolic_linear_solve(x * -y ~ p, y), -p / x)
@test isequal(Symbolics.symbolic_linear_solve(x * y ~ p, p), x * y)
@test isequal(Symbolics.symbolic_linear_solve(x^2 * y ~ p, y), p / x^2)
@test isequal(Symbolics.symbolic_linear_solve(x^2 * y ~ p, p), x^2 * y)
@test_throws Any Symbolics.symbolic_linear_solve(x^2 * y - sin(p) ~ p, p)
@test Symbolics.symbolic_linear_solve(x^2 * y - sin(p) ~ p, p, check = false) === nothing
@test_throws Any Symbolics.symbolic_linear_solve(t * D(x) ~ y, t)
@test isequal(Symbolics.symbolic_linear_solve(t * D(x) ~ y, D(x)), y / t)
@test isequal(Symbolics.symbolic_linear_solve([t * D(x) ~ y], [D(x)]), [y / t])
@test isequal(Symbolics.symbolic_linear_solve(t * D(x) ~ y, y), t * D(x))
Dx = D(x)
expr = Dx * x + Dx * t - 2 // 3 * x + y * Dx
a, b, islinear = Symbolics.linear_expansion(expr, x)
@test iszero(expand(a * x + b - expr))
@test isequal(Symbolics.symbolic_linear_solve(expr ~ Dx, Dx), (-2 // 3 * x) / (1 - t - x - y))
@test isequal(Symbolics.symbolic_linear_solve(expr ~ Dx, x), (t * Dx + y * Dx - Dx) / ((2 // 3) - Dx))

exprs = [
    3 // 2 * x + 2y + 10
    7x + 3y - 8
]
xs = [x, y]
A, b, islinear = Symbolics.linear_expansion(exprs, xs)
@test islinear
@test isequal(unwrap_const.(unwrap.(A)), [3 // 2 2; 7 3])
@test isequal(unwrap_const.(unwrap.(b)), [10; -8])

@variables x y z
eqs = [
    2 // 1 * x + y - z ~ 2 // 1
    2 // 1 + y - z ~ 3 // 1 * x
    2 // 1 + y - 2z ~ 3 // 1 * z
]
@test unwrap_const.(unwrap.([2 1 -1; -3 1 -1; 0 1 -5] * Symbolics.symbolic_linear_solve(eqs, [x, y, z]))) ≈ [2; -2; -2]
@test isequal(Symbolics.symbolic_linear_solve(2 // 1 * x + y - 2 // 1 * z ~ 9 // 1 * x, 1 // 1 * x), (y - 2 // 1 * z) / 7)
@test isequal(Symbolics.symbolic_linear_solve(x + y ~ 0, x), Symbolics.symbolic_linear_solve([x + y ~ 0], x))
@test isequal(Symbolics.symbolic_linear_solve([x + y ~ 0], [x]), Symbolics.symbolic_linear_solve(x + y ~ 0, [x]))
@test isequal(Symbolics.symbolic_linear_solve(2x / z + sin(z), x), sin(z) / (-2 / z))

@testset "linear_expansion with array variables" begin
    @variables x[1:2] y[1:2] z(..)
    @test !Symbolics.linear_expansion(z(x) + x[1], x[1])[3]
    @test !Symbolics.linear_expansion(z(x[1]) + x[1], x[1])[3]
    a, b, islin = Symbolics.linear_expansion(z(x[2]) + x[1], x[1])
    @test islin && isequal(value(a), 1) && isequal(value(b), z(x[2]))
    a, b, islin = Symbolics.linear_expansion((x + x)[1], x[1])
    @test islin && isequal(value(a), 2) && isequal(value(b), 0)
    a, b, islin = Symbolics.linear_expansion(y[1], x[1])
    @test islin && isequal(value(a), 0) && isequal(value(b), y[1])
    @test !Symbolics.linear_expansion(z([x...]), x[1])[3]
    @test !Symbolics.linear_expansion(z(collect(Symbolics.unwrap(x))), x[1])[3]
    @test !Symbolics.linear_expansion(z([x, 2x]), x[1])[3]

    @variables x[0:2]
    a, b, islin = Symbolics.linear_expansion(x[0] - z(x[1]), z(x[1]))
    @test islin && isequal(a, -1) && isequal(b, x[0])

    @variables x::Vector{Real}
    a, b, islin = Symbolics.linear_expansion(x[0] - z(x[1]), z(x[1]))
    @test islin && isequal(a, -1) && isequal(b, x[0])

    @variables x y
    @test !Symbolics.linear_expansion(x + z([x, y]), y)[3]
end

@testset "linear_expansion of ifelse" begin
    @variables p
    a, b, islin = Symbolics.linear_expansion(ifelse(p < 1, 2p + 1, 3p + 2), p)
    @test islin
    @test isequal(a, ifelse(p < 1, 2, 3))
    @test isequal(b, ifelse(p < 1, 1, 2))

    a, b, islin = Symbolics.linear_expansion(ifelse(p < 1, 2p, 3p), p)
    @test islin
    @test isequal(a, ifelse(p < 1, 2, 3))
    @test isequal(b, 0)

    a, b, islin = Symbolics.linear_expansion(ifelse(p < 1, 2p, 2p + 1), p)
    @test islin
    @test isequal(a, 2)
    @test isequal(b, ifelse(p < 1, 0, 1))

    @test !Symbolics.linear_expansion(ifelse(p < 1, p^2, 2p), p)[3]
    @test !Symbolics.linear_expansion(ifelse(p < 1, 2p, p^2), p)[3]

    @testset "Strict mode" begin
        lex = Symbolics.LinearExpander(p; strict = true)
        @test !lex(ifelse(p < 1, 1, 2))[3]
    end
end

@testset "`linear_expansion` of `LinearAlgebra.dot`" begin
    @variables a b c d
    arr1 = Symbolics.SConst([a, b])
    arr2 = Symbolics.SConst([c, d])
    ex = dot(Symbolics.SConst([arr1, arr2]), [[1, 2], [3, 4]])
    @test isequal(
        Symbolics.scalarize(Symbolics.linear_expansion(ex, a)),
        (Symbolics.SConst(1), 2b + dot(arr2, [3, 4]), true)
    )
    @test isequal(
        Symbolics.scalarize(Symbolics.linear_expansion(ex, b)),
        (Symbolics.SConst(2), a + dot(arr2, [3, 4]), true)
    )
    @test isequal(
        Symbolics.scalarize(Symbolics.linear_expansion(ex, c)),
        (Symbolics.SConst(3), 4d + dot(arr1, [1, 2]), true)
    )
    @test isequal(
        Symbolics.scalarize(Symbolics.linear_expansion(ex, d)),
        (Symbolics.SConst(4), 3c + dot(arr1, [1, 2]), true)
    )
end

@testset "`linear_expansion` of multiplication when multiplicand is singular" begin
    @variables x y

    ex = y * (3 * (x + y) - 3x)
    @test SU.query(isequal(x), unwrap(ex))
    @test isequal(expand(ex), 3y^2)
    a, b, islin = Symbolics.linear_expansion(ex, x)
    @test isequal(a, 0)
    @test isequal(b, 3y^2)
    @test islin

    # Also test case when expression itself is not singular, but a term is
    ex = y * (3 * (x + y) - 3x) * (x + 3)
    @test isequal(expand(ex), 3y^2 * x + 9y^2)
    a, b, islin = Symbolics.linear_expansion(ex, x)
    @test isequal(a, 3y^2)
    @test isequal(b, 9y^2)
    @test islin
end

@testset "`linear_expansion` remainder is free of `x` inside opaque calls" begin
    @variables x h w c g(..)
    ex = g(-h * x + ifelse(c > 0, h * x, h * x) + w)
    a, b, islin = Symbolics.linear_expansion(ex, x)
    @test islin
    @test iszero(a)
    @test isequal(b, g(w))
    @test !SU.query(isequal(unwrap(x)), unwrap(b))
end

matmulwrapper(a, b) = a * b
@register_array_symbolic matmulwrapper(a::AbstractMatrix{Real}, b::AbstractVector{Real}) begin
    size = size(b)
    eltype = eltype(a)
    ndims = 1
end

@testset "`linear_expansion` with `@register_array_symbolic`" begin
    @variables x[1:3] p[1:3, 1:3]
    ex = matmulwrapper(p, x)
    @test !Symbolics.linear_expansion(ex[1], x[1])[3]
end

@testset "array `linear_expansion` is linear in all of `xs` jointly" begin
    @variables a b c u[1:2]
    eqs = [a * b ~ 2, a + b ~ 3]
    @test !Symbolics.linear_expansion(eqs, [a, b])[3]
    @test !Symbolics.linear_expansion(eqs, [b, a])[3]
    @test_throws AssertionError Symbolics.symbolic_linear_solve(eqs, [a, b])
    @test Symbolics.symbolic_linear_solve(eqs, [a, b]; check = false) === nothing
    @test !Symbolics.linear_expansion([(a + 1) * (b + 2)], [a, b])[3]
    @test !Symbolics.linear_expansion([a / b], [a, b])[3]
    @test !Symbolics.linear_expansion([a * sin(b)], [a, b])[3]
    @test !Symbolics.linear_expansion([a * c + b], [a, b, c])[3]
    @test !Symbolics.linear_expansion([u[1] * u[2]], [u[1], u[2]])[3]
    @test !Symbolics.linear_expansion([u[1] * u[2]], u)[3]
    @test !Symbolics.linear_expansion([a * sum(u)], [a, u[1]])[3]

    # Products with symbols that are not in `xs` are still linear
    A, bvec, islin = Symbolics.linear_expansion([a * c + b ~ 1, a - c * b ~ 0], [a, b])
    @test islin
    @test isequal(A, [-c -1; -1 c])
    @test isequal(unwrap_const.(bvec), [1, 0])
    A, bvec, islin = Symbolics.linear_expansion([a * u[2] + u[1]], [a, u[1]])
    @test islin
    @test isequal(A, [u[2] 1])
    @test isequal(unwrap_const.(bvec), [0])
end

@testset "array `linear_expansion` returns no `#undef` entries" begin
    @variables a b
    A, bvec, islin = Symbolics.linear_expansion([2a + 1 ~ 0, a * b ~ 0, b ~ 0], [a, b])
    @test !islin
    @test all(isassigned(A, i) for i in eachindex(A))
    @test all(isassigned(bvec, i) for i in eachindex(bvec))
    @test isequal(unwrap_const.(A[:, 1]), [-2, 0, 0])
    @test isequal(bvec, [-1, -a * b, -b])

    A, bvec, islin = Symbolics.linear_expansion([a + 1 ~ 0, a * b ~ 0], [a, b])
    @test !islin
    @test all(isassigned(A, i) for i in eachindex(A))
    @test all(isassigned(bvec, i) for i in eachindex(bvec))
    @test isequal(unwrap_const.(A), [-1 0; 0 0])
    @test isequal(bvec, [-1, -a * b])
end

@testset "array `linear_expansion` with `get_linear_expander_of`" begin
    @variables a b

    # A user-maintained cache of expanders, keyed by unwrapped variable.
    lexes = Dict{Symbolics.SymbolicT, Symbolics.LinearExpander}()
    get_lex_of = let lexes = lexes
        function get_lex_of(x)
            return get!(() -> Symbolics.LinearExpander(unwrap(x)), lexes, unwrap(x))
        end
    end

    A, bvec, islin = Symbolics.linear_expansion(
        [3 // 2 * a + 2b + 10, 7a + 3b - 8], [a, b]; get_linear_expander_of = get_lex_of
    )
    @test islin
    @test isequal(unwrap_const.(unwrap.(A)), [3 // 2 2; 7 3])
    @test isequal(unwrap_const.(unwrap.(bvec)), [10; -8])

    # The cached expanders are reused on subsequent calls.
    @test length(lexes) == 2
    @test !Symbolics.linear_expansion(
        [a * b ~ 1, a + b ~ 2], [a, b]; get_linear_expander_of = get_lex_of
    )[3]
    @test length(lexes) == 2
end

@testset "charpoly" begin
    @variables a b c d e f g h λ
    @variables z1::Complex z2::Complex

    # Non-square matrix throws DimensionMismatch
    @test_throws DimensionMismatch Symbolics.charpoly([a b c; d e f])
    @test_throws DimensionMismatch Symbolics.charpoly([a b c; d e f], λ)

    # 0x0 and 1x1 edge cases for Num, SymbolicT, Complex{Num}
    A0_num = Matrix{Num}(undef, 0, 0)
    c0_num = @inferred Symbolics.charpoly(A0_num)
    @test c0_num isa Vector{Num}
    @test length(c0_num) == 1 && isequal(c0_num[1], 1)
    @test isequal(@inferred(Symbolics.charpoly(A0_num, λ)), 1)

    A0_sym = Matrix{Symbolics.SymbolicT}(undef, 0, 0)
    c0_sym = @inferred Symbolics.charpoly(A0_sym)
    @test c0_sym isa Vector{Symbolics.SymbolicT}
    @test length(c0_sym) == 1 && isequal(c0_sym[1], Symbolics.COMMON_ONE)
    @test isequal(@inferred(Symbolics.charpoly(A0_sym, unwrap(λ))), Symbolics.COMMON_ONE)

    A0_c = Matrix{Complex{Num}}(undef, 0, 0)
    c0_c = @inferred Symbolics.charpoly(A0_c)
    @test c0_c isa Vector{Complex{Num}}
    @test length(c0_c) == 1 && isequal(c0_c[1], Complex{Num}(1, 0))
    @test isequal(@inferred(Symbolics.charpoly(A0_c, λ)), Complex{Num}(1, 0))

    A1_num = reshape(Num[a], 1, 1)
    c1_num = @inferred Symbolics.charpoly(A1_num)
    @test c1_num isa Vector{Num}
    @test isequal(c1_num, Num[-a, 1])
    @test iszero(expand(@inferred(Symbolics.charpoly(A1_num, λ)) - (λ - a)))

    A1_sym = reshape(Symbolics.SymbolicT[unwrap(a)], 1, 1)
    c1_sym = @inferred Symbolics.charpoly(A1_sym)
    @test c1_sym isa Vector{Symbolics.SymbolicT}
    @test isequal(c1_sym, Symbolics.SymbolicT[-unwrap(a), Symbolics.COMMON_ONE])
    @test SU._iszero(expand(@inferred(Symbolics.charpoly(A1_sym, unwrap(λ))) - (unwrap(λ) - unwrap(a))))
    @test @inferred(Symbolics.charpoly(A1_sym, λ)) isa Num
    @test @inferred(Symbolics.charpoly(A1_sym, 2)) isa Symbolics.SymbolicT

    A1_c = reshape(Complex{Num}[a + b * im], 1, 1)
    c1_c = @inferred Symbolics.charpoly(A1_c)
    @test c1_c isa Vector{Complex{Num}}
    @test isequal(c1_c[1], -(a + b * im)) && isequal(c1_c[2], Complex{Num}(1, 0))
    @test isequal(
        expand(real(@inferred(Symbolics.charpoly(A1_c, λ)) - (λ - (a + b * im)))), 0
    )
    @test isequal(
        expand(imag(Symbolics.charpoly(A1_c, λ) - (λ - (a + b * im)))), 0
    )

    # 2x2 symbolic matrix (including zero diagonal / zero pivots)
    H2 = Num[0 a; b 0]
    cH2 = @inferred Symbolics.charpoly(H2)
    @test isequal(expand.(cH2), Num[-a * b, 0, 1])
    @test iszero(expand(@inferred(Symbolics.charpoly(H2, λ)) - (λ^2 - a * b)))
    @test isequal(expand(@inferred(Symbolics.charpoly(H2, 0))), -a * b)

    A2 = Num[a b; c d]
    cA2 = @inferred Symbolics.charpoly(A2)
    @test iszero(expand(cA2[1] - (a * d - b * c)))
    @test iszero(expand(cA2[2] - (-(a + d))))
    @test isequal(cA2[3], 1)
    @test iszero(expand(Symbolics.charpoly(A2, λ) - det(λ * I - A2)))

    # Singular 3x3 matrix has zero constant term and zero pivots
    S3 = Num[0 a 2a; 0 0 0; 0 b 2b]
    cS3 = @inferred Symbolics.charpoly(S3)
    @test iszero(expand(cS3[1]))
    @test iszero(expand(cS3[2]))
    @test iszero(expand(cS3[3] + 2b))
    @test isequal(cS3[4], 1)

    # Companion matrices: analytic characteristic polynomial
    C3 = Num[0 0 -a; 1 0 -b; 0 1 -c]
    cC3 = @inferred Symbolics.charpoly(C3)
    @test all(iszero.(expand.(cC3 .- Num[a, b, c, 1])))
    @test iszero(expand(Symbolics.charpoly(C3, λ) - (a + b * λ + c * λ^2 + λ^3)))

    C4 = Num[0 0 0 -a; 1 0 0 -b; 0 1 0 -c; 0 0 1 -d]
    cC4 = @inferred Symbolics.charpoly(C4)
    @test all(iszero.(expand.(cC4 .- Num[a, b, c, d, 1])))

    C5 = Num[0 0 0 0 -a; 1 0 0 0 -b; 0 1 0 0 -c; 0 0 1 0 -d; 0 0 0 1 -e]
    cC5 = @inferred Symbolics.charpoly(C5)
    @test all(iszero.(expand.(cC5 .- Num[a, b, c, d, e, 1])))

    # Cayley-Hamilton theorem: sum(c[k+1] * A^k) == 0 for 2x2, 3x3, 4x4
    for M in (
            Num[a b; c d],
            Num[a 1 0; b c 1; 0 d e],
            Num[0 a 0 b; c 0 d 0; 0 e 0 f; g 0 h 0],
        )
        cs = Symbolics.charpoly(M)
        n = size(M, 1)
        ch = cs[1] * Matrix{Num}(I, n, n)
        Mp = Matrix{Num}(I, n, n)
        for k in 1:n
            Mp = Mp * M
            ch = ch .+ cs[k + 1] .* Mp
        end
        @test all(iszero.(expand.(ch)))
    end

    # 3x3 and 4x4 and 5x5 numerical comparison against LinearAlgebra.det and eigvals
    M3 = Num[a b c; d e f; g h a + b]
    p3_λ = Symbolics.charpoly(M3, λ)
    vals = Dict(a => 1.3, b => -0.7, c => 2.1, d => 0.5, e => -1.8, f => 0.9, g => -2.2, h => 1.1)
    M3_num = Float64[unwrap_const(unwrap(substitute(M3[i, j], vals))) for i in 1:3, j in 1:3]
    for λ_val in (-3.1, 0.0, 0.75, 4.2)
        p_val = unwrap_const(unwrap(substitute(p3_λ, merge(vals, Dict(λ => λ_val)))))
        @test isapprox(p_val, det(λ_val * I - M3_num); rtol = 1.0e-12, atol = 1.0e-12)
    end
    for ev in eigvals(M3_num)
        c3_num = ComplexF64[unwrap_const(unwrap(substitute(ci, vals))) for ci in Symbolics.charpoly(M3)]
        ev_poly = sum(c3_num[k + 1] * ev^k for k in 0:3)
        @test abs(ev_poly) < 1.0e-11
    end

    # 5x5 symbolic matrix numerical check (with zero diagonal entries)
    M5 = Num[
        0 a 0 b c
        d 0 e 0 f
        0 g 0 h a
        b 0 c 0 d
        e f 0 g 0
    ]
    c5 = @inferred Symbolics.charpoly(M5)
    M5_num = Float64[unwrap_const(unwrap(substitute(M5[i, j], vals))) for i in 1:5, j in 1:5]
    c5_num = Float64[unwrap_const(unwrap(substitute(ci, vals))) for ci in c5]
    for λ_val in (-2.5, 0.0, 1.7)
        @test isapprox(
            sum(c5_num[k + 1] * λ_val^k for k in 0:5),
            det(λ_val * I - M5_num);
            rtol = 1.0e-11, atol = 1.0e-11,
        )
    end
    for ev in eigvals(M5_num)
        @test abs(sum(c5_num[k + 1] * ev^k for k in 0:5)) < 1.0e-10
    end

    # Complex{Num} matrix (Hermitian and general) + complex evaluation + Cayley-Hamilton
    Hc = Complex{Num}[a b + c * im; b - c * im -a]
    cHc = @inferred Symbolics.charpoly(Hc)
    @test cHc isa Vector{Complex{Num}}
    @test iszero(expand(real(cHc[1]) - (-a^2 - b^2 - c^2)))
    @test iszero(expand(imag(cHc[1])))
    @test iszero(expand(real(cHc[2]))) && iszero(expand(imag(cHc[2])))
    @test isequal(cHc[3], Complex{Num}(1, 0))
    pHc = @inferred Symbolics.charpoly(Hc, λ)
    @test pHc isa Complex{Num}
    @test iszero(expand(real(pHc) - (λ^2 - a^2 - b^2 - c^2)))
    @test iszero(expand(imag(pHc)))

    # 3x3 non-Hermitian Complex{Num} matrix: Cayley-Hamilton and numerical check
    Ac3 = Complex{Num}[
        a + b * im   c        0
        0            d * im   e + f * im
        g - h * im   0        a - d * im
    ]
    cAc3 = @inferred Symbolics.charpoly(Ac3)
    @test cAc3 isa Vector{Complex{Num}}
    # Cayley-Hamilton
    ch3 = cAc3[1] * Matrix{Complex{Num}}(I, 3, 3)
    Ap = Matrix{Complex{Num}}(I, 3, 3)
    for k in 1:3
        Ap = Ap * Ac3
        ch3 = ch3 .+ cAc3[k + 1] .* Ap
    end
    @test all(x -> iszero(expand(real(x))) && iszero(expand(imag(x))), ch3)

    # Complex evaluation point for both Complex{Num} and Num matrices
    pAc3_z = @inferred Symbolics.charpoly(Ac3, z1)
    @test pAc3_z isa Complex{Num}
    pA2_z = @inferred Symbolics.charpoly(A2, z1)
    @test pA2_z isa Complex{Num}
    Ac3_num = ComplexF64[
        complex(
            unwrap_const(unwrap(substitute(real(Ac3[i, j]), vals))),
            unwrap_const(unwrap(substitute(imag(Ac3[i, j]), vals))),
        )
            for i in 1:3, j in 1:3
    ]
    z_val = 1.2 - 0.8im
    z_rules = merge(vals, Dict(real(z1) => real(z_val), imag(z1) => imag(z_val)))
    p_eval = complex(
        unwrap_const(unwrap(substitute(real(pAc3_z), z_rules))),
        unwrap_const(unwrap(substitute(imag(pAc3_z), z_rules))),
    )
    @test isapprox(p_eval, det(z_val * I - Ac3_num); rtol = 1.0e-11, atol = 1.0e-11)

    # SymbolicT 3x3 matrix and view / Transpose inputs
    C3_sym = unwrap.(C3)
    cC3_sym = @inferred Symbolics.charpoly(C3_sym)
    @test cC3_sym isa Vector{Symbolics.SymbolicT}
    @test all(iszero.(expand.(Num.(cC3_sym) .- Num[a, b, c, 1])))
    @test all(iszero.(expand.(Symbolics.charpoly(transpose(A2)) .- cA2)))
    @test all(iszero.(expand.(Symbolics.charpoly(@view C3[1:2, 1:2]) .- Symbolics.charpoly(C3[1:2, 1:2]))))

    # Unsupported evaluation variable throws MethodError (not StackOverflowError)
    @test_throws MethodError Symbolics.charpoly(A2, :λ)

    # Heterogeneous Union{Num, SymbolicT} matrix with complex evaluation
    M_mixed = Union{Num, Symbolics.SymbolicT}[a unwrap(b); unwrap(c) d]
    p_mixed = Symbolics.charpoly(M_mixed, 1 + 2im)
    @test p_mixed isa Complex{Num}
    p_ref = Symbolics.charpoly(A2, 1 + 2im)
    @test iszero(expand(real(p_mixed - p_ref))) && iszero(expand(imag(p_mixed - p_ref)))

    # Signed float zeros do not leak as -0.0 in 1x1 or 2x2 charpoly
    c_zero1 = Symbolics.charpoly(reshape(Num[0.0], 1, 1))
    @test isequal(c_zero1, Num[0, 1])
    c_zero1_c = Symbolics.charpoly(reshape(Complex{Num}[Complex{Num}(0.0, 0.0)], 1, 1))
    @test isequal(c_zero1_c, Complex{Num}[Complex{Num}(0, 0), Complex{Num}(1, 0)])
    c_zero2 = Symbolics.charpoly(Num[0.0 0.0; 0.0 0.0])
    @test isequal(c_zero2, Num[0, 0, 1])
end

@testset "rref, rank, and nullspace" begin
    @variables a b c d x y

    # Helper to verify nullspace properties symbolically and numerically
    function check_nullspace_exact(A, N)
        AN = A * N
        for v in AN
            if v isa Complex{Num}
                @test iszero(SU.simplify_fractions(expand(real(v))))
                @test iszero(SU.simplify_fractions(expand(imag(v))))
            else
                @test iszero(SU.simplify_fractions(expand(v)))
            end
        end
    end

    # Empty matrices: 0x0, 0x3, 3x0
    for (m, n) in ((0, 0), (0, 3), (3, 0))
        A_num = Matrix{Num}(undef, m, n)
        R, pivs, assumed = @inferred Symbolics.rref(A_num)
        @test R isa Matrix{Num} && size(R) == (m, n)
        @test isempty(pivs) && isempty(assumed)
        @test @inferred(rank(A_num)) == 0
        N = @inferred nullspace(A_num)
        @test N isa Matrix{Num} && size(N) == (n, n)
        @test rank(A_num) + size(N, 2) == n
        if n > 0
            @test isequal(N, Matrix{Num}(I, n, n))
        end

        A_c = Matrix{Complex{Num}}(undef, m, n)
        Rc, pivsc, assumedc = @inferred Symbolics.rref(A_c)
        @test Rc isa Matrix{Complex{Num}} && size(Rc) == (m, n)
        @test isempty(pivsc) && isempty(assumedc)
        @test @inferred(rank(A_c)) == 0
        Nc = @inferred nullspace(A_c)
        @test Nc isa Matrix{Complex{Num}} && size(Nc) == (n, n)

        A_s = Matrix{Symbolics.SymbolicT}(undef, m, n)
        Rs, pivss, assumeds = @inferred Symbolics.rref(A_s)
        @test Rs isa Matrix{Symbolics.SymbolicT} && size(Rs) == (m, n)
        @test isempty(pivss) && isempty(assumeds)
        @test @inferred(rank(A_s)) == 0
        Ns = @inferred nullspace(A_s)
        @test Ns isa Matrix{Symbolics.SymbolicT} && size(Ns) == (n, n)
    end

    # 1x1 zero and nonzero
    Z1 = reshape(Num[0], 1, 1)
    Rz1, pz1, az1 = @inferred Symbolics.rref(Z1)
    @test isequal(Rz1, Z1) && isempty(pz1) && isempty(az1)
    @test @inferred(rank(Z1)) == 0
    Nz1 = @inferred nullspace(Z1)
    @test size(Nz1) == (1, 1) && isequal(Nz1[1, 1], 1)

    NZ1 = reshape(Num[a], 1, 1)
    Rnz1, pnz1, anz1 = @inferred Symbolics.rref(NZ1)
    @test isequal(Rnz1, reshape(Num[1], 1, 1))
    @test pnz1 == [1]
    @test length(anz1) == 1 && isequal(anz1[1], a)
    @test @inferred(rank(NZ1)) == 1
    Nnz1 = @inferred nullspace(NZ1)
    @test size(Nnz1) == (1, 0)

    # Constant pivots omitted from assumed_nonzero, deduplication with isequal
    A_const = Num[2 4 6; 1 2 3]
    Rc_num, pc_num, ac_num = @inferred Symbolics.rref(A_const)
    @test pc_num == [1]
    @test isempty(ac_num)
    @test isequal(Rc_num, Num[1 2 3; 0 0 0])
    @test rank(A_const) == 1

    A_dedup = Num[a 0; 0 a]
    Rd, pd, ad = @inferred Symbolics.rref(A_dedup)
    @test isequal(Rd, Num[1 0; 0 1])
    @test pd == [1, 2]
    @test length(ad) == 1 && isequal(ad[1], a)

    # Expression-size pivoting prefers constant 1 over larger symbolic pivot
    A_piv = Num[a + b + c  d; 1  x]
    Rpiv, ppiv, apiv = @inferred Symbolics.rref(A_piv)
    @test ppiv == [1, 2]
    @test !any(p -> isequal(p, a + b + c), apiv)

    # Rank-deficient symbolic 3x3 (row 3 = x * row 1 + y * row 2)
    A_def3 = Num[
        a  b  c
        d  x  y
        x * a + y * d  x * b + y * x  x * c + y * y
    ]
    R3, p3, a3 = @inferred Symbolics.rref(A_def3; simplify = true)
    @test p3 == [1, 2]
    @test @inferred(rank(A_def3)) == 2
    @test all(iszero, R3[3, :])
    N3 = @inferred nullspace(A_def3)
    @test size(N3) == (3, 1)
    @test rank(A_def3) + size(N3, 2) == 3
    check_nullspace_exact(A_def3, N3)

    # Hidden polynomial zero in column detection (Add, Mul, Pow, Complex{Num})
    z0 = (x + y)^2 - x^2 - 2x * y - y^2
    A_poly0 = Num[1  a; 1  a + ((a + b)^2 - a^2 - 2a * b - b^2)]
    @test rank(A_poly0) == 1
    N_poly0 = nullspace(A_poly0)
    @test size(N_poly0) == (2, 1)
    check_nullspace_exact(A_poly0, N_poly0)

    @test rank(Num[1 a; 0 b * z0]) == 1
    @test rank(Num[1 a; 0 z0^2]) == 1
    @test rank(Complex{Num}[1 a; 0 (a + b * im) * z0]) == 1

    # Heterogeneous Union{Num, SymbolicT} matrix
    M_mixed_rref = Union{Num, Symbolics.SymbolicT}[a unwrap(b); unwrap(c) d]
    @test rank(M_mixed_rref) == 2

    # Signed float zeros are canonicalized in R and assumed_nonzero deduplication
    R_sz, p_sz, a_sz = Symbolics.rref(Num[1.0 -0.0; -0.0 2.0])
    @test p_sz == [1, 2] && isempty(a_sz)
    @test isequal(R_sz, Num[1 0; 0 1])
    _, p_csz, a_csz = Symbolics.rref(Complex{Num}[Complex{Num}(a, -0.0) 0; 0 Complex{Num}(a, 0.0)])
    @test p_csz == [1, 2] && length(a_csz) == 1

    # Explicit atol/rtol/tol keywords on rank and nullspace
    A_rank1 = Num[a b; 2a 2b]
    @test rank(A_rank1; atol = 0) == 1
    @test rank(A_rank1; atol = 0.0, rtol = 0.0) == 1
    @test size(nullspace(A_rank1; atol = 0)) == (2, 1)
    @test size(nullspace(A_rank1; atol = 0.0, rtol = 0.0)) == (2, 1)
    @test_throws ArgumentError rank(A_rank1; atol = 1.0e-8)
    @test_throws ArgumentError rank(A_rank1; rtol = 1.0e-8)
    @test_throws ArgumentError nullspace(A_rank1; atol = 1.0e-8)
    @test_throws ArgumentError nullspace(A_rank1; rtol = 1.0e-8)
    @test rank(sparse(A_rank1); tol = 0) == 1
    @test_throws ArgumentError rank(sparse(A_rank1); tol = 1.0e-8)

    # Underdetermined (2x4) symbolic matrix
    A_under = Num[
        1  a  0  b
        0  1  c  d
    ]
    Ru, pu, au = @inferred Symbolics.rref(A_under)
    @test pu == [1, 2]
    @test isempty(au)
    @test rank(A_under) == 2
    Nu = @inferred nullspace(A_under)
    @test size(Nu) == (4, 2)
    @test rank(A_under) + size(Nu, 2) == 4
    check_nullspace_exact(A_under, Nu)

    # Overdetermined (4x2) symbolic matrix (rank 2 and rank 1)
    A_over2 = Num[
        a  0
        0  b
        a  b
        2a  3b
    ]
    @test rank(A_over2) == 2
    @test size(nullspace(A_over2)) == (2, 0)

    A_over1 = Num[
        a   b
        2a  2b
        x * a  x * b
        0   0
    ]
    @test rank(A_over1) == 1
    No1 = @inferred nullspace(A_over1)
    @test size(No1) == (2, 1)
    check_nullspace_exact(A_over1, No1)

    # simplify = true cleans fractional entries
    A_frac = Num[a - 1  a^2 - 1]
    R_simp, p_simp, _ = @inferred Symbolics.rref(A_frac; simplify = true)
    @test p_simp == [1]
    @test iszero(expand(R_simp[1, 2] - (a + 1)))

    # SymbolicT matrix
    A_sym = unwrap.(A_under)
    Rs, ps, as = @inferred Symbolics.rref(A_sym)
    @test Rs isa Matrix{Symbolics.SymbolicT}
    @test ps == [1, 2] && isempty(as)
    @test @inferred(rank(A_sym)) == 2
    Ns = @inferred nullspace(A_sym)
    @test Ns isa Matrix{Symbolics.SymbolicT} && size(Ns) == (4, 2)
    check_nullspace_exact(A_under, Num.(Ns))

    # Complex{Num} matrices: full rank, rank-deficient with complex pivots, rectangular
    Ac_def = Complex{Num}[
        a + b * im   c + d * im   (a + b * im) * x + (c + d * im) * y
        c - d * im   a - b * im   (c - d * im) * x + (a - b * im) * y
        (a + b * im) * (1 + im)  (c + d * im) * (1 + im)  ((a + b * im) * x + (c + d * im) * y) * (1 + im)
    ]
    Rc_def, pc_def, ac_def = @inferred Symbolics.rref(Ac_def; simplify = true)
    @test Rc_def isa Matrix{Complex{Num}}
    @test pc_def == [1, 2]
    @test !isempty(ac_def)
    @test @inferred(rank(Ac_def)) == 2
    Nc_def = @inferred nullspace(Ac_def)
    @test Nc_def isa Matrix{Complex{Num}}
    @test size(Nc_def) == (3, 1)
    @test rank(Ac_def) + size(Nc_def, 2) == 3
    check_nullspace_exact(Ac_def, Nc_def)

    # SparseMatrixCSC and Transpose/SubArray (no method ambiguity with SparseArrays/LinearAlgebra)
    A_sp = sparse(A_def3)
    @test @inferred(rank(A_sp)) == 2
    @test size(@inferred(nullspace(A_sp))) == (3, 1)
    @test rank(transpose(A_under)) == 2

    # Numerical comparison at random parameter values against LinearAlgebra.rank and nullspace
    vals = Dict(a => 1.7, b => -0.9, c => 2.3, d => -1.4, x => 0.6, y => -2.1)
    for A in (A_def3, A_under, A_over1, A_over2)
        N = nullspace(A)
        A_num = Float64[unwrap_const(unwrap(substitute(A[i, j], vals))) for i in axes(A, 1), j in axes(A, 2)]
        N_num = Float64[unwrap_const(unwrap(substitute(N[i, j], vals))) for i in axes(N, 1), j in axes(N, 2)]
        @test rank(A) == rank(A_num)
        @test size(N, 2) == size(nullspace(A_num), 2)
        if !isempty(N_num)
            @test norm(A_num * N_num) < 1.0e-11
            @test rank(N_num) == size(N_num, 2)
        end
    end

    # Complex numerical comparison
    Ac_num = ComplexF64[
        complex(
            unwrap_const(unwrap(substitute(real(Ac_def[i, j]), vals))),
            unwrap_const(unwrap(substitute(imag(Ac_def[i, j]), vals))),
        )
            for i in 1:3, j in 1:3
    ]
    Nc_num = ComplexF64[
        complex(
            unwrap_const(unwrap(substitute(real(Nc_def[i, j]), vals))),
            unwrap_const(unwrap(substitute(imag(Nc_def[i, j]), vals))),
        )
            for i in 1:3, j in 1:1
    ]
    @test rank(Ac_def) == rank(Ac_num)
    @test size(Nc_def, 2) == size(nullspace(Ac_num), 2)
    @test norm(Ac_num * Nc_num) < 1.0e-11
end
