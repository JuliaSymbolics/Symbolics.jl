using Symbolics
using Symbolics: value, unwrap
import SymbolicUtils as SU
using LinearAlgebra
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

@testset "Lower-triangular matrix inversion with laplace = false" begin
    @variables a b c d e f
    L2 = [a 0; b c]
    L2_inv = inv(L2; laplace = false)
    @test L2_inv isa LowerTriangular
    @test isequal(simplify.(L2 * L2_inv), [1 0; 0 1])
    @test isequal(simplify.(L2_inv * L2), [1 0; 0 1])
    @test iszero(simplify(det(L2; laplace = false) - det(L2; laplace = true)))

    L3 = [a 0 0; b c 0; d e f]
    L3_inv = inv(L3; laplace = false)
    @test L3_inv isa LowerTriangular
    @test isequal(simplify.(L3 * L3_inv), [1 0 0; 0 1 0; 0 0 1])
    @test iszero(simplify(det(L3; laplace = false) - det(L3; laplace = true)))

    L1 = reshape([a], 1, 1)
    L1_inv = inv(L1; laplace = false)
    @test iszero(simplify(L1[1, 1] * L1_inv[1, 1] - 1))
    @test iszero(simplify(det(L1; laplace = false) - det(L1; laplace = true)))
    @test iszero(simplify(inv(LowerTriangular(L1))[1, 1] * a - 1))

    D2 = [a 0; 0 c]
    D2_inv = inv(D2; laplace = false)
    @test all(iszero, simplify.(D2 * D2_inv - I))
    @test all(iszero, simplify.(D2_inv * D2 - I))
    @test iszero(simplify(det(D2; laplace = false) - det(D2; laplace = true)))
    @test all(iszero, simplify.(LowerTriangular(D2) * inv(LowerTriangular(D2)) - I))

    @variables za::Complex zb::Complex zc::Complex zd::Complex ze::Complex zf::Complex
    Lz2 = CNum[za 0; zb zc]
    Lz2_inv = inv(Lz2; laplace = false)
    @test Lz2_inv isa LowerTriangular
    @test isequal(simplify.(Lz2 * Lz2_inv), [1 0; 0 1])
    @test isequal(simplify.(Lz2_inv * Lz2), [1 0; 0 1])
    @test iszero(simplify(det(Lz2; laplace = false) - det(Lz2; laplace = true)))

    Lz3 = CNum[za 0 0; zb zc 0; zd ze zf]
    Lz3_inv = inv(Lz3; laplace = false)
    @test Lz3_inv isa LowerTriangular
    @test isequal(simplify.(Lz3 * Lz3_inv), [1 0 0; 0 1 0; 0 0 1])

    Lc2 = Complex{Num}[a + b * im 0; c + d * im e + f * im]
    Lc2_inv = inv(Lc2; laplace = false)
    @test Lc2_inv isa LowerTriangular
    vals_c = Dict(a => 2.0, b => 1.0, c => 0.5, d => -1.5, e => 3.0, f => -1.0)
    Lc2_num = ComplexF64[2.0 + 1.0im 0.0; 0.5 - 1.5im 3.0 - 1.0im]
    eval_c(z) = complex(
        value(substitute(real(z), vals_c; fold = Val(true))),
        value(substitute(imag(z), vals_c; fold = Val(true)))
    )
    @test eval_c.(Lc2_inv) ≈ inv(Lc2_num)
    @test eval_c(det(Lc2; laplace = false)) ≈ eval_c(det(Lc2; laplace = true))
end

@testset "Symbolic LU on Hermitian and Symmetric matrices" begin
    @variables x y a b c
    @variables z::Complex w::Complex

    H = Hermitian([x z; conj(z) y])
    F_H = lu(H; check = false)
    @test F_H isa LU{CNum, Matrix{CNum}}
    @test all(iszero, simplify.(F_H.L * F_H.U - Matrix(H)[F_H.p, :]))

    S = Symmetric([a b; b c])
    F_S = lu(S; check = false)
    @test F_S isa LU{Num, Matrix{Num}}
    @test all(iszero, simplify.(F_S.L * F_S.U - Matrix(S)[F_S.p, :]))

    Sc = Symmetric(CNum[z w; w z])
    F_Sc = lu(Sc; check = false)
    @test F_Sc isa LU{CNum, Matrix{CNum}}
    @test all(iszero, simplify.(F_Sc.L * F_Sc.U - Matrix(Sc)[F_Sc.p, :]))
end
