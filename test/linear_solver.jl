using Symbolics
using Symbolics: value, unwrap
import SymbolicUtils as SU
using LinearAlgebra
using SparseArrays
using Test
import ForwardDiff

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

@testset "Symbolic `LinearAlgebra.ldlt` (Bunch-Kaufman)" begin
    function eval_num_matrix(M::AbstractMatrix{Num}, subs)
        return Float64[
            Float64(unwrap_const(unwrap(substitute(M[i, j], subs; fold = Val(true)))))
                for i in axes(M, 1), j in axes(M, 2)
        ]
    end
    function eval_complex_matrix(M::AbstractMatrix{Complex{Num}}, subs)
        return ComplexF64[
            ComplexF64(
                Float64(unwrap_const(unwrap(substitute(real(M[i, j]), subs; fold = Val(true))))),
                Float64(unwrap_const(unwrap(substitute(imag(M[i, j]), subs; fold = Val(true))))),
            )
                for i in axes(M, 1), j in axes(M, 2)
        ]
    end
    function ldlt_inertia(D_num::AbstractMatrix, block_sizes::Vector{Int}; tol = 1.0e-10)
        npos = 0
        nneg = 0
        nzero = 0
        k = 1
        for bs in block_sizes
            if bs == 1
                diag_val = real(D_num[k, k])
                if diag_val > tol
                    npos += 1
                elseif diag_val < -tol
                    nneg += 1
                else
                    nzero += 1
                end
            else
                if abs(D_num[k, k + 1]) > tol
                    npos += 1
                    nneg += 1
                else
                    nzero += 2
                end
            end
            k += bs
        end
        return (npos, nneg, nzero)
    end
    function has_sqrt(x::Num)
        return SU.query(t -> iscall(t) && operation(t) === sqrt, unwrap(x))
    end
    function has_sqrt(x::Complex{Num})
        return has_sqrt(real(x)) || has_sqrt(imag(x))
    end

    @variables a b c d e f

    @testset "0x0 and 1x1 edge cases" begin
        A0 = Matrix{Num}(undef, 0, 0)
        F0 = @inferred ldlt(A0)
        @test F0 isa Symbolics.SymbolicLDLT{Num}
        @test size(F0.L) == (0, 0)
        @test size(F0.D) == (0, 0)
        @test isempty(F0.p)
        @test isempty(F0.block_sizes)
        @test isempty(F0.assumed_nonzero)
        @test isempty(@inferred F0 \ Num[])

        C0 = Matrix{Complex{Num}}(undef, 0, 0)
        FC0 = @inferred ldlt(C0)
        @test FC0 isa Symbolics.SymbolicLDLT{Complex{Num}}
        @test size(FC0.L) == (0, 0)
        @test isempty(FC0.block_sizes)

        A1_zero = fill(Num(0), 1, 1)
        F1z = @inferred ldlt(A1_zero)
        @test F1z.block_sizes == [1]
        @test isempty(F1z.assumed_nonzero)
        @test all(isequal.(F1z.L * F1z.D * F1z.L', A1_zero))
        @test_throws SingularException F1z \ [Num(1)]

        A1_sym = reshape([a], 1, 1)
        F1s = @inferred ldlt(A1_sym)
        @test F1s.block_sizes == [1]
        @test length(F1s.assumed_nonzero) == 1 && isequal(F1s.assumed_nonzero[1], a)
        @test all(isequal.(F1s.L * F1s.D * F1s.L', A1_sym))
        x1 = @inferred F1s \ [b]
        @test isequal(x1[1], b / a)

        A1_const = reshape([Num(3)], 1, 1)
        F1c = ldlt(A1_const)
        @test isempty(F1c.assumed_nonzero)
        @test isequal((F1c \ [b])[1], b / 3)
    end

    @testset "2x2 diagonal and indefinite 2x2 Bunch-Kaufman block" begin
        A_diag = [a 0; 0 b]
        Fd = @inferred ldlt(A_diag)
        @test Fd.block_sizes == [1, 1]
        @test all(isequal.(Fd.L * Fd.D * Fd.L', A_diag[Fd.p, Fd.p]))

        A_indef = [0 b; b 0]
        Fi = @inferred ldlt(A_indef)
        @test Fi.block_sizes == [2]
        @test length(Fi.assumed_nonzero) == 1 && isequal(Fi.assumed_nonzero[1], b)
        @test all(isequal.(Fi.L * Fi.D * Fi.L', A_indef[Fi.p, Fi.p]))
        @test !any(has_sqrt, Fi.L) && !any(has_sqrt, Fi.D)

        rhs = [a, c]
        sol = @inferred Fi \ rhs
        @test all(isequal.(simplify.(A_indef * sol), rhs))
    end

    @testset "3x3 and 4x4 real symmetric matrices (1x1 and 2x2 pivots)" begin
        # 3x3 with zero diagonal forcing a 2x2 Bunch-Kaufman pivot
        A3 = [0 a b; a 0 c; b c 0]
        A3_copy = copy(A3)
        F3 = @inferred ldlt(A3)
        @test all(isequal.(A3, A3_copy)) # input not mutated
        @test F3.block_sizes == [2, 1]
        @test !any(has_sqrt, F3.L) && !any(has_sqrt, F3.D)
        @test all(isequal.(simplify.(F3.L * F3.D * F3.L'; expand = true), A3[F3.p, F3.p]))

        subs3 = Dict(a => 2.5, b => -1.3, c => 0.7)
        A3_num = eval_num_matrix(A3, subs3)
        L3_num = eval_num_matrix(F3.L, subs3)
        D3_num = eval_num_matrix(F3.D, subs3)
        @test L3_num * D3_num * L3_num' ≈ A3_num[F3.p, F3.p]
        λ3 = eigvals(Hermitian(A3_num))
        @test ldlt_inertia(D3_num, F3.block_sizes) == (count(>(1.0e-10), λ3), count(<(-1.0e-10), λ3), count(x -> abs(x) <= 1.0e-10, λ3))

        rhs3 = [Num(1), Num(-2), Num(3)]
        x3 = @inferred F3 \ rhs3
        x3_num = Float64[Float64(unwrap_const(unwrap(substitute(xi, subs3; fold = Val(true))))) for xi in x3]
        @test A3_num * x3_num ≈ [1.0, -2.0, 3.0]
        @test all(isequal.(simplify.(A3 * x3), rhs3))

        # 3x3 general symbolic symmetric with constant pivot preference
        A3p = [a + b c d; c 2 e; d e f]
        F3p = @inferred ldlt(A3p; simplify = true)
        @test F3p.p[1] == 2 # constant pivot 2 picked first
        @test !any(x -> isequal(x, Num(2)), F3p.assumed_nonzero)
        for subs3p in (
                Dict(a => 1.5, b => 0.7, c => -1.2, d => 0.4, e => 2.1, f => -0.9),
                Dict(a => -2.3, b => 1.1, c => 0.6, d => -1.8, e => 0.3, f => 3.2),
            )
            A3p_num = eval_num_matrix(A3p, subs3p)
            L3p_num = eval_num_matrix(F3p.L, subs3p)
            D3p_num = eval_num_matrix(F3p.D, subs3p)
            @test L3p_num * D3p_num * L3p_num' ≈ A3p_num[F3p.p, F3p.p]
        end

        # `simplify = true` symbolic round-trip and fraction cancellation
        A_simp = [a a + b 0; a + b (a + b)^2 / a c; 0 c 0]
        Fs = @inferred ldlt(A_simp; simplify = true)
        @test Fs.block_sizes == [1, 2]
        @test all(
            x -> SU._iszero(simplify(simplify_fractions(x); expand = true)),
            Fs.L * Fs.D * Fs.L' - A_simp[Fs.p, Fs.p],
        )

        # Matrix RHS solve `F \ B` and strided submatrix view
        B3 = [Num(1) a; Num(-2) b; Num(3) c]
        X3 = @inferred F3 \ B3
        @test size(X3) == (3, 2)
        B3_num = eval_num_matrix(B3, subs3)
        X3_num = eval_num_matrix(X3, subs3)
        @test A3_num * X3_num ≈ B3_num

        # Solves leave the factor and right-hand sides unchanged
        rhs3_saved, B3_saved = copy(rhs3), copy(B3)
        L3_saved, D3_saved, p3_saved = copy(F3.L), copy(F3.D), copy(F3.p)
        F3 \ rhs3
        F3 \ B3
        @test all(isequal.(rhs3, rhs3_saved)) && all(isequal.(B3, B3_saved))
        @test all(isequal.(F3.L, L3_saved)) && all(isequal.(F3.D, D3_saved)) && F3.p == p3_saved
        @test all(isequal.(F3 \ B3[:, 2], ldlt(A3) \ B3[:, 2]))

        V2 = @view A3[1:2, 1:2]
        Fv = @inferred ldlt(V2)
        @test Fv.block_sizes == [2]
        @test all(isequal.(Fv.L * Fv.D * Fv.L', V2[Fv.p, Fv.p]))

        # 4x4 with all-zero diagonal (two 2x2 blocks or 2x2 + 1x1 + 1x1)
        A4 = [
            0 0 a b
            0 0 c d
            a c 0 0
            b d 0 0
        ]
        F4 = @inferred ldlt(A4)
        @test sum(F4.block_sizes) == 4
        @test 2 in F4.block_sizes
        @test !any(has_sqrt, F4.L) && !any(has_sqrt, F4.D)
        @test all(isequal.(simplify.(F4.L * F4.D * F4.L'), A4[F4.p, F4.p]))

        subs4 = Dict(a => 1.7, b => -0.9, c => 2.1, d => 3.3)
        A4_num = eval_num_matrix(A4, subs4)
        L4_num = eval_num_matrix(F4.L, subs4)
        D4_num = eval_num_matrix(F4.D, subs4)
        @test L4_num * D4_num * L4_num' ≈ A4_num[F4.p, F4.p]
        λ4 = eigvals(Hermitian(A4_num))
        @test ldlt_inertia(D4_num, F4.block_sizes) == (count(>(1.0e-10), λ4), count(<(-1.0e-10), λ4), count(x -> abs(x) <= 1.0e-10, λ4))

        rhs4 = [Num(1), Num(2), Num(-1), Num(4)]
        x4 = @inferred F4 \ rhs4
        x4_num = Float64[Float64(unwrap_const(unwrap(substitute(xi, subs4; fold = Val(true))))) for xi in x4]
        @test A4_num * x4_num ≈ [1.0, 2.0, -1.0, 4.0]

        # 4x4 mixed: one 1x1 block followed by a 2x2 block + 1x1 block
        A4m = [
            a 0 0 0
            0 0 b c
            0 b 0 d
            0 c d 0
        ]
        F4m = @inferred ldlt(A4m)
        @test F4m.block_sizes == [1, 2, 1]
        @test all(isequal.(simplify.(F4m.L * F4m.D * F4m.L'), A4m[F4m.p, F4m.p]))
    end

    @testset "`Symmetric` and `Hermitian` wrappers" begin
        A_upper = Symmetric([a b c; 999 d e; 777 888 f], :U)
        Fu = @inferred ldlt(A_upper)
        A_upper_mat = Matrix(A_upper)
        @test all(isequal.(simplify.(Fu.L * Fu.D * Fu.L'; expand = true), A_upper_mat[Fu.p, Fu.p]))

        A_lower = Symmetric([a 999 777; b d 888; c e f], :L)
        Fl = @inferred ldlt(A_lower)
        A_lower_mat = Matrix(A_lower)
        @test all(isequal.(simplify.(Fl.L * Fl.D * Fl.L'; expand = true), A_lower_mat[Fl.p, Fl.p]))

        H_real = Hermitian([a b; 999 c], :U)
        Fhr = @inferred ldlt(H_real)
        H_real_mat = Matrix(H_real)
        @test all(isequal.(simplify.(Fhr.L * Fhr.D * Fhr.L'), H_real_mat[Fhr.p, Fhr.p]))

        # Complex Hermitian wrappers with garbage in non-stored triangle and non-real raw diagonal
        H_cu = Hermitian([a + im * f b + im * c; 999 + 111im d - im * e], :U)
        Fhcu = @inferred ldlt(H_cu)
        H_cu_mat = Matrix(H_cu)
        @test all(isequal.(simplify.(Fhcu.L * Fhcu.D * Fhcu.L'), H_cu_mat[Fhcu.p, Fhcu.p]))

        H_cl = Hermitian([a 999 + 111im; b - im * c d], :L)
        Fhcl = @inferred ldlt(H_cl)
        H_cl_mat = Matrix(H_cl)
        @test all(isequal.(simplify.(Fhcl.L * Fhcl.D * Fhcl.L'), H_cl_mat[Fhcl.p, Fhcl.p]))

        # SparseMatrixCSC wrapped in Symmetric / Hermitian (disambiguates against CHOLMOD)
        S_sp = Symmetric(sparse([a b; 999 c]), :U)
        Fsp = @inferred ldlt(S_sp)
        @test all(isequal.(simplify.(Fsp.L * Fsp.D * Fsp.L'), Matrix(S_sp)[Fsp.p, Fsp.p]))
        H_sp = Hermitian(sparse(Complex{Num}[a b + im * c; 999 d]), :U)
        Fhsp = @inferred ldlt(H_sp)
        @test all(isequal.(simplify.(Fhsp.L * Fhsp.D * Fhsp.L'), Matrix(H_sp)[Fhsp.p, Fhsp.p]))
    end

    @testset "Complex Hermitian `Complex{Num}` matrices" begin
        # 2x2 indefinite Hermitian block
        H2 = Complex{Num}[0 a + im * b; a - im * b 0]
        FH2 = @inferred ldlt(H2)
        @test FH2.block_sizes == [2]
        @test !any(has_sqrt, FH2.L) && !any(has_sqrt, FH2.D)
        @test all(isequal.(simplify.(FH2.L * FH2.D * FH2.L'), H2[FH2.p, FH2.p]))
        @test length(FH2.assumed_nonzero) == 1 && isequal(FH2.assumed_nonzero[1], a + im * b)

        rhs2 = Complex{Num}[c + im * d, e - im * f]
        x2 = @inferred FH2 \ rhs2
        subs2 = Dict(a => 1.5, b => -2.0, c => 0.5, d => 1.2, e => -0.8, f => 2.3)
        H2_num = eval_complex_matrix(H2, subs2)
        x2_num = ComplexF64[
            ComplexF64(
                Float64(unwrap_const(unwrap(substitute(real(xi), subs2; fold = Val(true))))),
                Float64(unwrap_const(unwrap(substitute(imag(xi), subs2; fold = Val(true))))),
            )
                for xi in x2
        ]
        rhs2_num = ComplexF64[
            ComplexF64(
                Float64(unwrap_const(unwrap(substitute(real(ri), subs2; fold = Val(true))))),
                Float64(unwrap_const(unwrap(substitute(imag(ri), subs2; fold = Val(true))))),
            )
                for ri in rhs2
        ]
        @test H2_num * x2_num ≈ rhs2_num

        # 3x3 Hermitian indefinite with zero diagonal forcing complex 2x2 block + 1x1 block
        z12 = a + im * b
        z13 = c + im * d
        z23 = e + im * f
        H3 = Complex{Num}[
            0 z12 z13
            conj(z12) 0 z23
            conj(z13) conj(z23) 0
        ]
        FH3 = @inferred ldlt(H3)
        @test FH3.block_sizes == [2, 1]
        @test !any(has_sqrt, FH3.L) && !any(has_sqrt, FH3.D)
        subs_h3 = Dict(a => 1.2, b => -0.7, c => 0.5, d => 1.9, e => -1.1, f => 0.8)
        H3_num = eval_complex_matrix(H3, subs_h3)
        LH3_num = eval_complex_matrix(FH3.L, subs_h3)
        DH3_num = eval_complex_matrix(FH3.D, subs_h3)
        @test LH3_num * DH3_num * LH3_num' ≈ H3_num[FH3.p, FH3.p]
        λh3 = eigvals(Hermitian(H3_num))
        @test ldlt_inertia(DH3_num, FH3.block_sizes) == (count(>(1.0e-10), λh3), count(<(-1.0e-10), λh3), count(x -> abs(x) <= 1.0e-10, λh3))

        # 3x3 Hermitian with nonzero real diagonal and complex off-diagonals
        H3d = Complex{Num}[
            a z12 0
            conj(z12) c z13
            0 conj(z13) d
        ]
        FH3d = @inferred ldlt(H3d; simplify = true)
        @test FH3d.block_sizes == [1, 1, 1]
        # Diagonal entries of D must be strictly real (zero imaginary part)
        @test all(i -> SU._iszero(imag(FH3d.D[i, i])), 1:3)
        @test all(isequal.(simplify.(FH3d.L * FH3d.D * FH3d.L'; expand = true), H3d[FH3d.p, FH3d.p]))

        H3d_num = eval_complex_matrix(H3d, subs_h3)
        LH3d_num = eval_complex_matrix(FH3d.L, subs_h3)
        DH3d_num = eval_complex_matrix(FH3d.D, subs_h3)
        @test LH3d_num * DH3d_num * LH3d_num' ≈ H3d_num[FH3d.p, FH3d.p]
        λh3d = eigvals(Hermitian(H3d_num))
        @test ldlt_inertia(DH3d_num, FH3d.block_sizes) == (count(>(1.0e-10), λh3d), count(<(-1.0e-10), λh3d), count(x -> abs(x) <= 1.0e-10, λh3d))

        rhs_h3 = Complex{Num}[Num(1) + im * Num(2), Num(-1), Num(3) - im * Num(1)]
        xh3 = @inferred FH3d \ rhs_h3
        xh3_num = ComplexF64[
            ComplexF64(
                Float64(unwrap_const(unwrap(substitute(real(xi), subs_h3; fold = Val(true))))),
                Float64(unwrap_const(unwrap(substitute(imag(xi), subs_h3; fold = Val(true))))),
            )
                for xi in xh3
        ]
        @test H3d_num * xh3_num ≈ ComplexF64[1 + 2im, -1 + 0im, 3 - 1im]

        # Complex strided submatrix view and matrix RHS solve
        VH2 = @view H3[1:2, 1:2]
        FVH2 = @inferred ldlt(VH2)
        @test FVH2.block_sizes == [2]
        B_h2 = Complex{Num}[Num(1) Num(0); Num(0) Num(1)]
        X_h2 = @inferred FH2 \ B_h2
        @test H2_num * eval_complex_matrix(X_h2, subs2) ≈ ComplexF64[1 0; 0 1]
    end

    @testset "Signed zero and floating-point `0.0im` Hermitian inputs" begin
        H_cf64 = Matrix{Complex{Num}}(ComplexF64[1.0 2.0; 2.0 3.0])
        F_cf64 = @inferred ldlt(H_cf64)
        @test F_cf64.block_sizes == [1, 1]
        @test all(i -> isequal(imag(F_cf64.D[i, i]), Num(0)), 1:2)
        @test eval_complex_matrix(F_cf64.L * F_cf64.D * F_cf64.L', Dict()) ≈ ComplexF64[1.0 2.0; 2.0 3.0][F_cf64.p, F_cf64.p]

        H_diag0 = Complex{Num}[a + 0.0im b; b c]
        F_diag0 = @inferred ldlt(H_diag0)
        @test all(i -> isequal(imag(F_diag0.D[i, i]), Num(0)), 1:2)
        @test all(isequal.(simplify.(F_diag0.L * F_diag0.D * F_diag0.L'; expand = true), Complex{Num}[a b; b c][F_diag0.p, F_diag0.p]))

        H_off0 = Complex{Num}[a 1.0 + 0.0im; 1.0 + 0.0im b]
        F_off0 = @inferred ldlt(H_off0)
        @test all(i -> isequal(imag(F_off0.D[i, i]), Num(0)), 1:2)
        subs_z = Dict(a => 2.5, b => -1.5)
        @test eval_complex_matrix(F_off0.L * F_off0.D * F_off0.L', subs_z) ≈ eval_complex_matrix(H_off0[F_off0.p, F_off0.p], subs_z)

        A_neg0 = Num[a 0.0; -0.0 b]
        F_neg0 = @inferred ldlt(A_neg0)
        @test F_neg0.block_sizes == [1, 1]
        @test all(isequal.(F_neg0.L * F_neg0.D * F_neg0.L', Num[a 0; 0 b][F_neg0.p, F_neg0.p]))
    end

    @testset "Rank-deficient / singular symmetric matrices" begin
        # Rank-1 2x2 symmetric matrix
        A_r1 = [a 2a; 2a 4a]
        Fr1 = @inferred ldlt(A_r1)
        @test Fr1.block_sizes == [1, 1]
        @test SU._iszero(Fr1.D[2, 2])
        @test all(isequal.(simplify.(Fr1.L * Fr1.D * Fr1.L'), A_r1[Fr1.p, Fr1.p]))
        @test_throws SingularException Fr1 \ [Num(1), Num(2)]

        # Rank-2 3x3 symmetric matrix (row 3 == row 1)
        A_r2 = [a b a; b c b; a b a]
        Fr2 = @inferred ldlt(A_r2)
        @test sum(Fr2.block_sizes) == 3
        @test SU._iszero(Fr2.D[3, 3])
        @test all(isequal.(simplify.(Fr2.L * Fr2.D * Fr2.L'), A_r2[Fr2.p, Fr2.p]))
        @test_throws SingularException Fr2 \ [Num(1), Num(2), Num(3)]

        # All-zero 3x3 matrix
        A_z3 = fill(Num(0), 3, 3)
        Fz3 = @inferred ldlt(A_z3)
        @test Fz3.block_sizes == [1, 1, 1]
        @test isempty(Fz3.assumed_nonzero)
        @test all(isequal.(Fz3.L * Fz3.D * Fz3.L', A_z3))
        @test_throws SingularException Fz3 \ [Num(1), Num(0), Num(0)]
    end

    @testset "Numerically stable Bunch-Kaufman pivoting and general 2x2 blocks" begin
        # Well-conditioned tiny-diagonal real symmetric systems (2x2 block and 1x1 swap)
        A_tiny0 = [1.0e-16 1.0; 1.0 0.0]
        b_tiny0 = A_tiny0 * ones(2)
        F_tiny0 = @inferred ldlt(Num.(A_tiny0))
        @test F_tiny0.block_sizes == [2]
        x_tiny0 = Float64.(Symbolics.value.(F_tiny0 \ Num.(b_tiny0)))
        @test norm(A_tiny0 * x_tiny0 - b_tiny0) < 1.0e-14
        @test x_tiny0 ≈ bunchkaufman(Symmetric(A_tiny0)) \ b_tiny0

        A_tiny1 = [1.0e-16 1.0; 1.0 1.0]
        b_tiny1 = [1.0, 2.0]
        F_tiny1 = @inferred ldlt(Num.(A_tiny1))
        x_tiny1 = Float64.(Symbolics.value.(F_tiny1 \ Num.(b_tiny1)))
        @test norm(A_tiny1 * x_tiny1 - b_tiny1) < 1.0e-14
        @test x_tiny1 ≈ bunchkaufman(Symmetric(A_tiny1)) \ b_tiny1

        # 3x3 real symmetric forcing a general 2x2 block on step 1 with nonzero Schur complement
        A_tiny3 = [1.0e-16 10.0 0.5; 10.0 1.0e-16 -0.25; 0.5 -0.25 0.1]
        b_tiny3 = A_tiny3 * [1.0, -2.0, 3.0]
        F_tiny3 = @inferred ldlt(Num.(A_tiny3))
        @test F_tiny3.block_sizes == [2, 1]
        x_tiny3 = Float64.(Symbolics.value.(F_tiny3 \ Num.(b_tiny3)))
        @test norm(A_tiny3 * x_tiny3 - b_tiny3) < 1.0e-12
        @test x_tiny3 ≈ [1.0, -2.0, 3.0]
        R_tiny3 = Float64.(Symbolics.value.(F_tiny3.L * F_tiny3.D * F_tiny3.L'))
        @test R_tiny3 ≈ A_tiny3[F_tiny3.p, F_tiny3.p]

        # Complex Hermitian tiny-diagonal 2x2 and 3x3 (forcing general 2x2 Schur complement)
        H_tiny = ComplexF64[1.0e-16 1.0 + 2.0im; 1.0 - 2.0im 0.0]
        bh_tiny = H_tiny * ComplexF64[1.0 - im, 2.0 + 0.5im]
        Fh_tiny = @inferred ldlt(Complex{Num}.(H_tiny))
        @test Fh_tiny.block_sizes == [2]
        xh_tiny = ComplexF64[
            ComplexF64(Symbolics.value(real(xi)), Symbolics.value(imag(xi))) for
                xi in (Fh_tiny \ Complex{Num}.(bh_tiny))
        ]
        @test norm(H_tiny * xh_tiny - bh_tiny) < 1.0e-13
        @test xh_tiny ≈ ComplexF64[1.0 - im, 2.0 + 0.5im]

        H_tiny3 = ComplexF64[
            1.0e-16 10.0 + 2.0im 0.5 - 0.25im
            10.0 - 2.0im 1.0e-16 -0.25 + 0.5im
            0.5 + 0.25im -0.25 - 0.5im 0.1
        ]
        bh_tiny3 = H_tiny3 * ComplexF64[1.0 - im, -2.0 + 0.5im, 3.0 + im]
        Fh_tiny3 = @inferred ldlt(Complex{Num}.(H_tiny3))
        @test Fh_tiny3.block_sizes == [2, 1]
        xh_tiny3 = ComplexF64[
            ComplexF64(Symbolics.value(real(xi)), Symbolics.value(imag(xi))) for
                xi in (Fh_tiny3 \ Complex{Num}.(bh_tiny3))
        ]
        @test norm(H_tiny3 * xh_tiny3 - bh_tiny3) < 1.0e-12
        @test xh_tiny3 ≈ ComplexF64[1.0 - im, -2.0 + 0.5im, 3.0 + im]

        # Mixed tiny-float diagonal with symbolic coupling avoids dividing by 1e-16
        A_mix = Num[1.0e-16 a; a 0]
        F_mix = @inferred ldlt(A_mix)
        @test F_mix.block_sizes == [2]
        x_mix = F_mix \ Num[1.0, 1.0]
        x_mix_num = Float64[
            Float64(unwrap_const(unwrap(substitute(xi, Dict(a => 1.0); fold = Val(true))))) for
                xi in x_mix
        ]
        @test x_mix_num ≈ [1.0, 1.0]

        # Mixed 4x4 with a nearly singular numeric 2x2 subblock (q = nextfloat(1.0)) and q = 0.5 control
        @variables z_mix
        for q_val in (nextfloat(1.0), 0.5)
            A_q = Num[1.0 0.5 0.1 2.0; 0.5 1.0 q_val 2.0; 0.1 q_val 1.0 -3.0; 2.0 2.0 -3.0 z_mix]
            M_q = [1.0 0.5 0.1 2.0; 0.5 1.0 q_val 2.0; 0.1 q_val 1.0 -3.0; 2.0 2.0 -3.0 1.0]
            rhs_q = [1.0, 2.0, 3.0, 4.0]
            x_q_sym = @inferred ldlt(A_q) \ Num.(rhs_q)
            x_q = Float64[
                Float64(unwrap_const(unwrap(substitute(xi, Dict(z_mix => 1.0); fold = Val(true))))) for
                    xi in x_q_sym
            ]
            @test norm(M_q * x_q - rhs_q) / norm(rhs_q) < 1.0e-12
            @test x_q ≈ M_q \ rhs_q
        end

        # Mixed 3x3 where the sole numeric 2x2 subblock is nearly singular falls through to symbolic pivot
        q_deg = nextfloat(1.0)
        A_deg = Num[1.0 q_deg 2.0; q_deg 1.0 -3.0; 2.0 -3.0 z_mix]
        M_deg = [1.0 q_deg 2.0; q_deg 1.0 -3.0; 2.0 -3.0 1.0]
        rhs_deg = [1.0, 2.0, 3.0]
        F_deg = @inferred ldlt(A_deg)
        @test F_deg.p[1] == 3
        x_deg = Float64[
            Float64(unwrap_const(unwrap(substitute(xi, Dict(z_mix => 1.0); fold = Val(true))))) for
                xi in (F_deg \ Num.(rhs_deg))
        ]
        @test norm(M_deg * x_deg - rhs_deg) / norm(rhs_deg) < 1.0e-12
        @test x_deg ≈ M_deg \ rhs_deg

        # Scaled Float32 2x2 and coupled 3x3 general 2x2 blocks avoid determinant overflow/underflow
        for s in (1.0f20, 1.0f0, 1.0f-23)
            A_s2 = s .* Float32[0.25 1.0; 1.0 0.25]
            b_s2 = A_s2 * Float32[1.0, 2.0]
            F_s2 = @inferred ldlt(Num.(A_s2))
            @test F_s2.block_sizes == [2]
            x_s2 = Float32.(Symbolics.value.(F_s2 \ Num.(b_s2)))
            x_s2_ref = bunchkaufman(Symmetric(A_s2)) \ b_s2
            @test norm(Float64.(A_s2) * Float64.(x_s2) - Float64.(b_s2)) / norm(Float64.(b_s2)) < 1.0e-5
            @test x_s2 ≈ x_s2_ref rtol = 1.0f-5

            A_s3 = s .* Float32[0.25 1.0 0.5; 1.0 0.25 -0.25; 0.5 -0.25 0.1]
            b_s3 = A_s3 * Float32[1.0, -2.0, 3.0]
            F_s3 = @inferred ldlt(Num.(A_s3))
            @test F_s3.block_sizes == [2, 1]
            x_s3 = Float32.(Symbolics.value.(F_s3 \ Num.(b_s3)))
            x_s3_ref = bunchkaufman(Symmetric(A_s3)) \ b_s3
            @test norm(Float64.(A_s3) * Float64.(x_s3) - Float64.(b_s3)) / norm(Float64.(b_s3)) < 1.0e-5
            @test x_s3 ≈ x_s3_ref rtol = 1.0f-5
        end

        # Exact and BigFloat pivots outside the Float64 exponent range keep their ratios
        for s in (big"1e-400", big"1", big"1e400"), d11 in (0, big"1e-30")
            A_big = s .* BigFloat[d11 1; 1 0]
            b_big = A_big * BigFloat[1, 2]
            F_big = @inferred ldlt(Num.(A_big))
            @test F_big.block_sizes == [2]
            @test BigFloat.(Symbolics.value.(F_big.L * F_big.D * F_big.L')) ≈ A_big[F_big.p, F_big.p]
            @test BigFloat.(Symbolics.value.(F_big \ Num.(b_big))) ≈ A_big \ b_big
        end
        A_int = big(10)^400 .* BigInt[0 1; 1 0]
        @test isequal(ldlt(Num.(A_int)) \ Num.(A_int * [1, 2]), Num[1, 2])

        # A numeric coupling to a zero diagonal gives a constant determinant for any `z_mix`
        A_const = Num[0 1.0 4.0; 1.0 0 4.0; 4.0 4.0 z_mix]
        F_const = @inferred ldlt(A_const)
        @test F_const.block_sizes == [2, 1]
        x_const = F_const \ Num[1, 2, 3]
        for z_val in (0.0, 1.0e-16, 1.0)
            M_const = [0 1.0 4.0; 1.0 0 4.0; 4.0 4.0 z_val]
            x_val = Float64[
                Float64(unwrap_const(unwrap(substitute(xi, Dict(z_mix => z_val); fold = Val(true))))) for
                    xi in x_const
            ]
            @test x_val ≈ M_const \ [1.0, 2.0, 3.0]
        end

        # Pivot search stays quadratic per step on dense blocks with a zero diagonal
        function dense_block_system(m)
            B = ones(m, m) + I
            return [zeros(m, m) B; B zeros(m, m)]
        end
        A_dense = dense_block_system(16)
        x_dense = Float64.(1:32)
        F_dense = ldlt(Num.(A_dense))
        @test Float64.(Symbolics.value.(F_dense \ Num.(A_dense * x_dense))) ≈ x_dense
        ldlt_allocated(A) = @allocated ldlt(A)
        A_dense64 = Num.(dense_block_system(32))
        ldlt_allocated(A_dense64)
        @test ldlt_allocated(A_dense64) < 30_000_000

        # Float blocks with one zero diagonal: intermediate products must not overflow
        A_half = Float16[256 512; 512 0]
        b_half = Float16[-49152, 49152]
        F_half = ldlt(Num.(A_half))
        @test F_half.block_sizes == [2]
        @test isequal(F_half \ Num.(b_half), Num[96, -144])
        @test isequal(F_half \ Num.([b_half b_half]), Num[96 96; -144 -144])

        A_half3 = Float16[25600 51200 -49152; 51200 0 34000; -49152 34000 -24576]
        A_half3_sym = Num.(A_half3)
        A_half3_sym[3, 3] += a
        F_half3 = ldlt(A_half3_sym)
        @test F_half3.block_sizes == [2, 1]
        A_perm = Float64.(A_half3)[F_half3.p, F_half3.p]
        @test Float64.(Symbolics.value.(F_half3.L[3, 1:2])) ≈ A_perm[1:2, 1:2] \ A_perm[1:2, 3] rtol = 1.0e-2
    end

    @testset "ForwardDiff Dual entries preserve generic pivoting and derivatives" begin
        f_ldlt(t) = Symbolics.value((ldlt(Num[1 t; t 1]) \ Num[1, 0])[1])
        @test f_ldlt(0.5) ≈ 4 / 3
        @test ForwardDiff.derivative(f_ldlt, 0.5) ≈ 16 / 9

        f_ldlt1(t) = Symbolics.value((ldlt(reshape([Num(t)], 1, 1)) \ Num[1])[1])
        @test f_ldlt1(2.0) ≈ 0.5
        @test ForwardDiff.derivative(f_ldlt1, 2.0) ≈ -0.25

        f_ldlt2(t) = Symbolics.value((ldlt(Num[0 t; t 0]) \ Num[1, 0])[2])
        @test f_ldlt2(2.0) ≈ 0.5
        @test ForwardDiff.derivative(f_ldlt2, 2.0) ≈ -0.25
    end

    @testset "Deep shared DAG and AddMul pivot scoring" begin
        # AddMul-heavy comparison prefers the simpler symbolic diagonal pivot
        A_addmul = Num[2a * b + 3c * d + 4e + 5f 0; 0 a + b]
        F_addmul = @inferred ldlt(A_addmul)
        @test F_addmul.p == [2, 1]
        @test isequal(F_addmul.D[1, 1], a + b)

        @variables x_dag g_dag(..)
        t61 = x_dag
        for _ in 1:61
            t61 = g_dag(t61, t61, x_dag)
        end
        t62 = g_dag(t61, t61, x_dag)
        t63 = g_dag(t62, t62, x_dag)

        for td in (t61, t62, t63)
            F1_dag = @inferred ldlt(reshape([td], 1, 1))
            @test F1_dag.block_sizes == [1]
            @test !SU._iszero(F1_dag.D[1, 1])
            @test isequal(F1_dag.D[1, 1], td)
            @test isequal((F1_dag.L * F1_dag.D * F1_dag.L')[1, 1], td)

            A2_dag = Num[0 td; td 0]
            F2_dag = @inferred ldlt(A2_dag)
            @test F2_dag.block_sizes == [2]
            @test isequal(F2_dag.D[1, 2], td)
            @test all(isequal.(F2_dag.L * F2_dag.D * F2_dag.L', A2_dag[F2_dag.p, F2_dag.p]))
        end
    end

    @testset "Error handling and validation" begin
        @test_throws ArgumentError ldlt([a b; c d])
        @test_throws ArgumentError ldlt(Complex{Num}[a + im * b 0; 0 c])
        @test_throws ArgumentError ldlt(Complex{Num}[a b + im * c; b + im * c d])
        @test_throws DimensionMismatch ldlt([a b c; b d e])
        F2 = ldlt([a 0; 0 b])
        @test_throws DimensionMismatch F2 \ [Num(1)]
        @test_throws DimensionMismatch F2 \ reshape([Num(1)], 1, 1)
        F2z = ldlt([a 0; 0 0])
        @test_throws SingularException F2z \ [Num(1) Num(0); Num(0) Num(1)]
    end
end
