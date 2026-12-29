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

@testset "Block-decomposed `symbolic_linear_solve`" begin
    using Random: MersenneTwister, randperm

    # Blocks of sizes 1 (zero rhs), 1 (unit coeff), 1 (symbolic coeff), 2, and 3 -> 8x8 system
    @variables u[1:8] r[1:8] c1 a21 a22 b21 b22 m3[1:4]
    u_vec = collect(u)
    r_vec = collect(r)

    A_full = zeros(Num, 8, 8)
    b_full = zeros(Num, 8)

    # 1x1 block with zero rhs
    A_full[1, 1] = c1
    b_full[1] = 0
    # 1x1 block with unit coefficient
    A_full[2, 2] = 1
    b_full[2] = r[2]
    # 1x1 block with symbolic coefficient
    A_full[3, 3] = c1 + 2
    b_full[3] = r[3]
    # 2x2 block
    A_full[4:5, 4:5] = [a21 a22; b21 b22]
    b_full[4:5] = [r[4], r[5]]
    # 3x3 connected block (mix of symbolic and numeric entries keeps simplify fast)
    A_full[6:8, 6:8] = [m3[1] 2 m3[2]; 1 m3[3] -1; m3[4] 1 3]
    b_full[6:8] = [r[6], r[7], r[8]]

    block_params = [
        Set(unwrap.([c1])),
        Set(unwrap.([r[2]])),
        Set(unwrap.([c1, r[3]])),
        Set(unwrap.([a21, a22, b21, b22, r[4], r[5]])),
        Set(unwrap.([a21, a22, b21, b22, r[4], r[5]])),
        Set(unwrap.(vcat(collect(m3), r[6:8]))),
        Set(unwrap.(vcat(collect(m3), r[6:8]))),
        Set(unwrap.(vcat(collect(m3), r[6:8]))),
    ]
    all_params = collect(
        union(
            [c1, a21, a22, b21, b22],
            collect(m3),
            r_vec,
        )
    )

    eqs_diag = [sum(A_full[i, j] * u_vec[j] for j in 1:8) ~ b_full[i] for i in 1:8]

    rng = MersenneTwister(1234)
    perms = [
        (collect(1:8), collect(1:8)),
        (randperm(rng, 8), randperm(rng, 8)),
        (randperm(rng, 8), randperm(rng, 8)),
    ]

    for (perm_idx, (rp, cp)) in enumerate(perms)
        eqs_p = eqs_diag[rp]
        vars_p = u_vec[cp]
        A_p = A_full[rp, cp]
        b_p = b_full[rp]

        # Cover `simplify = true` on a permuted case and `simplify = false` across all permutations
        simplify_flags = perm_idx == 2 ? (false, true) : (false,)
        for do_simplify in simplify_flags
            sol = Symbolics.symbolic_linear_solve(eqs_p, vars_p; simplify = do_simplify)
            @test sol isa Vector{Symbolics.SymbolicT}
            @test length(sol) == 8

            # Verify no cross-block variables leak into any block solution
            for (idx, orig_col) in enumerate(cp)
                if orig_col == 1
                    @test isequal(unwrap_const(sol[idx]), 0)
                else
                    sol_vars = Set(unwrap.(Symbolics.get_variables(sol[idx])))
                    @test issubset(sol_vars, block_params[orig_col])
                end
            end

            # Verify exact numerical agreement against LinearAlgebra \ at random points
            for trial in 1:3
                vals = Dict(p => rand(rng) + 1.5 for p in all_params)
                A_num = Float64.(value.(substitute.(A_p, Ref(vals))))
                b_num = Float64.(value.(substitute.(b_p, Ref(vals))))
                sol_num = Float64.(value.(substitute.(sol, Ref(vals))))
                @test sol_num ≈ A_num \ b_num
            end
        end

        # Also verify `_solve` preserves Vector{Num} and Matrix{Num} container types
        sol_vec = Symbolics._solve(copy(A_p), copy(b_p), false)
        @test sol_vec isa Vector{Num}
        if perm_idx == 2
            sol_mat = Symbolics._solve(copy(A_p), copy(A_p), true)
            @test sol_mat isa Matrix{Num}
            vals = Dict(p => rand(rng) + 1.5 for p in all_params)
            @test Float64.(value.(substitute.(sol_mat, Ref(vals)))) ≈ Matrix{Float64}(I, 8, 8)
        end
    end
end

@testset "Structurally and algebraically singular multi-block systems" begin
    @variables a b c d e f x y z w

    # 2x2 block + all-zero row
    A_zero_row = Num[a b 0; c d 0; 0 0 0]
    @test_throws SingularException Symbolics.symbolic_linear_solve(
        [a * x + b * y ~ 1, c * x + d * y ~ 2, 0 ~ 3], [x, y, z]
    )
    @test isequal(det(A_zero_row; laplace = true), 0)
    @test isequal(det(A_zero_row; laplace = false), 0)

    # 2x2 block + all-zero column (rows form a single component, column 3 is isolated)
    A_zero_col = Num[a b 0; c d 0; e f 0]
    @test_throws SingularException Symbolics.symbolic_linear_solve(
        [a * x + b * y ~ 1, c * x + d * y ~ 2, e * x + f * y ~ 3], [x, y, z]
    )
    @test isequal(det(A_zero_col; laplace = true), 0)
    @test isequal(det(A_zero_col; laplace = false), 0)

    # Unbalanced 2x1 + 1x2 components (no zero rows or zero columns)
    A_unbal = Num[a 0 0; b 0 0; 0 c d]
    @test_throws SingularException Symbolics.symbolic_linear_solve(
        [a * x ~ 1, b * x ~ 2, c * y + d * z ~ 3], [x, y, z]
    )
    @test isequal(det(A_unbal; laplace = true), 0)
    @test isequal(det(A_unbal; laplace = false), 0)

    # Balanced 2x2 + 2x2 where one block is algebraically singular
    A_alg_sing = Num[a 2a 0 0; b 2b 0 0; 0 0 c d; 0 0 e f]
    @test_throws SingularException Symbolics.symbolic_linear_solve(
        [a * x + 2a * y ~ 1, b * x + 2b * y ~ 2, c * z + d * w ~ 3, e * z + f * w ~ 4],
        [x, y, z, w],
    )
    @test isequal(det(A_alg_sing; laplace = true), 0)
    @test isequal(det(A_alg_sing; laplace = false), 0)
end

@testset "Block-decomposed `LinearAlgebra.det` (Num, Complex{Num}, views, permutations)" begin
    using Random: MersenneTwister, randperm

    @variables p[1:14] q[1:14]
    # 1x1 + 2x2 + 3x3 = 6x6 real symbolic matrix
    A_real = zeros(Num, 6, 6)
    A_real[1, 1] = p[1]
    A_real[2:3, 2:3] = [p[2] p[3]; p[4] p[5]]
    A_real[4:6, 4:6] = [p[6] p[7] p[8]; p[9] p[10] p[11]; p[12] p[13] p[14]]

    # 1x1 + 2x2 + 3x3 = 6x6 complex symbolic matrix
    A_cplx = zeros(Complex{Num}, 6, 6)
    A_cplx[1, 1] = p[1] + q[1] * im
    A_cplx[2:3, 2:3] = [
        p[2] + q[2] * im p[3] + q[3] * im;
        p[4] + q[4] * im p[5] + q[5] * im
    ]
    A_cplx[4:6, 4:6] = [
        p[6] + q[6] * im p[7] + q[7] * im p[8] + q[8] * im;
        p[9] + q[9] * im p[10] + q[10] * im p[11] + q[11] * im;
        p[12] + q[12] * im p[13] + q[13] * im p[14] + q[14] * im
    ]

    # Explicit permutations covering all 4 parity pairs: (even, even), (even, odd), (odd, even), (odd, odd)
    even_p = [2, 3, 1, 5, 6, 4] # two 3-cycles -> sign +1
    odd_p = [2, 1, 4, 3, 6, 5]  # three 2-cycles -> sign -1
    rng = MersenneTwister(9876)
    perm_pairs = [
        (collect(1:6), collect(1:6)),
        (even_p, even_p),
        (even_p, odd_p),
        (odd_p, even_p),
        (odd_p, odd_p),
        (randperm(rng, 6), randperm(rng, 6)),
    ]

    for (rp, cp) in perm_pairs
        Ap_real = A_real[rp, cp]
        Ap_cplx = A_cplx[rp, cp]

        for laplace in (true, false)
            d_real = det(Ap_real; laplace = laplace)
            d_cplx = det(Ap_cplx; laplace = laplace)
            @test d_real isa Num
            @test d_cplx isa Complex{Num}

            for trial in 1:3
                vals = Dict(
                    (collect(p) .=> (rand(rng, 14) .+ 0.5))...,
                    (collect(q) .=> (rand(rng, 14) .- 0.5))...,
                )
                A_real_num = Float64.(value.(substitute.(Ap_real, Ref(vals))))
                d_real_num = Float64(value(substitute(d_real, vals)))
                @test d_real_num ≈ det(A_real_num)

                A_cplx_num = ComplexF64.(
                    value.(substitute.(real.(Ap_cplx), Ref(vals))),
                    value.(substitute.(imag.(Ap_cplx), Ref(vals))),
                )
                d_cplx_num = ComplexF64(
                    value(substitute(real(d_cplx), vals)),
                    value(substitute(imag(d_cplx), vals)),
                )
                @test d_cplx_num ≈ det(A_cplx_num)
            end
        end
    end

    # Views and transpose on permuted block matrix
    Ap_view_host = zeros(Num, 8, 8)
    Ap_view_host[2:7, 2:7] = A_real[odd_p, even_p]
    V = @view Ap_view_host[2:7, 2:7]
    vals = Dict(collect(p) .=> (rand(rng, 14) .+ 0.5))
    expected_det = det(Float64.(value.(substitute.(Matrix(V), Ref(vals)))))
    for laplace in (true, false)
        @test Float64(value(substitute(det(V; laplace = laplace), vals))) ≈ expected_det
        @test Float64(value(substitute(det(transpose(V); laplace = laplace), vals))) ≈ expected_det
    end

    # Non-1-based indexing throws ArgumentError (matching LinearAlgebra.det)
    struct ZeroBasedMat{T} <: AbstractMatrix{T}
        data::Matrix{T}
    end
    Base.size(M::ZeroBasedMat) = size(M.data)
    Base.axes(M::ZeroBasedMat) = (0:(size(M.data, 1) - 1), 0:(size(M.data, 2) - 1))
    Base.getindex(M::ZeroBasedMat, i::Int, j::Int) = M.data[i + 1, j + 1]
    @test_throws ArgumentError det(ZeroBasedMat(A_real); laplace = true)
    @test_throws ArgumentError det(ZeroBasedMat(A_real); laplace = false)

    # Abstract-eltype Matrix{RCNum} (mixed Num and Complex{Num} blocks, plus singular cases)
    z0 = Num(0)
    A_rc_bal = Symbolics.RCNum[
        p[1] z0 z0 z0;
        z0 p[2] + q[2] * im p[3] z0;
        z0 p[4] p[5] + q[5] * im z0;
        z0 z0 z0 p[6]
    ]
    A_rc_p = A_rc_bal[[2, 4, 1, 3], [3, 1, 4, 2]]
    d_rc = det(A_rc_p; laplace = true)
    vals_rc = Dict(
        (collect(p[1:6]) .=> (rand(rng, 6) .+ 0.5))...,
        (collect(q[1:6]) .=> (rand(rng, 6) .- 0.5))...,
    )
    A_rc_num = ComplexF64.(
        value.(substitute.(real.(A_rc_p), Ref(vals_rc))),
        value.(substitute.(imag.(A_rc_p), Ref(vals_rc))),
    )
    d_rc_num = ComplexF64(
        value(substitute(real(d_rc), vals_rc)),
        value(substitute(imag(d_rc), vals_rc)),
    )
    @test d_rc_num ≈ det(A_rc_num)

    A_rc_unbal = Symbolics.RCNum[p[1] z0 z0; p[2] + q[2] * im z0 z0; z0 p[3] p[4]]
    @test isequal(det(A_rc_unbal; laplace = true), 0)
    A_rc_algsing = Symbolics.RCNum[
        p[1] 2p[1] z0 z0;
        p[2] 2p[2] z0 z0;
        z0 z0 p[3] + q[3] * im p[4];
        z0 z0 p[5] p[6]
    ]
    @test isequal(det(A_rc_algsing; laplace = true), 0)

    # Larger decoupled system: 6 blocks of 2x2 = 12x12 (12! ~ 4.8e8 without block decomposition)
    @variables k_blk[1:6, 1:4] b_blk[1:12] v_blk[1:12]
    A12 = zeros(Num, 12, 12)
    eqs12 = Equation[]
    for blk in 1:6
        i1, i2 = 2blk - 1, 2blk
        A12[i1, i1] = k_blk[blk, 1]
        A12[i1, i2] = k_blk[blk, 2]
        A12[i2, i1] = k_blk[blk, 3]
        A12[i2, i2] = k_blk[blk, 4]
        push!(eqs12, k_blk[blk, 1] * v_blk[i1] + k_blk[blk, 2] * v_blk[i2] ~ b_blk[i1])
        push!(eqs12, k_blk[blk, 3] * v_blk[i1] + k_blk[blk, 4] * v_blk[i2] ~ b_blk[i2])
    end
    rp12 = randperm(rng, 12)
    cp12 = randperm(rng, 12)
    A12_p = A12[rp12, cp12]
    d12 = det(A12_p; laplace = true)
    sol12 = Symbolics.symbolic_linear_solve(eqs12[rp12], collect(v_blk)[cp12])
    vals12 = Dict(
        (vec(collect(k_blk)) .=> (rand(rng, 24) .+ 1.0))...,
        (collect(b_blk) .=> (rand(rng, 12) .+ 0.5))...,
    )
    A12_num = Float64.(value.(substitute.(A12_p, Ref(vals12))))
    b12_num = Float64.(value.(substitute.(collect(b_blk)[rp12], Ref(vals12))))
    @test Float64(value(substitute(d12, vals12))) ≈ det(A12_num)
    @test Float64.(value.(substitute.(sol12, Ref(vals12)))) ≈ A12_num \ b12_num
end
