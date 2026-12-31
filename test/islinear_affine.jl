using Symbolics, Test
@variables t, x(t), y(t), z(t)
@test Symbolics.islinear(x + y, [x, y])
@test Symbolics.islinear(x, [x, y])
@test Symbolics.islinear(y, [x, y])
@test !Symbolics.islinear(z, [x, y])

@test Symbolics.isaffine(x + y, [x, y])
@test Symbolics.isaffine(x, [x, y])
@test Symbolics.isaffine(y, [x, y])
@test Symbolics.isaffine(z, [x, y])
@test Symbolics.isaffine(x + y + z, [x, y])

@test Symbolics.isaffine(x + z * y, [x, y])
@test Symbolics.islinear(x + z * y, [x, y])
@test Symbolics.islinear(z * x + z * y, [x, y])
@test Symbolics.islinear(z * (x + y), [x, y])
@test Symbolics.isaffine(z * (x + y), [x, y])

@test Symbolics.isaffine(ifelse(x < 1, y, z), [z])
@test !Symbolics.isaffine(ifelse(x < 1, x, z), [x])

@test !Symbolics.isaffine(ifelse(y < 2, ifelse(x < 1, 0, 1), y), [x])

@testset "ispolynomial and nonpolynomial_terms" begin
    @variables a b c p q
    D = Differential(t)

    check_invariant(ex, vars) = Symbolics.ispolynomial(ex, vars) == isempty(Symbolics.nonpolynomial_terms(ex, vars))

    @testset "polynomials" begin
        @test Symbolics.ispolynomial(0, [p, q])
        @test Symbolics.ispolynomial(3.5, [p, q])
        @test Symbolics.ispolynomial(1 + 2im, [p, q])
        @test Symbolics.ispolynomial(a, [p, q])
        @test Symbolics.ispolynomial(sin(a) / b + exp(c), [p, q])
        @test Symbolics.ispolynomial(p, p)
        @test Symbolics.ispolynomial(p, [p])
        @test Symbolics.ispolynomial(p, (p, q))
        @test Symbolics.ispolynomial(p, Set([p, q]))
        @test Symbolics.ispolynomial(p + q, (v for v in (p, q)))
        @test Symbolics.ispolynomial(p + q, [p, q])
        @test Symbolics.ispolynomial(a * p^2 + sin(b) * q / c + p^3 * q^2 - 7, [p, q])
        @test Symbolics.ispolynomial((p + 2q)^4, [p, q])
        @test Symbolics.ispolynomial(p^0, [p])
        @test Symbolics.ispolynomial(p^1, [p])
        @test Symbolics.ispolynomial(p^(2 // 1) + q^3.0, [p, q])
        @test Symbolics.ispolynomial(a \ p, [p])
        @test Symbolics.ispolynomial(ifelse(a < 1, p^2 + q, 3p - 1), [p, q])
        @test Symbolics.ispolynomial(sin(p) + 1 / p, Num[])
        @test isempty(Symbolics.nonpolynomial_terms(a * p^2 + sin(b) * q / c, [p, q]))
        @test isempty(Symbolics.nonpolynomial_terms(3.5, [p, q]))
        @test isempty(Symbolics.nonpolynomial_terms(sin(p), Num[]))
    end

    @testset "non-polynomials" begin
        for ex in [
                1 / p,
                p^(-2),
                p^(1 // 2),
                p^0.5,
                sqrt(p),
                2^p,
                p^q,
                p^a,
                sin(p),
                exp(p),
                abs(p),
                ifelse(p > 0, p, -p),
                ifelse(a > 0, p, sin(q)),
                (p + 1) / (p - 1),
                (p^2 - 1) / (p - 1),
                p \ a,
            ]
            @test !Symbolics.ispolynomial(ex, [p, q])
            nps = Symbolics.nonpolynomial_terms(ex, [p, q])
            @test !isempty(nps)
            @test nps isa Vector{Num}
        end

        @test isequal(Symbolics.nonpolynomial_terms(p^2 + sin(p) + 2sin(p)^3, [p]), [sin(p)])
        @test isequal(Symbolics.nonpolynomial_terms((p + sin(p)) / a, [p]), [sin(p)])
        @test isequal(Symbolics.nonpolynomial_terms(sin(p) / p, [p]), [sin(p) / p])
        @test isequal(Symbolics.nonpolynomial_terms(p / q, [q]), [p / q])
        @test isequal(Symbolics.nonpolynomial_terms(ifelse(a > 0, p, sin(q)), [p, q]), [sin(q)])
        @test Symbolics.ispolynomial(p / q, [p])

        # AddMul(MUL) with non-integer, negative, complex-real, and complex exponents
        mul_frac = p^(1 // 2) * q + q^2
        @test !Symbolics.ispolynomial(mul_frac, [p, q])
        @test isequal(Symbolics.nonpolynomial_terms(mul_frac, [p, q]), [p^(1 // 2)])
        @test Symbolics.ispolynomial(mul_frac, [q])

        up = Symbolics.unwrap(p)
        uq = Symbolics.unwrap(q)
        neg_dict = SymbolicUtils.ACDict{Symbolics.VartypeT}()
        neg_dict[up] = -2
        neg_dict[uq] = 1
        mul_neg = SymbolicUtils.BSImpl.AddMul{Symbolics.VartypeT}(
            1, neg_dict, SymbolicUtils.AddMulVariant.MUL;
            type = Real, shape = SymbolicUtils.ShapeVecT(), unsafe = true,
        )
        @test !Symbolics.ispolynomial(mul_neg, [p, q])
        nps_neg = Symbolics.nonpolynomial_terms(mul_neg, [p, q])
        @test nps_neg isa Vector{Symbolics.SymbolicT}
        @test length(nps_neg) == 1 && isequal(nps_neg[1], up^(-2))
        @test Symbolics.ispolynomial(mul_neg, [q])

        cx_dict = SymbolicUtils.ACDict{Symbolics.VartypeT}()
        cx_dict[up] = 1 + 2im
        mul_cx = SymbolicUtils.BSImpl.AddMul{Symbolics.VartypeT}(
            1, cx_dict, SymbolicUtils.AddMulVariant.MUL;
            type = Complex, shape = SymbolicUtils.ShapeVecT(), unsafe = true,
        )
        @test !Symbolics.ispolynomial(mul_cx, [p])

        cx_int_dict = SymbolicUtils.ACDict{Symbolics.VartypeT}()
        cx_int_dict[up] = 2 + 0im
        mul_cx_int = SymbolicUtils.BSImpl.AddMul{Symbolics.VartypeT}(
            1, cx_int_dict, SymbolicUtils.AddMulVariant.MUL;
            type = Complex, shape = SymbolicUtils.ShapeVecT(), unsafe = true,
        )
        @test Symbolics.ispolynomial(mul_cx_int, [p])
    end

    @testset "Differential convention" begin
        @test !Symbolics.ispolynomial(D(x), [x])
        @test isequal(Symbolics.nonpolynomial_terms(D(x), [x]), [D(x)])
        @test Symbolics.ispolynomial(D(x)^2 + x * D(x) + sin(t), [x, D(x)])
        @test Symbolics.ispolynomial(D(x), [y])
        @test !Symbolics.ispolynomial(D(sin(x)), [x, D(x)])
    end

    @testset "Complex, Equation, and Array inputs" begin
        cpoly = (p + im * q)^2 + 3p
        @test Symbolics.ispolynomial(cpoly, [p, q])
        @test isempty(Symbolics.nonpolynomial_terms(cpoly, [p, q]))
        @test Symbolics.nonpolynomial_terms(cpoly, [p, q]) isa Vector{Num}

        cnonpoly = p^2 + im * sin(q)
        @test !Symbolics.ispolynomial(cnonpoly, [p, q])
        @test isequal(Symbolics.nonpolynomial_terms(cnonpoly, [p, q]), [sin(q)])

        # Complex variables (wrapped & unwrapped) and compound Complex{Num} in vars
        @variables w::Complex
        @syms z_raw::Complex
        @test Symbolics.ispolynomial(w^2 + 3w + 1, w)
        @test Symbolics.ispolynomial(w^2 + 3w + 1, [w])
        @test Symbolics.ispolynomial(w^2, [Symbolics.unwrap(w)])
        @test Symbolics.ispolynomial(Symbolics.unwrap(w^2), [Symbolics.unwrap(w)])
        @test Symbolics.ispolynomial(conj(w), [w])
        @test Symbolics.ispolynomial(conj(w), [Symbolics.unwrap(w)])
        @test Symbolics.ispolynomial(real(z_raw), [z_raw])
        @test !Symbolics.ispolynomial(1 / w, [w])
        @test !Symbolics.ispolynomial(1 / w, [Symbolics.unwrap(w)])
        @test !Symbolics.ispolynomial(sin(real(w)) + im * imag(w), [w])
        @test !Symbolics.ispolynomial(sin(real(w)) + im * imag(w), [Symbolics.unwrap(w)])
        @test Symbolics.ispolynomial(sin(p), [p + im * q])

        # Scalar and array Equations
        eq_poly = p^2 + q ~ a * p - 1
        @test Symbolics.ispolynomial(eq_poly, [p, q])
        @test isempty(Symbolics.nonpolynomial_terms(eq_poly, [p, q]))
        @test Symbolics.nonpolynomial_terms(eq_poly, [p, q]) isa Vector{Symbolics.SymbolicT}

        eq_nonpoly = p^2 + sin(p) ~ 1 / q + sin(p)
        @test !Symbolics.ispolynomial(eq_nonpoly, [p, q])
        nps_eq = Symbolics.nonpolynomial_terms(eq_nonpoly, [p, q])
        @test nps_eq isa Vector{Symbolics.SymbolicT}
        @test issetequal(nps_eq, [Symbolics.unwrap(sin(p)), Symbolics.unwrap(1 / q)])

        arr_poly = [p^2 + q, a * p - q^3]
        @test Symbolics.ispolynomial(arr_poly, [p, q])
        @test Symbolics.nonpolynomial_terms(arr_poly, [p, q]) isa Vector{Num}
        @test isempty(Symbolics.nonpolynomial_terms(arr_poly, [p, q]))

        arr_nonpoly = [p^2 + sin(p), 1 / q + sin(p)]
        @test !Symbolics.ispolynomial(arr_nonpoly, [p, q])
        nps_arr = Symbolics.nonpolynomial_terms(arr_nonpoly, [p, q])
        @test nps_arr isa Vector{Num}
        @test issetequal(nps_arr, [sin(p), 1 / q])

        # Heterogeneous and nested arrays return Vector{SymbolicT}
        @test Symbolics.nonpolynomial_terms(Any[p + sin(p)], [p]) isa Vector{Symbolics.SymbolicT}
        @test isequal(Symbolics.nonpolynomial_terms(Any[p + sin(p)], [p]), [Symbolics.unwrap(sin(p))])
        @test Symbolics.nonpolynomial_terms([[p + sin(p)]], [p]) isa Vector{Symbolics.SymbolicT}
        @test isequal(Symbolics.nonpolynomial_terms([[p + sin(p)]], [p]), [Symbolics.unwrap(sin(p))])

        # Unwrapped SymbolicT returns Vector{SymbolicT}
        uex = Symbolics.unwrap(p^2 + sin(p))
        @test !Symbolics.ispolynomial(uex, Symbolics.unwrap(p))
        unps = Symbolics.nonpolynomial_terms(uex, Symbolics.unwrap(p))
        @test unps isa Vector{Symbolics.SymbolicT}
        @test isequal(unps, [Symbolics.unwrap(sin(p))])

        uarr = Symbolics.unwrap.(arr_nonpoly)
        @test Symbolics.nonpolynomial_terms(uarr, [p, q]) isa Vector{Symbolics.SymbolicT}
        @test Symbolics.ispolynomial([1.0, 2.0], [p])
        @test Symbolics.nonpolynomial_terms([1.0, 2.0], [p]) isa Vector{Symbolics.SymbolicT}
    end

    @testset "Indexed, sliced, and array variables" begin
        @register_symbolic arr_fun(u::AbstractArray)
        @variables u[1:3] v(t)[1:3] M[1:3, 1:3] k::Int

        @test Symbolics.ispolynomial(u[1]^2 + sin(u[2]), [u[1]])
        @test !Symbolics.ispolynomial(u[1]^2 + sin(u[2]), [u[1], u[2]])
        @test !Symbolics.ispolynomial(u[1] + arr_fun(u), [u[1]])
        @test isequal(Symbolics.nonpolynomial_terms(u[1] + arr_fun(u), [u[1]]), [arr_fun(u)])
        @test !Symbolics.ispolynomial(u[1] + arr_fun(u[1:2]), [u[1]])

        # Consistent whole-array handling for Sym (u) and Term (v(t)) when an element is in vars
        @test Symbolics.ispolynomial(u, [u[1]])
        @test Symbolics.ispolynomial(v, [v[1]])
        @test Symbolics.ispolynomial(u + u, [u[1]])
        @test Symbolics.ispolynomial(v + v, [v[1]])
        @test !Symbolics.ispolynomial(arr_fun(v), [v[1]])

        # Array equations must not crash and must preserve invariant
        for (eq, vs) in [
                (D(v) ~ v, [v]),
                (u ~ sin.(u), [u]),
                ([D(v) ~ v], [v]),
                (u ~ u .^ 2, [u]),
            ]
            @test check_invariant(eq, vs)
        end
        @test !Symbolics.ispolynomial(D(v) ~ v, [v])
        @test isequal(Symbolics.nonpolynomial_terms(D(v) ~ v, [v]), [Symbolics.unwrap(D(v))])
        @test !Symbolics.ispolynomial(u ~ sin.(u), [u])
        @test isequal(Symbolics.nonpolynomial_terms(u ~ sin.(u), [u]), [Symbolics.unwrap(sin.(u))])
        @test !Symbolics.ispolynomial([D(v) ~ v], [v])
        @test isequal(Symbolics.nonpolynomial_terms([D(v) ~ v], [v]), [Symbolics.unwrap(D(v))])

        # Whole array variable and polynomial ArrayOps / indexed polynomial arrays
        @test Symbolics.ispolynomial(u[1]^2 + 3u[2] * u[3], u)
        @test Symbolics.ispolynomial(u[1]^2 + 3u[2] * u[3], [u])
        @test Symbolics.ispolynomial(u .+ u, u)
        @test Symbolics.ispolynomial(u .^ 2, u)
        @test Symbolics.ispolynomial(sum(u), u)
        @test Symbolics.ispolynomial(prod(u), u)
        @test Symbolics.ispolynomial(u[1:2], u)
        @test Symbolics.ispolynomial(M * u, u)
        @test Symbolics.ispolynomial((M * u)[1], u)
        @test Symbolics.ispolynomial((u + u)[1], u)
        @test !Symbolics.ispolynomial(sin.(u), u)
        @test isequal(Symbolics.nonpolynomial_terms(sin.(u), u), [Symbolics.unwrap(sin.(u))])
        @test !Symbolics.ispolynomial(sum(sin.(u)), u)
        @test check_invariant(sum(sin.(u)), u)
        @test !Symbolics.ispolynomial((sin.(u))[1], u)
        @test check_invariant((sin.(u))[1], u)
        @test !Symbolics.ispolynomial(u[1]^2 + sin(u[2]), u)
        @test isequal(Symbolics.nonpolynomial_terms(u[1]^2 + sin(u[2]), u), [sin(u[2])])
        @test Symbolics.ispolynomial(u[k]^2 + 1, [u])
        @test !Symbolics.ispolynomial(u[k]^2 + 1, [u, k])

        # Array slices in vars
        @test Symbolics.ispolynomial(u[1], [u[1:2]])
        @test Symbolics.ispolynomial(u[1:2], [u[1:2]])
        @test Symbolics.ispolynomial(u[1:2] .+ u[1:2], [u[1:2]])
        @test !Symbolics.ispolynomial(sin(u[1]), u[1:2])
        @test !Symbolics.ispolynomial(sin(u[1]), [u[1:2]])
        @test Symbolics.ispolynomial(sin(u[3]), [u[1:2]])
        @test !Symbolics.ispolynomial(sin.(u[1:2]), [u[1:2]])
        @test !Symbolics.ispolynomial(sin(M[1, 2]), [M[1:2, 2]])
        @test Symbolics.ispolynomial(sin(M[3, 2]), [M[1:2, 2]])
        @test Symbolics.ispolynomial(sin(M[1, 1]), [M[1:2, 2]])
        @test !Symbolics.ispolynomial(sin(M[2, 1]), [M[:, 1]])
        @test Symbolics.ispolynomial(sin(M[2, 2]), [M[:, 1]])

        # Time-dependent array variables and slices
        @test Symbolics.ispolynomial(v[1]^2 + sin(v[2]), [v[1]])
        @test !Symbolics.ispolynomial(v[1]^2 + v[2], [v[1], t])
        @test Symbolics.ispolynomial(v[1]^2 + v[2], v)
        @test Symbolics.ispolynomial(v[1], [v[1:2], t])
        @test Symbolics.ispolynomial(v[1]^2 + 3t * v[2] + 1, [v[1:2], t])
        @test !Symbolics.ispolynomial(v[3], [v[1:2], t])
        @test !Symbolics.ispolynomial(sin(v[1]), [v[1:2], t])

        # BSImpl.ArrayMaker (polynomial and non-polynomial)
        am_poly = SymbolicUtils.BSImpl.ArrayMaker{Symbolics.VartypeT}(
            [(1:1,), (2:2,)],
            Symbolics.SArgsT((Symbolics.unwrap(p^2 + 1), Symbolics.unwrap(2q)));
            type = Vector{Real}, shape = SymbolicUtils.ShapeVecT((1:2,)),
        )
        @test Symbolics.ispolynomial(am_poly, [p, q])
        @test isempty(Symbolics.nonpolynomial_terms(am_poly, [p, q]))

        am_nonpoly = SymbolicUtils.BSImpl.ArrayMaker{Symbolics.VartypeT}(
            [(1:1,), (2:2,)],
            Symbolics.SArgsT((Symbolics.unwrap(p^2 + 1), Symbolics.unwrap(sin(q))));
            type = Vector{Real}, shape = SymbolicUtils.ShapeVecT((1:2,)),
        )
        @test !Symbolics.ispolynomial(am_nonpoly, [p, q])
        @test isequal(Symbolics.nonpolynomial_terms(am_nonpoly, [p, q]), [Symbolics.unwrap(sin(q))])
        @test check_invariant(am_nonpoly, [p, q])
    end

    @testset "DAG memoization (linear in unique subexpressions)" begin
        e = p + 1
        for _ in 1:40
            e = (e + q) * (e + 1)
        end
        # Warmup compilation before timing
        @test Symbolics.ispolynomial(p + q, [p, q])
        @test isempty(Symbolics.nonpolynomial_terms(p + q, [p, q]))

        t_poly = @elapsed res_poly = Symbolics.ispolynomial(e, [p, q])
        @test res_poly
        @test t_poly < 0.05

        t_nps = @elapsed nps_dag = Symbolics.nonpolynomial_terms(e, [p, q])
        @test isempty(nps_dag)
        @test t_nps < 0.05

        e_bad = p + sin(q)
        for _ in 1:40
            e_bad = (e_bad + p) * (e_bad + 1)
        end
        t_bad = @elapsed res_bad = Symbolics.ispolynomial(e_bad, [p, q])
        @test !res_bad
        @test t_bad < 0.05

        t_bad_nps = @elapsed nps_bad = Symbolics.nonpolynomial_terms(e_bad, [p, q])
        @test isequal(nps_bad, [sin(q)])
        @test t_bad_nps < 0.05
    end

    @testset "type inference" begin
        up = Symbolics.unwrap(p)
        uex = Symbolics.unwrap(p^2 + sin(q))
        @test @inferred(Symbolics.ispolynomial(p^2 + q, [p, q])) === true
        @test @inferred(Symbolics.ispolynomial(uex, [up])) === true
        @test @inferred(Symbolics.ispolynomial(p + im * q, [p, q])) === true
        @test @inferred(Symbolics.ispolynomial(p^2 ~ q, [p, q])) === true
        @test @inferred(Symbolics.ispolynomial([p^2, q], [p, q])) === true
        @test @inferred(Symbolics.ispolynomial(3.0, [p, q])) === true

        @test @inferred(Symbolics.nonpolynomial_terms(p^2 + sin(p), [p])) isa Vector{Num}
        @test @inferred(Symbolics.nonpolynomial_terms(uex, [up])) isa Vector{Symbolics.SymbolicT}
        @test @inferred(Symbolics.nonpolynomial_terms(p + im * sin(q), [p, q])) isa Vector{Num}
        @test @inferred(Symbolics.nonpolynomial_terms(p ~ sin(q), [p, q])) isa Vector{Symbolics.SymbolicT}
        @test @inferred(Symbolics.nonpolynomial_terms([p, sin(q)], [p, q])) isa Vector{Num}
        @test @inferred(Symbolics.nonpolynomial_terms([uex], [up])) isa Vector{Symbolics.SymbolicT}
        @test @inferred(Symbolics.nonpolynomial_terms(3.0, [p])) isa Vector{Symbolics.SymbolicT}
    end
end
