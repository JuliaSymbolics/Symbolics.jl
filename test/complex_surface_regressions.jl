using Test
using Symbolics
using SymbolicUtils
using Latexify
using LinearAlgebra
using SparseArrays


_reg_num_fn(x::Number) = x
@register_symbolic _reg_num_fn(x::Number)::Complex
_reg_cplx_fn(x::Complex) = abs2(x)
@register_symbolic _reg_cplx_fn(x::Complex)

@testset "complex feature surfaces" begin
    @testset "#1391 cis construction, differentiation, and codegen" begin
        @variables x::Real

        c = cis(x)
        @test c isa CNum

        fexpr = 1 + c
        f = build_function(fexpr, x; expression = Val(false))
        @test f(0.37) ≈ 1 + cis(0.37)

        D = Differential(x)
        dex = expand_derivatives(D(fexpr))
        df = build_function(dex, x; expression = Val(false))
        @test df(0.37) ≈ im * cis(0.37)
    end

    @testset "#1674 compact conjugated complex exponential differentiation" begin
        @variables y::Real
        D = Differential(y)
        phase = exp(im * y)
        @test phase isa CNum
        dex = expand_derivatives(D(conj(phase)))
        @test !Symbolics.is_derivative(dex)
        f = build_function(dex, y; expression = Val(false))
        @test f(0.37) ≈ conj(im * exp(0.37im))
    end

    @testset "#389 #416 complex Latexify" begin
        eqn(s) = "\\begin{equation}\n" * s * "\n\\end{equation}\n"
        @syms sx::Real
        @test string(latexify(im * sx)) == eqn(raw"\mathit{i} ~ \mathtt{sx}")

        @variables x::Real z::Complex a::Real b::Real
        @test string(latexify(z)) == eqn("z")
        @test string(latexify(im * x)) == eqn(raw"\mathit{i} ~ x")
        @test string(latexify(exp(im * x))) == eqn(raw"e^{\mathit{i} ~ x}")
        @test string(latexify(Complex(a, b))) == eqn(raw"a + b ~ \mathit{i}")

        @test sprint(show, MIME"text/latex"(), z) == "\$\$ " * eqn("z") * " \$\$"
        @test sprint(show, MIME"text/latex"(), exp(im * x)) == "\$\$ " * eqn(raw"e^{\mathit{i} ~ x}") * " \$\$"
    end

    @testset "numeric codomains narrow and widen correctly" begin
        @variables z::Complex
        @test real(z) isa Num
        @test imag(z) isa Num
        @test abs(z) isa Num
        @test abs2(z) isa Num
        @test angle(z) isa Num
        @test conj(z) isa CNum
    end

    @testset "explicit Cartesian representation remains interoperable" begin
        @variables a::Real b::Real z::Complex
        cart = Complex(a, b)
        value = 0.7 + 1.3im
        for fop in (exp, sin, cos, log, sqrt)
            ex = fop(cart)
            fn = build_function(ex, a, b; expression = Val(false))
            @test fn(real(value), imag(value)) ≈ fop(value)
        end

        mixed = z + cart
        @test mixed isa CNum
        fmixed = build_function(mixed, z, a, b; expression = Val(false))
        @test fmixed(0.2 - 0.4im, real(value), imag(value)) ≈ 0.2 - 0.4im + value

        promoted = [z, cart]
        @test eltype(promoted) == CNum
    end

    @testset "real-valued complex magnitudes" begin
        @variables z::Complex n::Number
        for op in (abs, abs2, angle), x in (z, n, CNum(1 + 2im))
            expr = op(x)
            @test expr isa Num
            if x === z || x === n
                f = build_function(expr, x; expression = Val(false))
                @test f(1 + 2im) ≈ op(1 + 2im)
            end
        end
    end

    @testset "Cartesian complex operations at extreme magnitudes" begin
        @variables a b p
        z = Complex(a, b)
        for op in (log, sqrt, z -> z^0.5, z -> z^(1 // 2))
            expr = op(z)
            @test expr isa Complex{Num}
            f = build_function(expr, a, b; expression = Val(false))
            for v in (1.0e200 + 0.0im, 1.0e-200 + 0.0im, complex(-1.0e200, -0.0), complex(1.0e308, 1.0e308))
                @test isapprox(f(reim(v)...), op(v); rtol = 1.0e-12, atol = 0)
            end
        end
        expr = z^p
        @test expr isa Complex{Num}
        f = build_function(expr, a, b, p; expression = Val(false))
        @test isapprox(f(1.0e-200, 0.0, 0.5), (1.0e-200 + 0.0im)^0.5; rtol = 1.0e-12, atol = 0)
    end

    @testset "Cartesian square root differentiates with respect to real components" begin
        @variables a b
        z = 1.0 + 2.0im
        expr = real(sqrt(Complex(a, b)))
        for (var, partial) in ((a, 1), (b, im))
            f = build_function(Symbolics.derivative(expr, var), a, b; expression = Val(false))
            @test f(reim(z)...) ≈ real(partial / (2sqrt(z)))
        end
    end

    @testset "atomic polynomial projections" begin
        @variables x y
        @test iszero(simplify(CNum(Complex(x, y)) - (x + im * y); expand = true))
        z = (x + im * y) * (y + im)
        @test iszero(simplify(real(z) - (x * y - y); expand = true))
        @test iszero(simplify(imag(z) - (x + y^2); expand = true))
        for coefficient in (2im, complex(big"0.125", big"0.375"))
            subs, filtered = Symbolics.filter_poly(x + coefficient, x)
            @test Symbolics.check_polynomial(filtered)
            @test count(==(im), values(subs)) == 1
        end
    end

    @testset "general numeric wrapper reaches high-level differentiation" begin
        @variables z::Complex w::Complex

        dz = Symbolics.derivative(z^2 + im * z, z)
        @test dz isa CNum
        @test iszero(simplify(dz - (2z + im)))

        g = Symbolics.gradient(z * w + im * z, [z, w])
        @test length(g) == 2
        @test iszero(simplify(g[1] - (w + im)))
        @test iszero(simplify(g[2] - z))

        J = Symbolics.jacobian([z^2 + w, im * z + w^2], [z, w])
        @test size(J) == (2, 2)
        @test iszero(simplify(J[1, 1] - 2z))
        @test isone(simplify(J[1, 2]))
        @test iszero(simplify(J[2, 1] - im))
        @test iszero(simplify(J[2, 2] - 2w))

        Js = Symbolics.sparsejacobian([z^2 + w, im * z + w^2], [z, w])
        @test Js isa SparseMatrixCSC
        @test iszero(simplify(Js[1, 1] - 2z))
        @test iszero(simplify(Js[2, 1] - im))

        H = Symbolics.hessian(im * z^2 + z * w, [z, w])
        @test size(H) == (2, 2)
        @test iszero(simplify(H[1, 1] - 2im))
        @test isone(simplify(H[1, 2]))
        @test isone(simplify(H[2, 1]))
        @test iszero(simplify(H[2, 2]))

        Hs = Symbolics.sparsehessian(im * z^2 + z * w, [z, w])
        @test Hs isa SparseMatrixCSC
        @test iszero(simplify(Hs[1, 1] - 2im))
        @test isone(simplify(Hs[1, 2]))
        @test isone(simplify(Hs[2, 1]))
    end

    @testset "mixed-domain differentiation" begin
        @variables x::Real y::Real z::Complex
        same(a, b) = iszero(simplify(a - b; expand = true))

        @testset "complex expressions of real variables" begin
            J = Symbolics.jacobian([im * x], [x])
            Js = Symbolics.sparsejacobian([im * x], [x])
            @test J isa Matrix{CNum}
            @test Js isa SparseMatrixCSC{CNum}
            @test all(same.(J, [im;;]))
            @test all(same.(Js, J))

            H = Symbolics.hessian(im * x^2, [x])
            Hs = Symbolics.sparsehessian(im * x^2, [x])
            @test H isa Matrix{CNum}
            @test Hs isa SparseMatrixCSC{CNum}
            @test all(same.(H, [2im;;]))
            @test all(same.(Hs, H))

            @test same(Symbolics.derivative(im * x, x), im)
            @test all(same.(Symbolics.gradient(im * x * y, [x, y]), [im * y, im * x]))
        end

        @testset "real expressions of complex variables" begin
            @test all(iszero, Symbolics.jacobian([x^2], [z]))
            @test all(iszero, Symbolics.hessian(x^2, [z]))
        end

        @testset "mixed expressions and variables" begin
            J = Symbolics.jacobian([x * z, x^2 + im * z], [x, z])
            Js = Symbolics.sparsejacobian([x * z, x^2 + im * z], [x, z])
            @test all(same.(J, [z x; 2x im]))
            @test all(same.(Js, J))

            H = Symbolics.hessian(x^2 * z + im * x, [x, z])
            Hs = Symbolics.sparsehessian(x^2 * z + im * x, [x, z])
            Hl = Symbolics.sparsehessian(x^2 * z + im * x, [x, z]; full = false)
            @test all(same.(H, [2z 2x; 2x 0]))
            @test all(same.(Hs, H))
            @test all(same.(Hl, [2z 0; 2x 0]))
        end

        @testset "Cartesian expressions of real variables" begin
            c = Complex(x, y)^2
            @test all(same.(Symbolics.jacobian([c], [x, y]), [2x + 2im * y 2im * x - 2y]))
            @test all(same.(Symbolics.hessian(c, [x, y]), [2 2im; 2im -2]))
        end

        @testset "real inputs return Num containers" begin
            @test Symbolics.jacobian([x^2 * y], [x, y]) isa Matrix{Num}
            @test Symbolics.sparsejacobian([x^2 * y], [x, y]) isa SparseMatrixCSC{Num}
            @test Symbolics.hessian(x^2 * y, [x, y]) isa Matrix{Num}
            @test Symbolics.sparsehessian(x^2 * y, [x, y]) isa SparseMatrixCSC{Num}
            @test Symbolics.gradient(x^2 * y, [x, y]) isa Vector{Num}
            @test Symbolics.derivative(x^2 * y, x) isa Num
        end
    end

    @testset "general numeric wrapper reaches symbolic linear algebra" begin
        @variables z::Complex w::Complex
        M = [z 1; 1 w]

        @test lu(M; check = false) isa LinearAlgebra.LU
        @test iszero(
            simplify_fractions(
                expand(
                    det(M; laplace = false) - det(M; laplace = true)
                )
            )
        )

        Minv = inv(M; laplace = false)
        ident = simplify.(M * Minv)
        @test isone(ident[1, 1])
        @test iszero(ident[1, 2])
        @test iszero(ident[2, 1])
        @test isone(ident[2, 2])

        Mex = exp([z zero(z); zero(w) w])
        @test Mex isa Symbolics.Arr{CNum, 2}
    end

    @testset "complex symbolic arrays preserve result domains" begin
        @variables (v::Complex)[1:2]
        nv = norm(v)
        @test nv isa Num
    end

    @testset "complex symbolic linear systems" begin
        @variables z::Complex w::Complex

        scalar_sol = symbolic_linear_solve(z + im ~ 0, z)
        @test iszero(simplify(scalar_sol + im))

        sols = symbolic_linear_solve([z + w ~ 1, z - w ~ im], [z, w])
        @test length(sols) == 2
        @test iszero(simplify(sols[1] - (1 + im) / 2))
        @test iszero(simplify(sols[2] - (1 - im) / 2))
    end

    @testset "semi-polynomial forms preserve complex coefficients" begin
        @variables x::Real y::Real
        expr = im * x + (1 + im) * y + 2

        A, c = semilinear_form([expr], [x, y])
        @test iszero(simplify(A[1, 1] - im))
        @test iszero(simplify(A[1, 2] - (1 + im)))
        @test iszero(simplify((A * [x, y] + c)[1] - expr))

        qexpr = im * x^2 + (1 + im) * x * y + 2y + 3
        Aq, Bq, v2, cq = semiquadratic_form([qexpr], [x, y])
        @test iszero(simplify((Aq * [x, y] + Bq * v2 + cq)[1] - qexpr))
    end

    @testset "CNum type stability, predicates, conversions, and Dict interop" begin
        @variables x::Real y::Real z::Complex w::Complex
        @test @inferred(z + w) isa CNum
        @test @inferred(z * w) isa CNum
        @test @inferred(sin(z)) isa CNum
        @test @inferred(exp(z)) isa CNum
        @test @inferred(conj(z)) isa CNum
        @test @inferred(z^2) isa CNum
        @test @inferred(z^0.5) isa CNum
        @test @inferred(real(z)) isa Num
        @test @inferred(imag(z)) isa Num
        @test @inferred(abs(z)) isa Num
        @test @inferred(abs2(z)) isa Num
        @test @inferred(angle(z)) isa Num
        @test @inferred(hypot(z, w)) isa Num
        @test @inferred(norm(z)) isa Num

        @test (z == w) isa Num
        @test (z != w) isa Num
        @test CNum(1 + 2im) ≈ 1 + 2im
        @test !(z ≈ 1 + 2im)
        @test isfinite(z)
        @test !isfinite(CNum(Inf + 0im))
        @test isnan(CNum(NaN + 0im))
        @test isinf(CNum(Inf + 0im))
        @test isreal(CNum(x))
        @test !isreal(z)
        @test isinteger(CNum(2))
        @test Num(CNum(x)) isa Num
        @test_throws InexactError Num(z)

        @test Dict(unwrap(z) => 1)[z] == 1
        @test Dict(z => 1)[unwrap(z)] == 1
        @test Dict(CNum(1) => :a)[Num(1)] == :a

        @test isequal(CNum(Complex(z)), z)
        @test iszero(CNum(Complex(x, y)) - (x + im * y))
    end

    @testset "Equation complex helpers, conditionals, and Substituter widening" begin
        @variables x::Real y::Real z::Complex w::Complex v[1:2] (vc::Complex)[1:2]
        eq = z ~ x + im * y
        @test isequal(real(eq), real(z) ~ x)
        @test isequal(imag(eq), imag(z) ~ y)
        @test isequal(reim(eq), (real(eq), imag(eq)))
        @test isequal(conj(eq), conj(z) ~ x - im * y)

        for op in (ifelse, ifelse_eager, ifelse_branching)
            @test op(x > 0, z, 1) isa CNum
            @test op(x > 0, x, z) isa CNum
            @test op(x > 0, z, w) isa CNum
        end

        @test substitute(Complex(x, y), Dict(x => z)) isa CNum
        subv = substitute(v, Dict(v => vc))
        @test subv isa Symbolics.Arr{CNum, 1}
        subv2 = substitute(Symbolics.wrap(2 * v), Dict(v => vc))
        @test subv2 isa Symbolics.Arr{CNum, 1}
    end

    @testset "Complex differentiation contract and non-holomorphic guards" begin
        @variables x::Real z::Complex

        dinv = Symbolics.derivative(inv(z), z)
        finv = build_function(dinv, z; expression = Val(false))
        @test finv(1.0 + 2.0im) ≈ -inv(1.0 + 2.0im)^2

        p = exp(im * x) + x + im * (2x + 1)
        for fop in (abs2, abs, angle)
            df = build_function(Symbolics.derivative(fop(p), x), x; expression = Val(false))
            t0 = 0.43
            h = 1.0e-7
            pv(t) = exp(im * t) + t + im * (2t + 1)
            @test df(t0) ≈ (fop(pv(t0 + h)) - fop(pv(t0 - h))) / (2h) atol = 1.0e-6
        end
        dh = build_function(Symbolics.derivative(hypot(x + im, 2x), x), x; expression = Val(false))
        t0 = 0.43
        h = 1.0e-7
        @test dh(t0) ≈ (hypot(t0 + h + im, 2 * (t0 + h)) - hypot(t0 - h + im, 2 * (t0 - h))) / (2h) atol = 1.0e-6

        for ex in (abs2(z), abs(z), angle(z), hypot(z, 1 + im), sign(z), real(z), imag(z), conj(z), asec(z))
            @test Symbolics.is_derivative(Symbolics.derivative(ex, z))
            @test_throws Symbolics.DerivativeNotDefinedError Symbolics.derivative(ex, z; throw_no_derivative = true)
        end
    end

    @testset "LinearExpander, sparse mul, norm, matrix ops, utilities, and @register_symbolic" begin
        @variables x::Real z::Complex w::Complex
        M = [z 1; 1 w]
        sv = sparsevec([1], [2.0], 2)
        prod_sv = M * sv
        @test prod_sv isa AbstractVector{CNum}
        @test iszero(simplify(prod_sv[1] - 2z))
        @test iszero(simplify(prod_sv[2] - 2))

        @test iszero(simplify(symbolic_linear_solve(im * z + 1 ~ 0, z; simplify = true) - im))
        sol2 = symbolic_linear_solve([z + im * w ~ 1, im * z + w ~ 2], [z, w]; simplify = true)
        @test iszero(simplify(sol2[1] - (1 - 2im) / 2))
        @test iszero(simplify(sol2[2] - (2 - im) / 2))
        @test symbolic_linear_solve([z^2 ~ 1], z; check = false) === nothing

        lex = Symbolics.LinearExpander(z)
        a_c, b_c, islin_c = lex(im * z + 1)
        @test islin_c
        @test isequal(Symbolics.wrap(a_c), im)
        @test isequal(Symbolics.wrap(b_c), 1)

        a_dot, _, islin_dot = Symbolics.linear_expansion(Symbolics.term(dot, unwrap(z), unwrap(w)), w)
        @test islin_dot
        @test isequal(a_dot, conj(z))

        nv = norm([z, w])
        @test nv isa Num
        fnv = build_function(nv, z, w; expression = Val(false))
        @test fnv(1 + 2im, 3 - 4im) ≈ norm([1 + 2im, 3 - 4im])

        for (p, ref_primal, ref_slope) in (
                (1, norm([0.5 + im, 2], 1), 0.5 / sqrt(1.25)),
                (2, norm([0.5 + im, 2], 2), 0.5 / sqrt(5.25)),
                (3, norm([0.5 + im, 2], 3), (0.5 * abs(0.5 + im)) * (abs(0.5 + im)^3 + 8.0)^(-2 / 3)),
            )
            np = norm([x + im, 2], p)
            @test np isa Num
            fnp = build_function(np, x; expression = Val(false))
            @test fnp(0.5) ≈ ref_primal
            dnp = Symbolics.derivative(np, x)
            @test dnp isa Num
            @test !Symbolics.is_derivative(dnp)
            fdnp = build_function(dnp, x; expression = Val(false))
            @test fdnp(0.5) ≈ ref_slope
        end

        # General-order norm derivative must promote integer magnitudes before exponentiating.
        ref_slope_8 = 2.0^(-7 / 8)
        for v8 in ([x * im, 1000], [x * im, 1000.0], [x, 1000])
            n8 = norm(v8, 8)
            fn8 = build_function(n8, x; expression = Val(false))
            @test fn8(1000.0) ≈ 1000.0 * 2.0^(1 / 8)
            dn8 = Symbolics.derivative(n8, x)
            fdn8 = build_function(dn8, x; expression = Val(false))
            @test fdn8(1000.0) ≈ ref_slope_8
            @test fdn8(1000) ≈ ref_slope_8
        end

        # Inf and -Inf norm derivatives away from ties via max/min over magnitudes.
        for (p_inf, slope_small, slope_large) in (
                (Inf, 0.0, 3.0 / sqrt(10.0)),
                (-Inf, 0.5 / sqrt(1.25), 0.0),
            )
            ni = norm([x + im, 2], p_inf)
            dni = Symbolics.derivative(ni, x)
            @test dni isa Num
            @test !Symbolics.is_derivative(dni)
            fdni = build_function(dni, x; expression = Val(false))
            @test fdni(0.5) ≈ slope_small
            @test fdni(3.0) ≈ slope_large
        end

        @variables p_sym::Real
        for nb in (norm([x + im, 2], 0), norm([x + im, 2], p_sym))
            @test Symbolics.is_derivative(Symbolics.derivative(nb, x))
            @test_throws Symbolics.DerivativeNotDefinedError Symbolics.derivative(
                nb, x; throw_no_derivative = true
            )
        end

        @test tr(M) isa CNum
        @test logdet(M) isa CNum
        @test opnorm(M) isa Num

        @test Symbolics.hasnode(isequal(unwrap(z)), z + w)
        @test isequal(Symbolics.replacenode(z + w, unwrap(z) => unwrap(x)), x + w)
        @test Symbolics.tosymbol(z) === :z
        @test Symbolics.tosymbol(Symbolics.rename(z, :z_new)) === :z_new
        D = Differential(x)
        @test isequal(only(Symbolics.get_differential_vars(D(z))), unwrap(D(z)))
        @test Symbolics.diff2term(D(z)) isa CNum
        @test Symbolics.symbolic_to_float(CNum(1 + 2im)) == 1.0 + 2.0im

        @test _reg_num_fn(x) isa CNum
        @test _reg_num_fn(z) isa CNum
        @test _reg_num_fn(CNum(Complex(x, x))) isa CNum
        @test _reg_num_fn(Complex(x, x)) isa CNum
        @test SymbolicUtils.symtype(_reg_num_fn(z)) === Complex{Real}
        @test _reg_cplx_fn(z) isa Num
        @test _reg_cplx_fn(CNum(Complex(x, x))) isa Num
        @test _reg_cplx_fn(Complex(x, x)) isa Num

        for (ex, ref) in (
                (sqrt(z), sqrt(1.0 + 2.0im)),
                (log(z), log(1.0 + 2.0im)),
                (sin(im * z), sin(im * (1.0 + 2.0im))),
            )
            fn = build_function(ex, z; expression = Val(false), nanmath = true)
            @test fn(1.0 + 2.0im) ≈ ref
        end

        @variables a::Real b::Real c::Real d::Real
        zc = Complex(a, b)
        wc = Complex(c, d)
        for op in (sin, cos, exp, inv)
            fn = build_function(op(zc), a, b; expression = Val(false))
            for pt in (0.0 + 711.0im, 1.0e200 + 1.0e200im, 1.0e-200 + 1.0e-200im)
                val = fn(reim(pt)...)
                ref = op(pt)
                @test isnan(val) == isnan(ref)
                if isfinite(ref)
                    @test val ≈ ref
                end
            end
        end
        fdiv = build_function(zc / wc, a, b, c, d; expression = Val(false))
        @test fdiv(1.0e200, 1.0e200, 1.0e200, 2.0e200) ≈ (1.0e200 + 1.0e200im) / (1.0e200 + 2.0e200im)

        @test occursin(raw"2 ~ x^{1+2\mathit{i}}", string(latexify(2 * x^(1 + 2im))))
    end

    @testset "Complex{Num} opt-in, matrix ops, and ecosystem integration" begin
        @variables x::Real y::Real a::Real b::Real z::Complex w::Complex n::Int
        cart = Complex(a, b)

        # Num with Complex{Num} stays Complex{Num} (no Term(complex, ...) leak).
        for ex in (x + cart, cart + x, x - cart, cart - x, x * cart, cart * x, cart / x, x / cart, x^cart)
            @test ex isa Complex{Num}
        end
        @test isequal(cart - a, Complex(Num(0), b))
        @test iszero(simplify(CNum(z \ cart) - (z \ (a + im * b))))
        @test isequal(im^Num(2), CNum(-1))

        # Cartesian elementary functions beyond exp/sin/cos/log/sqrt.
        for fop in (tan, sinh, cosh, tanh, asin, acos, atan, asinh, acosh, atanh)
            ex = fop(cart)
            @test ex isa Complex{Num}
            fn = build_function(ex, a, b; expression = Val(false))
            @test fn(0.3, 0.4) ≈ fop(0.3 + 0.4im)
        end
        @test isequal(Complex(Num(1.0), Num(2.0))^0.5, Complex{Num}((1.0 + 2.0im)^0.5))

        # CNum predicates, isapprox (rtol & Inf), == with BasicSymbolic, isequal/hash with Complex{Num}.
        @test isinteger(CNum(n))
        @test Num(CNum(1 + 0im)) == Num(1)
        @test CNum(1.0 + 1.0e-12im) ≈ CNum(1.0)
        @test CNum(1.0 + 1.0e-12) ≈ 1.0
        @test CNum(Inf) ≈ CNum(Inf)
        @test (z == unwrap(z)) isa Num
        @test !isequal(z, Complex(z))
        @test which(Symbolics.NaNMath.sin, Tuple{CNum}).module === Symbolics.NaNMath
        @test !hasmethod(cbrt, Tuple{CNum})
        @test !hasmethod(atan, Tuple{CNum, CNum})
        @test atan(z) isa CNum

        # tr and logdet preserve real vs complex domains on dense and sparse matrices.
        Mr = [x 1; 1 y]
        Mc = [z 1; 1 w]
        @test logdet(Mr) isa Num
        @test logdet(Mc) isa CNum
        @test tr(sparse(Mr)) isa Num
        @test tr(sparse(Mc)) isa CNum
        @test logdet(sparse(Mr)) isa Num
        @test logdet(sparse(Mc)) isa CNum

        # hessian with constant complex first partials + Differential(::Complex).
        @test iszero(Symbolics.hessian(im * x, [x])[1, 1])
        @test iszero(Symbolics.hessian(im * z, [z])[1, 1])
        @test iszero(Differential(x)(1 + 2im))

        # sym_lu / lu / det / inv on Matrix{Complex{Num}}.
        Mcart = [Complex(a, b) Complex(Num(1), Num(0)); Complex(Num(1), Num(0)) Complex(x, y)]
        @test lu(Mcart; check = false) isa LinearAlgebra.LU
        @test det(Mcart; laplace = false) isa Complex{Num}
        @test inv(Mcart; laplace = false) isa Matrix{Complex{Num}}

        # jacobian_sparsity and sparsejacobian on Complex{Num} vectors (including nested Term(complex, ...)).
        @test nnz(Symbolics.jacobian_sparsity([cart], [a, b])) == 2
        @test nnz(Symbolics.sparsejacobian([cart], [a, b])) == 2
        @test scalarize(sin(cart)) isa Complex{Num}
        @test nnz(Symbolics.sparsejacobian([sin(cart)], [a, b])) == 2

        # LinearExpander and hessian_sparsity / islinear on Complex{Num}.
        ac, bc, islin = Symbolics.linear_expansion(cart, a)
        @test islin && isone(ac) && iszero(simplify(bc - im * b))
        @test Symbolics.islinear(cart, [a, b])

        # Vector calculus and NormalDerivative with CNum.
        @test Grad([z, w])(z^2 + w) isa Symbolics.Arr{CNum, 1}
        @test Grad([x, y])(1 + 2im) isa Symbolics.Arr{CNum, 1}
        @test Laplacian([z, w])(z^2) isa CNum
        @test iszero(Symbolics.derivative(Laplacian([z, w]), z))
        Dn = NormalDerivative(Symbolics.DomainSets.UnitInterval())
        @test Dn(z) isa CNum

        # show(::MIME"text/latex", ::Complex{Num}) and arrays of Complex{Num}.
        @test showable(MIME"text/latex"(), cart)
        @test occursin(raw"a + b ~ \mathit{i}", sprint(show, MIME"text/latex"(), cart))
        @test showable(MIME"text/latex"(), [cart])

        # LogExpFunctions on CNum and Complex{Num}.
        @test Symbolics.LogExpFunctions.log1pexp(z) isa CNum
        @test Symbolics.LogExpFunctions.log1pexp(cart) isa Complex{Num}
        @test Symbolics.LogExpFunctions.logaddexp(z, w) isa CNum
        @test Symbolics.LogExpFunctions.logsumexp([z, w]) isa CNum

        # Mixed-domain semilinear_form residual eltype & Complex{Num} vars.
        A_sl, c_sl = semilinear_form([x + a, x + z], [x])
        @test c_sl isa Vector{CNum}
        @test size(A_sl) == (2, 1)

        # SparseMatrixCSC{CNum} build_function.
        S_c = sparse([1, 2], [1, 2], [z, w], 2, 2)
        fS = build_function(S_c, z, w; expression = Val(false))[1]
        @test fS(1 + im, 2 - im) == sparse([1, 2], [1, 2], [1 + im, 2 - im], 2, 2)

        # Complex{Num} conditionals.
        for op in (ifelse, ifelse_eager, ifelse_branching)
            @test op(x > 0, cart, Complex(x, y)) isa Complex{Num}
            @test op(x > 0, z, cart) isa CNum
            @test op(x > 0, cart, z) isa CNum
        end

        # CNum laplace and direct inverse_transform_rules for 1 / (a - s) (no Nemo required).
        @variables t s f(..) F(..)
        @test iszero(simplify(Symbolics.laplace(CNum(im * exp(2t)), f, t, F, s) - im / (s - 2)))
        ws = Symbolics.inverse_transform_rules(F, s, f, t)
        @test iszero(simplify(Symbolics.wrap(ws(Symbolics.value(1 / (3 - s)))) + exp(3t)))
        @test iszero(simplify(Symbolics.wrap(ws(Symbolics.value(1 / (a - s)))) + exp(a * t)))

        # Docs.getdoc on Const and metadata-less CNum/Num, cis wrapper transparency, inferred norm.
        @test Base.Docs.getdoc(CNum(1 + 2im)) isa Any
        @test Base.Docs.getdoc(z + 1) isa Any
        @test Base.Docs.getdoc(Num(1)) isa Any
        @test isequal(unwrap(cis(x)), cis(unwrap(x)))
        @test isequal(unwrap(cis(z)), cis(unwrap(z)))
        @test @inferred(norm([x, y])) isa Num
        @test @inferred(norm([z, w])) isa Num
        @variables v_arr[1:2] zv_arr[1:2]::Complex
        @test @inferred(norm(v_arr)) isa Num
        @test @inferred(norm(zv_arr)) isa Num

        # Num real-domain invariants: real-only diadic ops reject CNum/Complex, SpecialFunctions widen.
        for fop in (max, min, atan, mod, rem, copysign)
            @test_throws MethodError fop(x, z)
            @test_throws MethodError fop(z, x)
            @test_throws MethodError fop(x, 1 + 2im)
            @test_throws MethodError fop(1 + 2im, x)
        end
        @test Symbolics.SpecialFunctions.besselj(1.0im, x) isa CNum
        @test Symbolics.SpecialFunctions.beta(x, 1.0im) isa CNum
        @test Symbolics.SpecialFunctions.beta(1.0im, x) isa CNum
        @test which(Symbolics.SpecialFunctions.invdigamma, Tuple{CNum}).module !== Symbolics
        @test !hasmethod(Symbolics.SpecialFunctions.expinti, Tuple{CNum})
        @test !hasmethod(Symbolics.SpecialFunctions.sinint, Tuple{CNum})
        @test !hasmethod(Symbolics.SpecialFunctions.cosint, Tuple{CNum})

        # Complex{Num} explicit Cartesian ops and wrap idempotence.
        @test tr(Mcart) isa Complex{Num}
        @test Symbolics.wrap(cart) === cart
        @test Symbolics.wrap(z) === z
        @test Symbolics.wrap(x) === x
        @test ifelse(x > 0, cart, y) isa Complex{Num}
        @test ifelse(x > 0, cart, 1.0) isa Complex{Num}
        @test cart^Complex(x, y) isa Complex{Num}
        for fop in (log1p, expm1, sinpi, cospi)
            ex = fop(cart)
            @test ex isa Complex{Num}
            fn = build_function(ex, a, b; expression = Val(false))
            @test fn(0.3, 0.4) ≈ fop(0.3 + 0.4im)
        end
        fn_sinpi = build_function(sinpi(Complex(n, b)), n, b; expression = Val(false))
        @test fn_sinpi(2, 0.5) ≈ sinpi(Complex(2, 0.5))

        # taylor/series preserve complex domain, DomainSets CNum, eps(CNum), Laplacian(::Complex), 3-arg hypot diffrule.
        @test_throws ArgumentError taylor(real(z), z, 0, 0:2)
        @test isequal(taylor(exp(z), z, 0, 0:2), 1 + z + (1 // 2) * z^2)
        @test Symbolics.series(z, x, 0:2) isa CNum
        @test (z ∈ Symbolics.DomainSets.ComplexNumbers()) isa Symbolics.VarDomainPairing
        @test eps(CNum) isa Num
        @test Laplacian([x, y])(1 + 2im) isa CNum
        @test Symbolics._derivative_rule_proxy(hypot, (unwrap(z), unwrap(w), unwrap(x)), Val(1)) === nothing

        # #2172: mixed numeric Cartesian constants in Equation preserve ComplexF64 precision and substitution.
        lhs_prec = complex(Num(1 // 3), Num(0.5))
        eq_prec = lhs_prec ~ x + im * y
        @test SymbolicUtils.symtype(eq_prec.lhs) === ComplexF64
        @test isequal(eq_prec.lhs, unwrap(lhs_prec))
        @test isequal(substitute(eq_prec, Dict(unwrap(lhs_prec) => 0.0)), 0.0 ~ x + im * y)

        # Audit regressions: empty jacobian vars, Complex{Num} symtype/sincospi/neg-pow/ifelse,
        # _array_eltype(Array), transpose/adjoint on CNum.
        @test size(Symbolics.jacobian([x], Any[])) == (1, 0)
        @test size(Symbolics.jacobian([z], Real[])) == (1, 0)
        @test SymbolicUtils.symtype(cart) === Complex{Real}
        @test SymbolicUtils.symtype(Complex(Num(1.0), Num(2.0))) === ComplexF64
        @test isequal(transpose(z), z)
        @test isequal(adjoint(z), conj(z))
        sc_cart = sincospi(cart)
        @test sc_cart isa Tuple{Complex{Num}, Complex{Num}}
        fn_sc = build_function(collect(sc_cart), a, b; expression = Val(false))[1]
        @test fn_sc(0.3, 0.4) ≈ collect(sincospi(0.3 + 0.4im))
        inv_cart = cart^(-1)
        @test inv_cart isa Complex{Num}
        @test build_function(inv_cart, a, b; expression = Val(false))(1.0, 2.0) ≈ (1.0 + 2.0im)^(-1)
        @test build_function(cart^(-2), a, b; expression = Val(false))(1.0, 2.0) ≈ (1.0 + 2.0im)^(-2)
        for op in (ifelse, ifelse_eager, ifelse_branching)
            @test op(x > 0, cart, 1 + 2im) isa Complex{Num}
            @test op(x > 0, 1 + 2im, cart) isa Complex{Num}
        end
        @test Symbolics._array_eltype(Array) === Any

        # Deep audit regressions: sparsity on complex arrays, nested FnType ::Complex,
        # Base.in on CNum, LinearExpander symtype & conj/real/imag, sign(g(t)) w.r.t. real t,
        # Complex{Num} boundary helpers.
        f_c!(out, inp) = (out[1] = real(inp[1]) + im * imag(inp[2]); out[2] = abs2(inp[1]))
        S_jac = Symbolics.jacobian_sparsity(f_c!, zeros(ComplexF64, 2), zeros(ComplexF64, 2))
        @test Matrix(S_jac) == Bool[true true; true false]
        S_hess = Symbolics.hessian_sparsity(v -> real(v[1])^2 + imag(v[2])^2, zeros(ComplexF64, 2))
        @test Matrix(S_hess) == Bool[true false; false true]

        # CNum / complex-valued ambiguous inputs match ComplexF64 sparsity controls,
        # while Real and real-valued/uninitialized Number arrays stay on the real path.
        f_h_cplx(v) = real(v[1]) * imag(v[2])
        ref_h_cplx = Matrix(Symbolics.hessian_sparsity(f_h_cplx, ComplexF64[1, 2]))
        @test ref_h_cplx == Bool[false true; true false]
        @test Matrix(Symbolics.hessian_sparsity(f_h_cplx, CNum[1, 2])) == ref_h_cplx
        @test Matrix(Symbolics.hessian_sparsity(f_h_cplx, Number[1 + 0im, 2])) == ref_h_cplx
        @test Matrix(
            Symbolics.hessian_sparsity(
                f_h_cplx, Symbolics.SymbolicScalar[Num(1), CNum(2)]
            )
        ) == ref_h_cplx
        @test Matrix(
            Symbolics.ADTypes.hessian_sparsity(
                f_h_cplx, CNum[1, 2], SymbolicsSparsityDetector()
            )
        ) == ref_h_cplx
        @test Matrix(
            Symbolics.ADTypes.hessian_sparsity(
                f_h_cplx, Number[1 + 0im, 2], SymbolicsSparsityDetector()
            )
        ) == ref_h_cplx

        f_j_cplx!(out, inp) = (out[1] = inp[1]^2 + im * inp[2]; out[2] = abs2(inp[1]))
        f_j_cplx(inp) = [inp[1]^2 + im * inp[2], abs2(inp[1])]
        ref_j_cplx = Matrix(
            Symbolics.jacobian_sparsity(f_j_cplx!, ComplexF64[0, 0], ComplexF64[1, 2])
        )
        @test ref_j_cplx == Bool[true true; true false]
        @test Matrix(
            Symbolics.jacobian_sparsity(f_j_cplx!, CNum[0, 0], CNum[1, 2])
        ) == ref_j_cplx
        @test Matrix(
            Symbolics.jacobian_sparsity(f_j_cplx!, Number[0 + 0im, 0], Number[1 + 0im, 2])
        ) == ref_j_cplx
        @test Matrix(
            Symbolics.jacobian_sparsity(
                f_j_cplx!,
                Symbolics.SymbolicScalar[Num(0), CNum(0)],
                Symbolics.SymbolicScalar[Num(1), CNum(2)],
            )
        ) == ref_j_cplx
        @test Matrix(
            Symbolics.ADTypes.jacobian_sparsity(
                f_j_cplx!, CNum[0, 0], CNum[1, 2], SymbolicsSparsityDetector()
            )
        ) == ref_j_cplx
        @test Matrix(
            Symbolics.ADTypes.jacobian_sparsity(
                f_j_cplx, CNum[1, 2], SymbolicsSparsityDetector()
            )
        ) == Matrix(
            Symbolics.ADTypes.jacobian_sparsity(
                f_j_cplx, ComplexF64[1, 2], SymbolicsSparsityDetector()
            )
        )

        f_j_real!(out, inp) = (out[1] = ifelse(inp[1] > 0, inp[1]^2, inp[2]); out[2] = max(inp[1], inp[2]))
        f_h_real(v) = ifelse(v[1] > 0, v[1] * v[2], v[2]^2)
        for real_arr in (Float64[1, 2], Num[1, 2], Int[1, 2], Number[1, 2], Vector{Number}(undef, 2))
            @test Matrix(
                Symbolics.jacobian_sparsity(f_j_real!, similar(real_arr), real_arr)
            ) == Bool[true true; true true]
            @test Matrix(
                Symbolics.hessian_sparsity(f_h_real, real_arr)
            ) == Bool[false true; true true]
        end
        @test Matrix(
            Symbolics.ADTypes.jacobian_sparsity(
                f_j_real!, Number[0, 0], Number[1, 2], SymbolicsSparsityDetector()
            )
        ) == Bool[true true; true true]
        @test Matrix(
            Symbolics.ADTypes.hessian_sparsity(
                f_h_real, Number[1, 2], SymbolicsSparsityDetector()
            )
        ) == Bool[false true; true true]

        # Reused ambiguous output workspaces with stale complex values must stay real on real inputs;
        # explicitly complex output templates still request a CNum buffer on real inputs.
        cap!(o, v) = (o[1] = v[1]^2; o[1] = max(o[1], v[1]); o)
        for ws in (Any[0], Any[1im], Number[0], Number[1im])
            @test Matrix(Symbolics.jacobian_sparsity(cap!, ws, [1.0])) == Bool[true;;]
            @test Matrix(
                Symbolics.ADTypes.jacobian_sparsity(cap!, ws, [1.0], SymbolicsSparsityDetector())
            ) == Bool[true;;]
        end
        f_r2c!(o, v) = (o[1] = exp(im * v[1]); o)
        for c_out in (ComplexF64[0], CNum[0])
            @test Matrix(Symbolics.jacobian_sparsity(f_r2c!, c_out, [1.0])) == Bool[true;;]
        end

        # Cartesian LinearExpander(::Complex{Num}) constructor and atomic control.
        lex_z_unit = Symbolics.LinearExpander(z)
        a_zu, b_zu, islin_zu = lex_z_unit(z + 1)
        @test islin_zu && isone(Symbolics.wrap(a_zu)) && isone(Symbolics.wrap(b_zu))
        lex_cart = Symbolics.LinearExpander(cart)
        a_cart, b_cart, islin_cart = lex_cart(cart)
        @test islin_cart && isone(Symbolics.wrap(a_cart)) && iszero(Symbolics.wrap(b_cart))
        a_cart2, b_cart2, islin_cart2 = lex_cart(2 * CNum(cart) + 3)
        @test islin_cart2 && isequal(Symbolics.wrap(a_cart2), 2) &&
            isequal(Symbolics.wrap(b_cart2), 3)
        lex_cz = Symbolics.LinearExpander(Complex(z))
        a_cz, b_cz, islin_cz = lex_cz(im * z + 1)
        @test islin_cz && isequal(Symbolics.wrap(a_cz), im) && isequal(Symbolics.wrap(b_cz), 1)

        @variables t_dep u_arr(t_dep)[1:3]::Complex f_vec(..)::Vector{Complex}
        @test SymbolicUtils.symtype(unwrap(u_arr)) == Array{Complex{Real}, 1}
        @test SymbolicUtils.symtype(unwrap(f_vec)).parameters[2] == Vector{Complex{Real}}

        @test (z ∈ [w, 1 + im]) isa SymbolicUtils.BasicSymbolic
        @test (z ∈ zv_arr) isa SymbolicUtils.BasicSymbolic

        a_zx, b_zx, islin_zx = Symbolics.linear_expansion(z * x + y, z)
        @test islin_zx && a_zx isa CNum && isequal(a_zx, x)
        @test b_zx isa CNum && isequal(b_zx, y)
        a_re, b_re, islin_re = Symbolics.linear_expansion(real((1 + 2im) * x + z), x)
        @test islin_re && isone(a_re) && isequal(b_re, real(z))
        a_im, b_im, islin_im = Symbolics.linear_expansion(imag((1 + 2im) * x + z), x)
        @test islin_im && isequal(a_im, 2) && isequal(b_im, imag(z))
        a_cj, b_cj, islin_cj = Symbolics.linear_expansion(conj((1 + 2im) * x + z), x)
        @test islin_cj && isequal(a_cj, 1 - 2im) && isequal(b_cj, conj(z))

        dsign = Symbolics.derivative(sign(x + im * (2x + 1)), x)
        fsign = build_function(dsign, x; expression = Val(false))
        t0, h = 0.43, 1.0e-7
        @test fsign(t0) ≈ (sign((t0 + h) + im * (2 * (t0 + h) + 1)) - sign((t0 - h) + im * (2 * (t0 - h) + 1))) / (2h) atol = 1.0e-6

        @test Symbolics.hasnode(a, cart)
        @test Symbolics.hasnode(b, cart)
        @test Symbolics.hasnode(isequal(unwrap(a)), cart)
        Dx = Differential(x)
        dcart = Complex(Dx(a), Dx(b))
        @test length(Symbolics.get_differential_vars(dcart)) == 2
        @test Symbolics.diff2term(dcart) isa Complex{Num}
        @test Dn(cart) isa Complex{Num}
        @test Symbolics.rename(Complex(z), :z_renamed) isa Complex{Num}
        @test Symbolics.SymbolicIndexingInterface.symbolic_evaluate(cart, Dict(a => 1.0, b => 2.0)) == 1.0 + 2.0im
    end

    @testset "simplify and expand narrow exactly real results to Num" begin
        @variables x::Real y::Real z::Complex
        for f in (simplify, expand)
            for (ex, expected) in (
                    ((im * x)^2, -x^2),
                    (im * im * x, -x),
                    ((1 + im) * x + (1 - im) * x, 2x),
                    ((im * x)^2 + (im * y)^2, -x^2 - y^2),
                )
                result = f(ex)
                @test result isa Num
                @test isequal(f(result - expected), 0)
            end
            for ex in (im * x, z + conj(z), 2z + z, (2.0 - 0.0im) * x, sqrt((im * x)^2))
                @test f(ex) isa CNum
            end
        end
        @test simplify_fractions((im * x)^2 / x) isa Num
    end

    @testset "result types follow from the input types" begin
        @variables x::Real y::Real z::Complex w::Complex
        xs, zs = [x, y], [z, w]
        real_rules, complex_rules = Dict(x => 2.0), Dict(x => 2.0im)
        for f in (simplify, expand, simplify_fractions, expand_derivatives)
            @test @inferred(f(x * y)) isa Num
            @test @inferred(Symbolics.SymbolicScalar, f(z * w)) isa CNum
        end
        @test @inferred(Symbolics.gradient(x^2 * y, xs)) isa Vector{Num}
        @test @inferred(Symbolics.gradient(z^2 * w, zs)) isa Vector{CNum}
        @test @inferred(Symbolics.jacobian(xs, xs)) isa Matrix{Num}
        @test @inferred(Symbolics.jacobian([im * x, z], xs)) isa Matrix{CNum}
        @test @inferred(Symbolics.hessian(x^2 * y, xs)) isa Matrix{Num}
        @test @inferred(Symbolics.sparsejacobian(xs, xs)) isa SparseMatrixCSC{Num, Int}
        @test @inferred(Symbolics.sparsehessian(x^2 * y, xs)) isa SparseMatrixCSC{Num, Int}
        @test @inferred(semilinear_form([x + y], xs)) isa Tuple{SparseMatrixCSC{Num, Int}, Vector{Num}}
        @test @inferred(Symbolics.linear_expansion(x * y, x)) isa Tuple{Num, Num, Bool}
        @test @inferred(Symbolics.linear_expansion(z * x, x)) isa Tuple{CNum, CNum, Bool}
        @test @inferred(substitute(x * y, real_rules)) isa Num
        @test @inferred(Symbolics.SymbolicScalar, substitute(x * y, complex_rules)) isa CNum
        @test @inferred(substitute(xs, real_rules)) isa Vector{Num}
        @test @inferred(substitute(sparse([x 0; 0 y]), real_rules)) isa SparseMatrixCSC{Num, Int}
        # Folding can leave the real line, so the result type depends on the value.
        root = substitute(Num(Symbolics.ssqrt(x)), Dict(x => -4); fold = Val(true))
        @test root isa CNum && isequal(root, 2.0im)
        @test isequal(substitute([Num(Symbolics.ssqrt(x)), y], Dict(x => -4); fold = Val(true)), [2.0im, y])
        @test @inferred(ifelse(x > y, x, 1)) isa Num
        @test @inferred(ifelse(x > y, x, 1im)) isa CNum
        @test @inferred(exp([z w; w z])) isa Symbolics.Arr{CNum, 2}
    end

    @testset "special functions of Complex{Num}" begin
        @variables a::Real b::Real
        SF = Symbolics.SpecialFunctions
        for f in (SF.gamma, SF.loggamma, SF.digamma, SF.erf, SF.erfc, SF.besselj0, SF.airyai)
            res = f(Complex(a, b))
            @test res isa Complex{Num}
            @test build_function(res, a, b; expression = Val(false))(0.5, 0.3) ≈ f(0.5 + 0.3im)
        end
    end
end
