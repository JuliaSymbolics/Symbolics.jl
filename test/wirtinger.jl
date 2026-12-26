using Symbolics
using SymbolicUtils: unwrap, ifelse_eager, ifelse_branching
using LinearAlgebra: dot, norm, Diagonal, Symmetric, Hermitian, transpose
using SparseArrays: SparseMatrixCSC, nnz
using Test

_wirtinger_unreg(z::Number) = z
@register_symbolic _wirtinger_unreg(z::Number)::Complex

struct _WirtingerRec
    a::Complex
    b::Real
end
@symstruct _WirtingerRec

function _eval_wirtinger(expr, subs)
    return Symbolics.value(substitute(expr, subs; fold = Val(true)))
end

function _fd_wirtinger(f, z0::ComplexF64; h::Float64 = 1.0e-7)
    fx = (f(z0 + h) - f(z0 - h)) / (2h)
    fy = (f(z0 + im * h) - f(z0 - im * h)) / (2h)
    return (fx - im * fy) / 2, (fx + im * fy) / 2
end

function _fd_real(f, x0::Float64; h::Float64 = 1.0e-7)
    return (f(x0 + h) - f(x0 - h)) / (2h)
end

@testset "Wirtinger differentiation" begin
    @variables x::Real y::Real z::Complex w::Complex (u::Complex)[1:2] (v::Complex)[1:2]
    @variables (M::Complex)[1:2, 1:2] (N::Complex)[1:2, 1:2] idx_sym::Int f_sym(..) t::Real α_t(t)::Complex

    @testset "exact symbolic rules" begin
        dz, dzbar = Symbolics.wirtinger_derivative(z, z)
        @test isone(dz) && iszero(dzbar)

        dz, dzbar = Symbolics.wirtinger_derivative(conj(z), z)
        @test iszero(dz) && isone(dzbar)

        dz, dzbar = Symbolics.wirtinger_derivative(w, z)
        @test iszero(dz) && iszero(dzbar)

        dz, dzbar = Symbolics.wirtinger_derivative(real(z), z)
        @test isequal(dz, Num(1 // 2)) && isequal(dzbar, Num(1 // 2))

        dz, dzbar = Symbolics.wirtinger_derivative(imag(z), z)
        @test isequal(dz, CNum(-im // 2)) && isequal(dzbar, CNum(im // 2))

        dz, dzbar = Symbolics.wirtinger_derivative(abs2(z), z)
        @test isequal(dz, conj(z)) && isequal(dzbar, z)

        dz, dzbar = Symbolics.wirtinger_derivative(abs(z), z)
        @test iszero(simplify(dz - conj(z) / (2 * abs(z))))
        @test iszero(simplify(dzbar - z / (2 * abs(z))))

        dz, dzbar = Symbolics.wirtinger_derivative(angle(z), z)
        @test iszero(simplify(dz - (-im * conj(z)) / (2 * abs2(z))))
        @test iszero(simplify(dzbar - (im * z) / (2 * abs2(z))))

        dz, dzbar = Symbolics.wirtinger_derivative(sign(z), z)
        @test iszero(simplify(dz - 1 / (2 * abs(z))))
        @test iszero(simplify(dzbar - (-(z^2)) / (2 * abs(z)^3)))

        dz, dzbar = Symbolics.wirtinger_derivative(hypot(z, w), z)
        @test iszero(simplify(dz - conj(z) / (2 * hypot(z, w))))
        @test iszero(simplify(dzbar - z / (2 * hypot(z, w))))

        # Holomorphic expressions have zero anti-holomorphic derivative.
        for (expr, expected) in (
                (exp(z), exp(z)),
                (sin(z), cos(z)),
                (z^3, 3 * z^2),
                (1 / z, -1 / z^2),
                (cis(z), im * cis(z)),
            )
            dz, dzbar = Symbolics.wirtinger_derivative(expr, z)
            @test iszero(simplify(dz - expected))
            @test iszero(dzbar)
        end

        # Product with powers of both z and conj(z).
        dz, dzbar = Symbolics.wirtinger_derivative(z * conj(z)^2, z)
        @test iszero(simplify(dz - conj(z)^2))
        @test iszero(simplify(dzbar - 2 * z * conj(z)))

        # Non-holomorphic composition: exp(im * abs2(z)).
        dz, dzbar = Symbolics.wirtinger_derivative(exp(im * abs2(z)), z)
        @test iszero(simplify(dz - im * conj(z) * exp(im * abs2(z))))
        @test iszero(simplify(dzbar - im * z * exp(im * abs2(z))))

        # Explicit Cartesian Complex(a, b).
        cart = Complex(real(z), abs2(z))
        dz, dzbar = Symbolics.wirtinger_derivative(cart, z)
        @test iszero(simplify(dz - (1 // 2 + im * conj(z))))
        @test iszero(simplify(dzbar - (1 // 2 + im * z)))

        # Real-symtype arguments of non-holomorphic ops.
        dz, dzbar = Symbolics.wirtinger_derivative(angle(real(z)), z)
        @test iszero(dz) && iszero(dzbar)
        dz, dzbar = Symbolics.wirtinger_derivative(sign(real(z)), z)
        @test iszero(dz) && iszero(dzbar)
        dz, dzbar = Symbolics.wirtinger_derivative(imag(real(z)), z)
        @test iszero(dz) && iszero(dzbar)
        dz, dzbar = Symbolics.wirtinger_derivative(real(real(z)), z)
        @test isequal(dz, Num(1 // 2)) && isequal(dzbar, Num(1 // 2))

        # Real-symtype derivative preserves exact real symtype from Mul.
        dz, dzbar = Symbolics.wirtinger_derivative(x * y * z, z)
        @test dz isa Num
        @test isequal(dz, x * y) && iszero(dzbar)

        # Function-argument and array-argument convenience overloads.
        dz, dzbar = Symbolics.wirtinger_derivative(abs2, z)
        @test isequal(dz, conj(z)) && isequal(dzbar, z)

        dz, dzbar = Symbolics.wirtinger_derivative(abs2, Complex(z))
        @test iszero(simplify(dz - (real(z) - im * imag(z))))
        @test iszero(simplify(dzbar - (real(z) + im * imag(z))))
        @test ComplexF64(_eval_wirtinger(dz, Dict(z => 1.3 - 0.7im))) ≈ conj(1.3 - 0.7im)
        @test ComplexF64(_eval_wirtinger(dzbar, Dict(z => 1.3 - 0.7im))) ≈ 1.3 - 0.7im

        dz_arr, dzbar_arr = Symbolics.wirtinger_derivative([z^2, conj(z)], z)
        @test iszero(simplify(dz_arr[1] - 2z)) && iszero(dzbar_arr[1])
        @test iszero(dz_arr[2]) && isone(dzbar_arr[2])

        # Structured matrix inputs (Diagonal, Symmetric, Hermitian) produce dense arrays.
        D_mat = Diagonal([abs2(z), z^2])
        dz_D, dzbar_D = Symbolics.wirtinger_derivative(D_mat, z)
        @test size(dz_D) == (2, 2) && size(dzbar_D) == (2, 2)
        @test isequal(dz_D[1, 1], conj(z)) && iszero(dz_D[1, 2]) && iszero(dz_D[2, 1]) && iszero(simplify(dz_D[2, 2] - 2z))
        @test isequal(dzbar_D[1, 1], z) && iszero(dzbar_D[1, 2]) && iszero(dzbar_D[2, 1]) && iszero(dzbar_D[2, 2])

        S_mat = Symmetric([abs2(z) z; z conj(z)])
        dz_S, dzbar_S = Symbolics.wirtinger_derivative(S_mat, z)
        @test size(dz_S) == (2, 2) && isequal(dz_S[1, 1], conj(z)) && isone(dz_S[1, 2]) && isone(dz_S[2, 1]) && iszero(dz_S[2, 2])
        @test size(dzbar_S) == (2, 2) && isequal(dzbar_S[1, 1], z) && iszero(dzbar_S[1, 2]) && iszero(dzbar_S[2, 1]) && isone(dzbar_S[2, 2])

        H_mat = Hermitian([abs2(z) z; conj(z) abs2(w)])
        dz_H, dzbar_H = Symbolics.wirtinger_derivative(H_mat, z)
        @test size(dz_H) == (2, 2) && isequal(dz_H[1, 1], conj(z)) && isone(dz_H[1, 2]) && iszero(dz_H[2, 1]) && iszero(dz_H[2, 2])
        @test size(dzbar_H) == (2, 2) && isequal(dzbar_H[1, 1], z) && iszero(dzbar_H[1, 2]) && isone(dzbar_H[2, 1]) && iszero(dzbar_H[2, 2])

        # Conditionals preserve variant and collapse equal branches.
        for cond_op in (ifelse, ifelse_eager, ifelse_branching)
            dz, dzbar = Symbolics.wirtinger_derivative(cond_op(x > 0, z, conj(z)), z)
            @test SymbolicUtils.operation(unwrap(dz)) === cond_op
            @test SymbolicUtils.operation(unwrap(dzbar)) === cond_op
            @test isequal(dz, cond_op(x > 0, 1, 0))
            @test isequal(dzbar, cond_op(x > 0, 0, 1))
        end
        dz, dzbar = Symbolics.wirtinger_derivative(ifelse(x > 0, z + 1, z - 1), z)
        @test isone(dz) && iszero(dzbar)

        # LinearAlgebra dot (1D and 2D), adjoint products (top-level and nested), norm (1-arg and 2-arg), and sum(abs2, ...).
        dz, dzbar = Symbolics.wirtinger_derivative(dot(u, v), u[1])
        @test iszero(dz) && isequal(dzbar, v[1])
        dz, dzbar = Symbolics.wirtinger_derivative(dot(u, v), v[1])
        @test isequal(dz, conj(u[1])) && iszero(dzbar)

        dz, dzbar = Symbolics.wirtinger_derivative(dot(M, N), M[1, 2])
        @test iszero(dz) && isequal(dzbar, N[1, 2])
        dz, dzbar = Symbolics.wirtinger_derivative(dot(M, N), N[2, 1])
        @test isequal(dz, conj(M[2, 1])) && iszero(dzbar)

        dz, dzbar = Symbolics.wirtinger_derivative(u' * v, u[2])
        @test iszero(dz) && isequal(dzbar, v[2])

        dz, dzbar = Symbolics.wirtinger_derivative(2 * (u' * v), u[1])
        @test iszero(dz) && isequal(dzbar, 2 * v[1])

        dz, dzbar = Symbolics.wirtinger_derivative(real(u' * v), u[1])
        @test iszero(simplify(dz - (1 // 2) * conj(v[1])))
        @test iszero(simplify(dzbar - (1 // 2) * v[1]))

        dz, dzbar = Symbolics.wirtinger_derivative(norm(u), u[1])
        @test iszero(simplify(dz - conj(u[1]) / (2 * norm(u))))
        @test iszero(simplify(dzbar - u[1] / (2 * norm(u))))

        dz, dzbar = Symbolics.wirtinger_derivative(norm(u, 2), u[1])
        @test iszero(simplify(dz - conj(u[1]) / (2 * norm(u, 2))))
        @test iszero(simplify(dzbar - u[1] / (2 * norm(u, 2))))

        dz, dzbar = Symbolics.wirtinger_derivative(norm([z, w]), z)
        @test iszero(simplify(dz - conj(z) / (2 * norm([z, w]))))
        @test iszero(simplify(dzbar - z / (2 * norm([z, w]))))

        dz, dzbar = Symbolics.wirtinger_derivative(norm([z, w], 2), z)
        @test iszero(simplify(dz - conj(z) / (2 * norm([z, w], 2))))
        @test iszero(simplify(dzbar - z / (2 * norm([z, w], 2))))

        dz, dzbar = Symbolics.wirtinger_derivative(norm(z, 2), z)
        @test iszero(simplify(dz - conj(z) / (2 * abs(z))))
        @test iszero(simplify(dzbar - z / (2 * abs(z))))

        dz, dzbar = Symbolics.wirtinger_derivative(sum(abs2, u), u[2])
        @test isequal(dz, conj(u[2])) && isequal(dzbar, u[2])

        # Array literal indexed by symbolic index.
        a_lit = Symbolics.SConst([unwrap(abs2(z)), unwrap(conj(z))])[unwrap(idx_sym)]
        dz, dzbar = Symbolics.wirtinger_derivative(a_lit, z)
        @test isequal(substitute(dz, Dict(idx_sym => 1)), conj(z))
        @test iszero(substitute(dz, Dict(idx_sym => 2)))
        @test isequal(substitute(dzbar, Dict(idx_sym => 1)), z)
        @test isone(substitute(dzbar, Dict(idx_sym => 2)))

        a_lit_x = Symbolics.SConst([unwrap(abs2(z + x)), unwrap(x^2)])[unwrap(idx_sym)]
        dx_lit, dxbar_lit = Symbolics.wirtinger_derivative(a_lit_x, x)
        @test iszero(dxbar_lit)
        @test isequal(substitute(dx_lit, Dict(idx_sym => 1)), 2 * real(z + x))
        @test isequal(substitute(dx_lit, Dict(idx_sym => 2)), 2 * x)
    end

    @testset "integrals and dependent variables" begin
        I_const = Integral(t in Symbolics.DomainSets.ClosedInterval(0, 1))
        dz, dzbar = Symbolics.wirtinger_derivative(I_const(abs2(z) * t), z)
        @test isequal(dz, I_const(conj(z) * t))
        @test isequal(dzbar, I_const(z * t))

        dz, dzbar = Symbolics.wirtinger_derivative(I_const(z * t), z)
        @test isequal(dz, I_const(t)) && iszero(dzbar)

        # Bound dummy integration variable has zero derivative.
        dt, dtbar = Symbolics.wirtinger_derivative(I_const(abs2(z) * t), t)
        @test iszero(dt) && iszero(dtbar)

        # Variable-bound integral (Leibniz rule) w.r.t. real variable.
        I_x = Integral(t in Symbolics.DomainSets.ClosedInterval(0, x))
        dx_I, dxbar_I = Symbolics.wirtinger_derivative(I_x(abs2(z) + t), x)
        @test iszero(dxbar_I)
        @test iszero(simplify(dx_I - (abs2(z) + x)))

        # Gradient picks up variable inside upper bound of integral.
        g_I, gbar_I = Symbolics.wirtinger_gradient(I_x(abs2(z) + t), [x, z])
        @test iszero(simplify(g_I[1] - (abs2(z) + x))) && iszero(gbar_I[1])
        @test isequal(g_I[2], I_x(conj(z))) && isequal(gbar_I[2], I_x(z))

        # Dependent variables and symbolic function applications.
        dz, dzbar = Symbolics.wirtinger_derivative(f_sym(z), z)
        @test isequal(dz, Differential(z)(f_sym(z))) && iszero(dzbar)

        dz, dzbar = Symbolics.wirtinger_derivative(f_sym(abs2(z)), z)
        @test iszero(simplify(dz - Differential(abs2(z))(f_sym(abs2(z))) * conj(z)))
        @test iszero(simplify(dzbar - Differential(abs2(z))(f_sym(abs2(z))) * z))

        # Dependent variable differentiated w.r.t. itself and w.r.t. its real argument.
        dα, dαbar = Symbolics.wirtinger_derivative(abs2(α_t), α_t)
        @test isequal(dα, conj(α_t)) && isequal(dαbar, α_t)

        dt_α, dtbar_α = Symbolics.wirtinger_derivative(abs2(α_t), t)
        @test iszero(dtbar_α)
        @test iszero(
            simplify(
                dt_α - 2 * (real(α_t) * real(Differential(t)(α_t)) + imag(α_t) * imag(Differential(t)(α_t)))
            )
        )

        # Gradient / Jacobian find z inside f_sym(abs2(z)) and α_t inside abs2(α_t).
        gf_z, gf_zbar = Symbolics.wirtinger_gradient(f_sym(abs2(z)), [z])
        @test iszero(simplify(gf_z[1] - Differential(abs2(z))(f_sym(abs2(z))) * conj(z)))
        @test iszero(simplify(gf_zbar[1] - Differential(abs2(z))(f_sym(abs2(z))) * z))
        gα_z, gα_zbar = Symbolics.wirtinger_gradient(abs2(α_t), [α_t])
        @test isequal(gα_z[1], conj(α_t)) && isequal(gα_zbar[1], α_t)
    end

    @testset "real variables and mixed real/complex vectors" begin
        dz, dzbar = Symbolics.wirtinger_derivative(x^2, x)
        @test dz isa Num && dzbar isa Num
        @test isequal(dz, 2x) && iszero(dzbar)

        # Real variable inside non-holomorphic expressions (including sign).
        dx_abs2, dxbar_abs2 = Symbolics.wirtinger_derivative(abs2(z + x), x)
        @test dx_abs2 isa Num && iszero(dxbar_abs2)
        z0, x0 = 1.3 - 0.7im, 0.8
        @test _eval_wirtinger(dx_abs2, Dict(z => z0, x => x0)) ≈ 2 * (real(z0) + x0)

        dx_sign, dxbar_sign = Symbolics.wirtinger_derivative(sign(z + x), x)
        @test iszero(dxbar_sign)
        @test ComplexF64(_eval_wirtinger(dx_sign, Dict(z => z0, x => x0))) ≈
            _fd_real(xv -> sign(z0 + xv), x0) atol = 1.0e-6 rtol = 1.0e-5

        # Mixed gradient [x, z] and total differential identity.
        expr = x^2 * abs2(z) + real(z) * x + conj(z)^2
        gz, gzbar = Symbolics.wirtinger_gradient(expr, [x, z])
        @test length(gz) == 2 && length(gzbar) == 2
        @test iszero(gzbar[1])
        @test iszero(simplify(gz[1] - (2x * abs2(z) + real(z))))
        @test iszero(simplify(gz[2] - (x^2 * conj(z) + 1 // 2 * x)))
        @test iszero(simplify(gzbar[2] - (x^2 * z + 1 // 2 * x + 2 * conj(z))))

        # Mixed Jacobian over mixed Vector{Any}, Arr, Complex{Num}, and raw Vector{SymbolicT}.
        ops = [x * abs2(z) + conj(z), Complex(x + real(z), imag(z) * x)]
        J_z, J_zbar = Symbolics.wirtinger_jacobian(ops, [x, z])
        @test size(J_z) == (2, 2) && size(J_zbar) == (2, 2)
        @test all(iszero, J_zbar[:, 1])

        # Verify total differential df = J_z * dv + J_zbar * conj(dv) numerically.
        v0 = ComplexF64[0.8, 1.3 - 0.7im]
        dv = ComplexF64[0.25, -0.3 + 0.4im] # real perturbation on x, complex on z
        eps = 1.0e-7
        subs0 = Dict(x => real(v0[1]), z => v0[2])
        subs_p = Dict(x => real(v0[1] + eps * dv[1]), z => v0[2] + eps * dv[2])
        subs_m = Dict(x => real(v0[1] - eps * dv[1]), z => v0[2] - eps * dv[2])
        f_num(s) = ComplexF64[_eval_wirtinger(o, s) for o in ops]
        df_fd = (f_num(subs_p) - f_num(subs_m)) / (2eps)
        Jz_num = ComplexF64[_eval_wirtinger(J_z[i, j], subs0) for i in 1:2, j in 1:2]
        Jzbar_num = ComplexF64[_eval_wirtinger(J_zbar[i, j], subs0) for i in 1:2, j in 1:2]
        @test df_fd ≈ Jz_num * dv + Jzbar_num * conj(dv) atol = 1.0e-7 rtol = 1.0e-6

        # Arr variable input (verify actual derivative entries) and raw SymbolicT Jacobian method.
        gu_z, gu_zbar = Symbolics.wirtinger_gradient(dot(u, v) + norm(u)^2, u)
        @test length(gu_z) == 2 && length(gu_zbar) == 2
        @test iszero(simplify(gu_z[1] - conj(u[1])))
        @test iszero(simplify(gu_z[2] - conj(u[2])))
        @test iszero(simplify(gu_zbar[1] - (v[1] + u[1])))
        @test iszero(simplify(gu_zbar[2] - (v[2] + u[2])))

        Ju_z, Ju_zbar = Symbolics.wirtinger_jacobian([dot(u, v), abs2(u[1])], u)
        @test size(Ju_z) == (2, 2) && size(Ju_zbar) == (2, 2)
        @test iszero(Ju_z[1, 1]) && iszero(Ju_z[1, 2])
        @test isequal(Ju_z[2, 1], conj(u[1])) && iszero(Ju_z[2, 2])
        @test isequal(Ju_zbar[1, 1], v[1]) && isequal(Ju_zbar[1, 2], v[2])
        @test isequal(Ju_zbar[2, 1], u[1]) && iszero(Ju_zbar[2, 2])

        # Empty Any[] inputs for gradient and jacobian.
        g_empty_z, g_empty_zbar = Symbolics.wirtinger_gradient(abs2(z), Any[])
        @test isempty(g_empty_z) && isempty(g_empty_zbar)
        J_e1_z, J_e1_zbar = Symbolics.wirtinger_jacobian(Any[], [z])
        @test size(J_e1_z) == (0, 1) && size(J_e1_zbar) == (0, 1)
        J_e2_z, J_e2_zbar = Symbolics.wirtinger_jacobian([abs2(z)], Any[])
        @test size(J_e2_z) == (1, 0) && size(J_e2_zbar) == (1, 0)
        J_e3_z, J_e3_zbar = Symbolics.wirtinger_jacobian(Any[], Any[])
        @test size(J_e3_z) == (0, 0) && size(J_e3_zbar) == (0, 0)

        raw_Jz, raw_Jzbar = Symbolics.wirtinger_jacobian(
            Symbolics.SymbolicT[unwrap(abs2(z))],
            Symbolics.SymbolicT[unwrap(z)],
        )
        @test raw_Jz isa Matrix{Symbolics.SymbolicT}
        @test raw_Jzbar isa Matrix{Symbolics.SymbolicT}
        @test isequal(raw_Jz[1, 1], unwrap(conj(z)))
        @test isequal(raw_Jzbar[1, 1], unwrap(z))
    end

    @testset "quantum physics workflows" begin
        # Kerr oscillator Hamiltonian: H = ω|α|^2 + (U/2)|α|^4 + g ᾱ + ḡ α.
        @variables α::Complex ω::Real U::Real g::Complex
        H = ω * abs2(α) + (1 // 2) * U * abs2(α)^2 + g * conj(α) + conj(g) * α
        dH_dα, dH_dαbar = Symbolics.wirtinger_derivative(H, α; simplify = true)
        expected_dH_dαbar = ω * α + U * abs2(α) * α + g
        @test iszero(simplify(dH_dαbar - expected_dH_dαbar; expand = true))

        # For real Hamiltonian H, ∂H/∂α == conj(∂H/∂ᾱ).
        pts = Dict(α => 0.7 - 1.1im, ω => 2.3, U => 0.4, g => -0.5 + 0.8im)
        v_dα = _eval_wirtinger(dH_dα, pts)
        v_dαbar = _eval_wirtinger(dH_dαbar, pts)
        @test v_dα ≈ conj(v_dαbar)
        @test v_dαbar ≈ pts[ω] * pts[α] + pts[U] * abs2(pts[α]) * pts[α] + pts[g]

        # Nambu / Bogoliubov linearization of coupled nonlinear complex modes.
        @variables a::Complex b::Complex ω1::Real ω2::Real J::Real
        F = [
            -im * (ω1 * a + J * b + U * abs2(a) * a + g * conj(a)),
            -im * (ω2 * b + J * a + U * abs2(b) * b),
        ]
        J_z, J_zbar = Symbolics.wirtinger_jacobian(F, [a, b]; simplify = true)
        @test iszero(simplify(J_z[1, 1] - (-im * (ω1 + U * abs2(a) + U * a * conj(a))); expand = true))
        @test iszero(simplify(substitute(J_z[1, 1], Dict(abs2(a) => a * conj(a))) - (-im * (ω1 + 2 * U * a * conj(a))); expand = true))
        @test iszero(simplify(J_z[1, 2] - (-im * J); expand = true))
        @test iszero(simplify(J_z[2, 1] - (-im * J); expand = true))
        @test iszero(simplify(J_z[2, 2] - (-im * (ω2 + U * abs2(b) + U * b * conj(b))); expand = true))
        @test iszero(simplify(substitute(J_z[2, 2], Dict(abs2(b) => b * conj(b))) - (-im * (ω2 + 2 * U * b * conj(b))); expand = true))
        @test iszero(simplify(J_zbar[1, 1] - (-im * (U * a^2 + g)); expand = true))
        @test iszero(J_zbar[1, 2])
        @test iszero(J_zbar[2, 1])
        @test iszero(simplify(J_zbar[2, 2] - (-im * U * b^2); expand = true))

        # Numerical directional perturbation check on the full Nambu linearization.
        params = Dict(ω1 => 1.5, ω2 => 2.1, J => 0.3, U => 0.6, g => 0.2 - 0.4im)
        ab0 = ComplexF64[0.8 + 0.5im, -0.4 + 0.9im]
        dab = ComplexF64[0.3 - 0.2im, 0.1 + 0.5im]
        eps = 1.0e-7
        eval_F(ab) = ComplexF64[
            _eval_wirtinger(f, merge(params, Dict(a => ab[1], b => ab[2]))) for f in F
        ]
        s0 = merge(params, Dict(a => ab0[1], b => ab0[2]))
        Jz_n = ComplexF64[_eval_wirtinger(J_z[i, j], s0) for i in 1:2, j in 1:2]
        Jzbar_n = ComplexF64[_eval_wirtinger(J_zbar[i, j], s0) for i in 1:2, j in 1:2]
        dF_fd = (eval_F(ab0 + eps * dab) - eval_F(ab0 - eps * dab)) / (2eps)
        @test dF_fd ≈ Jz_n * dab + Jzbar_n * conj(dab) atol = 1.0e-7 rtol = 1.0e-6
    end

    @testset "numerical finite-difference oracle across all expressions" begin
        z0 = 1.3 - 0.7im
        w0 = -0.4 + 1.1im
        x0 = 0.8
        y0 = -0.5
        u2_0 = 0.6 + 0.9im
        v1_0 = -0.3 + 0.5im
        v2_0 = 0.7 - 0.2im
        M0 = ComplexF64[1.1 + 0.2im -0.5 + 0.8im; 0.3 - 0.9im 0.7 + 0.4im]
        N0 = ComplexF64[-0.2 + 0.6im 0.9 - 0.1im; 0.4 + 0.5im -0.8 + 0.3im]
        base_subs = Dict(w => w0, x => x0, y => y0, u[2] => u2_0, v[1] => v1_0, v[2] => v2_0)
        δ = 0.37 - 0.61im
        eps = 1.0e-7

        cases = (
            ("z", z, z),
            ("conj(z)", conj(z), z),
            ("real(z)", real(z), z),
            ("imag(z)", imag(z), z),
            ("abs2(z)", abs2(z), z),
            ("abs(z)", abs(z), z),
            ("angle(z)", angle(z), z),
            ("sign(z)", sign(z), z),
            ("hypot(z, w)", hypot(z, w), z),
            ("hypot(z, x, w)", hypot(z, x, w), z),
            ("hypot(real(z), imag(z))", hypot(real(z), imag(z)), z),
            ("exp(z)", exp(z), z),
            ("sin(z)", sin(z), z),
            ("cos(z)", cos(z), z),
            ("log(z)", log(z), z),
            ("sqrt(z)", sqrt(z), z),
            ("z^3", z^3, z),
            ("1 / z", 1 / z, z),
            ("z / conj(z)", z / conj(z), z),
            ("z^w", z^w, z),
            ("z^conj(z)", z^conj(z), z),
            ("z * conj(z)^2", z * conj(z)^2, z),
            ("2*z^3*conj(z)^2 + 3*w", 2 * z^3 * conj(z)^2 + 3 * w, z),
            ("exp(im * abs2(z))", exp(im * abs2(z)), z),
            ("sin(z * conj(z) + w * z)", sin(z * conj(z) + w * z), z),
            ("angle(z + 2*conj(z) + w)", angle(z + 2 * conj(z) + w), z),
            ("sign(z^2 + conj(z) + w)", sign(z^2 + conj(z) + w), z),
            ("abs(z^2 - w * conj(z))", abs(z^2 - w * conj(z)), z),
            ("abs(real(z))", abs(real(z)), z),
            ("abs2(real(z))", abs2(real(z)), z),
            ("atan(imag(z), real(z))", atan(imag(z), real(z)), z),
            ("Complex(real(z), abs2(z))", Complex(real(z), abs2(z)), z),
            ("sin(Complex(real(z), x))", sin(Complex(real(z), x)), z),
            ("ifelse", ifelse(x > 0, abs2(z) + z^2, conj(z)), z),
            ("ifelse_eager", ifelse_eager(x < 0, z^2, exp(conj(z))), z),
            ("ifelse_branching", ifelse_branching(x > 0, z * conj(z), 2z), z),
            ("dot(u, v)", dot(u, v), u[1]),
            ("dot(M, N)", dot(M, N), M[1, 2]),
            ("u' * v", u' * v, u[1]),
            ("2 * (u' * v)", 2 * (u' * v), u[1]),
            ("real(u' * v)", real(u' * v), u[1]),
            ("abs2(u' * v)", abs2(u' * v), u[1]),
            ("norm(u)", norm(u), u[1]),
            ("norm(u, 2)", norm(u, 2), u[1]),
            ("norm([z, w])", norm([z, w]), z),
            ("norm([z, w], 2)", norm([z, w], 2), z),
            ("norm(z, 2)", norm(z, 2), z),
            ("sum(abs2, u)", sum(abs2, u), u[1]),
        )

        for (name, expr, var) in cases
            dz, dzbar = Symbolics.wirtinger_derivative(expr, var)
            function make_subs(zv)
                if isequal(var, u[1])
                    return merge(base_subs, Dict(u[1] => zv, u => [zv, u2_0], v => [v1_0, v2_0]))
                elseif isequal(var, M[1, 2])
                    M_cur = copy(M0)
                    M_cur[1, 2] = zv
                    return merge(
                        base_subs,
                        Dict(
                            M => M_cur, N => N0,
                            M[1, 1] => M_cur[1, 1], M[2, 1] => M_cur[2, 1], M[1, 2] => M_cur[1, 2], M[2, 2] => M_cur[2, 2],
                            N[1, 1] => N0[1, 1], N[2, 1] => N0[2, 1], N[1, 2] => N0[1, 2], N[2, 2] => N0[2, 2],
                        ),
                    )
                else
                    return merge(base_subs, Dict(var => zv))
                end
            end
            subs = make_subs(z0)
            dz_val = ComplexF64(_eval_wirtinger(dz, subs))
            dzbar_val = ComplexF64(_eval_wirtinger(dzbar, subs))
            f_num(zv) = ComplexF64(_eval_wirtinger(expr, make_subs(zv)))
            fd_dz, fd_dzbar = _fd_wirtinger(f_num, z0)
            @test isapprox(dz_val, fd_dz; atol = 1.0e-6, rtol = 1.0e-5)
            @test isapprox(dzbar_val, fd_dzbar; atol = 1.0e-6, rtol = 1.0e-5)
            dir_fd = (f_num(z0 + eps * δ) - f_num(z0 - eps * δ)) / (2eps)
            @test isapprox(dir_fd, dz_val * δ + dzbar_val * conj(δ); atol = 1.0e-6, rtol = 1.0e-5)
        end

        # Real-variable finite-difference oracle across non-holomorphic complex expressions.
        real_cases = (
            ("abs2(z + x)", abs2(z + x)),
            ("abs2(z * x)", abs2(z * x)),
            ("abs(z + x)", abs(z + x)),
            ("abs(z * x + w)", abs(z * x + w)),
            ("angle(z + x)", angle(z + x)),
            ("angle(z * x + im * x^2)", angle(z * x + im * x^2)),
            ("sign(z + x)", sign(z + x)),
            ("sign(z * x + im * x^2)", sign(z * x + im * x^2)),
            ("hypot(z + x, w)", hypot(z + x, w)),
            ("hypot(z * x, x^2, w)", hypot(z * x, x^2, w)),
            ("real(z * x + w)", real(z * x + w)),
            ("imag(z * x + w)", imag(z * x + w)),
            ("conj(z * x^2 + w)", conj(z * x^2 + w)),
            ("norm([z + x, w])", norm([z + x, w])),
            ("norm([z * x, w], 2)", norm([z * x, w], 2)),
            ("exp(im * abs2(z + x))", exp(im * abs2(z + x))),
            ("Complex(real(z * x), abs2(z + x))", Complex(real(z * x), abs2(z + x))),
            ("ifelse(y < 0, sign(z + x), abs(z + x))", ifelse(y < 0, sign(z + x), abs(z + x))),
        )
        for (name, expr) in real_cases
            dx, dxbar = Symbolics.wirtinger_derivative(expr, x)
            @test iszero(dxbar)
            subs_x(xv) = Dict(z => z0, w => w0, x => xv, y => y0)
            dx_val = ComplexF64(_eval_wirtinger(dx, subs_x(x0)))
            fd_dx = _fd_real(xv -> ComplexF64(_eval_wirtinger(expr, subs_x(xv))), x0)
            @test isapprox(dx_val, fd_dx; atol = 1.0e-6, rtol = 1.0e-5)
        end
    end

    @testset "shared-DAG memoization and type stability" begin
        # Depth-35 DAG in mixed [x, z] has 2^35 > 3e10 paths if unmemoized;
        # both complex and real Wirtinger passes complete in milliseconds.
        dag = z + x * (1 + im)
        for _ in 1:35
            dag = (1 // 2) * sin(dag) + (1 // 3) * conj(dag)
        end

        t0 = time()
        dz, dzbar = Symbolics.wirtinger_derivative(dag, z)
        elapsed_z = time() - t0
        @test elapsed_z < 2.0

        t1 = time()
        dx, dxbar = Symbolics.wirtinger_derivative(dag, x)
        elapsed_x = time() - t1
        @test elapsed_x < 2.0
        @test iszero(dxbar)

        # Verify numerical accuracy of both memoized DAG derivatives against finite differences
        # using CSE-compiled functions (plain `substitute` expands the 2^35 DAG paths).
        z0 = 0.4 + 0.3im
        x0 = 0.25
        function eval_dag(zv, xv)
            val = zv + xv * (1 + im)
            for _ in 1:35
                val = 0.5 * sin(val) + (1 / 3) * conj(val)
            end
            return val
        end
        fd_dz, fd_dzbar = _fd_wirtinger(zv -> eval_dag(zv, x0), z0)
        f_dz = build_function(dz, z, x; cse = true, expression = Val(false))
        f_dzbar = build_function(dzbar, z, x; cse = true, expression = Val(false))
        f_dx = build_function(dx, z, x; cse = true, expression = Val(false))
        @test ComplexF64(f_dz(z0, x0)) ≈ fd_dz atol = 1.0e-6 rtol = 1.0e-5
        @test ComplexF64(f_dzbar(z0, x0)) ≈ fd_dzbar atol = 1.0e-6 rtol = 1.0e-5

        fd_dx = _fd_real(xv -> eval_dag(z0, xv), x0)
        @test ComplexF64(f_dx(z0, x0)) ≈ fd_dx atol = 1.0e-6 rtol = 1.0e-5

        # Core engine return type is strictly inferred for both complex and real variables.
        cache = IdDict{Symbolics.SymbolicT, Tuple{Symbolics.SymbolicT, Symbolics.SymbolicT}}()
        @inferred Symbolics._wirtinger_diff(unwrap(abs2(z) + sin(z)), unwrap(z), cache)
        @inferred Symbolics._wirtinger_diff(unwrap(sign(z + x) + abs2(z + x)), unwrap(x), cache)
    end

    @testset "holomorphic default unchanged and error handling" begin
        # Standard Differential / derivative remain strictly holomorphic.
        @test isequal(Symbolics.derivative(conj(z), z), Differential(z)(conj(z)))
        @test_throws Symbolics.DerivativeNotDefinedError Symbolics.derivative(conj(z), z; throw_no_derivative = true)

        # Unregistered function: throws when dependent, returns (0, 0) when independent.
        @test_throws Symbolics.DerivativeNotDefinedError Symbolics.wirtinger_derivative(_wirtinger_unreg(z), z)
        dz_nd, dzbar_nd = Symbolics.wirtinger_derivative(_wirtinger_unreg(z), z; throw_no_derivative = false)
        @test isequal(dz_nd, Differential(z)(_wirtinger_unreg(z)))
        @test isequal(dzbar_nd, Differential(conj(z))(_wirtinger_unreg(z)))
        dz_ind, dzbar_ind = Symbolics.wirtinger_derivative(_wirtinger_unreg(w), z)
        @test iszero(dz_ind) && iszero(dzbar_ind)

        # Unsupported vector p-norm (p != 2): throws when dependent, (0, 0) when independent, unevaluated when throw_no_derivative=false.
        @test_throws Symbolics.DerivativeNotDefinedError Symbolics.wirtinger_derivative(norm([z, w], 3), z)
        @test_throws Symbolics.DerivativeNotDefinedError Symbolics.wirtinger_derivative(norm([z + x, w], 3), x)
        dz_n3, dzbar_n3 = Symbolics.wirtinger_derivative(norm([z, w], 3), z; throw_no_derivative = false)
        @test isequal(dz_n3, Differential(z)(norm([z, w], 3)))
        @test isequal(dzbar_n3, Differential(conj(z))(norm([z, w], 3)))
        dz_n3_ind, dzbar_n3_ind = Symbolics.wirtinger_derivative(norm([w, w], 3), z)
        @test iszero(dz_n3_ind) && iszero(dzbar_n3_ind)

        # Invalid differentiation variables rejected with ArgumentError across all entry points.
        for bad_var in (1, CNum(1 + 2im), u, f_sym, Complex(x, y))
            @test_throws ArgumentError Symbolics.wirtinger_derivative(z^2, bad_var)
            @test_throws ArgumentError Symbolics.wirtinger_derivative(abs2, bad_var)
        end
        for bad_vars in ([1], [CNum(1 + 2im)], [f_sym], [Complex(x, y)])
            @test_throws ArgumentError Symbolics.wirtinger_gradient(z^2, bad_vars)
            @test_throws ArgumentError Symbolics.wirtinger_jacobian([z^2], bad_vars)
            @test_throws ArgumentError Symbolics.sparse_wirtinger_jacobian([z^2], bad_vars)
            @test_throws ArgumentError Symbolics.wirtinger_hessian(z^2, bad_vars)
        end
        @test_throws ArgumentError Symbolics.wirtinger_hessian([z^2], [z])
    end

    @testset "sparse_wirtinger_jacobian" begin
        # 5-site coupled nonlinear lattice with nearest-neighbor hopping and parametric drive.
        @variables (ψ::Complex)[1:5] (δ::Real)[1:2] U::Real J_hop::Real g_p::Complex
        N_sites = 5
        F_lat = [
            -im * (
                (i <= 2 ? δ[i] : 1.0) * ψ[i] +
                    U * abs2(ψ[i]) * ψ[i] +
                    (i > 1 ? J_hop * ψ[i - 1] : 0) +
                    (i < N_sites ? J_hop * ψ[i + 1] : 0) +
                    (i == 1 ? g_p * conj(ψ[1]) : 0)
            ) for i in 1:N_sites
        ]

        # Pure complex lattice variables.
        Js_z, Js_zbar = Symbolics.sparse_wirtinger_jacobian(F_lat, ψ; simplify = true)
        Jd_z, Jd_zbar = Symbolics.wirtinger_jacobian(F_lat, ψ; simplify = true)
        @test Js_z isa SparseMatrixCSC{CNum}
        @test Js_zbar isa SparseMatrixCSC{CNum}
        @test size(Js_z) == (N_sites, N_sites) && size(Js_zbar) == (N_sites, N_sites)
        @test nnz(Js_z) == 5 + 2 * 4 # tridiagonal: 5 diagonal + 8 off-diagonal
        @test nnz(Js_zbar) == 5 # diagonal only (Kerr + parametric drive)
        for i in 1:N_sites, j in 1:N_sites
            @test iszero(simplify(Js_z[i, j] - Jd_z[i, j]; expand = true))
            @test iszero(simplify(Js_zbar[i, j] - Jd_zbar[i, j]; expand = true))
        end

        # Mixed real/complex variables [δ[1], δ[2], ψ[1], ..., ψ[5]].
        mixed_vars = [δ[1], δ[2], ψ[1], ψ[2], ψ[3], ψ[4], ψ[5]]
        Jms_z, Jms_zbar = Symbolics.sparse_wirtinger_jacobian(F_lat, mixed_vars; simplify = true)
        Jmd_z, Jmd_zbar = Symbolics.wirtinger_jacobian(F_lat, mixed_vars; simplify = true)
        @test Jms_z isa SparseMatrixCSC{CNum}
        @test Jms_zbar isa SparseMatrixCSC{CNum}
        @test size(Jms_z) == (N_sites, 7) && size(Jms_zbar) == (N_sites, 7)
        @test nnz(Jms_z) == 2 + 13
        @test nnz(Jms_zbar) == 5
        @test all(iszero, Jms_zbar[:, 1:2])

        # Numerical verification against dense Jacobian on mixed variables.
        pts = Dict(
            U => 0.4, J_hop => 0.25, g_p => 0.3 - 0.5im,
            δ[1] => 1.1, δ[2] => -0.7,
            ψ[1] => 0.6 + 0.2im, ψ[2] => -0.3 + 0.8im, ψ[3] => 0.5 - 0.4im,
            ψ[4] => -0.7 - 0.1im, ψ[5] => 0.2 + 0.9im,
        )
        for i in 1:N_sites, j in 1:7
            @test ComplexF64(_eval_wirtinger(Jms_z[i, j], pts)) ≈ ComplexF64(_eval_wirtinger(Jmd_z[i, j], pts))
            @test ComplexF64(_eval_wirtinger(Jms_zbar[i, j], pts)) ≈ ComplexF64(_eval_wirtinger(Jmd_zbar[i, j], pts))
        end

        # Pure real inputs return SparseMatrixCSC{Num}.
        Jr_z, Jr_zbar = Symbolics.sparse_wirtinger_jacobian([x^2, x * y], [x, y])
        @test Jr_z isa SparseMatrixCSC{Num}
        @test Jr_zbar isa SparseMatrixCSC{Num}
        @test nnz(Jr_z) == 3 && nnz(Jr_zbar) == 0
        @test isequal(Jr_z[1, 1], 2x) && iszero(Jr_z[1, 2])
        @test isequal(Jr_z[2, 1], y) && isequal(Jr_z[2, 2], x)

        # Empty Any[] inputs return sparse zero matrices with matching sizes.
        Je1_z, Je1_zbar = Symbolics.sparse_wirtinger_jacobian(Any[], [z])
        @test Je1_z isa SparseMatrixCSC && Je1_zbar isa SparseMatrixCSC
        @test size(Je1_z) == (0, 1) && size(Je1_zbar) == (0, 1) && nnz(Je1_z) == 0 && nnz(Je1_zbar) == 0
        Je2_z, Je2_zbar = Symbolics.sparse_wirtinger_jacobian([abs2(z)], Any[])
        @test Je2_z isa SparseMatrixCSC && Je2_zbar isa SparseMatrixCSC
        @test size(Je2_z) == (1, 0) && size(Je2_zbar) == (1, 0) && nnz(Je2_z) == 0 && nnz(Je2_zbar) == 0
        Je3_z, Je3_zbar = Symbolics.sparse_wirtinger_jacobian(Any[], Any[])
        @test Je3_z isa SparseMatrixCSC && Je3_zbar isa SparseMatrixCSC
        @test size(Je3_z) == (0, 0) && size(Je3_zbar) == (0, 0) && nnz(Je3_z) == 0 && nnz(Je3_zbar) == 0
    end

    @testset "wirtinger_hessian" begin
        # Kerr Hamiltonian: exact symbolic entries and real-valued symmetry relations.
        @variables α::Complex β::Complex ω::Real U::Real g::Complex J_c::Complex
        H_kerr = ω * abs2(α) + (1 // 2) * U * abs2(α)^2 + g * conj(α) + conj(g) * α
        H_zz, H_zzbar, H_zbarz, H_zbarzbar = Symbolics.wirtinger_hessian(H_kerr, [α]; simplify = true)
        @test size(H_zz) == (1, 1) && size(H_zzbar) == (1, 1)
        @test size(H_zbarz) == (1, 1) && size(H_zbarzbar) == (1, 1)
        @test iszero(simplify(H_zz[1, 1] - U * conj(α)^2; expand = true))
        @test iszero(simplify(H_zbarzbar[1, 1] - U * α^2; expand = true))
        @test iszero(
            simplify(
                substitute(H_zzbar[1, 1], Dict(abs2(α) => α * conj(α))) - (ω + 2 * U * α * conj(α));
                expand = true,
            )
        )
        @test iszero(simplify(H_zbarz[1, 1] - H_zzbar[1, 1]; expand = true))

        # Two-mode real Hamiltonian checks matrix symmetries H_zbarz == transpose(H_zzbar)
        # and H_zbarzbar == conj(H_zz) with non-trivial off-diagonal blocks.
        H_2m = ω * abs2(α) + (1 // 2) * U * abs2(α)^2 + J_c * conj(α) * β + conj(J_c) * α * conj(β) +
            g * α * β + conj(g) * conj(α) * conj(β)
        H2_zz, H2_zzbar, H2_zbarz, H2_zbarzbar = Symbolics.wirtinger_hessian(H_2m, [α, β]; simplify = true)
        pts_2m = Dict(
            α => 0.7 - 0.9im, β => -0.4 + 0.6im, ω => 2.1, U => 0.5,
            g => 0.3 + 0.8im, J_c => -0.2 + 0.5im,
        )
        eval_mat(M, s) = ComplexF64[_eval_wirtinger(M[i, j], s) for i in axes(M, 1), j in axes(M, 2)]
        M_zz = eval_mat(H2_zz, pts_2m)
        M_zzbar = eval_mat(H2_zzbar, pts_2m)
        M_zbarz = eval_mat(H2_zbarz, pts_2m)
        M_zbarzbar = eval_mat(H2_zbarzbar, pts_2m)
        @test M_zz ≈ transpose(M_zz)
        @test M_zbarzbar ≈ transpose(M_zbarzbar)
        @test M_zbarz ≈ transpose(M_zzbar)
        @test M_zzbar ≈ M_zzbar' # Hermitian for real H
        @test M_zbarzbar ≈ conj(M_zz)

        # Complex-valued non-holomorphic function with mixed [z, w, x]:
        # 2nd-order Taylor remainder finite-difference oracle |f(v + h*dv) - f(v) - h*df - (h^2/2)*d2f| = O(h^3).
        f_nh = z^2 * conj(w) + abs2(z) * x^2 + exp(im * x) * conj(z)
        vars_nh = [z, w, x]
        g_z, g_zbar = Symbolics.wirtinger_gradient(f_nh, vars_nh)
        Hzz, Hzzbar, Hzbarz, Hzbarzbar = Symbolics.wirtinger_hessian(f_nh, vars_nh)
        @test size(Hzz) == (3, 3) && size(Hzzbar) == (3, 3)
        @test size(Hzbarz) == (3, 3) && size(Hzbarzbar) == (3, 3)
        # Real variable x (index 3) has identically zero conj-row and conj-column entries.
        @test all(iszero, Hzbarz[3, :]) && all(iszero, Hzbarzbar[3, :])
        @test all(iszero, Hzzbar[:, 3]) && all(iszero, Hzbarzbar[:, 3])

        v0 = ComplexF64[1.1 - 0.6im, -0.5 + 0.9im, 0.7]
        dv = ComplexF64[0.35 + 0.45im, -0.25 + 0.55im, 0.4] # real perturbation on x
        make_nh_subs(v) = Dict(z => v[1], w => v[2], x => real(v[3]))
        s0 = make_nh_subs(v0)
        f0 = ComplexF64(_eval_wirtinger(f_nh, s0))
        gz_v = ComplexF64[_eval_wirtinger(e, s0) for e in g_z]
        gzbar_v = ComplexF64[_eval_wirtinger(e, s0) for e in g_zbar]
        Hzz_v = eval_mat(Hzz, s0)
        Hzzbar_v = eval_mat(Hzzbar, s0)
        Hzbarz_v = eval_mat(Hzbarz, s0)
        Hzbarzbar_v = eval_mat(Hzbarzbar, s0)
        # Schwarz symmetries hold even for complex-valued f_nh.
        @test Hzz_v ≈ transpose(Hzz_v)
        @test Hzbarzbar_v ≈ transpose(Hzbarzbar_v)
        @test Hzbarz_v ≈ transpose(Hzzbar_v)

        df_v = transpose(gz_v) * dv + transpose(gzbar_v) * conj(dv)
        d2f_v = transpose(dv) * Hzz_v * dv +
            transpose(dv) * Hzzbar_v * conj(dv) +
            transpose(conj(dv)) * Hzbarz_v * dv +
            transpose(conj(dv)) * Hzbarzbar_v * conj(dv)
        taylor_rem(h) = abs(
            ComplexF64(_eval_wirtinger(f_nh, make_nh_subs(v0 + h * dv))) -
                (f0 + h * df_v + 0.5 * h^2 * d2f_v)
        )
        r_big = taylor_rem(1.0e-2)
        r_small = taylor_rem(1.0e-3)
        @test r_small < 1.0e-8
        @test 500.0 < r_big / r_small < 2000.0 # cubic O(h^3) scaling

        # Arr variable input and empty Any[] input.
        Hu_zz, Hu_zzbar, Hu_zbarz, Hu_zbarzbar = Symbolics.wirtinger_hessian(dot(u, u), u)
        @test size(Hu_zz) == (2, 2) && all(iszero, Hu_zz) && all(iszero, Hu_zbarzbar)
        @test isone(Hu_zzbar[1, 1]) && iszero(Hu_zzbar[1, 2]) && iszero(Hu_zzbar[2, 1]) && isone(Hu_zzbar[2, 2])
        @test isone(Hu_zbarz[1, 1]) && iszero(Hu_zbarz[1, 2]) && iszero(Hu_zbarz[2, 1]) && isone(Hu_zbarz[2, 2])

        He_zz, He_zzbar, He_zbarz, He_zbarzbar = Symbolics.wirtinger_hessian(abs2(z), Any[])
        @test size(He_zz) == (0, 0) && size(He_zzbar) == (0, 0)
        @test size(He_zbarz) == (0, 0) && size(He_zbarzbar) == (0, 0)
    end

    @testset "Differential, LazyVectorOperator, and SymStruct pass-throughs" begin
        # Nested Differential pass-through (commuting and same-variable).
        Dt = Differential(t)
        dz, dzbar = Symbolics.wirtinger_derivative(Dt(abs2(z)), z)
        @test iszero(dz) && iszero(dzbar)

        dz, dzbar = Symbolics.wirtinger_derivative(Dt(z), z)
        @test iszero(dz) && iszero(dzbar)

        dz, dzbar = Symbolics.wirtinger_derivative(Dt(t * abs2(z)), z)
        @test isequal(dz, conj(z)) && isequal(dzbar, z)

        dz, dzbar = Symbolics.wirtinger_derivative(Dt(abs2(α_t)), α_t)
        @test isequal(dz, conj(Dt(α_t))) && isequal(dzbar, Dt(α_t))

        dz, dzbar = Symbolics.wirtinger_derivative(Dt(α_t), α_t)
        @test iszero(dz) && iszero(dzbar)

        dt_d, dtbar_d = Symbolics.wirtinger_derivative(Dt(α_t), t)
        @test isequal(dt_d, Differential(t, 2)(α_t)) && iszero(dtbar_d)

        dz_f, dzbar_f = Symbolics.wirtinger_derivative(Differential(z)(f_sym(z)), z)
        @test isequal(dz_f, Differential(z, 2)(f_sym(z))) && iszero(dzbar_f)

        dz_nd, dzbar_nd = Symbolics.wirtinger_derivative(Dt(_wirtinger_unreg(z)), z; throw_no_derivative = false)
        @test isequal(dz_nd, Differential(z)(Dt(_wirtinger_unreg(z))))
        @test isequal(dzbar_nd, Differential(conj(z))(Dt(_wirtinger_unreg(z))))

        # LazyVectorOperator pass-throughs: Laplacian, Divergence, Curl (2D/3D), Grad.
        @variables s::Real
        dz, dzbar = Symbolics.wirtinger_derivative(Laplacian([x, y])(x^2 * abs2(z) + y^2 * z), z)
        @test iszero(simplify(dz - (2 * conj(z) + 2)))
        @test iszero(simplify(dzbar - 2 * z))

        dz, dzbar = Symbolics.wirtinger_derivative(Divergence([x, y])([x * abs2(z), y * conj(z)]), z)
        @test iszero(simplify(dz - conj(z)))
        @test iszero(simplify(dzbar - (z + 1)))

        dz, dzbar = Symbolics.wirtinger_derivative(Curl([x, y])([y * abs2(z), x * z^2]), z)
        @test iszero(simplify(dz - (2 * z - conj(z))))
        @test iszero(simplify(dzbar - (-z)))

        dz, dzbar = Symbolics.wirtinger_derivative(Grad([x, y])(x * abs2(z) + y * conj(z))[1], z)
        @test isequal(dz, conj(z)) && isequal(dzbar, z)

        dz, dzbar = Symbolics.wirtinger_derivative(Curl([x, y, s])([y * abs2(z), x * z^2, s])[3], z)
        @test iszero(simplify(dz - (2 * z - conj(z))))
        @test iszero(simplify(dzbar - (-z)))

        # SymStruct field projections (independent and time-dependent).
        @variables rec::_WirtingerRec rec_t(t)::_WirtingerRec
        dz, dzbar = Symbolics.wirtinger_derivative(abs2(rec.a), rec.a)
        @test isequal(dz, conj(rec.a)) && isequal(dzbar, rec.a)

        dz, dzbar = Symbolics.wirtinger_derivative(abs2(rec.a), rec.b)
        @test iszero(dz) && iszero(dzbar)

        gr_z, gr_zbar = Symbolics.wirtinger_gradient(abs2(rec.a) + rec.b^2, [rec.a, rec.b])
        @test isequal(gr_z[1], conj(rec.a)) && isequal(gr_zbar[1], rec.a)
        @test isequal(gr_z[2], 2 * rec.b) && iszero(gr_zbar[2])

        dt_r, dtbar_r = Symbolics.wirtinger_derivative(abs2(rec_t.a), t)
        @test iszero(dtbar_r)
        @test iszero(
            simplify(
                dt_r - 2 * (real(rec_t.a) * real(Dt(rec_t.a)) + imag(rec_t.a) * imag(Dt(rec_t.a)))
            )
        )
        dt_ind, dtbar_ind = Symbolics.wirtinger_derivative(abs2(rec.a), t)
        @test iszero(dt_ind) && iszero(dtbar_ind)
    end
end
