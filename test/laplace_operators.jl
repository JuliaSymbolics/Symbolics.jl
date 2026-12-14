using Symbolics
using Symbolics: InverseLaplaceTransform, unwrap
using Symbolics.SymbolicUtils: iscall, operation, arguments, isconst, unwrap_const
using Test
import Nemo, Groebner

@variables t s a b
@syms f(t) G(s)

# `h` stands for `f` in the numerical checks: smooth, decaying, neither even nor odd.
h(u) = exp(-u^2) * (1 + u / 2)

# ∫_0^T g(u) du by tanh-sinh quadrature, which also handles integrable singularities at 0.
# T = 60 suffices: every integrand below decays at least like exp(-1.5u).
function quad0(g; T = 60.0, step = 1 / 512)
    total = 0.0
    for x in -4:step:3
        q = exp(-π * sinh(x))
        total += g(T / (1 + q)) * T * π * cosh(x) * q / (1 + q)^2
    end
    return step * total
end
# Simpson's rule on [-L, L], for the two-sided transforms of `h`.
function quad2(g; L = 30.0, n = 12_000)
    du = 2L / n
    return du / 3 * sum((i == 0 || i == n ? 1 : iseven(i) ? 2 : 4) * g(-L + i * du) for i in 0:n)
end

has_transform(ex) = Symbolics.SymbolicUtils.query(Symbolics.is_transform_term, unwrap(ex))
# `substitute` leaves calls such as `sqrt(π)` unevaluated, so compile instead
num(ex, vals) = build_function(ex, s, a, b; expression = Val(false))(vals[s], vals[a], vals[b])

# Value of `ex` with the symbols in `vals` and `f` replaced by `h`, computing every forward
# transform term by quadrature.
function evalnum(ex, vals)
    ex = unwrap(ex)
    isconst(ex) && return unwrap_const(ex)
    iscall(ex) || return vals[ex]
    op, args = operation(ex), arguments(ex)
    if op isa LaplaceTransform
        p = evalnum(op.point, vals)
        g = u -> evalnum(only(args), merge(vals, Dict(op.var => u))) * exp(-p * u)
        return op.twosided ? quad2(g) : quad0(g)
    end
    isequal(op, operation(unwrap(f(t)))) && return h(evalnum(only(args), vals))
    return op(map(x -> evalnum(x, vals), args)...)
end

@testset "operators" begin
    L = LaplaceTransform(t => s)
    @test repr(L) == "LaplaceTransform(t => s)"
    @test repr(LaplaceTransform(t => s; twosided = true)) == "LaplaceTransform(t => s; twosided = true)"
    @test repr(InverseLaplaceTransform(s => t)) == "InverseLaplaceTransform(s => t)"
    @test isequal(L, LaplaceTransform(t => s)) && hash(L) == hash(LaplaceTransform(t => s))
    @test !isequal(L, LaplaceTransform(t => s; twosided = true))
    @test L(f(t)) isa Num && has_transform(L(f(t)))
    @test_throws ArgumentError LaplaceTransform(t^2 => s)
    @test_throws ArgumentError LaplaceTransform(t => t + s)
    @test_throws ArgumentError L(2)
    @test isequal(expand_transforms(L(f(t))), L(f(t)))
    # a derivative in the evaluation point stays unevaluated rather than 0
    @test has_transform(expand_derivatives(Differential(s)(L(f(t)))))
    @test isequal(laplace([1, t], t => s), [1 / s, 1 / s^2])
end

@testset "one-sided table, checked by quadrature" begin
    vals = Dict(s => 3.5, a => 1.3, b => 0.7)
    @testset "$ex" for ex in [
            1, t, t^3, sqrt(t), t^(3 // 2), t^(-1 // 2), exp(-2t), exp(a * t), exp(2t + 1),
            sin(3t), cos(3t), sinh(2t), cosh(2t), sin(a * t), t * sin(t), t * sin(2t), t * cos(t),
            t * cos(2t), sin(2t) - 2t * cos(2t), sin(2t) + 2t * cos(2t), cos(2t) - 2t * sin(2t),
            cos(2t) + 2t * sin(2t), sin(1 + 2t), cos(1 + 2t), sin(b + a * t), exp(-t) * sin(2t),
            exp(-t) * cos(2t), exp(-t) * sinh(2t), exp(-t) * cosh(2t), t^3 * exp(-2t), t * exp(-2t),
            t^2 * exp(t), t * exp(t), exp(-t) * t^(-1 // 2), t^2 * sin(3t), t * exp(-t) * cos(t),
            t * cosh(t), 3t^2 - a * exp(-t) + 5, t^21, t^21 * exp(-t), t^30 * exp(-t),
        ]
        F = laplace(ex, t => s)
        @test !has_transform(F)
        g = build_function(substitute(Num(ex), Dict(a => 1.3, b => 0.7)), t; expression = Val(false))
        @test num(F, vals) ≈ quad0(u -> g(u) * exp(-3.5u)) rtol = 1.0e-8
    end
    # agrees with the five-argument form
    @syms F(s)
    @test isequal(laplace(exp(4t) + 5, t => s), laplace(exp(4t) + 5, f, t, F, s))
    # complex input: e^{it} ↔ 1/(s - i)
    Z = laplace(exp(im * t), t => s)
    @test num(real(Z), vals) + im * num(imag(Z), vals) ≈ 1 / (3.5 - im)
    # no closed form in the table: unevaluated, not an integral
    for ex in [log(t), exp(-t^2), 1 / (1 + t)]
        @test isequal(laplace(ex, t => s), LaplaceTransform(t => s)(ex))
    end
    @test isequal(laplace(exp(-t) / sqrt(t), t => s), LaplaceTransform(t => s + 1)(1 / sqrt(t)))
end

@testset "one-sided inverse table, checked by quadrature" begin
    vals = Dict(s => 5.5, a => 1.3, b => 0.7)
    @testset "$F" for F in [
            1 / s, 1 / (s + 2), 1 / s^3, 1 / s^(3 // 2), 1 / (2s^(3 // 2)), 1 / (s^2 + 4), s / (s^2 + 4),
            s / (s^2 + 4)^2, (s^2 - 4) / (s^2 + 4)^2, 1 / (s^2 + 4)^2, s^2 / (s^2 + 4)^2,
            s * (s^2 - 4) / (s^2 + 4)^2, s * (s^2 + 12) / (s^2 + 4)^2,
            1 / (s^2 - 4), s / (s^2 - 4), 1 / ((s + 1)^2 + 4), (s + 1) / ((s + 1)^2 + 4), 1 / (s + 2)^3,
            1 / (s + 2)^(5 // 2), (s + 2) / (s^2 - 3s - 4), 1 / (s^2 + 2s + 5), 3 / s - 2 / (s + 1)^2, 2cos(b) / (s^2 + 4),
            1 / (s + 2.5), 1 / (s + exp(-2)), 1 / s^22,
        ]
        f_ = inverse_laplace(F, s => t)
        @test !has_transform(f_)
        g = build_function(substitute(f_, Dict(a => 1.3, b => 0.7)), t; expression = Val(false))
        @test quad0(u -> g(u) * exp(-5.5u)) ≈ num(F, vals) rtol = 1.0e-8
    end
    # the table maps (s sin b + 4cos b)/(s² + 4) to sin(b + 2t), and the linearity of
    # `inverse_laplace` drops the cos(b) of 4cos(b)/(s² + 4); the operator must do neither
    F = (s * sin(b) + 4cos(b)) / (s^2 + 4)
    f_ = inverse_laplace(F, s => t)
    @test isequal(expand(f_ - (sin(b) * cos(2t) + 2cos(b) * sin(2t))), 0)
    # partial fractions do not handle a symbolic coefficient: unevaluated
    for F in [1 / (a + s^2), (s * cos(b) - a * sin(b)) / (a^2 + s^2)]
        @test has_transform(inverse_laplace(F, s => t))
    end
    @test isequal(inverse_laplace(2, s => t), 2InverseLaplaceTransform(s => t)(Num(1)))
end

@testset "regressions" begin
    # n! overflows Int for n > 20
    @test isequal(laplace(t^21, t => s), factorial(big(21)) / s^22)
    @test isequal(inverse_laplace(1 / s^22, s => t), t^21 / factorial(big(21)))
    @test has_transform(inverse_laplace(1 / (s + 1)^22, s => t))
    # a table coefficient slot must not bind an expression in s (or t)
    for F in [1 / (s + exp(-s)), 1 / (s^2 + sin(s)), exp(-s) / s, s / (s^2 + s * exp(-s))]
        @test isequal(inverse_laplace(F, s => t), InverseLaplaceTransform(s => t)(F))
    end
    for ex in [exp(t * exp(-t)), 1 / (t + exp(-t)), sin(t * exp(-t))]
        @test isequal(laplace(ex, t => s), LaplaceTransform(t => s)(ex))
    end
    # a product of constants is a constant, not a product with no factor in t
    @test isequal(laplace(2a, t => s), 2a / s)
    @test isequal(laplace(a * b, t => s; twosided = true), a * b * LaplaceTransform(t => s; twosided = true)(Num(1)))
    @test isequal(inverse_laplace(2a, s => t), 2a * InverseLaplaceTransform(s => t)(Num(1)))
    # a low ambient BigFloat precision does not change a scale (it gave 0.375 for 1/3.0)
    @variables ω
    @test isequal(setprecision(() -> laplace(f(3.0t), t => s), BigFloat, 2), laplace(f(3.0t), t => s))
    @test isequal(setprecision(() -> fourier(f(3.0t), t => ω), BigFloat, 2), fourier(f(3.0t), t => ω))
    @test isequal(laplace(f(3.0t), t => s), (1 / 3.0) * LaplaceTransform(t => (1 / 3.0) * s)(f(t)))
    # a subnormal scale is finite: Laplace keeps it, Fourier leaves the term unevaluated
    @test isequal(laplace(f(1.0e308t), t => s), 1.0e-308 * LaplaceTransform(t => 1.0e-308 * s)(f(t)))
    @test isequal(fourier(f(1.0e308t), t => ω), FourierTransform(t => ω)(f(1.0e308t)))
    # the shift exponent k d/c and the scaled point k/c do not wrap around in Int
    M = typemax(Int)
    T2M = LaplaceTransform(t => M * s; twosided = true)
    for d in (2, big(2))
        @test isequal(laplace(f(t + d), t => M * s; twosided = true), exp(2big(M) * s) * T2M(f(t)))
    end
    @test isequal(laplace(f(t + 2), t => M; twosided = true), exp(Num(2big(M))) * LaplaceTransform(t => M; twosided = true)(f(t)))
    @test isequal(inverse_laplace(G(s + 3), s => M * t; twosided = true), exp(-3big(M) * t) * InverseLaplaceTransform(s => M * t; twosided = true)(G(s)))
    @test isequal(laplace(f(t / 2), t => M * s), 2 * LaplaceTransform(t => 2big(M) * s)(f(t)))
    # nor does arithmetic on the narrowed results: the kernel sign, the frequency shift s - a,
    # n!/s^(n+1) at a numeric point, and a constant factor times n!
    point = (typemax(Int) ÷ 2 + 1) * t # doubled by the shift, it reaches -typemin(Int)
    @test isequal(inverse_laplace(G(s - big(2)), s => point; twosided = true), exp((big(typemax(Int)) + 1) * t) * InverseLaplaceTransform(s => point; twosided = true)(G(s)))
    m = typemin(Int)
    @test isequal(laplace(exp(m * t) * f(t), t => s), LaplaceTransform(t => s - big(m))(f(t)))
    @test isequal(laplace(exp(-t) * f(t), t => M), LaplaceTransform(t => big(M) + 1)(f(t)))
    @test isequal(laplace(t^63, t => 2), Num(factorial(big(63)) // big(2)^64))
    @test isequal(inverse_laplace(1 / s^64, s => 2), Num(big(2)^63 // factorial(big(63))))
    @test isequal(laplace(4t^20, t => s), 4factorial(big(20)) / s^21)
    # a float outside the normal Float64 range stays wide instead of becoming NaN
    n200 = factorial(big(200))
    @test isequal(laplace(t^200, t => 2.0), Num(n200 / big(2.0)^201))
    @test isequal(laplace(1.5t^200, t => s), Num(1.5 * n200) / s^201)
    for n in (200, 250) # subnormal, and zero, as a Float64
        @test isequal(inverse_laplace(1 / s^n, s => 2.0), Num(big(2.0)^(n - 1) / factorial(big(n - 1))))
    end
    # a low ambient precision does not reach this arithmetic either (s - a gave 1.0 for 0.9)
    shifted = 3exp(0.1t) * f(t)
    @test isequal(setprecision(() -> laplace(shifted, t => 1), BigFloat, 2), laplace(shifted, t => 1))
    # a scale or shift whose reciprocal or ratio is not a finite float
    for (ex, twosided) in [(f(nextfloat(0.0) * t), false), (f(1.0e-320 * t), true), (f(1.0e-300 * t + 1.0e300), true)]
        @test isequal(laplace(ex, t => s; twosided), LaplaceTransform(t => s; twosided)(ex))
    end
end

@testset "symbolic functions, checked by quadrature" begin
    vals = Dict(s => 1.7, a => 1.3)
    @testset "$ex, twosided = $twosided" for (ex, twosided) in [
            (3f(t), false), (f(2t), false), (f(t / 2), false), (exp(-t) * f(t), false),
            (exp(2t + 1) * f(3t), false), (a * f(t) + t^2, false), (f(t) / 4, false),
            (f(2t - 1), true), (f(-t), true), (f(2 - 3t), true), (exp(t) * f(t), true), (f(t + a), true),
        ]
        F = laplace(ex, t => s; twosided)
        @test !isequal(F, LaplaceTransform(t => s; twosided)(ex))
        direct = evalnum(LaplaceTransform(t => s; twosided)(ex), vals)
        @test evalnum(F, vals) ≈ direct rtol = 1.0e-8
    end
    @test isequal(laplace(f(2t), t => s), (1 // 2) * LaplaceTransform(t => (1 // 2) * s)(f(t)))
    @test isequal(laplace(f(t - 1), t => s; twosided = true), exp(-s) * LaplaceTransform(t => s; twosided = true)(f(t)))
    # one-sided, a shift or reversal of f is not determined by F, and a symbolic scale may be negative
    for ex in [f(t - 1), f(t + 1), f(-t), f(a * t), f(t)^2, t * f(t)]
        @test isequal(laplace(ex, t => s), LaplaceTransform(t => s)(ex))
    end
    # two-sided, constants and elementary functions have no transform
    T2 = LaplaceTransform(t => s; twosided = true)
    @test isequal(laplace(3, t => s; twosided = true), 3T2(Num(1)))
    @test isequal(laplace(sin(t), t => s; twosided = true), T2(sin(t)))
end

@testset "inverse, symbolic functions" begin
    I1 = InverseLaplaceTransform(s => t)
    @test isequal(inverse_laplace(G(2s + 1), s => t), exp(-t / 2) * (1 // 2) * InverseLaplaceTransform(s => (1 // 2) * t)(G(s)))
    @test isequal(inverse_laplace(G(s - a), s => t), exp(a * t) * I1(G(s)))
    @test isequal(inverse_laplace(G(-s), s => t), I1(G(-s)))
    @test isequal(inverse_laplace(G(-s), s => t; twosided = true), InverseLaplaceTransform(s => -t; twosided = true)(G(s)))
    @test isequal(inverse_laplace(3G(s) / s, s => t), 3I1(G(s) / s))
end

@testset "expand_transforms mixes Laplace and Fourier terms" begin
    @variables ω
    ex = LaplaceTransform(t => s)(t) + real(FourierTransform(t => ω)(2f(t)))
    @test isequal(expand_transforms(ex), 1 / s^2 + 2real(FourierTransform(t => ω)(f(t))))
end
