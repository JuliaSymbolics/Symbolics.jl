using Symbolics
using Symbolics: Convolution, InverseFourierTransform, unwrap, rect, tri, heaviside, dirac
using Symbolics.SymbolicUtils: iscall, operation, arguments, isconst, unwrap_const
using Test

@variables t w a d x y
@syms f(t)
C = Convolution(t)

# midpoint rule on [lo, hi]; accurate to about (hi - lo) / n across a jump
midpoint(g, lo, hi; n = 200_000) = (du = (hi - lo) / n; du * sum(g(lo + (i - 0.5) * du) for i in 1:n))

@testset "closed forms agree with quadrature of the definition" begin
    cases = [
        (rect(t), rect(t), rect, rect, (-1.0, 1.0)),
        (heaviside(t), heaviside(t), heaviside, heaviside, (-1.0, 3.0)),
        (exp(-t^2), exp(-2t^2), u -> exp(-u^2), u -> exp(-2u^2), (-12.0, 12.0)),
        (exp(-0.5t^2), exp(-t^2 / 3), u -> exp(-0.5u^2), u -> exp(-u^2 / 3), (-20.0, 20.0)),
        (a * exp(-t^2) - exp(-2t^2) / 3, 2exp(-t^2), u -> 0.7exp(-u^2) - exp(-2u^2) / 3, u -> 2exp(-u^2), (-12.0, 12.0)),
    ]
    for (fs, gs, fn, gn, support) in cases
        result = convolve(fs, gs, t)
        @test !Symbolics.hasnode(Symbolics.is_convolution_term, unwrap(result))
        r = build_function(substitute(result, Dict(a => 0.7)), t; expression = Val(false))
        for tv in (-0.7, 0.0, 0.3, 1.2, 2.5)
            @test r(tv) ≈ midpoint(τ -> fn(τ) * gn(tv - τ), support...) atol = 1.0e-4
        end
    end
    # bilinearity keeps the closed form and leaves the rest unevaluated
    @test isequal(convolve(3rect(t) - exp(-t^2) / 2, 2rect(t), t), 6tri(t) - C(exp(-t^2), rect(t)))
    @test isequal(convolve(a * heaviside(t), heaviside(t) / d, t), a * t * heaviside(t) / d)
    @test isequal(convolve(0, f(t), t), Num(0))
    # the shift of a symbolic function by an impulse, in either order
    @test isequal(convolve(dirac(t - d), f(t), t), f(t - d))
    @test isequal(convolve(exp(-t^2) * f(t), dirac(t + 1), t), exp(-(t + 1)^2) * f(t + 1))
    @test isequal(convolve(dirac(t), f(t), t), f(t))
    # exact arithmetic: integers do not wrap around
    m = typemax(Int)
    @test isequal(convolve(exp(-m * t^2), exp(-m * t^2), t), sqrt(Num(π) / (2 * big(m))) * exp(-(m // 2) * t^2))
    n = -big(typemin(Int))
    @test isequal(convolve(exp(typemin(Int) * t^2), exp(-t^2), t), sqrt(Num(π) / (n + 1)) * exp(-(n // (n + 1)) * t^2))
    @test isequal(convolve(m * rect(t), 2rect(t), t), 2big(m) * tri(t))
    @test isequal(convolve(rect(t) / m, rect(t) / m, t), (1 // big(m)^2) * tri(t))
    # a sum exposed by taking out a coefficient is split as well
    @test isequal(convolve(2 * (rect(t) + exp(-t^2)), rect(t), t), 2 * (tri(t) + C(exp(-t^2), rect(t))))
    # and sums of the pieces are exact too
    @test isequal(convolve(m * tri(t) + m * rect(t), dirac(t) + rect(t), t), 2big(m) * tri(t) + m * rect(t) + m * C(tri(t), rect(t)))
    @test isequal(convolve(0, 1, t), Num(0))
    @test isequal(convolve(1, 2, t), C(Num(1), 2))
end

@testset "everything else stays an exact unevaluated term" begin
    D = Differential(t)
    for (fs, gs) in (
            (f(t), f(t)), (rect(2t), rect(t)), (rect(t), heaviside(t)), (heaviside(-t), heaviside(t)),
            (exp(-a * t^2), exp(-t^2)), (exp(t^2), exp(-t^2)), (exp(-t^2 - t), exp(-t^2)),
            (exp(-1.0e308 * t^2), exp(-1.0e308 * t^2)), (exp(-1.0e-310 * t^2), exp(-t^2 / 1.0e10)),
            (dirac(2t), f(t)), (dirac(t, 1), f(t)), (dirac(t - 1), D(f(t))), (dirac(t - t^2), f(t)),
            (dirac(t - 1), real(FourierTransform(w => t)(f(w)))), (1.0e300rect(t), 1.0e300rect(t)),
        )
        @test isequal(convolve(fs, gs, t), C(fs, gs))
    end
end

# `h` stands for `f` in the numerical checks: smooth, decaying, neither even nor odd.
h(u) = exp(-u^2) * (1 + u / 2)
simpson(g; L = 12.0, n = 1200) = (du = 2L / n; du / 3 * sum((i == 0 || i == n ? 1 : iseven(i) ? 2 : 4) * g(-L + i * du) for i in 0:n))

# `(N, β)` with the transform N ∫ g(u) exp(iβku) du evaluated at k.
function kernel(::Type{T}, convention) where {T}
    N, β = Dict(:angular => (1.0, -1.0), :ordinary => (1.0, -2π), :unitary => (1 / sqrt(2π), -1.0))[convention]
    T === FourierTransform && return N, β
    return (convention === :angular ? 1 / 2π : N), -β
end
transform_num(T, convention, g, k) = ((N, β) = kernel(T, convention); N * simpson(u -> g(u) * cis(β * k * u)))

# Value of `ex` with the symbols in `vals` and `f` replaced by `h`, computing every transform
# term by quadrature. A shifted `f` stays inside its term at a symbolic frequency.
function evalnum(ex, vals)
    ex = unwrap(ex)
    isconst(ex) && return unwrap_const(ex)
    iscall(ex) || return vals[ex]
    op, args = operation(ex), arguments(ex)
    if (op === real || op === imag) && Symbolics.is_fourier_term(args[1])
        F = operation(args[1])
        integrand = x -> evalnum(only(arguments(args[1])), merge(vals, Dict(F.var => x)))
        return op(transform_num(typeof(F), F.convention, integrand, evalnum(F.point, vals)))
    end
    isequal(op, operation(unwrap(f(t)))) && return h(evalnum(only(args), vals))
    return op(map(z -> evalnum(z, vals), args)...)
end
evalnum(z::Complex{Num}, vals) = evalnum(real(z), vals) + im * evalnum(imag(z), vals)

@testset "convolution theorem agrees with quadrature of the definition" begin
    for (T, u, k) in ((FourierTransform, t, w), (InverseFourierTransform, w, t)),
            convention in (:angular, :ordinary, :unitary)
        transform = T === FourierTransform ? fourier : inverse_fourier
        result = transform(Convolution(u)(f(u), 2f(2u - d)), u => k; convention)
        @test result isa Complex{Num}
        @test !Symbolics.hasnode(Symbolics.is_convolution_term, unwrap(real(result)))
        conv(v) = simpson(τ -> h(τ) * 2h(2(v - τ) - 0.3))
        for kv in (-1.3, 0.0, 0.4, 2.1)
            vals = Dict(unwrap(d) => 0.3, unwrap(k) => kv)
            @test evalnum(result, vals) ≈ transform_num(T, convention, conv, kv) atol = 1.0e-8
        end
    end
    # where the phase of the shift is exact, the theorem leaves only transforms of `f` itself
    lowered = fourier(Convolution(t)(f(t), 2f(2t - 1 // 2)), t => 1)
    terms = Symbolics.filterchildren(Symbolics.is_fourier_term, unwrap(real(lowered)))
    @test !isempty(terms) && all(z -> isequal(only(arguments(z)), unwrap(f(t))), terms)
    # a convolution in another variable is not taken apart
    @variables s
    @test isequal(fourier(Convolution(s)(f(t), s), t => w), FourierTransform(t => w)(Convolution(s)(f(t), s)))
end

@testset "extreme coefficients and shifts" begin
    @variables b
    @test isequal(convolve(a * b, dirac(t), t), a * b)
    # the impulse shift stays exact through the substitution
    m = typemax(Int)
    @test isequal(convolve(dirac(t + m), f(t + 1), t), f(t + (big(m) + 1)))
    # the scale factors of the two transforms multiply to 1 // m^2
    F = fourier(C(f(m * t), f(m * t)), t => w)
    @test Symbolics._anyconst(v -> v isa Rational && abs(v) == 1 // big(m)^2, real(F))
    # a coefficient that underflows to zero leaves the term unevaluated
    g = 1.0e-180 * exp(-1.0e-200 * t^2)
    @test isequal(convolve(g, g, t), C(g, g))
end

@testset "operator construction" begin
    @test isequal(Convolution(t), Convolution(t))
    @test hash(Convolution(t)) == hash(Convolution(t))
    @test !isequal(Convolution(t), Convolution(w))
    @test isequal(C(f(t), rect(t)), C(f(t), rect(t)))
    @test hash(C(f(t), rect(t))) == hash(C(f(t), rect(t)))
    @test !isequal(C(f(t), rect(t)), Convolution(w)(f(t), rect(t)))
    @test repr(C) == "Convolution(t)"
    @test C(f(t), 1) isa Num
    for v in (2t, 1, im, real(FourierTransform(d => w)(f(d))))
        @test_throws ArgumentError Convolution(v)
    end
    @test_throws ArgumentError C(1, 2.0)
    @test_throws ArgumentError C(Complex{Num}(t, a), f(t))
    @syms zc::Complex{Real}
    @test_throws ArgumentError C(zc, f(t))
    @variables A[1:2]
    @test_throws ArgumentError convolve(unwrap(A), f(t), t)
end

@testset "safety of unevaluated terms" begin
    T = C(a * f(t), f(t - d))
    # derivatives in a variable of the term stay unevaluated, never 0 or a chain-rule product
    for v in (t, a, d)
        D = Differential(v)
        @test isequal(expand_derivatives(D(T)), D(T))
    end
    @test isequal(expand_derivatives(Differential(w)(T)), Num(0))
    # the Leibniz rule would substitute the integration variable into the term
    @syms s
    for G in (
            Integral(s in Symbolics.DomainSets.ClosedInterval(0, a))(C(s * f(t), f(t))),
            Integral(t in Symbolics.DomainSets.ClosedInterval(0, a))(C(f(t), f(t))),
        )
        @test isequal(expand_derivatives(Differential(a)(G)), Differential(a)(G))
    end
    # sparsity patterns include every variable of the term and its cross terms
    @test Matrix(Symbolics.jacobian_sparsity([T], [t, a, d, w])) == Bool[1 1 1 0]
    @test Matrix(Symbolics.hessian_sparsity(C(x * f(t), y * f(t)), [x, y]))[1, 2]
    # substitution replaces a whole term, and does not enter one
    @test isequal(substitute(T + a, Dict(a => 1)), T + 1)
    @test isequal(substitute(T + 1, Dict(T => 2)), Num(3))
    # a rewriter rebuilds the term with its type
    @test isequal(simplify(C(f(t) + f(t), f(t))), C(2f(t), f(t)))
    # generated code cannot evaluate a term
    @test_throws ArgumentError build_function(C(exp(-t^2), rect(t)), t; expression = Val(false))(1.0)
end
