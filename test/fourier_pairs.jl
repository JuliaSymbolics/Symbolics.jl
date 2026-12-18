using Symbolics
using Symbolics: heaviside, rect, tri, unwrap
using Test

@variables t w a T B t0

# Trapezoid rule with `n` panels on [-L, L]. The steps are powers of two, so that every jump of
# the forward integrands below falls exactly on a node, where the signals take the mean value.
trapezoid(g, L, n) = (du = 2L / n; du * (sum(g(-L + i * du) for i in 1:(n - 1)) + (g(-L) + g(L)) / 2))

# `(N, β)` with the transform N ∫ g(u) exp(iβku) du evaluated at k.
function kernel(forward, convention)
    N, β = Dict(:angular => (1.0, -1.0), :ordinary => (1.0, -2π), :unitary => (1 / sqrt(2π), -1.0))[convention]
    return forward ? (N, β) : (convention === :angular ? 1 / 2π : N, -β)
end
transform_num(forward, convention, g, k, L, n) = ((N, β) = kernel(forward, convention); N * trapezoid(u -> g(u) * cis(β * k * u), L, n))

numeric(ex, x, vals) = build_function(substitute(ex, vals), x; expression = Val{false})
numeric(z::Complex{Num}, x, vals) = (re = numeric(real(z), x, vals); im_ = numeric(imag(z), x, vals); u -> re(u) + im * im_(u))

const assume = [a > 0, T > 0, B > 0]
const vals = Dict(a => 1.3, T => 1.5, B => 0.8, t0 => 0.25)

# `(f(t), L, n, check)`: `check = :forward` compares `fourier(f)` with quadrature of `f` on
# [-L, L]; `:inverse` compares `f` with quadrature of `inverse_fourier` of the result, for
# signals whose own tails decay too slowly. `L` is in units of the variable integrated.
pairs = [
    (rect(t / T), 3.0, 24_576, :forward),
    (rect(t - t0), 3.0, 24_576, :forward),
    (tri(t / T), 3.0, 24_576, :forward),
    (rect(-2t + 1), 3.0, 24_576, :forward),
    (exp(-a * t^2), 12.0, 24_576, :forward),
    (exp(-2 * (t - t0)^2), 12.0, 24_576, :forward),
    (exp(-a * t) * heaviside(t), 40.0, 163_840, :forward),
    (exp(a * t) * heaviside(-t), 40.0, 163_840, :forward),
    (exp(-a * (t - 1)) * heaviside(t - 1), 40.0, 163_840, :forward),
    (exp(-a * abs(t)), 40.0, 163_840, :forward),
    (t^3 * exp(-a * t) * heaviside(t), 40.0, 163_840, :forward),
    (sinc(B * t), nothing, 400_000, :inverse),
    (sinc(B * t)^2, nothing, 400_000, :inverse),
    (1 / (a^2 + t^2), 40.0, 163_840, :inverse),
    (3 / (1 + (t - t0)^2), 40.0, 163_840, :inverse),
]

@testset "pairs agree with quadrature of the definition" begin
    for (ex, L, n, check) in pairs, convention in (:angular, :ordinary, :unitary)
        F = fourier(ex, t => w; convention, assume)
        @test !Symbolics.hasnode(Symbolics.is_fourier_term, unwrap(real(F)))
        @test !Symbolics.hasnode(Symbolics.is_fourier_term, unwrap(imag(F)))
        f, Fn = numeric(ex, t, vals), numeric(F, w, vals)
        if check === :forward
            for k in (-1.7, 0.0, 0.45, 2.3)
                @test Fn(k) ≈ transform_num(true, convention, f, k, L, n) atol = 1.0e-6
            end
        else
            # the band edge of sinc(Bt) is |w| = πB, or |ν| = B/2 in ordinary frequency
            Lw = something(L, convention === :ordinary ? 1.0 * 0.8 : 2π * 0.8)
            for k in (-1.7, 0.0, 0.45, 2.3)
                @test f(k) ≈ transform_num(false, convention, Fn, k, Lw, n) atol = 1.0e-5
            end
        end
    end
end

@testset "inverse transforms use the same table" begin
    G = fourier(exp(-a * t^2), t => w; assume)
    g = inverse_fourier(real(G), w => t; assume)
    @test !Symbolics.hasnode(Symbolics.is_fourier_term, unwrap(real(g)))
    gn = numeric(g, t, vals)
    for k in (-1.0, 0.0, 0.7)
        @test gn(k) ≈ exp(-1.3 * k^2) atol = 1.0e-12
    end
end

@testset "an unproven or false condition stays unevaluated" begin
    unevaluated(ex, assume = []) = isequal(fourier(ex, t => w; assume), FourierTransform(t => w)(ex))
    @test unevaluated(rect(t / T))                       # T > 0 not given
    @test unevaluated(sinc(B * t), [a > 0])
    @test unevaluated(exp(-a * t) * heaviside(t))
    @test unevaluated(exp(-a * t^2), [T > 0])
    @test unevaluated(1 / (a^2 + t^2))                   # a may be 0
    @test unevaluated(exp(a * t) * heaviside(t), assume) # -a > 0 is false
    @test unevaluated(exp(-a * t) * heaviside(-t), assume)
    @test unevaluated(exp(2t^2))
    @test unevaluated(exp(t * abs(t)))
    @test unevaluated(exp(-t^2) * heaviside(t))          # not a table entry
    @test unevaluated(exp(-t^2 * t))
    @test unevaluated(t^2.5 * exp(-t) * heaviside(t))
    @test unevaluated(exp(-t) * heaviside(2t))           # only heaviside(±t + d)
    @test unevaluated(1 / (-1 + t^2))
    @test unevaluated(exp(-t * a * t^2), assume)
    @test_throws ArgumentError fourier(rect(t / T), t => w; assume = [T >= 0])
    @test_throws ArgumentError fourier(rect(t / T), t => w; assume = [T > -1])
end

@testset "a negative scale proven by `assume` reverses the pair" begin
    F = numeric(fourier(sinc(-B * t), t => w; assume), w, vals)
    G = numeric(fourier(sinc(B * t), t => w; assume), w, vals)
    @test all(k -> F(k) ≈ G(k), (-2.0, 0.3, 1.9))
end

@testset "a symbolic function takes a symbolic scale with a proven sign" begin
    @syms f(t)
    term(ex, k = w) = FourierTransform(t => k)(ex)
    @test isequal(fourier(f(a * t), t => w), term(f(a * t)))
    @test isequal(fourier(f(a * t), t => w; assume), term(f(t), w / a) / a)
    # its shift still needs an exact phase, unlike a table pair's
    @test isequal(fourier(f(a * t + 1), t => 1; assume), term(f(a * t + 1), 1))
end

@testset "constants are exact" begin
    # integer coefficients that would wrap in Int arithmetic
    m = big(typemax(Int))
    F = fourier(exp(-typemax(Int) * t^2), t => w)
    Fn = numeric(F, w, Dict())
    @test Fn(1.0) ≈ sqrt(π / Float64(m)) * exp(-1 / (4 * Float64(m)))
    # a constant times a table's n! must not wrap either
    F = fourier(4 * t^20 * exp(-t) * heaviside(t), t => w)
    @test numeric(F, w, Dict())(0.0) ≈ 4 * factorial(big(20))
    @test isequal(fourier(rect(t), t => w), Complex{Num}(sinc(w / (2 * Num(π)))))
    @test isequal(fourier(rect(t), t => w; convention = :ordinary), Complex{Num}(sinc(w)))
end

@testset "evaluation is accurate for integer, float and large frequencies" begin
    # BigFloat references at a = 1, compared componentwise with Float64 evaluation: each part
    # to 1e-12 relative, or below floatmin. At |w| = a, part of a result is an exact zero of
    # cos(mπ/4), which is met only to rounding of the magnitude.
    ws = (Int64(1), Int64(-7), Int64(1000), Int64(3_037_000_500), 0.25, -2.5, 1.0e6, 1.0e160, -1.0e160)
    close(x, y, r, v) = abs(x - y) <= 1.0e-12 * abs(y) + floatmin(Float64) + (abs(v) == 1 ? 1.0e-14 * abs(r) : 0)
    cases = Any[(n, t^n * exp(-t) * heaviside(t), v -> factorial(big(n)) / (1 + im * big(v))^(n + 1)) for n in (1, 5, 19, 30)]
    push!(cases, (0, exp(-t) * heaviside(t), v -> 1 / (1 + im * big(v))))
    push!(cases, (0, exp(-abs(t)), v -> 2 / (1 + big(v)^2)))
    push!(cases, (0, exp(-t^2), v -> sqrt(big(π)) * exp(-big(v)^2 / 4)))
    for (n, ex, ref) in cases
        F = numeric(fourier(ex, t => w), w, Dict())
        for v in ws
            z, r = F(v), ref(v)
            @test close(real(z), real(r), r, v) && close(imag(z), imag(r), r, v)
        end
    end
end
