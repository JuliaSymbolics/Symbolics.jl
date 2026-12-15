using Symbolics
using Symbolics: heaviside, rect, tri, unwrap
using Test

@variables t s a T t0

has_transform(ex) = Symbolics.SymbolicUtils.query(Symbolics.is_transform_term, unwrap(ex))

# Simpson's rule between consecutive breakpoints, taking one-sided limits at the ends of each
# piece so that jumps and kinks do not degrade it.
function piecewise_simpson(g, breaks; n = 20_000)
    return sum(zip(breaks[1:(end - 1)], breaks[2:end])) do (lo, hi)
        h = (hi - lo) / n
        at(i) = g(i == 0 ? lo + 1.0e-12 : i == n ? hi - 1.0e-12 : lo + i * h)
        h / 3 * sum((i == 0 || i == n ? 1 : isodd(i) ? 4 : 2) * at(i) for i in 0:n)
    end
end

numeric(ex, x, vals) = build_function(substitute(ex, vals), x; expression = Val{false})

const vals = Dict(a => 1.3, T => 1.5, t0 => 0.25)

function check_pair(ex, breaks, assume, twosided; vals = vals)
    F = laplace(ex, t => s; twosided, assume)
    @test !has_transform(F)
    f, Fn = numeric(ex, t, vals), numeric(F, s, vals)
    for p in (-0.9, 0.0, 0.7)
        @test Fn(p) ≈ piecewise_simpson(u -> f(u) * exp(-p * u), breaks) rtol = 1.0e-8
    end
end

@testset "two-sided pairs agree with quadrature of the definition" begin
    for (ex, breaks) in [
            (rect(t / T), [-0.75, 0.75]),
            (rect(t - t0), [-0.25, 0.75]),
            (rect(-2t + 1), [0.0, 1.0]),
            (tri(t / T), [-1.5, 0.0, 1.5]),
            (exp(-a * t^2), [-12.0, 0.0, 12.0]),
            (exp(-2 * (t - t0)^2), [-12.0, 0.0, 12.0]),
            (exp(-a * abs(t)), [-80.0, 0.0, 80.0]),
            (exp(-a * abs(t - t0)), [-80.0, 0.25, 80.0]),
            (exp(-a * t) * heaviside(t), [0.0, 80.0]),
            (exp(a * t) * heaviside(-t), [-80.0, 0.0]),
            (exp(-a * (t - 1)) * heaviside(t - 1), [1.0, 80.0]),
            (t^3 * exp(-a * t) * heaviside(t), [0.0, 100.0]),
            (3 * exp(-t) * rect(t), [-0.5, 0.5]),
        ]
        check_pair(ex, breaks, [a > 0, T > 0], true)
    end
    check_pair(exp(-abs(T * t)), [-80.0, 0.0, 80.0], [-T > 0], true; vals = Dict(T => -1.5))
end

@testset "one-sided causal pairs agree with quadrature of the definition" begin
    for ex in [
            exp(-a * t) * heaviside(t), t * exp(-a * t) * heaviside(t), t^3 * exp(-a * t) * heaviside(t),
            exp(1 - a * t) * heaviside(t), exp(-a * abs(t)), exp(-abs(2t)),
        ]
        check_pair(ex, [0.0, 100.0], [a > 0], false)
    end
    # no condition on `a`: the region s > -a exists for every real `a`
    check_pair(exp(-a * abs(t)), [0.0, 100.0], [], false)
    check_pair(exp(-a * t) * heaviside(t), [0.0, 100.0], [], false)
end

@testset "constants at s = 0 and large n" begin
    for (ex, F0) in [(rect(t), 1.0), (tri(t), 1.0), (rect(t / 3), 3.0)]
        @test Symbolics.value(laplace(ex, t => 0; twosided = true)) ≈ F0
        @test numeric(laplace(ex, t => s; twosided = true), s, Dict())(0.0) ≈ F0
    end
    F = laplace(t^25 * exp(-t) * heaviside(t), t => s)
    @test !has_transform(F)
    @test numeric(F, s, Dict())(2.0) ≈ factorial(big(25)) / big(3.0)^26 rtol = 1.0e-12
    # an integer evaluation point must not wrap around in the denominator
    G = numeric(laplace(t * exp(-t) * heaviside(t), t => s), s, Dict())
    big_s = isqrt(typemax(Int)) + 1
    @test G(big_s) ≈ inv(big_s + 1.0)^2
end

@testset "outside the region of convergence stays unevaluated" begin
    for (ex, points) in [
            (exp(-abs(t)), [-2, -1, 1, 2.0]),
            (exp(-t) * heaviside(t), [-1, -2.5]),
            (exp(t) * heaviside(-t), [1, 2]),
        ], p in points
        @test has_transform(laplace(ex, t => p; twosided = true))
    end
    @test has_transform(laplace(exp(-t) * heaviside(t), t => -2))
    @test has_transform(laplace(exp(-abs(t)), t => -1))
    @test !has_transform(laplace(exp(-abs(t)), t => 1 // 2; twosided = true))
    @test !has_transform(laplace(exp(-t^2), t => -5; twosided = true))
end

@testset "no pair, or an unproven condition, stays unevaluated" begin
    two_sided = [
        exp(-a * t^2), exp(t^2), exp(-a * abs(t)), exp(abs(t)), rect(t / T), tri(t / T),
        # transforms of these converge nowhere off the imaginary axis
        sinc(t), sinc(t)^2, 1 / (1 + t^2),
        # distributional on the imaginary axis
        heaviside(t),
    ]
    for ex in two_sided
        @test has_transform(laplace(ex, t => s; twosided = true))
    end
    # over the half line these are not the two-sided transforms
    for ex in [rect(t), tri(t), exp(-t^2), rect(t - 1), sinc(t), 1 / (1 + t^2), exp(t) * heaviside(-t)]
        @test has_transform(laplace(ex, t => s))
    end
    # e^{710} apart from e^{710s} would give Inf for a representable value
    @test has_transform(laplace(exp(-t) * heaviside(t + 710), t => s; twosided = true))
    @test !has_transform(laplace(exp(-a * (t - t0)) * heaviside(t - t0), t => s; twosided = true))
    # |T t| = -T t for T < 0, which the one-sided rule does not scale
    @test has_transform(laplace(exp(-abs(T * t)), t => s; assume = [-T > 0]))
    @test has_transform(laplace(exp(-abs(T * t)), t => s))
    @test_throws ArgumentError laplace(exp(-a * abs(t)), t => s; twosided = true, assume = [a < 0])
    @test has_transform(expand_transforms(LaplaceTransform(t => s; twosided = true)(exp(-a * abs(t)))))
    @test !has_transform(expand_transforms(LaplaceTransform(t => s; twosided = true)(exp(-a * abs(t))); assume = [a > 0]))
end

@testset "Fourier is the two-sided transform at s = iω" begin
    @variables ω
    for ex in [rect(t), tri(t / 2), exp(-t^2), exp(-2abs(t)), t^2 * exp(-t) * heaviside(t), exp(t) * heaviside(-t)]
        L = numeric(laplace(ex, t => s; twosided = true), s, Dict())
        F = fourier(ex, t => ω)
        re, im_ = numeric(real(F), ω, Dict()), numeric(imag(F), ω, Dict())
        for w in (-1.7, 0.45, 2.3)
            @test re(w) + im * im_(w) ≈ L(im * w)
        end
    end
end
