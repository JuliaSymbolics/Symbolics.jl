using Symbolics
using Symbolics: Convolution, unwrap, rect, tri, heaviside, dirac
using Random
using Test

@variables t a x
@syms f(t)
C = Convolution(t)

evaluate(ex, v) = build_function(ex, t; expression = Val{false})(v)
# the Float64 points include each jump and kink of the primitives
const POINTS = [-3.7, -1.0, -0.75, -0.5, -0.25, 0.0, 0.25, 0.5, 1.0, 1.25, 2.0, 1.0e-12, -1.0e-9]

@testset "recognisers" begin
    cases = [
        (sin(π * t) / (π * t), sinc(t)),
        (3sin(π * t) / (π * t) + 1, 1 + 3sinc(t)),
        (sin(π * t) / t, π * sinc(t)),
        (sin(2t) / t, 2sinc(2t / Num(π))),
        (sin(2t + 2) / (t + 1), 2sinc((2t + 2) / Num(π))),
        (sin(π * (t - 1)) / (2 * (π * (t - 1))), sinc(t - 1) * 1 // 2),
        ((1 + sign(t)) / 2, heaviside(t)),
        (1 // 2 + sign(t) / 2, heaviside(t)),
        ((1.0 + sign(t)) / 2, heaviside(t)),
        ((1 - sign(t - 1 // 2)) / 2, heaviside(1 // 2 - t)),
        (3 + (1 + sign(2t)) / 2, 3 + heaviside(2t)),
        (max(1 - abs(t), 0), tri(t)),
        (max(0, 1 - abs(2t)), tri(2t)),
        (ifelse(abs(t) < 1, 1 - abs(t), 0), tri(t)),
        (ifelse(abs(t / 2) <= 1, 1 - abs(t / 2), 0), tri(t / 2)),
    ]
    for (ex, expected) in cases
        simplified = fourier_simplify(ex, t)
        @test isequal(simplified, expected)
        for v in POINTS
            original = evaluate(ex, v)
            # sin(x)/x has a removable singularity, which `sinc` fills with its limit
            if isnan(original)
                @test isfinite(evaluate(simplified, v))
            else
                @test evaluate(simplified, v) ≈ original atol = 1.0e-14
            end
        end
    end
    @test evaluate(fourier_simplify((1 + sign(t)) / 2, t), 0.0) == 0.5
    @test isnan(evaluate(sin(π * t) / (π * t), 0.0)) && evaluate(fourier_simplify(sin(π * t) / (π * t), t), 0.0) == 1
    @test evaluate(fourier_simplify(sin(2t + 2) / (t + 1), t), -1.0) == 2
end

@testset "symbolic scales need a proven sign" begin
    @test isequal(fourier_simplify(sin(a * t) / t, t), sin(a * t) / t)
    @test isequal(fourier_simplify(sin(a * t) / (a * t), t), sin(a * t) / (a * t))
    for (fact, s) in ((a > 0, 1), (-a > 0, -1))
        simplified = fourier_simplify(sin(a * t) / t, t; assume = [fact])
        @test isequal(simplified, a * sinc(a * t / Num(π)))
        g = build_function(simplified, t, a; expression = Val{false})
        for v in POINTS, av in (0.5s, 3.0s)
            @test iszero(v) ? g(v, av) == av : g(v, av) ≈ sin(av * v) / v
        end
    end
end

@testset "forms that differ somewhere are left alone" begin
    for ex in (
            ifelse(t > 0, 1, 0), ifelse(abs(t) < 1 // 2, 1, 0), ifelse(abs(t) < 1, 1 - abs(t), 1),
            ifelse(abs(t) < 2, 1 - abs(t), 0), (2 + sign(t)) / 2, (1 + sign(t)) / 3, 1 // 2 + sign(t) / 2 + t,
            max(1 - abs(t), 1), max(2 - abs(t), 0), sin(t^2) / t^2, sin(2t) / (t + 1), sin(π * t) * f(t) / t,
            (1 + sign(x)) / 2, sin(x) / x, sin(1.0e300 * t) / (1.0e-300 * t), sin(0 * t) / t,
            Differential(t)((1 + sign(t)) / 2), FourierTransform(t => x)(max(1 - abs(t), 0)),
            C(rect(t), sin(t)), f(t), t, Num(2),
        )
        @test fourier_simplify(ex, t) === ex
    end
    @test fourier_simplify(1, t) === 1
end

@testset "cancelling terms and large coefficients" begin
    @test isequal(fourier_simplify(max(1 - abs(t), 0) - tri(t), t), Num(0))
    # the coefficient of sinc is exact, or the quotient is left alone
    m = typemax(Int)
    @test isequal(fourier_simplify(m * sin(2t) / t, t), 2big(m) * sinc(2t / Num(π)))
    ex = 1.0e200 * sin(1.0e200 * t) / t
    @test fourier_simplify(ex, t) === ex
end

@testset "convolution terms" begin
    @test isequal(fourier_simplify(C((1 + sign(t)) / 2, heaviside(t)), t), t * heaviside(t))
    @test isequal(fourier_simplify(C(rect(t), rect(t)) + C(dirac(t - 1), f(t)), t), tri(t) + f(t - 1))
    @test isequal(fourier_simplify(2C(exp(-t^2), exp(-t^2)), t), expand_transforms(2C(exp(-t^2), exp(-t^2))))
    # a convolution that does not close keeps its simplified operands
    @test isequal(fourier_simplify(C(max(1 - abs(t), 0), sin(t)), t), C(tri(t), sin(t)))
end

@testset "containers" begin
    @test isequal(fourier_simplify([(1 + sign(t)) / 2, max(1 - abs(t), 0)], t), [heaviside(t), tri(t)])
    z = fourier_simplify(Complex{Num}((1 + sign(t)) / 2, sin(π * t) / (π * t)), t)
    @test isequal(real(z), heaviside(t)) && isequal(imag(z), sinc(t))
end

@testset "idempotent and value-preserving on random expressions" begin
    rng = Xoshiro(20261128)
    leaves = [
        t, t - 1, 2t, Num(3), a, (1 + sign(t)) / 2, (1 - sign(t - 1)) / 2, max(1 - abs(t), 0),
        ifelse(abs(t) < 1, 1 - abs(t), 0), sin(π * t) / (π * t), sin(3t) / t, ifelse(t > 0, 1, 0),
        sin(t^2) / t^2, heaviside(t), sinc(t),
    ]
    grow(d) = d == 0 || rand(rng) < 0.3 ? rand(rng, leaves) :
        rand(rng, (+, *, -, (p, q) -> p / (2 + q^2), (p, q) -> sin(p) + q))(grow(d - 1), grow(d - 1))
    changed = 0
    for _ in 1:50
        ex = grow(4)
        once = fourier_simplify(ex, t)
        changed += !isequal(once, ex)
        @test isequal(fourier_simplify(once, t), once)
        g, h = (build_function(e, t, a; expression = Val{false}) for e in (ex, once))
        for v in POINTS
            original = g(v, 0.7)
            isnan(original) || @test h(v, 0.7) ≈ original atol = 1.0e-12 rtol = 1.0e-12
        end
    end
    @test changed >= 10
end
