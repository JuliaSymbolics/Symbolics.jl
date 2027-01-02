using Symbolics
using Symbolics: value
using LinearAlgebra
using Random
using Test

iszero_expr(x) = isequal(value(simplify_fractions(x)), 0)
reference(A, B, C, D, ω) = C * ((im * ω * I - A) \ B) + D
# numerator and denominator are evaluated apart, because folding the division would round
function exact_value(x, vals...)
    ux = Symbolics.unwrap(x)
    parts = Symbolics.SymbolicUtils.isdiv(ux) ? Symbolics.arguments(ux) : (ux, 1)
    num, den = map(p -> value(substitute(p, Dict(vals...); fold = Val(true))), parts)
    return num // den
end

@variables s R L C T m c k

# `(A, B, C, D)` in the form `ModelingToolkit.linearize_symbolic` returns them
@testset "first-order lag" begin
    G = transfer_function(fill(-1 / T, 1, 1), fill(1 / T, 1, 1), fill(Num(1), 1, 1), fill(Num(0), 1, 1), s)
    @test G isa Matrix{Num}
    @test size(G) == (1, 1)
    @test isequal(G[1], 1 / (1 + T * s))
end

@testset "series RLC" begin
    # states: capacitor voltage and inductor current
    A = [0 1 / C; -1 / L -R / L]
    B = reshape([0, 1 / L], 2, 1)
    G = transfer_function(A, B, Num[1 0], fill(Num(0), 1, 1), s)
    @test isequal(G[1], 1 / expand(L * C * s^2 + R * C * s + 1))
    # both states as outputs: the current is `C s` times the voltage
    G = transfer_function(A, B, Num[1 0; 0 1], zeros(Num, 2, 1), s)
    @test iszero_expr(G[2] - C * s * G[1])
end

@testset "mass-spring-damper" begin
    G = transfer_function([0 1; -k / m -c / m], [0, 1 / m], [1, 0], 0, s)
    @test isequal(G[1], 1 / expand(m * s^2 + c * s + k))
end

@testset "direct feedthrough" begin
    # RC high-pass
    τ = R * C
    G = transfer_function(fill(-1 / τ, 1, 1), [1 / τ], [-1], 1, s)
    @test iszero_expr(G[1] - τ * s / (τ * s + 1))
    # symbolic `D` with a denominator
    G = transfer_function(fill(-1 / T, 1, 1), [1 / T], [1], 1 / R, s)
    @test iszero_expr(G[1] - (R + T * s + 1) / (R * (T * s + 1)))
end

# `B = B1 + s*B2` and `D = D1 + s*D2` carry the input derivative
@testset "pure differentiator" begin
    G = transfer_function(zeros(0, 0), zeros(0, 1), zeros(1, 0), s, s)
    @test isequal(G[1], s)
    ωs = [0.0, 0.5, 10.0]
    @test frequency_response(G, s, ωs)[:] == im .* ωs
    # a state which neither the input nor the output sees only cancels with `simplify`
    A, B, C = fill(-1, 1, 1), [0], [0]
    G = transfer_function(A, B, C, s, s)
    @test iszero_expr(G[1] - s)
    @test frequency_response(G, s, ωs)[:] ≈ im .* ωs
    G = transfer_function(A, B, C, s, s; simplify = true)
    @test isequal(G[1], s)
    # `x' = -x + u'`, `y = x`
    G = transfer_function(A, [s], [1], 0, s)
    @test isequal(G[1], s / (1 + s))
    @test frequency_response(G, s, ωs)[:] ≈ im .* ωs ./ (1 .+ im .* ωs)
end

@testset "input derivative in `B` and `D`" begin
    @variables b d e
    A = [0 1; -k -c]
    B = [0, 1] + s * [b, d]
    G = transfer_function(A, B, [1, 0], e * s, s)
    Δ = s^2 + c * s + k
    hand = (b * s * (s + c) + d * s + 1 + e * s * Δ) / Δ
    @test iszero_expr(G[1] - hand)
    Gs = transfer_function(A, B, [1, 0], e * s, s; simplify = true)
    @test iszero_expr(Gs[1] - hand)

    vals = Dict(k => 2.0, c => 3.0, b => 0.5, d => 0.25, e => 0.125)
    Anum, B1, B2 = [0.0 1.0; -2.0 -3.0], [0.0, 1.0], [0.5, 0.25]
    ωs = [0.0, 0.5, 1.0, 10.0]
    for H in (G, Gs)
        response = frequency_response(substitute(H, vals), s, ωs)
        for (i, ω) in enumerate(ωs)
            hand_ω = reference(Anum, B1 + im * ω * B2, [1.0 0.0], [0.0], ω)
            @test response[1, 1, i] ≈ only(hand_ω) + im * ω * 0.125
        end
    end
end

# the formula is applied as written
@testset "`s` in `A` and `C`" begin
    G = transfer_function(fill(-exp(-s), 1, 1), [1], [s], 0, s)
    @test iszero_expr(G[1] - s / (s + exp(-s)))
    @test_throws ArgumentError transfer_function(fill(s, 1, 1), [1], [1], 0, s)
    @test_throws ArgumentError transfer_function([s 0; 0 -1], [1, 1], [1, 1], 0, s)
end

@testset "denominators are shared across a row" begin
    G = transfer_function([-1 / (R * C) 1 / C; 0 -1 / T], [0, 1 / T], [1, 0], 0, s)
    @test iszero_expr(G[1] - R / ((R * C * s + 1) * (T * s + 1)))
    num, den = Symbolics.arguments(Symbolics.unwrap(G[1]))
    @test Symbolics.degree(Num(den), C) == 1
end

@testset "sums of fractions in an entry" begin
    A = fill(-1 / (R * C) - 1 / (L * C), 1, 1)
    G = transfer_function(A, [1], [1], 0, s)
    @test iszero_expr(G[1] - 1 / (s + 1 / (R * C) + 1 / (L * C)))
end

@testset "cancellation" begin
    A = [-R 0; 0 -L]
    G = transfer_function(A, [1, 0], [1, 0], 0, s)
    @test iszero_expr(G[1] - 1 / (s + R))
    G = transfer_function(A, [1, 0], [1, 0], 0, s; simplify = true)
    @test isequal(G[1], simplify_fractions(1 / (s + R)))
    # decoupled input-output pairs are exactly zero
    G = transfer_function(A, [1 0; 0 1], [1 0; 0 1], zeros(2, 2), s)
    @test isequal(value(G[1, 2]), 0)
    @test isequal(value(G[2, 1]), 0)
end

@testset "symbolic array" begin
    @variables a[1:2, 1:2]
    G = transfer_function(a, [1, 0], [1, 0], 0, s)
    hand = (s - a[2, 2]) / ((s - a[1, 1]) * (s - a[2, 2]) - a[1, 2] * a[2, 1])
    @test iszero_expr(G[1] - hand)
    @test_throws ArgumentError frequency_response(G, s, [1.0])
end

@testset "6x6 sparse symbolic" begin
    @variables p[1:16]
    A = zeros(Num, 6, 6)
    for i in 1:6
        A[i, i] = -p[i]
        i < 6 || continue
        A[i, i + 1] = p[6 + i]
        A[i + 1, i] = -p[11 + i]
    end
    B = [1; zeros(Int, 5)]
    G = transfer_function(A, B, reverse(B), 0, s)
    vals = Dict(p[i] => 0.3 + i / 7 for i in 1:16)
    Anum = Float64.(value.(substitute.(A, Ref(vals); fold = Val(true))))
    ωs = [0.1, 1.0, 3.0]
    H = frequency_response(substitute.(G, Ref(vals)), s, ωs)
    for (i, ω) in enumerate(ωs)
        @test H[1, 1, i] ≈ reference(Anum, B, reverse(B)', 0, ω)
    end
end

@testset "random numeric systems" begin
    rng = MersenneTwister(1)
    ωs = range(0.0, 10.0, length = 7)
    for (nx, nu, ny) in ((1, 1, 1), (2, 3, 1), (3, 1, 2), (4, 2, 2), (6, 2, 3))
        A, B = randn(rng, nx, nx), randn(rng, nx, nu)
        C, D = randn(rng, ny, nx), randn(rng, ny, nu)
        H = frequency_response(transfer_function(A, B, C, D, s), s, ωs)
        @test H isa Array{ComplexF64, 3}
        @test size(H) == (ny, nu, length(ωs))
        for (i, ω) in enumerate(ωs)
            @test H[:, :, i] ≈ reference(A, B, C, D, ω) rtol = 1.0e-8
        end
    end
end

@testset "integer grid and complex-valued functions" begin
    G = transfer_function(fill(-1, 1, 1), [1], [1], 0, s)
    @test frequency_response(G, s, 0:2) ≈ reshape(1 ./ (im .* (0:2) .+ 1), 1, 1, 3)
    # a delay is not a state-space system, but the matrix can be evaluated
    H = frequency_response(reshape([exp(-s) * sqrt(s)], 1, 1), s, [2.0])
    @test H[1] ≈ exp(-2im) * sqrt(2im)
end

@testset "feedthrough denominators of other inputs are not poles" begin
    G = transfer_function(zeros(0, 0), zeros(0, 2), zeros(1, 0), [1 / (s^2 + 1) s + 2], s)
    @test frequency_response(G, s, [1])[1, 2, 1] == 2 + 1im
end

@testset "input denominators of other inputs are not poles" begin
    B = [1 / (s^2 + 1) 1]
    G = transfer_function([0;;], B, [1], [0 0], s)
    @test frequency_response(G, s, [1])[1, 2, 1] ≈ 1 / im
    G = transfer_function([0 1; -2 -3], [1 / (s^2 + 1) 1; 0 1], [1 2; 0 1], zeros(2, 2), s)
    H = frequency_response(G, s, [1])
    @test H[:, 2, 1] ≈ reference([0 1; -2 -3], [1, 1], [1 2; 0 1], [0, 0], 1)
end

@testset "many inputs with their own parameters" begin
    @variables q[1:18]
    B = reshape([1 / (s + q[j]) for j in 1:18], 1, 18)
    build(n) = transfer_function([0;;], B[:, 1:n], [1], zeros(1, n), s)
    build(2)
    # linear in the number of inputs; with all of `B` in one determinant it is exponential
    @test @allocated(build(18)) < 10 * @allocated(build(4))
    G = build(18)
    @test iszero_expr(G[1, 1] - 1 / (s * (s + q[1])))
    @test iszero_expr(G[1, 18] - 1 / (s * (s + q[18])))
end

@testset "symbolic arrays and other axes" begin
    @variables a[1:2, 1:2] b[1:2] c[1:2] d[1:1, 1:1] o[0:1]
    A, C = [0 1; -2 -3], [1, 0]
    same(args...) = isequal(
        transfer_function(args..., s), transfer_function(map(x -> x isa Number ? x : collect(x), args)..., s)
    )
    for B in (b, o, a, a[:, 1:2], c')
        size(B, 1) == 2 || continue
        @test same(A, B, C, zeros(Int, 1, size(B, 2)))
    end
    @test same(a, [0, 1], C, 0)
    @test same(A, [0, 1], b, 0)
    @test same(A, [0, 1], a, zeros(Int, 2, 1))
    @test same(A, [0, 1], c', 0)
    @test same(A, [0, 1], C, d)

    G = transfer_function(A, b, C, 0, s)
    at = Dict(b[1] => 1, b[2] => 2)
    @test frequency_response(substitute(G, at), s, [1])[:] ≈ reference(A, [1, 2], [1 0], [0], 1)
    G = transfer_function(A, a[:, 1:2], C, [0 0], s)
    at = Dict(a[1, 1] => 1, a[2, 1] => 2, a[1, 2] => 3, a[2, 2] => 4)
    @test frequency_response(substitute(G, at), s, [1])[:] ≈ reference(A, [1 3; 2 4], [1 0], [0 0], 1)[:]

    two, one_ = Base.IdentityUnitRange(2:3), Base.IdentityUnitRange(2:2)
    B = view([NaN 1.0 3.0; NaN 2.0 4.0], :, two)
    @test same(A, B, C, [0 0])
    @test same(A, view([NaN, 1, 2], two), C, 0)
    @test same(A, view([NaN NaN; NaN 1; NaN 2], two, one_), C, 0)
    @test same(view([NaN NaN NaN; NaN 0 1; NaN -2 -3], two, two), [0, 1], C, 0)
    @test same(A, [0, 1], view([NaN, 1, 0], two), 0)
    @test same(A, [0, 1], view([NaN NaN NaN; NaN 1 0], one_, two), 0)
    @test same(A, [0, 1], C, view([NaN NaN; NaN 1], one_, one_))
    G = transfer_function(A, [0, 1], C, 0, s)
    @test frequency_response(G, s, view([NaN, 1.0, 2.0], two)) == frequency_response(G, s, [1.0, 2.0])
end

@testset "degree bound of sums" begin
    g = 1 + s^600 / (2 + s^600)
    @test frequency_response(fill(g, 1, 1), s, [1.0])[1] == 4 / 3
    g = 1 + s^1001 / (2 + s^600)
    @test_throws ArgumentError frequency_response(fill(g, 1, 1), s, [1.0])
    # a shared subexpression is visited once: this has `2^40` paths from the root
    g = foldl((h, _) -> (h + 1) / (h + 2), 1:40; init = s)
    @test Symbolics._degrees(Symbolics.unwrap(g), Symbolics.unwrap(s)) == (big(2)^39, big(2)^39)
    @test_throws ArgumentError frequency_response(fill(g, 1, 1), s, [1.0])
end

@testset "exact evaluation does not depend on the precision of `BigFloat`" begin
    third = fill(Num(1 // 3), 1, 1)
    w = setprecision(() -> 1 + big(2.0)^-260, BigFloat, 512)
    k = setprecision(() -> big(1) / 3, BigFloat, 512)
    G = setprecision(() -> transfer_function(zeros(0, 0), zeros(0, 1), zeros(1, 0), k, s), BigFloat, 32)
    @test Symbolics.value(G[1]) == setprecision(() -> Rational{BigInt}(k), BigFloat, 512)
    for x in (big"-0.1", big"3e100", big"-7e-100", big"0.0")
        @test Symbolics._rational(x) == Rational{BigInt}(x)
    end
    for p in (32, 256, 512)
        setprecision(BigFloat, p) do
            for exact in (true, false)
                @test frequency_response(third, s, [1.0]; exact)[1] == 1 / 3
            end
            @test frequency_response(fill(1 + s^2, 1, 1), s, [w])[1] == -(2.0^-259)
        end
    end
    # ties go to even, also between subnormals
    for (q, x) in (
            (1 + big(1) // big(2)^53, 1.0), (1 + big(3) // big(2)^53, 1 + 2 * eps()),
            (big(1) // big(2)^1075, 0.0), (big(3) // big(2)^1075, 2 * nextfloat(0.0)),
            (-big(2) // 3, -2 / 3), (big(2)^1024 // 1, Inf),
        )
        @test Symbolics._float64(q) === x
    end
    for _ in 1:1000
        q = rand(Int) // big(rand(1:typemax(Int)))
        @test Symbolics._float64(q) === setprecision(() -> Float64(BigFloat(q)), BigFloat, 4096)
    end
end

@testset "no states" begin
    D = Num[1 R; 0 L]
    G = transfer_function(zeros(0, 0), zeros(0, 2), zeros(2, 0), D, s)
    @test isequal(G, D)
    H = frequency_response(transfer_function(zeros(0, 0), zeros(0, 1), zeros(1, 0), 2, s), s, [0.0, 1.0])
    @test H == fill(2.0 + 0.0im, 1, 1, 2)
end

@testset "poles on the grid" begin
    integrator = transfer_function(zeros(1, 1), [1], [1], 0, s)
    H = frequency_response(integrator, s, [0.0, 1.0])
    @test !isfinite(H[1])
    @test H[2] ≈ -im
    oscillator = transfer_function([0 1; -1 0], [0, 1], [1, 0], 0, s)
    H = frequency_response(oscillator, s, [1.0, 2.0])
    @test !isfinite(H[1])
    @test H[2] ≈ -1 / 3
end

@testset "damped cascade" begin
    # `(s^2 + δs + 1)^2` expanded has the coefficient `2 + δ^2`, which rounds to `2.0`
    δ = 1.0e-8
    A = [0 1 0 0; -1 -δ 0 0; 0 0 0 1; 1 0 -1 -δ]
    for simplify in (false, true)
        G = transfer_function(A, [0, 1, 0, 0], [0 0 1 0], 0, s; simplify)
        @test frequency_response(G, s, [1.0])[1] ≈ 1 / (im * δ)^2 rtol = 4 * eps()
    end
end

using Symbolics.SymbolicUtils: iscall, isdiv, ispow, arguments
@testset "`exact = false`" begin
    # far from resonances both evaluations agree, also with `BigInt` and rational coefficients
    rng = MersenneTwister(2)
    A, B, C, D = randn(rng, 4, 4), randn(rng, 4, 2), randn(rng, 3, 4), randn(rng, 3, 2)
    ωs = range(0.0, 10.0, length = 7)
    q = 10_000_000
    for G in (
            transfer_function(A, B, C, D, s),
            transfer_function(diagm([-q, -q, -q]), [1, 1, 1], [1, 0, 0], 0, s),
            transfer_function(fill(-1 // 3, 1, 1), [1], [1], 0, s),
        )
        H = frequency_response(G, s, ωs; exact = false)
        @test H ≈ frequency_response(G, s, ωs) rtol = 1.0e-10
    end
    # at the resonance of the damped cascade the `ComplexF64` evaluation loses every digit
    δ = 1.0e-8
    G = transfer_function([0 1 0 0; -1 -δ 0 0; 0 0 0 1; 1 0 -1 -δ], [0, 1, 0, 0], [0 0 1 0], 0, s)
    @test !(frequency_response(G, s, [1.0]; exact = false)[1] ≈ 1 / (im * δ)^2)
end

has_division(x) = iscall(x) &&
    (isdiv(x) || ispow(x) && value(arguments(x)[2]) < 0 || any(has_division, arguments(x)))

@testset "fractions nested in powers" begin
    @variables t
    # `a == s` for every `t != 0`, so `sI - A` is identically singular
    a = s + (1 + 1 / t)^2 - 1 - 2 / t - 1 / t^2
    for simplify in (false, true)
        @test_throws ArgumentError transfer_function(fill(a, 1, 1), [1], [1], 0, s; simplify)
        G = transfer_function(fill(-(1 + 1 / t)^2, 1, 1), [1], [1], 0, s; simplify)
        @test !any(has_division, Symbolics.arguments(Symbolics.unwrap(G[1])))
        @test exact_value(G[1], s => big(2), t => big(3)) == 1 // (2 + (1 + 1 // big(3))^2)
    end
end

@testset "constants of the result above `typemax(Int)`" begin
    G = transfer_function(fill(s - 4_000_000_000, 1, 1), [1 // 4_000_000_000], [1], 0, s)
    @test value(G[1]) == 1 // big(16_000_000_000_000_000_000)
    G = transfer_function(fill(s - 3, 1, 1), [1 // typemax(Int)], [1], 0, s)
    @test value(G[1]) == 1 // (3 * big(typemax(Int)))
    # `/` divides the coefficients of monomials in the arithmetic of their types
    m = typemax(Int64)
    G = transfer_function(fill(-2s, 1, 1), [1 // m], [1], 0, s)
    @test only(frequency_response(G, s, [1])) == ComplexF64(0, -1 // (3 * big(m)))
end

@testset "integer-valued rational exponents" begin
    @variables t
    a = s + (1 + 1 / t)^(2 // 1) - 1 - 2 / t - 1 / t^2
    @test_throws ArgumentError transfer_function(fill(a, 1, 1), [1], [1], 0, s)
    # `1 - 2^-60` rounds to `1.0`, so only the exact evaluation sees the difference
    g = s^(2 // 1) + (1 - 1 // Int64(2)^60)
    @test frequency_response(fill(g, 1, 1), s, [1.0])[1] == -(2.0^-60)
end

@testset "a non-rational entry does not change how rational entries are evaluated" begin
    ω, δ = 0.1, 1.0e-9
    q = Rational{BigInt}(ω)
    A = Num[0 1 0 0; -q^2 -δ 0 0; 0 0 0 1; 1 0 -q^2 -δ]
    G = transfer_function(A, [0, 1, 0, 0], [0 0 1 0], 0, s)
    resonance = -1 / (δ * ω)^2
    H = frequency_response([G[1] exp(-s)], s, [ω])
    @test H[1] ≈ resonance rtol = 4 * eps()
    @test H[2] ≈ exp(-im * ω)
    # results go back to the places of their entries
    M = [exp(-s) G[1]; G[1] exp(-2s)]
    H = frequency_response(M, s, [ω, ω])
    for k in 1:2
        @test H[:, :, k] ≈ [exp(-im * ω) resonance; resonance exp(-2im * ω)] rtol = 4 * eps()
    end
    # also if the axes of `G` do not start at 1
    inds = Base.IdentityUnitRange(2:3)
    padded = Matrix{Num}(undef, 3, 3)
    padded[2:3, 2:3] = M
    for exact in (true, false)
        offset = frequency_response(view(padded, inds, inds), s, [ω]; exact)
        @test offset == frequency_response(M, s, [ω]; exact)
    end
end

@testset "`exact = false` evaluates entries as written" begin
    @test frequency_response(fill(Num(Inf), 1, 1), s, [0.0]; exact = false)[1] === Inf + 0.0im
    power(n) = frequency_response(fill((1 + s)^n, 1, 1), s, [0.0]; exact = false)
    @test power(256)[1] == 1
    # expanding the power would allocate megabytes
    power(2)
    @test @allocated(power(256)) < 2 * @allocated(power(2))
end

@testset "`exact = false` leaves exponents as written" begin
    approximate(g, ω) = frequency_response(fill(g, 1, 1), s, [ω]; exact = false)[1]
    # `2^53 + 1` is not a `Float64`
    n = big(2)^53 + 1
    @test approximate(s^n, 1.0) == im
    # also next to coefficients which are converted
    @test approximate((1 // 2) * s^n + 1 // 2, 1.0) == 0.5 + 0.5im
    @test approximate(1 / (s^n + big(1)), 1.0) == 1 / (1 + im)
    # no `Int` holds this exponent
    @test approximate((1 + s)^1.0e30, 0.0) == 1
    @test approximate(s^(2 // 1), 3.0) ≈ -9
end

# `_integer_power` takes an integer, which must not become a float before evaluation
_integer_power(x, n::Integer) = x^n
@register_symbolic _integer_power(x, n::Integer)

@testset "other functions are evaluated as given" begin
    G = fill(_integer_power(s, big(2)) + 1 // 3, 1, 1)
    for exact in (true, false)
        @test frequency_response(G, s, [2.0]; exact)[1] ≈ -4 + 1 / 3
    end
end

_complex_only(x::ComplexF64) = exp(-x)
@register_symbolic _complex_only(x)

@testset "irrational and `BigFloat` frequencies" begin
    # an irrational frequency is rounded to `Float64` first
    @test only(frequency_response(fill(s, 1, 1), s, [π])) == ComplexF64(0, π)
    @test only(frequency_response(fill(s, 1, 1), s, [π]; exact = false)) == ComplexF64(0, π)
    # `BigFloat` frequencies and constants are exact with `exact = true` and rounded otherwise
    w = BigFloat(1) + BigFloat(2)^(-60)
    response(g, ω; exact) = only(frequency_response(fill(g, 1, 1), s, [ω]; exact))
    @test response(s^2 + 1, w; exact = true) == ComplexF64(1 - Rational{BigInt}(w)^2)
    @test response(s^2 + 1, w; exact = false) == 0
    @test response(s^2 + w, 1.0; exact = true) == 2.0^-60
    @test response(s^2 + w, 1.0; exact = false) == 0
    # other functions are called with a `ComplexF64`
    @test response(_complex_only(s), BigFloat(1); exact = true) == exp(-im)
end

@testset "degree limit of the exact evaluation" begin
    for g in (s^typemax(Int64), s^1.0e30, (1 + s)^1.0e30, ((1 + s)^200)^200)
        @test_throws "pass `exact = false`" frequency_response(fill(g, 1, 1), s, [0])
    end
    @test only(frequency_response(fill((1 + s)^1.0e30, 1, 1), s, [0]; exact = false)) == 1
    # many terms of low degree are within the limit
    @test only(frequency_response(fill(sum(k -> s^k, 1:200), 1, 1), s, [0])) == 0
end

@testset "infinite frequencies" begin
    G = fill(Num(3), 1, 1)
    @test_throws ArgumentError frequency_response(G, s, [Inf])
    @test frequency_response(G, s, [Inf]; exact = false)[1] == 3
    @test_throws ArgumentError frequency_response(fill(exp(-s), 1, 1), s, [Inf])
    @test_throws ArgumentError frequency_response(fill(exp(-s), 1, 1), s, [NaN])
end

@testset "free parameters" begin
    G = transfer_function(fill(-1 / T, 1, 1), [1 / T], [1], 0, s)
    @test_throws ArgumentError frequency_response(G, s, [1.0])
    H = frequency_response(substitute(G, Dict(T => 2)), s, [0.5])
    @test H[1] ≈ 1 / (1 + im)
end

# machine integers would wrap around in all of these
@testset "large integer and rational constants" begin
    p = Int32(100_000)
    big_p = big(p)
    for A in (diagm(fill(-p, 3)), diagm(fill(Num(-p), 3)))
        G = transfer_function(A, [1, 1, 1], [1, 0, 0], 0, s)
        @test frequency_response(G, s, [0.0])[1] ≈ 1.0e-5
        @test exact_value(G[1], s => big(2)) == 1 // (big_p + 2)
        G = transfer_function(A, [1, 1, 1], [1, 0, 0], 0, s; simplify = true)
        @test exact_value(G[1], s => big(2)) == 1 // (big_p + 2)
    end

    q = 10_000_000
    G = transfer_function(diagm([-q, -q, -q]), [1, 1, 1], [1, 0, 0], 0, s)
    @test frequency_response(G, s, [0.0])[1] ≈ 1.0e-7
    @test exact_value(G[1], s => big(0)) == 1 // big(q)

    r = 1 // 100_003
    G = transfer_function(diagm(fill(-r, 4)), [1, 1, 1, 1], [1, 0, 0, 0], 0, s)
    @test exact_value(G[1], s => big(0)) == 100_003
    @test frequency_response(G, s, [0.0])[1] ≈ 100_003

    # constants inside symbolic entries
    @variables a b
    A = [-q * a b; 0 -q * a + (1 // q) * b]
    G = transfer_function(A, [0, q * b], [q, 0], 0, s)
    at = (s => big(3), a => big(5), b => big(7))
    hand = big(q)^2 * 7^2 // ((3 + big(q) * 5) * (3 + big(q) * 5 - 7 // big(q)))
    @test exact_value(G[1], at...) == hand

    # multinomial coefficients above `typemax(Int64)`
    G = transfer_function(fill((a + b)^70, 1, 1), [1], [1], 0, s)
    @test exact_value(G[1], s => big(0), a => big(1), b => big(1)) == -1 // big(2)^70

    # floating-point constants whose products are outside the range of `Float64`
    for K in (1.0e200, 1.0e-200)
        G = transfer_function(diagm(fill(-K, 2)), [1, 1], [1, 0], 0, s)
        @test exact_value(G[1], s => big(0)) == 1 // Rational{BigInt}(K)
    end
end

@testset "floating-point constants are combined exactly" begin
    K = 1.0e100
    # `K + 1 - K` must not be lost: the transfer function is `s / (s + K)`
    G = transfer_function([-K 0; 0 -1], [K, 0], [-1, 0], 1, s)
    num = Symbolics.arguments(Symbolics.unwrap(G[1]))[1]
    @test isequal(num, Symbolics.unwrap(s^2 + 1.0 * s))
    @test frequency_response(G, s, [1.0])[1] ≈ 1.0e-100im

    @variables q
    for x in (Inf, -Inf, NaN, 1 // 0, -1 // 0, x -> Inf * x)
        v = x isa Function ? x(q) : x
        @test_throws ArgumentError transfer_function(fill(-1, 1, 1), [v], [1], 0, s)
        @test_throws ArgumentError transfer_function(zeros(0, 0), zeros(0, 1), zeros(1, 0), v, s)
    end
    for g in (Num(1 // 0), s + 1 // 0, s * (-1 // 0), Num(Inf))
        @test_throws ArgumentError frequency_response(fill(g, 1, 1), s, [1.0])
    end
end

@testset "constants are returned as machine numbers" begin
    G = transfer_function(fill(-2.5, 1, 1), [1], [1], 0, s)
    at_half = value(substitute(G[1], Dict(s => 0.5); fold = Val(true)))
    @test at_half isa Float64
    @test at_half ≈ 1 / 3
    G = transfer_function(zeros(0, 0), zeros(0, 1), zeros(1, 0), 1 // 3, s)
    @test value(G[1]) === 1 // 3
    @variables q[1:2]
    G = transfer_function(fill(-q[1], 1, 1), [sin(2 * q[2])], [1], 0, s)
    @test isequal(G[1], sin(2 * q[2]) / (q[1] + s))
end

@testset "sizes" begin
    A, B, C, D = zeros(2, 2), zeros(2, 3), zeros(1, 2), zeros(1, 3)
    @test size(transfer_function(A, B, C, D, s)) == (1, 3)
    @test_throws DimensionMismatch transfer_function(zeros(2, 3), B, C, D, s)
    @test_throws DimensionMismatch transfer_function(A, zeros(3, 3), C, D, s)
    @test_throws DimensionMismatch transfer_function(A, zeros(3), C, D, s)
    @test_throws DimensionMismatch transfer_function(A, B, zeros(1, 3), D, s)
    @test_throws DimensionMismatch transfer_function(A, B, zeros(3), D, s)
    @test_throws DimensionMismatch transfer_function(A, B, C, zeros(3, 1), s)
    @test_throws DimensionMismatch transfer_function(A, B, C, zeros(3), s)
    @test_throws DimensionMismatch transfer_function(A, B, C, 0, s)
end

@testset "`s` must be a variable" begin
    @variables t x(t) a[1:2]
    for v in (1 / t, 2t, t + 1, t^2, Num(1), Num(π), sin(t))
        @test_throws ArgumentError transfer_function(fill(-1, 1, 1), [1], [1], 0, v)
        @test_throws ArgumentError frequency_response(fill(Num(1), 1, 1), v, [1.0])
    end
    # a dependent variable or an array element is a variable
    for v in (x, a[1])
        G = transfer_function(fill(-1, 1, 1), [1], [1], 0, v)
        for exact in (true, false)
            @test only(frequency_response(G, v, [1.0]; exact)) ≈ 1 / (1 + im)
        end
    end
end

@testset "dependent variables with rational arguments" begin
    @variables x(..)
    v = x(1 // 3)
    response = frequency_response(fill((1 // 2) * v + 1 // 4, 1, 1), v, [2]; exact = false)
    @test only(response) == 0.25 + im
end

@testset "transfer function exponent range" begin
    n = big(2)^Sys.WORD_SIZE
    A, B, C = zeros(0, 0), zeros(0, 1), zeros(1, 0)
    for e in (n, -n, Float64(n))
        @test_throws ArgumentError transfer_function(A, B, C, s^e, s)
    end
    @test_throws ArgumentError transfer_function(A, B, C, (1 + s^cld(typemax(Int), 2))^2, s)
end

@testset "singular only once function calls are put back" begin
    @variables a b
    q, r = sqrt(s), sqrt(s + 1)
    for A in ([0 -q; -q s - 1], [s - sqrt(a) -a; -1 s - sqrt(a)], [s - r -1; -s - 1 s - r])
        for B in ([1, 0], [0, 0], [1 0; 0 1])
            C = B isa Matrix ? [1 0] : [1, 0]
            D = B isa Matrix ? [0 0] : 0
            @test_throws "singular" transfer_function(A, B, C, D, s)
        end
    end
    # `det(s*I - A)` is `r^4 - (s + 1)^2`, which needs expanding after `r^4` is rebuilt
    M = [r 0 0 -(s + 1)^2; -1 r 0 0; 0 -1 r 0; 0 0 -1 r]
    A = [(i == j ? s : 0) - M[i, j] for i in 1:4, j in 1:4]
    @test_throws "singular" transfer_function(A, [1, 0, 0, 0], [1, 0, 0, 0], 0, s)
    # zero denominators which only show once `sqrt(s)^2` is rebuilt
    d = s * (s + 1) - s^2 - q^2
    for (A, B, C, D) in (
            (fill(1 / d, 1, 1), [1], [1], 0), (fill(-1, 1, 1), [1 / d], [1], 0),
            (fill(-1, 1, 1), [1], [1 / d], 0), (fill(-1, 1, 1), [1], [1], 1 / d),
        )
        @test_throws "identically zero" transfer_function(A, B, C, D, s)
    end
    # not singular: the calls stay as unknowns
    G = transfer_function([0 -q; -q s], [1, 0], [1, 0], 0, s)
    @test frequency_response(G, s, [1.0])[1] ≈ reference([0 -sqrt(1.0im); -sqrt(1.0im) 1.0im], [1, 0], [1 0], [0], 1)[1]
end

@testset "exponents which are not finite" begin
    empty = (zeros(0, 0), zeros(0, 1), zeros(1, 0))
    for n in (NaN, Inf, -Inf, 1 // 0), g in (s^n, 1 / s^n, (s + 1)^n)
        @test_throws ArgumentError transfer_function(empty..., g, s)
        @test_throws ArgumentError transfer_function(fill(g, 1, 1), [1], [1], 0, s)
    end
end

@testset "degrees of products beyond the exponent range" begin
    @variables p q
    n = cld(typemax(Int), 2)
    empty = (zeros(0, 0), zeros(0, 1), zeros(1, 0))
    for (A, B, C, D) in (
            ([0;;], [s^n], [s^n], 0),                   # determinant
            ([0;;], [p^n], [q^n], 0),
            (empty..., p^n * q^n),                      # product in an entry
            (empty..., 1 / p^n / q^n),                  # product of denominator factors
            (empty..., 1 / p^n + 1 / q^n),              # common denominator of a sum
            (empty..., p^n / (q^n + 1) + 1 / (p^n + 1)), # numerator of a sum
            ([0;;], [1], [p^n], 1 / q^n),               # common denominator of a row
            (fill(1 / s^typemax(Int), 1, 1), [1], [1], 0), # `s` times a denominator
            (fill(-p^n, 1, 1), [1], [1], 1 / q^n),      # denominator of the result
        )
        @test_throws "exponent range" transfer_function(A, B, C, D, s)
    end
    # the largest degree is accepted
    G = transfer_function([0;;], [s^(n - 1)], [s^(n - 1)], 0, s)
    @test G[1] isa Num
end

@testset "the degree-limit error names the entry" begin
    g = foldl((h, _) -> (h + 1) / (h + 2), 1:40; init = s)
    for (G, name) in (([s g], "G[1, 2]"), (view([s s; s g], 2:2, 2:2), "G[1, 1]"))
        err = try
            frequency_response(G, s, [1.0])
        catch e
            e
        end
        message = sprint(showerror, err)
        @test occursin(name, message)
        @test length(message) < 300
    end
end

@testset "constants around functions do not depend on the precision of `BigFloat`" begin
    third = big(1) // big(3)
    c = big(3) // big(5)
    w = setprecision(() -> big(1) / 3, BigFloat, 512)
    entries = [
        c * exp(-s), exp(-s) / (big(3) * s + 1), c + exp(-s), w * exp(-s), (c * exp(-s))^2,
        c / (s + exp(-s)), big(10)^30 * exp(-s),
    ]
    G = reshape(entries, 1, :)
    for exact in (true, false)
        reference = frequency_response(G, s, [1.0]; exact)
        @test reference[1] ≈ 0.6 * exp(-im)
        # before Julia 1.12 the precision is not raised
        for p in (exact && VERSION < v"1.12" ? (512,) : (4, 512))
            @test setprecision(() -> frequency_response(G, s, [1.0]; exact), BigFloat, p) == reference
        end
    end
    # arguments of functions and exponents keep their types
    u = Symbolics.unwrap(s)
    for g in (exp(third * s), (s + 1)^(big(2)^70) * exp(-s))
        x = Symbolics.unwrap(g)
        y = Symbolics._float_constants(x, u)
        @test isequal(y, x)
    end
    # a shared subexpression next to a function is converted once
    g = foldl((h, _) -> (h + third) / (h + 2), 1:40; init = exp(-s))
    @test Symbolics._float_constants(Symbolics.unwrap(g), u) isa Symbolics.SymbolicT
end

@testset "constants of generated entries are not rounded" begin
    # rounding `c` before evaluation would cancel the denominator at `ω`
    for (c, ω, expected) in (
            ((big(2)^53 + 1) // big(2)^53, 1.0, 2.0^53 * exp(-im)),
            (big(2)^60 + 1, 2.0^30, exp(-im * 2.0^30)),
        )
        H = frequency_response(fill(exp(-s) / (s^2 + c), 1, 1), s, [ω]; exact = true)
        @test H[1] ≈ expected
    end
    # nor make numerator and denominator equal, so that they cancel to 1
    g = (exp(-s) - (1 + big(1) // big(2)^60)) / (exp(-s) - 1)
    # also when `exact = false` rounds the constants
    for p in (4, 256), exact in (true, false)
        exact && p < 256 && VERSION < v"1.12" && continue
        H = setprecision(() -> frequency_response(fill(g, 1, 1), s, [0.0]; exact), BigFloat, p)
        @test !isfinite(H[1])
    end
end

@testset "frequencies of generated entries do not depend on the precision of `BigFloat`" begin
    q = big(2)^60 + 128 + 1 // big(2)^300
    for (ω, rounded) in ((q, nextfloat(2.0^60)), (1 // 3, 1 / 3)), exact in (true, false),
            p in (4, 32, 256)

        H = setprecision(BigFloat, p) do
            frequency_response([s exp(s)], s, [ω]; exact)
        end
        @test H[1] == im * rounded
        @test H[2] == exp(im * rounded)
    end
end

@testset "coefficients combined by rebuilding do not overflow" begin
    m = typemax(Int)
    r = sqrt(s)
    exactly(G) = Symbolics.value(only(G))
    @test isequal(exactly(transfer_function([0;;], [m * r], [r], 1, s)), big(m) + 1)
    @test exactly(transfer_function([0;;], [r], [r], m, s)) == big(m) + 1
    @test isequal(exactly(transfer_function([s - 1;;], [m * r], [r], s, s)), (big(m) + 1) * s)
    # also in the denominator, `(s + 1)^2 + m * s`
    G = transfer_function([-1 (m * r); (-r) -1], [1, 0], [1, 0], 0, s)
    @test isequal(exactly(G), (1 + s) / (1 + (big(m) + 2) * s + s^2))
end

@testset "irrational constants stay symbolic" begin
    none = (zeros(0, 0), zeros(0, 1), zeros(1, 0))
    for (D, value) in ((s / π, im / π), (Num(π), π), (1 / (s + π), 1 / (im + π)))
        G = transfer_function(none..., D, s)
        @test only(frequency_response(G, s, [1.0])) ≈ value
    end
    G = transfer_function(fill(-s / π, 1, 1), [1], [1], 0, s)
    @test only(frequency_response(G, s, [1.0])) ≈ 1 / (im + im / π)
end

@testset "coefficients are narrowed after like terms are combined" begin
    G = transfer_function([0;;], [10.0 * sqrt(s)], [sqrt(s)], 0.001, s)
    @test only(frequency_response(G, s, [1.0])) == 10.001
    G = transfer_function([0;;], [sqrt(s)], [sqrt(s)], typemax(Int), s)
    @test Symbolics.value(only(G)) == big(typemax(Int)) + 1
end

@testset "rounding does not move generated entries off a pole" begin
    q = 1 + big(1) // big(2)^54
    for (g, ω) in (((exp(-s) - q) / (exp(-s) - 1), 0.0), ((s^2 + q) / (s^2 + 1), 1.0))
        for exact in (true, false)
            H = frequency_response(fill(g, 1, 1), s, [ω, 2.0]; exact)
            @test !isfinite(H[1])
            @test isfinite(H[2])
        end
    end
    # a rational frequency gives the same `Float64` to every entry
    for p in (32, 53, 256)
        H = setprecision(BigFloat, p) do
            frequency_response([s (exp(-s) / (1 + 9s^2))], s, [big(1) // 3])
        end
        @test H[1] == im / 3
        @test !isfinite(H[2])
    end
end

@testset "`exact = true` below 256 bits of `BigFloat`" begin
    G = fill(exp(-s) / (s^2 + (big(1) // big(3))), 1, 1)
    response() = setprecision(() -> frequency_response(G, s, [1.0]), BigFloat, 32)
    if VERSION >= v"1.12"
        @test response() == frequency_response(G, s, [1.0])
    else
        @test_throws "at least 256 bits" response()
    end
end

@testset "constants inside functions below 256 bits of `BigFloat`" begin
    response(g) = setprecision(() -> frequency_response(fill(g, 1, 1), s, [1.0]), BigFloat, 4)
    inside = exp((big(1) // 3) * s)
    if VERSION >= v"1.12"
        @test response(inside) == frequency_response(fill(inside, 1, 1), s, [1.0])
    else
        @test_throws "at least 256 bits" response(inside)
    end
    # machine-size rationals do not compute in `BigFloat`
    g = (1 // 3) * exp(s)
    @test response(g) == frequency_response(fill(g, 1, 1), s, [1.0])
end

@testset "singular only after many simplifications" begin
    nested(n) = foldl((q, _) -> sqrt((q + 1) * (q - 1) + 1), 1:n; init = sqrt(s))
    singular(q) = transfer_function([0 -q; -q (s - 1)], [1, 0], [1, 0], 0, s)
    @test_throws "singular" singular(nested(4))
    # no result is returned without reaching the end
    @test_throws "could not be simplified" singular(nested(Symbolics._REDUCTION_LIMIT + 1))
end

@testset "one symbolic denominator in `B` does not take exponential time" begin
    @variables q
    n = 16
    stats = @timed transfer_function(ones(Int, n, n), fill(1 / q, n), ones(Int, n), 0, s)
    @test stats.bytes < 2^30
    G = substitute(stats.value, Dict(q => 2))
    @test only(frequency_response(G, s, [1.0])) ≈ n / (2 * (im - n))
end

@testset "rebuilding roots keeps their constants exact" begin
    @variables k
    value(G, at) = Rational{BigInt}(Symbolics.value(substitute(G, Dict(k => 1, s => at))))
    # the products of the gains are formed by `transfer_function`, not when they are written
    function cycle(r, n, closing)
        A = Num[j == i + 1 ? r : (i == n && j == 1) ? closing : 0 for i in 1:n, j in 1:n]
        return A
    end
    unit(i, n) = Num[j == i ? 1 : 0 for j in 1:n]
    # `r^(n - 1) / s^n`
    chain(r, n) = only(transfer_function(cycle(r, n, 0), unit(n, n), unit(1, n), 0, s))
    # `s^(n - 1) / (s^n - r^n)`
    loop(r, n) = only(transfer_function(cycle(r, n, r), unit(1, n), unit(1, n), 0, s))
    constants = (
        1.0e-200, -1.0e-200, 1.0e200, -1.0e200, 5.0e-324, floatmax(Float64), 0.1,
        typemax(Int), 1 // typemax(Int),
    )
    for c in constants, n in (4, 8)
        r = sqrt(c * k)
        # `r^n`
        p = (big(1) * Rational{BigInt}(c))^(n ÷ 2)
        @test value(chain(r, n + 1), 2) == p // big(2)^(n + 1)
        @test value(loop(r, n), 1) == 1 // (1 - p)
    end
    G = chain(sqrt(1.0e-200 * k), 5)
    @test only(frequency_response(substitute(fill(G, 1, 1), Dict(k => 1)), s, [1.0e-80])) ≈
        -1.0im
    # nested roots
    @test value(chain(sqrt(sqrt(1.0e-200 * k)), 9), 1) == Rational{BigInt}(1.0e-200)^2
    # for other forms of a root the constant is taken out of it, in `Float64`, when written
    for r in ((1.0e-200 * k)^0.25, (1.0e-200 * k)^(1 // 4))
        @test value(chain(r, 9), 1) == Rational{BigInt}((1.0e-200)^0.25)^8
    end
    # a root which stays in the result keeps its constant
    G = chain(sqrt(1.0e-200 * k), 4)
    @test only(frequency_response(substitute(fill(G, 1, 1), Dict(k => 1)), s, [1.0e-75])) ≈
        1.0e0
end

@testset "substituted frequency grids" begin
    @variables w
    G = fill(1 / (s + 1), 1, 1)
    ws = substitute([w, 2w], Dict(w => 0.5))
    for exact in (true, false)
        @test frequency_response(G, s, ws; exact) == frequency_response(G, s, [0.5, 1.0]; exact)
        @test frequency_response(G, s, [Num(π)]; exact) ==
            frequency_response(G, s, [π]; exact)
        @test_throws "is not a number" frequency_response(G, s, [w]; exact)
    end
end

@testset "frequencies and matrices with other axes" begin
    w = view([NaN, 1.0, 2.0], Base.IdentityUnitRange(2:3))
    for g in (s, exp(-s)), exact in (true, false)
        G = fill(g, 1, 1)
        @test frequency_response(G, s, w; exact) == frequency_response(G, s, [1.0, 2.0]; exact)
    end
    @variables b[1:1]
    for exact in (true, false)
        @test only(frequency_response(reshape(b, 1, 1), b[1], [1.0]; exact)) == im
    end
end

@testset "shared subexpressions of generated entries" begin
    g = foldl((h, _) -> (h + 1) / (h + 2), 1:16; init = exp(-s))
    stats = @timed frequency_response(fill(g, 1, 1), s, [0.0])
    # without common subexpression elimination the code alone is 26 MB
    @test stats.bytes < 2^28
    @test only(stats.value) ≈ (sqrt(5) - 1) / 2
end

@testset "dense numeric `A` does not take exponential time" begin
    rng = MersenneTwister(5)
    n = 16
    A, B, C = rand(rng, -3:3, n, n), rand(rng, -3:3, n), rand(rng, -3:3, n)
    stats = @timed transfer_function(A, B, C, 0, s)
    # Laplace expansion allocates more than 9 GB for 15 states
    @test stats.bytes < 2^30
    H = only(frequency_response(stats.value, s, [1.0]))
    @test H ≈ reference(A, B, C', 0, 1.0)
    # both algorithms, for determinants of either parity
    o = Symbolics._expand(Symbolics._Factors())
    for n in 0:5
        M = Symbolics._Polynomial[rand(rng, -3:3) * o for _ in 1:n, _ in 1:n]
        @test Symbolics._berkowitz(M, o) == Symbolics._laplace(M, o)
    end
end

@testset "nested divisions do not double the degree" begin
    # `h == p / q` at `s = 0`, with coefficients which do not fit in `Int32`
    h, p, q = s, big(0), big(1)
    for _ in 1:30
        h = (h + 1) / (h + 2)
        p, q = p + q, p + 2q
    end
    stats = @timed transfer_function(zeros(0, 0), zeros(0, 1), zeros(1, 0), h, s)
    @test stats.bytes < 2^28
    G = only(stats.value)
    @test only(frequency_response(fill(G, 1, 1), s, [0])) ≈ Float64(p // q)
    # also below another division
    G = transfer_function(zeros(0, 0), zeros(0, 1), zeros(1, 0), 1 / h, s)
    @test only(frequency_response(G, s, [0])) ≈ Float64(q // p)
end

@testset "identically zero denominators" begin
    z = (s + 1)^2 - s^2 - 2s - 1
    @variables q
    zq = (s + q)^2 - s^2 - 2q * s - q^2
    for d in (z, zq), (A, B, C, D) in (
                (fill(1 / d, 1, 1), [1], [1], 0), (fill(-1, 1, 1), [1 / d], [1], 0),
                (fill(-1, 1, 1), [1], [1 / d], 0), (fill(-1, 1, 1), [1], [1], 1 / d),
                (fill(-1 + 1 / (1 + 1 / d), 1, 1), [1], [1], 0), (fill(-1 + d^-2, 1, 1), [1], [1], 0),
            )
        @test_throws ArgumentError transfer_function(A, B, C, D, s)
    end
    for g in (1 / z, 1 / ((s / z)^2))
        @test_throws ArgumentError frequency_response(fill(g, 1, 1), s, [1.0])
        @test_throws ArgumentError transfer_function(fill(-1, 1, 1), [1], [1], g, s)
    end
end
