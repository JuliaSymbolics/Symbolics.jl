using Symbolics
using Symbolics: unwrap
using SymbolicUtils: Const
import SymbolicUtils
using Test

using Random: rand
using StableRNGs: StableRNG

@variables x y z

const CONST_1 = Const{SymReal}(1)

@testset "simple expressions" begin
    d, r = semipolynomial_form(x, [x], 1)
    @test isequal(d, Dict(x => CONST_1))
    @test unwrap_const(r) == 0

    d, r = semipolynomial_form(x + sin(x) + 1 + y, [x], 1)
    @test isequal(d, Dict(CONST_1 => 1 + y, x => CONST_1))
    @test isequal(r, sin(x))

    d, r = semipolynomial_form(x^2 + 1 + y, [x], 1)
    @test isequal(d, Dict(CONST_1 => 1 + y))
    @test isequal(r, x^2)

    d, r = semipolynomial_form((x + 2)^12, [x], 1)
    @test isequal(d, Dict(CONST_1 => Const{SymReal}(1 << 12), x => Const{SymReal}((1 << 11) * 12)))
end

@testset "maintain SymbolicUtils.Symbolic subtype" begin
    pow_expr = 7^(3y + sin(y))
    @test SymbolicUtils.ispow(Symbolics.unwrap(pow_expr))
    dict, nl = semipolynomial_form(pow_expr, [y], Inf)
    @test isempty(dict)
    # expect a SymbolicUtils.Pow object instead of SymbolicUtils.Term with f = ^
    @test isequal(nl, pow_expr)
    @test SymbolicUtils.ispow(nl)

    mul_expr = 9 * 7^y * sin(x)^4 * tan(x + y)^3
    @test SymbolicUtils.ismul(Symbolics.unwrap(mul_expr))
    dict, nl = semipolynomial_form(mul_expr, [x, y], Inf)
    @test isempty(dict)
    # expect a SymbolicUtils.Mul object instead of SymbolicUtils.Term with f = *
    @test isequal(nl, mul_expr)
    @test SymbolicUtils.ismul(nl)

    div_expr = x / y
    @test SymbolicUtils.isdiv(Symbolics.unwrap(div_expr))
    dict, nl = semipolynomial_form(div_expr, [x, y], Inf)
    @test isempty(dict)
    # expect a SymbolicUtils.Div object instead of SymbolicUtils.Term with f = /
    @test isequal(nl, div_expr)
    @test SymbolicUtils.isdiv(nl)
    dict, nl = semipolynomial_form(div_expr, [x], Inf)
    @test isequal(dict, Dict(x => 1 / y))
    @test iszero(unwrap_const(nl))
    dict, nl = semipolynomial_form(div_expr, [y], Inf)
    @test isempty(dict)
    @test isequal(nl, div_expr)
end

@testset "negative exponent" begin
    # `SymbolicUtils.Pow` object with a negative exponent normally cannot be created.
    # For example, `x^-1` returns `1 / x` which is a `SymbolicUtils.Div`.
    # But `expand_derivatives` may result in a `SymbolicUtils.Pow` with a negative exponent.
    sqrt_x = sqrt(x)
    deriv = expand_derivatives(Differential(x)(sqrt_x)) # (1//2)*(sqrt(x)^-1)
    expr = substitute(deriv, Dict(sqrt_x => y)) # (1//2)*(y^-1)
    d, r = semipolynomial_form(expr, [x, y], Inf)
    @test isempty(d)
end

@testset "negative input degree" begin
    @test_logs (:warn,) semipolynomial_form(x, [x], -1.2)
    @test_logs (:warn,) semipolynomial_form(x, [x], -10)
    @test_logs (:warn,) semipolynomial_form(x, [x], -Inf)
    @test_logs (:warn,) semipolynomial_form(x, [], -1 // 2)
end

@testset "(x + y)*(y^-1)" begin
    sqrt_x = sqrt(x)
    Dx = Differential(x)
    deriv = expand_derivatives(Dx(sqrt_x)) # (1//2)*(sqrt(x)^-1)
    expr = substitute(deriv, Dict(sqrt_x => y)) # (1//2)*(y^-1)
    y_1 = expr * 2 # y^-1
    expr = y_1 * (x + y) # (x + y)*(y^-1)

    d, r = semipolynomial_form(expr, [x, y], Inf)
    @test isequal(d, Dict(CONST_1 => CONST_1))
    @test isequal(r, x / y)

    d, r = semipolynomial_form(expr, [x, y], 0)
    @test isequal(d, Dict(CONST_1 => CONST_1))
    @test isequal(r, x / y)

    d, r = semipolynomial_form(expr, [x, y], 0.3)
    @test isequal(d, Dict(CONST_1 => CONST_1))
    @test isequal(r, x / y)

    d, r = semipolynomial_form(expr, [x, y], 1 // 2)
    @test isequal(d, Dict(CONST_1 => CONST_1))
    @test isequal(r, x / y)

    d, r = semipolynomial_form(expr, [x], 1)
    @test isequal(d, Dict(CONST_1 => CONST_1, x => 1 / y)) || isequal(d, Dict(CONST_1 => CONST_1, x => y_1))
    @test iszero(unwrap_const(r))

    d, r = semipolynomial_form(expr, [x], 1 // 1)
    @test isequal(d, Dict(CONST_1 => CONST_1, x => 1 / y)) || isequal(d, Dict(CONST_1 => CONST_1, x => y_1))
    @test iszero(unwrap_const(r))

    d, r = semipolynomial_form(expr, [x], Int32(1))
    @test isequal(d, Dict(CONST_1 => CONST_1, x => 1 / y)) || isequal(d, Dict(CONST_1 => CONST_1, x => y_1))
    @test iszero(unwrap_const(r))

    d, r = semipolynomial_form(expr, [x], 1.0)
    @test isequal(d, Dict(CONST_1 => CONST_1, x => 1 / y)) || isequal(d, Dict(CONST_1 => CONST_1, x => y_1))
    @test iszero(unwrap_const(r))

    d, r = semipolynomial_form(expr, [x], Float32(1.0))
    @test isequal(d, Dict(CONST_1 => CONST_1, x => 1 / y)) || isequal(d, Dict(CONST_1 => CONST_1, x => y_1))
    @test iszero(unwrap_const(r))

    d, r = semipolynomial_form(expr, [x], 1.5)
    @test isequal(d, Dict(CONST_1 => CONST_1, x => 1 / y)) || isequal(d, Dict(CONST_1 => CONST_1, x => y_1))
    @test iszero(unwrap_const(r))

    d, r = semipolynomial_form(expr, [x], 0.9)
    @test isequal(d, Dict(CONST_1 => CONST_1))
    @test isequal(r, x / y) || isequal(r, x * y_1)

    d, r = semipolynomial_form(expr, [x], 99 // 100)
    @test isequal(d, Dict(CONST_1 => CONST_1))
    @test isequal(r, x / y) || isequal(r, x * y_1)

    d, r = semipolynomial_form(expr, [], 0.9)
    @test isequal(d, Dict(CONST_1 => expr))
    @test iszero(unwrap_const(r))

    d, r = semipolynomial_form(expr, [], 0)
    @test isequal(d, Dict(CONST_1 => expr))
    @test iszero(unwrap_const(r))

    d, r = semipolynomial_form(expr, [], 0.0)
    @test isequal(d, Dict(CONST_1 => expr))
    @test iszero(unwrap_const(r))

    d, r = semipolynomial_form(expr, [], 0 // 1)
    @test isequal(d, Dict(CONST_1 => expr))
    @test iszero(unwrap_const(r))
end

# 682
@testset "(y^-1)*(x^4 + y^4)" begin
    sqrt_x = sqrt(x)
    Dx = Differential(x)
    deriv = expand_derivatives(Dx(sqrt_x)) # (1//2)*(sqrt(x)^-1)
    expr = substitute(deriv, Dict(sqrt_x => y)) # (1//2)*(y^-1)
    y_1 = expr * 2 # y^-1
    expr = y_1 * (x^4 + y^4) # (y^-1)*(x^4 + y^4)

    d, r = semipolynomial_form(expr, [x, y], 2)
    @test isempty(d)
    @test isequal(r, y_1 * x^4 + y^3) || isequal(r, x^4 / y + y^3)

    d, r = semipolynomial_form(expr, [x, y], 3)
    @test isequal(d, Dict(y^3 => CONST_1))
    @test isequal(r, y_1 * x^4) || isequal(r, x^4 / y)

    d, r = semipolynomial_form(expr, [x, y], 4)
    @test isequal(d, Dict(y^3 => CONST_1))
    @test isequal(r, y_1 * x^4) || isequal(r, x^4 / y)

    d, r = semipolynomial_form(expr, [x], 2)
    @test isequal(d, Dict(CONST_1 => y^3))
    @test isequal(r, y_1 * x^4) || isequal(r, x^4 / y)

    d, r = semipolynomial_form(expr, [x], 3)
    @test isequal(d, Dict(CONST_1 => y^3))
    @test isequal(r, y_1 * x^4) || isequal(r, x^4 / y)

    d, r = semipolynomial_form(expr, [x], 4)
    @test isequal(d, Dict(CONST_1 => y^3, x^4 => y_1))
    @test iszero(unwrap_const(r))

    d, r = semipolynomial_form(expr, [y], 2)
    @test isempty(d)
    @test isequal(r, y_1 * x^4 + y^3) || isequal(r, x^4 / y + y^3)

    d, r = semipolynomial_form(expr, [y], 3)
    @test isequal(d, Dict(y^3 => CONST_1))
    @test isequal(r, y_1 * x^4) || isequal(r, x^4 / y)

    d, r = semipolynomial_form(expr, [y], 4)
    @test isequal(d, Dict(y^3 => CONST_1))
    @test isequal(r, y_1 * x^4) || isequal(r, x^4 / y)

    d, r = semipolynomial_form(expr, [], 0)
    @test isequal(d, Dict(CONST_1 => expr))
    @test iszero(unwrap_const(r))

    d, r = semipolynomial_form(expr, [], 2)
    @test isequal(d, Dict(CONST_1 => expr))
    @test iszero(unwrap_const(r))

    d, r = semipolynomial_form(expr, [], 3)
    @test isequal(d, Dict(CONST_1 => expr))
    @test iszero(unwrap_const(r))

    d, r = semipolynomial_form(expr, [], 4)
    @test isequal(d, Dict(CONST_1 => expr))
    @test iszero(unwrap_const(r))
end

@testset "nested ^ exponentiation" begin
    expr = ((x + 1)^4 + x)^3
    d, r = semipolynomial_form(expr, [x], 2)

    @test isequal(d, Dict(CONST_1 => CONST_1, x => Const{SymReal}(15), x^2 => Const{SymReal}(93)))
    @test isequal(
        r, 317x^3 + 681x^4 + 1014x^5 + 1095x^6 + 876x^7 + 519x^8 + 223x^9
            + 66x^10 + 12x^11 + x^12
    )
end

@testset "rational exponent" begin
    expr = y^(1 // 1)

    d, r = semipolynomial_form(expr, [x], 0)
    @test isequal(d, Dict(CONST_1 => y))
    @test iszero(unwrap_const(r))

    d, r = semipolynomial_form(expr, [x], 1)
    @test isequal(d, Dict(CONST_1 => y))
    @test iszero(unwrap_const(r))

    d, r = semipolynomial_form(expr, [y], 0)
    @test isempty(d)
    @test isequal(r, y)

    d, r = semipolynomial_form(expr, [y], 1)
    @test isequal(d, Dict(y => CONST_1))
    @test iszero(unwrap_const(r))

    expr = (x^(4 // 3) + y^(5 // 2))^3

    d, r = semipolynomial_form(expr, [x, y], 0)
    @test isempty(d)
    @test isequal(r, x^4 + 3x^(8 // 3) * y^(5 // 2) + 3x^(4 // 3) * y^5 + y^(15 // 2))

    d, r = semipolynomial_form(expr, [x, y], 1)
    @test isempty(d)
    @test isequal(r, x^4 + 3x^(8 // 3) * y^(5 // 2) + 3x^(4 // 3) * y^5 + y^(15 // 2))

    d, r = semipolynomial_form(expr, [x, y], 2)
    @test isempty(d)
    @test isequal(r, x^4 + 3x^(8 // 3) * y^(5 // 2) + 3x^(4 // 3) * y^5 + y^(15 // 2))

    d, r = semipolynomial_form(expr, [x, y], 3)
    @test isempty(d)
    @test isequal(r, x^4 + 3x^(8 // 3) * y^(5 // 2) + 3x^(4 // 3) * y^5 + y^(15 // 2))

    d, r = semipolynomial_form(expr, [x, y], 4)
    @test isequal(d, Dict(x^4 => CONST_1))
    @test isequal(r, 3x^(8 // 3) * y^(5 // 2) + 3x^(4 // 3) * y^5 + y^(15 // 2))

    d, r = semipolynomial_form(expr, [x, y], 5)
    @test isequal(d, Dict(x^4 => CONST_1))
    @test isequal(r, 3x^(8 // 3) * y^(5 // 2) + 3x^(4 // 3) * y^5 + y^(15 // 2))

    d, r = semipolynomial_form(expr, [x, y], 6)
    @test isequal(d, Dict(x^4 => CONST_1))
    @test isequal(r, 3x^(8 // 3) * y^(5 // 2) + 3x^(4 // 3) * y^5 + y^(15 // 2))

    d, r = semipolynomial_form(expr, [y], 3)
    @test isequal(d, Dict(CONST_1 => x^4))
    @test isequal(r, 3x^(8 // 3) * y^(5 // 2) + 3x^(4 // 3) * y^5 + y^(15 // 2))

    d, r = semipolynomial_form(expr, [y], 4)
    @test isequal(d, Dict(CONST_1 => x^4))
    @test isequal(r, 3x^(8 // 3) * y^(5 // 2) + 3x^(4 // 3) * y^5 + y^(15 // 2))

    d, r = semipolynomial_form(expr, [y], 5)
    @test isequal(d, Dict(CONST_1 => x^4, y^5 => 3x^(4 // 3)))
    @test isequal(r, 3x^(8 // 3) * y^(5 // 2) + y^(15 // 2))

    d, r = semipolynomial_form(expr, [y], 6)
    @test isequal(d, Dict(CONST_1 => x^4, y^5 => 3x^(4 // 3)))
    @test isequal(r, 3x^(8 // 3) * y^(5 // 2) + y^(15 // 2))

    d, r = semipolynomial_form(expr, [x], 3)
    @test isequal(d, Dict(CONST_1 => y^(15 // 2)))
    @test isequal(r, x^4 + 3x^(8 // 3) * y^(5 // 2) + 3x^(4 // 3) * y^5)

    d, r = semipolynomial_form(expr, [x], 4)
    @test isequal(d, Dict(CONST_1 => y^(15 // 2), x^4 => CONST_1))
    @test isequal(r, 3x^(8 // 3) * y^(5 // 2) + 3x^(4 // 3) * y^5)

    d, r = semipolynomial_form(expr, [x], 5)
    @test isequal(d, Dict(CONST_1 => y^(15 // 2), x^4 => CONST_1))
    @test isequal(r, 3x^(8 // 3) * y^(5 // 2) + 3x^(4 // 3) * y^5)

    d, r = semipolynomial_form(expr, [x], 6)
    @test isequal(d, Dict(CONST_1 => y^(15 // 2), x^4 => CONST_1))
    @test isequal(r, 3x^(8 // 3) * y^(5 // 2) + 3x^(4 // 3) * y^5)

    d, r = semipolynomial_form(expr, [], 0)
    @test isequal(d, Dict(CONST_1 => x^4 + 3x^(8 // 3) * y^(5 // 2) + 3x^(4 // 3) * y^5 + y^(15 // 2)))
    @test iszero(unwrap_const(r))

    d, r = semipolynomial_form(expr, [], 1)
    @test isequal(d, Dict(CONST_1 => x^4 + 3x^(8 // 3) * y^(5 // 2) + 3x^(4 // 3) * y^5 + y^(15 // 2)))
    @test iszero(unwrap_const(r))

    d, r = semipolynomial_form(expr, [], 2)
    @test isequal(d, Dict(CONST_1 => x^4 + 3x^(8 // 3) * y^(5 // 2) + 3x^(4 // 3) * y^5 + y^(15 // 2)))
    @test iszero(unwrap_const(r))

    expr = (x + y)^(1 // 2)

    d, r = semipolynomial_form(expr, [x, y], 2)
    @test isempty(d)
    @test isequal(r, expr)
end

@testset "floating-point exponent" begin
    expr = (x^0.5 + y)^2

    d, r = semipolynomial_form(expr, [x, y], 0)
    @test isempty(d)
    @test isequal(r, x + 2x^0.5 * y + y^2)

    d, r = semipolynomial_form(expr, [x, y], 1)
    @test isequal(d, Dict(x => CONST_1))
    @test isequal(r, 2x^0.5 * y + y^2)

    d, r = semipolynomial_form(expr, [x, y], 2)
    @test isequal(d, Dict(x => CONST_1, y^2 => CONST_1))
    @test isequal(r, 2x^0.5 * y)

    d, r = semipolynomial_form(expr, [x, y], 3)
    @test isequal(d, Dict(x => CONST_1, y^2 => CONST_1))
    @test isequal(r, 2x^0.5 * y)

    # 680
    expr = (x^(1 // 2) + y^0.5)^2
    d, r = semipolynomial_form(expr, [x, y], 4)
    @test isequal(d, Dict(x => CONST_1, y => CONST_1))
    @test isequal(r, 2x^(1 // 2) * y^(1 // 2))

    expr = (3x^4 + y)^0.5

    for degree in [0, 1, 2]
        d, r = semipolynomial_form(expr, [x, y], degree)
        @test isempty(d)
        @test isequal(r, expr)
    end
end

# SymbolicUtils.simplify_fractions takes a bit long time at the time of writing this code,
# so semipolyform_terms does not do fraction simplification.
# but this may be changed later.
@testset "unsimplified fraction" begin
    expr = (x^2 - 1) / (x - 1)
    d, r = semipolynomial_form(expr, [x, y], Inf)
    @test isempty(d)
    @test isequal(SymbolicUtils.simplify_fractions(r), SymbolicUtils.simplify_fractions(expr))
end

@testset "semilinear" begin
    # 657
    @test iszero(semilinear_form([x * cos(x) + x^2 * 3sin(x) + 4exp(x)], [x])[1])

    exprs = [
        3x + tan(z),
        y / z + 5z,
        x * y + y * z / x,
    ]
    A, c = semilinear_form(exprs, [x, y, z])
    @test unwrap_const(unwrap(A[1, 1])) == 3
    @test unwrap_const(unwrap(A[1, 2])) == 0
    @test unwrap_const(unwrap(A[1, 3])) == 0
    @test unwrap_const(unwrap(A[2, 1])) == 0
    @test unwrap_const(unwrap(A[2, 2])) == 0
    @test unwrap_const(unwrap(A[2, 3])) == 5
    @test unwrap_const(unwrap(A[3, 1])) == 0
    @test unwrap_const(unwrap(A[3, 2])) == 0
    @test unwrap_const(unwrap(A[3, 3])) == 0
    @test isequal(c, [tan(z), y / z, x * y + y * z / x])
end

@testset "expr = 0" begin
    d, r = semipolynomial_form(0, [], Inf)
    @test isempty(d)
    @test iszero(unwrap_const(r))

    d, r = semipolynomial_form(0 // 1, [], Inf)
    @test isempty(d)
    @test iszero(unwrap_const(r))

    d, r = semipolynomial_form(0.0, [], Inf)
    @test isempty(d)
    @test iszero(unwrap_const(r))
end

@testset "sqrt" begin
    expr = sqrt(x)

    d, r = semipolynomial_form(expr, [x], Inf)
    @test isempty(d)
    @test isequal(r, sqrt(x))

    expr = sqrt(x)^2

    d, r = semipolynomial_form(expr, [x], Inf)
    @test isequal(d, Dict(x => CONST_1))
    @test iszero(unwrap_const(r))

    expr = (sqrt(x) + sqrt(y))^2

    d, r = semipolynomial_form(expr, [x, y], Inf)
    @test isequal(d, Dict(x => CONST_1, y => CONST_1))
    @test isequal(r, 2sqrt(x) * sqrt(y))

    d, r = semipolynomial_form(expr, [x], Inf)
    @test isequal(d, Dict(x => CONST_1, CONST_1 => y))
    @test isequal(r, 2sqrt(x) * sqrt(y))

    d, r = semipolynomial_form(expr, [], Inf)
    @test isequal(d, Dict(CONST_1 => x + y + 2sqrt(x) * sqrt(y)))
    @test iszero(unwrap_const(r))
end

@variables a::Real b::Real c::Real

const components = [2, a, b, c, x, y, z, (1 + x), (1 + y)^2, z * y, z * x]

function verify(t::Symbolics.BasicSymbolic, d, wrt, nl)
    return verify(Num(t), d, wrt, nl)
end

function verify(t, d, wrt, nl)
    return try
        isequal(unwrap_const(expand(unwrap(t - (isempty(d) ? nl : sum(k * v for (k, v) in d) + nl)))), 0)
    catch err
        println(
            """Error verifying semi-pf result for $t
            wrt = $wrt
            d = $d
            nl = $nl"""
        )
        rethrow(err)
    end
end

function trial(rng)
    n = rand(rng, 2:(length(components) - 1))
    l, r = rand(rng, components, n), vcat(rand(rng, components, n), [1, 0, 1 // 2, 1.5])

    t = *(
        map(1:rand(rng, 1:3)) do _
            pow = rand(rng, [1, 1, 1, 1, 1, 1, 1, 1, 2, 3])
            nterms = rand(rng, 2:5)
            sum(rand(rng, l, nterms) .* rand(rng, r, nterms))^pow
        end...
    )

    @show t

    for _ in 1:4
        wrt = unique(rand(rng, [a, b, c, x, y, z], rand(rng, 1:6)))
        for deg in Any[1, 2, 3, 4, Inf]
            if deg == 1
                A, c = semilinear_form([t], wrt)
                res = isequal(unwrap_const(expand(unwrap.(A * wrt + c - [t])[1])), 0)
                if !res
                    println("Semi-linear form is wrong: [$t]  w.r.t   $wrt ")
                    println("A = ")
                    display(A)
                    println()
                    println("c =")
                    display(c)
                    println()
                end
            elseif deg == 2
                A, B, v2, c = semiquadratic_form([t], wrt)
                res = isequal(unwrap_const(expand(unwrap.(A * wrt + B * v2 + c - [t])[1])), 0)
                if !res
                    println("Semi-quadratic form is wrong: $t  w.r.t   $wrt")
                    println("A = ")
                    display(A)
                    println()
                    println("B = ")
                    display(B)
                    println()
                    println("v2 = ")
                    display(v2)
                    println()
                    println("c = ")
                    display(c)
                    println()
                end
            else
                if isfinite(deg)
                    d, nl = semipolynomial_form(t, wrt, deg)
                    @test all(x -> Symbolics.pdegree(x) <= deg, keys(d))
                    for x in wrt
                        d2, enl = semipolynomial_form(expand(nl), wrt, Inf)
                        elim = all(x -> Symbolics.pdegree(x) > deg, keys(d2))
                        if !elim
                            println("Imperfect elimination:")
                            @show t wrt deg nl expand(nl)
                        end
                        @test elim
                    end
                else
                    d, nl = polynomial_coeffs(t, wrt)
                end

                res = verify(t, d, wrt, nl)
                if !res
                    println(
                        """Semi-poly form is wrong: $t  w.r.t   $wrt  deg=$deg
                        Result: $d + $nl"""
                    )
                end
            end

            @test res
        end
    end
    return
end

for i in 1:20
    @testset "fuzz semi-polynomial-form ($i/20)" begin
        trial(StableRNG(666 + i))
    end
end

@testset "Extracted from fuzz testing" begin
    @test verify(2.25(2.0 + 2c) * (c^2), Dict{Any, Any}(c^3 => 4.5, c^2 => 4.5), Num[c, y, z], 0)
end

@testset "With array variables" begin
    @register_symbolic foo(x::AbstractArray)
    @variables t x(t)[1:3]
    expr = x[2] * 4 + 2x[1] + 2x[3] * x[1] + foo(x)
    mapping, resid = semipolynomial_form(expr, collect(x), 2)
    @test unwrap_const(mapping[x[2]]) == 4
    @test unwrap_const(mapping[x[1]]) == 2
    @test unwrap_const(mapping[x[3] * x[1]]) == 2
    @test isequal(resid, foo(x))

    expr = x[2] * 4 + 2x[1] + 2x[3] * x[1] + foo([x[1]])
    mapping, resid = semipolynomial_form(expr, collect(x), 2)
    @test unwrap_const(mapping[x[2]]) == 4
    @test unwrap_const(mapping[x[1]]) == 2
    @test unwrap_const(mapping[x[3] * x[1]]) == 2
    @test isequal(resid, foo([x[1]]))

    @variables x[1:4]
    expr = x[3] * x[4]
    mapping, resid = semipolynomial_form(expr, [x[3]], 2)
    @test isequal(mapping[x[3]], x[4])
    @test SymbolicUtils._iszero(resid)
end

@testset "opaque terms with fractional arguments inside quotients (#2191)" begin
    g2191(v) = 2v
    gterm(v) = Symbolics.wrap(
        Symbolics.STerm(
            g2191,
            Symbolics.SArgsT((Const{SymbolicUtils.SymReal}(unwrap.(v)),));
            type = Vector{Real},
            shape = SymbolicUtils.ShapeVecT((1:length(v),))
        )
    )

    @variables x y c a
    for v in ([1 + 1 / c, 1], [1 / c, 1], [-c + a^2 / c, 1])
        G = gterm(v)
        J, r = semilinear_form([(x - G[1] * x) / c], [x])
        @test isequal(J[1, 1], (1 - G[1]) / c)
        @test iszero(r[1])

        J, r = semilinear_form([x - G[1] * x], [x])
        @test isequal(J[1, 1], 1 - G[1])
        @test iszero(r[1])
    end

    # Scalar unregistered STerm with explicit type/shape
    f2191(v) = 2v
    F = Symbolics.wrap(
        Symbolics.STerm(
            f2191,
            Symbolics.SArgsT((unwrap(1 + 1 / c),));
            type = Real,
            shape = SymbolicUtils.ShapeVecT()
        )
    )
    J, r = semilinear_form([(x - F * x) / c], [x])
    @test isequal(J[1, 1], (1 - F) / c)
    @test iszero(r[1])

    # Combined with additional fractions in numerator/denominator
    G = gterm([1 + 1 / c, 1])
    J, r = semilinear_form([(x + 1 / c + G[1] * x) / c], [x])
    @test isequal(J[1, 1], (c + c * G[1]) / c^2)
    @test isequal(r[1], 1 / c^2)

    J, r = semilinear_form([((x - G[1] * x) + 1 / c) / c], [x])
    @test isequal(J[1, 1], (c - c * G[1]) / c^2)
    @test isequal(r[1], 1 / c^2)

    J, r = semilinear_form([(x - G[1] * x) / (1 + 1 / c)], [x])
    @test isequal(J[1, 1], (c - c * G[1]) / (1 + c))
    @test iszero(r[1])

    J, r = semilinear_form([((x - G[1] * x) / c) + x / c], [x])
    @test isequal(J[1, 1], (1 - G[1]) / c + 1 / c)
    @test iszero(r[1])

    # Opaque term containing the variable goes to the remainder
    G_x = gterm([1 + x / c, 1])
    J, r = semilinear_form([(x - G_x[1] * x) / c], [x])
    @test isequal(J[1, 1], 1 / c)
    @test isequal(r[1], -(G_x[1] * x) / c)

    # Differentiating with respect to the opaque term itself
    J, r = semilinear_form([(x - G[1] * x) / c], [G[1]])
    @test isequal(J[1, 1], -x / c)
    @test isequal(r[1], x / c)

    # Scalar function argument is not rewritten unnecessarily
    J, r = semilinear_form([(x - sin(1 + 1 / c) * x) / c], [x])
    @test isequal(J[1, 1], (1 - sin(1 + 1 / c)) / c)
    @test iszero(r[1])

    # Nested rational flattening still works
    J, r = semilinear_form([(x - 2 * x / c) / c], [x])
    @test isequal(J[1, 1], (-2 + c) / c^2)
    @test iszero(r[1])

    J, r = semilinear_form([(x + x / c) / (1 + 1 / c)], [x])
    @test isequal(J[1, 1], 1)
    @test iszero(r[1])

    J, r = semilinear_form([(x + (x + x / c)^2) / c], [x])
    @test isequal(J[1, 1], 1 / c)
    @test isequal(r[1], ((x^2) * (((1 + c) / c)^2)) / c)

    J, r = semilinear_form([((x + 1 / c) / c) / ((y + 1 / c) / c)], [x])
    @test isequal(J[1, 1], c / (1 + c * y))
    @test isequal(r[1], 1 / (1 + c * y))

    # Registered array symbolic without explicit `ndims`
    g_reg(v) = 2v
    @register_array_symbolic g_reg(v::AbstractVector) begin
        size = size(v)
        eltype = eltype(v)
    end
    G_reg = g_reg([1 + 1 / c, 1])
    J, r = semilinear_form([(x - G_reg[1] * x) / c], [x])
    @test isequal(J[1, 1], (1 - G_reg[1]) / c)
    @test iszero(r[1])
end
