using Symbolics
import Symbolics: ssqrt, slog, scbrt, symbolic_solve, ia_solve, postprocess_root, value
using SymbolicUtils
using SymbolicUtils: Const
using Test
using Random: rand
using StableRNGs: StableRNG

# @testset "ia_solve without Nemo" begin
#     @test Base.get_extension(Symbolics, :SymbolicsNemoExt) === nothing
#     @variables x
#     roots = ia_solve(log(2 + x), x)
#     roots = @test_warn ["Nemo", "required"] ia_solve(log(2 + x^2), x)
#     @test operation(roots[1]) === Symbolics.RootsOf
# end

using Groebner, Nemo
E = Base.MathConstants.e

function sort_roots(roots)
    return sort(roots, lt = (x, y) -> real(x) == real(y) ? imag(x) < imag(y) : real(x) < real(y))
end

function sort_arr(sols, vars)
    for i in eachindex(sols)
        sols[i] = convert(Dict{Num, Any}, sols[i])
        for (var, root) in sols[i]
            sols[i][var] = eval(Symbolics.toexpr(root))
        end
    end

    extract_root(c) = (real(c), imag(c))
    sort_root(dict) = Tuple(extract_root(dict[var]) for var in vars)

    # Sorting the answers lexicographically
    return sols = sort(sols, by = sort_root)
end

function check_equal(arr1, arr2)
    l1 = length(arr1)
    if l1 != length(arr2)
        return false
    end
    for i in 1:l1
        issetequal(keys(arr1[i]), keys(arr2[i])) || return false
        for k in keys(arr1[i])
            isequal(arr1[i][k], arr2[i][k]) || return false
        end
    end
    return true
end

function check_approx(arr1, arr2)
    l1 = length(arr1)
    if l1 != length(arr2)
        return false
    end
    for i in 1:l1
        if !isequal(keys(arr1[i]), keys(arr2[i]))
            return false
        end
        for (k1, v1) in arr1[i]
            isapprox(arr2[i][k1], v1; atol = 1.0e-6) || return false
        end
    end
    return true
end

@variables x y z a b c d e s

@testset "Solving in terms of a constant var" begin
    eq = ((s^2 + 1) / (s^2 + 2 * s + 1)) - ((s^2 + a) / (b * c * s^2 + (b + c) * s + d))
    calcd_roots = sort_arr(Symbolics.solve_interms_ofvar(eq, s), [a, b, c, d])
    solve_roots = sort_arr(symbolic_solve(eq, [a, b, c, d]), [a, b, c, d])
    known_roots = sort_arr([Dict(a => 1, b => 1, c => 1, d => 1)], [a, b, c, d])
    @test check_approx(calcd_roots, known_roots)
    @test check_approx(solve_roots, known_roots)

    eq = (a + b) * s^2 - 2s^2 + 2 * b * s - 3 * s
    calcd_roots = sort_arr(Symbolics.solve_interms_ofvar(eq, s), [a, b])
    solve_roots = sort_arr(symbolic_solve(eq, [a, b]), [a, b])
    known_roots = sort_arr([Dict(a => 1 / 2, b => 3 / 2)], [a, b])
    @test check_approx(calcd_roots, known_roots)
    @test check_approx(solve_roots, known_roots)

    eq = (a * x^2 + b) * s^2 - 2s^2 + 2 * b * s - 3 * s + 2(x^2) * (s^3) + 10 * s^3
    calcd_roots = sort_arr(Symbolics.solve_interms_ofvar(eq, s), [a, b, x])
    solve_roots = sort_arr(symbolic_solve(eq, [a, b, x]), [a, b, x])
    known_roots = sort_arr([Dict(a => -1 / 10, b => 3 / 2, x => -im * sqrt(5)), Dict(a => -1 / 10, b => 3 / 2, x => im * sqrt(5))], [a, b, x])
    @test check_approx(calcd_roots, known_roots)
    @test check_approx(solve_roots, known_roots)
end

@testset "Invalid input" begin
    @test_throws AssertionError symbolic_solve(x, x^2)
end

@testset "Nice univar cases" begin
    found_roots = symbolic_solve(1 / x^2 ~ 1 / y^2 - 2 / x^3 * (x - y), x)
    known_roots = Symbolics.unwrap.([y, -2y])
    @test isequal(found_roots, known_roots)
end

@testset "Deterministic root order" begin
    # Root order must not depend on hash/dictionary iteration order, which varies
    # across Julia versions. Numeric roots sort ascending, complex conjugate pairs
    # sort positive-imaginary-part first, and symbolic roots sort with `<ₑ`.
    @test isequal(Symbolics.value.(symbolic_solve(x^3 - 6x^2 + 11x - 6, x)), [1, 2, 3])
    @test isequal(Symbolics.value.(symbolic_solve((x - 5) * (x + 1) * (x - 2), x)), [-1, 2, 5])
    @test isequal(Symbolics.value.(symbolic_solve(x^2 + x - 6, x)), [-3, 2])
    @test isequal(Symbolics.value.(symbolic_solve(x^2 + 1, x)), [im, -im])
end

@testset "Numeric roots precede roots_of" begin
    sols = symbolic_solve(x^7 - 1, x)
    @test length(sols) == 2
    @test isequal(unwrap_const(sols[1]), 1)
    @test isequal(operation(Symbolics.value(sols[2])), Symbolics.RootsOf)
end

@testset "Deg 1 univar" begin
    @test isequal(unwrap_const(only(symbolic_solve(x + 1, x))), -1)

    @test isequal(unwrap_const(only(symbolic_solve(2x + 1, x))), -1 / 2)

    @test isequal(unwrap_const(only(symbolic_solve(x, x))), 0)

    @test isequal(unwrap_const(only(symbolic_solve((x + 1)^20, x))), -1)

    @test isequal(only(Symbolics.get_roots_deg1(x + y^3, x)), -y^3)

    expr = x - Symbolics.term(sqrt, 2)
    @test isequal(symbolic_solve(expr, x)[1], Symbolics.term(sqrt, 2))

    expr = x + im
    @test unwrap_const(symbolic_solve(expr, x)[1]) == -im
end

@testset "Deg 2 univar" begin
    expr = x^2 + 1
    arr_get_roots = sort_roots(eval.(Symbolics.toexpr.(Symbolics.get_roots_deg2(expr, x))))
    arr_solve_roots = sort_roots(eval.(Symbolics.toexpr.(symbolic_solve(expr, x))))
    arr_known_roots = sort_roots([-im, im])
    @test all(arr_get_roots .≈ arr_known_roots)
    @test all(arr_solve_roots .≈ arr_known_roots)

    expr = x^2 + 2x + 10
    arr_get_roots = sort_roots(eval.(Symbolics.toexpr.(Symbolics.get_roots_deg2(expr, x))))
    arr_solve_roots = sort_roots(eval.(Symbolics.toexpr.(symbolic_solve(expr, x))))
    arr_known_roots = sort_roots([-1 + 3im, -1 - 3im])
    @test all(arr_get_roots .≈ arr_known_roots)
    @test all(arr_solve_roots .≈ arr_known_roots)

    expr = x^2 - 10x + 25
    arr_get_roots = sort_roots(eval.(Symbolics.toexpr.(Symbolics.get_roots_deg2(expr, x))))
    arr_solve_roots = sort_roots(eval.(Symbolics.toexpr.(symbolic_solve(expr, x))))
    arr_known_roots = [5, 5]
    @test all(arr_get_roots .≈ arr_known_roots)
    @test all(arr_solve_roots .≈ arr_known_roots)
end

@testset "Deg 3 univar" begin
    expr = x^3 - 2x^2 + x - 2
    arr_get_roots = sort_roots(eval.(Symbolics.toexpr.(Symbolics.get_roots_deg3(expr, x))))
    arr_solve_roots = sort_roots(eval.(Symbolics.toexpr.(symbolic_solve(expr, x))))
    arr_known_roots = sort_roots([2, -im, im])
    @test all(isapprox.(arr_get_roots, arr_known_roots, atol = 0.0000001))
    @test all(arr_solve_roots .≈ arr_known_roots)

    expr = x^3 + x^2 + x + 1
    arr_get_roots = sort_roots(eval.(Symbolics.toexpr.(Symbolics.get_roots_deg3(expr, x))))
    arr_solve_roots = sort_roots(eval.(Symbolics.toexpr.(symbolic_solve(expr, x))))
    arr_known_roots = sort_roots([-1, -im, im])
    @test all(isapprox.(arr_get_roots, arr_known_roots, atol = 0.0000001))
    @test all(arr_solve_roots .≈ arr_known_roots)

    expr = x^3 + 10x
    arr_get_roots = sort_roots(eval.(Symbolics.toexpr.(Symbolics.get_roots_deg3(expr, x))))
    arr_solve_roots = sort_roots(eval.(Symbolics.toexpr.(symbolic_solve(expr, x))))
    arr_known_roots = sort_roots([0, -sqrt(10) * im, sqrt(10) * im])
    @test all(arr_get_roots .≈ arr_known_roots)
    @test all(arr_solve_roots .≈ arr_known_roots)
end

@testset "Deg 3 univar, three real roots after substitution" begin
    @variables x a
    roots = symbolic_solve(x^3 + a * x + 1, x)
    evaluated = [eval(Symbolics.toexpr(substitute(r, Dict(a => -4)))) for r in roots]
    @test count(isreal, evaluated) == 3
    @test all(r -> abs(r^3 - 4 * r + 1) < 1.0e-12, evaluated)
end

@testset "Deg 3 univar, zero real discriminant" begin
    @variables x a
    roots = symbolic_solve(x^3 + a * x + 2, x)
    evalroot(r, A) = eval(Symbolics.toexpr(substitute(r, Dict(a => A))))
    root = only(filter(r -> isreal(evalroot(r, 3.0)), roots))
    @test evalroot(root, -3.0) == -2
end

@testset "Deg 3 univar, derivative where both Cardano radicals are singular" begin
    @variables x a b
    roots = symbolic_solve(x^3 + a * x + b, x)
    at(A, B) = Dict(a => A, b => B)
    evalat(ex, A, B) = eval(Symbolics.toexpr(substitute(ex, at(A, B))))
    root = only(filter(r -> isreal(evalat(r, 3.0, 2.0)), roots))
    droot = [expand_derivatives(Differential(v)(root)) for v in (a, b)]

    partials = evalat.(droot, -3.0, 2.0)
    @test partials ≈ [2 / 9, -1 / 9] rtol = 1.0e-14

    value_f = build_function(root, a, b; expression = Val{false})
    partials_f = [build_function(d, a, b; expression = Val{false}) for d in droot]
    generated = [f(-3.0, 2.0) for f in partials_f]
    @test generated ≈ [2 / 9, -1 / 9] rtol = 1.0e-14

    # Along this curve Q^3 + R^2 >= 0 near t = 0, with equality at t = 0.
    curve(t) = (-3 * (1 + t)^2, 2 * (1 + t)^3 + t^2)
    h = 1.0e-6
    fd = real(value_f(curve(h)...) - value_f(curve(-h)...)) / (2h)
    @test fd ≈ -2 rtol = 1.0e-8
    @test real(generated[1] * -6 + generated[2] * 6) ≈ fd rtol = 1.0e-8
end

@testset "Deg 4 univar" begin
    expr = x^4 + 1
    arr_get_roots = sort_roots(eval.(Symbolics.toexpr.(Symbolics.get_roots_deg4(expr, x))))
    arr_solve_roots = sort_roots(eval.(Symbolics.toexpr.(symbolic_solve(expr, x))))
    arr_known_roots = sort_roots(eval.([-(complex(-1))^(1 / 4), (complex(-1))^(1 / 4), (complex(-1))^(3 / 4), -(complex(-1))^(3 / 4)]))
    @test all(arr_get_roots .≈ arr_known_roots)
    @test all(arr_solve_roots .≈ arr_known_roots)

    expr = x^4 - 3x^2 + 2
    arr_get_roots = sort_roots(eval.(Symbolics.toexpr.(Symbolics.get_roots_deg4(expr, x))))
    arr_solve_roots = sort_roots(eval.(Symbolics.toexpr.(symbolic_solve(expr, x))))
    arr_known_roots = sort_roots(eval.([-1, 1, sqrt(2), -sqrt(2)]))
    @test all(arr_get_roots .≈ arr_known_roots)
    @test all(arr_solve_roots .≈ arr_known_roots)

    expr = x^4 - x^3 - 2x^2 + 6x - 4
    arr_get_roots = sort_roots(eval.(Symbolics.toexpr.(Symbolics.get_roots_deg4(expr, x))))
    arr_solve_roots = sort_roots(eval.(Symbolics.toexpr.(symbolic_solve(expr, x))))
    arr_known_roots = sort_roots(eval.([-2, 1, 1 - im, 1 + im]))
    @test all(arr_get_roots .≈ arr_known_roots)
    @test all(arr_solve_roots .≈ arr_known_roots)

    expr = 386314 - 412163 * x - 357800 * (x^2) + 1029179 * (x^3) - 111927 * (x^4)
    arr_get_roots = sort_roots(eval.(Symbolics.toexpr.(Symbolics.get_roots_deg4(expr, x))))
    arr_solve_roots = sort_roots(eval.(Symbolics.toexpr.(symbolic_solve(expr, x))))
    r_novar = sort_roots(eval.(Symbolics.toexpr.(symbolic_solve(expr))))
    arr_known_roots = sort_roots(
        eval.(
            [
                0.5840484 + 0.417625im, 0.5840484 - 0.417625im,
                8.788773679354421, -0.76177906049,
            ]
        )
    )
    @test all(isapprox.(arr_known_roots, arr_get_roots, atol = 0.00001))
    @test all(isapprox.(arr_known_roots, arr_solve_roots, atol = 0.00001))
    @test all(isapprox.(arr_known_roots, r_novar, atol = 0.00001))
end

@testset "Higher degree univar" begin
    expr = -b + a * x + c * x - d * x^2 + b * x^3 - a * x^4 - x^5
    root = only(symbolic_solve(expr, x))
    @test operation(root) === Symbolics.RootsOf
    @test isequal(arguments(root), [Symbolics.unwrap(expr), Symbolics.unwrap(x)])
end

@testset "Complex coeffs univar" begin
    expr = x^4 + sqrt(complex(-2 // 1))
    arr_get_roots = sort_roots(eval.(Symbolics.toexpr.(symbolic_solve(expr, x))))
    r_novar = sort_roots(eval.(Symbolics.toexpr.(symbolic_solve(expr))))
    arr_known_roots = sort_roots(
        eval.(
            [
                -Complex(-1)^(3 / 8) * 2^(1 / 8), Complex(-1)^(3 / 8) * 2^(1 / 8),
                Complex(-1)^(7 / 8) * 2^(1 / 8), -Complex(-1)^(7 / 8) * 2^(1 / 8),
            ]
        )
    )
    @test all(arr_get_roots .≈ arr_known_roots)
    @test all(r_novar .≈ arr_known_roots)

    # standby
    # expr = x^3 + sqrt(complex(-2//1))*x + 2
end

@testset "Multipoly solver" begin
    @test isequal(unwrap_const(symbolic_solve([x^2 - 1, x + 1], x)[1]), -1)
    @test isequal(symbolic_solve([x^2 - a^2, x + a], x)[1], -a)
    @test isequal(symbolic_solve([x^20 - a^20, x + a], x)[1], -a)
end
@testset "Multivar solver" begin
    @variables x y z
    @test symbolic_solve([x^4 - 1, x - 2], [x]) === nothing

    # Vector-valued Equation should take the system path
    sol_vec_eq = sort_arr(symbolic_solve([0, 0] ~ [x^2 - 4, x + y], [x, y]), [x, y])
    sol_vec = sort_arr(symbolic_solve([0 ~ x^2 - 4, 0 ~ x + y], [x, y]), [x, y])
    @test check_equal(sol_vec_eq, sol_vec)
    @test check_equal(sol_vec_eq, sort_arr([Dict(x => -2, y => 2), Dict(x => 2, y => -2)], [x, y]))

    err = try
        Symbolics.check_expr_validity([x, y])
        nothing
    catch e
        e
    end
    @test err isa AssertionError
    @test occursin("Invalid input of type", err.msg)
    @test occursin("Vector", err.msg)

    # TODO: test this properly
    sol = symbolic_solve([x^3 + 1, x * y^3 - 1], [x, y])

    eqs = [x * y + 2x^2, y^2 - 1]
    arr_calcd_roots = sort_arr(symbolic_solve(eqs, [x, y]), [x, y])
    r_novar = sort_arr(symbolic_solve(eqs), [x, y])
    arr_known_roots = sort_arr([Dict(x => -1 // 2, y => 1), Dict(x => 0, y => -1), Dict(x => 0, y => 1), Dict(x => 1 // 2, y => -1)], [x, y])
    arr_known_roots = sort_arr(arr_known_roots, [x, y])
    @test check_equal(arr_calcd_roots, arr_known_roots)
    @test check_equal(r_novar, arr_known_roots)

    eqs = [x - y - z, x + y - z^2, x^2 + y^2 - 1]
    eqs_in_equation_form = [x - y ~ z, x + y - z^2 ~ 0, x^2 + y^2 ~ 1]
    arr_calcd_roots = sort_arr(symbolic_solve(eqs, [x, y, z]), [x, y, z])
    r_novar = sort_arr(symbolic_solve(eqs_in_equation_form), [x, y, z])
    r_eq = sort_arr(symbolic_solve(eqs_in_equation_form, [x, y, z]), [x, y, z])
    arr_known_roots = sort_arr(
        [
            Dict(x => 0, y => 1, z => -1), Dict(x => 1, y => 0, z => 1),
            Dict(x => (1 / 2) * (-2 - sqrt(2) * im), y => (1 / 2) * (-2 + sqrt(2) * im), z => -sqrt(2) * im),
            Dict(x => (1 / 2) * (-2 + sqrt(2) * im), y => (1 / 2) * (-2 - sqrt(2) * im), z => sqrt(2) * im),
        ], [x, y, z]
    )
    @test check_approx(arr_calcd_roots, arr_known_roots)
    @test check_approx(r_novar, arr_known_roots)
    @test check_approx(r_eq, arr_known_roots)

    eqs = [x^2, y, z]
    eqs_in_equation_form = [x^2 ~ 0, y ~ 0, z ~ 0]
    arr_calcd_roots = sort_arr(symbolic_solve(eqs, [x, y, z], dropmultiplicity = false), [x, y, z])
    r_novar = sort_arr(symbolic_solve(eqs, dropmultiplicity = false), [x, y, z])
    r_eq_novar = sort_arr(symbolic_solve(eqs_in_equation_form, dropmultiplicity = false), [x, y, z])
    arr_known_roots = sort_arr([Dict(x => 0, y => 0, z => 0), Dict(x => 0, y => 0, z => 0)], [x, y, z])
    @test check_equal(arr_calcd_roots, arr_known_roots)
    @test check_equal(r_novar, arr_known_roots)
    @test check_equal(r_eq_novar, arr_known_roots)

    eqs = [y^2 - 1, x]
    arr_calcd_roots = sort_arr(symbolic_solve(eqs, [x, y]), [x, y])
    arr_known_roots = sort_arr([Dict(y => 1 // 1, x => 0 // 1), Dict(y => -1 // 1, x => 0 // 1)], [x, y])
    @test check_equal(arr_calcd_roots, arr_known_roots)


    eqs = [x^5 + x, y]
    arr_calcd_roots = sort_arr(symbolic_solve(eqs, [x, y]), [x, y])
    arr_known_roots = sort_arr(
        [
            Dict(x => 0, y => 0), Dict(x => -(complex(-1))^(1 / 4), y => 0),
            Dict(x => (complex(-1))^(1 / 4), y => 0), Dict(x => -(complex(-1))^(3 / 4), y => 0),
            Dict(x => (complex(-1))^(3 / 4), y => 0),
        ], [x, y]
    )
    @test check_approx(arr_calcd_roots, arr_known_roots)

    @test symbolic_solve([x * y - 1, y], [x, y]) === nothing
    @test symbolic_solve([x + y + 1, x + y + 2], [x, y]) === nothing

    eqs = [
        -1 + y + z + x^2,
        -1 + x + z + y^2,
        -1 + x + y + z^2,
    ]
    arr_calcd_roots = sort_arr(symbolic_solve(eqs, [x, y, z]), [x, y, z])
    arr_known_roots = sort_arr(
        [
            Dict(z => 0, y => 1, x => 0),
            Dict(z => 1, y => 0, x => 0),
            Dict(z => 0, y => 0, x => 1),
            Dict(z => -1 + sqrt(2), y => -1 + sqrt(2), x => -1 + sqrt(2)),
            Dict(z => -1 - sqrt(2), y => -1 - sqrt(2), x => -1 - sqrt(2)),
        ], [x, y, z]
    )
    @test check_approx(arr_calcd_roots, arr_known_roots)

    # cyclic 3
    @variables z1 z2 z3
    eqs = [z1 + z2 + z3, z1 * z2 + z1 * z3 + z2 * z3, z1 * z2 * z3 - 1]
    sol = symbolic_solve(eqs, [z1, z2, z3])
    backward = [Symbolics.substitute(eqs, s) for s in sol]
    @test all(x -> all(isapprox.(eval(Symbolics.toexpr(x)), 0; atol = 1.0e-6)), backward)

    @variables x y
    eqs = [2332 // 232 * x + 2131232 * y - 1 // 343434, x + y + 1]
    sol = symbolic_solve(eqs, [x, y])
    backward = [Symbolics.substitute(eqs, s) for s in sol]
    @test all(x -> all(isapprox.(eval(Symbolics.toexpr(x)), 0; atol = 1.0e-6)), backward)

    @variables H1 H2
    eqs = [
        -288421779135875 // 1125899906842624 * H1^2 + 1963378034549373 // 562949953421312 * H1 - 4,
        -288421779135875 // 844424930131968 * H1 * H2 + 1963378034549373 // 562949953421312 * H2 - 4,
    ]
    sol = symbolic_solve(eqs, [H1, H2])
    @test length(sol) == 2
    backward = [Symbolics.substitute(eqs, s) for s in sol]
    @test all(x -> all(isapprox.(eval(Symbolics.toexpr(x)), 0; atol = 1.0e-6)), backward)
    disc = sqrt(big(2555917089509096769845824549129))
    h1_a = (big(1963378034549373) + disc) / big(288421779135875)
    h1_b = (big(1963378034549373) - disc) / big(288421779135875)
    h2_of(h1) = 4 / (1963378034549373 // 562949953421312 - 288421779135875 // 844424930131968 * h1)
    arr_known_roots = sort_arr(
        [
            Dict(H1 => h1_a, H2 => h2_of(h1_a)),
            Dict(H1 => h1_b, H2 => h2_of(h1_b)),
        ], [H1, H2],
    )
    @test check_approx(sort_arr(sol, [H1, H2]), arr_known_roots)

    @test isnothing(symbolic_solve([x * y - 1, sin(x)], [x, y]))

    @variables x y z
    boot = 10
    rng = StableRNG(42)
    function rand_eq()
        a, b, c, d, e, f = rand(rng, -10:10, 6)
        return a + b * x + c * y + d * x * y + e * x^2 + f * y^2
    end
    for i in 1:boot
        # at most 4 roots by Bézout's theorem
        eqs = [rand_eq(), rand_eq()]
        sol = symbolic_solve(eqs, [x, y])
        backward = [Symbolics.substitute(eqs, s) for s in sol]
        @test all(x -> all(isapprox.(eval(Symbolics.toexpr(x)), 0; atol = 1.0e-6)), backward)
    end

    @test isnothing(symbolic_solve([x^2, x * y, y^2], [x, y], warns = false))

    # https://github.com/JuliaSymbolics/Symbolics.jl/issues/1370
    # variables passed as a tuple dispatch to the same solver as a vector
    eqs = [x * y + 2x^2, y^2 - 1]
    arr_calcd_roots = sort_arr(symbolic_solve(eqs, (x, y)), [x, y])
    arr_known_roots = sort_arr(
        [
            Dict(x => -1 // 2, y => 1), Dict(x => 0, y => -1),
            Dict(x => 0, y => 1), Dict(x => 1 // 2, y => -1),
        ],
        [x, y]
    )
    @test check_equal(arr_calcd_roots, arr_known_roots)
    @test isequal(symbolic_solve(eqs, (x, y)), symbolic_solve(eqs, [x, y]))
    @test isequal(
        symbolic_solve([x^2 - 1, x + 1], (x,)),
        symbolic_solve([x^2 - 1, x + 1], [x])
    )
end

@testset "Empty solve variables" begin
    @variables x
    for vars in ((), [], Num[])
        @test_throws ArgumentError symbolic_solve([x - 1], vars; warns = false)
    end
end

@testset "Multivar parametric" begin
    @variables x y a
    @test isequal(value(only(symbolic_solve([x + a, a - 1], x))), -1)
    @test isequal(symbolic_solve([x - a, y + a], [x, y]), [Dict(y => -a, x => a)])
    @test isequal(symbolic_solve([x * y - a, x * y + x], [x, y]), [Dict(y => Const{SymReal}(-1), x => -a)])
    @test symbolic_solve([x * y - a, 1 ~ 3], [x, y]) === nothing

    @test isnothing(symbolic_solve([x * y - 1, sin(x)], [x, y]))

    @test isnothing(symbolic_solve([x * y - a, sin(x)], [x, y]))

    @variables t w u v
    sol = symbolic_solve([t * w - 1 ~ 4, u + v + w ~ 1], [t, w])
    @test isequal(sol, [Dict(t => -5 / (-1 // 1 + u + v), w => 1 // 1 - u - v)])

    sol = symbolic_solve([x - y, y - z], [x])
    @test isequal(sol, [z]) || isequal(sol, [y])

    sol = symbolic_solve([x - y, y - z], [x, y])
    @test isequal(sol, [Dict(x => z, y => z)])

    sol = value.(symbolic_solve([x + y - z, y - z], [x]))
    @test isequal(sol, [0])

    @variables s::Real
    @variables u_g::Real u_a::Real u_a2::Real
    @variables i_c1::Real i_r1::Real i_probe::Real
    @variables r0::Real r1::Real rinterface::Real c1::Real
    solve_vars = [u_a, u_a2, i_c1, i_r1, i_probe]
    eqs = [
        u_g - u_a - r0 * (i_c1 + i_r1 + i_probe),
        u_a - u_a2 - r1 * i_r1,
        u_a2 - rinterface * (i_c1 + i_r1),
        i_c1 - s * c1 * (u_a - u_a2),
    ]
    sol = symbolic_solve(eqs, solve_vars)
    @test sol isa AbstractVector
    @test length(sol) == 1
    @test count(v -> isequal(sol[1][v], v), solve_vars) == 1
    @test all(eq -> isequal(simplify(expand(substitute(eq, sol[1]))), 0), eqs)

    @variables b
    sol = symbolic_solve([a * x - b], [x, y])
    @test sol isa AbstractVector
    @test length(sol) == 1
    @test count(v -> isequal(sol[1][v], v), [x, y]) == 1
    @test isequal(simplify(expand(substitute(a * x - b, sol[1]))), 0)
end

@testset "Factorisation" begin
    f = 10x
    u, factors = Symbolics.factor_use_nemo(f)
    @test isequal(u, 10) && isequal(factors, [x])

    f = Symbolics.wrap(10)
    u, factors = Symbolics.factor_use_nemo(f)
    @test isequal(u, 10) && isempty(factors)

    f = x^2 - 1
    u, factors = Symbolics.factor_use_nemo(f)
    @test isequal(u, 1) && isequal(expand(u * prod(factors) - f), 0)

    f = expand((x + 1 // 3) * ((x * y)^2 + 2x * y + y^2) * (x - z))
    u, factors = Symbolics.factor_use_nemo(f)
    @test isequal(expand(u * prod(factors) - f), 0)
end


# Post Process roots #
@testset "Post Process roots" begin
    SymbolicUtils.@syms __x
    __symsqrt(x) = SymbolicUtils.term(ssqrt, x)
    term = SymbolicUtils.term
    @test Symbolics.postprocess_root(2 // 1) == 2 && Symbolics.postprocess_root(2 + 0 * im) == 2
    @test Symbolics.postprocess_root(__symsqrt(4)) == 2
    @test isequal(Symbolics.postprocess_root(__symsqrt(__x)^2), __x)


    @test isequal(Symbolics.postprocess_root(term(^, 0, __x)), 0)
    @test_broken isequal(Symbolics.postprocess_root(term(/, __x, 0)), Inf)
    @test value(Symbolics.postprocess_root(term(^, __x, 0))) == 1
    @test value(Symbolics.postprocess_root(term(^, Base.MathConstants.e, 0))) == 1
    @test value(Symbolics.postprocess_root(term(^, Base.MathConstants.pi, 1))) ≈ Base.MathConstants.pi
    @test isequal(Symbolics.postprocess_root(term(^, __x, 1)), __x)

    x = Symbolics.term(sqrt, 2)
    @test isequal(Symbolics.postprocess_root(expand((x + 1)^4)), 17 + 12x)
    @test isequal(Symbolics.postprocess_root(x^5), 4 * x)

    @test isequal(Symbolics.postprocess_root(Symbolics.term(sqrt, 9 // 4)), 3 // 2)
    @test isequal(Symbolics.postprocess_root(Symbolics.term(sqrt, -27 // 8)), im * 3 // 2 * Symbolics.term(sqrt, 3 // 2))
end


# Filter Poly # For future reference, i think @check_polynomial is not enough of a test.
@testset "Filter poly" begin
    @variables x y z c1 c2
    poly = x * sqrt(complex(-2)) + 2.23324234
    subs, filtered_poly = Symbolics.filter_poly(poly, x)
    @test Symbolics.check_polynomial(filtered_poly)

    poly = x + 2im
    subs, filtered_poly = Symbolics.filter_poly(poly, x)
    @test Symbolics.check_polynomial(filtered_poly)

    poly = im * x + Symbolics.wrap(Symbolics.term(sqrt, 2))
    subs, filtered_poly = Symbolics.filter_poly(poly, x)
    @test Symbolics.check_polynomial(filtered_poly)

    poly = (1 / im) * x + 3 * y * z
    subs, filtered_poly = Symbolics.filter_poly(poly, x)
    @test Symbolics.check_polynomial(filtered_poly)

    poly = (x + 1) * Symbolics.term(log, 3)
    subs, filtered_poly = Symbolics.filter_poly(poly, x)
    @test Symbolics.check_polynomial(filtered_poly)
end


@testset "n func occ (smart occurrence counter)" begin
    @test Symbolics.n_func_occ(x, x) == 1
    @test Symbolics.n_func_occ(log(x), x) == 1
    @test Symbolics.n_func_occ(log(x) + x, x) == 2

    # standby
    # @test Symbolics.(log(y) + x , x) == 1
    @test Symbolics.n_func_occ(log(a * x) + b, x) == 1

    @test Symbolics.n_func_occ(log(x + sin((x^2 + x) / log(x))), x) == 3
    @test Symbolics.n_func_occ(x^2 + x + x^3, x) == 1
    @test Symbolics.n_func_occ(log(x)^2 - 17, x) == 1
    @test Symbolics.n_func_occ(2^(x^2 + x) + 5^(x + 3), x) == 2

    expr = log(log(x) + log(x)) + log(log(x) + log(x)) - 11
    @test Symbolics.n_func_occ(expr, x) == 1

    # log(2) - 3log(5) + x*log(2) - x*log(5)
    expr = expand((1 + x) * Symbolics.term(log, 2) - (3 + x) * Symbolics.term(log, 5))
    @test Symbolics.n_func_occ(expr, x) == 1

    @test Symbolics.n_func_occ(sqrt(abs2(x) + y), x) == 1
    @test Symbolics.n_func_occ(abs2(x) + y, x) == 1
    @test Symbolics.n_func_occ(abs(x) + y, x) == 1
end


@testset "Isolate/Attract solve" begin
    lhs = ia_solve(a * x^b + c, x)[1]
    lhs2 = symbolic_solve(a * x^b + c, x)[1]
    rhs = Symbolics.term(^, -c.val / a.val, 1 / b.val)
    @test_broken isequal(lhs, rhs)

    @test isequal(value(symbolic_solve(2 / x, x)[1]), Inf)
    @test isequal(value(symbolic_solve(x^1.5, x)[1]), 0)

    lhs = symbolic_solve(log(a * x) - b, x)[1]
    @test isequal(Symbolics.value(substitute(lhs, Dict(a => 1, b => 1); fold = Val(true))), 1E)

    expr = x + 2
    lhs = eval.(Symbolics.toexpr.(ia_solve(expr, x)))
    lhs_solve = eval.(Symbolics.toexpr.(symbolic_solve(expr, x)))
    rhs = [-2]
    @test lhs[1] ≈ rhs[1]
    @test lhs_solve[1] ≈ rhs[1]

    expr = sqrt(log(cbrt(x^2)))
    lhs = sort_roots(eval.(Symbolics.toexpr.(ia_solve(expr, x))))
    lhs_solve = sort_roots(eval.(Symbolics.toexpr.(symbolic_solve(expr, x))))
    rhs = sort_roots([1, -1])
    @test all(isapprox.(lhs, rhs, atol = 1.0e-6))
    @test all(isapprox.(lhs_solve, rhs, atol = 1.0e-6))

    expr = log(x + 1) + log(x - 1)
    @test isapprox(eval(Symbolics.toexpr(symbolic_solve(expr, x)[1])), sqrt(2), atol = 1.0e-6)

    expr = 2^(x + 1) + 5^(x + 3)
    lhs = ComplexF64.(eval.(Symbolics.toexpr.(ia_solve(expr, x))))
    lhs_solve = eval.(Symbolics.toexpr.(symbolic_solve(expr, x)))
    rhs = [(-im * Base.MathConstants.pi - log(2) + 3log(5)) / (log(2) - log(5))]
    @test lhs[1] ≈ rhs[1] || conj(lhs[1]) ≈ rhs[1]
    @test lhs_solve[1] ≈ rhs[1] || conj(lhs_solve[1]) ≈ rhs[1]

    expr = 3 * 2^(x + 3) + 2 * 5^(x + 1)
    lhs = eval.(Symbolics.toexpr.(ia_solve(expr, x)))
    lhs_solve = eval.(Symbolics.toexpr.(symbolic_solve(expr, x)))
    rhs = [(-im * Base.MathConstants.pi + log(5) - log(12)) / (log(2) - log(5))]
    @test lhs[1] ≈ rhs[1] || lhs[1] ≈ conj(rhs[1])
    @test lhs_solve[1] ≈ rhs[1] || lhs_solve[1] ≈ conj(rhs[1])

    expr = exp(2x) * exp(x^2 + 3) + 3
    lhs = sort_roots(eval.(Symbolics.toexpr.(ia_solve(expr, x))))
    lhs_solve = sort_roots(eval.(Symbolics.toexpr.(symbolic_solve(expr, x))))
    rhs = sort_roots(
        [
            -1 + sqrt(-2 + im * Base.MathConstants.pi + log(3)),
            -1 - sqrt(-2 + im * Base.MathConstants.pi + log(3)),
        ]
    )
    @test all(lhs .≈ rhs)
    @test all(lhs_solve .≈ rhs)

    expr = x / 5 + 3x^2
    lhs = sort_roots(eval.(Symbolics.toexpr.(ia_solve(expr, x))))
    lhs_solve = sort_roots(eval.(Symbolics.toexpr.(symbolic_solve(expr, x))))
    rhs = sort_roots([0, -1 // 15])
    @test all(lhs .≈ rhs)
    @test all(lhs_solve .≈ rhs)


    expr = log(x)^2 + log(x) + 1
    lhs = sort_roots(eval.(Symbolics.toexpr.(ia_solve(expr, x))))
    lhs_solve = sort_roots(eval.(Symbolics.toexpr.(symbolic_solve(expr, x))))
    rhs = sort_roots([E^(-(complex(-1))^(1 / 3)), E^((complex(-1))^(2 / 3))])
    @test all(lhs .≈ rhs)
    @test all(lhs_solve .≈ rhs)

    expr = 2log(x^2 + 1)^2 + 3log(x^2 + 1) + 1
    lhs = sort_roots(eval.(Symbolics.toexpr.(ia_solve(expr, x))))
    lhs_solve = sort_roots(eval.(Symbolics.toexpr.(symbolic_solve(expr, x))))
    rhs = sort_roots(
        [
            -im * ssqrt(1 - 1 / E), im * ssqrt(1 - 1 / E),
            -im * ssqrt(1 - 1 / ssqrt(E)), im * ssqrt(1 - 1 / ssqrt(E)),
        ]
    )
    @test all(lhs .≈ rhs)
    @test all(lhs_solve .≈ rhs)


    # this has c1 subbed, ia_solve still needs to incl c1
    # much like sin and cos solutions (i.e. infinite solutions)
    expr = 9^(x^2 + 1) + 3^(x^2 + 1) + 2
    lhs = sort_roots(eval.(Symbolics.toexpr.(ia_solve(expr, x))))
    lhs_solve = sort_roots(eval.(Symbolics.toexpr.(symbolic_solve(expr, x))))
    rhs = sort_roots(
        [
            -ssqrt(-1 + slog(1 / 2 * (-1 - im * ssqrt(7))) / slog(3)),
            ssqrt(-1 + slog(1 / 2 * (-1 - im * ssqrt(7))) / slog(3)),
            ssqrt(-1 + slog(1 / 2 * (-1 + im * ssqrt(7))) / slog(3)),
            -ssqrt(-1 + slog(1 / 2 * (-1 + im * ssqrt(7))) / slog(3)),
        ]
    )

    @test all(lhs .≈ rhs)
    @test all(lhs_solve .≈ rhs)

    @testset "Keyword arguments" begin
        expr = sec(x^2 + 4x + 4)^3 - 3
        roots = ia_solve(expr, x)
        @test length(roots) == 6 # 2 quadratic roots * 3 roots from cbrt(3)
        @test length(Symbolics.get_variables(roots[1])) == 1
        _n = only(Symbolics.get_variables(roots[1]))
        vals = eval.(Symbolics.toexpr.(substitute.(roots, (Dict(_n => 0),))))
        @test all(x -> isapprox(value(abs(sec(x^2 + 4x + 4)^3 - 3)), 0.0, atol = 1.0e-14), vals)

        roots = ia_solve(expr, x; complex_roots = false)
        @test length(roots) == 2
        # the `n` in `θ + n * 2π`
        @test length(Symbolics.get_variables(roots[1])) == 1
        _n = only(Symbolics.get_variables(roots[1]))
        vals = eval.(Symbolics.toexpr.(substitute.(roots, (Dict(_n => 0),))))
        @test all(x -> isapprox(norm(sec(x^2 + 4x + 4)^3 - 3), 0.0, atol = 1.0e-14), vals)

        roots = ia_solve(expr, x; complex_roots = false, periodic_roots = false)
        @test length(roots) == 2
        @test length(Symbolics.get_variables(roots[1])) == 0
        @test length(Symbolics.get_variables(roots[2])) == 0
        vals = eval.(Symbolics.toexpr.(roots))
        @test all(x -> isapprox(norm(sec(x^2 + 4x + 4)^3 - 3), 0.0, atol = 1.0e-14), vals)
    end
end

@testset "Sqrt case poly" begin
    # f(x) + sqrt(g(x)) + c
    expr = x + sqrt(x + 1) - 5
    lhs_ia = ia_solve(expr, x)[1]
    lhs_att = Symbolics.attract_and_solve_sqrtpoly(expr, x)[1]
    lhs_solve = symbolic_solve(expr, x)[1]
    @test all(isequal(value(answer), 3) for answer in [lhs_ia, lhs_att, lhs_solve])

    expr = x^2 + x + sqrt(x) + 2
    lhs = sort_roots(eval.(Symbolics.toexpr.(ia_solve(expr, x))))
    lhs_solve = sort_roots(eval.(Symbolics.toexpr.(symbolic_solve(expr, x))))
    rhs = sort_roots([-0.860929555 - 1.604034315im, -0.860929555 + 1.604034315im])
    @test all(isapprox.(lhs, rhs, atol = 1.0e-6))
    @test all(isapprox.(lhs_solve, rhs, atol = 1.0e-6))
    @test all(isequal.(lhs, lhs_solve))
end

@testset "Turn to poly" begin
    @variables x
    # does not sub because these can not be solved as polys
    expr = log(x + 1)^2 + log(x) + 1
    expr, sub = Symbolics.turn_to_poly(expr, x)
    @test isequal(sub, Dict())

    expr = 2log(x)^2 + sin(x) + 1
    expr, sub = Symbolics.turn_to_poly(expr, x)
    @test isequal(sub, Dict())


    # subs and turns to polys
    expr = log(x)^2 + log(x) + 1
    expr, sub = Symbolics.turn_to_poly(expr, x)
    @test Symbolics.check_polynomial(expr)

    expr = 2log(x^2 + 1)^2 + 3log(x^2 + 1) + 1
    expr, sub = Symbolics.turn_to_poly(expr, x)
    @test Symbolics.check_polynomial(expr)

    expr = sin(x^2)^2 + 3sin(x^2) + 1
    expr, sub = Symbolics.turn_to_poly(expr, x)
    @test Symbolics.check_polynomial(expr)

    expr = 9^(x^2 + 1) + 3^(x^2 + 1) + 2
    expr, sub = Symbolics.turn_to_poly(expr, x)
    @test Symbolics.check_polynomial(expr)
end


using LambertW


#Testing

@testset "Algebraic solver tests" begin
    function correctAns(solve_roots, known_roots)
        solve_roots = sort_roots(eval.(Symbolics.toexpr.(solve_roots)))
        known_roots = sort_roots(known_roots)
        r = isapprox.(solve_roots, known_roots, atol = 1.0e-6)
        isequal(r, []) && return false
        return all(r)
    end

    #quadratics
    @test correctAns(symbolic_solve(x^2 ~ 4, x), [-2, 2])
    @test correctAns(symbolic_solve(x^2 ~ 2, x), [-sqrt(2.0), sqrt(2.0)])
    @test correctAns(symbolic_solve(x^2 ~ 32, x), [-sqrt(32.0), sqrt(32.0)])
    @test correctAns([symbolic_solve(x^3 ~ 32, x)[1]], [32.0^(1.0 / 3.0)])

    #lambert w, currently unsupported
    @test_broken correctAns(symbolic_solve(x^x ~ 2, x, warns = false), [log(2.0) / LambertW.lambertw(log(2.0))])
    @test_broken correctAns(symbolic_solve(2 * x * exp(x) ~ 3, x, warns = false), [LambertW.lambertw(3.0 / 2.0)])

    #more challenging quadratics
    @test correctAns(symbolic_solve(x + sqrt(1 + x) ~ 5, x), [3.0])
    @test correctAns(symbolic_solve(2 * x^2 - 6 * x - 7 ~ 0, x), [(3.0 / 2.0) - sqrt(23.0) / 2.0, (3.0 / 2.0) + sqrt(23.0) / 2.0])

    #functions inverses
    @test correctAns(symbolic_solve(exp(x^2) ~ 7, x), [-sqrt(log(7.0)), sqrt(log(7.0))])

    root = symbolic_solve(sin(x + 3) ~ 1 // 3, x)[1]
    var = first(Symbolics.get_variables(root))
    root = Symbolics.ssubs(root, Dict(var => 0))
    @test correctAns([root], [asin(1.0 / 3.0) - 3.0])

    # Still broken: composed sin+cos goes through attract_trig, not isolate.
    @test_broken correctAns(symbolic_solve(sin(x + 2 // 5) + cos(x + 2 // 5) ~ 1 // 2, x, warns = false), [acos(0.5 / sqrt(2.0)) + pi / 4.0 - (2.0 / 5.0)])

    #product
    @test correctAns(symbolic_solve((x^2 - 4) * (x + 1) ~ 0, x), [-2.0, -1.0, 2.0])
end

@testset "`NaN` handling in `$fn`" for fn in [ssqrt, slog, scbrt]
    x = fn(NaN)
    @test x isa Real && isnan(x)
    x = fn(NaN + NaN * im)
    @test x isa Complex && isnan(x)
end

function has_no_float_literals(expr)
    expr = Symbolics.unwrap(expr)
    expr isa AbstractFloat && return false
    if expr isa Complex
        ((real(expr) isa AbstractFloat) || (imag(expr) isa AbstractFloat)) && return false
    end
    if SymbolicUtils.iscall(expr)
        return all(has_no_float_literals, SymbolicUtils.arguments(expr))
    end
    v = value(expr)
    v isa AbstractFloat && return false
    if v isa Complex
        ((real(v) isa AbstractFloat) || (imag(v) isa AbstractFloat)) && return false
    end
    return true
end

# The single solution family of `f(x) ~ v`, evaluated at integer values of its parameter.
function solution_family(f, v, x)
    sol = only(symbolic_solve(f(x) ~ v, x, warns = false))
    n = only(filter(!isequal(Symbolics.unwrap(x)), Symbolics.get_variables(sol)))
    return sol, k -> Symbolics.symbolic_to_float(Symbolics.substitute(sol, Dict(n => k)))
end

function inverse_arguments(sol, finv)
    found = Any[]
    SymbolicUtils.query(Symbolics.unwrap(sol)) do node
        SymbolicUtils.iscall(node) && operation(node) === finv &&
            push!(found, value(only(arguments(node))))
        false
    end
    return found
end

function check_exact_periodic_solve(f, finv, v, principal, period, x)
    sol, at = solution_family(f, v, x)
    @test has_no_float_literals(sol)
    @test isempty(inverse_arguments(sol, finv))
    @test isapprox(at(0), principal; atol = 4eps(float(pi)))
    @test isapprox(at(1) - at(0), period; atol = 4eps(period))
    return
end

function check_preserved_inverse(f, finv, v, period, x)
    sol, at = solution_family(f, v, x)
    @test isequal(inverse_arguments(sol, finv), Any[v])
    @test at(0) == finv(v)
    @test isapprox(at(1) - at(0), period; atol = 4eps(period))
    return
end

@testset "Exact transcendental solve (#1842)" begin
    r2, r3 = Symbolics.ssqrt(2), Symbolics.ssqrt(3)
    s2, s3 = Symbolics.term(sqrt, 2), Symbolics.term(sqrt, 3)

    @testset "canonical sin values" begin
        @variables x
        for (v, angle) in (
                (0, 0.0), (1 // 2, pi / 6), (-1 // 2, -pi / 6), (0.5, pi / 6),
                (1, pi / 2), (-1, -pi / 2),
                (r2 / 2, pi / 4), (-r2 / 2, -pi / 4), (r3 / 2, pi / 3), (-r3 / 2, -pi / 3),
                (s2 / 2, pi / 4), (-s2 / 2, -pi / 4), (s3 / 2, pi / 3), (1 / s2, pi / 4),
                (Float32(sqrt(2) / 2), pi / 4),
            )
            check_exact_periodic_solve(sin, asin, v, angle, 2pi, x)
        end
    end

    @testset "canonical cos values" begin
        @variables x
        for (v, angle) in (
                (0, pi / 2), (1 // 2, pi / 3), (-1 // 2, 2pi / 3), (1, 0.0), (-1, 1pi),
                (r2 / 2, pi / 4), (-r2 / 2, 3pi / 4), (r3 / 2, pi / 6), (-r3 / 2, 5pi / 6),
                (s2 / 2, pi / 4), (-s2 / 2, 3pi / 4), (-s3 / 2, 5pi / 6),
            )
            check_exact_periodic_solve(cos, acos, v, angle, 2pi, x)
        end
    end

    @testset "canonical tan values" begin
        @variables x
        for (v, angle) in (
                (0, 0.0), (1, pi / 4), (-1, -pi / 4),
                (1 / r3, pi / 6), (-1 / r3, -pi / 6), (r3 / 3, pi / 6),
                (r3, pi / 3), (-r3, -pi / 3),
                (1 / s3, pi / 6), (-1 / s3, -pi / 6), (s3 / 3, pi / 6), (s3, pi / 3),
            )
            check_exact_periodic_solve(tan, atan, v, angle, 1pi, x)
        end
    end

    @testset "powers of trig functions give both canonical families" begin
        @variables x
        for (f, v, angles) in (
                (sin, 1 // 4, (-pi / 6, pi / 6)), (sin, 3 // 4, (-pi / 3, pi / 3)),
                (cos, 1 // 4, (pi / 3, 2pi / 3)), (tan, 3, (-pi / 3, pi / 3)),
                (tan, 1 // 3, (-pi / 6, pi / 6)),
            )
            sols = symbolic_solve(f(x)^2 - v, x; warns = false)
            @test all(has_no_float_literals, sols)
            principal = map(sols) do sol
                n = only(filter(!isequal(Symbolics.unwrap(x)), Symbolics.get_variables(sol)))
                Symbolics.symbolic_to_float(Symbolics.substitute(sol, Dict(n => 0)))
            end
            @test sort(principal) ≈ collect(angles)
        end
        @test_throws DomainError symbolic_solve(sin(x) - 2, x; warns = false)
    end

    @testset "non-canonical and near-canonical values keep the inverse" begin
        @variables x
        for (f, finv, v, period) in (
                (cos, acos, 1 // 3, 2pi), (sin, asin, 1 // 7, 2pi), (tan, atan, 2 // 5, 1pi),
                (cos, acos, 500000001 // 1000000000, 2pi),
                (cos, acos, -35355339 // 50000000, 2pi),
                (cos, acos, -0.707f0, 2pi),
                (sin, asin, 0.5 + 1.0e-9, 2pi),
                (cos, acos, prevfloat(1.0), 2pi),
                (tan, atan, 10^9, 1pi),
            )
            check_preserved_inverse(f, finv, v, period, x)
        end
    end

    @testset "fundamental_period is numeric" begin
        consume(p::Real) = p
        @test consume(Symbolics.fundamental_period(cos)) === 2.0 * pi
        @test consume(Symbolics.fundamental_period(tan)) === 1.0 * pi
    end

    @testset "complex roots keep their imaginary parts" begin
        @variables x
        expected = sort([imag(atan(cispi(2 / 3))), imag(atan(cispi(4 / 3)))])
        for solve in (ia_solve, symbolic_solve)
            sols = Symbolics.unwrap.(solve(tan(x)^3 - 1, x; warns = false))
            complex_sols = filter(s -> SymbolicUtils.symtype(s) <: Complex, sols)
            @test length(complex_sols) == 2
            imags = map(complex_sols) do sol
                n = only(filter(!isequal(Symbolics.unwrap(x)), Symbolics.get_variables(sol)))
                part = imag(Symbolics.wrap(sol))
                Symbolics.symbolic_to_float(Symbolics.substitute(part, Dict(n => 0)))
            end
            @test sort(imags) ≈ expected
        end
    end

    @testset "canonical float matching ignores ambient BigFloat precision" begin
        @variables x
        v_f32 = Float64(Float32(sqrt(0.5)))
        v_near = 0.7071067811921239
        for prec in (24, 32, 256)
            setprecision(BigFloat, prec) do
                check_exact_periodic_solve(sin, asin, sqrt(0.5), pi / 4, 2pi, x)
                check_exact_periodic_solve(cos, acos, sqrt(0.5), pi / 4, 2pi, x)
                check_preserved_inverse(sin, asin, v_f32, 2pi, x)
                check_preserved_inverse(cos, acos, v_near, 2pi, x)
            end
        end
        x512 = setprecision(() -> sqrt(BigFloat(0.5)), BigFloat, 512)
        perturbed = setprecision(() -> x512 + BigFloat("1e-100"), BigFloat, 512)
        setprecision(BigFloat, 256) do
            exact_term = Symbolics.term(asin, x512; type = Real)
            @test isapprox(Symbolics.symbolic_to_float(Symbolics.convert_consts(exact_term)), pi / 4; atol = 4eps(float(pi)))
            @test has_no_float_literals(Symbolics.postprocess_root(exact_term))

            # `eq.lhs - eq.rhs` evaluates `-perturbed` at ambient precision, so test the
            # matcher directly on the unrounded 512-bit value.
            pert_term = Symbolics.term(asin, perturbed; type = Real)
            @test isequal(Symbolics.convert_consts(pert_term), pert_term)
            @test isequal(inverse_arguments(Symbolics.postprocess_root(pert_term), asin), Any[perturbed])
        end
    end

    @testset "postprocess_root keeps nonzero imaginary parts" begin
        for z in (complex(1.0, eps(Float64)), ComplexF64(-sqrt(0.5), 1.0e-18))
            res = Symbolics.postprocess_root(Symbolics.term(acos, z; type = Complex{Real}))
            @test isequal(inverse_arguments(res, acos), Any[z])
            got = Symbolics.symbolic_to_float(res)
            ref = acos(z)
            @test isapprox(real(got), real(ref); rtol = 1.0e-12, atol = 0.0)
            @test isapprox(imag(got), imag(ref); rtol = 1.0e-12, atol = 0.0)
        end
        res_real = Symbolics.postprocess_root(Symbolics.term(asin, complex(0.5, 0.0); type = Complex{Real}))
        @test has_no_float_literals(res_real)
        @test isempty(inverse_arguments(res_real, asin))
        @test isapprox(Symbolics.symbolic_to_float(res_real), pi / 6; atol = 4eps(float(pi)))
    end

    @testset "convert_consts handles typemin rational without overflow" begin
        expr = Symbolics.term(atan, typemin(Int) // 1)
        @test isequal(Symbolics.convert_consts(expr), expr)
    end
end

@testset "Parameterized algebraic inverses remain differentiable" begin
    @variables x y
    # Hand-derived: d/dy (y^2) = 2y, d/dy (y^3) = 3y^2.
    sol_sqrt = only(symbolic_solve(sqrt(x) ~ y, x; warns = false))
    @test isequal(sol_sqrt, y^2)
    @test isequal(Symbolics.derivative(sol_sqrt, y), 2y)

    sol_cbrt = only(symbolic_solve(cbrt(x) ~ y, x; warns = false))
    @test isequal(sol_cbrt, y^3)
    @test isequal(Symbolics.derivative(sol_cbrt, y), 3(y^2))
end

@testset "cospi inverse expands and differentiates" begin
    @variables x y
    # Principal root is acos(y)/π; d/dy at y=0 is -1/π (period term independent of y).
    sol = only(symbolic_solve(cospi(x) ~ y, x; warns = false))
    contains_acosbypi = SymbolicUtils.query(Symbolics.unwrap(sol)) do n
        SymbolicUtils.iscall(n) && isequal(operation(n), Symbolics.acosbypi)
    end
    @test !contains_acosbypi
    deriv = Symbolics.derivative(sol, y)
    @test isapprox(
        Symbolics.symbolic_to_float(Symbolics.substitute(deriv, Dict(y => 0))),
        -1 / pi; rtol = 1.0e-14
    )
end

@testset "exact_div keeps `//` for numbers and accepts symbolics" begin
    @variables a
    # Numbers keep exact rational division; `/` there would return a float and
    # the closed-form root formulas rely on the exactness.
    @test Symbolics.exact_div(3, 8) === 3 // 8
    @test Symbolics.exact_div(3 // 4, 2) === 3 // 8
    @test Symbolics.exact_div(big(3), 8) == 3 // 8
    @test Symbolics.exact_div(1.5, 2) === 0.75

    # `//` has no method for a symbolic operand, which is the bug this replaces.
    @test_throws MethodError value(a) // 8
    @test isequal(Symbolics.exact_div(1, value(a)), 1 / value(a))
    @test isequal(Symbolics.exact_div(value(a), 2), value(a) / 2)
end

@testset "parametric cubics and quartics have closed-form roots" begin
    @variables x a A1 A4

    # Both used to throw `MethodError: no method matching //(::BigInt,
    # ::BasicSymbolic)` from the closed-form formulas in `univar.jl`.
    @test length(Symbolics.get_roots_deg3(value(a * x^3 + 2x + 1), value(x))) == 3
    @test length(Symbolics.get_roots_deg4(value(a^2 * x^4 + 1), value(x))) == 4

    for ex in [x^4 + a, a * x^4 + 1, x^4 + a * x + 1, A1^2 * x^4 + A4^2]
        roots = symbolic_solve(ex, x)
        @test roots !== nothing
        @test length(roots) == 4
    end

    # Numeric quartics are unaffected. `correctAns` above is local to its own
    # testset, so the comparison is spelled out here.
    numeric = sort_roots(eval.(Symbolics.toexpr.(symbolic_solve(x^4 - 3x^2 + 2, x))))
    expected = sort_roots([-sqrt(2.0), -1.0, 1.0, sqrt(2.0)])
    @test all(isapprox.(numeric, expected; atol = 1.0e-6))
end

@testset "integer factoring for radicands agrees with Primes" begin
    ext = Base.get_extension(Symbolics, :SymbolicsNemoExt)
    @test which(Symbolics._factor_integer, (BigInt,)).module === ext

    p, q = big(32416190071), big(32416187567)
    m89, m107 = big(2)^89 - 1, big(2)^107 - 1 # primes
    large = [
        p, p^2, p * q, 4p * q, p^2 * q, p^3 * q^2, (p * q)^2, big(2)^100, big(10)^30,
        m89, 12m89, m107 * p,
    ]
    for n in [big.(-100:1000); large; -large]
        @test Dict(Symbolics._factor_integer(n)) == Dict(Symbolics.Primes.factor(n))
    end
    @test Dict(Symbolics._factor_integer(360)) == Dict(Symbolics.Primes.factor(360))
    # small radicands skip FLINT, so compare it on them directly too
    @test Symbolics._factor_integer(big(360)) isa Symbolics.Primes.Factorization
    @test all(ext.flint_factor(big(n)) == Dict(Symbolics.Primes.factor(big(n))) for n in 2:1000)
    # too slow to cross-check with Primes
    @test Dict(Symbolics._factor_integer(m89^2)) == Dict(m89 => 2)

    root(n) = Symbolics.postprocess_root(Symbolics.term(sqrt, n))
    @test isequal(root(p^2), p)
    @test isequal(root(-p^2), im * p)
    @test isequal(root(p^2 * q), p * Symbolics.term(sqrt, q))
    @test isequal(root(p^2 // q^2), p // q)

    # a FLINT error falls back to Primes, but an interrupt propagates
    fails(_) = error("mkstemp failed")
    @test Dict(ext.factor_with_fallback(p^2 * q, fails)) == Dict(p => 2, q => 1)
    @test_throws InterruptException ext.factor_with_fallback(p, _ -> throw(InterruptException()))
    @test ext.factor_with_fallback(p^2 * q) == Dict(p => 2, q => 1)

    # `Nemo.factor` records large primes in an unsynchronised global, which is not
    # thread safe; solving must not go through it.
    if isdefined(Nemo, :big_primes)
        cached = copy(Nemo.big_primes)
        Symbolics._factor_integer(big(2)^127 - 1)
        @test Nemo.big_primes == cached
    end
end
