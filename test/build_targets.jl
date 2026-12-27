using Symbolics, Test
using Nemo: Nemo
using ReferenceTests

# The ordering of operands within commutative `+` and `*` in the generated code
# follows SymbolicUtils' argument sorting, which is benign but has changed across
# versions (e.g. `a * b` vs `b * a`). To keep these tests stable across the CI
# Julia/SymbolicUtils matrix we compare structure modulo that ordering rather than
# byte-for-byte against a reference file. This mirrors the scalar Stan/MATLAB
# tests further down, which were already converted for the same reason.
function normalize_terms(rhs)
    summands = map(strip, split(rhs, " + "))
    canonical = map(summands) do summand
        join(sort(map(strip, split(summand, " * "))), " * ")
    end
    return sort(canonical)
end

@variables t a x(t) y(t)
expr = [a * x - x * y, -3y + x * y]

# StanTarget structural test (was target_functions/1.stan)
let
    sfunc = Symbolics.build_function(expr, [x, y], [a], t, target = Symbolics.StanTarget())
    @test occursin("vector diffeqf(real t,vector internal_var___u,vector internal_var___p)", sfunc)
    @test occursin("vector[2] internal_var___du;", sfunc)
    @test occursin("return internal_var___du;", sfunc)
    m1 = match(r"internal_var___du\[1\] = (.+);", sfunc)
    m2 = match(r"internal_var___du\[2\] = (.+);", sfunc)
    @test m1 !== nothing && m2 !== nothing
    @test normalize_terms(m1[1]) ==
        normalize_terms("internal_var___p[1] * internal_var___u[1] + -1 * internal_var___u[1] * internal_var___u[2]")
    @test normalize_terms(m2[1]) ==
        normalize_terms("-3 * internal_var___u[2] + internal_var___u[1] * internal_var___u[2]")
end

# CTarget structural test (was target_functions/1.c)
let
    cfunc = Symbolics.build_function(
        expr, [x, y], [a], t, target = Symbolics.CTarget(),
        lhsname = :internal_var___du,
        rhsnames = [:internal_var___u, :internal_var___p, :t]
    )
    @test occursin("#include <math.h>", cfunc)
    @test occursin("void diffeqf(double* internal_var___du, const double* internal_var___u, const double* internal_var___p, const double t)", cfunc)
    m1 = match(r"internal_var___du\[0\] = (.+);", cfunc)
    m2 = match(r"internal_var___du\[1\] = (.+);", cfunc)
    @test m1 !== nothing && m2 !== nothing
    @test normalize_terms(m1[1]) ==
        normalize_terms("internal_var___p[0] * internal_var___u[0] + -1 * internal_var___u[0] * internal_var___u[1]")
    @test normalize_terms(m2[1]) ==
        normalize_terms("-3 * internal_var___u[1] + internal_var___u[0] * internal_var___u[1]")
end

# MATLABTarget structural test (was target_functions/1.m)
# ispublic exists from Julia 1.11.
if VERSION >= v"1.11"
    @test Base.ispublic(Symbolics, :MATLABTarget)
end

let
    mfunc = Symbolics.build_function(expr, [x, y], [a], t, target = Symbolics.MATLABTarget())
    @test occursin("diffeqf = @(internal_var___t,internal_var___u)", mfunc)
    rows = [m[1] for m in eachmatch(r"([^\[\];\n]+);", mfunc)]
    @test length(rows) == 2
    @test normalize_terms(rows[1]) ==
        normalize_terms("internal_var___p(1) * internal_var___u(1) + -1 * internal_var___u(1) * internal_var___u(2)")
    @test normalize_terms(rows[2]) ==
        normalize_terms("-3 * internal_var___u(2) + internal_var___u(1) * internal_var___u(2)")
end

@test Symbolics.build_function(
    expr, [x, y], [a], t, target = Symbolics.CTarget(),
    lhsname = :internal_var___du,
    rhsnames = [:internal_var___u, :internal_var___p, :t]
) ==
    Symbolics.build_function(
    expr, [x, y], [a], t, target = Symbolics.CTarget(),
    lhsname = :internal_var___du,
    rhsnames = [:internal_var___u, :internal_var___p, :t]
)

@test Symbolics.build_function(expr, [x, y], [a], t, target = Symbolics.StanTarget()) ==
    Symbolics.build_function(expr, [x, y], [a], t, target = Symbolics.StanTarget())

@test Symbolics.build_function(expr, [x, y], [a], t, target = Symbolics.MATLABTarget()) ==
    Symbolics.build_function(expr, [x, y], [a], t, target = Symbolics.MATLABTarget())

@test Symbolics.build_function(
    expr, [x, y], [a], t, target = Symbolics.CTarget(),
    lhsname = :internal_var___du,
    rhsnames = [:internal_var___u, :internal_var___p, :t]
) ==
    Symbolics.build_function(
    expr, vcat(x, y), [a], t, target = Symbolics.CTarget(),
    lhsname = :internal_var___du,
    rhsnames = [:internal_var___u, :internal_var___p, :t]
)

# CTarget emits C source, not Julia; expression=Val{false} must error
@test_throws ArgumentError Symbolics.build_function(
    expr, [x, y], [a], t,
    target = Symbolics.CTarget(),
    expression = Val{false}
)
let
    @variables x y z
    ∇f = Symbolics.gradient(x^2 + y^2 + z^2 + x * y + y * z + z * x, [x, y, z])
    @test_throws ArgumentError Symbolics.build_function(
        ∇f, [x, y, z],
        target = Symbolics.CTarget(),
        fname = :grad_f,
        expression = Val{false}
    )
    err = try
        Symbolics.build_function(
            ∇f, [x, y, z], target = Symbolics.CTarget(),
            expression = true
        )
        error("expected ArgumentError")
    catch e
        e
    end
    @test err isa ArgumentError
    @test occursin("Pass expression=Val{true}", err.msg)
end

@test Symbolics.build_function(expr, [x, y], [a], t, target = Symbolics.StanTarget()) ==
    Symbolics.build_function(expr, vcat(x, y), [a], t, target = Symbolics.StanTarget())

@test Symbolics.build_function(expr, [x, y], [a], t, target = Symbolics.MATLABTarget()) ==
    Symbolics.build_function(expr, vcat(x, y), [a], t, target = Symbolics.MATLABTarget())


# Matrix CTarget test
let
    @variables x[1:4] y[1:4] z[1:4]
    expression = hcat(x, y, z) # Results in [x1 y1 z1; x2 y2 z2; ...]
    variables = vcat(x, y, z) # Results in [x1, x2, x3, x4, y1, ...]
    cfunc = build_function(expression, variables; target = Symbolics.CTarget(), expression = Val{true})
    @test_reference "target_functions/matrix.c" cfunc
end

# Scalar CTarget test
let
    @variables x y t
    expression = x + y + t
    cfunc = build_function(expression, [x], [y], t; target = Symbolics.CTarget(), expression = Val{true})

    @test occursin("void diffeqf(double* du, const double* RHS1, const double* RHS2, const double RHS3)", cfunc)
    m = match(r"du\[0\] = (.+);", cfunc)
    @test m !== nothing
    terms = sort(strip.(split(m[1], "+")))
    @test terms == ["RHS1[0]", "RHS2[0]", "RHS3"]
end

# Scalar CTarget test with scalar multiplication and powers
let
    @variables x y a t
    expression = x^2 + y^-1 + sin(a)^3.5 + 2t + 1 // 1
    cfunc = build_function(expression, [x, y], [a], t; target = Symbolics.CTarget(), expression = Val{true})

    @test_reference "target_functions/scalar2.c" cfunc
end


# Safe solver functions (ssqrt/scbrt/slog) must map to their math.h names in C
# (https://github.com/JuliaSymbolics/Symbolics.jl/issues/1873)
let
    @variables y
    expression = (1 // 2) * Symbolics.term(Symbolics.ssqrt, 4y) +
        Symbolics.term(Symbolics.scbrt, y) + Symbolics.term(Symbolics.slog, y)
    cfunc = build_function([expression], y; target = Symbolics.CTarget(), expression = Val{true})

    @test occursin("sqrt(", cfunc)
    @test occursin("cbrt(", cfunc)
    @test occursin("log(", cfunc)
    @test !occursin("ssqrt", cfunc)
    @test !occursin("scbrt", cfunc)
    @test !occursin("slog", cfunc)
end

# Preserve discriminant accuracy in generated C across independent, factored, and
# translated cubic coefficients (https://github.com/JuliaSymbolics/Symbolics.jl/issues/2174).
function with_compiled_c(f, sources...)
    return mktempdir() do dir
        source = joinpath(dir, "generated.c")
        executable = joinpath(dir, "generated.exe")
        write(source, sources...)
        compiler = get(ENV, "CC", "cc")
        run(`$compiler -std=c99 -Werror=implicit-function-declaration -o $executable $source -lm`)
        f(executable)
    end
end

@testset "CTarget Cardano discriminant accuracy" begin
    @variables x a b c d p q z
    function real_cardano_root(poly, params, sample)
        return only(
            filter(Symbolics.get_roots_deg3(poly, x)) do r
                isreal(eval(Symbolics.toexpr(substitute(r, Dict(params .=> sample)))))
            end
        )
    end

    # Translated cubics: with y = x + z the substituted cubic is y^3 + p*y + 2.
    # Expanding Q^3 + R^2 cancels ~10^16 terms at z ~ 230 and loses accuracy or gives NaN.
    monic_root = real_cardano_root(x^3 + b * x^2 + c * x + d, (b, c, d), (1, 3, 2))
    @testset "translated p = $P" for (P, Z, y) in (
            (-3, 234.0, -2.0),
            (3, 231.0, cbrt(sqrt(2) - 1) - cbrt(sqrt(2) + 1)),
        )
        translated = substitute(monic_root, Dict(b => 3z, c => 3z^2 + P, d => z^3 + P * z + 2))
        code = build_function([translated], z; target = Symbolics.CTarget())
        driver = """
        #include <stdio.h>
        int main(void) {
            double r;
            diffeqf(&r, $Z);
            printf("%.17g\\n", r);
            return 0;
        }
        """
        with_compiled_c(code, driver) do executable
            r = parse(Float64, readchomp(`$executable`))
            @test isfinite(r) && isapprox(r, y - Z; rtol = sqrt(eps(Float64)))
        end
    end

    # Factored coefficient substitutions must not be expanded into cancelling cubes.
    depressed_root = real_cardano_root(x^3 + a * x + b, (a, b), (3.0, 2.0))
    @testset "factored $coefficient" for coefficient in (3 * (p - q), 3 * (q - p))
        code = build_function(
            [substitute(depressed_root, Dict(a => coefficient, b => 2))],
            p, q; target = Symbolics.CTarget()
        )
        @test !occursin("symbolics_cardano_state", code)
        driver = """
        #include <stdio.h>
        int main(void) {
            double r;
            diffeqf(&r, 1000001.0, 1000000.0);
            printf("%.17g\\n", r);
            return 0;
        }
        """
        A = Symbolics.value(substitute(coefficient, Dict(p => 1000001.0, q => 1000000.0)))
        with_compiled_c(code, driver) do executable
            r = parse(Float64, readchomp(`$executable`))
            @test isfinite(r)
            if A == 3
                @test abs(r^3 + 3r + 2) <= 32eps(Float64) * (abs(r)^3 + 3abs(r) + 2)
            else
                @test A == -3
                @test r == -2
            end
        end
    end

    # Zero-discriminant simple roots with independent coefficients.
    general_root = real_cardano_root(a * x^3 + b * x^2 + c * x + d, (a, b, c, d), (2, 1, 3, 2))
    monic_code = build_function([monic_root], b, c, d; target = Symbolics.CTarget(), fname = :monic_root)
    general_code = build_function([general_root], a, b, c, d; target = Symbolics.CTarget(), fname = :general_root)
    depressed_code = build_function([depressed_root], a, b; target = Symbolics.CTarget(), fname = :depressed_root)
    @test occursin("symbolics_cardano_state", monic_code)
    @test occursin("symbolics_cardano_state", general_code)
    @test occursin("symbolics_cardano_state", depressed_code)

    # Compile all three functions in one translation unit.
    driver = """
    #include <stdio.h>
    #include <math.h>
    int main(void) {
        double r;
        int nans = 0;
        double max_rel = 0.0;
        for (int u = -25; u <= 25; u++) {
            for (int v = -25; v <= 25; v++) {
                if (u == v) continue;
                double b = 2.0 * u + v;
                double c = (double)u * u + 2.0 * u * v;
                double d = (double)u * u * v;
                monic_root(&r, b, c, d);
                if (isnan(r)) {
                    nans++;
                } else {
                    double err = fabs(r - (-v)) / fmax(1.0, fabs((double)v));
                    if (err > max_rel) max_rel = err;
                }
            }
        }
        double r1, r2, r3, r4, r5, r6, r_large;
        monic_root(&r1, 71.0, 1675.0, 13125.0);
        monic_root(&r2, -62.0, 1225.0, -7500.0);
        general_root(&r3, 3.0, -12.0, -33.0, -18.0);
        general_root(&r4, 3.0, -7.0, 5.0, -1.0);
        depressed_root(&r5, -3.0, 2.0);
        depressed_root(&r6, -12.0, 16.0);
        general_root(&r_large, 1e60, 1e60, 1e60, 1e60);
        printf("%d %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\\n",
               nans, max_rel, r1, r2, r3, r4, r5, r6, r_large);
        general_root(&r, 0.1, -0.9, 1.5, 2.5);
        printf("%.17g\\n", r);
        depressed_root(&r, -0.38645663057131535, 0.09246965943832293);
        printf("%.17g\\n", r);
        double scale = 5.8e50;
        depressed_root(&r, (9.0 * scale) * scale, ((-10.0 * scale) * scale) * scale);
        printf("%.17g\\n", r);
        return 0;
    }
    """
    with_compiled_c(monic_code, general_code, depressed_code, driver) do executable
        vals = split(readchomp(`$executable`))
        nans = parse(Int, vals[1])
        max_rel, r1, r2, r3, r4, r5, r6, r_large, r_general, r_depressed, r_overflow = parse.(Float64, vals[2:end])
        @test nans == 0
        @test max_rel <= sqrt(eps(Float64))
        @test isapprox(r1, -21.0; rtol = sqrt(eps(Float64)))
        @test isapprox(r2, 12.0; rtol = sqrt(eps(Float64)))
        @test isapprox(r3, 6.0; rtol = sqrt(eps(Float64)))
        @test isapprox(r4, 1 / 3; rtol = sqrt(eps(Float64)))
        @test isapprox(r5, -2.0; rtol = sqrt(eps(Float64)))
        @test isapprox(r6, -4.0; rtol = sqrt(eps(Float64)))
        # Overflow fallback must keep large scaled cubics finite and accurate.
        expected_large = cbrt(-10 / 27 + sqrt(4 / 27)) + cbrt(-10 / 27 - sqrt(4 / 27)) - 1 / 3
        @test isfinite(r_large) && isapprox(r_large, expected_large; rtol = sqrt(eps(Float64)))
        @test isfinite(r_general) && isapprox(r_general, -1.0; rtol = sqrt(eps(Float64)))
        @test abs(((0.1r_general - 0.9) * r_general + 1.5) * r_general + 2.5) <= 32eps(2.5)
        @test isfinite(r_depressed) && isapprox(r_depressed, -0.7178269341759339; rtol = sqrt(eps(Float64)))
        # Scaling x^3 + 9x - 10 makes the sum of the scaled terms overflow in double.
        @test isfinite(r_overflow) && isapprox(r_overflow, 5.8e50; rtol = sqrt(eps(Float64)))
    end

    # Depressed cubic with substituted b = 2 keeps the common denominator (27 + (p-q)^3) / 27.
    dep_sub = substitute(depressed_root, Dict(a => p - q, b => 2))
    dep_sub_code = build_function([dep_sub], p, q; target = Symbolics.CTarget())
    @test occursin("symbolics_cardano_state", dep_sub_code)
    dep_sub_driver = """
    #include <stdio.h>
    int main(void) {
        double r;
        diffeqf(&r, 1000000.0, 1000003.0);
        printf("%.17g\\n", r);
        return 0;
    }
    """
    with_compiled_c(dep_sub_code, dep_sub_driver) do executable
        r = parse(Float64, readchomp(`$executable`))
        @test isfinite(r) && isapprox(r, -2.0; rtol = sqrt(eps(Float64)))
    end
end

@testset "CTarget nested Cardano radicals" begin
    @variables x
    radical(x) = Num(Symbolics.ssqrt(1 + (1 // 27) * x^3))
    nested(depth) = foldl((r, _) -> radical(r), 1:depth; init = x)
    shallow = build_function(nested(4), x; target = Symbolics.CTarget())
    deep = build_function(nested(10), x; target = Symbolics.CTarget())
    @test ncodeunits(deep) <= 3 * ncodeunits(shallow)
    driver = """
    #include <stdio.h>
    int main(void) {
        double r;
        diffeqf(&r, 0.5);
        printf("%.17g\\n", r);
        return 0;
    }
    """
    with_compiled_c(shallow, driver) do executable
        expected = foldl((r, _) -> sqrt(1 + r^3 / 27), 1:4; init = 0.5)
        @test parse(Float64, readchomp(`$executable`)) ≈ expected
    end
end

cardano_test_coefficient(y) = y
@register_symbolic cardano_test_coefficient(y)

@testset "CTarget Cardano callbacks" begin
    @variables z a x y
    root = first(symbolic_solve(z^3 + a * z + x, z))
    code = build_function(
        [substitute(root, Dict(a => cardano_test_coefficient(y)))], x, y;
        target = Symbolics.CTarget()
    )
    callback = """
    static int calls;
    static double step;
    static double cardano_test_coefficient(double y) {
        return y + step * calls++;
    }
    """
    driver = """
    #include <stdio.h>
    int main(void) {
        double r;
        diffeqf(&r, 2.0, 1.0);
        printf("%.17g %d\\n", r, calls);
        calls = 0;
        step = 0.25;
        diffeqf(&r, 2.0, 1.0);
        printf("%.17g %d\\n", r, calls);
        return 0;
    }
    """
    with_compiled_c(callback, code, driver) do executable
        pure, pure_calls, stateful, stateful_calls = parse.(Float64, split(readchomp(`$executable`)))
        @test pure ≈ -1.0
        @test pure_calls == 2
        branch(a, sign) = cbrt(-1 + sign * sqrt(1 + a^3 / 27))
        expected = (
            branch(1.0, 1) + branch(1.25, -1),
            branch(1.25, 1) + branch(1.0, -1),
        )
        @test any(r -> stateful ≈ r, expected)
        @test stateful_calls == 2
    end
end

symbolics_cardano_0(x) = 2x
@register_symbolic symbolics_cardano_0(x)

@testset "CTarget Cardano helper names" begin
    @variables x
    radical = Num(Symbolics.ssqrt(1 + (1 // 27) * x^3))
    named = build_function(
        radical, x; target = Symbolics.CTarget(), fname = :symbolics_cardano_disc
    )
    default = build_function(
        radical, x; target = Symbolics.CTarget(),
        lhsname = :symbolics_cardano_disc_0_diffeqf, rhsnames = [:symbolics_cardano_disc_1_diffeqf]
    )
    combined = build_function(radical, x; target = Symbolics.CTarget(), fname = :foo)
    collision = build_function(
        3x, x; target = Symbolics.CTarget(), fname = :symbolics_cardano_disc_0_foo
    )
    callback_collision = build_function(
        radical + symbolics_cardano_0(x), x; target = Symbolics.CTarget(), fname = :callback_collision
    )
    callback = """
    static double symbolics_cardano_0(double x) {
        return 2.0 * x;
    }
    """
    driver = """
    #include <stdio.h>
    int main(void) {
        double r1, r2, r3, r4, r5;
        symbolics_cardano_disc(&r1, 3.0);
        diffeqf(&r2, 3.0);
        foo(&r3, 3.0);
        symbolics_cardano_disc_0_foo(&r4, 3.0);
        callback_collision(&r5, 3.0);
        printf("%.17g %.17g %.17g %.17g %.17g\\n", r1, r2, r3, r4, r5);
        return 0;
    }
    """
    with_compiled_c(callback, named, default, combined, collision, callback_collision, driver) do executable
        r1, r2, r3, r4, r5 = parse.(Float64, split(readchomp(`$executable`)))
        @test r1 ≈ sqrt(2)
        @test r2 ≈ sqrt(2)
        @test r3 ≈ sqrt(2)
        @test r4 ≈ 9
        @test r5 ≈ sqrt(2) + 6
    end
end

# Matrix StanTarget test
let
    @variables x[1:4] y[1:4] z[1:4]
    expression = hcat(x, y, z) # Results in [x1 y1 z1; x2 y2 z2; ...]
    variables = vcat(x, y, z) # Results in [x1, x2, x3, x4, y1, ...]
    sfunc = build_function(expression, vcat(x, y), z, []; target = Symbolics.StanTarget(), expression = Val{true})

    @test_reference "target_functions/matrix.stan" sfunc
end

# Scalar StanTarget test
let
    @variables t x(t) y(t) z(t)
    expression = x + y + z
    sfunc = build_function(expression, vcat(x, y), [z], t; target = Symbolics.StanTarget(), expression = Val{true})

    # Term ordering in additions depends on hash-based sorting which is
    # non-deterministic across Julia processes, so we check structurally
    # rather than using an exact reference file.
    @test occursin("vector diffeqf(real t,vector internal_var___u,vector internal_var___p)", sfunc)
    @test occursin("vector[1] internal_var___du;", sfunc)
    @test occursin("return internal_var___du;", sfunc)
    # Check that the RHS contains exactly the expected terms
    m = match(r"internal_var___du\[1\] = (.+);", sfunc)
    @test m !== nothing
    terms = sort(strip.(split(m[1], "+")))
    @test terms == ["internal_var___p[1]", "internal_var___u[1]", "internal_var___u[2]"]
end

# Matrix MATLABTarget test
let
    @variables x[1:4] y[1:4] z[1:4]
    expression = hcat(x, y, z) # Results in [x1 y1 z1; x2 y2 z2; ...]
    variables = vcat(x, y, z) # Results in [x1, x2, x3, x4, y1, ...]
    mfunc = build_function(expression, vcat(x, y, z); target = Symbolics.MATLABTarget(), expression = Val{true})

    @test_reference "target_functions/matrix.m" mfunc
end

# Scalar MATLABTarget test
let
    @variables x y z
    expression = x + y + z
    mfunc = build_function(expression, vcat(x, y, z); target = Symbolics.MATLABTarget(), expression = Val{true})

    @test occursin("diffeqf = @(internal_var___t,internal_var___u)", mfunc)
    m = match(r"\[\s*(.+);", mfunc)
    @test m !== nothing
    terms = sort(strip.(split(m[1], "+")))
    @test terms == ["internal_var___u(1)", "internal_var___u(2)", "internal_var___u(3)"]
end
