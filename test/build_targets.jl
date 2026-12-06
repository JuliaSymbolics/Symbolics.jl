using Symbolics, Test
using ReferenceTests
using Nemo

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
expr = [a*x - x*y,-3y + x*y]

# StanTarget structural test (was target_functions/1.stan)
let
    sfunc = Symbolics.build_function(expr,[x,y],[a],t,target = Symbolics.StanTarget())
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
    cfunc = Symbolics.build_function(expr,[x,y],[a],t,target = Symbolics.CTarget(),
                                     lhsname=:internal_var___du,
                                     rhsnames=[:internal_var___u,:internal_var___p,:t])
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
    mfunc = Symbolics.build_function(expr,[x,y],[a],t,target = Symbolics.MATLABTarget())
    @test occursin("diffeqf = @(internal_var___t,internal_var___u)", mfunc)
    rows = [m[1] for m in eachmatch(r"([^\[\];\n]+);", mfunc)]
    @test length(rows) == 2
    @test normalize_terms(rows[1]) ==
        normalize_terms("internal_var___p(1) * internal_var___u(1) + -1 * internal_var___u(1) * internal_var___u(2)")
    @test normalize_terms(rows[2]) ==
        normalize_terms("-3 * internal_var___u(2) + internal_var___u(1) * internal_var___u(2)")
end

@test Symbolics.build_function(expr,[x,y],[a],t,target = Symbolics.CTarget(),
                                     lhsname=:internal_var___du,
                                     rhsnames=[:internal_var___u,:internal_var___p,:t]) ==
    Symbolics.build_function(expr,[x,y],[a],t,target = Symbolics.CTarget(),
                                   lhsname=:internal_var___du,
                                   rhsnames=[:internal_var___u,:internal_var___p,:t])

@test Symbolics.build_function(expr,[x,y],[a],t,target = Symbolics.StanTarget()) ==
      Symbolics.build_function(expr,[x,y],[a],t,target = Symbolics.StanTarget())

@test Symbolics.build_function(expr,[x,y],[a],t,target = Symbolics.MATLABTarget()) ==
      Symbolics.build_function(expr,[x,y],[a],t,target = Symbolics.MATLABTarget())

@test Symbolics.build_function(expr,[x,y],[a],t,target = Symbolics.CTarget(),
                                     lhsname=:internal_var___du,
                                     rhsnames=[:internal_var___u,:internal_var___p,:t]) ==
      Symbolics.build_function(expr,vcat(x,y),[a],t,target = Symbolics.CTarget(),
                                     lhsname=:internal_var___du,
                                     rhsnames=[:internal_var___u,:internal_var___p,:t])

# CTarget emits C source, not Julia; expression=Val{false} must error
@test_throws ArgumentError Symbolics.build_function(expr, [x, y], [a], t,
                                                    target = Symbolics.CTarget(),
                                                    expression = Val{false})
let
    @variables x y z
    ∇f = Symbolics.gradient(x^2 + y^2 + z^2 + x*y + y*z + z*x, [x, y, z])
    @test_throws ArgumentError Symbolics.build_function(∇f, [x, y, z],
                                                        target = Symbolics.CTarget(),
                                                        fname = :grad_f,
                                                        expression = Val{false})
    err = try
        Symbolics.build_function(∇f, [x, y, z], target = Symbolics.CTarget(),
                                 expression = true)
        error("expected ArgumentError")
    catch e
        e
    end
    @test err isa ArgumentError
    @test occursin("Pass expression=Val{true}", err.msg)
end

@test Symbolics.build_function(expr,[x,y],[a],t,target = Symbolics.StanTarget()) ==
      Symbolics.build_function(expr,vcat(x,y),[a],t,target = Symbolics.StanTarget())

@test Symbolics.build_function(expr,[x,y],[a],t,target = Symbolics.MATLABTarget()) ==
      Symbolics.build_function(expr,vcat(x,y),[a],t,target = Symbolics.MATLABTarget())


# Matrix CTarget test
let
    @variables x[1:4] y[1:4] z[1:4]
    expression = hcat(x,y,z) # Results in [x1 y1 z1; x2 y2 z2; ...]
    variables  = vcat(x,y,z) # Results in [x1, x2, x3, x4, y1, ...]
    cfunc      = build_function(expression, variables; target = Symbolics.CTarget(), expression = Val{true})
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
    expression = x^2 + y^-1 + sin(a)^3.5 + 2t + 1//1
    cfunc = build_function(expression, [x, y], [a], t; target = Symbolics.CTarget(), expression = Val{true})

    @test_reference "target_functions/scalar2.c" cfunc
end


# Safe solver functions (ssqrt/scbrt/slog) must map to their math.h names in C
# (https://github.com/JuliaSymbolics/Symbolics.jl/issues/1873)
let
    @variables y
    expression = (1//2) * Symbolics.term(Symbolics.ssqrt, 4y) +
                 Symbolics.term(Symbolics.scbrt, y) + Symbolics.term(Symbolics.slog, y)
    cfunc = build_function([expression], y; target = Symbolics.CTarget(), expression = Val{true})

    @test occursin("sqrt(", cfunc)
    @test occursin("cbrt(", cfunc)
    @test occursin("log(", cfunc)
    @test !occursin("ssqrt", cfunc)
    @test !occursin("scbrt", cfunc)
    @test !occursin("slog", cfunc)
end

cardano_cbrt(a, b, c) = a + b + c
@register_symbolic cardano_cbrt(a, b, c)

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

safe_if(a, b) = a > 0 ? 42.0 : b
cubic_coefficient(a) = a
@register_symbolic safe_if(a, b)
@register_symbolic cubic_coefficient(a)

@testset "CTarget guarded Cardano root" begin
    @variables x a b
    root = only(
        filter(symbolic_solve(x^3 + b * x + 1, x)) do r
            isreal(eval(Symbolics.toexpr(substitute(r, Dict(b => 3.0)))))
        end
    )
    guarded = safe_if(a, substitute(root, Dict(b => cubic_coefficient(a))))
    code = build_function([guarded], a; target = Symbolics.CTarget())
    external = """
    #define safe_if(a, b) ((a) > 0 ? 42.0 : (b))
    static int calls = 0;
    static double cubic_coefficient(double a) {
        ++calls;
        return a;
    }
    """
    driver = """
    #include <stdio.h>
    int main(void) {
        double r;
        diffeqf(&r, 3.0);
        printf("%.17g %d\\n", r, calls);
        return 0;
    }
    """
    with_compiled_c(external, code, driver) do executable
        result, calls = split(readchomp(`$executable`))
        @test parse(Float64, result) == 42
        @test parse(Int, calls) == 0
    end
end

@testset "CTarget unrelated cardano_cbrt operation" begin
    @variables a
    code = build_function([cardano_cbrt(a, 1, 2)], a; target = Symbolics.CTarget())
    external = "static double cardano_cbrt(double a, double b, double c) { return a + b + c; }\n"
    driver = """
    #include <stdio.h>
    int main(void) {
        double r;
        diffeqf(&r, 3.0);
        printf("%.17g\\n", r);
        return 0;
    }
    """
    with_compiled_c(external, code, driver) do executable
        @test parse(Float64, readchomp(`$executable`)) == 6
    end
end

symbolics_cardano_1(a) = a + 3
@register_symbolic symbolics_cardano_1(a)

@testset "CTarget parametric cubic roots" begin
    @variables x a
    function realroot(p)
        return only(
            filter(symbolic_solve(p, x)) do r
                isreal(eval(Symbolics.toexpr(substitute(r, Dict(a => 3.0)))))
            end
        )
    end
    first_code = build_function(
        [realroot(x^3 + a * x + 1), symbolics_cardano_1(a)], a;
        target = Symbolics.CTarget(), fname = :cubic_root,
        rhsnames = [:symbolics_cardano_2], lhsname = :symbolics_cardano_3
    )
    second_code = build_function(
        [realroot(x^3 + a * x + 2)], a; target = Symbolics.CTarget(), fname = :symbolics_cardano_cbrt
    )
    external = "static double symbolics_cardano_1(double a) { return a + 3; }\n"
    driver = """
    #include <stdio.h>
    #include <stdlib.h>
    int main(int argc, char **argv) {
        double r[2];
        double a = strtod(argv[1], NULL);
        if (argc == 2) {
            cubic_root(r, a);
            printf("%.17g %.17g\\n", r[0], r[1]);
        } else {
            symbolics_cardano_cbrt(r, a);
            printf("%.17g\\n", r[0]);
        }
        return 0;
    }
    """
    with_compiled_c(external, first_code, second_code, driver) do executable
        for A in (3.0, 7.0)
            r, value = parse.(Float64, split(readchomp(`$executable $A`)))
            @test abs(r^3 + A * r + 1) < 1.0e-12
            @test value == A + 3
            r = parse(Float64, readchomp(`$executable $A boundary`))
            @test abs(r^3 + A * r + 2) < 1.0e-12
        end
        @test parse(Float64, readchomp(`$executable -3.0 boundary`)) == -2
    end
end

@testset "CTarget Cardano identifier collisions" begin
    @variables x a b
    realroot(p, coefficients) = only(
        filter(symbolic_solve(p, x)) do r
            isreal(eval(Symbolics.toexpr(substitute(r, coefficients))))
        end
    )

    @testset "External constant" begin
        symbol = only(@variables symbolics_cardano_1)
        root = realroot(x^3 + a * x + 1, Dict(a => 3.0))
        code = build_function([root, symbol], a; target = Symbolics.CTarget())
        external = "static const double symbolics_cardano_1 = 42;\n"
        driver = """
        #include <stdio.h>
        int main(void) {
            double r[2];
            diffeqf(r, 3.0);
            printf("%.17g %.17g\\n", r[0], r[1]);
            return 0;
        }
        """
        with_compiled_c(external, code, driver) do executable
            r, constant = parse.(Float64, split(readchomp(`$executable`)))
            @test abs(r^3 + 3r + 1) < 1.0e-12
            @test constant == 42
        end
    end

    @variables c
    cubic = (x^3 + a * x + b, [a, b], [3.0, 2.0], (2.0, 3.0, 0.0, 1.0))
    general = (x^3 + a * x^2 + b * x + c, [a, b, c], [1.0, 3.0, 2.0], (2.0, 3.0, 1.0, 1.0))
    no_linear = (x^3 + a * x^2 + b, [a, b], [1.0, 3.0], (3.0, 0.0, 1.0, 1.0))
    @testset "parameters $rhsnames" for ((p, params, values, coefficients), rhsnames) in (
            (cubic, [:fabs, :constant]),
            (cubic, [:pow, :constant]),
            (general, [:pow, :linear, :constant]),
            (no_linear, [:pow, :constant]),
        )
        root = realroot(p, Dict(params .=> values))
        code = build_function([root], params...; target = Symbolics.CTarget(), rhsnames)
        driver = """
        #include <stdio.h>
        int main(void) {
            double r;
            diffeqf(&r, $(join(values, ", ")));
            printf("%.17g\\n", r);
            return 0;
        }
        """
        with_compiled_c(code, driver) do executable
            r = parse(Float64, readchomp(`$executable`))
            @test abs(evalpoly(r, coefficients)) <= 32eps(Float64) * evalpoly(abs(r), coefficients)
        end
    end
end

@testset "CTarget substituted Cardano coefficient" begin
    @variables x a p q
    root = only(
        filter(symbolic_solve(x^3 + a * x + 1, x)) do r
            isreal(eval(Symbolics.toexpr(substitute(r, Dict(a => 3.0)))))
        end
    )
    @testset "$coefficient" for (coefficient, inputs, A) in (
            (p - q, (1000003.0, 1000000.0), 3.0),
            (p^q, (2.0, 3.0), 8.0),
            ((1 + p)^q, (1.0, 3.0), 8.0),
            (p^sin(q), (8.0, π / 2), 8.0),
        )
        code = build_function([substitute(root, Dict(a => coefficient))], p, q; target = Symbolics.CTarget())
        driver = """
        #include <stdio.h>
        int main(void) {
            double r;
            diffeqf(&r, $(join(inputs, ", ")));
            printf("%.17g\\n", r);
            return 0;
        }
        """
        with_compiled_c(code, driver) do executable
            r = parse(Float64, readchomp(`$executable`))
            @test abs(r^3 + A * r + 1) <= 32eps(Float64) * (abs(r)^3 + A * abs(r) + 1)
        end
    end
end

@testset "CTarget factored Cardano coefficient" begin
    @variables x a b p q
    root = only(
        filter(symbolic_solve(x^3 + a * x + b, x)) do r
            isreal(eval(Symbolics.toexpr(substitute(r, Dict(a => 3.0, b => 2.0)))))
        end
    )
    inputs = (1000001.0, 1000000.0)
    @testset "$coefficient" for coefficient in (3 * (p - q), 3 * (q - p))
        code = build_function(
            [substitute(root, Dict(a => coefficient, b => 2))], p, q; target = Symbolics.CTarget()
        )
        driver = """
        #include <stdio.h>
        int main(void) {
            double r;
            diffeqf(&r, $(join(inputs, ", ")));
            printf("%.17g\\n", r);
            return 0;
        }
        """
        A = Symbolics.value(substitute(coefficient, Dict(p => inputs[1], q => inputs[2])))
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
end

@testset "CTarget Cardano zero discriminant" begin
    @variables x a b c d
    @testset "$polynomial" for (polynomial, parameters, sample, cases) in (
            (
                a * x^3 + b * x^2 + c * x + d, (a, b, c, d), (2, 1, 3, 2),
                (((3.0, -12.0, -33.0, -18.0), 6.0),),
            ),
            (
                x^3 + b * x^2 + c * x + d, (b, c, d), (1, 3, 2),
                (((2.0, -15.0, -36.0), 4.0), ((5.0, 8.0, 4.0), -1.0)),
            ),
        )
        root = only(
            filter(symbolic_solve(polynomial, x)) do r
                isreal(eval(Symbolics.toexpr(substitute(r, Dict(parameters .=> sample)))))
            end
        )
        code = build_function([root], parameters...; target = Symbolics.CTarget())
        calls = join(["diffeqf(&r, $(join(inputs, ", "))); printf(\"%.17g\\n\", r);" for (inputs, _) in cases], "\n")
        driver = """
        #include <stdio.h>
        int main(void) {
            double r;
            $calls
            return 0;
        }
        """
        with_compiled_c(code, driver) do executable
            actual = parse.(Float64, split(readchomp(`$executable`)))
            for (r, (_, expected)) in zip(actual, cases)
                @test isfinite(r) && isapprox(r, expected; rtol = sqrt(eps(Float64)))
            end
        end
    end
end

@testset "CTarget translated Cardano coefficients" begin
    @variables x b c d z
    root = only(
        filter(symbolic_solve(x^3 + b * x^2 + c * x + d, x)) do r
            isreal(eval(Symbolics.toexpr(substitute(r, Dict(b => 1, c => 3, d => 2)))))
        end
    )
    # With y = x + z the substituted cubic is y^3 + p*y + 2.
    @testset "p = $p" for (p, Z, y) in (
            (-3, 234.0, -2.0),
            (3, 231.0, cbrt(sqrt(2) - 1) - cbrt(sqrt(2) + 1)),
        )
        translated = substitute(root, Dict(b => 3z, c => 3z^2 + p, d => z^3 + p * z + 2))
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
end

@testset "CTarget Cardano functions in one translation unit" begin
    @variables x a
    function code(p, fname)
        root = only(
            filter(symbolic_solve(p, x)) do r
                isreal(eval(Symbolics.toexpr(substitute(r, Dict(a => 3.0)))))
            end
        )
        build_function([root], a; target = Symbolics.CTarget(), fname)
    end
    first_code = code(x^3 + a * x + 1, :first)
    second_code = code(x^3 + a * x + 2, :symbolics_cardano_cbrt_first_0)
    driver = """
    #include <stdio.h>
    int main(void) {
        double r, s;
        first(&r, 3.0);
        symbolics_cardano_cbrt_first_0(&s, 3.0);
        printf("%.17g %.17g\\n", r, s);
        return 0;
    }
    """
    with_compiled_c(first_code, second_code, driver) do executable
        r, s = parse.(Float64, split(readchomp(`$executable`)))
        @test abs(r^3 + 3r + 1) < 1.0e-12
        @test abs(s^3 + 3s + 2) < 1.0e-12
    end
end

@testset "CTarget Cardano radicals and root derivatives" begin
    @variables x a b
    radical(k) = Symbolics.cardano_cbrt(a, b, k)
    root = only(
        filter(symbolic_solve(x^3 + a * x + b, x)) do r
            isreal(eval(Symbolics.toexpr(substitute(r, Dict(a => 3.0, b => 2.0)))))
        end
    )
    droot = [expand_derivatives(Differential(v)(root)) for v in (a, b)]
    nested = Symbolics.cardano_root(radical(1), b)
    code = build_function(
        [radical(1), radical(2), droot..., nested], a, b; target = Symbolics.CTarget()
    )
    driver = """
    #include <stdio.h>
    #include <stdlib.h>
    int main(int argc, char **argv) {
        double r[5];
        diffeqf(r, strtod(argv[1], NULL), strtod(argv[2], NULL));
        for (int i = 0; i < 5; i++)
            printf("%.17g ", r[i]);
        return 0;
    }
    """
    with_compiled_c(code, driver) do executable
        run_c(A, B) = parse.(Float64, split(readchomp(`$executable $A $B`)))
        for (A, B) in ((3.0, 2.0), (3.0, -2.0), (-1.0, 4.0))
            S, T = Symbolics.cardano_cbrt.(A, B, (1, 2))
            r = run_c(A, B)
            @test r[1:2] ≈ [S, T]
            y = r[5]
            @test abs(y^3 + 3 * S * y - 2B) < 1.0e-12
        end
        @test run_c(-3.0, 2.0)[3:4] ≈ [2 / 9, -1 / 9] rtol = 1.0e-14
    end
end

# Matrix StanTarget test
let
    @variables x[1:4] y[1:4] z[1:4]
    expression = hcat(x,y,z) # Results in [x1 y1 z1; x2 y2 z2; ...]
    variables  = vcat(x,y,z) # Results in [x1, x2, x3, x4, y1, ...]
    sfunc      = build_function(expression, vcat(x,y), z, []; target = Symbolics.StanTarget(), expression = Val{true})

    @test_reference "target_functions/matrix.stan" sfunc
end

# Scalar StanTarget test
let
    @variables t x(t) y(t) z(t)
    expression = x + y + z
    sfunc = build_function(expression, vcat(x,y), [z], t; target = Symbolics.StanTarget(), expression = Val{true})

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
    expression = hcat(x,y,z) # Results in [x1 y1 z1; x2 y2 z2; ...]
    variables  = vcat(x,y,z) # Results in [x1, x2, x3, x4, y1, ...]
    mfunc      = build_function(expression, vcat(x,y,z); target = Symbolics.MATLABTarget(), expression = Val{true})

    @test_reference "target_functions/matrix.m" mfunc
end

# Scalar MATLABTarget test
let
    @variables x y z
    expression = x + y + z
    mfunc = build_function(expression, vcat(x,y,z); target = Symbolics.MATLABTarget(), expression = Val{true})

    @test occursin("diffeqf = @(internal_var___t,internal_var___u)", mfunc)
    m = match(r"\[\s*(.+);", mfunc)
    @test m !== nothing
    terms = sort(strip.(split(m[1], "+")))
    @test terms == ["internal_var___u(1)", "internal_var___u(2)", "internal_var___u(3)"]
end
