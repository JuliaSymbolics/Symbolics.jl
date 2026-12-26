using Symbolics, Test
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

@testset "Scalar and vector CNum across CTarget, MATLABTarget, and StanTarget" begin
    @variables z::Complex w::Complex x y t I

    # CTarget scalar and vector CNum
    c_sc = build_function(z^2 + im * x + real(z) + imag(w), [z, w], x; target = Symbolics.CTarget())
    @test occursin("#include <math.h>", c_sc)
    @test occursin("#include <complex.h>", c_sc)
    @test occursin("#include <tgmath.h>", c_sc)
    @test occursin("#undef I", c_sc)
    @test occursin("void diffeqf(double _Complex* du, const double _Complex* RHS1, const double RHS2)", c_sc)
    @test occursin("creal(", c_sc)
    @test occursin("cimag(", c_sc)
    @test occursin("((double _Complex)_Complex_I)", c_sc)
    @test !occursin(r"\d+im\b", c_sc)

    c_vec = build_function(CNum[z + (2 - 3im) * x, conj(z)], [z], x; target = Symbolics.CTarget())
    @test occursin("double _Complex* du", c_vec)
    @test occursin("((double _Complex)_Complex_I) * 3", c_vec)
    @test occursin("conj(", c_vec)
    @test !occursin(r"\d+im\b", c_vec)

    # Real output from complex input keeps `double* du` while typing input `double _Complex*`
    c_re = build_function(real(z), [z]; target = Symbolics.CTarget())
    @test occursin("void diffeqf(double* du, const double _Complex* RHS1)", c_re)
    @test occursin("#include <complex.h>", c_re)
    @test occursin("#undef I", c_re)

    # Real input and real output with complex subexpression still emits complex headers
    c_sub = build_function(real(exp(im * x)), x; target = Symbolics.CTarget())
    @test occursin("void diffeqf(double* du, const double RHS1)", c_sub)
    @test occursin("#include <complex.h>", c_sub)
    @test occursin("#include <tgmath.h>", c_sub)
    @test occursin("#undef I", c_sub)
    @test occursin("((double _Complex)_Complex_I)", c_sub)

    # User variable named `I` does not collide with C99 `<complex.h>` macro `I`
    c_ivar = build_function(z + (2 - 3im) * I, [z], I; target = Symbolics.CTarget(), rhsnames = [:z, :I])
    @test occursin("#undef I", c_ivar)
    @test occursin("const double I)", c_ivar)
    @test occursin("((double _Complex)_Complex_I) * 3", c_ivar)

    # CTarget lowers abs, angle, abs2, and cis
    c_ops = build_function([abs(z) + angle(z) + abs2(z) + abs(x), real(cis(x))], [z], x; target = Symbolics.CTarget())
    @test occursin("fabs(", c_ops)
    @test occursin("carg(", c_ops)
    @test occursin("_sym_abs2(", c_ops)
    @test occursin("static inline double _sym_abs2(double _Complex z)", c_ops)
    @test occursin("exp(((double _Complex)_Complex_I) * RHS2)", c_ops)
    @test !occursin(r"\babs2\(", c_ops)
    @test !occursin("angle(", c_ops)
    @test !occursin("cis(", c_ops)

    # Real-only abs2 emits a real helper without complex headers
    c_abs2_real = build_function(abs2(x), x; target = Symbolics.CTarget())
    @test occursin("static inline double _sym_abs2(double x)", c_abs2_real)
    @test !occursin("#include <complex.h>", c_abs2_real)

    # MATLABTarget scalar, vector CNum, abs2, and cis
    m_sc = build_function(z + (2 + 3im) * x, [z], x; target = Symbolics.MATLABTarget())
    @test occursin("diffeqf = @(internal_var___t,internal_var___u)", m_sc)
    @test occursin("complex(2, 3)", m_sc)
    @test !occursin("im", m_sc)

    m_vec = build_function(CNum[z + im * x, conj(z)], [z], x; target = Symbolics.MATLABTarget())
    @test occursin("complex(0, 1)", m_vec)
    @test !occursin("im", m_vec)

    m_ops = build_function(abs2(z) + cis(x), [z], x; target = Symbolics.MATLABTarget())
    @test occursin("abs(internal_var___u(1)) ^ 2", m_ops)
    @test occursin("exp(1i * internal_var___p)", m_ops)
    @test !occursin("abs2", m_ops)
    @test !occursin("cis", m_ops)
    @test !occursin("im", m_ops)

    # StanTarget explicitly rejects complex expressions and variables
    @test_throws ArgumentError build_function(z + x, [z], [x], t; target = Symbolics.StanTarget())
    @test_throws ArgumentError build_function(CNum[z + x], [z], [x], t; target = Symbolics.StanTarget())
    @test_throws ArgumentError build_function(real(exp(im * x)), [x], [y], t; target = Symbolics.StanTarget())

    # General Number-typed variables (CNum with symtype === Number)
    @variables n::Number
    c_num_re = build_function(real(n), n; target = Symbolics.CTarget())
    @test occursin("#include <complex.h>", c_num_re)
    @test occursin("#include <tgmath.h>", c_num_re)
    @test occursin("#undef I", c_num_re)
    @test occursin("void diffeqf(double* du, const double _Complex RHS1)", c_num_re)
    @test occursin("creal(RHS1)", c_num_re)

    c_num_add = build_function(n + x, n, x; target = Symbolics.CTarget())
    @test occursin("void diffeqf(double _Complex* du, const double _Complex RHS1, const double RHS2)", c_num_add)
    @test_throws ArgumentError build_function(real(n), [n], [x], t; target = Symbolics.StanTarget())
    @test_throws ArgumentError build_function(n + x, [n], [x], t; target = Symbolics.StanTarget())

    # Scalar Complex{Num} dispatch and complex(...) lowering across C, MATLAB, and Stan
    c_cplx = build_function(Complex(x, y), x, y; target = Symbolics.CTarget())
    @test occursin("#include <complex.h>", c_cplx)
    @test occursin("#include <tgmath.h>", c_cplx)
    @test occursin("void diffeqf(double _Complex* du, const double RHS1, const double RHS2)", c_cplx)
    @test occursin("RHS1 + ((double _Complex)_Complex_I) * RHS2", c_cplx)
    @test !occursin("complex(", c_cplx)

    c_cplx1 = build_function(
        CNum(
            Symbolics.Term{Symbolics.VartypeT}(
                complex, Symbolics.SArgsT((unwrap(x),));
                type = Complex{Real}
            )
        ), x; target = Symbolics.CTarget()
    )
    @test occursin("RHS1 + ((double _Complex)_Complex_I) * 0.0", c_cplx1)
    @test !occursin("complex(", c_cplx1)

    m_cplx = build_function(Complex(x, y), [x, y]; target = Symbolics.MATLABTarget())
    @test occursin("complex(internal_var___u(1), internal_var___u(2))", m_cplx)
    @test_throws ArgumentError build_function(Complex(x, y), [x], [y], t; target = Symbolics.StanTarget())

    # cispi lowering on CTarget and MATLABTarget
    c_cispi = build_function([cispi(x), real(cispi(x))], x; target = Symbolics.CTarget())
    @test occursin("#include <complex.h>", c_cispi)
    @test occursin("#include <tgmath.h>", c_cispi)
    @test occursin("exp(((double _Complex)_Complex_I) * $(Float64(pi)) * RHS1)", c_cispi)
    @test !occursin("cispi(", c_cispi)
    @test !occursin("M_PI", c_cispi)

    m_cispi = build_function(cispi(x), [x]; target = Symbolics.MATLABTarget())
    @test occursin("exp(1i * pi * internal_var___u(1))", m_cispi)
    @test !occursin("cispi", m_cispi)

    # Standalone and nested Rational values on MATLABTarget
    m_rat = build_function(Num(1 // 2), [x]; target = Symbolics.MATLABTarget())
    @test occursin("0.5;", m_rat)
    @test !occursin("//", m_rat)

    m_rat_expr = build_function((1 // 2) * z + (3 // 4) * x, [z], x; target = Symbolics.MATLABTarget())
    @test occursin("0.5 * internal_var___u(1)", m_rat_expr)
    @test occursin("internal_var___p * 0.75", m_rat_expr)
    @test !occursin("//", m_rat_expr)
    @test !occursin("0.75internal_var___p", m_rat_expr)

    # Known-shape and unknown-shape Arr handling without scalarizing/iterating
    @variables vc[1:3]::Complex vr[1:3]::Real vn[1:3]::Number
    v_unk = Symbolics.wrap(
        Symbolics.SymbolicUtils.Sym{Symbolics.VartypeT}(
            :v_unk; type = Vector{Complex{Real}}, shape = Symbolics.SymbolicUtils.Unknown(1)
        )
    )
    vn_unk = Symbolics.wrap(
        Symbolics.SymbolicUtils.Sym{Symbolics.VartypeT}(
            :vn_unk; type = Vector{Number}, shape = Symbolics.SymbolicUtils.Unknown(1)
        )
    )
    vr_unk = Symbolics.wrap(
        Symbolics.SymbolicUtils.Sym{Symbolics.VartypeT}(
            :vr_unk; type = Vector{Real}, shape = Symbolics.SymbolicUtils.Unknown(1)
        )
    )
    @test Symbolics._has_complex_type(vc)
    @test !Symbolics._has_complex_type(vr)
    @test Symbolics._has_complex_type(vn)
    @test Symbolics._has_complex_type(v_unk)
    @test Symbolics._has_complex_type(vn_unk)
    @test !Symbolics._has_complex_type(vr_unk)
    @test Symbolics._has_complex_subexpr(v_unk)
    @test Symbolics._has_complex_subexpr(vn_unk)
    @test !Symbolics._has_complex_subexpr(vr_unk)
    @test Symbolics._needs_c_complex_headers(v_unk, ())
    @test Symbolics._needs_c_complex_headers(vn_unk, ())
    @test !Symbolics._needs_c_complex_headers(vr_unk, ())
end
