using Symbolics
using SymbolicUtils
using Test
using LinearAlgebra, SparseArrays
using StaticArrays
using Symbolics: value, unwrap, scalarize, Arr
using SymbolicUtils: unwrap_const

# Derivatives
@variables t σ ρ β
@variables x y z
@variables uu(t) uuˍt(t) v(t)[1:3]
D = Differential(t)
D2 = Differential(t)^2
Dx = Differential(x)

@test Symbol(D(D(uu))) === Symbol("uuˍtt(t)")
@test Symbol(D(uuˍt)) === Symbol(D(D(uu)))
@test Symbol(D(v[2])) === Symbol("(vˍt(t))[2]")

test_equal(a, b) = @test isequal(unwrap_const(simplify(unwrap(a))), unwrap_const(simplify(unwrap(b))))

@testset "ZeroOperator handling" begin
    @test_throws ErrorException Differential(0.1)(x)
    @test_throws ErrorException Differential(1)(x)
    @test_throws ErrorException Differential(2)(2x)
end

#@test @macroexpand(@derivatives D'~t D2''~t) == @macroexpand(@derivatives (D'~t), (D2''~t))

@test isequal(unwrap_const(expand_derivatives(D(t))), 1)
@test isequal(unwrap_const(expand_derivatives(D(D(t)))), 0)

dsin = D(sin(t))
@test isequal(expand_derivatives(dsin), cos(t))

dcsch = D(csch(t))
@test isequal(expand_derivatives(dcsch), simplify(-coth(t) * csch(t)))

@test isequal(unwrap_const(unwrap(expand_derivatives(D(-7)))), 0)
@test isequal(expand_derivatives(D(sin(2t))), simplify(cos(2t) * 2))
@test isequal(expand_derivatives(D2(sin(t))), simplify(-sin(t)))
@test isequal(expand_derivatives(D2(sin(2t))), simplify(-sin(2t) * 4))
@test isequal(unwrap_const(unwrap(expand_derivatives(D2(t)))), 0)
@test isequal(unwrap_const(unwrap(expand_derivatives(D2(5)))), 0)

# Chain rule
dsinsin = D(sin(sin(t)))
test_equal(expand_derivatives(dsinsin), cos(sin(t)) * cos(t))

d1 = D(sin(t) * t)
d2 = D(sin(t) * cos(t))
@test isequal(expand_derivatives(d1), simplify(t * cos(t) + sin(t)))
@test isequal(expand_derivatives(d2), cos(t)^2 - sin(t)^2)

eqs = [
    σ * (y - x),
    x * (ρ - z) - y,
    x * y - β * z,
]
jac = Symbolics.jacobian(eqs, [x, y, z])
test_equal(jac[1, 1], -1σ)
test_equal(jac[1, 2], σ)
test_equal(jac[1, 3], 0)
test_equal(jac[2, 1], ρ - z)
test_equal(jac[2, 2], -1)
test_equal(jac[2, 3], -1x)
test_equal(jac[3, 1], y)
test_equal(jac[3, 2], x)
test_equal(jac[3, 3], -1β)

@testset "jacobian with SVector" begin
    @variables a b
    sv_ops = SVector(a^2 + b, a * b)
    sv_vars = SVector(a, b)
    expected = Num[2a 1; b a]

    sv_jac = Symbolics.jacobian(sv_ops, sv_vars)
    @test sv_jac isa Matrix{Num}
    test_equal(sv_jac[1, 1], 2a)
    test_equal(sv_jac[1, 2], 1)
    test_equal(sv_jac[2, 1], b)
    test_equal(sv_jac[2, 2], a)

    # only vars are an SVector
    vec_ops = [a^2 + b, a * b]
    vars_only = Symbolics.jacobian(vec_ops, sv_vars)
    @test vars_only isa Matrix{Num}
    @test isequal(vars_only, expected)

    # Vector{Num} ops with Vector vars (baseline path)
    vec_jac = Symbolics.jacobian(vec_ops, [a, b])
    @test vec_jac isa Matrix{Num}
    @test isequal(vec_jac, expected)
end

# issue #545
z = t + t^2
test_equal(expand_derivatives(D(z)), 1 + t * 2)

z = t - 2t
test_equal(expand_derivatives(D(z)), -1)

# Variable dependence checking in differentiation
@variables a(t) b(a)
@test !isequal(D(b), 0)
test_equal(expand_derivatives(D(t)), 1)
test_equal(expand_derivatives(Dx(x)), 1)

@variables x(t) y(t) z(t)

@test isequal(expand_derivatives(D(x * y)), simplify(y * D(x) + x * D(y)))
@test isequal(expand_derivatives(D(x * y)), simplify(D(x) * y + x * D(y)))

test_equal(expand_derivatives(D(2t)), 2)
@test isequal(expand_derivatives(D(2x)), 2D(x))
@test isequal(expand_derivatives(D(x^2)), simplify(2 * x * D(x)))

# n-ary * and +
# isequal(Symbolics.derivative(Term(*, [x, y, z*ρ]), 1), y*(z*ρ))
# isequal(Symbolics.derivative(Term(+, [x*y, y, z]), 1), 1)

@test iszero(expand_derivatives(D(42)))
@test all(iszero, Symbolics.gradient(42, [t, x, y, z]))
@test all(iszero, Symbolics.hessian(42, [t, x, y, z]))
foreach(
    test_equal, Symbolics.jacobian([t, x, 42], [t, x]),
    Num[
        1  0
        Differential(t)(x)           1
        0  0
    ]
)

# issue 252
@variables beta, alpha, delta
@variables x1, x2, x3

# expression
tmp = beta * (alpha * exp(x1) * x2^(alpha - 1) + 1 - delta) / x3
# derivative w.r.t. x1 and x2
t1 = Symbolics.gradient(tmp, [x1, x2])
@test_nowarn Symbolics.gradient(t1[1], [beta])

@variables t k
@variables x(t)
D = Differential(k)
@test Symbolics.tosymbol(value(D(x))) === Symbol("xˍk(t)")

@variables t x(t)
∂ₜ = Differential(t)
∂ₓ = Differential(x)
L = 0.5 * ∂ₜ(x)^2 - 0.5 * x^2
@test isequal(expand_derivatives(∂ₓ(L)), -1 * x)
@test isequal(expand_derivatives(Differential(x)(L) - ∂ₜ(Differential(∂ₜ(x))(L))), -1 * (∂ₜ(∂ₜ(x)) + x))
@test isequal(expand_derivatives(Differential(x)(L) - ∂ₜ(Differential(∂ₜ(x))(L))), (-1 * x) - ∂ₜ(∂ₜ(x)))

@variables x2(t)
@test isequal(expand_derivatives(Differential(x)(2 * x + x2 * x)), 2 + x2)

@variables x y
@variables u(..)
Dy = Differential(y)
Dx = Differential(x)
dxyu = Dx(Dy(u(x, y)))
@test isequal(expand_derivatives(dxyu), dxyu)
dxxu = Dx(Dx(u(x, y)))
@test isequal(expand_derivatives(dxxu), dxxu)

canonequal(a, b) = isequal(simplify(unwrap_const(unwrap(a))), simplify(unwrap_const(unwrap(b))))

# Calculus
@variables t σ ρ β
@variables x y z
@test isequal(
    (Differential(z) * Differential(y) * Differential(x))(t),
    Differential(z)(Differential(y)(Differential(x)(t)))
)
@test isequal((Differential(x) * identity)(t), Differential(x)(t))
@test_throws MethodError Differential(x) * 2

@test canonequal(
    Symbolics.derivative(sin(cos(x)), x),
    -sin(x) * cos(cos(x))
)
@test isequal(@inferred(Symbolics.derivative(sin(x), x)), cos(x))

Symbolics.@register_symbolic no_der(x)
@test canonequal(
    Symbolics.derivative([sin(cos(x)), hypot(x, no_der(x))], x),
    [
        -sin(x) * cos(cos(x)),
        x / hypot(x, no_der(x)) +
            no_der(x) * Differential(x)(no_der(x)) / hypot(x, no_der(x)),
    ]
)

Symbolics.@register_symbolic intfun(x)::Int
@test Symbolics.symtype(intfun(x).val) === Int

eqs = [
    σ * (y - x),
    x * (ρ - z) - y,
    x * y - β * z,
]

∂ = Symbolics.jacobian(eqs, [x, y, z])
for i in 1:3
    ∇ = Symbolics.gradient(eqs[i], [x, y, z])
    @test canonequal(∂[i, :], ∇)
end

@test all(canonequal.(Symbolics.gradient(eqs[1], [x, y, z]), [σ * -1, σ, 0]))
@test all(canonequal.(Symbolics.hessian(eqs[1], [x, y, z]), 0))

du = [x^2, y^3, x^4, sin(y), x + y, x + z^2, z + x, x + y^2 + sin(z)]
reference_jac = sparse(Symbolics.jacobian(du, [x, y, z]))

@test findnz(Symbolics.jacobian_sparsity(du, [x, y, z]))[[1, 2]] == findnz(reference_jac)[[1, 2]]

let
    @variables t x(t) y(t) z(t)
    @test Symbolics.exprs_occur_in([x, y, z], x^2 * y) == [true, true, false]
end

@test isequal(Symbolics.sparsejacobian(du, [x, y, z]), reference_jac)


function f!(res, u)
    (x, y, z) = u
    return res .= [x^2, y^3, x^4, sin(y), x + y, x + z^2, z + x, x + y^2 + sin(z)]
end
function f1!(res, u, a, b; c)
    (x, y, z) = u
    return res .= [a * x^2, y^3, b * x^4, sin(y), c * x + y, x + z^2, a * z + x, x + y^2 + sin(z)]
end

input = [0.25, 0.5, 0.75]
output = zeros(8)

@test findnz(Symbolics.jacobian_sparsity(f!, output, input))[[1, 2]] == findnz(reference_jac)[[1, 2]]
@test findnz(Symbolics.jacobian_sparsity(f1!, output, input, 1, 2, c = 3))[[1, 2]] == findnz(reference_jac)[[1, 2]]

input = [0.25 0.75; 0.5 1.0]
function f2!(res, u, a, b, c)
    (x, y, z) = u[1, 1], u[2, 1], u[3, 1]
    return res .= [a * x^2, y^3, b * x^4, sin(y), c * x + y, x + z^2, a * z + x, x + y^2 + sin(z)]
end

@test findnz(Symbolics.jacobian_sparsity(f!, output, input))[[1, 2]] == findnz(reference_jac)[[1, 2]]

# Check for failures due to du[4] undefined
function f_undef(du, u)
    du[1] = u[1]
    du[2] = u[2]
    return du[3] = u[3] + u[4]
end
u0 = [0.25, 0.5, 0.75, 1.0]
du0 = similar(u0)
sparsity_pattern = Symbolics.jacobian_sparsity(f_undef, du0, u0)
udef_ref = sparse(
    [
        1 0 0 0
        0 1 0 0
        0 0 1 1
        0 0 0 0
    ]
)
@test findnz(sparsity_pattern)[[1, 2]] == findnz(udef_ref)[[1, 2]]

rosenbrock(X) = sum(1:(length(X) - 1)) do i
    100 * (X[i + 1] - X[i]^2)^2 + (1 - X[i])^2
end
rosenbrock2(X, a; b) = sum(1:(length(X) - 1)) do i
    a * (X[i + 1] - X[i]^2)^2 + (b - X[i])^2
end

@variables a, b
X = [a, b]
input = [0.25, 0.75]

spoly(x) = simplify(x, expand = true)
rr = rosenbrock(X)

reference_hes = Symbolics.hessian(rr, X)
@test findnz(sparse(reference_hes))[1:2] == findnz(Symbolics.hessian_sparsity(rr, X))[1:2]
@test findnz(sparse(reference_hes))[1:2] == findnz(Symbolics.hessian_sparsity(rosenbrock, input))[1:2]
@test findnz(sparse(reference_hes))[1:2] == findnz(Symbolics.hessian_sparsity(rosenbrock2, input, 100, b = 1))[1:2]

sp_hess = Symbolics.sparsehessian(rr, X)
@test findnz(sparse(reference_hes))[1:2] == findnz(sp_hess)[1:2]
@test isequal(map(spoly, findnz(sparse(reference_hes))[3]), map(spoly, findnz(sp_hess)[3]))

#96
@variables t x(t)[1:4] ẋ(t)[1:4]
expression = sin(x[1] + x[2] + x[3] + x[4]) |> Differential(t) |> expand_derivatives
expression2 = substitute(expression, Dict(collect(Differential(t).(x) .=> ẋ)))
@test isequal(expression2, (ẋ[1] + ẋ[2] + ẋ[3] + ẋ[4]) * cos(x[1] + x[2] + x[3] + x[4]))

@test isequal(
    Symbolics.derivative(ifelse(signbit(b), b^2, sqrt(b)), b),
    ifelse(signbit(b), 2b, (^(2Symbolics.unwrap(sqrt(b)), -1)))
)

# Chain rule
#
let
    @variables t x(..) y(..) z(..)
    Dt = Differential(t)

    @test isequal(
        expand_derivatives(Dt(x(y(t)))),
        Dt(y(t)) * Differential(y(t))(x(y(t)))
    )

    @test isequal(
        expand_derivatives(Dt(x(y(t), z(t)))),
        Dt(y(t)) * Differential(y(t))(x(y(t), z(t))) + Dt(z(t)) * Differential(z(t))(x(y(t), z(t)))
    )
end

@variables x y
@register_symbolic foo(x, y, z::Array)
D = Differential(x)
@test_throws ErrorException expand_derivatives(D(foo(x, y, [1.2]) * x^2))

# without a derivative rule the whole derivative stays unevaluated, with no chain rule factor
@register_symbolic norule(x, y)
@test isequal(expand_derivatives(D(norule(2x, 1))), D(norule(2x, 1)))
@test isequal(expand_derivatives(D(norule(x, 2 - x))), D(norule(x, 2 - x)))
@test isequal(expand_derivatives(D(y * norule(x^2, y))), y * D(norule(x^2, y)))

@variables t x(t) y(t)
D = Differential(t)

eqs = [D(x) ~ x, D(y) ~ y + x]

sub_eqs = substitute(eqs, Dict([D(x) => D(x), x => 1]))
@test sub_eqs == [D(x) ~ 1, D(y) ~ 1 + y]

@variables x y
@test unwrap_const.(unwrap.(substitute([x + y; x - y], Dict(x => 1, y => 2)))) == [3, -1]


# 530#discussion_r825125589
let
    @variables u[1:2] y[1:1] t
    u = collect(u)
    y = collect(y)
    @test isequal(
        Symbolics.jacobian([u;u[1]^2; y], u), Num[
            1 0
            0 1
            2u[1] 0
            0 0
        ]
    )
end

# make sure derivative(x[1](t), y) does not fail
let
    @variables t a(t)
    vars = collect(@variables(x(t)[1:1])[1])
    ps = collect(@variables(ps[1:1])[1])
    @test unwrap_const(unwrap(Symbolics.derivative(ps[1], vars[1]))) == 0
    @test unwrap_const(unwrap(Symbolics.derivative(ps[1], a))) == 0
    @test unwrap_const(unwrap(Symbolics.derivative(x[1], a))) == 0
end

# 580
let
    @variables x[1:3]
    y = [sin.(x); cos.(x)]
    dj = Symbolics.jacobian(y, x)
    @test !iszero(dj)
    @test isequal(dj, Symbolics.jacobian(Symbolics.scalarize.(y), x))
    sj = Symbolics.sparsejacobian(y, x)
    @test !iszero(sj)
    @test isequal(sj, Symbolics.jacobian(Symbolics.scalarize.(y), x))
end

let
    N = 2
    @variables u[1:N, 1:N]
    uc = collect(u)
    f = vec(uc .^ 2 .+ uc)
    vu = vec(u)
    g = sum(uc .^ 2)
    @test vu isa Base.ReshapedArray
    @test isequal(Symbolics.scalarize(vu), Num[u[1, 1], u[2, 1], u[1, 2], u[2, 2]])
    spI = sparse([1, 2, 3, 4], [1, 2, 3, 4], true, 4, 4)
    @test Symbolics.jacobian_sparsity(f, vu) == spI
    @test Symbolics.jacobian_sparsity(f, u) == spI
    Jdiag = Num[1 + 2u[1, 1], 1 + 2u[2, 1], 1 + 2u[1, 2], 1 + 2u[2, 2]]
    J = Symbolics.sparsejacobian(f, vu)
    @test isequal(J, sparse([1, 2, 3, 4], [1, 2, 3, 4], Jdiag, 4, 4))
    @test isequal(Symbolics.jacobian(f, vu), Diagonal(Jdiag))
    H2I = Num[2 0 0 0; 0 2 0 0; 0 0 2 0; 0 0 0 2]
    @test isequal(Symbolics.hessian(g, vu), H2I)
    @test isequal(
        Symbolics.sparsehessian(g, vu),
        sparse([1, 2, 3, 4], [1, 2, 3, 4], Num[2, 2, 2, 2], 4, 4)
    )
    @syms h(x::Real)::Real
    @test isequal(map(h, vu), map(h, Num[u[1, 1], u[2, 1], u[1, 2], u[2, 2]]))
    @test isempty(
        filter(Test.detect_ambiguities(Symbolics)) do (m1, m2)
            occursin("ReshapedArray", string(m1.sig)) || occursin("ReshapedArray", string(m2.sig))
        end
    )
end

# substituting iv of differentials
@variables t t2 x(t)
D = Differential(t)
ex = D(x)
ex2 = substitute(ex, [t => t2]; filterer = Returns(true))
@test isequal(operation(Symbolics.unwrap(ex2)).x, t2)
ex3 = substitute(D(x) * 2 + x / t, [t => t2]; filterer = Returns(true))
xt2 = substitute(x, [t => t2]; filterer = Returns(true))
@test isequal(ex3, xt2 / t2 + 2Differential(t2)(xt2))

# 581
#
let
    @variables x(t)[1:3]
    @test iszero(Symbolics.derivative(x[1], x[2]))
end

#908
#
let
    @variables t
    @test isequal(unwrap_const(unwrap(expand_derivatives(Differential(t)(im * t)))), im)
    @test isequal(expand_derivatives(Differential(t)(t^2 + im * t)), 2t + im)
end

# 1262
#
let
    @variables t  b(t)
    D = Differential(t)
    expr = b - ((D(b))^2) * D(D(b))
    expr2 = D(expr)
    @test isequal(expand_derivatives(expr), expr)
    @test isequal(expand_derivatives(expr2), D(b) - (D(b)^2) * D(D(D(b))) - 2D(b) * (D(D(b))^2))
end

# 1126
#
let
    @syms y f(y) g(y) h(y)
    D = Differential(y)

    expr_gen = (fun) -> D(D(((-D(D(fun))) / g(y))))

    expr = expr_gen(g(y))
    # just make sure that no errors are thrown in the following, the results are to complicated to compare
    expand_derivatives(expr)
    expr = expr_gen(h(y))
    expand_derivatives(expr)

    expr = expr_gen(f(y))
    expand_derivatives(expr)
end

# Check `is_derivative` function
let
    @variables t X(t) Y(t)
    @syms a b
    D = Differential(t)
    my_f(x, y) = x^3 + 2y

    # Single expressions.
    @test !Symbolics.is_derivative(Symbolics.unwrap(D))
    @test !Symbolics.is_derivative(Symbolics.unwrap(t))
    @test !Symbolics.is_derivative(Symbolics.unwrap(X))
    @test !Symbolics.is_derivative(Symbolics.unwrap(a))
    @test !Symbolics.is_derivative(Symbolics.unwrap(1))

    # Composite expressions.
    @test Symbolics.is_derivative(Symbolics.unwrap(D(X)))
    @test !Symbolics.is_derivative(Symbolics.unwrap(D(X) + 3))
    @test Symbolics.is_derivative(Symbolics.unwrap(D(X + 2a * Y)))
    @test !Symbolics.is_derivative(Symbolics.unwrap(D(X) + D(Y)))
    @test !Symbolics.is_derivative(Symbolics.unwrap(my_f(X, D(Y))))

    # Wrapper types give the same answer as the expression they wrap (#1942).
    @test !Symbolics.is_derivative(D)
    @test !Symbolics.is_derivative(t)
    @test !Symbolics.is_derivative(X)
    @test !Symbolics.is_derivative(1)
    @test Symbolics.is_derivative(D(X))
    @test !Symbolics.is_derivative(D(X) + 3)
    @test Symbolics.is_derivative(D(X + 2a * Y))
    @test !Symbolics.is_derivative(D(X) + D(Y))
    @test !Symbolics.is_derivative(my_f(X, D(Y)))
    @test !Symbolics.is_derivative(expand_derivatives(D(X^2)))

    @variables Z(t)[1:3]
    @test Symbolics.is_derivative(D(Z))
    @test !Symbolics.is_derivative(Z)

    # `Differential` distributes over the parts of a `Complex{Num}`, so the result is a
    # `complex` term rather than a single derivative term.
    @variables W(t)::Complex
    @test !Symbolics.is_derivative(D(W))
    @test !Symbolics.is_derivative(Symbolics.unwrap(D(W)))
end

# Zeroth derivative (#1163)
let
    @variables t
    Dt = Differential(t)^0
    @test isequal(Dt, identity)
    test_equal(Dt(t + 2t^2), t + 2t^2)
end

# Check `Function` inputs for derivative (#1085)
let
    @variables x
    @testset for f in [sqrt, sin, acos, exp, cis]
        @test isequal(
            Symbolics.derivative(f, x),
            Symbolics.derivative(f(x), x)
        )
    end
end

# Check `Function` inputs throw for non-Num second input (#1085)
let
    @testset for f in [sqrt, sin, acos, exp, cis]
        @test_throws TypeError Symbolics.derivative(f, 0.5)
        @test_throws TypeError Symbolics.derivative(f, Val(2))
    end
end

# Derivative of a `BasicSymbolic` (#1085)
let
    x = Symbolics.Sym{SymReal}(:x; type = Int)
    @testset for f in [sqrt, sin, acos, exp]
        @test isequal(
            Symbolics.derivative(f, x),
            Symbolics.derivative(
                f,
                x
            )
        )
    end
end

# Check ssqrt, scbrt, slog
let
    @variables x
    D = Differential(x)
    @test isequal(expand_derivatives(D(Symbolics.ssqrt(1 + x^2))), simplify((2x) / (2Symbolics.ssqrt(1 + x^2))))
    @test isequal(expand_derivatives(D(Symbolics.scbrt(1 + x^2))), simplify((2x) / (3Symbolics.scbrt(1 + x^2)^2)))
    @test isequal(expand_derivatives(D(Symbolics.slog(1 + x^2))), simplify((2x) / (1 + x^2)))
end

# Hessian sparsity involving unknown functions
let
    @variables x₁ x₂ p q[1:1]
    expr = 3x₁^2 + 4x₁ * x₂
    @test Matrix(Symbolics.hessian_sparsity(expr, [x₁, x₂])) == [true true; true false]

    expr = 3x₁^2 + 4x₁ * x₂ + p
    @test Matrix(Symbolics.hessian_sparsity(expr, [x₁, x₂])) == [true true; true false]

    # issue 643: example test2_num
    expr = 3x₁^2 + 4x₁ * x₂ + q[1]
    @test Matrix(Symbolics.hessian_sparsity(expr, [x₁, x₂])) == [true true; true false]

    # Custom function: By default assumed to be non-linear
    myexp(x) = exp(x)
    @register_symbolic myexp(x)
    expr = 3x₁^2 + 4x₁ * x₂ + myexp(p)
    @test Matrix(Symbolics.hessian_sparsity(expr, [x₁, x₂])) == [true true; true false]
    expr = 3x₁^2 + 4x₁ * x₂ + myexp(x₂)
    @test Matrix(Symbolics.hessian_sparsity(expr, [x₁, x₂])) == [true true; true true]

    mylogaddexp(x, y) = log(exp(x) + exp(y))
    @register_symbolic mylogaddexp(x, y)
    expr = 3x₁^2 + 4x₁ * x₂ + mylogaddexp(p, 2)
    @test Matrix(Symbolics.hessian_sparsity(expr, [x₁, x₂])) == [true true; true false]
    expr = 3x₁^2 + 4x₁ * x₂ + mylogaddexp(3, p)
    @test Matrix(Symbolics.hessian_sparsity(expr, [x₁, x₂])) == [true true; true false]
    expr = 3x₁^2 + 4x₁ * x₂ + mylogaddexp(p, 2)
    @test Matrix(Symbolics.hessian_sparsity(expr, [x₁, x₂])) == [true true; true false]
    expr = 3x₁^2 + 4x₁ * x₂ + mylogaddexp(p, q[1])
    @test Matrix(Symbolics.hessian_sparsity(expr, [x₁, x₂])) == [true true; true false]
    expr = 3x₁^2 + 4x₁ * x₂ + mylogaddexp(p, x₂)
    @test Matrix(Symbolics.hessian_sparsity(expr, [x₁, x₂])) == [true true; true true]
    expr = 3x₁^2 + 4x₁ * x₂ + mylogaddexp(x₂, 4)
    @test Matrix(Symbolics.hessian_sparsity(expr, [x₁, x₂])) == [true true; true true]

    # Custom linear function: Possible to extend `Symbolics.linearity_1`/`Symbolics.linearity_2`
    myidentity(x) = x
    @register_symbolic myidentity(x)
    Symbolics.linearity_1(::typeof(myidentity)) = true
    expr = 3x₁^2 + 4x₁ * x₂ + myidentity(p)
    @test Matrix(Symbolics.hessian_sparsity(expr, [x₁, x₂])) == [true true; true false]
    expr = 3x₁^2 + 4x₁ * x₂ + myidentity(q[1])
    @test Matrix(Symbolics.hessian_sparsity(expr, [x₁, x₂])) == [true true; true false]
    expr = 3x₁^2 + 4x₁ * x₂ + myidentity(x₂)
    @test Matrix(Symbolics.hessian_sparsity(expr, [x₁, x₂])) == [true true; true false]

    mymul1plog(x, y) = x * (1 + log(y))
    @register_symbolic mymul1plog(x, y)
    Symbolics.linearity_2(::typeof(mymul1plog)) = (true, false, false)
    expr = 3x₁^2 + 4x₁ * x₂ + mymul1plog(p, q[1])
    @test Matrix(Symbolics.hessian_sparsity(expr, [x₁, x₂])) == [true true; true false]
    expr = 3x₁^2 + 4x₁ * x₂ + mymul1plog(x₂, q[1])
    @test Matrix(Symbolics.hessian_sparsity(expr, [x₁, x₂])) == [true true; true false]
    expr = 3x₁^2 + 4x₁ * x₂ + mymul1plog(q[1], x₂)
    @test Matrix(Symbolics.hessian_sparsity(expr, [x₁, x₂])) == [true true; true true]
end

# issue #555
let
    # first example
    @variables p[1:1] x[1:1]
    p = collect(p)
    x = collect(x)
    test_equal.(collect(Symbolics.sparsehessian(p[1] * x[1], x)), [0;;])
    @test isequal(collect(Symbolics.sparsehessian(p[1] * x[1]^2, x)), [2p[1];;])

    # second example
    @variables a[1:2]
    a = collect(a)
    ex = (a[1] + a[2])^2
    test_equal.(Symbolics.hessian(ex, [a[1]]), [2;;])
    test_equal.(collect(Symbolics.sparsehessian(ex, [a[1]])), [2;;])
    test_equal.(collect(Symbolics.sparsehessian(ex, a)), fill(2, 2, 2))
end

# issue #847
let
    @variables x[1:2] y[1:2]
    x = Symbolics.scalarize(x)
    y = Symbolics.scalarize(y)

    z = (x[1] + x[2]) * (y[1] + y[2])
    @test Symbolics.islinear(z, x)
    @test Symbolics.isaffine(z, x)

    z = (x[1] + x[2])
    @test Symbolics.islinear(z, x)
    @test Symbolics.isaffine(z, x)
end

# issue #790
let
    c(x) = [sum(x) - 1]
    @variables xs[1:2] ys[1:1]
    w = Symbolics.scalarize(xs)
    v = Symbolics.scalarize(ys)
    expr = dot(v, c(w))
    @test !Symbolics.islinear(expr, w)
    @test Symbolics.isaffine(expr, w)
    @test collect(Symbolics.hessian_sparsity(expr, w)) == fill(false, 2, 2)
end

# issue #749
let
    @variables x y
    @register_symbolic Base.FastMath.exp_fast(x, y)
    expr = Base.FastMath.exp_fast(x, y)
    @test !Symbolics.islinear(expr, [x, y])
    @test !Symbolics.isaffine(expr, [x, y])
    @test collect(Symbolics.hessian_sparsity(expr, [x, y])) == fill(true, 2, 2)
end

let
    @variables x
    expr = ifelse(x <= 0, -x, x)
    @test Symbolics.hessian_sparsity(expr, [x]) == [false;;]
    @test iszero(Symbolics.simplify(only(Symbolics.hessian(expr, [x]))))

    expr = ifelse(x <= 0, -x^2, x^2)
    @test Symbolics.hessian_sparsity(expr, [x]) == [true;;]
    @test !iszero(Symbolics.simplify(only(Symbolics.hessian(expr, [x]))))

    expr = ifelse(x <= 0, -x^2, x)
    @test Symbolics.hessian_sparsity(expr, [x]) == [true;;]
    @test !iszero(Symbolics.simplify(only(Symbolics.hessian(expr, [x]))))
end

@testset "Indexed array derivatives" begin
    @variables c::Bool a b i::Int
    for op in (ifelse, Symbolics.ifelse_eager, Symbolics.ifelse_branching)
        @test isequal(Symbolics.derivative(op(c, [a^2, b], [b, a])[1], a), op(c, 2a, 0))
    end
    der = Symbolics.derivative(Arr([a^2, a * b])[i], a)
    @test isequal(substitute(der, Dict(i => 1); fold = Val(true)), 2a)
    @test isequal(substitute(der, Dict(i => 2); fold = Val(true)), b)
    @test iszero(Symbolics.derivative(Arr([a, b])[i], i))

    @variables x[1:2] y[1:2] xl::Float64 yl::Float64 d::Bool
    for op in (ifelse, Symbolics.ifelse_eager, Symbolics.ifelse_branching)
        for (idx, expected) in ((1, 1), (2, 0))
            der = Symbolics.derivative(op(c, x, y)[idx], x[1])
            @test isequal(substitute(der, Dict(c => true); fold = Val(true)), expected)
            @test iszero(substitute(der, Dict(c => false); fold = Val(true)))
        end
        der = Symbolics.derivative(op(c, x, y)[1], y[1])
        @test isequal(substitute(der, Dict(c => false); fold = Val(true)), 1)
        der = Symbolics.derivative(op(c, op(d, x, y), y)[1], x[1])
        @test isequal(substitute(der, Dict(c => true, d => true); fold = Val(true)), 1)
        der = Symbolics.derivative(op(c, xl, yl), xl)
        @test SymbolicUtils.symtype(unwrap(der)) === Float64
        @test isequal(substitute(der, Dict(c => true); fold = Val(true)), 1)
        @test iszero(substitute(der, Dict(c => false); fold = Val(true)))
    end
    der = Symbolics.derivative(Arr([x[1]^2, x[2]])[i], x[1])
    @test isequal(substitute(der, Dict(i => 1); fold = Val(true)), 2x[1])
    @test iszero(substitute(der, Dict(i => 2); fold = Val(true)))
    # The same occurrence check applies to matrix literals and nested conditionals.
    der = Symbolics.derivative(Arr([x[1]^2 x[2]; x[1] a])[i, 1], x[1])
    @test isequal(substitute(der, Dict(i => 1); fold = Val(true)), 2x[1])
    @test isequal(substitute(der, Dict(i => 2); fold = Val(true)), 1)
    @test iszero(Symbolics.derivative(Arr([x[1]^2 x[2]^2; x[1] a])[i, 1], x[2]))
    @test isequal(Symbolics.derivative(SymbolicUtils.term(getindex, unwrap(Arr([x[1]^2 x[2]; x[1] a])), 2, 1; type = Real), x[1]), 1)

    literal = Arr([x[1]^2 no_der(x[1]); x[1] a])
    der = Symbolics.derivative(literal[i, 1], x[1]; throw_no_derivative = true)
    @test isequal(substitute(der, Dict(i => 1); fold = Val(true)), 2x[1])
    @test isequal(substitute(der, Dict(i => 2); fold = Val(true)), 1)

    # Exercise every placement of concrete and symbolic indices in three dimensions.
    @variables j::Int k::Int
    for mask in 0:7
        idxs = ntuple(d -> iszero(mask & (1 << (d - 1))) ? (i, j, k)[d] : 1, 3)
        entries = [
            all(d -> !(idxs[d] isa Integer) || I[d] == 1, 1:3) ?
                x[1]^2 : no_der(x[1]) + x[2] for I in CartesianIndices((2, 2, 2))
        ]
        der = Symbolics.derivative(Arr(entries)[idxs...], x[1]; throw_no_derivative = true)
        @test isequal(substitute(der, Dict(i => 2, j => 2, k => 2); fold = Val(true)), 2x[1])
        @test iszero(Symbolics.derivative(Arr(entries)[idxs...], x[2]))
    end
    der = Symbolics.derivative(ifelse(c, Arr([x[1]^2, x[2]]), y)[i], x[1])
    @test isequal(substitute(der, Dict(c => true, i => 1, x[1] => 3); fold = Val(true)), 6)
    @test iszero(substitute(der, Dict(c => false, i => 1, x[1] => 3); fold = Val(true)))
end

struct IndexedDerivativeRecord
    value::Real
end
@symstruct IndexedDerivativeRecord

@testset "Typed zero for indexed record literals" begin
    @variables r::IndexedDerivativeRecord s::IndexedDerivativeRecord i::Int
    arr = SymbolicUtils.Const{SymbolicUtils.SymReal}([unwrap(r), unwrap(s)])
    der = expand_derivatives(Differential(i)(arr[unwrap(i)]))
    @test SymbolicUtils.symtype(unwrap(der)) === IndexedDerivativeRecord
    @test iszero(Symbolics.wrap(der).value)
end

@testset "`throw_no_derivative`" begin
    @variables t x(t) y::Bool z(..)
    D = Differential(t)
    @register_symbolic f(x)

    for expr in [D(f(x)), D(f(x)) + x^2, ifelse(y, D(f(x)), x^2), D(z(f(x))), z(D(f(x)))]
        @test_throws Symbolics.DerivativeNotDefinedError expand_derivatives(expr; throw_no_derivative = true)
        @test_throws Symbolics.DerivativeNotDefinedError Symbolics.derivative(expr, t; throw_no_derivative = true)
    end

    arr = [f(x) + t, x * t]
    vars = [x, t]
    @test_throws Symbolics.DerivativeNotDefinedError Symbolics.derivative(arr, t; throw_no_derivative = true)
    @test_throws Symbolics.DerivativeNotDefinedError Symbolics.gradient(arr[1], vars; throw_no_derivative = true)
    @test_throws Symbolics.DerivativeNotDefinedError Symbolics.jacobian(arr, vars; throw_no_derivative = true)
    @test_throws Symbolics.DerivativeNotDefinedError Symbolics.sparsejacobian(arr, vars; throw_no_derivative = true)
    @test_throws Symbolics.DerivativeNotDefinedError Symbolics.hessian(arr[1], vars; throw_no_derivative = true)
    @test_throws Symbolics.DerivativeNotDefinedError Symbolics.sparsehessian(arr[1], vars; throw_no_derivative = true)

    @variables x(t)[1:2]
    @test isequal(expand_derivatives(D(x[1]); throw_no_derivative = true), D(x[1]))
end

# issue #1452
let
    @variables x y z
    f(x, y, z) = x * y^2 + z
    @test Symbolics.hessian_sparsity(f(x, y, z), [x, y, z]) == [false true false; true true false; false false false]
    g(x, y, z) = x * y^2 + z
    @register_symbolic g(x, y, z)
    @test Symbolics.hessian_sparsity(g(x, y, z), [x, y, z]) == fill(true, 3, 3)
end

# Chain rule for array variables (issue #1383)
let
    @variables t x(t) y1(x) y(x)[1:1] Y(x)[1:1, 1:1]
    Dt, Dx = Differential.([t, x])
    @test isequal(expand_derivatives(Dt(y1)), Dt(x) * Dx(y1)) # scalar
    @test isequal(expand_derivatives(Dt(y[1])), Dt(x) * Dx(y[1])) # same for vector var
    @test isequal(expand_derivatives(Dt(Y[1, 1])), Dt(x) * Dx(Y[1, 1])) # same for matrix arr
end

@testset "Derivatives of Array Variables" begin
    @variables p[1:9]
    vp = collect(p)

    f = - 1.5log(5 + p[3]) - 1.5log(7 + p[1]) - 1.5log(8 - p[2]) - 1.5log(9 - p[4]) + 0.08p[4] * p[9] - 1.5log(5 + p[3]) - 1.5log(7 + p[1]) - 1.5log(8 - p[2]) - 1.5log(9 - p[4]) + 0.08p[4] * p[9]

    test_equal.(Symbolics.unwrap.(Symbolics.gradient(f, vp) .- Symbolics.gradient(f, p)), 0)
    test_equal.(Symbolics.unwrap.(Symbolics.hessian(f, vp) .- Symbolics.hessian(f, p)), 0)
    test_equal.(Symbolics.unwrap.(Symbolics.jacobian([f], vp) .- Symbolics.jacobian([f], p)), 0)
end

@register_array_symbolic foobar(x, y) begin
    size = (2,)
    eltype = Real
    ndims = 1
end
@register_array_symbolic dfoobar1(x, y) begin
    size = (2,)
    eltype = Real
    ndims = 1
end
@register_array_symbolic dfoobar2(x, y) begin
    size = (2,)
    eltype = Real
    ndims = 1
end
@register_derivative foobar(x, y) 1 dfoobar1(x, y)
@register_derivative foobar(x, y) 2 dfoobar2(x, y)

@testset "Derivatives of indexed array expressions" begin
    @variables x y
    ex = foobar(x + 2y, y)
    @test ex isa Symbolics.Arr
    @test size(ex) == (2,)

    der = Symbolics.derivative(ex[1], x)
    @test isequal(der, dfoobar1(x + 2y, y)[1])

    der = Symbolics.derivative(ex[1], y)
    @test isequal(der, dfoobar1(x + 2y, y)[1] * 2 + dfoobar2(x + 2y, y)[1])
end

@testset "Derivative of x'x" begin
    @variables x[1:3] y[1:3]
    @test isequal(Symbolics.derivative(x'x, x[1]), 2x[1])
    @test isequal(Symbolics.derivative(y'x, x[1]), y[1])
    @test isequal(Symbolics.derivative(y'x, y[1]), x[1])
end

@testset "Derivative of `LinearAlgebra.dot`" begin
    @variables x[1:3] y[1:3]
    @test isequal(Symbolics.derivative(dot(x, x), x[1]), 2x[1])
    @test isequal(Symbolics.derivative(dot(y, x), x[1]), y[1])
    @test isequal(Symbolics.derivative(dot(y, x), y[1]), x[1])
    @test isequal(Symbolics.derivative(sqrt(dot(x, x)), x[1]), x[1] / sqrt(dot(x, x)))
    @test isequal(Symbolics.derivative(sqrt(dot(x, y)), x[1]), y[1] / 2sqrt(dot(x, y)))
end

@testset "Derivative of `mapreduce` and similar arrayops" begin
    @variables x[1:3] y[1:3]
    @test isequal(Symbolics.derivative(sum(x), x[1]), Symbolics.SConst(1))
    @test isequal(Symbolics.derivative(prod(x), x[1]), x[2] * x[3])
    ex = @arrayop () x[i] * y[i]
    @test isequal(Symbolics.derivative(ex, x[1]), y[1])
    @test isequal(Symbolics.derivative(sqrt(sum(x)), x[1]), 1 / 2sqrt(sum(x)))
    @test isequal(Symbolics.derivative(sqrt(prod(x)), x[1]), (x[2] * x[3]) / 2sqrt(prod(x)))
    @test isequal(Symbolics.derivative(sqrt(ex), x[1]), y[1] / 2sqrt(ex))
end

# Derivatives of lazy array reductions w.r.t. the elements of the reduced arrays
# used to silently return zero; they now error instead (issue #1990).
@testset "Derivatives of lazy reductions w.r.t. array elements" begin
    @variables x[1:3] y a[1:3]
    obj = sum(abs2, x .- a) + (y - 1)^2

    # differentiating element vars through lazy reductions nested in scalar
    # expressions is unsupported and must error rather than return wrong zeros
    @test_throws ErrorException Symbolics.gradient(obj, [x[1], x[2], x[3], y])
    @test_throws ErrorException Symbolics.gradient(
        sum((x .- a) .^ 2) + (y - 1)^2, [x[1], x[2], x[3], y]
    )
    @test_throws ErrorException Symbolics.derivative(sqrt(sum(abs2, x .- a)), x[1])
    @test_throws ErrorException Symbolics.jacobian([obj], [x[1], x[2], x[3], y])
    @test_throws ErrorException Symbolics.hessian(obj, [x[1], x[2], x[3], y])
    @test_throws ErrorException Symbolics.hessian_sparsity(obj, [x[1], x[2], x[3], y])
    @test_throws ErrorException Symbolics.hessian_sparsity(
        sum(abs2, x .- a), [x[1], x[2], x[3]]
    )

    # scalarizing first makes the same derivatives computable
    @test isequal(
        Symbolics.gradient(Symbolics.scalarize(obj), [x[1], x[2], x[3], y]),
        Num[-2a[1] + 2x[1], -2a[2] + 2x[2], -2a[3] + 2x[3], 2(-1 + y)]
    )

    # differentiating a lazy reduction directly still works (it is expanded
    # internally), as do bare-array arguments and literal elements
    @test isequal(Symbolics.derivative(sum(abs2, x .- a), x[1]), -2a[1] + 2x[1])
    @test isequal(Symbolics.derivative(x[1] * sum(x), x[2]), x[1])
    @test isequal(Symbolics.jacobian([sum(x)], [x[1], x[2], x[3]]), Num[1 1 1])
    @test isequal(
        Symbolics.jacobian([sum(abs2, x .- a)], [x[1], x[2], x[3]]),
        Num[-2a[1] + 2x[1] -2a[2] + 2x[2] -2a[3] + 2x[3]]
    )
    @test isequal(
        Symbolics.hessian(sum(abs2, x .- a), [x[1], x[2], x[3]]),
        Num[2 0 0; 0 2 0; 0 0 2]
    )

    # elements that genuinely do not occur still differentiate to zero
    @test isequal(Symbolics.derivative(sum(a), x[1]), 0)
    @test isequal(Symbolics.derivative(sum(y .* a), x[1]), 0)
    @test isequal(Symbolics.derivative(sum(x), a[1]), 0)

    # sparsity detection sees elements inside lazy array expressions
    @test Symbolics.jacobian_sparsity([obj], [x[1], x[2], x[3], y]) ==
        sparse([1, 1, 1, 1], [1, 2, 3, 4], true)
    @test Symbolics.jacobian_sparsity([sum(x)], [x[1], x[2], x[3]]) ==
        sparse([1, 1, 1], [1, 2, 3], true)
    # a literal `arr[k]` occurrence must not mark the other elements
    @test nnz(Symbolics.jacobian_sparsity([x[2]^2], [x[1]])) == 0
    @test Symbolics.jacobian_sparsity([x[2]^2], [x[1], x[2]]) == sparse([1], [2], true)
    # the same holds when the indexee is a symbolic call like `u(t)`
    @variables t u(t)[1:3] k::Int
    @test Symbolics.jacobian_sparsity([u[1] + u[2], u[3]], [u[1], u[2], u[3]]) ==
        sparse([1, 1, 2], [1, 2, 3], true)
    # a non-literal index or a whole-array occurrence still marks all elements
    @test Symbolics.jacobian_sparsity([u[k]], [u[1], u[2], u[3]]) ==
        sparse([1, 1, 1], [1, 2, 3], true)
    @test Symbolics.jacobian_sparsity([sum(u)], [u[1], u[2], u[3]]) ==
        sparse([1, 1, 1], [1, 2, 3], true)
    @test Symbolics.exprs_occur_in(
        Symbolics.unwrap.([x[1], x[2], x[3], y]), Symbolics.unwrap(obj)
    ) ==
        Bool[1, 1, 1, 1]
    @test Symbolics.exprs_occur_in(Symbolics.unwrap.([x[1], y]), Symbolics.unwrap(x[2]^2)) ==
        Bool[0, 0]

    @test isequal(
        Symbolics.sparsejacobian([obj], [x[1], x[2], x[3], y]),
        sparse(
            [1, 1, 1, 1], [1, 2, 3, 4],
            Num[-2a[1] + 2x[1], -2a[2] + 2x[2], -2a[3] + 2x[3], 2(-1 + y)]
        )
    )
end

# `hessian_sparsity` only checks the variables one by one if the expression uses
# arrays other than through their elements
hess_array_arg(v::AbstractVector, a) = sum(v) * a
@register_symbolic hess_array_arg(v::AbstractVector, a)

@testset "Hessian sparsity of array elements and lazy arrays" begin
    @variables x[1:3] t u(t)[1:3] k::Int
    xs = collect(x)
    us = collect(u)

    # arrays used only through their elements
    pattern = sparse([2, 1, 3], [1, 2, 3], true, 3, 3)
    for v in (xs, us)
        @test Symbolics.hessian_sparsity(v[1] * v[2] + v[3]^2, v) == pattern
    end
    @test Symbolics.hessian_sparsity(x[k] * x[1] + x[2]^2, xs) ==
        sparse([2], [2], true, 3, 3)
    @test Symbolics.hessian_sparsity(u[k] * u[1] + u[2]^2, us) ==
        sparse([2], [2], true, 3, 3)

    # elements hidden inside lazy arrays are an error, also next to plain elements
    for (ex, v) in (
            (sum(x .^ 2), xs),
            (x[1]^2 + sum(u .^ 2), us),
            (x' * x, xs),
            (x[1:2]' * x[1:2], xs),
            (hess_array_arg(x, 2) + x[1]^2, xs),
            (hess_array_arg([1.0, 2.0], x[1]), xs),  # constant array argument
            (ifelse(sum(x .^ 2) > 0, x[1], x[2]), xs),
            (Symbolics.Integral(t in Symbolics.DomainSets.ClosedInterval(0, sum(x .^ 2)))(t), xs),
        )
        @test_throws ErrorException Symbolics.hessian_sparsity(ex, v)
    end

    # variables that are not array elements are never checked
    @variables y z
    @test Symbolics.hessian_sparsity(y * z + sum(x .^ 2), [y, z]) ==
        sparse([2, 1], [1, 2], true, 2, 2)
end

# https://github.com/JuliaSymbolics/Symbolics.jl/issues/2005
@testset "Sparsity of dependent array element accesses" begin
    # `x(t)[k]` reads one element, just like `x[k]` for a bare array
    @variables t x(t)[1:3]
    xs = collect(x)
    @test isequal(
        Symbolics.sparsejacobian([xs[1] * xs[2], xs[3]], xs).nzval,
        Num[xs[2], xs[1], 1]
    )

    # the independent variable inside `x(t)` is still seen
    @test Symbolics.jacobian_sparsity([xs[2] * t], [t, xs[1], xs[2], xs[3]]) ==
        sparse([1, 1], [1, 3], true, 1, 4)
end

@testset "Dense jacobian of array element accesses" begin
    @variables t z(t) x[1:3] w(t)[1:3] m(t)[1:2, 1:2] i::Int
    D = Differential(t)
    # `w(t)[1]` depends on `t` even though `t` only occurs inside `w(t)`
    @test isequal(
        Symbolics.jacobian([w[1], z, w[1] + z], [t]),
        reshape([D(w[1]), D(z), D(w[1]) + D(z)], 3, 1)
    )
    @test isequal(Symbolics.jacobian([m[1, 2]], [t]), reshape([D(m[1, 2])], 1, 1))
    @test isequal(Symbolics.jacobian([w[1] * w[2]], [w[1], w[2], w[3]]), [w[2] w[1] 0])
    # also when `t` is nested inside an argument of the array function
    @variables v(..)[1:3] s
    for ex in (v(t + 1)[1], v(z)[1], v(sin(z))[1], v(w[i])[1])
        # `w[i]` cannot be scalarized
        jac_t = Symbolics.jacobian([unwrap(ex)], [unwrap(t)]; scalarize = Val(false))
        @test isequal(Num.(jac_t), reshape([Symbolics.derivative(ex, t)], 1, 1))
        @test !isequal(Symbolics.derivative(ex, t), 0)
    end
    # every row finds `t`, whichever elements of the same array it reads
    ops = [v(t + 1)[1] + v(t + 1)[2], v(t + 1)[3]]
    @test isequal(Symbolics.jacobian(ops, [t]), reshape(Symbolics.derivative.(ops, t), 2, 1))
    # a subexpression shared between calls still contributes all of its variables
    ex = v(s * t)[1] + v(sin(s * t))[1] + v(s)[1]
    @test isequal(
        Symbolics.jacobian([ex], [t, s]),
        [Symbolics.derivative(ex, t) Symbolics.derivative(ex, s)]
    )
    # shared arguments are searched once; visiting every path would take 2^100 steps
    nested = foldl((e, _) -> v(e, e)[1], 1:100; init = t)
    @test isequal(Symbolics.jacobian([nested], [s]), reshape([0], 1, 1))

    # an element access does not mark the whole array, or every element would be differentiated
    vs = Symbolics._augment_with_call_args!(SymbolicUtils.search_variables(unwrap(x[1] * w[2])))
    @test !(unwrap(x) in vs)
    @test !(unwrap(w) in vs)
    @test unwrap(t) in vs

    # slices and symbolic indices can read any element
    xs = unwrap.([x[1], x[2], x[3]])
    jac(ex) = Num.(Symbolics.jacobian([unwrap(ex)], xs; scalarize = Val(false)))
    @test isequal(jac(sum(x[:])), [1 1 1])
    @test isequal(jac(x[i] * x[1]), [x[i] 0 0])
end

# https://github.com/JuliaSymbolics/Symbolics.jl/issues/2004
@testset "Sparsity of array slices" begin
    # a slice reads only the elements it names, like the scalar equivalent
    @variables x1 x2 x3 y1
    ref = Symbolics.jacobian_sparsity(
        [y1 * x1, sum([x1, x2] .* [1, 1])], [x1, x2, x3, y1]
    )
    @variables x[1:3] y
    @test Symbolics.jacobian_sparsity(
        [y * x[1], sum(x[1:2] .* [1, 1])], [x[1], x[2], x[3], y]
    ) == ref
    @test Symbolics.jacobian_sparsity([sum(x[2:3] .* [1, 1])], [x[1], x[2], x[3]]) ==
        sparse([1, 1], [2, 3], true)

    # a colon reads the whole array
    @test Symbolics.jacobian_sparsity([sum(x[:] .* [1, 1, 1])], [x[1], x[2], x[3]]) ==
        sparse([1, 1, 1], [1, 2, 3], true)

    @variables z[1:2, 1:3]
    zs = vec([z[a, b] for a in 1:2, b in 1:3]) # z[1,1], z[2,1], z[1,2], ...
    @test Symbolics.jacobian_sparsity([sum(z[1, 1:2] .* [1, 1])], zs) ==
        sparse([1, 1], [1, 3], true, 1, 6)
    @test Symbolics.jacobian_sparsity([sum(z[:, 2] .* [1, 1])], zs) ==
        sparse([1, 1], [3, 4], true, 1, 6)

    # slices of a dependent array variable too
    @variables t xt(t)[1:3]
    @test Symbolics.jacobian_sparsity([sum(xt[1:2] .* [1, 1])], collect(xt)) ==
        sparse([1, 1], [1, 2], true, 1, 3)
end

@testset "Sparsity of array-shaped getindex terms" begin
    @variables x[1:3]
    slice = SymbolicUtils.term(getindex, Symbolics.unwrap(x), 1:2; type = Vector{Real}, shape = [1:2])
    expr = SymbolicUtils.term(sum, slice; type = Real)
    @test Matrix(Symbolics.jacobian_sparsity([expr], collect(x))) == Bool[1 1 0]
end

struct Op <: SymbolicUtils.Operator end

@testset "Derivative of non-`Differential` operators" begin
    @variables x
    ex = Symbolics.STerm(Op(), [x]; type = Real, shape = UnitRange{Int}[])
    @test SymbolicUtils._iszero(Symbolics.derivative(ex, x))
end

@testset "Derivative of `LinearAlgebra.norm`" begin
    @variables x[1:3] y[1:3, 1:3]
    for i in 1:3
        @test isequal(Symbolics.derivative(norm(x), x[i]), Symbolics.derivative(norm(collect(x)), x[i]))
        @test isequal(Symbolics.derivative(norm(x)^2, x[i]), (2x[i] * norm(x)) / sqrt(abs2(x[1]) + abs2(x[2]) + abs2(x[3])))
    end
    for i in 1:3, j in 1:3
        @test isequal(Symbolics.derivative(norm(y), y[i, j]), Symbolics.derivative(norm(collect(y)), y[i, j]))
    end
end

# `recursive_hasoperator` on `ArrayMaker` (issue: was not handled, always returned false)
@testset "`recursive_hasoperator` with `ArrayMaker`" begin
    @variables t x(t)[1:2]
    D = Differential(t)

    arr_with_deriv = @makearray arr[1:2] begin
        arr[1:1] => Symbolics.SConst([unwrap(D(x[1]))])
        arr[2:2] => [unwrap(x[2])]
    end
    @test SymbolicUtils.isarraymaker(arr_with_deriv)
    @test Symbolics.hasderiv(arr_with_deriv)

    arr_no_deriv = @makearray arr[1:2] begin
        arr[1:1] => Symbolics.SConst([unwrap(x[1])])
        arr[2:2] => [unwrap(x[2])]
    end
    @test SymbolicUtils.isarraymaker(arr_no_deriv)
    @test !Symbolics.hasderiv(arr_no_deriv)
end

@testset "Derivatives of mod and rem" begin
    @variables x y
    for (f, q) in ((mod, floor), (rem, trunc))
        dx = build_function(Symbolics.derivative(f(x, y), x), x, y; expression = Val(false))
        dy = build_function(Symbolics.derivative(f(x, y), y), x, y; expression = Val(false))
        @test dx(5.5, 2.0) == 1.0
        @test dy(5.5, 2.0) == -q(5.5 / 2.0)
        @test dy(-5.5, 2.0) == -q(-5.5 / 2.0)
        @test isnan(dx(4.0, 2.0))
        @test isnan(dy(4.0, 2.0))
    end
    @test !(Symbolics.derivative(mod(x, 1.0), x) isa Symbolics.Differential)
    df = build_function(Symbolics.derivative(mod(x, 1.0), x), x; expression = Val(false))
    @test df(0.5) == 1
    @test isequal(Symbolics.derivative(mod(x, 1.0), y), 0)
end

struct ScaledSquare
    a::Float64
end
(s::ScaledSquare)(x) = s.a * x^2
dscaledsquare(s::ScaledSquare, x) = 2 * s.a * x
@register_symbolic dscaledsquare(s::ScaledSquare, x)
@register_derivative (s::Symbolics.SymbolicCallable{<:ScaledSquare})(x) 1 dscaledsquare(s.f, x)

struct ScaledProduct
    a::Float64
end
(s::ScaledProduct)(x, y) = s.a * x * y
dscaledproduct1(s::ScaledProduct, x, y) = s.a * y
@register_symbolic dscaledproduct1(s::ScaledProduct, x, y)
@register_derivative (s::Symbolics.SymbolicCallable{<:ScaledProduct})(x, y) 1 dscaledproduct1(s.f, x, y)

struct NoRuleCallable end

@testset "Derivative rules of symbolic callables" begin
    @variables x y t z(t) (f::ScaledSquare)(..) (g::ScaledProduct)(..) (h::NoRuleCallable)(..) k(..) (a::Any)(..)
    Dx = Differential(x)
    Dt = Differential(t)
    fs, gs = unwrap(f), unwrap(g)

    @test isequal(expand_derivatives(Dx(f(x))), dscaledsquare(fs, x))
    @test isequal(expand_derivatives(Dx(f(x^2))), 2x * dscaledsquare(fs, x^2))
    @test isequal(expand_derivatives(Dt(f(z))), dscaledsquare(fs, z) * Dt(z))
    @test isequal(Symbolics.derivative(sin(f(x)), x), cos(f(x)) * dscaledsquare(fs, x))
    @test isequal(@derivative_rule(fs(unwrap(x)), 1), unwrap(dscaledsquare(fs, x)))

    fn = build_function(Symbolics.derivative(f(x), x), fs, x; expression = Val{false})
    @test fn(ScaledSquare(3.0), 2.0) == 12.0

    # the partial derivative w.r.t. `y` has no rule, so it is needed only when `y`
    # depends on the differentiation variable
    @test isequal(expand_derivatives(Dx(g(x, y))), dscaledproduct1(gs, x, y))
    @test isequal(expand_derivatives(Dx(g(x, x))), Dx(g(x, x)))

    # symbolic functions without a callable type or without a rule are left unexpanded
    @test isequal(expand_derivatives(Dx(h(x))), Dx(h(x)))
    @test isequal(expand_derivatives(Dx(k(x))), Dx(k(x)))
    @test isequal(expand_derivatives(Dx(a(x))), Dx(a(x)))
    @test isequal(expand_derivatives(Dx(h(f(x)))), Differential(f(x))(h(f(x))) * dscaledsquare(fs, x))
    @test isequal(expand_derivatives(Dt(z)), Dt(z))
end

@testset "NormalDerivative" begin
    struct TestPiece <: Symbolics.DomainSets.Domain{Float64}
        name::Symbol
    end
    Base.show(io::IO, p::TestPiece) = print(io, "Γ_", p.name)

    @variables t x u(..) v(..)
    @variables w(..)[1:2]
    Γ = TestPiece(:wall)
    Dn = NormalDerivative(Γ)
    Dx = Differential(x)

    @testset "construction, printing and recovery" begin
        tr = u(t, Γ)
        ex = Dn(tr)
        @test ex isa Num
        @test operation(unwrap(ex)) isa NormalDerivative
        @test isequal(only(arguments(unwrap(ex))), unwrap(tr))
        @test repr(ex) == "Dn_wall(u(t, Γ_wall))"
        @test repr(Dn) == "Dn_wall"
        # fall back to printing the piece when it has no name
        @test repr(NormalDerivative(Symbolics.DomainSets.UnitInterval())) ==
            "Dn_" * repr(Symbolics.DomainSets.UnitInterval())

        # piece recovery from the term, for both operator and trace
        @test operation(unwrap(ex)).piece === Γ
        @test unwrap_const(last(arguments(only(arguments(unwrap(ex)))))) === Γ

        # array-valued traces
        arr = Dn(w(t, Γ))
        @test arr isa Symbolics.Arr
        @test operation(unwrap(arr)) isa NormalDerivative
        @test size(arr) == (2,)
    end

    @testset "equality and hashing" begin
        Dn2 = NormalDerivative(TestPiece(:wall))
        @test isequal(Dn, Dn2)
        @test hash(Dn) == hash(Dn2)
        @test !isequal(Dn, NormalDerivative(TestPiece(:other)))
        a = Dn(u(t, Γ))
        b = Dn2(u(t, TestPiece(:wall)))
        @test isequal(a, b)
        @test hash(a) == hash(b)
        @test !isequal(a, NormalDerivative(TestPiece(:other))(u(t, Γ)))
        @test isequal(2 * a + a, 3 * b)
    end

    @testset "symbolic boundary domains compare as Bool" begin
        @variables a b
        IV = Symbolics.DomainSets.ClosedInterval
        A = NormalDerivative(IV(0.0, a))
        A2 = NormalDerivative(IV(0.0, a))
        B = NormalDerivative(IV(0.0, b))
        @test isequal(A, A2) === true
        @test A == A2
        @test isequal(A, B) === false
        @test (A == B) === false
        @test hash(A) == hash(A2)
        @test !isequal(A, NormalDerivative(Symbolics.DomainSets.OpenInterval(0.0, a)))
        @test (isequal(A, A2) ? 1 : 2) == 1
        @test (isequal(A, B) ? 1 : 2) == 2
        @test isequal(NormalDerivative(IV(0.0, 1.0)), NormalDerivative(IV(0.0, 1.0)))
        @test !isequal(NormalDerivative(IV(0.0, 1.0)), NormalDerivative(IV(0.0, 2.0)))
    end

    @testset "expand_derivatives leaves it untouched" begin
        ex = Dn(u(t, Γ))
        @test isequal(expand_derivatives(ex), ex)
        ex2 = 2 * Dn(u(t, Γ)) + u(t, Γ)
        @test isequal(expand_derivatives(ex2), ex2)
        # a normal derivative is not constant: derivatives of it stay unevaluated, never 0
        Dt = Differential(t)
        @test isequal(expand_derivatives(Dt(ex)), Dt(ex))
        @test isequal(expand_derivatives(Dt(2 * ex)), 2 * Dt(ex))
    end

    @testset "mismatched pieces are not an error here" begin
        ex = NormalDerivative(TestPiece(:a))(u(t, TestPiece(:b)))
        @test operation(unwrap(ex)).piece == TestPiece(:a)
        @test unwrap_const(last(arguments(only(arguments(unwrap(ex)))))) == TestPiece(:b)
    end

    @testset "substitution through operators" begin
        Dt = Differential(t)
        rule = u(t, Γ) => u(t, x)
        dn = Dn(u(t, Γ))
        @test isequal(substitute(dn, rule), dn)
        @test isequal(Symbolics.substitute_in_deriv(dn, rule), Dn(u(t, x)))
        @test isequal(Symbolics.substitute_in_deriv(2 * dn + 1, rule), 2 * Dn(u(t, x)) + 1)
        # Differential behaviour is unchanged by the filter extension
        dd = Dt(u(t, x))
        @test isequal(substitute(dd, u(t, x) => v(t, x)), dd)
        @test isequal(Symbolics.substitute_in_deriv(dd, u(t, x) => v(t, x)), Dt(v(t, x)))
        # explicit rules for the operator itself are honored
        Dn_other = NormalDerivative(TestPiece(:other))
        @test isequal(substitute(Dn, Dict(Dn => Dn_other)), Dn_other)
        @test isequal(Symbolics.substitute_in_deriv(Dn(u(t, Γ)), Dict(Dn => Dn_other)), Dn_other(u(t, Γ)))
        # operators defined elsewhere stay opaque, as with plain `substitute`
        opaque_term = Symbolics.STerm(Op(), [unwrap(x)]; type = Real, shape = UnitRange{Int}[])
        @test isequal(Symbolics.substitute_in_deriv(opaque_term, Dict(unwrap(x) => 2)), opaque_term)
        @test isequal(Symbolics.substitute_in_deriv_and_depvar(opaque_term, Dict(unwrap(x) => 2)), opaque_term)
        # nested operators
        nested = Dt(Dn(u(t, Γ)))
        @test isequal(substitute(nested, rule), nested)
        @test isequal(Symbolics.substitute_in_deriv(nested, rule), Dt(Dn(u(t, x))))
    end
end

## Vector Calculus
let
    @variables x[1:3] y[1:3]

    # `E = false` (default) builds a lazy term headed by the operator;
    # `E = true` expands the operator into `Differential`s at application.
    @variables f
    gf = Grad{false}(x)(f)
    @test gf isa Arr{Num, 1}
    @test operation(unwrap(gf)) isa Grad{false}
    @test all(
        isequal.(
            Grad{true}(x)(f),
            [Differential(x[1])(f), Differential(x[2])(f), Differential(x[3])(f)],
        )
    )
    @test isequal(
        scalarize(expand_derivatives(gf)),
        scalarize(expand_derivatives.(Grad{true}(x)(f))),
    )

    ∇ = Grad{false}(x)
    ∇e = Grad{true}(x)

    out = ∇ ⋅ y
    @test isequal(out, Divergence{false}(x)(y))
    @test isequal(
        Divergence{true}(x)(y),
        Differential(x[1])(y[1]) + Differential(x[2])(y[2]) + Differential(x[3])(y[3]),
    )

    out = ∇ × y
    @test isequal(out, Curl{false}(x)(y))
    @test all(
        isequal.(
            Curl{true}(x)(y), [
                Differential(x[2])(y[3]) - Differential(x[3])(y[2]),
                Differential(x[3])(y[1]) - Differential(x[1])(y[3]),
                Differential(x[1])(y[2]) - Differential(x[2])(y[1]),
            ]
        )
    )


    out = (∇e ⋅ ∇e).(scalarize(y))
    @test all(
        isequal.(
            out,
            [
                Differential(x[1])(Differential(x[1])(y[1])) + Differential(x[2])(Differential(x[2])(y[1])) + Differential(x[3])(Differential(x[3])(y[1])),
                Differential(x[1])(Differential(x[1])(y[2])) + Differential(x[2])(Differential(x[2])(y[2])) + Differential(x[3])(Differential(x[3])(y[2])),
                Differential(x[1])(Differential(x[1])(y[3])) + Differential(x[2])(Differential(x[2])(y[3])) + Differential(x[3])(Differential(x[3])(y[3])),
            ],
        ),
    )


    out = (∇e × ∇e).(scalarize(y))
    @test all(
        isequal.(
            out,
            [
                [
                    Differential(x[2])(Differential(x[3])(y[i])) - Differential(x[3])(Differential(x[2])(y[i])),
                    Differential(x[3])(Differential(x[1])(y[i])) - Differential(x[1])(Differential(x[3])(y[i])),
                    Differential(x[1])(Differential(x[2])(y[i])) - Differential(x[2])(Differential(x[1])(y[i])),
                ] for i in 1:3
            ],
        ),
    )

    # Mixed partials are not reordered symbolically, so check the identities on concrete
    # fields: ∇×∇ vanishes, and ∇×(∇×v) == ∇(∇⋅v) - Δv.
    @variables p q r
    ∇pqr = Grad{false}([p, q, r])
    v = [p^2 * q * r, p * q^3 + sin(r), cos(p) * r^2]
    cg = ∇pqr × ∇pqr
    @test all(iszero, reduce(vcat, scalarize.(expand_derivatives.(cg.(v)))))
    curlcurl = expand_derivatives.(scalarize(Curl{false}([p, q, r])(Curl{false}([p, q, r])(v))))
    graddiv_minus_lap = scalarize(expand_derivatives(Grad{false}([p, q, r])(Divergence{false}([p, q, r])(v)))) .-
        expand_derivatives.(Laplacian{false}([p, q, r]).(v))
    @test all(iszero, simplify.(Num.(curlcurl .- graddiv_minus_lap)))

    @variables a b
    D = Grad{false}([a, b])
    @test D == Grad{false}([a, b])
    @test D != Grad{true}([a, b])
    @test hash(D) == hash(Grad{false}([a, b]))
    @test get(Dict(D => 1), Grad{false}([a, b]), :missing) == 1
    @test isequal(Divergence{false}(x)(y), LinearAlgebra.dot(∇, y))
    @test_throws MethodError Grad{false}([a])(Grad{false}([a, b]))
    @test_throws ArgumentError LinearAlgebra.dot(Grad{false}([a]), Grad{false}([a, a]))(1)
    @test_throws ArgumentError LinearAlgebra.dot(Grad{false}([a, a]), Grad{false}([a]))(1)
    @variables c[1:3]
    @test_throws ArgumentError LinearAlgebra.cross(Grad{false}([c[1], c[2]]), Grad{false}(c))(1)
    @variables d4[1:4]
    for vars in ([c[1]], collect(d4))
        err = try
            LinearAlgebra.cross(Grad{false}(vars), [a, b])
        catch e
            e
        end
        @test err isa DimensionMismatch
        @test occursin("2 or 3", err.msg)
    end
    @test_throws ArgumentError LinearAlgebra.cross(Grad{false}(c), Grad{false}([c[1], c[2]]))(1)
    @test_throws ArgumentError Curl{false}([c[1]])
    @test_throws ArgumentError Curl{false}([c[1], c[2], c[3], c[3]])
    @test_throws ArgumentError Grad{false}([a, b])([a, b])
    @test_throws ArgumentError Divergence{false}([a, b])(a)
    @test_throws ArgumentError Divergence{false}([a, b])(c)
    # `∇ × v` over two variables is the scalar curl, sharing `Curl`'s definition.
    @variables w2[1:2]
    for E in (false, true)
        ∇ab = Grad{E}([a, b])
        v2 = [a^2 * b, b^3 + a]
        for field in (v2, Num.(v2), unwrap.(v2), w2)
            @test isequal(LinearAlgebra.cross(∇ab, field), Curl{E}([a, b])(field))
            @test isequal(∇ab × field, Curl{E}([a, b])(field))
        end
        @test typeof(∇ab × v2) == typeof(Curl{E}([a, b])(v2))
        @test isequal(expand_derivatives(∇ab × v2), 1 - a^2)
        @test iszero(expand_derivatives(Num(∇ab × Num[a, b])))
        # Mixed partials are not reordered symbolically, but `∇ × ∇` vanishes on expansion.
        cg2 = ∇ab × ∇ab
        @test cg2 == Curl{E}([a, b]) ∘ ∇ab
        @test iszero(expand_derivatives(Num(cg2(a^2 * b))))
    end
    @test operation(unwrap(Grad{false}([a, b]) × [a, b])) isa Curl{false, 2}
    # `Curl` also accepts two independent variables, producing the scalar
    # curl `D(vars[1])(v[2]) - D(vars[2])(v[1])` of a 2-vector field.
    c2 = Curl{false}([a, b])
    w = [a^2 * b, b^3 + a]
    @test operation(unwrap(c2(w))) isa Curl{false}
    @test isequal(Curl{true}([a, b])(w), Differential(a)(w[2]) - Differential(b)(w[1]))
    @test isequal(expand_derivatives(c2(w)), 1 - a^2)
    @test iszero(expand_derivatives(Num(c2([a, b]))))
    @test iszero(expand_derivatives(Num((c2 ∘ Grad{false}([a, b]))(a^2 * b))))
    @test isequal(expand_derivatives(Differential(a)(c2(w))), -2a)
    @test c2 == Curl{false}([a, b])
    @test hash(c2) == hash(Curl{false}([a, b]))
    @test c2 != Curl{false}([a, b, c[1]])
    @test_throws ArgumentError Curl{false}([a, b])([a, b, c[1]])
    @test_throws ArgumentError Curl{false}(c)([a, b])
    @test_throws ArgumentError Curl{false}([a, b])(a)
    f = a^2 + b^2
    grad = Grad{false}([a, b])(f)
    @test grad isa Arr{Num, 1}
    @test isequal(expand_derivatives.(scalarize(grad)), Num[2a, 2b])
    lap = Laplacian{false}([a, b])(f)
    @test lap isa Num
    @test isequal(expand_derivatives(lap), 4)
    @test isequal(expand_derivatives.(scalarize(Grad{false}([a, b])(1))), Num[0, 0])
    @test isequal(expand_derivatives.(scalarize(Grad{false}([a, b])(2.5))), Num[0, 0])
    @test isequal(expand_derivatives(Laplacian{false}([a, b])(1)), 0)
    directional = LinearAlgebra.dot([1, 2], Grad{false}([a, b]))
    @test isequal(expand_derivatives.(directional.([a^2, b^2])), Num[2a, 4b])
    @test isequal(expand_derivatives(directional(a^2 + b^2)), 2a + 4b)
    @test_throws DimensionMismatch LinearAlgebra.dot([1, 2, 3], Grad{false}([a, b]))
    @test sprint(show, Grad{false}([a, b])) == "∇"
    @test sprint(show, Divergence{false}(x)(y)) == "∇⋅(y)"
    @test occursin("∇(a^2 + b^2)", sprint(show, grad))
    @test occursin("∇×(y)", sprint(show, ∇ × y))
end

@testset "Lazy and eager vector operators of array-valued arguments" begin
    @variables a b c k(a, b, c) u(a, b, c)
    Dd(v, f) = Differential(v)(f)
    for vars in ([a, b], [a, b, c])
        G = Grad{false}(vars)
        d = Divergence{false}(vars)
        div_k_gradu = sum(Dd(vi, k * Dd(vi, u)) for vi in vars)
        twice = sum(2 * Dd(vi, Dd(vi, u)) for vi in vars)
        for (arg, expected) in ((k * G(u), div_k_gradu), (2 * G(u), twice), (G(u) + G(u), twice))
            @test isequal(expand_derivatives(d(arg)), expand_derivatives(expected))
            @test isequal(expand_derivatives(Divergence{true}(vars)(unwrap(arg))), expand_derivatives(expected))
        end
    end
    # 3D and 2D curl of k∇u, eager and lazy
    ∇3 = Grad{false}([a, b, c])
    curl_k_gradu = [
        Dd(b, k * Dd(c, u)) - Dd(c, k * Dd(b, u)),
        Dd(c, k * Dd(a, u)) - Dd(a, k * Dd(c, u)),
        Dd(a, k * Dd(b, u)) - Dd(b, k * Dd(a, u)),
    ]
    @test isequal(scalarize(expand_derivatives(Curl{false}([a, b, c])(k * ∇3(u)))), expand_derivatives.(curl_k_gradu))
    @test isequal(expand_derivatives.(Curl{true}([a, b, c])(unwrap(k * ∇3(u)))), expand_derivatives.(curl_k_gradu))
    curl2 = expand_derivatives(Dd(a, k * Dd(b, u)) - Dd(b, k * Dd(a, u)))
    ∇2 = Grad{false}([a, b])
    @test isequal(expand_derivatives(Curl{false}([a, b])(k * ∇2(u))), curl2)
    @test isequal(expand_derivatives(Curl{true}([a, b])(unwrap(k * ∇2(u)))), curl2)
    # unknown-length vectors are indexed rather than scalarized, numeric components are accepted
    @variables v::Vector{Real} z[1:2]
    @test isequal(Curl{true}([a, b])(unwrap(v)), unwrap(Dd(a, v[2]) - Dd(b, v[1])))
    @test isequal(Symbolics._scalarized(unwrap(v)), unwrap(v))
    @test Curl{true}([a, b])(unwrap((_ -> 1).(z))) isa Symbolics.SymbolicT
    @test Symbolics._scalarized(unwrap((_ -> 1).(z))) isa Vector{Symbolics.SymbolicT}
    @variables y[1:2] u::Vector{Real}
    @test Divergence{true}([a, b])(unwrap(y + u)) isa Symbolics.SymbolicT
    @inferred Union{Symbolics.SymbolicT, Vector{Symbolics.SymbolicT}} Symbolics._scalarized(unwrap(z))
end

@testset "Vector Laplacian" begin
    @variables a b c w(..)[1:3] s(..)[1:2]
    for (vars, field) in (([a, b, c], w(a, b, c)), ([a, b], s(a, b)))
        n = length(vars)
        Dd2(v, f) = Differential(v)(Differential(v)(f))
        expected = [sum(Dd2(vi, field[i]) for vi in vars) for i in 1:n]
        for E in (false, true)
            L = Laplacian{E}(vars)
            for input in (field, collect(field))
                res = L(input)
                if input isa Arr
                    E ? (@test res isa Vector{Num}) : (@test res isa Arr{Num, 1})
                else
                    @test res isa Vector{Num}
                end
                @test isequal(expand_derivatives.(scalarize(res)), expand_derivatives.(expected))
                (E || !(input isa Arr)) || @test isequal(scalarize(expand_derivatives(res)), expand_derivatives.(expected))
            end
        end
    end
    # scalar behaviour
    @test Laplacian{false}([a, b])(a^2 + b^2) isa Num
    @test isequal(expand_derivatives(Laplacian{false}([a, b])(a^2 + b^2)), 4)
    @test isequal(Laplacian{true}([a, b])(a^2), Differential(a)(Differential(a)(a^2)) + Differential(b)(Differential(b)(a^2)))
    # complex components apply to the real and imaginary parts
    @variables x y
    cplx = [complex(x^3, y^4), complex(y^3, -x^4)]
    for E in (false, true)
        res = Laplacian{E}([x, y])(cplx)
        @test res isa Vector{Complex{Num}}
        @test isequal(expand_derivatives.(real.(res)), [6x, 6y])
        @test isequal(expand_derivatives.(imag.(res)), [12y^2, -12x^2])
    end
    # non-vector fields
    @variables M[1:2, 1:2] v::Vector{Real}
    for E in (false, true)
        L = Laplacian{E}([a, b])
        @test_throws ArgumentError L(M)
        @test_throws ArgumentError L(unwrap(M))
        @test_throws ArgumentError L([a b; b a])
        @test_throws ArgumentError L(unwrap(v))
    end
end

@testset "Laplacian is its own operator" begin
    @variables a b c f(a, b) g(..)[1:3] h(..)
    vars = [a, b]
    for E in (false, true)
        L = Laplacian{E}(vars)
        @test L isa Laplacian{E}
        @test L.grad == Grad{E}(vars) && L.div == Divergence{E}(vars)
        @test sprint(show, L) == "∇⋅∇"
        @test nameof(L) == Symbol("∇⋅∇")
    end
    @test dot(Grad{false}(vars), Grad{false}(vars)) isa Laplacian{false}
    @test Laplacian(vars) isa Laplacian{false}
    @test Divergence{false}(vars)(Grad{false}(vars)) isa Laplacian{false}
    # mismatched or reordered variables are not a Laplacian
    @variables mx my
    mixed = mx^2 * my + mx * my^2
    exact_mixed = 2mx + 2my
    for E in (false, true)
        @test_throws ArgumentError Laplacian{E}(Grad{E}([mx, my]), Divergence{E}([my, mx]))
        @test_throws ArgumentError Laplacian{E}(Grad{E}([mx, my]), Divergence{E}([mx, c]))
        @test_throws ArgumentError Laplacian{E}(Grad{E}([mx, my]), Divergence{E}([mx, my, c]))
        @test Laplacian{E}(Grad{E}([mx, my]), Divergence{E}([my, mx]); check = false) isa Laplacian{E}
        @test Laplacian{E}(Grad{E}([mx, my]), Divergence{E}([mx, my, c]); check = false) isa Laplacian{E}
        unchecked = Laplacian{E}(Grad{E}([mx, my]), Divergence{E}([my, mx]); check = false)
        @test isequal(expand_derivatives(unchecked(mx * my)), 2)
        composed = Divergence{E}([my, mx])(Grad{E}([mx, my]))
        @test !(composed isa Laplacian)
        @test isequal(expand_derivatives(composed(mixed)), 4mx + 4my)
    end
    lazy_mixed = Divergence{false}([my, mx])(Grad{false}([mx, my]))(mixed)
    @test Symbolics.is_laplacian(lazy_mixed) === false
    @test isequal(expand_derivatives(Laplacian{false}([mx, my])(mixed)), exact_mixed)
    @test isequal(Laplacian{true}([mx, my])(mixed) |> expand_derivatives, exact_mixed)
    # display, as shown in the manual
    @variables dx dy dz
    @test sprint(show, (Grad([dx, dy, dz]) ⋅ Grad([dx, dy, dz]))(dx^2 + dy^2 + dz^2)) == "∇⋅∇(dx^2 + dy^2 + dz^2)"
    # hash and equality
    @test Laplacian(vars) == Laplacian(vars) && hash(Laplacian(vars)) == hash(Laplacian(vars))
    @test Laplacian(vars) != Laplacian([a, c])
    @test Laplacian{false}(vars) != Laplacian{true}(vars)
    # constructor validation
    @test_throws ArgumentError Laplacian{false}([a, 1])
    @test_throws ArgumentError Laplacian{true}([a, 1])
    @test Laplacian{false}([a, 1]; check = false) isa Laplacian{false}
    # lazy terms
    lap_f = unwrap(Laplacian(vars)(f))
    @test iscall(lap_f) && operation(lap_f) isa Laplacian{false}
    @test SymbolicUtils.symtype(lap_f) == Real && isempty(SymbolicUtils.shape(lap_f))
    @test isequal(expand_derivatives(Laplacian(vars)(f)), expand_derivatives(Differential(a)(Differential(a)(f)) + Differential(b)(Differential(b)(f))))
    @test isequal(
        expand_derivatives(Differential(a)(Laplacian(vars)(f))),
        expand_derivatives(Differential(a)(Differential(a)(Differential(a)(f)) + Differential(b)(Differential(b)(f)))),
    )
    # the vector Laplacian of a field is the sum of explicit second partials of each component
    Dd2(v, fi) = Differential(v)(Differential(v)(fi))
    expected_g = [sum(Dd2(vi, g(a, b, c)[i]) for vi in (a, b, c)) for i in 1:3]
    @test isequal(expand_derivatives.(scalarize(Laplacian{false}([a, b, c])(g(a, b, c)))), expand_derivatives.(expected_g))
    concrete = [a^2 * b, b^3 * c, a * c^2]
    @test isequal(expand_derivatives.(scalarize(Laplacian{false}([a, b, c])(concrete))), [2b, 6b * c, 2a])
    # `substitute` rebuilds the lazy term, so a field substitution works
    @variables x y uxy(..)
    sub = substitute(Laplacian([x, y])(uxy(x, y)), Dict(uxy(x, y) => x^2 * y))
    @test isequal(expand_derivatives(sub), 2y)
end

@testset "An outer derivative expands the inner lazy vector operator first" begin
    @variables x
    @register_symbolic lap_opaque(x)
    Dx = Differential(x)
    for L in (Laplacian([x]), dot(Grad([x]), Grad([x])))
        @test isequal(expand_derivatives(Dx(L(x))), 0)
        @test isequal(expand_derivatives(Dx(L(sin(x)))), -cos(x))
        @test_throws Symbolics.DerivativeNotDefinedError expand_derivatives(Dx(L(lap_opaque(x))); throw_no_derivative = true)
    end
    # the other lazy operators are also expanded before the outer differential
    @variables y z
    @test isequal(unwrap_const(expand_derivatives(Dx(Divergence([x])([x^2])))), 2)
    @test isequal(expand_derivatives(Dx(Divergence([x])(Grad([x])(sin(x))))), -cos(x))
    @test isequal(expand_derivatives(Dx(Curl([x, y])([x^2 * y, x * y^3]))), -2x)
    @test isequal(scalarize(expand_derivatives(Dx(Grad([x, y])(x^2 * y)))), [2y, 2x])
    @test isequal(scalarize(expand_derivatives(Dx(Curl([x, y, z])([x^2, x * y, x^3])))), [0, -6x, 0])
end

@testset "Laplacian broadcasts as a scalar and composes with `Differential`" begin
    @variables x y
    for E in (false, true), L in (Laplacian{E}([x, y]), dot(Grad{E}([x, y]), Grad{E}([x, y])))
        @test isequal(broadcast((op, f) -> expand_derivatives(op(f)), L, [x^2, y^3]), [2, 6y])
        @test isequal(expand_derivatives((L * Differential(x))(x^4 + y^4)), 24x)
        @test isequal(expand_derivatives((Differential(x) * L)(x^4 + y^4)), 24x)
    end
end

@testset "Vector Laplacian of a known-length sum with an unknown-length vector" begin
    @variables x y u::Vector{Real}
    field = Symbolics.Arr([x^3, y^4]) + u
    for E in (false, true)
        @test isequal(expand_derivatives.(scalarize(Laplacian{E}([x, y])(field))), [6x, 12y^2])
    end
    # the result is one-based whatever the axes of the field
    @variables w[0:1]
    for E in (false, true)
        @test axes(Laplacian{E}([x, y])(w)) == (1:2,)
    end
end

@testset "Scaled and summed known-length vector fields are split operand by operand" begin
    @variables x y k u::Vector{Real}
    same(a, b) = isequal(unwrap_const(unwrap(a)), unwrap_const(unwrap(b)))
    A = Symbolics.Arr([x^3, y^4])
    fields = (2 * (A + u), (A + u) * 2, 2 * (A + u) + k * (Symbolics.Arr([x, y]) + u))
    divs = (6x^2 + 8y^3, 6x^2 + 8y^3, 6x^2 + 8y^3 + 2k)
    for (field, div) in zip(fields, divs), E in (false, true)
        @test same.(expand_derivatives.(scalarize(Laplacian{E}([x, y])(field))), [12x, 24y^2]) == [true, true]
        @test same(expand_derivatives(Divergence{E}([x, y])(E ? unwrap(field) : field)), div)
        @test same(expand_derivatives(Curl{E}([x, y])(E ? unwrap(field) : field)), 0)
    end
    @test same(expand_derivatives(Divergence([x, y])(-(A + u))), -3x^2 - 4y^3)
end

@testset "Elementwise vector fields with an unknown-length operand split down to their leaves" begin
    @variables x y k u::Vector{Real} U(..)::Vector{Real}
    Dx, Dy = Differential(x), Differential(y)
    a = [x^2 * y, x * y^2]
    # each form applies to the arrays and, componentwise, to their scalar entries
    forms = [
        (p, w) -> p + w,
        (p, w) -> 2 * (p + w),
        (p, w) -> (p + w) * k,
        (p, w) -> (p + w) / 2,
        (p, w) -> (p + w) / k,
        (p, w) -> -(p + w),
        (p, w) -> p + 2w,
        (p, w) -> p + w / k,
        (p, w) -> 2 * (p + k * (p + w)) + p / 3,
    ]
    for W in (u, U(x, y)), (j, form) in enumerate(forms), E in (false, true)
        field = form(Symbolics.Arr(a), W)
        arg = E ? unwrap(field) : field
        c = [form(a[i], W[i]) for i in 1:2]
        lap(ci) = Dx(Dx(ci)) + Dy(Dy(ci))
        @test isequal(expand_derivatives(Divergence{E}([x, y])(arg)), expand_derivatives(Dx(c[1]) + Dy(c[2])))
        @test isequal(expand_derivatives(Curl{E}([x, y])(arg)), expand_derivatives(Dx(c[2]) - Dy(c[1])))
        @test isequal(expand_derivatives.(scalarize(Laplacian{E}([x, y])(field))), expand_derivatives.(lap.(c)))
    end
    # an array expression that cannot be split is an error, not an array reaching differentiation
    @variables M[1:2, 1:2]
    for W in (u, U(x, y)), E in (false, true)
        field = M * W + Symbolics.Arr(a)
        arg = E ? unwrap(field) : field
        @test_throws ArgumentError expand_derivatives(Divergence{E}([x, y])(arg))
        @test_throws ArgumentError expand_derivatives(Curl{E}([x, y])(arg))
        @test_throws ArgumentError expand_derivatives(Laplacian{E}([x, y])(field))
    end
end

@testset "Operands with offset axes are paired by position" begin
    @variables x y k a[0:1] b[0:1]
    Dx, Dy = Differential(x), Differential(y)
    P = Symbolics.Arr([x^2 * y, x * y^2])
    p = [x^2 * y, x * y^2]
    cases = [
        (a + b, [a[0] + b[0], a[1] + b[1]]),
        (a + P, [a[0] + p[1], a[1] + p[2]]),
        (2 * (a + b) + P, [2 * (a[0] + b[0]) + p[1], 2 * (a[1] + b[1]) + p[2]]),
        (k * a + P / 2, [k * a[0] + p[1] / 2, k * a[1] + p[2] / 2]),
    ]
    lap(ci) = Dx(Dx(ci)) + Dy(Dy(ci))
    for (field, c) in cases, E in (false, true)
        arg = E ? unwrap(field) : field
        @test isequal(expand_derivatives.(scalarize(Laplacian{E}([x, y])(field))), expand_derivatives.(lap.(c)))
        @test isequal(expand_derivatives(Divergence{E}([x, y])(arg)), expand_derivatives(Dx(c[1]) + Dy(c[2])))
        @test isequal(expand_derivatives(Curl{E}([x, y])(arg)), expand_derivatives(Dx(c[2]) - Dy(c[1])))
    end
end

@testset "Vector Laplacian of a vector with offset axes is one-based" begin
    @variables x y
    for E in (false, true)
        res = Laplacian{E}([x, y])(Base.IdentityUnitRange(0:1))
        @test res isa Vector{Num} && axes(res) == (Base.OneTo(2),)
        @test isequal(expand_derivatives.(res), [0, 0])
    end
end

@testset "An outer derivative of an array literal applies to each element" begin
    @variables x y a[0:1]
    Dx = Differential(x)
    @test isequal(scalarize(expand_derivatives(Dx(Laplacian([x, y])(a)))), [0, 0])
    @test isequal(scalarize(expand_derivatives(Dx(Laplacian([x, y])(Symbolics.Arr([x^3, y^4]))))), [6, 0])
    @test isequal(scalarize(expand_derivatives(Dx(Symbolics.Arr([x^2, y])))), [2x, 0])
end

@testset "Vector Laplacian of a numeric complex vector" begin
    @variables x y
    for E in (false, true)
        res = Laplacian{E}([x, y])(ComplexF64[1 + 2im, 3 - im])
        @test isequal(expand_derivatives.(res), [complex(Num(0), Num(0)), complex(Num(0), Num(0))])
    end
end

@testset "`derivative` applies a `Laplacian` to the variable" begin
    @variables x y
    for E in (false, true), L in (Laplacian{E}([x]), Laplacian{E}([x, y])), v in (x, unwrap(x))
        res = Symbolics.derivative(L, v)
        @test res isa Num && isequal(res, 0)
    end
    @test_throws TypeError Symbolics.derivative(Laplacian([x]), 1)
    # ∂²exp(x)/∂x² is exp(x), whose derivative with respect to exp(x) is one
    for E in (false, true)
        res = Symbolics.derivative(Laplacian{E}([x]), exp(x); simplify = true)
        @test res isa Num && isequal(res, 1)
        res = Symbolics.derivative(Laplacian{E}([x]), exp(x); throw_no_derivative = true)
        @test res isa Num && isequal(res, 1)
    end
    @test_throws TypeError Symbolics.derivative(Laplacian([x]), 1; simplify = true)
end

@testset "Slices of computed vector fields are split through their parent" begin
    @variables x y z u[1:3] w[0:2]
    A = x * Symbolics.Arr([x^2, y^2, x^3, y^3])
    # each field with its components
    cases = [
        (A[1:2], [x^3, x * y^2]),
        (A[2:3], [x * y^2, x^4]),
        ((x * u)[2:3], [x * u[2], x * u[3]]),
        ((y * w)[1:2], [y * w[1], y * w[2]]),
        (2 * A[1:3][2:3], [2x * y^2, 2x^4]),
    ]
    Dx, Dy = Differential(x), Differential(y)
    lap(ci) = Dx(Dx(ci)) + Dy(Dy(ci))
    for (field, c) in cases, E in (false, true)
        arg = E ? unwrap(field) : field
        @test isequal(expand_derivatives.(scalarize(Laplacian{E}([x, y])(field))), expand_derivatives.(lap.(c)))
        @test isequal(expand_derivatives(Divergence{E}([x, y])(arg)), expand_derivatives(Dx(c[1]) + Dy(c[2])))
        @test isequal(expand_derivatives(Curl{E}([x, y])(arg)), expand_derivatives(Dx(c[2]) - Dy(c[1])))
    end
    # whole-vector slices and the 3-component curl
    c = [x^3, x * y^2, x^4]
    for field in (A[1:3], (x * Symbolics.Arr([x^2, y^2, x^3]))[:]), E in (false, true)
        @test isequal(expand_derivatives.(scalarize(Laplacian{E}([x, y, z])(field))), [6x, 2x, 12x^2])
        curl = expand_derivatives(Curl{E}([x, y, z])(E ? unwrap(field) : field))
        @test isequal(expand_derivatives.(scalarize(curl)), [0, -4x^3, y^2])
    end
end

@testset "Splitting a slice does not build the rest of its parent" begin
    @variables x s[1:10] t[1:10_000]
    split_bytes(field) = (Symbolics._scalarized(field); @allocated Symbolics._scalarized(field))
    for slice_of in (v -> v[2:3], v -> (x * v)[2:3])
        @test split_bytes(unwrap(slice_of(t))) < 10 * split_bytes(unwrap(slice_of(s)))
    end
    # slices of a plain array variable, including `Colon` and offset axes
    @variables u[1:3] w[0:2]
    for (slice, components) in ((u[:], [u[1], u[2], u[3]]), (w[1:2], [w[1], w[2]]))
        @test isequal(Symbolics._scalarized(unwrap(slice)), unwrap.(components))
    end
end

@testset "Slices over a matrix product are not split through it" begin
    @variables x y M[1:3, 1:3] u::Vector{Real} v[1:3]
    P = M * u
    fields = [
        P[1:2], P[1:3][1:2], (P + v)[1:2], (x * P)[1:3][1:2] - (x * P)[1:2] + P[1:2],
        (2 * P[1:3])[1:2], 2 * P[1:2], (P[1:3] + v)[1:2],
    ]
    for field in fields, E in (false, true)
        arg = E ? unwrap(field) : field
        @test all(Symbolics._iszero, expand_derivatives.(scalarize(Laplacian{E}([x, y])(field))))
        @test Symbolics._iszero(expand_derivatives(Divergence{E}([x, y])(arg)))
        @test Symbolics._iszero(expand_derivatives(Curl{E}([x, y])(arg)))
    end
    # differentiating these quotients is unsupported, but splitting them must not throw
    for field in ((P / x)[1:2], ((P + v) / x)[1:2], (P[1:3] / x)[1:2])
        @test length(Symbolics._scalarized(unwrap(field))) == 2
    end
end

@testset "Slicing a large matrix product does not expand all of it" begin
    function split_bytes(n)
        @variables M[1:n, 1:n] u[1:n] v[1:n]
        fields = map(unwrap, ((M * u)[1:2], (M * u + v)[1:2], (2 * (M * u)[1:n])[1:2]))
        return map(field -> @allocated(Symbolics._scalarized(field)), fields)
    end
    split_bytes(3)
    # expanding the whole product takes hundreds of megabytes
    @test all(<(10^7), split_bytes(256))
end

@testset "Splitting a complete slice reuses its scalarization" begin
    @variables x y U(..)[1:10_001]
    field = unwrap(U(x, y)[2:3])
    @test isequal(Symbolics._scalarized(field), unwrap.([U(x, y)[2], U(x, y)[3]]))
    Symbolics.SU.scalarize(field)
    scalarize_bytes = @allocated Symbolics.SU.scalarize(field)
    split_bytes = @allocated Symbolics._scalarized(field)
    @test split_bytes <= scalarize_bytes + 512
end

@testset "Slices under `:` select the elements they were sliced to" begin
    @variables x y u[1:8] w[0:5] v[-2:3] h(..)[0:5] N[0:5, 3:4] M[1:6, 1:3] g(..)[1:3]
    for E in (false, true)
        field = (x * w[:])[2:3]
        @test isequal(expand_derivatives(Divergence{E}([x, y])(field)), w[2])
        @test isequal(expand_derivatives(Curl{E}([x, y])(field)), w[3])
        lap = Laplacian{E}([x, y])((x^2 * w[:])[2:3])
        @test isequal(expand_derivatives.(scalarize(lap)), [2w[2], 2w[3]])
    end
    # each field with its components
    cases = [
        (w[:], [w[i] for i in 0:5]),
        (v[:], [v[i] for i in -2:3]),
        (w[:][:], [w[i] for i in 0:5]),
        (h(x)[:], [h(x)[i] for i in 0:5]),
        (N[:, 3], [N[i, 3] for i in 0:5]),
        (u[2:6][:], [u[i] for i in 2:6]),
        (u[2:6][:][2:4], [u[i] for i in 3:5]),
        (w[1:4][:], [w[i] for i in 1:4]),
        (M[2:5, :][:, 2], [M[i, 2] for i in 2:5]),
        (N[1:4, :][:, 4], [N[i, 4] for i in 1:4]),
        (w[:] + u[1:6], [w[i - 1] + u[i] for i in 1:6]),
        (w[:] / y, [w[i] / y for i in 0:5]),
        ((x * w[:])[:], [x * w[i] for i in 0:5]),
        ((x * w[:])[1:4], [x * w[i] for i in 1:4]),
    ]
    for (field, components) in cases
        components = unwrap.(components)
        @test isequal(Symbolics._scalarized(unwrap(field)), components)
        offset = first(only(Symbolics.SU.shape(unwrap(field)))) - 1
        selected = Symbolics._scalarized(unwrap(x * field)[(2:3) .+ offset])
        @test isequal(selected, [unwrap(x) * c for c in components[2:3]])
    end
    # a symbolic index leaves a slice of a slice nested
    @variables i::Int P[0:5, 2:9]
    nested = [
        (M[i, 1:3][:], [M[i, j] for j in 1:3]),
        (M[i, 1:3][:][2:3], [M[i, j] for j in 2:3]),
        (M[2:6, i][:][2:4], [M[j, i] for j in 3:5]),
        (M[:, 2:3][i, :][:], [M[i, j] for j in 2:3]),
        (P[i, 3:8][:][2:4], [P[i, j] for j in 4:6]),
    ]
    for (field, components) in nested
        components = unwrap.(components)
        @test isequal(Symbolics._scalarized(unwrap(field)), components)
        @test isequal(Symbolics._scalarized(unwrap(x * field)[1:2]), [unwrap(x) * c for c in components[1:2]])
        @test isequal(expand_derivatives(Divergence{true}([x, y])(unwrap(x * field)[1:2])), components[1])
    end
    # nested slices which SymbolicUtils indexes correctly stay supported in computed vectors
    for field in (sin.(M)[i, 1:3][2:3], sin.(M)[2:6, i][2:4][2:3], sin.(g(M[i, :])), sin.(w[:][2:4][:]), sin.(g(w[:])))
        components = Symbolics.SU.scalarize(unwrap(field))
        @test isequal(Symbolics._scalarized(unwrap(field)), components[1:length(components)])
    end
    field = sin.(M)[i, 1:3][2:3]
    @test isequal(Symbolics._scalarized(unwrap(field)), unwrap.([sin(M[i, 2]), sin(M[i, 3])]))
    for E in (false, true)
        arg = E ? unwrap(x * field) : x * field
        @test isequal(expand_derivatives(Divergence{E}([x, y])(arg)), sin(M[i, 2]))
    end
    # computed vectors over such a slice cannot be split without selecting the wrong elements
    # until SymbolicUtils#1225: remove the throw branch after the release that contains it.
    # `w[:]` keeps the axes `0:5`.
    guarded = [
        (sin.(u[2:6][:]), [sin(u[i]) for i in 2:6]),
        (sin.(w[:][1:3][:]), [sin(w[i]) for i in 1:3]),
        (sin.(u)[2:6][:], [sin(u[i]) for i in 2:6]),
        (M[:, 1:3] * u[2:4][:], [sum(M[i, j] * u[j + 1] for j in 1:3) for i in 1:6]),
        (sin.(u[2:6][:])[2:3], [sin(u[i]) for i in 3:4]),
    ]
    for (field, components) in guarded
        split = try
            Symbolics._scalarized(unwrap(field))
        catch err
            err
        end
        @test split isa ArgumentError || isequal(split, unwrap.(components))
    end
end

@testset "Slices of stored vectors under a pushed-through slice" begin
    @variables x u[1:6] w[0:5] z::Vector{Real} g(..)[1:6] M[1:6, 1:3]
    G = Grad{false}([u[1], u[2], u[3]])(x)
    lit = Symbolics.Arr([x, x^2, x^3, x^4])
    c = unwrap(Symbolics.SConst([10, 20, 30, 40]))
    # each operand with the components that the outer slice `[2:3]` selects
    cases = [
        (u[1:5], [u[2], u[3]]),
        (w[0:4], [w[1], w[2]]),
        (u[6:-2:1], [u[4], u[2]]),
        (w[5:-1:1], [w[4], w[3]]),
        (u[2:6][4:-1:1], [u[4], u[3]]),
        (z[2:5], [z[3], z[4]]),
        (g(x)[2:5], [g(x)[3], g(x)[4]]),
        (G[1:3], [G[2], G[3]]),
        (M[:, 2], [M[2, 2], M[3, 2]]),
        (lit[1:4], [x^2, x^3]),
        (lit, [x^2, x^3]),
        (c, [20, 30]),
    ]
    for (operand, components) in cases
        field = unwrap(x * operand)[2:3]
        @test isequal(Symbolics._scalarized(field), [unwrap(x * component) for component in components])
    end
    @test isequal(Symbolics._scalarized(unwrap(u[1:5] + w[0:4])[2:3]), unwrap.([u[2] + w[1], u[3] + w[2]]))
end

@testset "Slicing does not build the rest of an operand" begin
    function split_bytes(n)
        @variables x u[1:n] w[0:n] g(..)[1:n] M[1:n, 1:2] z::Vector{Real}
        operands = Any[
            u[1:(n - 1)], w[0:(n - 1)], u[n:-1:1], u[2:n][(n - 1):-1:1], g(x)[1:(n - 1)], M[:, 1],
            u[1:(n - 1)] + w[1:(n - 1)], Symbolics.SConst(collect(1:n)),
            Symbolics.Arr([x^i for i in 1:n]),
            # computed vectors whose slices cannot be split through them
            (x * M)[:, 1], (x * z)[1:(n - 1)],
        ]
        fields = [unwrap(x * unwrap(operand))[2:3] for operand in operands]
        return map(field -> @allocated(Symbolics._scalarized(field)), fields)
    end
    split_bytes(10)
    # building all components of an operand takes more than a megabyte
    @test all(<(10^5), split_bytes(20_000))
end

@testset "`is_vector_operator` and `is_laplacian`" begin
    @variables a b c f(a, b) g(..)[1:3] h(..)
    vars = [a, b]
    ∇ = Grad{false}(vars)
    div = Divergence{false}(vars)
    lap = Laplacian{false}(vars)
    curl2 = Curl{false}(vars)(Num[f, f])
    cases = [
        (unwrap(∇(f)), true, false),
        (unwrap(div(Num[f, f])), true, false),
        (curl2, true, false),
        (unwrap(Curl{false}([a, b, c])(g(a, b, c))), true, false),
        (unwrap(lap(f)), true, true),
        # a lazy divergence of a lazy gradient is not a `Laplacian`
        (unwrap(div(∇(f))), true, false),
        # eager results are ordinary expressions
        (Divergence{true}(vars)(Num[f, f]), false, false),
        (unwrap(Laplacian{true}(vars)(f)), false, false),
        (unwrap(Differential(a)(f)), false, false),
        (unwrap(sin(f)), false, false),
        (unwrap(a), false, false),
        (SymbolicUtils.Const{SymbolicUtils.SymReal}(1), false, false),
    ]
    for (term, vec_op, is_lap) in cases
        @test Symbolics.is_vector_operator(term) === vec_op
        @test Symbolics.is_laplacian(term) === is_lap
    end
    # Num and plain numbers
    @test Symbolics.is_vector_operator(lap(f)) && Symbolics.is_laplacian(lap(f))
    @test Symbolics.is_vector_operator(Num(curl2)) && !Symbolics.is_laplacian(Num(curl2))
    @test !Symbolics.is_vector_operator(1) && !Symbolics.is_laplacian(1)
    @test !is_derivative(unwrap(lap(f))) && is_derivative(Differential(a)(f))
    eq = Differential(a)(f) ~ lap(f)
    @test Symbolics.is_laplacian(eq.rhs) && !Symbolics.is_vector_operator(eq.lhs)
    @test Symbolics.hasnode(Symbolics.is_laplacian, eq.rhs + 1)
end

# `sparsehessian_vals` differentiates only the addends of a sum that contain the variable
@testset "`sparsehessian_vals` of sums" begin
    @variables t a b c x[1:4] u(t)[1:3] v(t)
    @register_symbolic opaque_addend(a, b)
    D = Differential(t)
    X = collect(x)
    U = collect(u)
    integral = Symbolics.Integral(t in Symbolics.DomainSets.ClosedInterval(0, a))
    am = SymbolicUtils.setmetadata(unwrap(a), Symbolics.VariableDefaultValue, 1.0)
    # enough addends for a sum to be grouped, none of them containing a variable of interest
    @variables w[1:9]
    padding = sum(sin, collect(w))

    # every entry of the lower triangle equals differentiating the whole objective
    function check(op, vars; kw...)
        op += padding
        n = length(vars)
        I = [i for j in 1:n for i in j:n]
        J = [j for j in 1:n for i in j:n]
        vals = Symbolics.sparsehessian_vals(op, vars, I, J; kw...)
        ref = map(I, J) do i, j
            d = expand_derivatives(Differential(vars[j])(op); kw...)
            expand_derivatives(Differential(vars[i])(d); kw...)
        end
        @test isequal(vals, ref)
        # only the requested columns are grouped
        odd = findall(isodd, J)
        @test isequal(Symbolics.sparsehessian_vals(op, vars, I[odd], J[odd]; kw...), vals[odd])
        # a request for a single column differentiates the whole objective instead
        for j in 1:n
            col = findall(==(j), J)
            @test isequal(Symbolics.sparsehessian_vals(op, vars, I[col], J[col]; kw...), vals[col])
        end
    end

    check(sum(100 * (X[i + 1] - X[i]^2)^2 + (1 - X[i])^2 for i in 1:3), X)
    check(3 + 0.1a * b + 0.2a * c + 0.3a * b * c + a / (b + c), [a, b, c])
    check(sum(a * sin(X[i]) for i in 1:4), [X; a; X[1]])
    check(U[1]^2 * U[2] + U[2] * U[3] + t * U[3]^2, [U; t])
    check(D(v)^2 * v + D(v) * a + t * v^2, [D(v), v, a, t])
    check(D(v^2 + t * v) + v^3, [v, t])
    check((a + b)^2 + c^2 + sin(a + b), [a + b, c])
    check(ifelse(a > 0, a^2, b^3) + max(b, c)^2 + opaque_addend(a, c), [a, b, c])
    check(Num(am) * b + a^2 * c + sin(Num(am) * a), [a, b, c])
    # subexpressions shared between addends, with and without requested variables
    shared = sin(sum(X))
    check(a^2 + b^2 + sum(cos(i * shared) for i in 1:4), [a; b; X])
    check(sum(cos(i * shared) * a for i in 1:4) + shared * b + X[1] * X[2], [X; a; b])
    # terms that are differentiated as part of the whole objective
    check(sum(x .^ 2) + a^2, [a, b])
    check(integral(t^2 * b) + b^2 + c, [a, b, c])
    check(X[1]' * X[1] + sin.(x)[2] + a^2, [X[1], X[2], a])

    # allocations stay linear when addends share a large subexpression, whether it holds no
    # requested variables or the variables of columns that were not requested
    function without_requested(n)
        @variables y[1:n]
        s = sin(sum(sin.(collect(y))))
        return a^2 + b^2 + sum(cos(i * s) for i in 1:n), [a, b]
    end
    function in_unrequested_columns(n)
        @variables y[1:n]
        s = sin(sum(collect(y)))
        return a^2 + b^2 + sum(cos(i * s) for i in 1:n), [a; b; collect(y)]
    end
    function hessian_bytes(make, n)
        op, vars = make(n)
        Symbolics.sparsehessian_vals(op, vars, [1, 2], [1, 2])
        Symbolics.clear_derivative_caches!()
        return @allocated Symbolics.sparsehessian_vals(op, vars, [1, 2], [1, 2])
    end
    for make in (without_requested, in_unrequested_columns)
        hessian_bytes(make, 10)
        # linear growth gives a ratio near 4, quadratic near 16
        @test hessian_bytes(make, 400) < 8 * hessian_bytes(make, 100)
    end

    # a term with many requested variables is differentiated as part of the whole objective
    @variables z[1:40]
    Z = collect(z)
    dense = sin(sum(Z)) + a^2 + sum(Z .^ 3)
    @test Symbolics._addends_by_var(unwrap(dense), unwrap.([a; Z])) === nothing
    @test Symbolics._addends_by_var(unwrap(dense), unwrap.([a; Z[1:32]])) !== nothing
    I = [1, 2, 41, 2]
    J = [1, 2, 41, 1]
    ref = map(I, J) do i, j
        expand_derivatives(Differential([a; Z][i])(expand_derivatives(Differential([a; Z][j])(dense))))
    end
    @test isequal(Symbolics.sparsehessian_vals(dense, [a; Z], I, J), ref)

    # grouping stays linear in the number of requested columns, however far apart the
    # columns that share a term are
    function column_bytes(n)
        @variables p[1:n] q[1:n]
        P, Q = collect(p), collect(q)
        op = unwrap(sum(P .* Q))
        columns = unwrap.([P; Q])
        Symbolics._addends_by_var(op, columns)
        return @allocated Symbolics._addends_by_var(op, columns)
    end
    column_bytes(10)
    # linear growth gives a ratio near 4
    @test column_bytes(32000) < 6 * column_bytes(8000)

    # a repeated call does not walk the objective again, until the derivative caches are cleared
    function repeat_bytes(n)
        @variables y[1:n]
        op = a^2 + b^2 + sin(sum(collect(y))) + padding
        call() = Symbolics.sparsehessian_vals(op, [a, b], [1, 2], [1, 2])
        call()
        repeated = @allocated call()
        Symbolics.clear_derivative_caches!()
        return repeated, @allocated(call())
    end
    repeat_bytes(10)
    small, large = repeat_bytes(100), repeat_bytes(4000)
    @test large[1] < 2 * small[1]
    @test large[2] > 2 * large[1]

    # a sum with few addends is differentiated whole
    Symbolics.clear_derivative_caches!()
    few = a^2 + b^2 + sin(a * b)
    Symbolics.sparsehessian_vals(few, [a, b], [1, 2], [1, 2])
    @test SymbolicUtils.get_stats(Symbolics._cached_addends).misses == 0
    Symbolics.sparsehessian_vals(few + padding, [a, b], [1, 2], [1, 2])
    @test SymbolicUtils.get_stats(Symbolics._cached_addends).misses == 1

    # an objective containing derivatives is found again after its expansion is collected
    Symbolics.clear_derivative_caches!()
    derivatives = D(v^2) * a + a^2 + b^2 + padding
    Symbolics.sparsehessian_vals(derivatives, [a, b], [1, 2], [1, 2])
    GC.gc()
    Symbolics.sparsehessian_vals(derivatives, [a, b], [1, 2], [1, 2])
    @test SymbolicUtils.get_stats(Symbolics._cached_addends).misses == 1

    err = Symbolics.DerivativeNotDefinedError
    @test_throws err Symbolics.sparsehessian_vals(
        opaque_addend(a, b) + c^2 + padding, [a, c], [1, 2], [1, 2]; throw_no_derivative = true
    )
end

# a derivative rule registered between two calls applies to the second one
@register_symbolic expanded_later(t)
@register_symbolic differentiated_later(t)
@variables t a w[1:9]
later_d = Differential(t)(expanded_later(t))
later_sum = later_d * a + a^2 + sum(sin, collect(w))
later_hessian() = Symbolics.sparsehessian_vals(later_sum, [later_d, a], [2, 2], [1, 2])
chain_sum = differentiated_later(a) + a^2 + sum(sin, collect(w))
chain_hessian() = Symbolics.sparsehessian_vals(chain_sum, [a, w[1]], [1, 2], [1, 2])
@testset "before the derivative rules" begin
    @test isequal(later_hessian(), [1, 2])
    @test !isequal(chain_hessian()[1], 8)
end
@register_derivative expanded_later(t) 1 2t
@register_derivative differentiated_later(t) 1 3t^2
@testset "after the derivative rules" begin
    @test isequal(later_hessian(), [0, 2])
    @test isequal(chain_hessian()[1], 2 + 6a)
end

@testset "`simplify = true` simplifies the derivative" begin
    @variables x y z
    D = Differential(x)
    f = x * sin(x)^2 + x * cos(x)^2              # x, so d/dx is 1
    g = x^2 * sin(y)^2 + x^2 * cos(y)^2          # x^2
    @test isequal(expand_derivatives(D(f), true), 1)
    @test isequal(expand_derivatives(D(D(f * x)), true), 2)
    @test isequal(expand_derivatives(D(f) + Differential(y)(g), true), 1)
    @test isequal(Symbolics.derivative(f, x; simplify = true), 1)
    @test isequal(Symbolics.gradient(f, [x, y]; simplify = true), [1, 0])
    @test isequal(Symbolics.jacobian([f, g], [x, y]; simplify = true), [1 0; 2x 0])
    @test isequal(collect(Symbolics.sparsejacobian([f, g], [x, y]; simplify = true)), [1 0; 2x 0])
    @test isequal(Symbolics.hessian(g, [x, y]; simplify = true), [2 0; 0 0])
    @test isequal(collect(Symbolics.sparsehessian(g, [x, y]; simplify = true)), [2 0; 0 0])
    @test isequal(Num(Symbolics.executediff(D, unwrap(f); simplify = true)), 1)
    # an entry that is zero only after simplification: the sparsity pattern stays structural
    h = y * (sin(x)^2 + cos(x)^2 - 1) + x
    J = Symbolics.sparsejacobian([h], [x, y]; simplify = true)
    @test SparseArrays.nnz(J) == 2 && isequal(collect(J), [1 0])
    # simplification gives the same values as no simplification
    for e in (sqrt(x^2) * y, (x^2 - 1) / (x - 1) * y, exp(x + y) - exp(x) * exp(y) + z)
        H0 = Symbolics.hessian(e, [x, y, z])
        H1 = Symbolics.hessian(e, [x, y, z]; simplify = true)
        for p in ((0.7, -1.3, 0.4), (-2.1, 0.5, -0.9))
            at(M) = Symbolics.value.(substitute(M, Dict(zip((x, y, z), p)); fold = Val(true)))
            @test isapprox(at(H0), at(H1); atol = 1.0e-12)
        end
    end
    # without `simplify` the result is not simplified
    @test !isequal(expand_derivatives(D(f)), 1)
    # `hessian`, `sparsehessian` and nested `expand_derivatives` give the same expressions
    V = [x, y, z]
    for e in (sqrt(x^2) * y * z, sin(x) / cos(x) * y + tan(x) * z, tanh(x * y) + sech(x * y)^2 * z)
        Hd = Symbolics.hessian(e, V; simplify = true)
        Hs = collect(Symbolics.sparsehessian(e, V; simplify = true))
        He = [expand_derivatives(Differential(V[i])(Differential(V[j])(e)), true) for i in 1:3, j in 1:3]
        @test isequal(Hd, Hs)
        @test isequal(He, Hs)
    end
end

@testset "gradient, jacobian and hessian of a sum" begin
    @variables t x[1:4] z[0:3] a b w[1:9] u(t)[1:3]
    @register_symbolic opaque_of_array(v::AbstractVector)
    X = collect(x)
    D = Differential(t)
    # enough addends for a sum to be grouped, none of them containing a variable of interest
    padding = sum(sin, collect(w))
    # Four variables, all in `f`: with fewer, the addends are not grouped by variable.
    f = a * X[1]^2 + X[1] * X[2] + sin(X[3]) + X[4]^3 - 3 + padding
    onebyone = [Symbolics.derivative(f, v) for v in X]
    @test Symbolics._grouped_gradient(Symbolics.unwrap(f), X) !== nothing
    @test isequal(Symbolics.gradient(f, X), onebyone)
    @test isequal(Symbolics.jacobian([f, X[4] - f], X), permutedims([onebyone [0, 0, 0, 1] - onebyone]))
    @test isequal(Symbolics.hessian(f, X), [Symbolics.derivative(g, v) for g in onebyone, v in X])
    # A symbolic array as `vars`. Its axes are not `Base.OneTo`, so an array built by iterating
    # it throws, or is an `OffsetArray` once a dependency has loaded that package.
    @test Symbolics.gradient(f, x) isa Vector{Num}
    @test isequal(Symbolics.gradient(f, x), onebyone)
    @test isequal(Symbolics.gradient(f, x[2:3]), onebyone[2:3])
    @test isequal(Symbolics.jacobian([f], X[2:3]), permutedims(onebyone[2:3]))
    @test isequal(Symbolics.hessian(f, X[2:3]), Symbolics.hessian(f, X)[2:3, 2:3])
    g = Symbolics.gradient(z[0]^2 + z[1] * z[2] + padding, z)
    @test g isa Vector{Num}
    @test isequal(g, [2z[0], z[2], z[1], 0])

    # terms through which containment does not decide the derivative, and terms that have it
    U = collect(u)
    integral = Symbolics.Integral(t in Symbolics.DomainSets.ClosedInterval(0, a))
    # unlike `gradient`, `jacobian` does not expand the derivatives in its argument first
    row(op, vs; kw...) = permutedims([Num(Symbolics.executediff(Differential(v), Symbolics.unwrap(op); kw...)) for v in vs])
    vars = [a, b, X[1], X[2]]
    for term in (
            opaque_of_array(x), opaque_of_array([a, b]), sum(x .^ 2), X' * X, sin.(x)[2],
            integral(t * b), D(a * t) * b, D(U[1] * a), Differential(a)(sin(a * b)) + b, u[1] * a,
        )
        op = term + a^2 + padding
        # some of these cannot be differentiated, which grouping must not turn into a zero
        ref = try
            [Symbolics.derivative(op, v) for v in vars]
        catch err
            err
        end
        if ref isa Exception
            @test_throws typeof(ref) Symbolics.gradient(op, vars)
        else
            @test isequal(Symbolics.gradient(op, vars), ref)
            @test isequal(Symbolics.jacobian([op], vars), row(op, vars))
        end
    end
    # `simplify` applies to the whole derivative, not to each addend
    s = X[1] * b * D(a) + X[1] * X[2] * D(a) + 2 * X[1] * D(a) * a + a^2 + b^2 + padding
    ref = [Symbolics.derivative(s, v; simplify = true) for v in vars]
    @test isequal(Symbolics.gradient(s, vars; simplify = true), ref)
    @test isequal(Symbolics.jacobian([s], vars; simplify = true), row(s, vars; simplify = true))

    for (op, vs) in ((D(U[1])^2 + U[1] * U[2] + t * U[3] + D(U[2]) + padding, [D(U[1]), U[1], U[2], t]),)
        ref = [Symbolics.derivative(op, v) for v in vs]
        @test isequal(Symbolics.gradient(op, vs), ref)
        @test isequal(Symbolics.jacobian([op], vs), row(op, vs))
    end
end
