using Symbolics, Test
using DomainSets
@variables x y

I1 = Integral(x in ClosedInterval(1, 5))
I2 = Integral(x in ClosedInterval(1, 5))
@test I1 == I2

@test isequal(I1, I2)
@test hash(I1) == hash(I2)
@test isequal(I1, deepcopy(I1)) && hash(I1) == hash(deepcopy(I1))
let I3 = Integral(x in ClosedInterval(1, 6))
    @test !isequal(I1, I3)
    @test hash(I1) != hash(I3)
end
# As a `Term` operation, content-identical integrals hash-cons together.
@test isequal(I1(y), I2(y))
@test hash(I1(y)) == hash(I2(y))

let I1 = Integral(x in ClosedInterval(0.0, x)),
        I2 = Integral(x in ClosedInterval(0.0f0, x)),
        I3 = Integral(x in ClosedInterval(0.0, 1.0))
    @test isequal(I1, I2)
    @test hash(I1) == hash(I2)
    @test isequal(I1(y), I2(y))
    @test !isequal(I1, I3)
end

@variables v(..) u(..) x y a b

# test constant integrand
I = Integral(x in ClosedInterval(a, b))
@test isequal(I(0), 0)
@test isequal(I(2), 2 * (b - a))
@test isequal(I(2.1), 2.1 * (b - a))
@test isequal(I(pi), pi * (b - a))
@test isequal(I(1 // 2), 1 // 2 * (b - a))

# test complex integrand
@test I(2im) isa Complex{Num}
@test isequal(I(2im), 2im * (b - a))
@test isequal(I(1 + 2.1im), (1 + 2.1im) * (b - a))
@test I(x + im * x) isa Complex{Num}

D = Differential(x)
Dxx = Differential(x)^2
I = Integral(y in ClosedInterval(1, 5))
eq = D(I(u(x, y))) ~ 0
eq_test = I(D(u(x, y)))
@test isequal(expand_derivatives(eq.lhs), Symbolics.value(eq_test))

eq = Dxx((I(u(x, y)))) + I(D(u(x, y))) ~ 0
eq_test = I(D(u(x, y))) + I(D(D(u(x, y))))
@test isequal(expand_derivatives(eq.lhs), Symbolics.value(eq_test))

I = Integral(y in ClosedInterval(1, v(x)))
eq = D((I(u(x, y)))) ~ 0
eq_test = I(D(u(x, y))) + D(v(x)) * u(x, v(x))
@test isequal(expand_derivatives(eq.lhs), Symbolics.value(eq_test))

I = Integral(y in ClosedInterval(1, v(x)))
eq = Dxx((I(u(x, y)))) ~ 0
eq_test = D(I(D(u(x, y))) + D(v(x)) * u(x, v(x)))
eq_test_ = I(D(D(u(x, y)))) + D(D(v(x))) * u(x, v(x)) + 2D(u(x, v(x))) * D(v(x))
@test isequal(expand_derivatives(eq.lhs), Symbolics.value(eq_test_))
@test isequal(expand_derivatives(eq.lhs), expand_derivatives(eq_test))

eq = D((I(u(x, y)^2))) ~ 0
eq_test = I(2D(u(x, y)) * u(x, y)) + D(v(x)) * u(x, v(x))^2
@test isequal(expand_derivatives(eq.lhs), Symbolics.value(eq_test))

# case where limits of integral contain the variable to derive
# against
I = Integral(y in ClosedInterval(1, 2x))
@test isequal(expand_derivatives(D(I(1))), 2)

# same but case where limit of integral is not a call
I = Integral(y in ClosedInterval(1, x))
@test isequal(expand_derivatives(D(I(1))), 1)

# test shadowing by integration variable
# the result of a definite integral over x does not depend on x
# anymore unless it appears again in the limits
I = Integral(x in ClosedInterval(1, 2))
@test isequal(expand_derivatives(D(I(u(x)))), 0)

integral_hook(s, v) = s
@register_symbolic integral_hook(s, v)
@register_derivative integral_hook(s, v) 1 Symbolics.COMMON_ONE
@register_derivative integral_hook(s, v) 2 Symbolics.COMMON_ZERO
@variables hook_t hook_s hook_v
Symbolics.total_derivative(::typeof(integral_hook), args, D) =
    isequal(D.x, Symbolics.unwrap(hook_t)) ? args[2] : nothing

@testset "Integral hook scope and limits" begin
    Dt = Differential(hook_t)
    call = integral_hook(hook_s, hook_v)
    fixed = Integral(hook_t in ClosedInterval(0, 1))(call)
    @test iszero(expand_derivatives(Dt(fixed)))
    @test iszero(Symbolics.dstar_derivative(fixed, hook_t))
    for (domain, sign) in [(ClosedInterval(0, call), 1), (ClosedInterval(call, 1), -1)]
        moving = Integral(hook_s in domain)(hook_s^2)
        expected = sign * call^2 * hook_v
        @test isequal(expand_derivatives(Dt(moving)), expected)
        @test isequal(Symbolics.jacobian([moving], [hook_t]), reshape([expected], 1, 1))
        @test Symbolics.jacobian_sparsity([moving], [hook_t]) == [true;;]
        @test isequal(Symbolics.dstar_derivative(moving, hook_t), expected)
    end
    moving_shadowed = Integral(hook_t in ClosedInterval(0, call))(call)
    @test isequal(expand_derivatives(Dt(moving_shadowed)), call * hook_v)
end
