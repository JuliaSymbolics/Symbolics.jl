module RegistrationWithoutUsingImport
    import Symbolics
    Symbolics.@register_symbolic foo(x, y)
    Symbolics.@register_array_symbolic bar(x::AbstractVector) begin
        size = (length(x), length(x))
    end false
end

module RegistrationWithoutUsingSelective
    import Symbolics: @register_array_symbolic, @register_symbolic
    @register_symbolic goo(x, y)
    @register_array_symbolic hoo(x::AbstractVector) begin
        size = (length(x), length(x))
    end false
    mag(z::Complex) = real(z) > 0 ? real(z) : -real(z)
    @register_symbolic mag(z::Complex{Real})::Real
end

using Test
using Symbolics
using SymbolicUtils

@testset "registered complex callback with atomic and Cartesian arguments" begin
    @variables x::Real y::Real z::Complex
    mag = RegistrationWithoutUsingSelective.mag

    call_atomic = mag(z)
    @test call_atomic isa Num
    @test SymbolicUtils.iscall(Symbolics.unwrap(call_atomic))
    @test SymbolicUtils.operation(Symbolics.unwrap(call_atomic)) === mag
    f_atomic = build_function(call_atomic, z; expression = Val(false))
    @test f_atomic(3 - 4im) == 3
    @test f_atomic(-3 + 4im) == 3

    call_cart = mag(Complex(x, y))
    @test call_cart isa Num
    @test SymbolicUtils.iscall(Symbolics.unwrap(call_cart))
    @test SymbolicUtils.operation(Symbolics.unwrap(call_cart)) === mag
    f_cart = build_function(call_cart, x, y; expression = Val(false))
    @test f_cart(3, -4) == 3
    @test f_cart(-3, 4) == 3
end
