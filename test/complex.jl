using Symbolics, Test
using SymbolicUtils: metadata, unwrap_const
using Symbolics: unwrap
using SymbolicIndexingInterface: getname, hasname

@variables a b::Real z::Complex (Z::Complex)[1:10]

@testset "types" begin
    @test a isa Num
    @test b isa Num
    @test eltype(Z) <: Complex{Num}

    for x in [z, Z[1], z + a, z * a, z^2, z / z] # z/z is sus
        @test x isa Complex{Num}
        @test real(x) isa Num
        @test imag(x) isa Num
        @test conj(x) isa Complex{Num}
    end

    # issue #314
    bi = a + a * im
    bs = substitute(bi, (Dict(a => 1.0))) # returns 1.0 + im
    @test bs isa Complex{Num}
    bv = unwrap_const(Symbolics.value(bs))
    @test typeof(bv) == ComplexF64
end

@testset "repr" begin
    @test repr(z) == "z"
    @test repr(a + b * im) == "a + b*im"
end

@testset "metadata" begin
    z1 = z + 1.0
    @test_nowarn substitute(z1, z => 1.0im)
    @test metadata(z1) == unwrap(z1.im).metadata
    @test metadata(z1) == unwrap(z1.re).metadata
    z2 = 1.0 + z * im
    @test isnothing(metadata(unwrap(z1.re)))
end

@testset "Complex substitution in a polynomial (#1109)" begin
    @variables x y
    p = 0.4 + 1.7im * x
    v = 0.2 + 1.0im
    expected = 0.4 + 1.7im * v
    for fold in (Val(false), Val(true))
        r = substitute(p, Dict(x => v); fold)
        @test r isa Complex{Num}
        @test unwrap_const(unwrap(real(r))) == real(expected)
        @test unwrap_const(unwrap(imag(r))) == imag(expected)
        @test unwrap_const(unwrap(r)) == expected
        symbolic = substitute(p, x => im * y; fold)
        @test symbolic isa Complex{Num}
        @test issetequal(union(Symbolics.get_variables(real(symbolic)), Symbolics.get_variables(imag(symbolic))), [y])
        evaluated = substitute(symbolic, y => 2; fold = Val(true))
        @test unwrap_const(unwrap(real(evaluated))) == real(0.4 + 1.7im * (2im))
        @test unwrap_const(unwrap(imag(evaluated))) == imag(0.4 + 1.7im * (2im))
        @test unwrap_const(unwrap(evaluated)) == 0.4 + 1.7im * (2im)
    end
    q = (2 + 3im) * x + 1
    @test unwrap_const(unwrap(substitute(q, x => 3 + 4im))) == -5 + 17im
    @test isequal(unwrap_const(unwrap(substitute(x + im * y, Dict(x => -0.0, y => -0.0)))), complex(-0.0, -0.0))
    @test substitute(x + 1, x => v) isa Num
    @test substitute([x, y], x => v) isa Vector{Num}
end

@testset "getname" begin
    @variables t a b x::Complex y(t)::Complex z(a, b)::Complex
    @test hasname(x)
    @test getname(x) == :x
    @test hasname(y)
    @test getname(y) == :y
    @test hasname(z)
    @test getname(z) == :z
    @test !hasname(2x)
    @test !hasname(x + y)
end

@testset "power and division inference" begin
    @test @inferred(a^2) isa Num
    @test @inferred(a^(1 // 2)) isa Num
    @test @inferred(z / z) isa Complex{Num}
    @test @inferred(inv(z)) isa Complex{Num}
end
