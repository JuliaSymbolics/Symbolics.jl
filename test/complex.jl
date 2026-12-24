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

@testset "powers and ssqrt/scbrt of complex-valued expressions" begin
    @variables t pd zc::Complex
    numeric(ex, d) = unwrap_const(Symbolics.value(substitute(ex, d; fold = Val(true))))
    numeric(ex::Complex{Num}, d) = complex(numeric(real(ex), d), numeric(imag(ex), d))

    @test numeric((1 + 2im)^t, Dict(t => 2)) == -3 + 4im
    @test @inferred((1 + 2im)^t) isa Complex{Num}
    @test @inferred(zc^t) isa Complex{Num}

    w = 2 - 54cos(-t) + im * (-54sin(-t))
    p = w^0.5
    @test p isa Complex{Num}
    @test numeric(p, Dict(t => 7)) ≈ (2 - 54cos(-7.0) - 54im * sin(-7.0))^0.5

    z = im * sin(t) + pd^2
    s = Symbolics.wrap(Symbolics.ssqrt(z))
    r = Symbolics.wrap(Symbolics.scbrt(z))
    @test s isa Complex{Num}
    @test r isa Complex{Num}
    d = Dict(t => 0.3, pd => 1.5)
    @test numeric(s, d) ≈ sqrt(2.25 + im * sin(0.3))
    @test numeric(r, d) ≈ (2.25 + im * sin(0.3))^(1 / 3)
end
