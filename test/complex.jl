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

@testset "Complex{Num} power" begin
    @variables x y

    w = Complex(x, y)
    @test w^2 isa Complex{Num}

    result = w^(1 / 3)
    @test result isa Complex{Num}

    result_rat = w^(1 // 3)
    @test result_rat isa Complex{Num}

    r = real(w^(1 / 3))
    i = imag(w^(1 / 3))
    r_fn = Symbolics.build_function(r, [x, y]; expression = Val{false})
    i_fn = Symbolics.build_function(i, [x, y]; expression = Val{false})

    @test r_fn([8.0, 0.0]) ≈ 2.0
    @test i_fn([8.0, 0.0]) ≈ 0.0 atol = 1.0e-10

    @test r_fn([0.0, 8.0]) ≈ sqrt(3) atol = 1.0e-10
    @test i_fn([0.0, 8.0]) ≈ 1.0 atol = 1.0e-10

    for p in (0.5, 1 // 2)
        powered = w^p
        rf = Symbolics.build_function(real(powered), [x, y]; expression = Val{false})
        imf = Symbolics.build_function(imag(powered), [x, y]; expression = Val{false})
        for v in (1.0e200, 1.0e-200)
            @test complex(rf([v, v]), imf([v, v])) ≈ complex(v, v)^p
        end
        @test complex(rf([-1.0, 0.0]), imf([-1.0, 0.0])) ≈ complex(-1.0, 0.0)^p
        @test imf([-1.0, 0.0]) > 0
        @test complex(rf([-1.0, -0.0]), imf([-1.0, -0.0])) ≈ complex(-1.0, -0.0)^p
        @test imf([-1.0, -0.0]) < 0
    end

    big_v = floatmax(Float64)
    for exp_val in (1.0, 1 // 1)
        powered = w^exp_val
        rf = Symbolics.build_function(real(powered), [x, y]; expression = Val{false})
        imf = Symbolics.build_function(imag(powered), [x, y]; expression = Val{false})
        @test isequal(complex(rf([big_v, big_v]), imf([big_v, big_v])), complex(big_v, big_v))
    end

    sq = w^2.0
    sq_rf = Symbolics.build_function(real(sq), [x, y]; expression = Val{false})
    sq_imf = Symbolics.build_function(imag(sq), [x, y]; expression = Val{false})
    @test sq_rf([-1.0e150, 0.0]) ≈ real(complex(-1.0e150, 0.0)^2.0)
    @test iszero(sq_imf([-1.0e150, 0.0]))

    @variables p
    wp = w^p
    wp_rf = Symbolics.build_function(real(wp), [x, y, p]; expression = Val{false})
    wp_imf = Symbolics.build_function(imag(wp), [x, y, p]; expression = Val{false})
    @test isequal(complex(wp_rf([big_v, big_v, 1.0]), wp_imf([big_v, big_v, 1.0])), complex(big_v, big_v))
    @test iszero(wp_imf([-1.0e150, 0.0, 2.0]))

    z0 = 1.0 + 2.0im
    c = z0^p
    @test c isa Complex{Num}
    @test SymbolicUtils.vartype(Symbolics.unwrap(c)) === SymbolicUtils.vartype(Symbolics.unwrap(p))
    @test SymbolicUtils.vartype(Symbolics.unwrap(wp)) === SymbolicUtils.vartype(Symbolics.unwrap(p))
    @test SymbolicUtils.shape(Symbolics.unwrap(c)) == UnitRange{Int}[]
    @test SymbolicUtils.shape(Symbolics.unwrap(real(c))) == UnitRange{Int}[]
    @test SymbolicUtils.shape(Symbolics.unwrap(imag(c))) == UnitRange{Int}[]

    dc = expand_derivatives(Differential(p)(c); throw_no_derivative = true)
    @test dc isa Complex{Num}
    @test !any(Symbolics.hasderiv, Symbolics.unwrap.(reim(dc)))
    dc_rf = Symbolics.build_function(real(dc), p; expression = Val{false})
    dc_imf = Symbolics.build_function(imag(dc), p; expression = Val{false})
    expected_dc = z0^2 * log(z0)
    @test dc_rf(2.0) ≈ real(expected_dc)
    @test dc_imf(2.0) ≈ imag(expected_dc)

    dw_dx = expand_derivatives(Differential(x)(w^0.5); throw_no_derivative = true)
    dw_dx_rf = Symbolics.build_function(real(dw_dx), [x, y]; expression = Val{false})
    dw_dx_imf = Symbolics.build_function(imag(dw_dx), [x, y]; expression = Val{false})
    @test complex(dw_dx_rf([3.0, 4.0]), dw_dx_imf([3.0, 4.0])) ≈ 0.2 - 0.1im

    dw_dy = expand_derivatives(Differential(y)(w^0.5); throw_no_derivative = true)
    dw_dy_rf = Symbolics.build_function(real(dw_dy), [x, y]; expression = Val{false})
    dw_dy_imf = Symbolics.build_function(imag(dw_dy), [x, y]; expression = Val{false})
    @test complex(dw_dy_rf([3.0, 4.0]), dw_dy_imf([3.0, 4.0])) ≈ 0.1 + 0.2im

    dw_rat_dx = expand_derivatives(Differential(x)(w^(1 // 2)); throw_no_derivative = true)
    dw_rat_dx_rf = Symbolics.build_function(real(dw_rat_dx), [x, y]; expression = Val{false})
    dw_rat_dx_imf = Symbolics.build_function(imag(dw_rat_dx), [x, y]; expression = Val{false})
    @test complex(dw_rat_dx_rf([3.0, 4.0]), dw_rat_dx_imf([3.0, 4.0])) ≈ 0.2 - 0.1im

    d2c = expand_derivatives((Differential(p)^2)(c); throw_no_derivative = true)
    d2c_rf = Symbolics.build_function(real(d2c), p; expression = Val{false})
    d2c_imf = Symbolics.build_function(imag(d2c), p; expression = Val{false})
    expected_d2c = z0^2 * log(z0)^2
    @test d2c_rf(2.0) ≈ real(expected_d2c)
    @test d2c_imf(2.0) ≈ imag(expected_d2c)
end

@testset "power and division inference" begin
    @test @inferred(a^2) isa Num
    @test @inferred(a^(1 // 2)) isa Num
    @test @inferred(z / z) isa Complex{Num}
    @test @inferred(inv(z)) isa Complex{Num}
end
