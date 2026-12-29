using ForwardDiff
using Symbolics
using Symbolics.SymbolicUtils
using Symbolics.SymbolicUtils.SpecialFunctions
using Symbolics.NaNMath
using Test

SF = SymbolicUtils.SpecialFunctions

@variables x

# Test functions from Symbolics #
#-------------------------------#

for f in SymbolicUtils.basic_monadic
    fun = eval(:(ξ -> ($f)(ξ)))

    fd = @invokelatest ForwardDiff.derivative(fun, x)
    sym = Symbolics.Differential(x)(@invokelatest fun(x)) |> expand_derivatives

    @test isequal(fd, sym)
end

for f in SymbolicUtils.monadic
    # The polygamma and trigamma functions seem to be missing rules in ForwardDiff.
    # The abs rule uses conditionals and cannot be used with Symbolics.Num.
    # acsc, asech, NanMath.log2 and NaNMath.log10 are tested separately
    if f ∈ (abs, hypot, cis, cispi, SF.polygamma, SF.trigamma, acsc, acsch, asech, NaNMath.log2, NaNMath.log10, sign, signbit, factorial, expinti, sinint)
        continue
    end

    fun = eval(:(ξ -> ($f)(ξ)))

    fd = @invokelatest ForwardDiff.derivative(fun, x)
    sym = Symbolics.Differential(x)(@invokelatest fun(x)) |> expand_derivatives

    @test isequal(SymbolicUtils.evaluate(fd), SymbolicUtils.evaluate(sym))
end

# These are evaluated numerically. For some reason isequal evaluates to false for the symbolic expressions.
for f in (acsc, asech, NaNMath.log2, NaNMath.log10, cis, cispi)
    fun = eval(:(ξ -> ($f)(ξ)))

    fd = @invokelatest ForwardDiff.derivative(fun, 1.0)
    sym = Symbolics.Differential(x)(@invokelatest fun(x)) |> expand_derivatives

    @test fd ≈ Symbolics.value(substitute(sym, Dict(x => 1.0); fold = Val(true)))
end

for f in SymbolicUtils.basic_diadic
    if f ∈ (//,)
        continue
    end

    fun = eval(:(ξ -> ($f)(ξ, 2.0)))

    fd = @invokelatest ForwardDiff.derivative(fun, x)
    sym = Symbolics.Differential(x)(@invokelatest fun(x)) |> expand_derivatives

    @test isequal(fd, unwrap_const(sym))
end

for f in SymbolicUtils.diadic
    if f ∈ (max, min, NaNMath.atanh, mod, rem, copysign, besselj, bessely, besseli, besselk, SF.hankelh1, SF.hankelh2)
        continue
    end

    fun = eval(:(ξ -> ($f)(ξ, 2.0)))

    fd = @invokelatest ForwardDiff.derivative(fun, x)
    sym = Symbolics.Differential(x)(@invokelatest fun(x)) |> expand_derivatives

    @test isequal(fd, sym)
end

@testset "hankelh1 and hankelh2 with ForwardDiff" begin
    @variables n::Real z::Complex
    hankel_ambs = filter(
        a -> a[1].name in (:hankelh1, :hankelh2),
        Test.detect_ambiguities(Symbolics, ForwardDiff, SF),
    )
    @test isempty(hankel_ambs)

    for f in (SF.hankelh1, SF.hankelh2)
        h = f(0, x)
        @test h isa CNum
        @test SymbolicUtils.symtype(h) <: Complex
        @test !isreal(h)

        ref_val = f(0, 1.5)
        ref_der = ForwardDiff.derivative(t -> f(0, t), 1.5)

        sym_der = Symbolics.derivative(h, x)
        @test sym_der isa CNum
        @test Symbolics.value(substitute(sym_der, Dict(x => 1.5); fold = Val(true))) ≈ ref_der

        d = f(0, ForwardDiff.Dual(x, one(x)))
        @test d isa Complex{<:ForwardDiff.Dual}
        @test Symbolics.value(substitute(ForwardDiff.value(real(d)), Dict(x => 1.5); fold = Val(true))) ≈ real(ref_val)
        @test Symbolics.value(substitute(ForwardDiff.value(imag(d)), Dict(x => 1.5); fold = Val(true))) ≈ imag(ref_val)
        @test Symbolics.value(substitute(ForwardDiff.partials(real(d), 1), Dict(x => 1.5); fold = Val(true))) ≈ real(ref_der)
        @test Symbolics.value(substitute(ForwardDiff.partials(imag(d), 1), Dict(x => 1.5); fold = Val(true))) ≈ imag(ref_der)

        fd_sym = ForwardDiff.derivative(t -> f(0, t), x)
        @test fd_sym isa Complex{Num}
        @test Symbolics.value(substitute(real(fd_sym), Dict(x => 1.5); fold = Val(true))) ≈ real(ref_der)
        @test Symbolics.value(substitute(imag(fd_sym), Dict(x => 1.5); fold = Val(true))) ≈ imag(ref_der)

        for nu in (0.0, 1 // 2, n)
            @test f(nu, ForwardDiff.Dual(x, one(x))) isa Complex{<:ForwardDiff.Dual}
        end

        fd_num_dual = ForwardDiff.derivative(t -> f(x, t), 1.5)
        @test fd_num_dual isa Complex{Num}
        @test Symbolics.value(substitute(real(fd_num_dual), Dict(x => 0.0); fold = Val(true))) ≈ real(ref_der)
        @test Symbolics.value(substitute(imag(fd_num_dual), Dict(x => 0.0); fold = Val(true))) ≈ imag(ref_der)

        @test ForwardDiff.derivative(t -> f(t, x), 1.5) isa Complex{Num}
        @test ForwardDiff.derivative(t -> f(z, t), 1.5) isa Complex{Num}
        @test ForwardDiff.derivative(t -> f(t, z), 1.5) isa Complex{Num}

        fd2 = ForwardDiff.derivative(t -> ForwardDiff.derivative(s -> f(0, t + s), x), x)
        ref_der2 = ForwardDiff.derivative(t -> ForwardDiff.derivative(s -> f(0, t + s), 1.5), 1.5)
        @test Symbolics.value(substitute(real(fd2), Dict(x => 1.5); fold = Val(true))) ≈ real(ref_der2)
        @test Symbolics.value(substitute(imag(fd2), Dict(x => 1.5); fold = Val(true))) ≈ imag(ref_der2)
    end
end

for f in (NaNMath.atanh,)
    fun = eval(:(ξ -> ($f)(ξ)))

    fd = @invokelatest ForwardDiff.derivative(fun, x)
    sym = Symbolics.Differential(x)(@invokelatest fun(x)) |> expand_derivatives

    @test isequal(fd, sym)
end

for f in (besselj, bessely, besseli, besselk)
    fun = eval(:(ξ -> ($f)(ξ, 2)))

    fd = @invokelatest ForwardDiff.derivative(fun, x)
    sym = Symbolics.Differential(x)(@invokelatest fun(x)) |> expand_derivatives

    @test isequal(fd, sym)
end

# Additionally test these definitions from ForwardDiff #
#------------------------------------------------------#

# https://github.com/JuliaDiff/ForwardDiff.jl/blob/d3002093beb88ff0b98ed178377961dfd55c1247/src/dual.jl#L599
# and
# https://github.com/JuliaDiff/ForwardDiff.jl/blob/d3002093beb88ff0b98ed178377961dfd55c1247/src/dual.jl#L683
for f in (hypot, muladd, fma)
    fun = eval(:(ξ -> ($f)(ξ, 2.0, 3.0)))

    fd = @invokelatest ForwardDiff.derivative(fun, 5.0)
    sym = Symbolics.Differential(x)(@invokelatest fun(x)) |> expand_derivatives

    @test Num(fd) ≈ substitute(sym, Dict(x => 5.0); fold = Val(true)) atol = 1.0e-15
end

@testset "fma and muladd on Num" begin
    @variables a b c
    vars = (a, b, c)
    for f in (fma, muladd), T in (Int, Float32, Float64, BigFloat)

        values = T.((2, 3, 4))
        for mask in 1:7
            args = ntuple(i -> iszero(mask & (1 << (i - 1))) ? values[i] : vars[i], 3)
            result = f(args...)
            @test result isa Num
            @test isequal(substitute(result, Dict(vars .=> values); fold = Val(true)), f(values...))

            wrapped = ntuple(
                i -> iszero(mask & (1 << (i - 1))) ? values[i] :
                    Num(values[i]), 3
            )
            numeric = f(wrapped...)
            @test numeric isa Num
            @test isequal(unwrap_const(unwrap(numeric)), f(values...))
        end
        @test isequal(Symbolics.derivative(f(a, b, c), a), b)
        @test isequal(Symbolics.derivative(f(a, b, c), b), a)
        @test isequal(Symbolics.derivative(f(a, b, c), c), 1)
    end
    args = (1.0 + eps(), 1.0 - eps(), -1.0)
    @test !iszero(fma(args...))
    @test isequal(unwrap_const(unwrap(fma(Num.(args)...))), fma(args...))
end

@testset "fma substitution" begin
    @variables a b c
    expr = fma(a, b, c)
    values = Dict(a => 5.0, b => 2.0, c => 3.0)
    for kwargs in ((;), (; fold = Val(false)), (; fold = Val(true)))
        partial = substitute(expr, Dict(a => 5.0); kwargs...)
        full = substitute(expr, values; kwargs...)
        for result in (partial, full)
            @test result isa Num
            @test Symbolics.symtype(unwrap(result)) <: Real
            @test isempty(Symbolics.shape(unwrap(result)))
            @test isequal(substitute(result, values; fold = Val(true)), 13.0)
        end
    end
end

@testset "fma with active and symbolic operands" begin
    @variables a b c
    vars = (a, b, c)
    values = Dict(a => 5.0, b => 2.0, c => 3.0)
    for i in 1:3
        f(t) = fma(ntuple(j -> j == i ? t : vars[j], 3)...)
        expected = (b, a, 1)[i]
        @test isequal(ForwardDiff.derivative(f, 5.0), expected)
        @test isequal(only(ForwardDiff.gradient(v -> f(only(v)), [5.0])), expected)
        for k in 1:3
            k == i && continue
            g(t) = fma(ntuple(j -> j == i ? t : j == k ? vars[j] : 3.0, 3)...)
            derivative = ForwardDiff.derivative(g, 5.0)
            @test isequal(derivative, Symbolics.derivative(g(vars[i]), vars[i]))
        end
    end
    two_active(t) = fma(t, t, c)
    @test isequal(ForwardDiff.derivative(two_active, a), 2a)
    gradient = ForwardDiff.gradient(v -> fma(v[1], v[2], c), [a, b])
    @test isequal(gradient, [b, a])
    @test isequal(substitute(sum(gradient), values; fold = Val(true)), 7.0)
    @test isequal(substitute(ForwardDiff.derivative(two_active, a), values; fold = Val(true)), 10.0)
end

# https://github.com/JuliaSymbolics/Symbolics.jl/issues/1246
@testset "isequal type ambiguity" begin
    @variables z
    y(x) = isequal(z, x) ? 0 : x
    @test ForwardDiff.derivative(y, 0) == 1 # expect ∂(x)/∂x
end

@testset "NaNMath.pow (issue #1399)" begin
    @variables x
    @test_throws DomainError substitute(ForwardDiff.derivative(z -> x^z, 0.5), x => -1.0)
    @test isnan(Symbolics.value(substitute(ForwardDiff.derivative(z -> NaNMath.pow(x, z), 0.5), x => -1.0; fold = Val(true))))
end

@testset "promote_rule ambiguities" begin
    @variables y
    @test ForwardDiff.derivative(x -> promote(x, y)[1], 1) === Num(1)
end

@testset "symbolic rounding discontinuities" begin
    @variables y
    @test iszero(ForwardDiff.derivative(floor, y))
    @test iszero(ForwardDiff.derivative(ceil, y))
end

@testset "CNum with ForwardDiff.Dual" begin
    @variables x::Real z::Complex
    d1 = ForwardDiff.derivative(t -> (x + im) * t, 1.0)
    @test isequal(d1, Complex(x, Num(1)))
    d2 = ForwardDiff.derivative(t -> z, 1.0)
    @test iszero(d2)
    d3 = ForwardDiff.derivative(t -> z * t + im * t^2, 1.0)
    @test isequal(real(d3), real(z))
    @test iszero(simplify(imag(d3) - (imag(z) + 2)))
    d4 = ForwardDiff.derivative(t -> t / z, 1.0)
    @test Symbolics.value(substitute(d4, Dict(z => 1.5 - 0.7im); fold = Val(true))) ≈ inv(1.5 - 0.7im)
    @test ForwardDiff.derivative(t -> promote(t, z)[1], 1.0) == 1
    @test isequal(ForwardDiff.derivative(t -> isequal(z, t) ? 0 : t, 0), 1)

    # Complex{<:Dual} mixed with CNum must not trap Dual inside CNum and drop derivatives to 0.
    d_exp = ForwardDiff.derivative(t -> exp(im * t) + z, 1.0)
    @test Symbolics.value(substitute(d_exp, Dict(z => 1.5 - 0.7im); fold = Val(true))) ≈ im * exp(1.0im)
    d_cis = ForwardDiff.derivative(t -> cis(t) * z, 1.0)
    @test Symbolics.value(substitute(d_cis, Dict(z => 1.5 - 0.7im); fold = Val(true))) ≈ im * cis(1.0) * (1.5 - 0.7im)
    d_sub = ForwardDiff.derivative(t -> z - exp(im * t), 1.0)
    @test Symbolics.value(substitute(d_sub, Dict(z => 1.5 - 0.7im); fold = Val(true))) ≈ -im * exp(1.0im)
    d_div = ForwardDiff.derivative(t -> cis(t) / z, 1.0)
    @test Symbolics.value(substitute(d_div, Dict(z => 1.5 - 0.7im); fold = Val(true))) ≈ im * cis(1.0) / (1.5 - 0.7im)
    d_div2 = ForwardDiff.derivative(t -> z / cis(t), 1.0)
    @test Symbolics.value(substitute(d_div2, Dict(z => 1.5 - 0.7im); fold = Val(true))) ≈ -im * (1.5 - 0.7im) / cis(1.0)
    d_muladd = ForwardDiff.derivative(t -> muladd(z, t, exp(im * t)), 1.0)
    @test Symbolics.value(substitute(d_muladd, Dict(z => 1.5 - 0.7im); fold = Val(true))) ≈ (1.5 - 0.7im) + im * exp(1.0im)
    @test ForwardDiff.derivative(t -> promote(exp(im * t), z)[1], 1.0) ≈ im * exp(1.0im)
    @test isequal(ForwardDiff.derivative(t -> (z != t) ? t : 0, 1.0), 1)
end
