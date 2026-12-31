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
    if f ∈ (abs, SF.polygamma, SF.trigamma, acsc, acsch, asech, NaNMath.log2, NaNMath.log10, sign, signbit, factorial, expinti, sinint)
        continue
    end

    fun = eval(:(ξ -> ($f)(ξ)))

    fd = @invokelatest ForwardDiff.derivative(fun, x)
    sym = Symbolics.Differential(x)(@invokelatest fun(x)) |> expand_derivatives

    if f in (cis, cispi)
        at_point = Dict(x => 0.125)
        @test Symbolics.value(substitute(fd, at_point; fold = Val(true))) ≈
            Symbolics.value(substitute(sym, at_point; fold = Val(true)))
    else
        @test isequal(SymbolicUtils.evaluate(fd), SymbolicUtils.evaluate(sym))
    end
end

# These are evaluated numerically. For some reason isequal evaluates to false for the symbolic expressions.
for f in (acsc, asech, NaNMath.log2, NaNMath.log10)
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
    if f ∈ (max, min, NaNMath.atanh, mod, rem, copysign, besselj, bessely, besseli, besselk)
        continue
    end

    fun = eval(:(ξ -> ($f)(ξ, 2.0)))

    fd = @invokelatest ForwardDiff.derivative(fun, x)
    sym = Symbolics.Differential(x)(@invokelatest fun(x)) |> expand_derivatives

    @test isequal(fd, sym)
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

@testset "expand_series at a dual-number expansion point" begin
    @variables y
    @test expand_series(sin(y), y, 2; x0 = 1.0).coeffs[1 // 1] ≈ cos(1.0)
    center(c) = Float64(expand_series(sin(y), y, 2; x0 = c).coeffs[0 // 1])
    @test_throws ArgumentError ForwardDiff.derivative(center, 1.0)
end

@testset "Phase derivatives" begin
    @variables x y
    @test isequal(expand_derivatives(Differential(x)(angle(x))), 0)

    xu = Symbolics.unwrap(x)
    cis_rule = @derivative_rule cis(xu) 1
    cispi_rule = @derivative_rule cispi(xu) 1
    @test isequal((@derivative_rule cis(x) 1), cis_rule)
    @test isequal((@derivative_rule cispi(x) 1), cispi_rule)

    for (f, rule, scale) in ((cis, cis_rule, 1), (cispi, cispi_rule, π))
        phase = term(f, xu; type = Complex{Real}, shape = shape(xu))
        slope = expand_derivatives(Differential(xu)(phase))
        wrapped_phase = f(x)
        wrapped_slope = expand_derivatives(Differential(x)(wrapped_phase))
        uses_phase_rule = operation(unwrap(wrapped_phase)) === f
        @test isequal(slope, rule)
        for point in (0.0f0, -0.375, 0.125, BigFloat(0), BigFloat(1) / 8)
            expected = im * oftype(point, scale) * f(point)
            evaluated = Symbolics.value(substitute(slope, Dict(xu => point); fold = Val(true)))
            @test evaluated isa Complex{typeof(point)}
            @test evaluated ≈ expected
            # Older versions differentiate trigonometric components for wrapped phases.
            if uses_phase_rule || point isa Float64
                @test Symbolics.value(substitute(wrapped_slope, Dict(x => point); fold = Val(true))) ≈ expected
            end
        end
    end

    if pkgversion(Symbolics.SymbolicUtils) >= v"4.59"
        z_sym = SymbolicUtils.Sym{Symbolics.VartypeT}(:z_angle; type = Complex{Real})
        d_angle = Differential(z_sym)(angle(z_sym))
        @test isequal(expand_derivatives(d_angle), d_angle)

        @test isequal(expand_derivatives(Differential(xu)(cis(xu))), cis_rule)
        @test isequal(expand_derivatives(Differential(xu)(cispi(xu))), cispi_rule)

        for f in (cis, cispi)
            phase = f(x)
            staged = substitute(phase, Dict(x => x + im * y))
            for point in (0.125 + 0.25im, 0.125 + 50im)
                @test Symbolics.value(substitute(phase, Dict(x => point); fold = Val(true))) ≈ f(point)
                values = Dict(x => real(point), y => imag(point))
                @test Symbolics.value(substitute(staged, values; fold = Val(true))) ≈ f(point)
            end
        end
    end
end

@testset "Unary hypot on symbolic reals" begin
    @variables x
    slope = expand_derivatives(Differential(x)(hypot(x)))
    @test isequal(ForwardDiff.derivative(hypot, x), slope)
    for (point, expected) in ((-3.0, -1), (3.0, 1))
        @test isequal(Symbolics.value(substitute(slope, Dict(x => point); fold = Val(true))), expected)
    end
end
