using Symbolics, Test, LinearAlgebra
import SymbolicUtils as SU

const REDUCTION_BIAS = only(@variables reduction_bias)
biased_map(a) = a + Symbolics.value(REDUCTION_BIAS)
biased_add(a, b) = biased_map(a + b)
SU.promote_symtype(::typeof(biased_map), ::Type) = Real
SU.promote_shape(::typeof(biased_map), ::SU.ShapeT) = SU.ShapeVecT()
SU.promote_symtype(::typeof(biased_add), ::Type, ::Type) = Real

@testset "Nested lazy array reductions" begin
    @variables x[1:2] p[1:2] y
    xs = collect(x)
    ps = collect(p)
    A = [1 2; 3 4]
    @test isequal(Symbolics.gradient(2sum(A * x), xs), Num[8, 12])
    for scale in (1, 2, 16)
        B = scale * A
        residual = B * xs - ps
        obj = sum(abs2, B * x - p) + 3sum(abs2, x)
        expected = 2B' * residual + 6xs
        @test all(iszero, simplify.(Symbolics.gradient(obj, xs) - expected; expand = true))
        @test all(iszero, simplify.(Symbolics.hessian(obj, xs) - (2B' * B + 6I)))
        @test all(iszero, simplify.(Symbolics.gradient(obj, ps) + 2residual; expand = true))
        @test isequal(Symbolics.derivative(obj, y), 0)
    end
end

@testset "Nested reductions with custom callables" begin
    @variables x[1:2]
    r = mapreduce(identity, biased_add, x)
    @test isequal(Symbolics.derivative(2r, REDUCTION_BIAS), 2)
    @test isequal(Symbolics.derivative(2sum(biased_map, x), REDUCTION_BIAS), 4)
    @test isequal(Symbolics.derivative(2sum(biased_map.(x)), REDUCTION_BIAS), 4)
end

@testset "Nested reduction with a time dependency" begin
    @variables t x(t)[1:2]
    x1, x2 = collect(x)
    D = Differential(t)
    @test isequal(Symbolics.derivative(2sum(x), t), 2(D(x1) + D(x2)))
end

@testset "Linearity through lazy reductions" begin
    @variables x[1:2] y
    xs = collect(x)
    A = [1 2; 3 4]
    @test Symbolics.islinear(sum(x), xs)
    @test Symbolics.islinear(sum(A * x), xs)
    @test Symbolics.isaffine(sum(A * x) + 1, xs)
    @test !Symbolics.islinear(sum(A * x) + 1, xs)
    @test !Symbolics.isaffine(sum(abs2, x), xs)
    @test !Symbolics.islinear(sum(A * x) * y, [xs; y])
end

@testset "Lazy reductions as coordinates" begin
    @variables x[1:2] y
    s = sum(x)
    @test Matrix(Symbolics.hessian_sparsity(s^2, [s])) == [true;;]
    @test Matrix(Symbolics.hessian_sparsity(s * y, [s, y])) == [false true; true false]
    @test !Symbolics.isaffine(s^2, [s])
    @test Symbolics.islinear(s, [s])
    @test Symbolics.islinear(s + 1, [s + 1])

    vars = [s, y, x[1], x[2]]
    expected = [false true false false; true false false false; false false true false; false false false true]
    @test Matrix(Symbolics.hessian_sparsity(s * y + sum(abs2, x), vars)) == expected
end

@testset "Nested reductions over $f" for (f, df) in (
        (sin, cos), (sinh, cosh), (cospi, a -> -pi * sinpi(a)),
    )
    @variables x[1:0] z[1:2] y
    for expr in (sum(f.(x)), sum(f, x), sum(f, x; init = 0))
        @test iszero(Symbolics.derivative(expr, y))
        @test iszero(Symbolics.derivative(2expr, y))
        @test isequal(Symbolics.derivative(y * expr, y), expr)
        @test Matrix(Symbolics.hessian_sparsity(y^2 + expr, [y])) == [true;;]
        @test Symbolics.islinear(y + expr, [y])
    end
    @test isequal(Symbolics.derivative(2sum(f, x; init = y^2), y), 4y)

    for expr in (2sum(f.(z)), 2sum(f, z))
        @test iszero(simplify(Symbolics.derivative(expr, z[1]) - 2df(z[1])))
    end
end

@testset "Nested reductions over callables of unknown shape" begin
    @variables x[1:0] z[1:2] y
    @test iszero(Symbolics.derivative(2sum(biased_map.(x)), REDUCTION_BIAS))
    @test iszero(Symbolics.derivative(2sum(a -> a^2, z), y))
    branch(a) = a > 0 ? a : -a
    @test isequal(Symbolics.derivative(y + 2sum(branch, z), y), 1)
    @test_throws Exception Symbolics.derivative(y + 2sum(branch, z), z[1])
    strict_numeric(a::Float64) = a^2
    @test isequal(Symbolics.derivative(y + 2sum(strict_numeric, z), y), 1)
    for f in (a -> a * y, Base.Fix2(^, y), biased_map ∘ abs2)
        @test_throws ErrorException Symbolics.derivative(2sum(f, z), f isa ComposedFunction ? REDUCTION_BIAS : y)
    end
end

function independent_reduction_derivative(build_expr, n, time_dependent)
    @variables t y v(t)
    x_name, a_name = gensym(:x), gensym(:a)
    x, a = if time_dependent
        @variables $x_name(t)[1:n] $a_name(t)[1:n]
    else
        @variables $x_name[1:n] $a_name[1:n]
    end
    expr = build_expr(x, a)
    return map((y, v)) do var
        Symbolics.clear_derivative_caches!()
        bytes = @allocated result = Symbolics.derivative(expr, var)
        return result, bytes
    end
end

@testset "Derivative of an independent lazy reduction" begin
    sum_of_squares(x, a) = sqrt(sum(abs2, x .- a))
    cases = Any[(sum_of_squares, false), (sum_of_squares, true)]
    for f in (sin, sinh, cospi)
        push!(cases, ((x, _) -> 2sum(f, x), false), ((x, _) -> 2sum(f.(x)), false))
    end
    for (build_expr, time_dependent) in cases
        @testset "$build_expr (time-dependent = $time_dependent)" begin
            independent_reduction_derivative(build_expr, 4, time_dependent)
            for n in (256, 2048)
                for (result, bytes) in independent_reduction_derivative(build_expr, n, time_dependent)
                    @test iszero(result)
                    @test bytes < 64 * 1024
                end
            end
        end
    end
end

@testset "Reductions over arrays of unknown size" begin
    @variables u::Vector{Real} x[1:2] y
    xs = collect(x)
    A = [1 2; 3 4]
    @test isequal(Symbolics.derivative(sum(u)^2 + y^2, y), 2y)
    @test isequal(Symbolics.gradient(sum(abs2, x) + sum(u)^2, xs), 2xs)
    @test Matrix(Symbolics.hessian_sparsity(y^2 + sum(u), [y])) == [true;;]
    @test Matrix(Symbolics.hessian_sparsity(sum(abs2, A * x) + sum(u), xs)) == trues(2, 2)
    @test Symbolics.islinear(sum(u) * y, [y])
    @test !Symbolics.islinear(sum(u) + y, [y])
    @test Symbolics.isaffine(sum(A * x) + sum(u), xs)
    @test !Symbolics.islinear(sum(A * x) + sum(u), xs)
    @test_throws ErrorException Symbolics.hessian_sparsity(dot(u, A * x)^2, xs)
end

function independent_reduction_hessian_sparsity(build_expr, n)
    @variables y
    p_name = gensym(:p)
    p = only(@variables $p_name[1:n])
    expr = build_expr(y, p)
    bytes = @allocated pattern = Symbolics.hessian_sparsity(expr, [y])
    return Matrix(pattern), bytes
end

@testset "Hessian sparsity and linearity with independent reductions" begin
    for (name, build_expr) in (
            ("sum(abs2, p)", (y, p) -> y^2 + sum(abs2, p)),
            ("sum(p; init = 1)", (y, p) -> y^2 + sum(p; init = 1)),
        )
        @testset "$name" begin
            independent_reduction_hessian_sparsity(build_expr, 4)
            independent_reduction_hessian_sparsity(build_expr, 4)
            min_bytes = Dict{Int, Int}()
            for n in (256, 2048)
                best = typemax(Int)
                for _ in 1:3
                    pattern, bytes = independent_reduction_hessian_sparsity(build_expr, n)
                    @test pattern == [true;;]
                    @test bytes < 64 * 1024
                    best = min(best, bytes)
                end
                min_bytes[n] = best
            end
            @test min_bytes[2048] <= 2 * min_bytes[256]
        end
    end

    @variables p[1:64] y
    @test Symbolics.isaffine(y + sum(abs2, p), [y])
    @test !Symbolics.islinear(y + sum(abs2, p), [y])
    @test Symbolics.islinear(y * sum(abs2, p), [y])
    @test !Symbolics.islinear(y + sum(p; init = 1), [y])

    @variables p0[1:0] p4[1:4] x[1:2]
    @test Symbolics.reduction_may_depend_on(Symbolics.unwrap(y), Symbolics.unwrap(sum(p4; init = y^2)))
    @test !Symbolics.reduction_may_depend_on(Symbolics.unwrap(y), Symbolics.unwrap(sum(p4; init = 1)))
    @test Matrix(Symbolics.hessian_sparsity(sum(p0; init = y^2), [y])) == [true;;]
    @test !Symbolics.isaffine(sum(p0; init = y^2), [y])
    s = sum(x)
    @test Matrix(Symbolics.hessian_sparsity(s * y + sum(abs2, p), [s, y])) == [false true; true false]
    @test Matrix(Symbolics.hessian_sparsity(sum(x)^2, [x[1] + x[2]])) == [true;;]
end
