using Symbolics, Test
using LinearAlgebra: norm
@variables t, x(t), y(t), z(t)
@test Symbolics.islinear(x + y, [x, y])
@test Symbolics.islinear(x, [x, y])
@test Symbolics.islinear(y, [x, y])
@test !Symbolics.islinear(z, [x, y])

@test Symbolics.isaffine(x + y, [x, y])
@test Symbolics.isaffine(x, [x, y])
@test Symbolics.isaffine(y, [x, y])
@test Symbolics.isaffine(z, [x, y])
@test Symbolics.isaffine(x + y + z, [x, y])

@test Symbolics.isaffine(x + z * y, [x, y])
@test Symbolics.islinear(x + z * y, [x, y])
@test Symbolics.islinear(z * x + z * y, [x, y])
@test Symbolics.islinear(z * (x + y), [x, y])
@test Symbolics.isaffine(z * (x + y), [x, y])

@test Symbolics.isaffine(ifelse(x < 1, y, z), [z])
@test !Symbolics.isaffine(ifelse(x < 1, x, z), [x])

@test !Symbolics.isaffine(ifelse(y < 2, ifelse(x < 1, 0, 1), y), [x])

@testset "Linearity of lazy reductions" begin
    @variables v[1:2] a
    A = [1.0 2; 3 4]
    for vars in (v, collect(v))
        @test Symbolics.islinear(sum(v), vars)
        @test Symbolics.islinear(sum(A * v), vars)
        @test @inferred(Symbolics.islinear(2sum(A * v), vars))
        @test Symbolics.isaffine(sum(v .+ a), vars)
        @test !Symbolics.islinear(sum(v .+ a), vars)
        @test !Symbolics.islinear(sum(v .^ 2), vars)
        @test !Symbolics.isaffine(sum(v)^2, vars)
    end
    @test !Symbolics.islinear(sum(v), [v[1]])
    @test Symbolics.islinear(sum(a .* v), collect(v))
    @test !Symbolics.islinear(sum(a .* v), [a, v[1], v[2]])
    @test Symbolics.islinear(sum(v .+ sum(v)), collect(v))
    @test !Symbolics.islinear(sum(v; init = 1), collect(v))
    @test !Symbolics.islinear(prod(v) * sum(v), collect(v))
    @test !Symbolics.islinear(norm(v) * sum(v), collect(v))
end
