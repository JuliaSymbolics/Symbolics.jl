using Symbolics, Test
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

# max and min have zero second derivatives almost everywhere, but are not affine
@variables p
@test !Symbolics.isaffine(max(x, 0), [x, y])
@test !Symbolics.isaffine(min(x, p), [x, y])
@test !Symbolics.isaffine(max(x, y), [x, y])
@test !Symbolics.isaffine(max(x, y, 1), [x, y])
@test Symbolics.isaffine(max(z, p) + x, [x, y])
@test Symbolics.isaffine(x + 2y + 1, [x, y])

@variables q r
for f in (max, min)
    @test !Symbolics.islinear(f(x, 0) - f(2x, 0), [x])
    @test Symbolics.isaffine(f(x, x), [x])
    @test Symbolics.isaffine(f(x + p, x + q), [x])
    @test Symbolics.isaffine(f(x + p, x + q, x + r), [x])
    @test Symbolics.isaffine(f(2x + y + p, 2x + y), [x, y])
    @test Symbolics.isaffine(f(2(x + p), 2x), [x])
    @test Symbolics.isaffine(f(x / p + q, x / p), [x])
    @test !Symbolics.isaffine(f(x / p, y / p), [x, y])
    @test Symbolics.islinear(f(x + p, x + q) - f(p, q), [x])
    @test !Symbolics.isaffine(f(x, -x), [x])
    @test !Symbolics.isaffine(f(x^2 + p, x^2), [x])
    @test !Symbolics.isaffine(x^2 * f(p + 1, p), [x])
    @test !Symbolics.isaffine(y * f(x + p, x), [x, y])
    @test !Symbolics.isaffine(f(z + x, x), [t])
end

# Lazy array reductions inside extrema must still detect selected element variables.
@variables arr[1:2]
for f in (max, min)
    @test !Symbolics.isaffine(f(sum(arr) + x, x), [arr[1], arr[2], x])
    @test Symbolics.isaffine(f(sum(arr) + x, x), [x])
end

# Sums of ratios with distinct denominators must not blow up via cross-denominator expansion.
@variables xs[1:12]
xsv = collect(xs)
@test !Symbolics.isaffine(max(sum(xsv[i] / (xsv[i] + 1) for i in 1:12), 0), xsv)
@test !Symbolics.isaffine(max(sum(1 / (xsv[i] + 1) for i in 1:12) + sum(xsv), sum(xsv)), xsv)
@test !Symbolics.isaffine(max(sum(xsv[i] / (xsv[i] + 1) for i in 1:12) + y, y), vcat(xsv, [y]))

@test isempty(Symbolics.hessian_sparsity(max(x, 0), [x, y]).nzval)
@test !isempty(Symbolics.hessian_sparsity(max(x, 0), [x, y]; affine = true).nzval)

# Shared extrema DAGs must not blow up inside `expand(a - b)`.
let dag_e = x + p
    for _ in 1:22
        dag_e = max(dag_e, 2 * dag_e)
    end
    @test !Symbolics.isaffine(dag_e, [x])
end
