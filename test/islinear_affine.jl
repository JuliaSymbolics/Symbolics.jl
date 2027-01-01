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

@testset "Linearity of sums with shared terms" begin
    @variables a b c d
    vars = unwrap.([a, b, c, d])
    S = Symbolics
    seeds = Dict(v => S.TermCombination(Set([Dict(i => 1)])) for (i, v) in enumerate(vars))
    cache = IdDict{S.SymbolicT, Union{Nothing, S.TermCombination}}()

    child = term(+, vars[1], vars[2])
    sum_expr = term(+, child, vars[3], vars[4])
    child_result = S.propagate_linearity(child, false, seeds, cache)
    result = @inferred S._propagate_linearity_call(sum_expr, false, seeds, cache)

    @test result.terms == Set(Dict(i => 1) for i in 1:4)
    @test child_result.terms == Set(Dict(i => 1) for i in 1:2)
    @test all(seeds[v].terms == Set([Dict(i => 1)]) for (i, v) in enumerate(vars))
    @test isempty(S.hessian_sparsity(sum_expr, Num[]).nzval)
end
