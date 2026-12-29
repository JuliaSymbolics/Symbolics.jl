using Symbolics, SparseArrays, Test
using Symbolics: unwrap, is_derivative

struct OpaqueOp
    A::SparseMatrixCSC{Float64, Int}
end
apply_op(A::OpaqueOp, x::AbstractVector) = A.A * x
@register_array_symbolic apply_op(A::OpaqueOp, x::AbstractVector) begin
    size = size(x)
    eltype = eltype(x)
    ndims = 1
end

offset(A::AbstractMatrix, x) = x + 1
@register_symbolic offset(A::AbstractMatrix, x)
@register_derivative offset(A, x) 2 (x - x + 1)

N = 4
@variables u[1:N]
@variables Kp::OpaqueOp
@variables Mp::SparseMatrixCSC{Float64, Int}

@testset "array-valued call without derivative rule" begin
    ex = Symbolics.scalarize(apply_op(Kp, u))
    @test nnz(Symbolics.jacobian_sparsity(ex, collect(u))) == N^2
    J = Symbolics.jacobian(ex, collect(u))
    # unknown partials stay as unexpanded derivatives, never silent zeros
    @test !any(iszero, J)
    @test all(j -> is_derivative(unwrap(j)), J)
    Jsp = Symbolics.sparsejacobian(ex, collect(u))
    @test nnz(Jsp) == N^2
    @test all(j -> is_derivative(unwrap(j)), nonzeros(Jsp))
    @test_throws Symbolics.DerivativeNotDefinedError expand_derivatives(
        Differential(u[1])(ex[1]); throw_no_derivative = true
    )
end

@testset "array-typed symbol used as a scalar coefficient" begin
    ex = Symbolics.scalarize(Mp * u)
    @test_throws ArgumentError Symbolics.jacobian_sparsity(ex, collect(u))
    @test_throws ArgumentError Symbolics.jacobian(ex, collect(u))
    @test_throws ArgumentError Symbolics.sparsejacobian(ex, collect(u))
    # independent of the variables: no error
    @variables p
    @test isequal(Symbolics.jacobian([Mp * p + u[1]], collect(u))[1, 1], 1)
    # operand of a registered scalar function with a derivative rule: fine
    J = Symbolics.jacobian([offset(Mp, u[1])], collect(u))
    @test isequal(J[1, 1], 1) && all(iszero, J[1, 2:end])
end

@register_array_symbolic foo(x) begin
    size = (2,)
    eltype = Real
    ndims = 1
end
foo(x) = [x, 2x]

@testset "explicit element dependencies and unrelated elements" begin
    @variables v[1:2]
    J = Symbolics.jacobian([foo(v[1])[1]], collect(v))
    @test !iszero(J[1, 1]) && iszero(J[1, 2])
    @test Symbolics.jacobian_sparsity([foo(v[1])[1]], collect(v)) == sparse([1], [1], true, 1, 2)
    # `Mp * u[2]` does not depend on `u[1]`
    @test iszero(Symbolics.jacobian([Mp * u[2]], [u[1]])[1, 1])
    @test nnz(Symbolics.jacobian_sparsity([Mp * u[2]], [u[1]])) == 0
    @test_throws ArgumentError Symbolics.jacobian([Mp * u[2]], [u[2]])
end

@register_array_symbolic bar(x::AbstractVector) begin
    size = (2,)
    eltype = Real
    ndims = 1
end
bar(x::AbstractVector) = x

@testset "nested opaque calls, element arguments and call-valued arrays" begin
    @variables v[1:2] t w(t)[1:2]
    nested = bar(foo(v[1]))[1]
    @test !iszero(Symbolics.jacobian([nested], collect(v))[1, 1])
    @test iszero(Symbolics.jacobian([nested], collect(v))[1, 2])
    @test is_derivative(unwrap(expand_derivatives(Differential(v[1])(nested))))
    @test iszero(expand_derivatives(Differential(v[2])(nested)))
    @test Symbolics.jacobian_sparsity([nested], collect(v)) == sparse([1], [1], true, 1, 2)
    @test !iszero(Symbolics.jacobian([bar(v)[1]], collect(v))[1, 2])
    # distinct elements of u(t)[1:2] are independent
    @test iszero(Symbolics.jacobian([Mp * w[2]], [w[1]])[1, 1])
    @test nnz(Symbolics.jacobian_sparsity([Mp * w[2]], [w[1]])) == 0
    @test_throws ArgumentError Symbolics.jacobian([Mp * w[2]], [w[2]])
    @test_throws ArgumentError Symbolics.jacobian_sparsity([Mp * w[1]], collect(w))
end

ignore_argument(A, x) = x + 1
@register_symbolic ignore_argument(A, x)
@register_derivative ignore_argument(A, x) 1 (x - x)
@register_derivative ignore_argument(A, x) 2 (x - x + 1)

use_argument(A, x) = x + 1
@register_symbolic use_argument(A, x)
@register_derivative use_argument(A, x) 1 x
@register_derivative use_argument(A, x) 2 (x - x + 1)

@testset "registered zero partial skips the opaque operand check" begin
    ex = [ignore_argument(Mp * u[1], u[2])]
    J = Symbolics.jacobian(ex, collect(u))
    @test iszero(J[1, 1]) && isequal(J[1, 2], 1)
    Jsp = Symbolics.sparsejacobian(ex, collect(u))
    @test Jsp[1, 2] == 1 && iszero(Jsp[1, 1])
    @test Symbolics.jacobian_sparsity(ex, collect(u))[1, 2]
    # negative control: a nonzero partial wrt the arithmetic-array operand still throws
    ex = [use_argument(Mp * u[1], u[2])]
    @test_throws ArgumentError Symbolics.jacobian(ex, collect(u))
    @test_throws ArgumentError Symbolics.sparsejacobian(ex, collect(u))
    @test_throws ArgumentError Symbolics.jacobian_sparsity(ex, collect(u))
end

err_partial(z) = z
@register_symbolic err_partial(z)
@register_derivative err_partial(z) 1 error("unsupported partial")

err_partial_arr(A, x) = x
@register_symbolic err_partial_arr(A, x)
@register_derivative err_partial_arr(A, x) 1 error("unsupported partial")
@register_derivative err_partial_arr(A, x) 2 (x - x + 1)

@testset "registered partials are only evaluated when an opaque operand needs checking" begin
    @variables y
    # no opaque operand: the erroring rule is never evaluated
    @test iszero(Symbolics.jacobian([err_partial(y)], [u[1]])[1, 1])
    @test iszero(Symbolics.sparsejacobian([err_partial(y)], [u[1]])[1, 1])
    @test iszero(nnz(Symbolics.jacobian_sparsity([err_partial(y)], [u[1]])))
    @test nnz(Symbolics.jacobian_sparsity([err_partial(u[1])], [u[1]])) == 1
    # opaque operand and an erroring rule: the original ArgumentError, not the rule's error
    ex = [err_partial_arr(Mp * u[1], u[2])]
    @test_throws ArgumentError Symbolics.jacobian(ex, collect(u))
    @test_throws ArgumentError Symbolics.sparsejacobian(ex, collect(u))
    @test_throws ArgumentError Symbolics.jacobian_sparsity(ex, collect(u))
end

ignore_counter(A, x) = x + 1
@register_symbolic ignore_counter(A, x)
@register_derivative ignore_counter(A, x) 1 (x - x)
@register_derivative ignore_counter(A, x) 2 (x - x + 1)

sum_counter(A, x) = sum(A) + x
@register_symbolic sum_counter(A, x)
@register_derivative sum_counter(A, x) 2 (x - x + 1)

@variables Mq::SparseMatrixCSC{Float64, Int} p

@testset "zero-partial calls nested in every direction around opaque arithmetic" begin
    function check(expr)
        J = Symbolics.jacobian([expr], collect(u))
        @test iszero(J[1, 1]) && isequal(J[1, 2], 1)
        Jsp = Symbolics.sparsejacobian([expr], collect(u))
        @test iszero(Jsp[1, 1]) && Jsp[1, 2] == 1
        @test Symbolics.jacobian_sparsity([expr], collect(u))[1, 2]
    end
    # zero-partial call inside the opaque arithmetic
    check(sum_counter(Mp * ignore_counter(u[1], p), u[2]))
    # several levels of nesting
    check(sum_counter(Mp * ignore_counter(Mq * ignore_counter(u[1], p), p), u[2]))
    # zero-partial calls both inside and enclosing the opaque arithmetic
    check(ignore_argument(Mp * ignore_counter(u[1], p), u[2]))

    # negative controls: still rejected
    for expr in (
            sum_counter(Mp * use_argument(u[1], p), u[2]),
            sum_counter(Mp * err_partial_arr(u[1], p), u[2]),
            sum_counter(Mp * ignore_counter(u[2], u[1]), u[2]),
            Mp * ignore_counter(u[1], p) + Mp * u[1],
        )
        @test_throws ArgumentError Symbolics.jacobian([expr], collect(u))
        @test_throws ArgumentError Symbolics.sparsejacobian([expr], collect(u))
        @test_throws ArgumentError Symbolics.jacobian_sparsity([expr], collect(u))
    end
end

takeslice(x) = x
@register_array_symbolic takeslice(x::AbstractVector) begin
    size = size(x)
    eltype = eltype(x)
    ndims = 1
end
sumslice(x) = sum(x)
@register_symbolic sumslice(x::AbstractVector)

@variables t Mdep(t)::SparseMatrixCSC{Float64, Int}

@testset "literal slices depend only on the selected elements" begin
    ex = collect(takeslice(u[1:2]))
    J = Symbolics.jacobian(ex, collect(u))
    @test all(j -> is_derivative(unwrap(j)), J[:, 1:2])
    @test all(iszero, J[:, 3:N])
    Jsp = Symbolics.sparsejacobian(ex, collect(u))
    @test nnz(Jsp) == 4
    @test all(j -> is_derivative(unwrap(j)), nonzeros(Jsp))
    @test all(iszero, Jsp[:, 3:N])
    @test Symbolics.jacobian_sparsity(ex, collect(u)) == sparse([1, 1, 2, 2], [1, 2, 1, 2], true, 2, N)
    # an opaque coefficient of a slice does not depend on columns outside the slice
    prod = [unwrap(Mp) * unwrap(sumslice(u[1:2]))]
    @test nnz(Symbolics.jacobian_sparsity(prod, [u[3]])) == 0
    @test_throws ArgumentError Symbolics.jacobian_sparsity(prod, [u[1]])
    @test_throws ArgumentError Symbolics.jacobian(prod, [u[1]])
    # parameters of the indexee are still dependencies
    @variables w(t)[1:2]
    @test Symbolics.jacobian_sparsity([sumslice(w[1:2])], [t]) == sparse([1], [1], true, 1, 1)
end

@testset "array coefficients that are calls or composite terms" begin
    @variables p
    ucol = collect(u)
    for ex in (
            Symbolics.scalarize(Mdep * u),
            [unwrap(2 * Mp) / unwrap(u[1])],
            [Mdep * u[1]],
        )
        @test_throws ArgumentError Symbolics.jacobian(ex, ucol)
        @test_throws ArgumentError Symbolics.sparsejacobian(ex, ucol)
        @test_throws ArgumentError Symbolics.jacobian_sparsity(ex, ucol)
        # Num-wrapped operands with raw symbolic variables
        @test_throws ArgumentError Symbolics.jacobian(Num.(ex), unwrap.(ucol))
    end
    # the condition of a conditional has no derivative, so the coefficient never meets `u[1]`
    ex = [Mp * ifelse(u[1] > 0, p, 2p)]
    @test all(iszero, Symbolics.jacobian(ex, ucol))
    @test all(iszero, Symbolics.sparsejacobian(ex, ucol))
    @test all(j -> iszero(Num(j)), Symbolics.jacobian(Num.(ex), unwrap.(ucol)))
    # controls: a scalar-typed registered kernel and a coefficient independent of `vars`
    @test isequal(Symbolics.jacobian([offset(Mp, u[1])], ucol)[1, 1], 1)
    @test isequal(Symbolics.jacobian([Mdep * p + u[1]], ucol)[1, 1], 1)
end

@testset "exprs_occur_in is purely structural" begin
    @test Symbolics.exprs_occur_in([u[1], u[2]], unwrap(Mp) * u[1]) == Bool[1, 0]
    @test_throws ArgumentError Symbolics.jacobian_sparsity([unwrap(Mp) * u[1]], [u[1], u[2]])
end

@testset "indexed array conditionals depend only on the selected elements" begin
    @variables v[1:N]
    ex = [Mp * ifelse(t > 0, u, v)[1]]
    @test all(iszero, Symbolics.jacobian(ex, [u[2]]))
    @test all(iszero, Symbolics.sparsejacobian(ex, [u[2]]))
    @test_throws ArgumentError Symbolics.jacobian(ex, [u[1]])
end

@testset "throw_no_derivative on indexed array calls" begin
    @variables v[1:2] z(t)[1:2]
    for ex in (foo(v[1])[1], foo(2v[1])[1], ifelse(t > 0, foo(v[1]), v)[1])
        @test_throws Symbolics.DerivativeNotDefinedError expand_derivatives(
            Differential(v[1])(ex); throw_no_derivative = true
        )
    end
    # the unknown derivative of a dependent array variable is not an error
    Dz = Differential(t)(z[1])
    @test isequal(expand_derivatives(Dz; throw_no_derivative = true), Dz)
end

@testset "non-symbolic entries in vars" begin
    @test Symbolics.jacobian_sparsity([1], [1]) == sparse([1], [1], true, 1, 1)
    @test Symbolics.jacobian_sparsity([u[1]], [u[1], 1]) == sparse([1], [1], true, 1, 2)
end

@variables v4[1:N]

@testset "an indexed conditional used as a differentiation variable" begin
    z = ifelse(t > 0, u, v4)[1]
    ex = [Mp * z]
    @test_throws ArgumentError Symbolics.jacobian(ex, [z])
    @test_throws ArgumentError Symbolics.sparsejacobian(ex, [z])
    @test_throws ArgumentError Symbolics.jacobian_sparsity(ex, [z])
end

@register_array_symbolic outer_arr(s) begin
    size = (2,)
    eltype = Real
    ndims = 1
end
outer_arr(s) = [s, 2s]
@register_derivative outer_arr(s) 1 Symbolics.SymbolicUtils.Const{Symbolics.SymbolicUtils.SymReal}([1, 2])
no_rule(y) = y
@register_symbolic no_rule(y)

@testset "throw_no_derivative reaches the arguments of an indexed array call" begin
    @variables y g(..)[1:2]
    for ex in (outer_arr(no_rule(y))[1], g(no_rule(y))[1])
        @test_throws Symbolics.DerivativeNotDefinedError expand_derivatives(
            Differential(y)(ex); throw_no_derivative = true
        )
    end
end

@variables x y

function check_entry(expr, var, expected)
    J = Symbolics.jacobian([expr], [var])
    @test isequal(J[1, 1], expected)
    return @test isequal(Symbolics.sparsejacobian([expr], [var])[1, 1], expected)
end

@testset "the integration variable of an integral is bound" begin
    I = Integral(x in Symbolics.DomainSets.ClosedInterval(0, 1))
    check_entry(I(Mp * x), x, 0)
    check_entry(I(Mp * x) + x, x, 1)
    check_entry(I(I(Mp * x)) + x, x, 1)
    @test Symbolics.jacobian_sparsity([I(Mp * x)], [x]) == sparse([1], [1], true, 1, 1)
    # negative controls: the integrand or a limit depends on the variable
    Iv = Integral(x in Symbolics.DomainSets.ClosedInterval(0, y))
    for ex in (I(Mp * y), I(Mp * x * y), Iv(Mp * x))
        @test_throws ArgumentError Symbolics.jacobian([ex], [y])
        @test_throws ArgumentError Symbolics.sparsejacobian([ex], [y])
        @test_throws ArgumentError Symbolics.jacobian_sparsity([ex], [y])
    end
    # an array argument holding only the bound variable is independent of it
    check_entry(foo(I(x))[1], x, 0)
    check_entry(bar([I(x), y])[1], x, 0)
end

constant_kernel(z) = 2
@register_symbolic constant_kernel(z)
@register_derivative constant_kernel(z) 1 (z - z)

@testset "strict mode skips arguments whose derivative is zero" begin
    for ex in (
            outer_arr(constant_kernel(x))[1], outer_arr(ifelse(x > 0, 1, 2))[1],
            bar([constant_kernel(x), y])[1],
        )
        @test iszero(Num(expand_derivatives(Differential(x)(ex); throw_no_derivative = true)))
        @test iszero(Symbolics.jacobian([ex], [x]; throw_no_derivative = true)[1, 1])
        @test iszero(Symbolics.sparsejacobian([ex], [x]; throw_no_derivative = true)[1, 1])
    end
    for ex in (foo(x)[1], bar([x, y])[1])
        @test_throws Symbolics.DerivativeNotDefinedError expand_derivatives(
            Differential(x)(ex); throw_no_derivative = true
        )
    end
end

@register_array_symbolic array_rule(v::AbstractVector) begin
    size = (2,)
    eltype = Real
    ndims = 1
end
array_rule(v::AbstractVector) = v
@register_derivative array_rule(v) 1 Symbolics.SymbolicUtils.Const{Symbolics.SymbolicUtils.SymReal}([1, 2])

@testset "a partial derivative wrt an array argument cannot be chained" begin
    for a in (u, u[1:2], 2 .* u, bar(u))
        ex = array_rule(a)[1]
        @test is_derivative(unwrap(Symbolics.jacobian([ex], [u[1]])[1, 1]))
        @test_throws Symbolics.DerivativeNotDefinedError expand_derivatives(
            Differential(u[1])(ex); throw_no_derivative = true
        )
    end
    @test iszero(Symbolics.jacobian([array_rule(u[1:2])[1]], [u[3]])[1, 1])
end

pair_step(a, b) = a + b
@register_symbolic pair_step(a, b)
@register_array_symbolic arr_result(z) begin
    size = (2,)
    eltype = Real
    ndims = 1
end
arr_result(z) = [z, 2z]

shared_graph(node, depth) = depth == 0 ? node : (n = shared_graph(node, depth - 1); pair_step(n, n))

@testset "occurrence in a shared expression graph is searched once per node" begin
    ex = unwrap(arr_result(shared_graph(u[1], 20))[1])
    absent = unwrap(u[2])
    @test !Symbolics._occurs_in(absent, ex)
    @test (@allocated Symbolics._occurs_in(absent, ex)) < 100_000
    @test iszero(Num(expand_derivatives(Differential(u[2])(ex))))
    selected = unwrap(arr_result(shared_graph(u[1], 3))[1])
    @test !iszero(Symbolics.jacobian([selected], [u[1]])[1, 1])
end

drop_both(a, b) = a
@register_symbolic drop_both(a, b)
@register_derivative drop_both(a, b) 1 (a - a)
@register_derivative drop_both(a, b) 2 (a - a)

@testset "pruning zero partials visits a shared graph once per node" begin
    ex = [Mp * shared_graph(drop_both(u[1], u[2]), 20)]
    vars = [u[1]]
    check() = Symbolics._check_no_array_symbol_operands(ex, vars)
    @test check() === nothing
    @test (@allocated check()) < 100_000
end

function disjoint_slices(a, n)
    rows = collect(takeslice(a[1:n]))
    cols = collect(a[(n + 1):(2n)])
    return rows, cols
end

# fresh symbols for every size, so that no cache holds an answer for them
function slice_jacobian_bytes(name, n)
    a = only(@variables $name[1:(2n)])
    rows, cols = disjoint_slices(a, n)
    bytes = @allocated J = Symbolics.jacobian(rows, cols)
    @test all(iszero, J)
    return bytes
end

@testset "disjoint literal slices are not rescanned for every pair" begin
    slice_jacobian_bytes(:warmup, 4)
    small = slice_jacobian_bytes(:small, 64)
    large = slice_jacobian_bytes(:large, 128)
    # quadratic growth is 4x, rescanning the slice for every pair is 8x
    @test large < 6 * small
end

function selected_slice_bytes(name, n)
    a = only(@variables $name[1:n])
    rows = collect(takeslice(a[1:n]))
    cols = collect(a)
    bytes = @allocated J = Symbolics.jacobian(rows, cols)
    @test all(j -> is_derivative(unwrap(j)), J)
    return bytes
end

@testset "selected literal slices are not rescanned for every pair" begin
    selected_slice_bytes(:warmup_sel, 4)
    small = selected_slice_bytes(:small_sel, 64)
    large = selected_slice_bytes(:large_sel, 128)
    @test large < 6 * small
end

@testset "distinct literal slices of one array keep distinct cache entries" begin
    function patterns()
        return map((1:2, 2:3, 1:2)) do r
            ex = collect(takeslice(u[r]))
            fwd = Symbolics.jacobian(ex, collect(u))
            rev = Symbolics.jacobian(ex, reverse(collect(u)))
            (findall(!iszero, vec(any(!iszero, fwd; dims = 1))), findall(!iszero, vec(any(!iszero, rev; dims = 1))))
        end
    end
    expected = (([1, 2], [3, 4]), ([2, 3], [2, 3]), ([1, 2], [3, 4]))
    @test patterns() == expected
    tasks = [Threads.@spawn(patterns()) for _ in 1:2]
    @test all(t -> fetch(t) == expected, tasks)
end

@testset "matrix slices select by every index" begin
    @variables mm[1:3, 1:3]
    for (slice, columns) in ((mm[1:2, 2], [4, 5]), (mm[:, 3], [7, 8, 9]), (mm[2, 2:3], [5, 8]))
        J = Symbolics.jacobian(collect(takeslice(slice)), vec(collect(mm)))
        @test findall(!iszero, vec(any(!iszero, J; dims = 1))) == columns
    end
end

@testset "opaque coefficients behind conditionals, elementary functions and integrals" begin
    I01 = Integral(t in Symbolics.DomainSets.ClosedInterval(0, 1))
    for ex in (
            ifelse(x > 0, 2Mp, 3Mp) * y, max(2Mp, 3Mp) * y, min(2Mp, 3Mp) * y,
            y / ifelse(x > 0, 2Mp, 3Mp), (1 + ifelse(x > 0, 2Mp, 1)) * y,
            sin(2Mp) * y, I01(Mp * x) * y,
        )
        @test_throws ArgumentError Symbolics.jacobian([ex], [y])
        @test_throws ArgumentError Symbolics.sparsejacobian([ex], [y])
        @test_throws ArgumentError Symbolics.jacobian_sparsity([ex], [y])
    end
    check_entry(ifelse(x > 0, 2Mp, 3Mp) * p + y, y, 1)
end

@testset "a moving integration limit multiplies the integrand" begin
    upper = Integral(t in Symbolics.DomainSets.ClosedInterval(0, x))
    lower = Integral(t in Symbolics.DomainSets.ClosedInterval(x, 1))
    for ex in (x + upper(Mp * y), upper(Mp * y), lower(Mp * y), upper(Mp), upper(upper(Mp * y)))
        @test_throws ArgumentError Symbolics.jacobian([ex], [x])
        @test_throws ArgumentError Symbolics.sparsejacobian([ex], [x])
        @test_throws ArgumentError Symbolics.jacobian_sparsity([ex], [x])
    end
    # limits with a zero derivative do not move
    fixed = Integral(t in Symbolics.DomainSets.ClosedInterval(0, constant_kernel(x)))
    @test iszero(Symbolics.jacobian([fixed(Mp * y)], [x])[1, 1])
end

@register_array_symbolic picky(a, b) begin
    size = (2,)
    eltype = Real
    ndims = 1
end
picky(a, b) = [b, b]
@register_derivative picky(a, b) 1 error("unsupported partial")
@register_derivative picky(a, b) 2 Symbolics.SymbolicUtils.Const{Symbolics.SymbolicUtils.SymReal}([1, 1])

@testset "the partial of an argument which contributes nothing is not evaluated" begin
    for a in (y, constant_kernel(u[1]))
        ex = picky(a, u[1])[1]
        for strict in (false, true)
            # the registered partial is indexed, not folded, so the entry reads `[1, 1][1]`
            J = Symbolics.jacobian([ex], collect(u); throw_no_derivative = strict)
            @test !iszero(J[1, 1]) && !is_derivative(unwrap(J[1, 1])) && all(iszero, J[1, 2:end])
            Jsp = Symbolics.sparsejacobian([ex], collect(u); throw_no_derivative = strict)
            @test isequal(Jsp[1, 1], J[1, 1])
        end
    end
end

@register_array_symbolic zero_partial(v::AbstractVector) begin
    size = (2,)
    eltype = Real
    ndims = 1
end
zero_partial(v::AbstractVector) = [1, 2]
@register_derivative zero_partial(v) 1 Symbolics.SymbolicUtils.Const{Symbolics.SymbolicUtils.SymReal}(zeros(2, 4))
@register_array_symbolic zero_row(v::AbstractVector) begin
    size = (2,)
    eltype = Real
    ndims = 1
end
zero_row(v::AbstractVector) = [1, sum(v)]
@register_derivative zero_row(v) 1 Symbolics.SymbolicUtils.Const{Symbolics.SymbolicUtils.SymReal}([0 0 0 0; 1 1 1 1])
@register_array_symbolic zero_scalar_partial(z) begin
    size = (2,)
    eltype = Real
    ndims = 1
end
zero_scalar_partial(z) = [1, 2]
@register_derivative zero_scalar_partial(z) 1 Symbolics.SymbolicUtils.Const{Symbolics.SymbolicUtils.SymReal}([0, 0])

@testset "a registered zero partial of an array call" begin
    for ex in (
            zero_partial(u)[1], zero_partial(u[1:4])[1], zero_row(u)[1],
            zero_scalar_partial(no_rule(u[1]))[1],
        )
        for strict in (false, true)
            J = Symbolics.jacobian([ex], collect(u); throw_no_derivative = strict)
            @test all(iszero, J)
            Jsp = Symbolics.sparsejacobian([ex], collect(u); throw_no_derivative = strict)
            @test all(iszero, Jsp)
        end
    end
    # the other row is not zero, and there is no chain rule for it
    @test is_derivative(unwrap(Symbolics.jacobian([zero_row(u)[2]], [u[1]])[1, 1]))
end

@testset "every elementary function defined on matrices keeps a value opaque" begin
    for f in (cosh, sinh, tanh, asin, acos, atan, asinh, cos, exp, sqrt, inv)
        @test_throws ArgumentError Symbolics.jacobian([f(2Mp) * y], [y])
        @test_throws ArgumentError Symbolics.jacobian_sparsity([f(2Mp) * y], [y])
    end
end

@register_array_symbolic pair_arr(a, b) begin
    size = (2,)
    eltype = Real
    ndims = 1
end
pair_arr(a, b) = [a + b, 2a]

@testset "repeated or nested arguments without partials keep the original differential" begin
    for (a, b) in ((u[1], u[1]), (2u[1], 2u[1]), (u[1], sin(u[1])))
        ex = pair_arr(a, b)[1]
        @test isequal(Symbolics.jacobian([ex], [u[1]])[1, 1], Differential(u[1])(ex))
        @test_throws Symbolics.DerivativeNotDefinedError expand_derivatives(
            Differential(u[1])(ex); throw_no_derivative = true
        )
    end
end

@testset "a limit with a zero derivative does not move in the operand guard" begin
    fixed = Integral(t in Symbolics.DomainSets.ClosedInterval(0, constant_kernel(x)))
    # the integral of the zero integrand is left unfolded, as for a scalar integrand
    check_entry(fixed(Mp * t) + x, x, 1 + unwrap(fixed(0 * t)))
    @test_throws ArgumentError Symbolics.jacobian([fixed(Mp * x * y)], [y])
end

@testset "the operand guard follows the selected element" begin
    for ex in (Mp * zero_row(u)[1], Mp * [y, u[1]][1], Mp * zero_partial(u)[1])
        @test all(iszero, Symbolics.jacobian([ex], collect(u)))
        @test all(iszero, Symbolics.sparsejacobian([ex], collect(u)))
    end
    for ex in (Mp * zero_row(u)[2], Mp * [y, u[1]][2])
        @test_throws ArgumentError Symbolics.jacobian([ex], collect(u))
        @test_throws ArgumentError Symbolics.jacobian_sparsity([ex], collect(u))
    end
end

@testset "a zero partial of the differentiation variable itself" begin
    ex = zero_scalar_partial(u[1])[1]
    @test iszero(Symbolics.jacobian([ex], [u[1]])[1, 1])
    @test iszero(Symbolics.derivative(ex, u[1]; throw_no_derivative = true))
    @test iszero(Symbolics.jacobian([foo(ex)[1]], [u[1]]; throw_no_derivative = true)[1, 1])
end

@testset "a constant integral as an argument of an array call" begin
    fixed = Integral(t in Symbolics.DomainSets.ClosedInterval(0, constant_kernel(x)))
    for ex in (foo(fixed(t))[1], Mp * foo(fixed(t))[1])
        @test iszero(Symbolics.derivative(ex, x; throw_no_derivative = true))
        @test iszero(Symbolics.jacobian([ex], [x]; throw_no_derivative = true)[1, 1])
    end
end

@testset "a zero row of a partial is not an operand dependence" begin
    for ex in (Mp * foo(zero_row(u)[1])[1], Mp * zero_row(u[1:4])[1])
        @test all(iszero, Symbolics.jacobian([ex], collect(u)))
        @test all(iszero, Symbolics.sparsejacobian([ex], collect(u)))
    end
end

@testset "a dynamic lookup into a dependent array still depends on it" begin
    @variables w(t)[1:2] i::Int
    ex = [Mp * w[i]]
    @test_throws ArgumentError Symbolics.jacobian_sparsity(ex, [w[1]])
end

@testset "opaque coefficients behind indexed conditionals and array literals" begin
    a = Num(2Mp)
    b = Num(3Mp)
    @variables k::Int
    ex = y * ifelse(x > 0, [a, b], [b, a])[1]
    @test_throws ArgumentError Symbolics.jacobian([ex], [y])
    @test_throws ArgumentError Symbolics.sparsejacobian([ex], [y])
    @test_throws ArgumentError Symbolics.jacobian_sparsity([ex], [y])
    check_entry(y * p + ifelse(x > 0, [a, b], [b, a])[1], y, p)
    # `jacobian` cannot scalarize a symbolic index, so only the pattern is checked
    @test_throws ArgumentError Symbolics.jacobian_sparsity(
        [y * ifelse(x > 0, [a, b], [b, a])[unwrap(k)]], [y]
    )
    @test Symbolics.jacobian_sparsity([y * ifelse(x > 0, [p, 1], [1, p])[unwrap(k)]], [y])[1, 1]
end

@register_array_symbolic mix(a, b::AbstractVector) begin
    size = (2,)
    eltype = Real
    ndims = 1
end
mix(a, b::AbstractVector) = [a, sum(b)]

@testset "a disjoint slice does not overlap a scalar argument" begin
    ex = mix(2u[1], u[2:3])[1]
    d = Symbolics.derivative(ex, u[1])
    @test !iszero(d)
    @test isequal(Symbolics.jacobian([ex], [u[1]])[1, 1], d)
    @test isequal(Symbolics.sparsejacobian([ex], [u[1]])[1, 1], d)
    @test iszero(Symbolics.jacobian([ex], [u[4]])[1, 1])
    # an overlapping slice still keeps the whole call unevaluated
    overlapping = mix(2u[1], u[1:2])[1]
    @test is_derivative(unwrap(Symbolics.derivative(overlapping, u[1])))
end

@testset "the slice cache follows the derivative cache management" begin
    @test Symbolics._slice_elements in Symbolics.cached_derivative_functions()
    Symbolics.toggle_derivative_caching!(false)
    @test !Symbolics.SU.is_caching_enabled(Symbolics._slice_elements)
    Symbolics.toggle_derivative_caching!(true)
    Symbolics.clear_derivative_caches!()
    @test Symbolics.SU.is_caching_enabled(Symbolics._slice_elements)
end

@register_array_symbolic constant_first(x) begin
    size = (2,)
    eltype = Real
    ndims = 1
end
constant_first(x) = [1, x]
@register_derivative constant_first(x) 1 Symbolics.SymbolicUtils.Const{Symbolics.SymbolicUtils.SymReal}([0, 1])

total(z::AbstractVector) = sum(z)
@register_symbolic total(z::AbstractVector)

@testset "a scalar argument computed from an array stays unevaluated" begin
    for a in (total(u), total(u[1:2]), total(2u), total(u) + u[1])
        ex = constant_first(a)[2]
        d = Symbolics.derivative(ex, u[1])
        @test is_derivative(unwrap(d))
        @test isequal(Symbolics.jacobian([ex], [u[1]])[1, 1], d)
        @test isequal(Symbolics.sparsejacobian([ex], [u[1]])[1, 1], d)
        @test_throws Symbolics.DerivativeNotDefinedError Symbolics.derivative(
            ex, u[1]; throw_no_derivative = true
        )
        # the partial of the first output is zero, so it needs no tangent
        @test iszero(Symbolics.jacobian([constant_first(a)[1]], [u[1]])[1, 1])
    end
    # an array without the variable is still no dependence
    other = constant_first(total(u[2:3]) + u[1])[2]
    @test iszero(Symbolics.jacobian([constant_first(total(u[2:3]))[2]], [u[1]])[1, 1])
    @test is_derivative(unwrap(Symbolics.derivative(other, u[1])))
end

@testset "an element of a registered call with a sibling output as a variable" begin
    for q in (u[1], x)
        r = constant_first(q)
        ex = Mp * r[1] + y
        for vars in ([q, y], [q, y, r[2]], [r[2], y])
            expected = [isequal(v, y) for v in vars]
            J = Symbolics.jacobian([ex], vars; throw_no_derivative = true)
            @test isequal(vec(J), Num.(Int.(expected)))
            @test findall(!iszero, vec(Symbolics.sparsejacobian([ex], vars))) == findall(expected)
            # the structural pattern is conservative, so only the dependence is checked
            @test Symbolics.jacobian_sparsity([ex], vars)[1, findfirst(isequal(y), vars)]
        end
        # a row which does depend on a variable is still rejected, never zero
        for (e, vars) in (
                (Mp * r[2] + y, [q, y, r[1]]),
                (Mp * r[1] + y, [y, r[1]]),
                (Mp * r[2], [r[2]]),
            )
            @test_throws ArgumentError Symbolics.jacobian([e], vars)
            @test_throws ArgumentError Symbolics.sparsejacobian([e], vars)
            @test_throws ArgumentError Symbolics.jacobian_sparsity([e], vars)
        end
    end
end

# fresh symbols for every size, so that no cache holds an answer for them
function integral_pattern_bytes(name, n)
    v = only(@variables $name[1:n])
    fixed = Integral(t in Symbolics.DomainSets.ClosedInterval(0, 1))
    ops = [fixed(sin(t * w)) for w in collect(v)]
    vars = collect(v)
    bytes = @allocated P = Symbolics.jacobian_sparsity(ops, vars)
    @test P == sparse(1:n, 1:n, true)
    return bytes
end

@testset "fixed-bound integrals do not copy the variables per row" begin
    integral_pattern_bytes(:warmup_int, 4)
    small = integral_pattern_bytes(:small_int, 256)
    large = integral_pattern_bytes(:large_int, 1024)
    # linear growth is 4x, a copy of the variables per row is 16x
    @test large < 8 * small
    # a bound variable which is also a differentiation variable stays bound
    fixed = Integral(t in Symbolics.DomainSets.ClosedInterval(0, 1))
    @test iszero(Symbolics.jacobian([fixed(Mp * t)], [t])[1, 1])
    @test_throws ArgumentError Symbolics.jacobian([fixed(Mp * t * x) + fixed(Mp * t * y)], [t, y])
end

@testset "variables which appear only in integral limits" begin
    @variables a[1:2] b c
    moving = Integral(t in Symbolics.DomainSets.ClosedInterval(0, a[1]))
    scalar_limit = Integral(t in Symbolics.DomainSets.ClosedInterval(0, b))
    cases = (
        (moving(t), [a[1], a[2]]), (foo(moving(t))[1], [a[1], a[2]]), (sin(moving(t)) + x, [a[1], a[2]]),
        (scalar_limit(t), [b, c]), (foo(scalar_limit(t))[1], [b, c]),
    )
    for (ex, vars) in cases
        d = Symbolics.derivative(ex, vars[1])
        @test !iszero(d)
        J = Symbolics.jacobian([ex], vars)
        @test isequal(J[1, 1], d) && iszero(J[1, 2])
        Jsp = Symbolics.sparsejacobian([ex], vars)
        @test isequal(Jsp[1, 1], d) && iszero(Jsp[1, 2])
        @test Symbolics.jacobian_sparsity([ex], vars)[1, :] == [true, false]
    end
end

@register_array_symbolic pair(a::AbstractVector, b::AbstractVector) begin
    size = (2,)
    eltype = Real
    ndims = 1
end
pair(a::AbstractVector, b::AbstractVector) = [sum(a), sum(b)]

@testset "the shortcut for calls on literal ranges agrees with the full occurrence walk" begin
    @variables a[1:6] b[1:6] A[1:3, 1:3] w(t)[1:6] q(a)[1:4]
    calls = (
        takeslice(a[2:4]), pair(a[1:2], a[4:5]), pair(a[1:2], b[3:4]), pair(b[1:2], b[3:4]),
        mix(a[1], a[3:4]), pair(2a[1:2], a[4:5]), takeslice(A[1:2, 2]), takeslice(w[2:4]),
        pair(a[1:2], w[4:5]), takeslice(q[1:2]),
    )
    elements = (collect(a)..., collect(b)..., collect(w)..., q[1], q[3], A[1, 2], A[3, 3], x)
    shortcut = 0
    for call in calls, x in elements
        arr, v = unwrap(call), unwrap(x)
        Symbolics.is_scalar_indexed(v) || continue
        sliced = Symbolics._occurs_in_slices(v, arr)
        sliced === nothing && continue
        shortcut += 1
        @test sliced == Symbolics._occurs_in(v, arr)
    end
    # the shortcut was exercised, and its positive answers are not dropped
    @test shortcut > 100
    @test Symbolics._occurs_in_slices(unwrap(w[3]), unwrap(takeslice(w[2:4])))
    # a variable inside the parameters of a dependent array is left to the full walk
    @test Symbolics._occurs_in_slices(unwrap(a[1]), unwrap(takeslice(q[1:2]))) === nothing
    @test Symbolics.occursin_info(unwrap(a[1]), unwrap(takeslice(q[1:2])[1]))
    @test Symbolics._occurs_in_slices(unwrap(a[3]), unwrap(takeslice(a[2:4])))
    @test is_derivative(unwrap(Symbolics.jacobian([takeslice(a[2:4])[2]], [a[3]])[1, 1]))
    @test iszero(Symbolics.jacobian([takeslice(a[2:4])[2]], [a[5]])[1, 1])
end
