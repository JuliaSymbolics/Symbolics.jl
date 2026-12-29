using Symbolics
using SymbolicUtils, Test
using Symbolics: symtype, shape, wrap, unwrap, Arr, jacobian, @variables, value, get_variables, @arrayop, getname, metadata, scalarize, SConst
using Base: Slice
using SymbolicUtils: Sym, term, operation, search_variables
import SymbolicUtils.Code: toexpr
import LinearAlgebra
import LinearAlgebra: dot, Adjoint, cross, Diagonal, diagm, eigmax, eigmin, normalize, opnorm
using StaticArraysCore: SArray
using SparseArrays: sparse
import ..limit2

struct TestMetaT end
Symbolics.option_to_metadata_type(::Val{:test_meta}) = TestMetaT

@testset "arrays" begin
    @variables X[1:5, 1:5] Y[1:5, 1:5]
    @test_throws ArgumentError X[1000]
    @test_throws BoundsError X[10, 1]
    @test typeof(X) <: Arr
    @test shape(X) == [1:5, 1:5]
    @test shape(Y) == [1:5, 1:5]

    A = Y[2, :]
    @test typeof(A) <: Arr{Num, 1}
    @test axes(A) == (1:5,)

    B = A[3:5]
    @test axes(B) == (Slice(1:3),)

    @syms i::Int j::Int
    @test symtype(X[i, j]) == Real
    @test symtype(X[1, j]) == Real

    @variables t x(t)[1:2]
    @test isequal(collect(search_variables(0 ~ x[1])), [x[1]])
    @test search_variables(2x) == Set([x]) # both array elements are present
    @test isequal(collect(search_variables(2x[1])), [x[1]])
end

@testset "getname" begin
    @variables t x(t)[1:4]
    v = Symbolics.lower_varname(unwrap(x[2]), unwrap(t), 2)
    @test operation(v) == getindex
    @test unwrap_const(arguments(v)[2]) == 2
    @test getname(v) == getname(arguments(v)[1]) == Symbol("xˍtt")
end

@testset "getindex" begin
    @variables X[1:5, 1:5] Y[1:5, 1:5]

    @test isequal(X[1, 1], wrap(term(getindex, unwrap(X), 1, 1)))

    XX = unwrap(X)
    idxterm = term(getindex, XX, 1, :; type = Vector{Real}, shape = [1:5])
    @test isequal(unwrap(X[1, :]), Symbolics.@arrayop((j,), XX[1, j], term = idxterm))
    idxterm = term(getindex, XX, :, 2; type = Vector{Real}, shape = [1:5])
    @test isequal(unwrap(X[:, 2]), Symbolics.@arrayop((i,), XX[i, 2], term = idxterm))
    idxterm = term(getindex, XX, :, 2:3; type = Matrix{Real}, shape = [1:5, 1:2])
    @test isequal(unwrap(X[:, 2:3]), Symbolics.@arrayop((i, j), XX[i, j], (j in 2:3), term = idxterm))

    @variables t x(t)[1:4]
    @syms i::Int
    @test isequal(x[i], operation(unwrap(x))(t)[i])

    @variables tv v(tv)[1:2] [test_meta = 4] v2(tv)[1:3] [test_meta = [1, 2, 3]]
    @test !isnothing(metadata(unwrap(v)))
    @test hasmetadata(unwrap(v), TestMetaT)
    @test getmetadata(unwrap(v), TestMetaT) == 4
    @test getmetadata(unwrap(v2), TestMetaT) == [1, 2, 3]
    vs = scalarize(v)
    vsw = unwrap.(vs)
    vs2 = scalarize(v2)
    vsw2 = unwrap.(vs2)
    vswparent = arguments(vsw[1])[1]
    @test !isnothing(metadata(vswparent))
    @test hasmetadata(vswparent, TestMetaT)
    @test getmetadata(vswparent, TestMetaT) == 4
end

@testset "maketerm" begin
    @variables A[1:5, 1:5] B[1:5, 1:5] C

    T = unwrap(3A)
    @test isequal(T, Symbolics.maketerm(typeof(T), operation(T), arguments(T), nothing))
    T2 = unwrap(3B)
    @test isequal(T2, Symbolics.maketerm(typeof(T), operation(T), [3, unwrap(B)], nothing))
    T3 = unwrap(A .^ 2)
    @test isequal(T3, Symbolics.maketerm(typeof(T3), operation(T3), arguments(T3), nothing))
    T4 = unwrap(A .* C)
    @test isequal(T4, Symbolics.maketerm(typeof(T4), operation(T4), arguments(T4), nothing))
end

getdef(v) = Symbolics.getdefaultval(v)
@testset "broadcast & scalarize" begin
    @variables A[1:5, 1:3] = 42ones(5, 3) b[1:3] = [2, 3, 5] t x(t)[1:4] u[1:1]
    AA = Symbolics.scalarize(A)
    bb = Symbolics.scalarize(b)
    @test all(isequal(42), getdef.(AA))
    @test getdef.(bb) == [2, 3, 5]
    @test isequal(Symbolics.scalarize([b .* 1; b .* 1]), [bb; bb])
    @test isequal(Symbolics.scalarize(b .^ 1), bb)
    c = A * b

    # Test for issue #575: adjoint multiplication with Symbolics.Arr should not be ambiguous
    @variables d[1:3] E[1:3, 1:3]
    d_vec = collect(d)  # Convert to Vector{Num}
    # These should work without MethodError due to ambiguity
    @test d_vec' isa Adjoint{Num, Vector{Num}}
    @test E isa Symbolics.Arr{Num, 2}
    result1 = d_vec' * E  # This was causing ambiguity error
    result2 = d_vec' * inv(E) * d_vec  # The original failing expression from issue #575
    @test size(result1) == (1, 3)
    @test size(result2) == ()

    @test isequal(
        collect(sin.(x)),
        sin.([x[i] for i in 1:4])
    )

    @test isequal(
        Symbolics.scalarize(sin.(A .* c)[1, 1]),
        sin(
            A[1, 1] * (
                b[1] * A[1, 1] +
                    b[2] * A[1, 2] +
                    b[3] * A[1, 3]
            )
        )
    )

    D = Differential(t)
    # @test isequal(collect(D.(x) .~ x), map(i -> D(x[i]) ~ x[i], eachindex(x)))
    @test_throws ArgumentError A ~ t
    @test isequal(D(x[1]), D(x)[1])
    a = Symbolics.unwrap(D(x)[1])
    @test Symbolics.operation(a) == D
    @test isequal(only(Symbolics.arguments(a)), Symbolics.unwrap(x[1]))

    # #448
    @test isequal(Symbolics.scalarize(u + u), [2u[1]])

    # #417
    @test isequal(Symbolics.scalarize(x'), Symbolics.scalarize(unwrap(x))')

    # #483
    # examples by @gronniger
    @variables A[1:2, 1:2]

    test_mat = [1 2; 3 4]
    repl_dict = Dict(Symbolics.scalarize(A .=> test_mat))
    A2 = A^2
    A3 = A^3
    A4 = A^4
    A5 = A^5
    A6 = A^6
    A7 = A^7

    @syms i::Int j::Int k::Int l::Int m::Int n::Int

    A_ = unwrap(A)
    A3_ = wrap(@arrayop (i, j) A_[i, k] * A_[k, l] * A_[l, j])
    A4_ = wrap(@arrayop (i, j) A_[i, k] * A_[k, l] * A_[l, m] * A_[m, j])
    A5_ = wrap(@arrayop (i, j) A_[i, k] * A_[k, l] * A_[l, m] * A_[m, n] * A_[n, j])

    @test_broken isequal(Symbolics.scalarize((A * A)[k, k]), A[k, 1] * A[1, k] + A[2, k] * A[k, 2])

    # basic tests:
    @test SymbolicUtils._iszero(
        expand(
            (Symbolics.scalarize(A^2) * Symbolics.scalarize(A))[1, 1] -
                Symbolics.scalarize(A^3)[1, 1]
        )
    )
    @testset "nested scalarize" begin
        @test isequal(unwrap_const.(substitute(Symbolics.scalarize(A2), repl_dict)), test_mat^2)
        @test isequal(unwrap_const.(substitute(Symbolics.scalarize(A3_), repl_dict)), test_mat^3)
        @test isequal(unwrap_const.(substitute(Symbolics.scalarize(A3), repl_dict)), test_mat^3)
        @test isequal(unwrap_const.(substitute(Symbolics.scalarize(A4_), repl_dict)), test_mat^4)
        @test isequal(unwrap_const.(substitute(Symbolics.scalarize(A4), repl_dict)), test_mat^4)
        @test isequal(unwrap_const.(substitute(Symbolics.scalarize(A5_), repl_dict)), test_mat^5)
        @test isequal(unwrap_const.(substitute(Symbolics.scalarize(A5), repl_dict)), test_mat^5)
        @test isequal(unwrap_const.(substitute(Symbolics.scalarize(A6), repl_dict)), test_mat^6)
        @test isequal(unwrap_const.(substitute(Symbolics.scalarize(A7), repl_dict)), test_mat^7)
    end
    @test isequal(Symbolics.scalarize(x'[1, 1]), x[1])

    ##653
    Symbolics.scalarize(inv(A)[1, 1])

    ##895
    @test inv(Num.(reshape([1], 1, 1))) == Num.(reshape([1], 1, 1))

    # #831
    @syms symT sym1(symT) sym2(symT)
    symvec = [sym1(symT), sym2(symT)]
    weights = rand(2)
    @test isequal(symvec'weights, dot(symvec, weights))
    @test isequal(weights'symvec, dot(weights, symvec))
    @syms sym3(symT)::Real sym4(symT)::Real
    symvec = [sym3(symT), sym4(symT)]
    @test isequal(symvec'weights, weights'symvec)

    # ModelingToolkit.jl#1736
    #
    @variables t F(t)[1:1]

    @test isequal(collect(F ./ t), [F[1] / t])
end

n = 2
A = randn(n, n)
foo(x) = A * x # a function to represent symbolically, note, if this function is defined inside the testset, it's not found by the function fun_eval = eval(fun_ex)
#we use T instead of x to test #1882
@register_array_symbolic foo(T::Vector{Real}) begin
    size = (n,)
    eltype = eltype(T)
    ndims = 1
end

#=
The following two testsets test jacobians for symbolic functions of symbolic arrays. Getting it to work currently requires the user to manually specify propagate_ndims and propagate_shape. Making use of `@register` or `@syms` to specify symbolic functions fail to propagate array shape
=#

@testset "Functions and Jacobians using @syms" begin
    @variables x[1:n]

    x0 = randn(n)
    @test foo(x0) == A * x0
    ex = foo(x)

    fun_oop, fun_iip = build_function(ex, x, expression = Val{false})
    @test fun_oop(x0) == A * x0 # UndefVarError: foo not defined

    # Generate an expression instead and eval it manually
    fun_ex_oop, fun_ex_iip = build_function(ex, x, expression = Val{true})
    fun_eval = eval(fun_ex_oop)
    @test fun_eval(x0) == foo(x0)
end


@testset "Functions and Jacobians using manual @wrapped" begin
    @variables x[1:n]

    x0 = randn(n)
    @test foo(x0) == A * x0
    ex = foo(x)

    @test shape(ex) == shape(x)

    fun_oop, fun_iip = build_function(ex, x, expression = Val{false})
    @test fun_oop(x0) == A * x0

    # Generate an expression instead and eval it manually
    fun_ex_oop, fun_ex_ip = build_function(ex, x, expression = Val{true})
    fun_eval = eval(fun_ex_oop)
    @test fun_eval(x0) == foo(x0)

    ## Jacobians
    @test_broken value.(jacobian(foo(x), x)) == A
    @test_broken value.(jacobian(ex, x)) == A

end

@testset "Rules" begin
    @variables X[1:10, 1:5] Y[1:5, 1:10] b[1:10]
    #r = @rule ((~A * ~B) * ~C) => (~A * (~B * ~C)) where (size(~A, 1) * size(~B, 2) >size(~B, 1)  * size(~C, 2))
    #@test isequal(r(unwrap((X * Y) * b)), unwrap(X * (Y * b)))
end

# @testset "2D Diffusion Composed With Stencil Interface" begin
#     n = rand(8:32)

#     @variables u[1:n, 1:n]
#     @makearray v[1:n, 1:n] begin
#         #interior
#         v[2:end-1, 2:end-1] => @arrayop (i, j) u[i-1, j] + u[i+1, j] + u[i, j-1] + u[i, j+1] - 4 * u[i, j]
#         #BCs
#         v[1, 1:end] => 0.0
#         v[n, 1:end] => 0.0
#         v[1:end, 1] => 0.0
#         v[1:end, n] => 0.0
#     end

#     #2D Diffusion composed
#     @makearray ucx[1:n, 1:n] begin
#         ucx[1:end, 1:end] => 0.0 # fill zeros
#         ucx[2:end-1, 2:end-1] => @arrayop (i, j) u[i-1, j] + u[i+1, j] - 2 * u[i, j] (j in 2:n-1)
#     end

#     @makearray ucy[1:n, 1:n] begin
#         ucy[1:end, 1:end] => 0.0 # fill zeros
#         ucy[2:end-1, 2:end-1] => @arrayop (i, j) u[i, j-1] + u[i, j+1] - 2 * u[i, j] (i in 2:n-1)
#     end

#     uc = ucx .+ ucy

#     global V, UC, UCX
#     V, UC, UCX = v, uc, (ucx, ucy)
#     @test isequal(collect(v), collect(uc))
# end

# @testset "ND Diffusion, Stencils with CartesianIndices" begin
#     n = rand(8:32)
#     N = 2

#     @variables t u(t)[fill(1:n, N)...]

#     Igrid = CartesianIndices((fill(1:n, N)...,))
#     Iinterior = CartesianIndices((fill(2:n-1, N)...,))

#     function unitindices(N::Int) #create unit CartesianIndex for each dimension
#         null = zeros(Int, N)
#         if N == 0
#             return CartesianIndex()
#         else
#             return map(1:N) do i
#                 unit_i = copy(null)
#                 unit_i[i] = 1
#                 CartesianIndex(Tuple(unit_i))
#             end
#         end
#     end
#     function Diffusion(N, n)
#         ē = unitindices(N) # for i.e N = 3 => ē = [CartesianIndex((1,0,0)),CartesianIndex((0,1,0)),CartesianIndex((0,0,1))]

#         Dss = map(1:N) do d
#             ranges = CartesianIndices((map(i->d == i ? (2:n-1) : (1:n), 1:N)...,))
#             @makearray x[1:n, 1:n] begin
#                 x[1:n, 1:n] => 0
#                 x[ranges] => @arrayop (i, j) u[CartesianIndex(i, j)-ē[d]] +
#                                                 u[CartesianIndex(i, j)+ē[d]] - 2 * u[i, j]
#             end
#         end

#         return reduce((D1, D2) -> D1 .+ D2, Dss)
#     end

#     D = Diffusion(N, n)

#     @makearray Dxxu[1:n, 1:n] begin
#         Dxxu[1:n, 1:n] => 0
#         Dxxu[2:end-1, 1:end] => @arrayop (i, j) u[i-1, j] + u[i+1, j] - 2 * u[i, j]
#     end

#     @makearray Dyyu[1:n, 1:n] begin
#         Dyyu[1:n, 1:n] => 0
#         Dyyu[1:end, 2:end-1] => @arrayop (i, j) u[i, j-1] + u[i, j+1] - 2 * u[i, j]
#     end

#     @test isequal(collect(D), collect(Dxxu .+ Dyyu))
# end

@testset "Brusselator stencil" begin
    n = 8
    @variables t u(t)[1:n, 1:n] v(t)[1:n, 1:n]

    brusselator_f(x, y, t) = (((x - 0.3)^2 + (y - 0.6)^2) <= 0.1^2) * (t >= 1.1) * 5.0

    x = y = range(0, stop = 1, length = n)
    dx = step(x)

    A = 3.4
    alpha = 10.0

    dtu = @arrayop (i, j) alpha * (
        u[limit2(i - 1, n), j] +
            u[limit2(i + 1, n), j] +
            u[i, limit2(j + 1, n)] +
            u[i, limit2(j - 1, n)] -
            4u[i, j]
    ) +
        1.0 + u[i, j]^2 * v[i, j] - (A + 1) *
        u[i, j] + brusselator_f(x[i], y[j], t) i in 1:n j in 1:n
    dtv = @arrayop (i, j) alpha * (
        v[limit2(i - 1, n), j] +
            v[limit2(i + 1, n), j] +
            v[i, limit2(j + 1, n)] +
            v[i, limit2(j - 1, n)] -
            4v[i, j]
    ) -
        u[i, j]^2 * v[i, j] + A * u[i, j] i in 1:n j in 1:n
    lapu = @arrayop (i, j) (
        u[limit2(i - 1, n), j] +
            u[limit2(i + 1, n), j] +
            u[i, limit2(j + 1, n)] +
            u[i, limit2(j - 1, n)] -
            4u[i, j]
    ) i in 1:n j in 1:n
    lapv = @arrayop (i, j) (
        v[limit2(i - 1, n), j] +
            v[limit2(i + 1, n), j] +
            v[i, limit2(j + 1, n)] +
            v[i, limit2(j - 1, n)] -
            4v[i, j]
    ) i in 1:n j in 1:n
    s = brusselator_f.(x, y', t)

    dtu = wrap(dtu)
    dtv = wrap(dtv)
    lapu = wrap(lapu)
    lapv = wrap(lapv)

    g, f = build_function(dtu, u, v, t, expression = Val{false}, nanmath = false)
    du = zeros(Num, 8, 8)
    f(du, u, v, t)
    @test isequal(collect(du), collect(dtu))

    @test isequal(collect(dtu), collect(1 .+ v .* u .^ 2 .- (A + 1) .* u .+ alpha .* lapu .+ s))
    @test isequal(collect(dtv), collect(A .* u .- u .^ 2 .* v .+ alpha .* lapv))
end

@testset "Unwrapped array equality" begin
    @variables x[1:3]
    ux = unwrap(x)
    @test isequal(x, x)
    @test isequal(x, ux)
    @test isequal(ux, x)
end

@testset "Array expression substitution" begin
    @variables x[1:3] p[1:3, 1:3]
    bar(x, p) = p * x
    @register_array_symbolic bar(x::AbstractVector, p::AbstractMatrix) begin
        size = size(x)
        eltype = promote_type(eltype(x), eltype(p))
        ndims = 1
    end

    @test isequal(substitute(bar(x, p), x => ones(3)), bar(ones(3), p))
    @test isequal(substitute(bar(x, p), Dict(x => ones(3), p => ones(3, 3)); fold = Val(true)), wrap(3ones(3)))
    @test isequal(substitute(bar(x, p), [x => ones(3), p => ones(3, 3)]; fold = Val(true)), wrap(3ones(3)))
end

@testset "Partial array substitution" begin
    @variables x[1:3] A[1:2, 1:2, 1:2]

    @test substitute(x[1], Dict(x => [1, 2, 3])) === Num(1)
    @test substitute(A[1, 2, 1], Dict(A => reshape(1:8, 2, 2, 2))) === Num(3)

    @test substitute(A[1, 2, 1], Dict(A[1, 2, 1] => 9)) === Num(9)
end

@testset "Hashes" begin
    @variables u[1:7]
    a, b, c = u[1:5], u[2:6], u[3:7]
    @test !isequal(a, b) && !isequal(b, c) && !isequal(a, c)
    @test hash(a) != hash(b) && hash(b) != hash(c) && hash(a) != hash(c)
end

@testset "Offset Indices" begin
    @variables k[0:3]

    @testset "i = $i" for i in 0:3
        sym = unwrap(k[i])
        @test operation(sym) === getindex
        args = arguments(sym)
        @test length(args) == 2
        @test args[1] === unwrap(k)
        @test unwrap_const(args[2]) === i
    end

    @test_throws BoundsError k[-1]
    @test_throws BoundsError k[4]
end

@testset "Arrayop sorted_arguments" begin
    @variables x[1:3] y[1:3]
    sym = unwrap(x + y)
    @test isequal(SymbolicUtils.sorted_arguments(sym), [unwrap(x), unwrap(y)])
    @test operation(sym) === +
end

@testset "Basic functions test" begin
    @variables a b c
    @variables x[1:3] y[1:3, 1:3]
    arrays = [
        x,
        y,
        unwrap(x),
        unwrap(y),
        collect(y),
        [a, b, c],
        diagm([a, b, c]) * x,
        diagm([a, b, c]) * [a, b, c],
        y * [a, b, c],
        diagm([a, b, c]) * y,
    ]

    xval = rand(3)
    yval = rand(3, 3)
    setup(ex) = quote
        let a = 1.0, b = 2.3, c = 4.5, x = $xval, y = $yval
            $(ex)
        end
    end

    @testset "$arr1 AND $arr2" for arr1 in arrays, arr2 in arrays
        val1 = eval(setup(toexpr(arr1)))
        val2 = eval(setup(toexpr(arr2)))
        if ndims(arr1) == ndims(arr2) == 1 && length(arr1) == length(arr2) == 3
            t1 = setup(toexpr(cross(arr1, arr2)))
            @test eval(t1) ≈ cross(val1, val2)
        end
        if size(arr1) == size(arr2)
            t1 = setup(toexpr(dot(arr1, arr2)))
            @test eval(t1) ≈ dot(val1, val2)

            t1 = setup(toexpr(arr1 .* arr2))
            @test eval(t1) ≈ val1 .* val2

            t1 = setup(toexpr(arr1 + arr2))
            @test eval(t1) ≈ val1 + val2
        end
        t1 = try
            setup(toexpr(arr1'arr2))
        catch
            nothing
        end
        if t1 !== nothing
            @test eval(t1) ≈ val1'val2
        end

        truth = try
            val1 / val2
        catch
            nothing
        end
        if truth !== nothing
            t1 = setup(toexpr(arr1 / arr2))
            @test eval(t1) ≈ truth
        end

        truth = try
            val1 \ val2
        catch
            nothing
        end
        t1 = try
            setup(toexpr(arr1 \ arr2))
        catch
            nothing
        end
        if truth !== nothing && t1 !== nothing
            @test eval(t1) ≈ truth
        end
    end
end

@testset "Scalarization of `Arr` retains type" begin
    @variables x[1:2, 1:2]
    scal = Symbolics.scalarize(x)
    @test scal isa Matrix{Num}
    @test isequal(scal, Num[x[1, 1] x[1, 2]; x[2, 1] x[2, 2]])
end

@testset "Issue#1751: `exp(::Arr)` works" begin
    @variables x[1:3, 1:3]
    @test isequal(exp(x), wrap(exp(unwrap(x))))
    @test isequal(exp(collect(x)), exp(SConst(collect(unwrap(x)))))
end

@testset "eigmax/eigmin build symbolic terms" begin
    @variables x[1:3, 1:3]
    @test operation(unwrap(eigmax(x))) === eigmax
    @test operation(unwrap(eigmin(x))) === eigmin
    # numeric behavior is untouched
    @test eigmax([2.0 0 0; 0 3 0; 0 0 5]) == 5.0
    @test eigmin([2.0 0 0; 0 3 0; 0 0 5]) == 2.0
end

@testset "opnorm builds a symbolic term" begin
    @variables x[1:3, 1:3]
    A = [3.0 1 0; 0 2 1; 1 0 4]
    for X in (x, collect(x))
        o = unwrap(opnorm(X))
        @test operation(o) === opnorm
        @test symtype(o) <: Real
        @test value(substitute(o, Dict(x => A); fold = Val(true))) ≈ opnorm(A)
    end
    @test opnorm(A) ≈ maximum(LinearAlgebra.svdvals(A))
end

@testset "normalize with a norm order builds a symbolic term" begin
    @variables x[1:3] s
    a = [3.0, -4.0, 12.0]
    for X in (x, collect(x), ifelse.(s > 0, x, 2x)), p in (1, 2, Inf)
        n = unwrap(normalize(X, p))
        @test operation(n) === normalize
        @test size(n) == (3,)
        vals = Dict(x => a, s => 1.0)
        @test collect(value.(substitute(n, vals; fold = Val(true)))) ≈ normalize(a, p)
    end
    @test operation(unwrap(normalize(x, s))) === normalize
    @test normalize(a, 1) ≈ a ./ 19
end

@testset "`transpose(::Arr) * Arr`" begin
    @variables x[1:3]
    t = transpose(x)
    @test t isa Symbolics.Arr{Num, 2}
    @test isequal(unwrap(t), transpose(unwrap(x)))

    @test_nowarn t * x
end

@testset "Arr multiplication intersections" begin
    @variables x[1:2] A[1:2, 1:2]
    values = [1.0, 2.0]
    static_matrix = SArray{Tuple{2, 2}, Float64, 2, 4}((1.0, 0.0, 0.0, 1.0))

    @test Diagonal(values) * x isa SymbolicUtils.BasicSymbolic
    @test transpose(values) * x isa SymbolicUtils.BasicSymbolic
    @test adjoint(values) * x isa SymbolicUtils.BasicSymbolic
    @test static_matrix * x isa SymbolicUtils.BasicSymbolic
    @test x * transpose(values) isa SymbolicUtils.BasicSymbolic
    @test 2 * A * x isa SymbolicUtils.BasicSymbolic
    @test A * x * 2 isa SymbolicUtils.BasicSymbolic
end

@testset "Arr mapreduce intersections" begin
    @variables x[1:2] y[1:2]
    values = view([1.0, 2.0], :)

    @test isequal(scalarize(mapreduce(+, +, x)), x[1] + x[2])
    @test isequal(scalarize(mapreduce(+, +, x, y)), x[1] + x[2] + y[1] + y[2])
    @test isequal(scalarize(mapreduce(+, +, [1.0, 2.0], x)), 3.0 + x[1] + x[2])
    @test mapreduce(+, +, x, values) isa Num
end

@testset "Arr map intersections" begin
    @variables x[1:2] y[1:2]
    static_values = SArray{Tuple{2}}((1.0, 2.0))
    values = view([1.0, 2.0], :)

    @test isequal(scalarize(map(+, x)), scalarize(x))
    @test isequal(scalarize(map(+, x, y)), scalarize(x + y))
    @test isequal(scalarize(map(+, static_values, x)), scalarize(static_values + x))
    @test map(+, x, values) isa Arr
    @test map(+, unwrap(x), y) isa Arr
    @test map(+, x, unwrap(y)) isa Arr
end

@testset "Structured matrix Arr division intersections" begin
    @variables x[1:2] X[1:2, 1:2]
    bidiagonal = LinearAlgebra.Bidiagonal([1.0, 2.0], [3.0], :U)
    sparse_matrix = sparse([1.0 0.0; 0.0 2.0])
    structured = (
        bidiagonal,
        adjoint(bidiagonal),
        LinearAlgebra.Diagonal([1.0, 2.0]),
        LinearAlgebra.Diagonal(SArray{Tuple{2}}((1.0, 2.0))),
        LinearAlgebra.SymTridiagonal([1.0, 2.0], [3.0]),
        LinearAlgebra.Symmetric([1.0 2.0; 2.0 3.0]),
        LinearAlgebra.Hermitian([1.0 2.0; 2.0 3.0]),
        LinearAlgebra.UpperTriangular([1.0 2.0; 0.0 3.0]),
        LinearAlgebra.UnitLowerTriangular([1.0 0.0; 2.0 1.0]),
        sparse_matrix,
        transpose(sparse_matrix),
    )

    for matrix in structured, rhs in (x, X)
        @test matrix \ rhs isa Arr
    end
    for matrix in (X, Num[1 0; 0 1]), rhs in (x, X)
        @test matrix \ rhs isa Arr
    end

    num_bidiagonal = LinearAlgebra.Bidiagonal(Num[1, 2], Num[3], :U)
    right_divisors = (
        num_bidiagonal,
        adjoint(num_bidiagonal),
        transpose(num_bidiagonal),
        LinearAlgebra.Diagonal(Num[1, 2]),
        LinearAlgebra.UpperTriangular(Num[1 2; 0 3]),
        LinearAlgebra.UnitLowerTriangular(Num[1 0; 2 1]),
    )
    for divisor in right_divisors
        @test_throws ArgumentError x / divisor
        @test X / divisor isa Arr
    end
    @test adjoint(Num[1, 2]) / X isa Arr
    @test transpose(Num[1, 2]) / X isa Arr
end

@testset "`getindex(::Arr, ::Num)`" begin
    @variables t x(t)[1:3] i(t)::Int
    @test_nowarn x[i]

    @variables X[1:2, 1:2, 1:2]
    @test X[i, 1, i] isa SymbolicUtils.BasicSymbolic
end

@testset "Arr survives Base generic fallbacks" begin
    @variables x A[1:2, 1:2] b[1:2]
    M = [1.0 2.0; 3.0 4.0]
    @test copy(A) isa Symbolics.Arr{Num, 2}
    @test isequal(copy(A), A)
    @test A / M isa Symbolics.Arr{Num, 2}
    @test M / A isa Symbolics.Arr{Num, 2}
    @test A^x isa Symbolics.Arr
    @test b * adjoint(reshape([1.0, 2.0], 2, 1)) isa SymbolicUtils.BasicSymbolic
    @test b * transpose(reshape([1.0, 2.0], 2, 1)) isa SymbolicUtils.BasicSymbolic
    @test_throws ErrorException ifelse(x > 0, b, A)
    @test_throws ErrorException ifelse(x > 0, A, b)
end

@testset "Bridged mixed symbolic/numeric terms evaluate" begin
    @variables x A[1:2, 1:2] b[1:2]
    M = [1.0 2.0; 3.0 4.0]
    Dg = LinearAlgebra.Diagonal([1.0, 2.0])
    oop(expr, args...) = build_function(expr, args...; expression = Val{false})[1]
    @test oop(Dg / x, x)(2.0) == LinearAlgebra.Diagonal([0.5, 1.0])
    @test oop(Dg \ b, b)([2.0, 4.0]) == [2.0, 2.0]
    @test oop(2 * A * [1.0, 2.0], A)([1.0 0.0; 0.0 1.0]) == [2.0, 4.0]
    @test oop(A / M, A)([1.0 0.0; 0.0 1.0]) ≈ inv(M)
    @test build_function(x in 1:3, x; expression = Val{false})(5) === false
    @test build_function(x in 1:3, x; expression = Val{false})(2) === true
end

@testset "Issue#1975: `dims` reductions do not mutate their argument's shape" begin
    @variables A[1:5, 1:4] W[1:3, 1:4, 1:5]
    reductions = [
        "sum(A, dims = 1)" => (A, x -> sum(x, dims = 1), (1, 4)),
        "sum(A, dims = 2)" => (A, x -> sum(x, dims = 2), (5, 1)),
        "sum(sin, A, dims = 1)" => (A, x -> sum(sin, x, dims = 1), (1, 4)),
        "prod(A, dims = 2)" => (A, x -> prod(x, dims = 2), (5, 1)),
        "maximum(A, dims = 1)" => (A, x -> maximum(x, dims = 1), (1, 4)),
        "minimum(A, dims = 2)" => (A, x -> minimum(x, dims = 2), (5, 1)),
        "mapreduce(sin, +, A, dims = 2)" => (A, x -> mapreduce(sin, +, x, dims = 2), (5, 1)),
        "sum(W, dims = 3)" => (W, x -> sum(x, dims = 3), (3, 4, 1)),
    ]
    @testset "$name" for (name, (x, f, sz)) in reductions
        before = copy(shape(unwrap(x)))
        @test size(f(x)) == sz
        @test shape(unwrap(x)) == before
    end

    @variables C[1:5, 1:4] D[1:5, 1:4]
    sum(C, dims = 1)
    sum(C, dims = 2)
    @test size(C[1:5, 1:4]) == (5, 4)
    @test_nowarn C ~ D
end

@testset "Complex and mixed Arr linear algebra" begin
    @variables a b c x[1:2] X[1:2, 1:2]
    @variables za::Complex zb::Complex zc::Complex zd::Complex z[1:2]::Complex Z[1:2, 1:2]::Complex

    @test z isa Symbolics.Arr{CNum, 1}
    @test Z isa Symbolics.Arr{CNum, 2}

    # Vector/matrix \ and / for Arr{CNum} and mixed Arr{Num}/Arr{CNum}
    @test @inferred(z \ z) isa CNum
    @test @inferred(x \ z) isa CNum
    @test @inferred(z \ x) isa CNum
    @test @inferred(z \ Z) isa Symbolics.Arr{CNum, 2}
    @test @inferred(x \ Z) isa Symbolics.Arr{CNum, 2}
    @test @inferred(z \ X) isa Symbolics.Arr{CNum, 2}
    @test @inferred(Z \ z) isa Symbolics.Arr{CNum, 1}
    @test @inferred(X \ z) isa Symbolics.Arr{CNum, 1}
    @test @inferred(Z \ x) isa Symbolics.Arr{CNum, 1}
    @test @inferred(Z \ Z) isa Symbolics.Arr{CNum, 2}
    @test @inferred(X \ Z) isa Symbolics.Arr{CNum, 2}
    @test @inferred(Z \ X) isa Symbolics.Arr{CNum, 2}

    @test @inferred(z / z) isa Symbolics.Arr{CNum, 2}
    @test @inferred(x / z) isa Symbolics.Arr{CNum, 2}
    @test @inferred(z / x) isa Symbolics.Arr{CNum, 2}
    @test @inferred(Z / Z) isa Symbolics.Arr{CNum, 2}
    @test @inferred(X / Z) isa Symbolics.Arr{CNum, 2}
    @test @inferred(Z / X) isa Symbolics.Arr{CNum, 2}

    @test @inferred(za / z) isa Symbolics.Arr{CNum, 2}
    @test @inferred(a / z) isa Symbolics.Arr{CNum, 2}
    @test @inferred(za / x) isa Symbolics.Arr{CNum, 2}
    @test @inferred(a / x) isa Symbolics.Arr{Num, 2}

    # Structured matrix right and left division with CNum and mixed real/complex
    c_diag = LinearAlgebra.Diagonal(CNum[za, zc])
    r_diag = LinearAlgebra.Diagonal(Num[a, c])
    c_upper = LinearAlgebra.UpperTriangular(CNum[za zb; 0 zc])
    c_lower = LinearAlgebra.LowerTriangular(CNum[za 0; zb zc])
    c_unit_lower = LinearAlgebra.UnitLowerTriangular(CNum[za 0; zb zc])
    c_unit_upper = LinearAlgebra.UnitUpperTriangular(CNum[za zb; 0 zc])
    c_bidiag = LinearAlgebra.Bidiagonal(CNum[za, zc], CNum[zb], :U)
    c_divisors = (
        c_diag,
        c_upper,
        c_lower,
        c_unit_lower,
        c_unit_upper,
        c_bidiag,
        adjoint(c_bidiag),
        transpose(c_bidiag),
    )
    for divisor in c_divisors
        @test @inferred(Z / divisor) isa Symbolics.Arr{CNum, 2}
        @test @inferred(X / divisor) isa Symbolics.Arr{CNum, 2}
    end
    @test @inferred(Z / r_diag) isa Symbolics.Arr{CNum, 2}
    for divisor in (c_diag, c_upper, c_lower, c_unit_lower, c_unit_upper)
        @test_throws ArgumentError z / divisor
    end
    if isdefined(LinearAlgebra, :UpperHessenberg)
        c_hess = LinearAlgebra.UpperHessenberg(CNum[za zb; zc zd])
        for divisor in (c_hess, adjoint(c_hess), transpose(c_hess))
            @test @inferred(Z / divisor) isa Symbolics.Arr{CNum, 2}
            @test @inferred(X / divisor) isa Symbolics.Arr{CNum, 2}
        end
    end

    @test @inferred(adjoint(CNum[za, zb]) / Z) isa Symbolics.Arr{CNum, 2}
    @test @inferred(transpose(CNum[za, zb]) / Z) isa Symbolics.Arr{CNum, 2}
    @test @inferred(adjoint(Num[a, b]) / Z) isa Symbolics.Arr{CNum, 2}
    @test @inferred(transpose(CNum[za, zb]) / X) isa Symbolics.Arr{CNum, 2}

    for matrix in (c_diag, c_upper, c_lower, c_unit_lower, c_bidiag, adjoint(c_bidiag))
        @test matrix \ z isa Symbolics.Arr{CNum, 1}
        @test matrix \ Z isa Symbolics.Arr{CNum, 2}
    end
    @test LinearAlgebra.Diagonal(SArray{Tuple{2}}((za, zc))) \ z isa Symbolics.Arr{CNum, 1}

    # Adjoint, transpose, exp, inv, det, dot on Arr{CNum}
    @test @inferred(transpose(z)) isa Symbolics.Arr{CNum, 2}
    @test @inferred(transpose(Z)) isa Symbolics.Arr{CNum, 2}
    @test @inferred(adjoint(z)) isa Symbolics.Arr{CNum, 2}
    @test @inferred(adjoint(Z)) isa Symbolics.Arr{CNum, 2}
    @test isequal(scalarize(transpose(z)), CNum[z[1] z[2]])
    @test isequal(scalarize(adjoint(z)), CNum[conj(z[1]) conj(z[2])])
    @test isequal(scalarize(transpose(Z)), CNum[Z[1, 1] Z[2, 1]; Z[1, 2] Z[2, 2]])
    @test isequal(scalarize(adjoint(Z)), CNum[conj(Z[1, 1]) conj(Z[2, 1]); conj(Z[1, 2]) conj(Z[2, 2])])

    @test @inferred(exp(Z)) isa Symbolics.Arr{CNum, 2}
    @test @inferred(exp(CNum[za zb; zc zd])) isa Symbolics.Arr{CNum, 2}
    @test @inferred(inv(Z)) isa Symbolics.Arr{CNum, 2}
    @test @inferred(LinearAlgebra.det(Z)) isa CNum
    @test @inferred(dot(z, z)) isa CNum
    @test @inferred(dot(x, z)) isa CNum

    # Numerical evaluation against LinearAlgebra references
    Xv = [1.0 2.0; 3.0 5.0]
    xv = [2.0, -1.0]
    av, cv = 2.5, 4.0
    Zv = [1.0 + 1.0im 2.0 - 1.0im; 3.0 + 0.5im 4.0 - 2.0im]
    zv = [1.0 + 2.0im, 3.0 - 1.0im]
    zav, zbv, zcv = 2.0 + 1.0im, 0.5 - 1.5im, 3.0 - 1.0im
    oop(expr, args...) = build_function(expr, args...; expression = Val{false})[1]

    @test oop(Z / c_diag, Z, za, zc)(Zv, zav, zcv) ≈ Zv / LinearAlgebra.Diagonal([zav, zcv])
    @test oop(Z / r_diag, Z, a, c)(Zv, av, cv) ≈ Zv / LinearAlgebra.Diagonal([av, cv])
    @test oop(Z / c_lower, Z, za, zb, zc)(Zv, zav, zbv, zcv) ≈
        Zv / LinearAlgebra.LowerTriangular([zav 0.0im; zbv zcv])
    @test oop(X / c_lower, X, za, zb, zc)(Xv, zav, zbv, zcv) ≈
        Xv / LinearAlgebra.LowerTriangular([zav 0.0im; zbv zcv])
    @test oop(Z / c_unit_lower, Z, za, zb, zc)(Zv, zav, zbv, zcv) ≈
        Zv / LinearAlgebra.UnitLowerTriangular([zav 0.0im; zbv zcv])
    @test oop(Z / adjoint(c_bidiag), Z, za, zb, zc)(Zv, zav, zbv, zcv) ≈
        Zv / adjoint(LinearAlgebra.Bidiagonal([zav, zcv], [zbv], :U))
    @test oop(c_lower \ z, z, za, zb, zc)(zv, zav, zbv, zcv) ≈
        LinearAlgebra.LowerTriangular([zav 0.0im; zbv zcv]) \ zv
    @test oop(adjoint(CNum[za, zb]) / Z, Z, za, zb)(Zv, zav, zbv) ≈ adjoint([zav, zbv]) / Zv
    @test oop(transpose(CNum[za, zb]) / Z, Z, za, zb)(Zv, zav, zbv) ≈ transpose([zav, zbv]) / Zv
    @test build_function(z \ z, z; expression = Val{false})(zv) ≈ zv \ zv
    @test build_function(x \ z, x, z; expression = Val{false})(xv, zv) ≈ xv \ zv

    # 2-arg normalize on Vector{CNum}, Vector{Num}, and Arr{CNum, 1} (numeric and symbolic p)
    @variables p
    for pv in (1, 2)
        n_vec = normalize([za, zb], pv)
        @test n_vec isa Symbolics.Arr{CNum, 1}
        @test operation(unwrap(n_vec)) === normalize
        @test oop(n_vec, za, zb)(zav, zbv) ≈ normalize([zav, zbv], pv)
        n_arr = normalize(z, pv)
        @test n_arr isa Symbolics.Arr{CNum, 1}
        @test oop(n_arr, z)(zv) ≈ normalize(zv, pv)
    end
    n_r_sym = normalize([a, b], p)
    n_c_sym = normalize([za, zb], p)
    @test n_r_sym isa Symbolics.Arr{Num, 1}
    @test n_c_sym isa Symbolics.Arr{CNum, 1}
    @test operation(unwrap(n_r_sym)) === normalize
    @test operation(unwrap(n_c_sym)) === normalize
    @test all(arg -> arg isa SymbolicUtils.BasicSymbolic, SymbolicUtils.arguments(unwrap(n_r_sym)))
    @test all(arg -> arg isa SymbolicUtils.BasicSymbolic, SymbolicUtils.arguments(unwrap(n_c_sym)))
    @test oop(n_r_sym, a, b, p)(av, cv, 1) ≈ normalize([av, cv], 1)
    @test oop(n_c_sym, za, zb, p)(zav, zbv, 1) ≈ normalize([zav, zbv], 1)

    # 3-arg scalar * Arr{T, 2} * Arr{S, 1} on CNum and mixed real/complex Arr
    @test oop(2 * Z * z, Z, z)(Zv, zv) ≈ 2 * Zv * zv
    @test oop((1 + im) * Z * z, Z, z)(Zv, zv) ≈ (1 + im) * Zv * zv
    @test oop(2 * X * z, X, z)(Xv, zv) ≈ 2 * Xv * zv
    @test oop(2 * Z * x, Z, x)(Zv, xv) ≈ 2 * Zv * xv

    # Mixed dot(Arr, Vector) and dot(Vector, Arr)
    @test @inferred(dot(z, [za, zb])) isa CNum
    @test @inferred(dot([za, zb], z)) isa CNum
    @test @inferred(dot(z, [a, b])) isa CNum
    @test @inferred(dot([a, b], z)) isa CNum
    @test @inferred(dot(x, [za, zb])) isa CNum
    @test @inferred(dot([za, zb], x)) isa CNum
    @test @inferred(dot(x, [a, b])) isa Num
    @test @inferred(dot([a, b], x)) isa Num
    @test @inferred(dot(z, [1.0, 2.0])) isa CNum
    @test @inferred(dot([1.0, 2.0], z)) isa CNum
    @test @inferred(dot(x, [1.0 + im, 2.0])) isa CNum
    @test @inferred(dot([1.0 + im, 2.0], x)) isa CNum
    @test operation(unwrap(dot(z, [za, zb]))) === dot
    @test operation(unwrap(dot([za, zb], z))) === dot
    @test build_function(dot(z, [za, zb]), z, za, zb; expression = Val{false})(zv, zav, zbv) ≈
        dot(zv, [zav, zbv])
    @test build_function(dot([za, zb], z), z, za, zb; expression = Val{false})(zv, zav, zbv) ≈
        dot([zav, zbv], zv)

    # norm on symbolic matrices and with symbolic p
    for (expr, args, vals, ref) in (
            (LinearAlgebra.norm([a, b], p), (a, b, p), (av, cv, 1), LinearAlgebra.norm([av, cv], 1)),
            (LinearAlgebra.norm([za, zb], p), (za, zb, p), (zav, zbv, 1), LinearAlgebra.norm([zav, zbv], 1)),
            (LinearAlgebra.norm(Num[a b; c a]), (a, b, c), (av, 1.5, cv), LinearAlgebra.norm([av 1.5; cv av])),
            (LinearAlgebra.norm(Num[a b; c a], p), (a, b, c, p), (av, 1.5, cv, 1), LinearAlgebra.norm([av 1.5; cv av], 1)),
            (LinearAlgebra.norm(CNum[za zb; zc zd]), (za, zb, zc, zd), (zav, zbv, zcv, 1.0 - 2.0im), LinearAlgebra.norm([zav zbv; zcv 1.0 - 2.0im])),
            (LinearAlgebra.norm(CNum[za zb; zc zd], p), (za, zb, zc, zd, p), (zav, zbv, zcv, 1.0 - 2.0im, 1), LinearAlgebra.norm([zav zbv; zcv 1.0 - 2.0im], 1)),
        )
        @test expr isa Num
        u = unwrap(expr)
        @test operation(u) === LinearAlgebra.norm
        @test all(arg -> arg isa SymbolicUtils.BasicSymbolic, SymbolicUtils.arguments(u))
        @test build_function(expr, args...; expression = Val{false})(vals...) ≈ ref
    end
end
