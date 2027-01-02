using Symbolics, SparseArrays, LinearAlgebra, Test
using ReferenceTests
using RuntimeGeneratedFunctions: RuntimeGeneratedFunction
using Symbolics: value
using SymbolicUtils.Code: DestructuredArgs, Func, NameState, Let, LiteralExpr, cse
@variables a b c1 c2 c3 d e g
oop, iip = Symbolics.build_function([sqrt(a), sin(b)], [a, b], nanmath = true)
oop = eval(oop)
@test all(isnan, @invokelatest oop([-1, Inf]))
out = [0, 0.0]
iip = eval(iip)
@invokelatest iip(out, [-1, Inf])
@test all(isnan, out)

# Multiple argument matrix
h = [
    a + b + c1 + c2,
    c3 + d + e + g,
    0,
] # uses the same number of arguments as our application
h_julia(a, b, c, d, e, g) = [
    a[1] + b[1] + c[1] + c[2],
    c[3] + d[1] + e[1] + g[1],
    0,
]
function h_julia!(out, a, b, c, d, e, g)
    return out .= [a[1] + b[1] + c[1] + c[2], c[3] + d[1] + e[1] + g[1], 0]
end

h_str = Symbolics.build_function(h, [a], [b], [c1, c2, c3], [d], [e], [g])
h_str2 = Symbolics.build_function(h, [a], [b], [c1, c2, c3], [d], [e], [g])
@test h_str[1] == h_str2[1]
@test h_str[2] == h_str2[2]

h_oop = eval(h_str[1])
h_str_par = Symbolics.build_function(h, [a], [b], [c1, c2, c3], [d], [e], [g], parallel = Symbolics.MultithreadedForm())
h_str_3 = Symbolics.build_function(h, [a], [b], [c1, c2, c3], [d], [e], [g], iip_config = (false, true))
h_str_4 = Symbolics.build_function(h, [a], [b], [c1, c2, c3], [d], [e], [g], iip_config = (true, false))

@test contains(repr(h_str_par[1]), "schedule")
@test contains(repr(h_str_par[2]), "schedule")
h_oop_par = eval(h_str_par[1])
h_par_rgf = Symbolics.build_function(h, [a], [b], [c1, c2, c3], [d], [e], [g], parallel = Symbolics.MultithreadedForm(), expression = false)
h_ip! = eval(h_str[2])
h_ip_skip! = eval(Symbolics.build_function(h, [a], [b], [c1, c2, c3], [d], [e], [g], skipzeros = true, fillzeros = false)[2])
h_ip_skip_par! = eval(Symbolics.build_function(h, [a], [b], [c1, c2, c3], [d], [e], [g], skipzeros = true, parallel = Symbolics.MultithreadedForm(), fillzeros = false)[2])
h3_oop = let f = eval(h_str_3[1])
    (args...) -> @invokelatest f(args...)
end
h3_ip = let f = eval(h_str_3[2])
    (args...) -> @invokelatest f(args...)
end
h4_oop = let f = eval(h_str_4[1])
    (args...) -> @invokelatest f(args...)
end
h4_ip = let f = eval(h_str_4[2])
    (args...) -> @invokelatest f(args...)
end
inputs = ([1], [2], [3, 4, 5], [6], [7], [8])

@test h_oop(inputs...) == h_julia(inputs...)
@test h_oop_par(inputs...) == h_julia(inputs...)
@test h_par_rgf[1](inputs...) == h_julia(inputs...)
out_1 = similar(h, Int)
out_2 = similar(out_1)
h_ip!(out_1, inputs...)
h_julia!(out_2, inputs...)
@test_throws ArgumentError h3_oop(inputs...)
@test out_1 == out_2
h3_ip(out_1, inputs...)
@test out_1 == out_2
@test_throws ArgumentError h4_ip(out_1, inputs...)
@test h4_oop(inputs...) == h_julia(inputs...)
out_1 = similar(h, Int)
h_par_rgf[2](out_1, inputs...)
@test out_1 == out_2
fill!(out_1, 10)
h_ip_skip!(out_1, inputs...)
@test out_1[3] == 10
out_1[3] = 0
@test out_1 == out_2

fill!(out_1, 10)
h_ip_skip_par!(out_1, inputs...)
@test out_1[3] == 10
out_1[3] = 0
@test out_1 == out_2

# Multiple input matrix, some unused arguments
h_skip = [a + b + c1; c2 + c3 + g] # skip d, e
h_julia_skip(a, b, c, d, e, g) = [a[1] + b[1] + c[1]; c[2] + c[3] + g[1]]
function h_julia_skip!(out, a, b, c, d, e, g)
    return out .= [a[1] + b[1] + c[1]; c[2] + c[3] + g[1]]
end

h_str_skip = Symbolics.build_function(h_skip, [a], [b], [c1, c2, c3], [], [], [g], checkbounds = true)
h_str_skip_cse = Symbolics.build_function(h_skip, [a], [b], [c1, c2, c3], [], [], [g], checkbounds = true, cse = true)
h_oop_skip = let f = eval(h_str_skip[1])
    (args...) -> @invokelatest f(args...)
end
h_ip!_skip = let f = eval(h_str_skip[2])
    (args...) -> @invokelatest f(args...)
end
h_oop_skip_cse = let f = eval(h_str_skip_cse[1])
    (args...) -> @invokelatest f(args...)
end
h_ip!_skip_cse = let f = eval(h_str_skip_cse[2])
    (args...) -> @invokelatest f(args...)
end
inputs_skip = ([1], [2], [3, 4, 5], [], [], [8])

@test h_oop_skip(inputs_skip...) == h_julia_skip(inputs_skip...) == h_oop_skip_cse(inputs_skip...)
out_1_skip = Array{Int64}(undef, 2)
out_2_skip = similar(out_1_skip)
h_ip!_skip(out_1_skip, inputs_skip...)
h_julia_skip!(out_2_skip, inputs_skip...)
@test out_1_skip == out_2_skip

# Same as above, except test ability to call with non-matrix arguments (i.e., for `nt`)
inputs_skip_2 = ([1], [2], [3, 4, 5], [], (a = 1, b = 2), [8])
@test h_oop_skip(inputs_skip_2...) == h_julia_skip(inputs_skip_2...)
out_1_skip_2 = Array{Int64}(undef, 2)
out_2_skip_2 = similar(out_1_skip_2)
h_ip!_skip(out_1_skip_2, inputs_skip_2...)
h_julia_skip!(out_2_skip_2, inputs_skip_2...)
@test out_1_skip_2 == out_2_skip_2

# Multiple input scalar
h_scalar = a + b + c1 + c2 + c3 + d + e + g
h_julia_scalar(a, b, c, d, e, g) = a[1] + b[1] + c[1] + c[2] + c[3] + d[1] + e[1] + g[1]
h_str_scalar = Symbolics.build_function(h_scalar, [a], [b], [c1, c2, c3], [d], [e], [g])
h_str_scalar2 = Symbolics.build_function(h_scalar, [a], [b], [c1, c2, c3], [d], [e], [g])
h_str_scalar_cse = Symbolics.build_function(h_scalar, [a], [b], [c1, c2, c3], [d], [e], [g], cse = true)
@test h_str_scalar == h_str_scalar2

h_oop_scalar = let f = eval(h_str_scalar)
    (args...) -> f(args...)
end
h_oop_scalar_cse = let f = eval(h_str_scalar_cse)
    (args...) -> f(args...)
end
@test h_oop_scalar(inputs...) == h_julia_scalar(inputs...) == h_oop_scalar_cse(inputs...)

@variables z[1:100]
@variables t x(t) y(t) k
f = let _f = eval(build_function((x + y) / k, [x, y, k]))
    (args...) -> @invokelatest _f(args...)
end
@test f([1, 1, 2]) == 1

f = let _f = eval(build_function([(x + y) / k], [x, y, k])[1])
    (args...) -> @invokelatest _f(args...)
end
@test f([1, 1, 2]) == [1]

f = let _f = eval(build_function([(x + y) / k], [x, y, k])[2])
    (args...) -> @invokelatest _f(args...)
end
z = [0.0]
f(z, [1, 1, 2])
@test z == [1]

f = let _f = eval(build_function(sparse([1], [1], [(x + y) / k], 10, 10), [x, y, k])[1])
    (args...) -> @invokelatest _f(args...)
end

@test size(f([1.0, 1.0, 2])) == (10, 10)
@test f([1.0, 1.0, 2])[1, 1] == 1.0
@test sum(f([1.0, 1.0, 2])) == 1.0

# Reshaped SparseMatrix optimization
let
    @variables a b c

    x = reshape(sparse([0 a 0; 0 b c]), 3, 2)
    f1, f2 = build_function(x, [a, b, c], expression = Val{false})
    y = f1([1, 2, 3])
    @test y isa Base.ReshapedArray
    @test y.parent isa SparseMatrixCSC
    @test y.parent.rowval == x.parent.rowval
    @test y == [0 2; 0 0; 1 3]

    f1, f2 = build_function(@views(x[2:3, 1:2]), [a, b, c], expression = Val{false})
    y = f1([1, 2, 3])
    @test y isa SparseMatrixCSC
    @test y == [0 0; 1 3]
end

let # ModelingToolkit.jl#800
    @variables x
    y = sparse(1:3, 1:3, x)

    f1, f2 = build_function(y, x)
    sf1, sf2 = string(f1), string(f2)
    @test !contains(sf1, "CartesianIndex")
    @test !contains(sf2, "CartesianIndex")
    @test contains(sf2, ".nzval")
end

let # Symbolics.jl#123
    ns = 6
    @variables x[1:ns]
    @variables u
    @variables M[1:36]
    @variables qd[1:6]
    output_eq = u * (qd[1] * (M[1] * qd[1] + M[7] * qd[2]))

    @test_reference "target_functions/issue123.c" build_function(output_eq, x, target = Symbolics.CTarget())
end

using Symbolics: value
using SymbolicUtils.Code: Func, toexpr
@variables t x(t)
D = Differential(t)
expr = toexpr(Func([value(D(x))], [], value(D(x))))
@test expr.args[2].args[end] == expr.args[1].args[1] # check function body and function arg
@test expr.args[2].args[end] == :(var"Differential(t, 1)(x(t))")

## Oop Arr case:
#

a = [0.125, 0.5, 0.75, 0.25]
@variables x[1:4]
f = eval(build_function(sin.(cos.(x)), cos.(x))[1])
@test @invokelatest(f(a)) == sin.(a)

# more skipzeros
@variables x, y
f = [0, x]
f_expr = build_function(f, [x, y]; skipzeros = true, expression = Val{false})

out = Vector{Float64}(undef, 2)
u = [5.0, 3.1]
@test f_expr[1](u) == [0, 5]
old = out[1]
f_expr[2](out, u)
@test out[1] === old
@test out[2] === u[1]


let # issue#136
    N = 8
    @variables x y
    A = sparse(
        Tridiagonal(
            [x^i for i in 1:(N - 1)],
            [x^i * y^(8 - i) for i in 1:N],
            [y^i for i in 1:(N - 1)]
        )
    )

    val = Dict(x => 1, y => 2)
    B = map(A) do e
        Num(substitute(e, val))::Num
    end

    C = copy(B) - 100 * I
    C_2 = copy(C)

    f = build_function(A, [x, y], parallel = Symbolics.MultithreadedForm())[2]
    g = eval(f)
    f_cse = build_function(A, [x, y], parallel = Symbolics.MultithreadedForm(), cse = true)[2]
    g_cse = eval(f_cse)

    @invokelatest g(C, [1, 2])
    @test contains(repr(f), "schedule")
    @test isequal(C, B)
    @invokelatest g_cse(C_2, [1, 2])
    @test isequal(C_2, B)
end


let #issue#587
    using Symbolics, SparseArrays

    N = 100 # try with N = 5 and N = 100
    _S = spdiagm(N, N, (k => fill(k / 10, N - k) for k in 1:10)...)
    _Q = Matrix(spdiagm(N, N, (-k => fill(k / 10, N - k) for k in 1:10)...))

    F(z) = [
        collect(_S * z)
        collect(_Q * z .^ 2)
    ]

    Symbolics.@variables z[1:N]

    sj = Symbolics.sparsejacobian(F(z), z)

    f_expr = build_function(sj, z)
    myf = eval(first(f_expr))
    J = @invokelatest myf(collect(range(0.1, 0.9; length = N)))

    @test typeof(J) <: SparseMatrixCSC
    @test nnz(J) == nnz(sj)
end

let # Symbolics.jl#2006
    @variables a b
    # empty sparse output: every entry is structurally zero
    H_empty = Symbolics.sparsehessian(a + b, [a, b])
    @test isempty(H_empty.nzval)
    f_empty = eval(build_function(H_empty, [a, b])[1])
    out_empty = @invokelatest f_empty([1.0, 2.0])
    # must support arithmetic against a numeric matrix
    @test out_empty ≈ zeros(2, 2)
    # eltype must be concrete, not `Any`
    @test eltype(out_empty) <: Number
    # same concrete eltype as the non-empty sparse output for the same inputs
    H_const = Symbolics.sparsehessian(a^2 + b, [a, b])
    f_const = eval(build_function(H_const, [a, b])[1])
    out_const = @invokelatest f_const([1.0, 2.0])
    @test eltype(out_empty) == eltype(out_const)
end

# test header wrapping of scalar build function
let
    @variables x p t
    ex = t + p * x^2
    integrator = gensym(:MTKIntegrator)
    header = expr -> let integrator = integrator
        Func(
            [
                expr.args[1], expr.args[2], DestructuredArgs(
                    expr.args[3:end], integrator,
                    inds = [:p]
                ),
            ], [], expr.body
        )
    end
    f = build_function(
        ex, [value(x)], value(t), [value(p)]; expression = Val{false},
        wrap_code = header
    )
    p = (a = 10, p = [2])
    @test f([3], 1, p) == 19
end

let #658
    using Symbolics
    @variables a, X1[1:3], X2[1:3]
    k = eval(build_function(a * X1 + X2, X1, X2, a)[1])
    @test @invokelatest(k(ones(3), ones(3), 1.5)) == [2.5, 2.5, 2.5]
end

@testset "ArrayOp codegen" begin
    @variables x[1:2]
    T = value(x .^ 2)
    @test_nowarn toexpr(T, NameState())
end

@testset "`similarto` keyword argument" begin
    @variables x[1:2]
    T = collect(value(x .^ 2))
    fn = build_function(T, collect(x); expression = false)[1]
    @test_throws MethodError fn((1.0, 2.0))
    fn = build_function(T, collect(x); similarto = Array, expression = false)[1]
    @test fn((1.0, 2.0)) ≈ [1.0, 4.0]
end

@testset "`build_function` with array symbolics" begin
    @variables x[1:4]
    for var in [x[1:2], x[1:2] .+ 0.0, Symbolics.unwrap(x[1:2])]
        foop, fiip = build_function(var[1:2], x; expression = false)
        @test foop(ones(4)) ≈ ones(2)
        buf = zeros(2)
        fiip(buf, ones(4))
        @test buf ≈ ones(2)
    end
end

@testset "cse with arrayops" begin
    @variables x[1:3] y f(..)
    t = x .+ y
    t = t .* f(t)
    res = cse(value(t))
    @test res isa Let
    @test !isempty(res.pairs)
end

@testset "`CallWithMetadata` in `DestructuredArgs` with `create_bindings = false`" begin
    @variables x f(..)
    fn = build_function(f(x), DestructuredArgs([f]; create_bindings = false), x; expression = Val{false})
    @test fn([isodd], 3)
end

@testset "iip_config with RGF" begin
    @variables a b
    oop, iip = build_function([a + b, a - b], a, b; iip_config = (false, false), expression = Val{false})
    @test_throws ArgumentError oop(1, 2)
    @test_throws ArgumentError iip(ones(2), 1, 2)

    @variables a[1:2]
    oop, iip = build_function(a .* 2, a; iip_config = (false, false), expression = Val{false})
    @test_throws ArgumentError oop(ones(2))
    @test_throws ArgumentError iip(ones(2), ones(2))
end

@testset "unwrapping/CSE in array of symbolics codegen" begin
    @variables a b
    oop, _ = build_function([a^2 + b^2, a^2 + b^2], a, b; expression = Val{true}, cse = true)

    function find_create_array(expr)
        while expr isa Expr && (!Meta.isexpr(expr, :call) || expr.args[1] != SymbolicUtils.Code.create_array)
            expr = expr.args[end]
        end
        return expr
    end

    expr = find_create_array(oop)
    # CSE works, we just need to test that it's happening and OOP is the easiest way to do it
    @test Meta.isexpr(expr, :call) && expr.args[1] == SymbolicUtils.Code.create_array &&
        expr.args[end] isa Symbol && expr.args[end - 1] isa Symbol
end

@testset "CSE with operators" begin
    @variables t x(t)
    D = Differential(t)
    f = build_function(x + D(x), [x, D(x)]; cse = true, expression = Val{false})
    @test f([1, 2]) == 3
end

@testset "CSE for dense outputs with a shared subexpression" begin
    @variables x
    shared = x
    reference = input = 0.25
    for _ in 1:7
        shared = sin(shared) + cos(shared)
        reference = sin(reference) + cos(reference)
    end
    expressions = [sin(shared + i) for i in 1:40]
    expected = [sin(reference + i) for i in 1:40]

    f, f! = build_function(expressions, x; cse = true, expression = Val{false})
    @test f(input) ≈ expected
    out = fill(NaN, length(expected))
    f!(out, input)
    @test out ≈ expected
end

@testset "`build_function` with `UpperTriangular`" begin
    function f_test(J, u)
        J[1, 1] = u[1]
        J[1, 2] = u[2]
        J[2, 1] = -u[1]
        J[2, 2] = -u[2]
        return nothing
    end

    @variables u[1:2]
    J = fill!(Array{Num}(undef, 2, 2), 0)
    f_test(J, u)
    up_J = UpperTriangular(J - Diagonal(J))

    out, fjac_upper_expr = build_function(up_J, u; skipzeros = true, expression = false)
    Jtmp = UpperTriangular(zeros(2, 2))
    utmp = [0.25, 0.75]
    @test_nowarn fjac_upper_expr(Jtmp, utmp)
    @test Jtmp[3] == utmp[2]
end

@testset "in-place `build_function` with `transpose`/`adjoint` (#2081)" begin
    @variables a b c d
    vals = [2.0, 3.0, 5.0, 1.0]
    for (M, expected) in [
            (transpose([a b; c d]), [2.0 5.0; 3.0 1.0]),
            ([a b; c d]', [2.0 5.0; 3.0 1.0]),
            (transpose([1.0 2.0; 3.0 4.0] .* a), [2.0 6.0; 4.0 8.0]),
            (adjoint([1.0 2.0; 3.0 4.0] .* a), [2.0 6.0; 4.0 8.0]),
            (reshape(transpose([a b; c d]), 4), [2.0, 3.0, 5.0, 1.0]),
        ]
        f_oop, f_iip = build_function(M, [a, b, c, d]; expression = Val{false})
        @test f_oop(vals) == expected
        out = fill(NaN, size(expected))
        f_iip(out, vals)
        @test out == expected
    end
end

@testset "Serial and sharded array code generation" begin
    has_shard_call(x) = false
    function has_shard_call(x::Expr)
        return (Meta.isexpr(x, :call) && first(x.args) isa RuntimeGeneratedFunction) ||
            any(has_shard_call, x.args)
    end

    @testset "Dense array of scalar expressions" begin
        @variables x
        expressions = [x + i for i in 1:1501]
        expected = [3 + i for i in 1:1501]
        for (options, sharded) in ((NamedTuple(), false), ((; parallel = Symbolics.ShardedForm()), true))
            code = build_function(expressions, x; options...)
            @test map(has_shard_call, code) == (sharded, sharded)

            f, f! = build_function(expressions, x; expression = Val(false), options...)
            @test f(3) == expected
            out = zeros(Int, length(expected))
            f!(out, 3)
            @test out == expected
        end
    end

    @testset "Symbolic array" begin
        @variables x[1:1501]
        default = build_function(2 .* x, x)
        opt_in = build_function(2 .* x, x; parallel = Symbolics.ShardedForm())
        @test default == opt_in
        @test !any(has_shard_call, default)
    end

    @testset "Sparse vector" begin
        @variables x
        expressions = sparsevec([1, 1501], [x, 2x], 1501)
        expected = sparsevec([1, 1501], [3, 6], 1501)
        for options in (NamedTuple(), (; parallel = Symbolics.SerialForm()))
            f, f! = build_function(expressions, x; expression = Val(false), options...)
            @test f(3) == expected
            out = copy(expected)
            fill!(nonzeros(out), 0)
            f!(out, 3)
            @test out == expected
        end
    end
end

@testset "MultithreadedForm expressions can be written to a file and included" begin
    @variables x y
    A = [
        x^2 + y 0 2x
        0 0 2y
        y^2 + x 0 0
    ]
    u = [1.0, 2.0]
    expected = @invokelatest eval(build_function(A, [x, y])[1])(u)
    oop_ex, iip_ex = build_function(A, [x, y]; parallel = Symbolics.MultithreadedForm())
    mktempdir() do dir
        oop_path = joinpath(dir, "f_oop.jl")
        iip_path = joinpath(dir, "f_iip.jl")
        write(oop_path, string(oop_ex))
        write(iip_path, string(iip_ex))
        f_oop = include(oop_path)
        f_iip = include(iip_path)
        @test @invokelatest(f_oop(u)) == expected
        out = zeros(3, 3)
        @invokelatest f_iip(out, u)
        @test out == expected
    end
end

@testset "Shard rewriting preserves shared ASTs" begin
    body = :(a + b + c)
    shard = Expr(:function, Expr(:tuple, :a, :b, :c), body)
    inputs = Expr(:tuple, 1, 2, 3)
    call = Expr(:call, Symbolics.Funcall, shard, inputs)
    empty_block = Expr(:block)
    outer = Expr(:tuple, body, call, empty_block, call)

    rewrite(ex) = Symbolics._shards_to_rgfs(Symbolics, ex)
    @test rewrite(body) === body
    @test rewrite(empty_block) === empty_block
    result = @inferred rewrite(outer)
    @test result !== outer
    @test result.args[1] === body
    @test result.args[3] === empty_block
    @test outer.args[2] === outer.args[4] === call
    @test call.args[2] === shard
    @test shard.args[2] === body
    @test body == :(a + b + c)
    for i in (2, 4)
        rewritten = result.args[i]
        @test rewritten !== call
        @test rewritten.args[3] === inputs
        @test rewritten.args[2] isa RuntimeGeneratedFunction
        @test Symbolics.Funcall(rewritten.args[2], (1, 2, 3))() == 6
    end
end

@testset "Compiled shards do not alias the conversion AST" begin
    @variables a b
    expressions = [a + 11b, a - 13b, 17a + b, 19a - b]
    parallel = Symbolics.MultithreadedForm(2, 2)
    retained = Ref{Expr}()
    function retain_ast(x, state)
        ex = Symbolics.toexpr(x, state)
        isassigned(retained) || (retained[] = ex)
        return ex
    end
    function first_shard_body(ex)
        ex isa Expr || return nothing
        if Meta.isexpr(ex, :call, 3) && ex.args[1] === Symbolics.Funcall
            return ex.args[2].args[2]
        end
        for arg in ex.args
            body = first_shard_body(arg)
            body === nothing || return body
        end
        return nothing
    end

    f, _ = build_function(expressions, a, b; expression = Val(false), parallel, conv = retain_ast)
    body = first_shard_body(retained[])
    body.head = :block
    body.args = Any[:([-101, -102])]

    expected = [58, -62, 56, 52]
    @test f(3, 5) == expected
    fresh, _ = build_function(expressions, a, b; expression = Val(false), parallel)
    @test fresh(3, 5) == expected
end

# `-tN,0` keeps the main thread in the default pool on 1.12+; older Julia rejects `,0`.
const MT_TEST_THREADS = VERSION >= v"1.12" ? "4,0" : "4"

@testset "MultithreadedForm in-place function from Threads.@spawn" begin
    # A race between the generated tasks can crash the whole Julia process, so
    # the calls have to run in a subprocess with real worker threads.
    script = joinpath(mktempdir(), "mt_iip_spawn.jl")
    write(
        script, """
        using Symbolics
        @variables x y
        N = 8
        A = Num[x^i + y^j for i in 1:N, j in 1:N]
        u = [1.0, 2.0]
        _, f_serial = build_function(A, [x, y]; parallel = Symbolics.SerialForm(), expression = Val(false))
        _, f_par = build_function(A, [x, y]; parallel = Symbolics.MultithreadedForm(2, 4), expression = Val(false))
        ref = zeros(N, N)
        f_serial(ref, u)
        f_par(zeros(N, N), u)
        outs = [zeros(N, N) for _ in 1:200]
        ok = all(fetch, map(1:200) do i
            Threads.@spawn begin
                f_par(outs[i], u)
                outs[i] == ref
            end
        end)
        println(ok ? "ALL_CORRECT" : "MISMATCH")
        exit(ok ? 0 : 1)
        """
    )
    cmd = `$(Base.julia_cmd()) --project=$(Base.active_project()) -t$(MT_TEST_THREADS) $script`
    @test success(pipeline(cmd; stdout = stdout, stderr = stderr))
end

@testset "MultithreadedForm RuntimeGeneratedFunction with three or more arguments" begin
    # Julia 1.10/1.11 segfault when this generated code calls opaque closures, so the
    # calls run in a subprocess.
    script = joinpath(mktempdir(), "mt_rgf_nargs.jl")
    write(
        script, """
        using Symbolics
        @variables a b c d
        h = [a + b + c, c + d, a * d, 0]
        args = ([a], [b], [c], [d])
        inputs = ([1], [2], [3], [4])
        expected = [6, 7, 4, 0]
        for nt in (Symbolics.MultithreadedForm(), Symbolics.MultithreadedForm(2, 4))
            f_oop, f_iip = build_function(h, args...; parallel = nt, expression = Val(false))
            f_oop(inputs...) == expected || exit(1)
            out = zeros(Int, 4)
            f_iip(out, inputs...)
            out == expected || exit(1)
        end
        println("ALL_CORRECT")
        """
    )
    for threads in (1, MT_TEST_THREADS)
        cmd = `$(Base.julia_cmd()) --project=$(Base.active_project()) -t$(threads) $script`
        @test success(pipeline(cmd; stdout = stdout, stderr = stderr))
    end
end

# measured in a specialized function: calls through a non-const global or an
# unspecialized vararg method box the result (seen on Julia 1.11)
_allocs(f::F, args::Vararg{Any, N}) where {F, N} = (f(args...); @allocated f(args...))

@testset "Tuple output (#1438)" begin
    @variables x y
    f = build_function((x^2, x^3), x; expression = Val(false))
    @test f(2.0) === (4.0, 8.0)
    @test _allocs(f, 2.0) == 0

    ex = build_function((x^2, x^3), x)
    @test ex isa Expr
    ex_f = eval(ex)
    @test (@invokelatest ex_f(3)) === (9, 27)

    g = build_function((x, (y, x * y)), x, y; expression = Val(false))
    @test g(2.0, 3.0) === (2.0, (3.0, 6.0))
    @test _allocs(g, 2.0, 3.0) == 0

    h = build_function((x, [x, y]), x, y; expression = Val(false))
    @test h(2.0, 3.0) == (2.0, [2.0, 3.0])
    @test h(2.0, 3.0) isa Tuple{Float64, Vector{Float64}}

    k = build_function((x^2, sin(x^2)), x; expression = Val(false), cse = true)
    @test k(2.0) === (4.0, sin(4.0))

    @test build_function((x, y), [x, y]; expression = Val(false))([1.0, 2.0]) === (1.0, 2.0)
    @test build_function((), x; expression = Val(false))(1.0) === ()

    nt = build_function((a = x^2, b = (c = y, d = x * y)), x, y; expression = Val(false))
    @test nt(2.0, 3.0) === (a = 4.0, b = (c = 3.0, d = 6.0))
    @test _allocs(nt, 2.0, 3.0) == 0
    ntc = build_function((a = x^2, b = sin(x^2)), x; expression = Val(false), cse = true)
    @test ntc(2.0) === (a = 4.0, b = sin(4.0))

    f_arr, f_arr! = build_function([(x, x^2), (x^3, 1.0)], x; expression = Val(false))
    @test f_arr(2.0) == [(2.0, 4.0), (8.0, 1.0)]
    out = Vector{Tuple{Float64, Float64}}(undef, 2)
    @test f_arr!(out, 2.0) === out
    @test out == [(2.0, 4.0), (8.0, 1.0)]
    @test _allocs(f_arr!, out, 2.0) == 0

    f_nt, f_nt! = build_function([(a = x, b = y), (a = y, b = x)], x, y; expression = Val(false))
    @test f_nt(1.0, 2.0) == [(a = 1.0, b = 2.0), (a = 2.0, b = 1.0)]
    outnt = Vector{@NamedTuple{a::Float64, b::Float64}}(undef, 2)
    f_nt!(outnt, 1.0, 2.0)
    @test outnt == [(a = 1.0, b = 2.0), (a = 2.0, b = 1.0)]

    f_mat, _ = build_function([(x, y) (y, x); (x * y, 1.0) (0.0, x)], x, y; expression = Val(false))
    @test f_mat(1.0, 2.0) == [(1.0, 2.0) (2.0, 1.0); (2.0, 1.0) (0.0, 1.0)]

    ta = build_function((x, [(x, y), (y, x)]), x, y; expression = Val(false))
    @test ta(1.0, 2.0) == (1.0, [(1.0, 2.0), (2.0, 1.0)])
end

struct LegacyCodegenOp end
(::LegacyCodegenOp)(x::Real) = 100 + x
function SymbolicUtils.Code.function_to_expr(::LegacyCodegenOp, ex, st)
    arg = only(SymbolicUtils.arguments(ex))
    return Expr(:call, +, SymbolicUtils.Code.toexpr(arg, st), 3)
end

@testset "build_function with cse = true" begin
    @variables x y v[1:3]
    u = [2.0, 3.0]
    vv = [1.0, 2.0, 3.0]

    # Scalar
    fs = build_function(x^2 + sin(x^2), x; cse = true, expression = Val{false})
    @test fs(2.0) === 4.0 + sin(4.0)

    # Arr (@arrayop / broadcast) and non-arrayop Arr
    aop = v .+ x
    fa_oop, fa_iip = build_function(aop, v, x; cse = true, expression = Val{false})
    @test fa_oop(vv, 4.0) == [5.0, 6.0, 7.0]
    out_a = zeros(3)
    fa_iip(out_a, vv, 4.0)
    @test out_a == [5.0, 6.0, 7.0]

    # Non-arrayop Arr copies into the destination.
    @variables M[1:2, 1:2]
    m_val = [1.0 2.0; 3.0 4.0]
    m_expr = M^2
    fm_oop, fm_iip = build_function(m_expr, M; cse = true, expression = Val{false})
    @test fm_oop(m_val) == m_val^2
    out_m = zeros(2, 2)
    fm_iip(out_m, m_val)
    @test out_m == m_val^2
    _, copy_v! = build_function(v, v; cse = true, checkbounds = true, expression = Val{false})
    for len in (0, length(vv), length(vv) + 2)
        out_v = zeros(len)
        @test copy_v!(out_v, vv) === out_v
        @test out_v == vv
    end

    # Dense AbstractArray with wrap_code, postprocess_fbody, and iip_config
    dense_ex = [x^2 + sin(y), x^2 + cos(y)]
    wrap_oop(fn) = Func(fn.args, fn.kwargs, Let([Symbolics.Assignment(y, y + 1)], fn.body, false))
    wrap_iip(fn) = Func(fn.args, fn.kwargs, Let([Symbolics.Assignment(y, y + 1)], fn.body, false))
    fw_oop, fw_disabled_iip = build_function(
        dense_ex, x, y;
        cse = true, wrap_code = (wrap_oop, wrap_iip),
        iip_config = (true, false), expression = Val{false}
    )
    @test fw_oop(2.0, 3.0) ≈ [4.0 + sin(4.0), 4.0 + cos(4.0)]
    @test_throws ArgumentError fw_disabled_iip(zeros(2), 2.0, 3.0)
    fw_disabled_oop, fw_iip = build_function(
        dense_ex, x, y;
        cse = true, wrap_code = (wrap_oop, wrap_iip),
        iip_config = (false, true), expression = Val{false}
    )
    @test_throws ArgumentError fw_disabled_oop(2.0, 3.0)
    out_w = zeros(2)
    fw_iip(out_w, 2.0, 3.0)
    @test out_w ≈ [4.0 + sin(4.0), 4.0 + cos(4.0)]

    pp_oop, pp_iip = build_function(
        dense_ex, x, y;
        cse = true, postprocess_fbody = body -> Let([Symbolics.Assignment(x, x + 1)], body, false),
        expression = Val{false}
    )
    @test pp_oop(2.0, 3.0) ≈ [9.0 + sin(3.0), 9.0 + cos(3.0)]
    out_pp = zeros(2)
    pp_iip(out_pp, 2.0, 3.0)
    @test out_pp ≈ [9.0 + sin(3.0), 9.0 + cos(3.0)]

    # Literal code in callbacks refers to the original argument names.
    literal_wrap(fn) = Func(fn.args, fn.kwargs, fn.body, [:(local y = x + 1)])
    scalar = build_function(y^2, x; cse = true, wrap_code = literal_wrap, expression = Val{false})
    @test scalar(3.0) == 16.0
    array, _ = build_function(
        [x], x; cse = true, postprocess_fbody = _ -> LiteralExpr(:([x + 1])),
        expression = Val{false}
    )
    @test array(2.0) == [3.0]

    # SparseMatrixCSC (OOP and IIP)
    S = sparse([1, 2], [1, 2], [x + y, (x + y)^2], 2, 2)
    fsp_oop, fsp_iip = build_function(S, x, y; cse = true, expression = Val{false})
    @test fsp_oop(2.0, 3.0) == sparse([1, 2], [1, 2], [5.0, 25.0], 2, 2)
    out_sp = similar(S, Float64)
    fsp_iip(out_sp, 2.0, 3.0)
    @test out_sp == sparse([1, 2], [1, 2], [5.0, 25.0], 2, 2)

    # Tuple and NamedTuple
    ft = build_function((x^2, y^2, x^2 + y^2), x, y; cse = true, expression = Val{false})
    @test ft(2.0, 3.0) === (4.0, 9.0, 13.0)
    fnt = build_function((a = x^2, b = x^2 + y), x, y; cse = true, expression = Val{false})
    @test fnt(2.0, 3.0) === (a = 4.0, b = 7.0)

    # states.rewrites is honored and not mutated with argument rewrites
    @variables k
    st = Symbolics.LazyState()
    st.rewrites[value(k)] = value(y)
    fst = build_function(x + k, x, y; cse = true, states = st, expression = Val{false})
    @test fst(2.0, 10.0) === 12.0
    @test !haskey(st.rewrites, value(x)) && !haskey(st.rewrites, value(y))
    @test isequal(st.rewrites[value(k)], value(y))
    st.rewrites[value(k)] = value(x)
    fst_second = build_function(x + k, x, y; cse = true, states = st, expression = Val{false})
    @test fst_second(2.0, 10.0) === 4.0
    @test !haskey(st.rewrites, value(x)) && !haskey(st.rewrites, value(y))
    @test isequal(st.rewrites[value(k)], value(x))
    st.rewrites[value(k)] = :y
    fst_symbol = build_function(x + k, x, y; cse = true, states = st, expression = Val{false})
    @test fst_symbol(2.0, 10.0) === 12.0
    @test fst(2.0, 10.0) === 12.0
    @test fst_second(2.0, 10.0) === 4.0

    # Non-symbolic/Expr/Symbol rewrite value keeps Code.cse + toexpr fallback
    st_num = Symbolics.LazyState()
    st_num.rewrites[value(k)] = 10.0
    fst_num = build_function(x + k, x; cse = true, states = st_num, expression = Val{false})
    @test fst_num(2.0) === 12.0
    st_expr = Symbolics.LazyState()
    st_expr.rewrites[value(k)] = :(x + 1)
    fst_expr = build_function(k^2, x; cse = true, states = st_expr, expression = Val{false})
    @test fst_expr(3.0) === 16.0

    custom_op = 2 * SymbolicUtils.term(LegacyCodegenOp(), value(x); type = Real)
    for cse in (false, true)
        fcustom = build_function(custom_op, x; cse, expression = Val{false})
        @test fcustom(5.0) === 16.0
        fcustom_array, _ = build_function([custom_op], x; cse, expression = Val{false})
        @test fcustom_array(5.0) == [16.0]
    end

    # Custom conv !== toexpr keeps Code.cse fallback
    called = Ref(false)
    custom_conv = (ex, st) -> begin
        called[] = true
        @test ex isa Func && ex.body isa Let
        return SymbolicUtils.Code.toexpr(ex, st)
    end
    fc = build_function(sin(x) + sin(x)^2, x; cse = true, conv = custom_conv, expression = Val{true})
    @test called[]
    @test Base.invokelatest(eval(fc), 1.0) ≈ sin(1.0) + sin(1.0)^2
end
