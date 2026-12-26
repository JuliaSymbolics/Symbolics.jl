using Symbolics, SparseArrays, LinearAlgebra, Test
using ReferenceTests
using RuntimeGeneratedFunctions: RuntimeGeneratedFunction
using Symbolics: value
using SymbolicUtils.Code: DestructuredArgs, Func, NameState, Let, cse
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

a = rand(4)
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
    _S = sprand(N, N, 0.1)
    _Q = Array(sprand(N, N, 0.1))

    F(z) = [
        collect(_S * z)
        collect(_Q * z .^ 2)
    ]

    Symbolics.@variables z[1:N]

    sj = Symbolics.sparsejacobian(F(z), z)

    f_expr = build_function(sj, z)
    myf = eval(first(f_expr))
    J = @invokelatest myf(rand(N))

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
    utmp = rand(2)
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

@testset "CNum single-pass build_function (scalar, array, sparse)" begin
    @variables z::Complex w::Complex x y
    zv = 1.2 - 0.7im
    wv = -0.4 + 2.1im
    xv = 0.8
    yv = 1.5

    # Scalar CNum with cse = true and nanmath = true
    sc_ex = z^2 + im * x + sin(z) + sqrt(z) + conj(w) + z^2
    sc_code = build_function(sc_ex, z, w, x; cse = true, nanmath = true)
    @test !occursin("NaNMath", string(sc_code))
    f_sc = build_function(sc_ex, z, w, x; cse = true, nanmath = true, expression = Val(false))
    @test f_sc(zv, wv, xv) ≈ zv^2 + im * xv + sin(zv) + sqrt(zv) + conj(wv) + zv^2

    # Vector{CNum} OOP and IIP
    vec_ex = CNum[z^2 + im * x, conj(z) + sin(w), sqrt(z) * y]
    vec_ref = ComplexF64[zv^2 + im * xv, conj(zv) + sin(wv), sqrt(zv) * yv]
    f_vec, f_vec! = build_function(vec_ex, [z, w], [x, y]; cse = true, nanmath = true, expression = Val(false))
    @test f_vec([zv, wv], [xv, yv]) ≈ vec_ref
    out_vec = zeros(ComplexF64, 3)
    f_vec!(out_vec, [zv, wv], [xv, yv])
    @test out_vec ≈ vec_ref

    # Matrix{CNum} OOP and IIP
    mat_ex = CNum[z + im * x w^2; conj(w) sin(z) + y]
    mat_ref = ComplexF64[zv + im * xv wv^2; conj(wv) sin(zv) + yv]
    f_mat, f_mat! = build_function(mat_ex, [z, w], [x, y]; cse = true, nanmath = true, expression = Val(false))
    @test f_mat([zv, wv], [xv, yv]) ≈ mat_ref
    out_mat = zeros(ComplexF64, 2, 2)
    f_mat!(out_mat, [zv, wv], [xv, yv])
    @test out_mat ≈ mat_ref

    # SparseMatrixCSC{CNum} OOP and IIP
    sp_ex = sparse([1, 2, 1], [1, 2, 2], CNum[z^2 + im * x, conj(z) + w, sqrt(z)], 2, 2)
    sp_ref = sparse([1, 2, 1], [1, 2, 2], ComplexF64[zv^2 + im * xv, conj(zv) + wv, sqrt(zv)], 2, 2)
    f_sp, f_sp! = build_function(sp_ex, [z, w], x; cse = true, nanmath = true, expression = Val(false))
    res_sp = f_sp([zv, wv], xv)
    @test res_sp isa SparseMatrixCSC
    @test res_sp ≈ sp_ref
    out_sp = similar(sp_ref)
    fill!(nonzeros(out_sp), 0.0 + 0.0im)
    f_sp!(out_sp, [zv, wv], xv)
    @test out_sp ≈ sp_ref
end

@testset "Phase-preserving exp(im * θ) -> cis(θ) lowering in build_function" begin
    @variables θ ω t φ x y z::Complex w::Number v[1:3]

    for (ex, args, vals, expected) in [
            (exp(im * θ), (θ,), (0.7,), exp(im * 0.7)),
            (exp(-im * θ), (θ,), (0.7,), exp(-im * 0.7)),
            (exp(2im * θ), (θ,), (0.7,), exp(2im * 0.7)),
            (exp(im * (x + y)), (x, y), (0.3, 0.4), exp(im * 0.7)),
            (exp(im * ω * t + im * φ), (ω, t, φ), (2.0, 0.5, 0.3), exp(im * (2.0 * 0.5 + 0.3))),
            (exp(im * x / y), (x, y), (1.2, 2.5), exp(im * 1.2 / 2.5)),
            (exp(Complex(Num(0), θ)), (θ,), (0.7,), exp(im * 0.7)),
            (1 + 2 * exp(im * θ) + exp(-im * θ), (θ,), (0.7,), 1 + 2 * exp(im * 0.7) + exp(-im * 0.7)),
        ]
        code = build_function(ex, args...; cse = true, nanmath = true)
        @test occursin("cis", string(code))
        @test !occursin("exp", string(code))
        f = build_function(ex, args...; cse = true, nanmath = true, expression = Val(false))
        @test f(vals...) ≈ expected
    end

    # Tuple and broadcast Arr lowering
    tup_code = build_function((exp(im * θ), exp(-im * θ)), θ)
    @test occursin("cis", string(tup_code))
    @test !occursin("exp", string(tup_code))
    f_tup = build_function((exp(im * θ), exp(-im * θ)), θ; expression = Val(false))
    @test f_tup(0.7)[1] ≈ cis(0.7)
    @test f_tup(0.7)[2] ≈ cis(-0.7)

    arr_oop, _ = build_function(exp.(im .* v), v)
    @test occursin("cis", string(arr_oop))
    f_arr, f_arr! = build_function(exp.(im .* v), v; expression = Val(false))
    @test f_arr([0.1, 0.2, 0.3]) ≈ cis.([0.1, 0.2, 0.3])
    out_v = zeros(ComplexF64, 3)
    f_arr!(out_v, [0.1, 0.2, 0.3])
    @test out_v ≈ cis.([0.1, 0.2, 0.3])

    # Must NOT rewrite complex or non-real arguments
    for (ex, args, vals, expected) in [
            (exp(z), (z,), (0.3 + 0.7im,), exp(0.3 + 0.7im)),
            (exp(im * z), (z,), (0.3 + 0.7im,), exp(im * (0.3 + 0.7im))),
            (exp(im * w), (w,), (0.3 + 0.7im,), exp(im * (0.3 + 0.7im))),
            (exp((1 + 2im) * θ), (θ,), (0.7,), exp((1 + 2im) * 0.7)),
        ]
        code = build_function(ex, args...)
        @test !occursin("cis", string(code))
        @test occursin("exp", string(code))
        f = build_function(ex, args...; expression = Val(false))
        @test f(vals...) ≈ expected
    end

    # Explicit compound argument in `args` stays protected (including peeled phase arguments)
    f_arg = build_function(2 * exp(im * θ), exp(im * θ); expression = Val(false))
    @test f_arg(3.0 + 4.0im) == 6.0 + 8.0im

    u = im * θ
    u_code = build_function(exp(u), u)
    @test !occursin("cis", string(u_code))
    @test occursin("exp", string(u_code))
    f_u = build_function(exp(u), u; expression = Val(false))
    @test f_u(0.5im) ≈ exp(0.5im)
    f_udiv = build_function(exp(u / y), u, y; expression = Val(false))
    @test f_udiv(0.5im, 2.0) ≈ exp(0.25im)

    u_arr = im .* v
    f_uarr, f_uarr! = build_function(exp.(u_arr), u_arr; expression = Val(false))
    @test f_uarr([0.1im, 0.2im, 0.3im]) ≈ exp.([0.1im, 0.2im, 0.3im])
    out_uarr = zeros(ComplexF64, 3)
    f_uarr!(out_uarr, [0.1im, 0.2im, 0.3im])
    @test out_uarr ≈ exp.([0.1im, 0.2im, 0.3im])

    # Preserve promoted precision for Float64 unit/non-unit imaginary factors on Float32 phases
    @variables θ32::Float32 v32[1:3]::Float32
    f_f64_unit = build_function(exp(1.0im * θ32), θ32; expression = Val(false))
    res_f64 = f_f64_unit(Float32(0.5))
    @test res_f64 isa ComplexF64
    @test res_f64 ≈ exp(1.0im * Float32(0.5))

    f_int_unit = build_function(exp(1im * θ32), θ32; expression = Val(false))
    res_f32 = f_int_unit(Float32(0.5))
    @test res_f32 isa ComplexF32
    @test res_f32 ≈ exp(1im * Float32(0.5))

    lowered_bcast = Symbolics._lower_exp_to_cis(unwrap(exp.(2.0im .* v32)), (v32,))
    Symbolics.@match lowered_bcast begin
        Symbolics.BSImpl.ArrayOp(; term) => begin
            phase_term = Symbolics.arguments(term)[2]
            @test SymbolicUtils.symtype(phase_term) === Vector{Float64}
        end
        _ => @test false
    end
    f_bcast32, f_bcast32! = build_function(exp.(2.0im .* v32), v32; expression = Val(false))
    res_bcast = f_bcast32(Float32[0.1, 0.2, 0.3])
    @test res_bcast isa Vector{ComplexF64}
    @test res_bcast ≈ cis.(2.0 .* Float32[0.1, 0.2, 0.3])
    out_bcast = zeros(ComplexF64, 3)
    f_bcast32!(out_bcast, Float32[0.1, 0.2, 0.3])
    @test out_bcast ≈ cis.(2.0 .* Float32[0.1, 0.2, 0.3])

    f_bcast_unit, _ = build_function(exp.(1.0im .* v32), v32; expression = Val(false))
    res_bcast_unit = f_bcast_unit(Float32[0.1, 0.2, 0.3])
    @test res_bcast_unit isa Vector{ComplexF64}
    @test res_bcast_unit ≈ exp.(1.0im .* Float32[0.1, 0.2, 0.3])
end

@testset "Structured matrix preservation (Diagonal, Hermitian, Symmetric)" begin
    @variables a b x y θ z::Complex w::Complex M_arr[1:2, 1:2]

    # Guard against treating array-shaped BasicSymbolic as a scalar in symmetric/hermitian
    @test_throws ArgumentError LinearAlgebra.symmetric(unwrap(M_arr))
    @test_throws ArgumentError LinearAlgebra.hermitian(unwrap(M_arr))

    D = Diagonal(CNum[x + im * y, z])
    H = Hermitian(CNum[x z; w y], :U) # `w` is in the unreferenced lower triangle
    Hl = Hermitian(CNum[x w; z y], :L) # `w` is in the unreferenced upper triangle
    S = Symmetric(Num[x θ; y x + y], :L) # `θ` is in the unreferenced upper triangle

    @test Symbolics._recursive_unwrap(D) isa Diagonal
    @test Symbolics._recursive_unwrap(H) isa Hermitian
    @test Symbolics._recursive_unwrap(Hl) isa Hermitian
    @test Symbolics._recursive_unwrap(S) isa Symmetric

    zv = 3.0 + 4.0im
    for (M, args, vals, expected, T) in [
            (D, (x, y, z), (1.0, 2.0, zv), Diagonal([1.0 + 2.0im, zv]), Diagonal),
            (H, (x, y, z), (1.0, 2.0, zv), Hermitian([1.0 zv; 0.0 2.0], :U), Hermitian),
            (Hl, (x, y, z), (1.0, 2.0, zv), Hermitian([1.0 0.0; zv 2.0], :L), Hermitian),
            (S, (x, y), (1.0, 2.0), Symmetric([1.0 0.0; 2.0 3.0], :L), Symmetric),
        ]
        f, f! = build_function(M, args...; cse = true, expression = Val(false))
        res = f(vals...)
        @test res isa T
        @test res == expected
        out = fill(ComplexF64(NaN), size(expected))
        f!(out, vals...)
        @test out == expected
    end

    # Diagonal with non-concrete eltype (`Any`)
    D_any = Diagonal(Any[z, 1])
    f_da, f_da! = build_function(D_any, z; expression = Val(false))
    res_da = f_da(zv)
    @test res_da isa Diagonal
    @test res_da == Diagonal([zv, 1.0])
    out_da = fill(ComplexF64(NaN), 2, 2)
    f_da!(out_da, zv)
    @test out_da == Matrix(Diagonal([zv, 1.0]))
    unwrapped_da_eval = Symbolics._recursive_unwrap(D_any, Val(true))
    @test unwrapped_da_eval[1, 1] === unwrap(z)
    @test unwrapped_da_eval[2, 2] == 1
    @test unwrapped_da_eval[1, 2] == 0 && unwrapped_da_eval[2, 1] == 0

    # Hermitian and Symmetric with `#undef` in the unreferenced triangle and complex diagonal
    A_undef = Matrix{CNum}(undef, 2, 2)
    A_undef[1, 1] = a + im * b
    A_undef[1, 2] = z
    A_undef[2, 2] = y
    H_undef = Hermitian(A_undef, :U)
    @test Symbolics._recursive_unwrap(H_undef) isa Hermitian
    f_hu, f_hu! = build_function(H_undef, a, y, z; expression = Val(false))
    res_hu = f_hu(1.0, 2.0, zv)
    @test res_hu isa Hermitian
    @test iszero(imag(parent(res_hu)[1, 1]))
    @test res_hu == Hermitian([1.0 zv; 0.0 2.0], :U)
    out_hu = fill(ComplexF64(NaN), 2, 2)
    f_hu!(out_hu, 1.0, 2.0, zv)
    @test out_hu == Matrix(res_hu)

    S_undef_mat = Matrix{Num}(undef, 2, 2)
    S_undef_mat[1, 1] = x
    S_undef_mat[2, 1] = y
    S_undef_mat[2, 2] = x + y
    S_undef = Symmetric(S_undef_mat, :L)
    @test Symbolics._recursive_unwrap(S_undef) isa Symmetric
    f_su, f_su! = build_function(S_undef, x, y; expression = Val(false))
    res_su = f_su(1.0, 2.0)
    @test res_su isa Symmetric
    @test res_su == Symmetric([1.0 0.0; 2.0 3.0], :L)
    out_su = fill(NaN, 2, 2)
    f_su!(out_su, 1.0, 2.0)
    @test out_su == Matrix(res_su)

    # Sparse parent for Hermitian drops unreferenced triangle and imaginary diagonal
    H_sp = Hermitian(sparse([1, 1, 2, 2], [1, 2, 1, 2], CNum[a + im * b, z, w, y], 2, 2), :U)
    @test Symbolics._recursive_unwrap(H_sp) isa Hermitian
    f_hsp, f_hsp! = build_function(H_sp, a, y, z; expression = Val(false))
    res_hsp = f_hsp(1.0, 2.0, zv)
    @test res_hsp isa Hermitian
    @test iszero(imag(parent(res_hsp)[1, 1]))
    @test Matrix(res_hsp) == Matrix(Hermitian([1.0 zv; 0.0 2.0], :U))
    out_hsp = fill(ComplexF64(NaN), 2, 2)
    f_hsp!(out_hsp, 1.0, 2.0, zv)
    @test out_hsp == Matrix(res_hsp)
end
